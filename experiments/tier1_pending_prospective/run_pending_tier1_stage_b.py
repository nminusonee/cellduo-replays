"""Prospective Tier-1 Stage-B (REVEAL on Modal) & CellGemma 6-Mode Diagnostics for:
  1. GSE277569: Human Melanoma PDOTS <-> B7-H3.CAR-T +/- anti-PD-1 (24h, two-sided scRNA-seq)
  2. GSE303680: Human NSCLC PDTF +/- anti-PD-1 (48h, scRNA-seq, paired BS788 & BS786 CD8+ TILs)

(Note: GSE345409 was EXCLUDED AT STAGE-A due to severe dropout/zero-count T-cell markers
and B-cell contamination; its Stage-B endpoints are intentionally NEVER opened.)

Strict Zero-Leakage Protocol:
  - Verifies SHA-256 locks on `gse277569_stage_a_preds.npz` and `gse303680_stage_a_preds.npz`
    against their Stage-A manifests BEFORE fetching any Stage-B endpoints.
  - Demultiplexes Stage-B outcomes on Modal using the exact Stage-A lineage marker rules.
  - Evaluates:
      * v1_baseline vs v2_full (two_way vs one_way vs perm vs swap, full_mae_ratio, ||2w-1w||_2)
      * checkpoint_scale sweep (0.00..0.20) on 12-gene TCELL_EFFECTOR_GENES
      * CellGemma (`google/cellgemma-e4b`, `decoders/parse/`, `match_rms=True`) raw LFC stats
        + 6-mode ablation (`cytosig_only`, `tcell_only_half`, `tcell_only_full`,
          `tumor_only_full`, `both_half`, `both_full`) + `L_fb` + non-T-cell zero-leak.
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from benchmarks.calibrate_phase32_gse292705 import make_tumor_probe
from benchmarks.eval_cellgemma_dev import (
    MODES,
    build_mode_operator,
    slice_pair_cache,
)
from benchmarks.phase30_gse214992_stage_b import score_vector
from benchmarks.run_pending_tier1_stage_a import (
    CHK_GRID,
    FROZEN_DIR,
    V1_BUNDLE,
    V2_BUNDLE,
    assert_modal_profile,
)
from dataclasses import replace
from cellduoreplay.bundle import load_v2_operator
from cellduoreplay.cli import TCELL_EFFECTOR_GENES
from simulator.cellgemma_adapter import (
    CellGemmaResponseCache,
    align_cache_to_priors,
    summarize_lfc_distribution,
)
from simulator.pairwise_cytosig import EdgeContext, PairwiseCytoSigOperator

CACHE_DIR = REPO_ROOT / "benchmarks" / "cellgemma_caches"
REPORT_277 = FROZEN_DIR / "gse277569_stage_b_report.json"
REPORT_303 = FROZEN_DIR / "gse303680_stage_b_report.json"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_tier1_outcomes_remote(genes_277: list[str], genes_303: list[str]) -> dict:
    """Download and demultiplex Stage-B endpoints on Modal with exact Stage-A marker rules."""
    import shutil
    import tempfile
    import time
    import urllib.request
    from pathlib import Path

    import h5py
    import numpy as np
    from scipy.sparse import csc_matrix

    tmp_dir = Path(tempfile.mkdtemp(prefix="tier1_stage_b_"))
    try:
        return _fetch_tier1_outcomes_body(genes_277, genes_303, tmp_dir)
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


def _fetch_tier1_outcomes_body(genes_277: list[str], genes_303: list[str], tmp_dir: Path) -> dict:
    import time
    import urllib.request

    import h5py
    import numpy as np
    from scipy.sparse import csc_matrix

    def read_10x_h5(url: str, name: str, timeout: int = 90, max_retries: int = 3):
        fp = tmp_dir / name
        last_err: Exception | None = None
        for attempt in range(max_retries):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "CellduoReplay/1.0"})
                with urllib.request.urlopen(req, timeout=timeout) as resp, fp.open("wb") as fh:
                    while chunk := resp.read(1 << 20):
                        fh.write(chunk)
                if fp.stat().st_size == 0:
                    raise RuntimeError(f"Downloaded empty file from {url}")
                break
            except Exception as exc:
                last_err = exc
                if attempt + 1 < max_retries:
                    time.sleep(2.0 ** attempt)
        else:
            raise RuntimeError(f"Failed to download {url} after {max_retries} attempts: {last_err}")
        with h5py.File(fp, "r") as hf:
            grp = hf["matrix"]
            mat = csc_matrix(
                (grp["data"][:], grp["indices"][:], grp["indptr"][:]),
                shape=tuple(int(x) for x in grp["shape"][:]),
            )
            feat_names = [g.decode("utf-8").strip().upper() for g in grp["features"]["name"][:]]
            if "feature_type" in grp["features"]:
                feat_types = [t.decode("utf-8") for t in grp["features"]["feature_type"][:]]
            else:
                feat_types = ["Gene Expression"] * len(feat_names)
        gex_rows = np.array([i for i, t in enumerate(feat_types) if t == "Gene Expression"], dtype=np.int64)
        sub = mat[gex_rows, :].tocsr()
        gex_syms = [feat_names[i] for i in gex_rows.tolist()]
        return sub, gex_syms

    def marker_sums(sub, gex_syms, names: tuple[str, ...]) -> np.ndarray:
        sym_to_rows: dict[str, list[int]] = {}
        for idx, s in enumerate(gex_syms):
            if s:
                sym_to_rows.setdefault(s, []).append(idx)
        rows = [r for nm in names for r in sym_to_rows.get(nm, ())]
        if not rows:
            return np.zeros(sub.shape[1], dtype=np.float64)
        return np.asarray(sub[rows, :].sum(axis=0)).ravel().astype(np.float64)

    def to_log2cpm(sub, gex_syms, mask: np.ndarray, ref_genes: list[str], *, allow_empty: bool = False) -> np.ndarray:
        if not np.any(mask):
            if allow_empty:
                return np.zeros(len(ref_genes), dtype=np.float32)
            raise RuntimeError("Empty lineage mask in Stage-B to_log2cpm; failing closed.")
        rsum = np.asarray(sub[:, mask].sum(axis=1)).ravel().astype(np.float64)
        acc: dict[str, float] = {}
        for s, v in zip(gex_syms, rsum.tolist()):
            if s:
                acc[s] = acc.get(s, 0.0) + v
        cnt = np.array([acc.get(g, 0.0) for g in ref_genes], dtype=np.float64)
        cpm = cnt / max(float(cnt.sum()), 1.0) * 1e6
        return np.log2(cpm + 1.0).astype(np.float32)

    # 1. GSE277569 24h endpoints
    urls_277 = {
        "mono_24h": "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8524nnn/GSM8524652/suppl/GSM8524652_1021424h_filtered_feature_bc_matrix.h5",
        "co_24h": "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8524nnn/GSM8524654/suppl/GSM8524654_CART24h_filtered_feature_bc_matrix.h5",
        "apd1_24h": "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8524nnn/GSM8524657/suppl/GSM8524657_PD124h_filtered_feature_bc_matrix.h5",
    }
    out_277: dict[str, dict] = {}
    for key, url in urls_277.items():
        sub, syms = read_10x_h5(url, f"GSE277569_{key}.h5")
        umi = np.asarray(sub.sum(axis=0)).ravel().astype(np.float64)
        ptprc = marker_sums(sub, syms, ("PTPRC",))
        cd3 = marker_sums(sub, syms, ("CD3D", "CD3E", "CD3G"))
        cd8 = marker_sums(sub, syms, ("CD8A", "CD8B"))
        cd4 = marker_sums(sub, syms, ("CD4",))
        mel = marker_sums(sub, syms, ("MLANA", "PMEL", "MITF", "DCT", "TYRP1"))

        mel_mask = (umi >= 500.0) & (ptprc == 0.0) & (cd3 == 0.0) & (cd8 == 0.0) & (mel >= 2.0)
        cd8_mask = (umi >= 500.0) & (cd3 >= 2.0) & (cd8 >= 1.0) & (cd4 == 0.0) & (mel == 0.0)
        out_277[key] = {
            "mel": to_log2cpm(sub, syms, mel_mask, genes_277),
            "tc": to_log2cpm(sub, syms, cd8_mask, genes_277, allow_empty=(key == "mono_24h")),
            "n_mel": int(mel_mask.sum()),
            "n_cd8": int(cd8_mask.sum()),
            "n_raw": int(sub.shape[1]),
        }

    # 2. GSE303680 48h Pembrolizumab endpoints
    urls_303 = {
        "BS788": "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9134nnn/GSM9134026/suppl/GSM9134026_BS788_PembroPGLALA_feature_bc_matrix.h5",
        "BS786": "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9134nnn/GSM9134029/suppl/GSM9134029_BS786_PembroPGLALA_feature_bc_matrix.h5",
    }
    out_303: dict[str, dict] = {}
    for pid, url in urls_303.items():
        sub, syms = read_10x_h5(url, f"GSE303680_{pid}_Pembro.h5")
        umi = np.asarray(sub.sum(axis=0)).ravel().astype(np.float64)
        cd3 = marker_sums(sub, syms, ("CD3D", "CD3E", "CD3G"))
        cd8 = marker_sums(sub, syms, ("CD8A", "CD8B"))
        cd4 = marker_sums(sub, syms, ("CD4",))
        b_m = marker_sums(sub, syms, ("MS4A1", "CD19"))
        mye = marker_sums(sub, syms, ("CD14", "LYZ"))
        epi = marker_sums(sub, syms, ("EPCAM", "KRT8", "KRT18"))
        cd8_mask = (umi >= 500.0) & (cd3 >= 2.0) & (cd8 >= 1.0) & (cd4 == 0.0) & (b_m == 0.0) & (mye == 0.0) & (epi == 0.0)
        out_303[pid] = {
            "tc": to_log2cpm(sub, syms, cd8_mask, genes_303),
            "n_cd8": int(cd8_mask.sum()),
            "n_raw": int(sub.shape[1]),
        }

    return {"GSE277569": out_277, "GSE303680": out_303}


def eval_gse277569(npz: Any, man: dict, outcomes: dict, cache_path: Path) -> dict:
    genes = [str(g) for g in npz["genes"].tolist()]
    g2i = {g: i for i, g in enumerate(genes)}
    eff_idx = np.asarray([g2i[g] for g in TCELL_EFFECTOR_GENES if g in g2i], dtype=np.int64)

    mel_0 = npz["mel_0"].astype(np.float64)
    tc_0 = npz["tc_0"].astype(np.float64)
    mel_mono = outcomes["mono_24h"]["mel"].astype(np.float64)
    mel_co = outcomes["co_24h"]["mel"].astype(np.float64)
    tc_co = outcomes["co_24h"]["tc"].astype(np.float64)
    mel_apd1 = outcomes["apd1_24h"]["mel"].astype(np.float64)
    tc_apd1 = outcomes["apd1_24h"]["tc"].astype(np.float64)

    obs_mel_vs_0h = mel_co - mel_0
    obs_mel_vs_mono = mel_co - mel_mono
    obs_tc_vs_0h = tc_co - tc_0
    obs_tc_rescue = tc_apd1 - tc_co

    print("\n================ GSE277569 STAGE-B REVEAL ================", flush=True)
    for k, v in outcomes.items():
        print(f"  Outcome {k}: n_mel={v['n_mel']}, n_cd8={v['n_cd8']} (raw={v['n_raw']})", flush=True)

    arms_rep: dict[str, Any] = {}
    for arm in ("v1_baseline", "v2_full"):
        arm_d: dict[str, Any] = {}
        for k in (4, 8):
            m_2w = npz[f"{arm}__k{k}__mel_2w"].astype(np.float64)
            m_1w = npz[f"{arm}__k{k}__mel_1w"].astype(np.float64)
            m_sw = npz[f"{arm}__k{k}__mel_sw"].astype(np.float64)
            m_cb = npz[f"{arm}__k{k}__mel_cb"].astype(np.float64)
            t_2w = npz[f"{arm}__k{k}__tc_2w"].astype(np.float64)
            t_1w = npz[f"{arm}__k{k}__tc_1w"].astype(np.float64)
            t_sw = npz[f"{arm}__k{k}__tc_sw"].astype(np.float64)
            t_cb = npz[f"{arm}__k{k}__tc_cb"].astype(np.float64)
            t_res = npz[f"{arm}__k{k}__tc_rescue"].astype(np.float64)

            m_ratio_0h = float(np.mean(np.abs((m_cb + m_2w) - mel_co)) / max(np.mean(np.abs(m_cb - mel_co)), 1e-12))
            m_ratio_mono = float(np.mean(np.abs(m_2w - obs_mel_vs_mono)) / max(np.mean(np.abs(obs_mel_vs_mono)), 1e-12))
            t_ratio_0h = float(np.mean(np.abs((t_cb + t_2w) - tc_co)) / max(np.mean(np.abs(t_cb - tc_co)), 1e-12))

            arm_d[f"k{k}"] = {
                "mel_vs_0h_2w": score_vector(m_2w, obs_mel_vs_0h),
                "mel_vs_0h_1w": score_vector(m_1w, obs_mel_vs_0h),
                "mel_vs_0h_sw": score_vector(m_sw, obs_mel_vs_0h),
                "mel_vs_mono_2w": score_vector(m_2w, obs_mel_vs_mono),
                "mel_vs_mono_1w": score_vector(m_1w, obs_mel_vs_mono),
                "mel_full_mae_ratio_0h": round(m_ratio_0h, 5),
                "mel_full_mae_ratio_mono": round(m_ratio_mono, 5),
                "mel_2w_minus_1w_l2": round(float(np.linalg.norm(m_2w - m_1w)), 4),
                "tc_vs_0h_2w": score_vector(t_2w, obs_tc_vs_0h),
                "tc_vs_0h_1w": score_vector(t_1w, obs_tc_vs_0h),
                "tc_vs_0h_sw": score_vector(t_sw, obs_tc_vs_0h),
                "tc_full_mae_ratio_0h": round(t_ratio_0h, 5),
                "tc_2w_minus_1w_l2": round(float(np.linalg.norm(t_2w - t_1w)), 4),
                "tc_rescue": score_vector(t_res, obs_tc_rescue),
            }
        arm_d["mel_vs_0h_perm_k4"] = score_vector(npz[f"{arm}__k4__mel_perm"].astype(np.float64), obs_mel_vs_0h)
        arm_d["mel_vs_mono_perm_k4"] = score_vector(npz[f"{arm}__k4__mel_perm"].astype(np.float64), obs_mel_vs_mono)
        arm_d["tc_vs_0h_perm_k4"] = score_vector(npz[f"{arm}__k4__tc_perm"].astype(np.float64), obs_tc_vs_0h)
        arms_rep[arm] = arm_d

        k4 = arm_d["k4"]
        print(f"  [{arm} k=4] MEL(co-0h)  : 2w P@20={k4['mel_vs_0h_2w']['p_at_20']:.3f} dir={k4['mel_vs_0h_2w']['dir_acc']:.3f} sp={k4['mel_vs_0h_2w']['spearman_nz']:+.4f} (1w={k4['mel_vs_0h_1w']['p_at_20']:.3f}, perm={arm_d['mel_vs_0h_perm_k4']['p_at_20']:.3f}, ratio={k4['mel_full_mae_ratio_0h']:.5f})", flush=True)
        print(f"  [{arm} k=4] MEL(co-mono): 2w P@20={k4['mel_vs_mono_2w']['p_at_20']:.3f} dir={k4['mel_vs_mono_2w']['dir_acc']:.3f} sp={k4['mel_vs_mono_2w']['spearman_nz']:+.4f} (1w={k4['mel_vs_mono_1w']['p_at_20']:.3f}, perm={arm_d['mel_vs_mono_perm_k4']['p_at_20']:.3f}, ratio={k4['mel_full_mae_ratio_mono']:.5f})", flush=True)
        print(f"  [{arm} k=4] TC (co-0h)  : 2w P@20={k4['tc_vs_0h_2w']['p_at_20']:.3f} dir={k4['tc_vs_0h_2w']['dir_acc']:.3f} sp={k4['tc_vs_0h_2w']['spearman_nz']:+.4f} (1w={k4['tc_vs_0h_1w']['p_at_20']:.3f}, perm={arm_d['tc_vs_0h_perm_k4']['p_at_20']:.3f}, ratio={k4['tc_full_mae_ratio_0h']:.5f}, ||2w-1w||={k4['tc_2w_minus_1w_l2']:.4f})", flush=True)

    # Checkpoint scale sweep on frozen Stage-A predictions
    print("\n  --- GSE277569 checkpoint_scale Sweep (24h +pembro - co-culture) ---", flush=True)
    chk_sweep = []
    for chk in CHK_GRID:
        pred_d = npz[f"chk_{chk:.2f}__tc_rescue"].astype(np.float64)
        eff_mae = float(np.mean(np.abs(pred_d[eff_idx] - obs_tc_rescue[eff_idx])))
        full_rat = float(np.mean(np.abs(pred_d - obs_tc_rescue)) / max(np.mean(np.abs(obs_tc_rescue)), 1e-12))
        sc = score_vector(pred_d, obs_tc_rescue) if float(np.max(np.abs(pred_d))) > 0 else {"p_at_20": 0.0, "dir_acc": 0.0, "spearman_nz": 0.0}
        row = {
            "checkpoint_scale": chk,
            "max_pred_delta": round(float(np.max(np.abs(pred_d))), 5),
            "eff_mae": round(eff_mae, 5),
            "full_ratio": round(full_rat, 5),
            "p_at_20": sc["p_at_20"],
            "dir_acc": sc["dir_acc"],
            "spearman_nz": sc["spearman_nz"],
        }
        chk_sweep.append(row)
        print(f"    chk={chk:.2f} | max|d|={row['max_pred_delta']:.4f} | eff_MAE={row['eff_mae']:.4f} | full_ratio={row['full_ratio']:.5f} | P@20={row['p_at_20']:.3f} dir={row['dir_acc']:.3f} sp={row['spearman_nz']:+.4f}", flush=True)

    # CellGemma 6-mode ablation (fail-closed if cache missing; verify V2_BUNDLE hash)
    if not cache_path.exists():
        raise FileNotFoundError(f"Missing CellGemma cache for GSE277569: {cache_path}")
    actual_v2_sha = sha256_file(V2_BUNDLE)
    if actual_v2_sha != man["v2_bundle_sha256"]:
        raise RuntimeError(f"V2_BUNDLE SHA-256 mismatch! {actual_v2_sha} != {man['v2_bundle_sha256']}")
    cache_sha = sha256_file(cache_path)
    raw_cache = CellGemmaResponseCache.from_npz(cache_path)
    lfc_stats = summarize_lfc_distribution(raw_cache.response_tensor, raw_cache.covered_mask, threshold=0.25)
    base_op = load_v2_operator(genes, V2_BUNDLE)[0]
    aligned = align_cache_to_priors(
        raw_cache,
        base_op.priors.genes,
        base_op.priors.cytokines,
        reference_response_matrix=base_op.priors.response_matrix,
        match_rms=True,
    )
    pair_cache = slice_pair_cache(aligned, "PDOTS_MEL_0H", "CART_CD8_0H")
    mel_nt_cache = slice_pair_cache(aligned, "PDOTS_MEL_0H", "PDOTS_MEL_0H")
    st = np.stack([mel_0, tc_0], axis=0)
    st_nt = np.stack([mel_0, mel_0], axis=0)
    adj_2w = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.float64)
    adj_1m = np.array([[0.0, 1.0], [0.0, 0.0]], dtype=np.float64)
    adj_1t = np.array([[0.0, 0.0], [1.0, 0.0]], dtype=np.float64)
    adj_0 = np.zeros((2, 2), dtype=np.float64)
    ctx_ctrl = EdgeContext(contact=np.ones((2, 2)), soluble=np.ones((2, 2)), cognate=np.ones((2, 2)), checkpoint_blockade=np.zeros((2, 2)))
    ctx_apd1 = EdgeContext(contact=np.ones((2, 2)), soluble=np.ones((2, 2)), cognate=np.ones((2, 2)), checkpoint_blockade=np.ones((2, 2)))

    print("\n  --- GSE277569 6-Mode CellGemma Ablation (v2_full, match_rms=True) ---", flush=True)
    print(f"    cache_sha256={cache_sha} | raw_lfc_stats: rms={lfc_stats['rms']:.4f}, p50={lfc_stats['p50']:.4f}, p99={lfc_stats['p99']:.4f}, frac>0.25={lfc_stats['frac_gt_threshold']:.5f}", flush=True)
    modes_d: dict[str, Any] = {}
    for mname, (tw, cw) in MODES.items():
        op = build_mode_operator(base_op, pair_cache, tw, cw)
        op_nt = build_mode_operator(base_op, mel_nt_cache, tw, tw)
        op_nt_off = PairwiseCytoSigOperator(op_nt.priors, replace(op_nt.config, synapse_activation_mode="none"), cellgemma_cache=op_nt.cellgemma_cache)
        nt_leak = float(np.max(np.abs(
            op_nt.rollout(st_nt, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st_nt, relaxation_rate=1.0, edge_context=ctx_ctrl)
            - op_nt_off.rollout(st_nt, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st_nt, relaxation_rate=1.0, edge_context=ctx_ctrl)
        )))
        y_cb = op.rollout(st, adj_0, n_steps=4, dt=1.0, homeostatic_targets=st, relaxation_rate=1.0, edge_context=ctx_ctrl)
        y_2w = op.rollout(st, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st, relaxation_rate=1.0, edge_context=ctx_ctrl)
        y_1m = op.rollout(st, adj_1m, n_steps=4, dt=1.0, homeostatic_targets=st, relaxation_rate=1.0, edge_context=ctx_ctrl)
        y_1t = op.rollout(st, adj_1t, n_steps=4, dt=1.0, homeostatic_targets=st, relaxation_rate=1.0, edge_context=ctx_ctrl)
        y_pd1 = op.rollout(st, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st, relaxation_rate=1.0, edge_context=ctx_apd1)
        l_fb = float(op.estimate_feedback_lipschitz(st, adj_2w))

        m_s0 = score_vector(y_2w[0] - y_cb[0], obs_mel_vs_0h)
        m_s1 = score_vector(y_1m[0] - y_cb[0], obs_mel_vs_0h)
        m_sm = score_vector(y_2w[0] - y_cb[0], obs_mel_vs_mono)
        t_s0 = score_vector(y_2w[1] - y_cb[1], obs_tc_vs_0h)
        t_s1 = score_vector(y_1t[1] - y_cb[1], obs_tc_vs_0h)
        t_rs = score_vector(y_pd1[1] - y_2w[1], obs_tc_rescue)
        modes_d[mname] = {
            "mel_0h_2w": m_s0,
            "mel_0h_1w": m_s1,
            "mel_mono_2w": m_sm,
            "tc_0h_2w": t_s0,
            "tc_0h_1w": t_s1,
            "tc_rescue": t_rs,
            "L_fb": round(l_fb, 3),
            "mel_non_tcell_leak": nt_leak,
        }
        print(
            f"    [{mname:15s}] MEL(0h) 2w={m_s0['p_at_20']:.3f}(1w={m_s1['p_at_20']:.3f},dir={m_s0['dir_acc']:.3f}) | "
            f"MEL(mono)={m_sm['p_at_20']:.3f}(dir={m_sm['dir_acc']:.3f}) | "
            f"TC(0h) 2w={t_s0['p_at_20']:.3f}(dir={t_s0['dir_acc']:.3f},sp={t_s0['spearman_nz']:+.3f}) | "
            f"Rescue P@20={t_rs['p_at_20']:.3f}(dir={t_rs['dir_acc']:.3f}) | L_fb={l_fb:.2f} | leak={nt_leak:.1e}",
            flush=True,
        )
    cg_rep = {"cache_sha256": cache_sha, "lfc_stats": lfc_stats, "modes": modes_d}

    return {
        "study": "GSE277569",
        "stage": "STAGE_B_REVEALED",
        "preds_npz_sha256": man["preds_npz_sha256"],
        "stage_a_qc": man["qc"],
        "outcome_cell_qc": {k: {"n_mel": v["n_mel"], "n_cd8": v["n_cd8"], "n_raw": v["n_raw"]} for k, v in outcomes.items()},
        "arms": arms_rep,
        "checkpoint_sweep": chk_sweep,
        "cellgemma": cg_rep,
    }


def eval_gse303680(npz: Any, man: dict, outcomes: dict, cache_path: Path) -> dict:
    genes = [str(g) for g in npz["genes"].tolist()]
    g2i = {g: i for i, g in enumerate(genes)}
    eff_idx = np.asarray([g2i[g] for g in TCELL_EFFECTOR_GENES if g in g2i], dtype=np.int64)
    pids = ("BS788", "BS786")

    print("\n================ GSE303680 STAGE-B REVEAL ================", flush=True)
    for pid in pids:
        print(f"  Outcome {pid}_Pembro: n_cd8={outcomes[pid]['n_cd8']} (raw={outcomes[pid]['n_raw']})", flush=True)

    obs_delta = {
        pid: outcomes[pid]["tc"].astype(np.float64) - npz[f"{pid}__tc_iso"].astype(np.float64)
        for pid in pids
    }

    sweeps_by_h: dict[str, list[dict]] = {}
    for h_tag in ("24h", "48h"):
        print(f"\n  --- GSE303680 checkpoint_scale Sweep ({h_tag}, Pembro - Isotype) ---", flush=True)
        rows = []
        for chk in CHK_GRID:
            per_p = {}
            eff_maes, full_rats, max_ds, p20s, dirs, sps = [], [], [], [], [], []
            for pid in pids:
                pred_d = npz[f"{pid}__{h_tag}__chk_{chk:.2f}__tc_rescue"].astype(np.float64)
                obs_d = obs_delta[pid]
                e_mae = float(np.mean(np.abs(pred_d[eff_idx] - obs_d[eff_idx])))
                f_rat = float(np.mean(np.abs(pred_d - obs_d)) / max(np.mean(np.abs(obs_d)), 1e-12))
                md = float(np.max(np.abs(pred_d)))
                sc = score_vector(pred_d, obs_d) if md > 0 else {"p_at_20": 0.0, "dir_acc": 0.0, "spearman_nz": 0.0}
                per_p[pid] = {"eff_mae": round(e_mae, 5), "full_ratio": round(f_rat, 5), "p_at_20": sc["p_at_20"], "dir_acc": sc["dir_acc"], "spearman_nz": sc["spearman_nz"]}
                eff_maes.append(e_mae)
                full_rats.append(f_rat)
                max_ds.append(md)
                p20s.append(sc["p_at_20"])
                dirs.append(sc["dir_acc"])
                sps.append(sc["spearman_nz"])
            row = {
                "checkpoint_scale": chk,
                "mean_max_pred_delta": round(float(np.mean(max_ds)), 5),
                "mean_eff_mae": round(float(np.mean(eff_maes)), 5),
                "mean_full_ratio": round(float(np.mean(full_rats)), 5),
                "mean_p_at_20": round(float(np.mean(p20s)), 4),
                "mean_dir_acc": round(float(np.mean(dirs)), 4),
                "mean_spearman_nz": round(float(np.mean(sps)), 4),
                "by_patient": per_p,
            }
            rows.append(row)
            print(
                f"    chk={chk:.2f} | max|d|={row['mean_max_pred_delta']:.4f} | "
                f"eff_MAE={row['mean_eff_mae']:.4f} (788={per_p['BS788']['eff_mae']:.4f}, 786={per_p['BS786']['eff_mae']:.4f}) | "
                f"full_ratio={row['mean_full_ratio']:.5f} | P@20={row['mean_p_at_20']:.3f} dir={row['mean_dir_acc']:.3f} sp={row['mean_spearman_nz']:+.4f}",
                flush=True,
            )
        sweeps_by_h[h_tag] = rows

    # CellGemma T-cell ablation at 48h (TIL-only: tumor receiver is synthetic probe, so only tcell_w modes apply)
    if not cache_path.exists():
        raise FileNotFoundError(f"Missing CellGemma cache for GSE303680: {cache_path}")
    actual_v2_sha = sha256_file(V2_BUNDLE)
    if actual_v2_sha != man["v2_bundle_sha256"]:
        raise RuntimeError(f"V2_BUNDLE SHA-256 mismatch! {actual_v2_sha} != {man['v2_bundle_sha256']}")
    cache_sha = sha256_file(cache_path)
    raw_cache = CellGemmaResponseCache.from_npz(cache_path)
    lfc_stats = summarize_lfc_distribution(raw_cache.response_tensor, raw_cache.covered_mask, threshold=0.25)
    base_op = load_v2_operator(genes, V2_BUNDLE)[0]
    aligned = align_cache_to_priors(
        raw_cache,
        base_op.priors.genes,
        base_op.priors.cytokines,
        reference_response_matrix=base_op.priors.response_matrix,
        match_rms=True,
    )
    adj_2w = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.float64)
    ctx_ctrl = EdgeContext(contact=np.ones((2, 2)), soluble=np.ones((2, 2)), cognate=np.ones((2, 2)), checkpoint_blockade=np.zeros((2, 2)))
    ctx_apd1 = EdgeContext(contact=np.ones((2, 2)), soluble=np.ones((2, 2)), cognate=np.ones((2, 2)), checkpoint_blockade=np.ones((2, 2)))
    til_modes = {k: MODES[k] for k in ("cytosig_only", "tcell_only_half", "tcell_only_full")}

    print("\n  --- GSE303680 TIL-Only CellGemma Ablation (48h Rescue, v2_full, match_rms=True) ---", flush=True)
    print(f"    cache_sha256={cache_sha} | raw_lfc_stats: rms={lfc_stats['rms']:.4f}, p50={lfc_stats['p50']:.4f}, p99={lfc_stats['p99']:.4f}, frac>0.25={lfc_stats['frac_gt_threshold']:.5f}", flush=True)
    modes_d: dict[str, Any] = {}
    for mname, (tw, cw) in til_modes.items():
        ress, effs, lips = [], [], []
        for pid in pids:
            rid = f"{pid}_ISO"
            pair_cache = slice_pair_cache(aligned, rid, rid)
            op = build_mode_operator(base_op, pair_cache, tw, cw)
            tc0 = npz[f"{pid}__tc_iso"].astype(np.float64)
            prb = make_tumor_probe(genes, float(np.sqrt(np.mean(np.square(tc0)))))
            for tg in ("CD3D", "CD3E", "CD3G", "CD247", "CD8A", "CD8B", "PDCD1", "LCK", "ZAP70"):
                if tg in g2i:
                    prb[g2i[tg]] = 0.0
            st = np.stack([prb, tc0], axis=0)
            y_c = op.rollout(st, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st, relaxation_rate=2.0, edge_context=ctx_ctrl)
            y_b = op.rollout(st, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st, relaxation_rate=2.0, edge_context=ctx_apd1)
            ress.append(score_vector(y_b[1] - y_c[1], obs_delta[pid]))
            effs.append(float(np.mean(np.abs((y_b[1] - y_c[1])[eff_idx] - obs_delta[pid][eff_idx]))))
            lips.append(float(op.estimate_feedback_lipschitz(st, adj_2w)))
        modes_d[mname] = {
            "rescue_p20": round(float(np.mean([s["p_at_20"] for s in ress])), 4),
            "rescue_dir": round(float(np.mean([s["dir_acc"] for s in ress])), 4),
            "rescue_sp": round(float(np.mean([s["spearman_nz"] for s in ress])), 4),
            "rescue_eff_mae": round(float(np.mean(effs)), 5),
            "L_fb": round(float(max(lips)), 3),
        }
        md = modes_d[mname]
        print(
            f"    [{mname:15s}] Rescue P@20={md['rescue_p20']:.3f} dir={md['rescue_dir']:.3f} sp={md['rescue_sp']:+.4f} eff_MAE={md['rescue_eff_mae']:.4f} | L_fb={md['L_fb']:.2f}",
            flush=True,
        )
    cg_rep = {"cache_sha256": cache_sha, "lfc_stats": lfc_stats, "modes": modes_d}

    return {
        "study": "GSE303680",
        "stage": "STAGE_B_REVEALED",
        "preds_npz_sha256": man["preds_npz_sha256"],
        "stage_a_qc": man["qc"],
        "outcome_cell_qc": {pid: {"n_cd8": outcomes[pid]["n_cd8"], "n_raw": outcomes[pid]["n_raw"]} for pid in pids},
        "checkpoint_sweep": sweeps_by_h,
        "cellgemma": cg_rep,
    }


def main() -> None:
    assert_modal_profile()
    man_277 = json.loads((FROZEN_DIR / "gse277569_stage_a_manifest.json").read_text(encoding="utf-8"))
    man_303 = json.loads((FROZEN_DIR / "gse303680_stage_a_manifest.json").read_text(encoding="utf-8"))
    p_277 = FROZEN_DIR / "gse277569_stage_a_preds.npz"
    p_303 = FROZEN_DIR / "gse303680_stage_a_preds.npz"

    sha_277 = sha256_file(p_277)
    sha_303 = sha256_file(p_303)
    if sha_277 != man_277["preds_npz_sha256"]:
        raise RuntimeError(f"GSE277569 SHA-256 mismatch! {sha_277} != {man_277['preds_npz_sha256']}")
    if sha_303 != man_303["preds_npz_sha256"]:
        raise RuntimeError(f"GSE303680 SHA-256 mismatch! {sha_303} != {man_303['preds_npz_sha256']}")
    print(f"SHA-256 VERIFIED GSE277569: {sha_277}", flush=True)
    print(f"SHA-256 VERIFIED GSE303680: {sha_303}", flush=True)

    npz_277 = np.load(p_277, allow_pickle=False)
    npz_303 = np.load(p_303, allow_pickle=False)
    genes_277 = [str(g) for g in npz_277["genes"].tolist()]
    genes_303 = [str(g) for g in npz_303["genes"].tolist()]

    import modal

    app = modal.App("cellduoreplay-pending-tier1-stage-b")
    image = modal.Image.debian_slim(python_version="3.13").pip_install("numpy", "scipy", "h5py")

    @app.function(image=image, timeout=600, serialized=True)
    def run_fetch(g277: list[str], g303: list[str]) -> dict:
        return fetch_tier1_outcomes_remote(g277, g303)

    print("Fetching & demultiplexing Stage-B outcomes (GSE277569 & GSE303680) on Modal...", flush=True)
    with app.run():
        outcomes = run_fetch.remote(genes_277, genes_303)

    rep_277 = eval_gse277569(npz_277, man_277, outcomes["GSE277569"], CACHE_DIR / "gse277569_parse_cache.npz")
    rep_303 = eval_gse303680(npz_303, man_303, outcomes["GSE303680"], CACHE_DIR / "gse303680_parse_cache.npz")

    REPORT_277.write_text(json.dumps(rep_277, indent=2) + "\n", encoding="utf-8")
    REPORT_303.write_text(json.dumps(rep_303, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote {REPORT_277}", flush=True)
    print(f"Wrote {REPORT_303}", flush=True)


if __name__ == "__main__":
    main()
