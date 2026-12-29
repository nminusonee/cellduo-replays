"""Prospective Tier-1 Stage-A (FREEZE on Modal) for PENDINGTESTS.md:
  1. GSE277569: Human Melanoma PDOTS <-> B7-H3.CAR-T +/- anti-PD-1 (24h, two-sided 10x scRNA-seq)
  2. GSE303680: Human NSCLC PDTF +/- anti-PD-1 (48h, 10x scRNA-seq, sorted CD45+CD3+ TILs)
  3. GSE345409: Human HNSCC CD39-stratified CD8+ TILs +/- anti-PD-1 (72h, bulk RNA-seq RSEM)

Strict Zero-Leakage Protocol:
  - Downloads ONLY baseline / control GSMs inside Modal:
      * GSE277569: GSM8524653 (PDOTS 0h), GSM8524655 (CAR-T 0h)
      * GSE303680: GSM9134025 (BS788 Isotype), GSM9134032 (BS786 Isotype)
      * GSE345409: GSM10002835 (CD39-neg US), GSM10002839 (CD39-med US), GSM10002843 (CD39-high US)
  - NEVER downloads or reads any co-culture or anti-PD-1 endpoint GSMs.
  - Performs full Stage-A QC (units, NaNs, integer UMI check, marker purity, endogenous TIL
    fraction, synapse gate, non-T-cell zero-leak < 1e-12, per-step contractivity).
  - Freezes v1_baseline and v2_full predictions + checkpoint_scale sweep (0.00..0.20) to
    `benchmarks/pending_tier1_frozen/{gse}_stage_a_preds.npz` + SHA-256 manifests.
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

V1_BUNDLE = REPO_ROOT / "benchmarks" / "data" / "v1_bundles" / "cellduoreplay_v1_human.npz"
V2_BUNDLE = REPO_ROOT / "benchmarks" / "data" / "v2_bundles" / "cellduoreplay_v2_human.npz"
FROZEN_DIR = REPO_ROOT / "benchmarks" / "pending_tier1_frozen"

CHK_GRID = (0.0, 0.02, 0.04, 0.06, 0.10, 0.20)
PERM_SEEDS = (401, 402, 403, 404, 405)
SWAP_COGNATE = 0.300
TAU_HOURS = 24.0


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def git_head_commit(repo_root: Path) -> str:
    try:
        return subprocess.check_output(
            ["git", "-C", str(repo_root), "rev-parse", "HEAD"],
            text=True,
            stderr=subprocess.DEVNULL,
        ).strip()
    except Exception:
        return "UNKNOWN"


def assert_modal_profile(expected: str | None = None) -> None:
    prof = os.environ.get("MODAL_PROFILE", "").strip()
    if prof != expected:
        raise RuntimeError(f"Expected MODAL_PROFILE={expected!r}, got {prof!r}. Set $env:MODAL_PROFILE = '{expected}'.")
    for k in ("MODAL_TOKEN_ID", "MODAL_TOKEN_SECRET"):
        if os.environ.get(k):
            raise RuntimeError(f"Overriding env var {k} is set; clear it before running on profile {expected!r}.")


def run_tier1_stage_a_remote(payload: dict) -> dict:
    """Download ONLY Stage-A baseline GSMs on Modal, run QC, and freeze predictions."""
    import csv
    import gzip
    import shutil
    import tempfile
    import time
    import urllib.request
    from dataclasses import replace
    from pathlib import Path

    import h5py
    import numpy as np
    from scipy.sparse import csc_matrix

    from cellduoreplay.bundle import load_v1_operator, load_v2_operator
    from simulator.pairwise_cytosig import EdgeContext, PairwiseCytoSigOperator

    tmp_dir = Path(tempfile.mkdtemp(prefix="tier1_stage_a_"))
    try:
        return _run_tier1_stage_a_body(payload, tmp_dir)
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


def _run_tier1_stage_a_body(payload: dict, tmp_dir: Path) -> dict:
    import csv
    import gzip
    import time
    import urllib.request
    from dataclasses import replace

    import h5py
    import numpy as np
    from scipy.sparse import csc_matrix

    from cellduoreplay.bundle import load_v1_operator, load_v2_operator
    from simulator.pairwise_cytosig import EdgeContext, PairwiseCytoSigOperator

    v1_p = tmp_dir / "v1_human.npz"
    v2_p = tmp_dir / "v2_human.npz"
    v1_p.write_bytes(payload["v1_bytes"])
    v2_p.write_bytes(payload["v2_bytes"])

    def fetch(url: str, name: str, timeout: int = 90, max_retries: int = 3) -> Path:
        dst = tmp_dir / name
        last_err: Exception | None = None
        for attempt in range(max_retries):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "CellduoReplay/1.0"})
                with urllib.request.urlopen(req, timeout=timeout) as resp, dst.open("wb") as fh:
                    while chunk := resp.read(1 << 20):
                        fh.write(chunk)
                if dst.stat().st_size == 0:
                    raise RuntimeError(f"Downloaded empty file from {url}")
                return dst
            except Exception as exc:
                last_err = exc
                if attempt + 1 < max_retries:
                    time.sleep(2.0 ** attempt)
        raise RuntimeError(f"Failed to download {url} after {max_retries} attempts: {last_err}")

    def read_10x_h5(h5_path: Path):
        with h5py.File(h5_path, "r") as hf:
            grp = hf["matrix"]
            data = grp["data"][:]
            indices = grp["indices"][:]
            indptr = grp["indptr"][:]
            shape = tuple(int(x) for x in grp["shape"][:])
            feat_names = [g.decode("utf-8").strip().upper() for g in grp["features"]["name"][:]]
            if "feature_type" in grp["features"]:
                feat_types = [t.decode("utf-8") for t in grp["features"]["feature_type"][:]]
            else:
                feat_types = ["Gene Expression"] * len(feat_names)
        mat = csc_matrix((data, indices, indptr), shape=shape)
        gex_rows = np.array([i for i, t in enumerate(feat_types) if t == "Gene Expression"], dtype=np.int64)
        sub = mat[gex_rows, :].tocsr()
        gex_syms = [feat_names[i] for i in gex_rows.tolist()]
        d_arr = np.asarray(sub.data, dtype=np.float64)
        qc = {
            "n_features_total": int(shape[0]),
            "n_gex_features": int(len(gex_syms)),
            "n_cells_raw": int(shape[1]),
            "feature_types": sorted(set(feat_types)),
            "n_nans": int(np.isnan(d_arr).sum()),
            "min_val": float(d_arr.min()) if d_arr.size else 0.0,
            "max_val": float(d_arr.max()) if d_arr.size else 0.0,
            "is_integer_umi": bool(np.all(np.floor(d_arr) == d_arr)) if d_arr.size else True,
        }
        return sub, gex_syms, qc

    def marker_sums(sub, gex_syms, names: tuple[str, ...]) -> np.ndarray:
        sym_to_rows: dict[str, list[int]] = {}
        for idx, s in enumerate(gex_syms):
            if s:
                sym_to_rows.setdefault(s, []).append(idx)
        rows = [r for nm in names for r in sym_to_rows.get(nm, ())]
        if not rows:
            return np.zeros(sub.shape[1], dtype=np.float64)
        return np.asarray(sub[rows, :].sum(axis=0)).ravel().astype(np.float64)

    def pseudobulk_log2cpm(sub, gex_syms, mask: np.ndarray, ref_genes: list[str] | None = None):
        if not np.any(mask):
            raise RuntimeError("Empty lineage mask in Stage-A pseudobulk_log2cpm; failing closed.")
        rsum = np.asarray(sub[:, mask].sum(axis=1)).ravel().astype(np.float64)
        acc: dict[str, float] = {}
        for s, v in zip(gex_syms, rsum.tolist()):
            if s:
                acc[s] = acc.get(s, 0.0) + v
        gs = ref_genes if ref_genes is not None else sorted(acc.keys())
        cnt = np.array([acc.get(g, 0.0) for g in gs], dtype=np.float64)
        lib = float(cnt.sum())
        cpm = cnt / max(lib, 1.0) * 1e6
        return gs, np.log2(cpm + 1.0), lib

    def make_tumor_probe(genes: list[str], rms_ref: float) -> np.ndarray:
        """Physiological non-T-cell tumor probe with TCR/T-cell markers explicitly zeroed (g(probe<-TC)==0)."""
        g2i = {g: i for i, g in enumerate(genes)}
        probe = np.full(len(genes), 0.1 * rms_ref, dtype=np.float64)
        for g in ("CD3D", "CD3E", "CD3G", "CD247", "CD8A", "CD8B", "PDCD1", "LCK", "ZAP70"):
            if g in g2i:
                probe[g2i[g]] = 0.0
        for g in ("B2M", "HLA-A", "HLA-B", "HLA-C", "TAPBP", "ICAM1", "CD274", "PDCD1LG2", "TGFB1", "TGFB2"):
            if g in g2i:
                probe[g2i[g]] = 2.0 * rms_ref
        return probe

    def pick_markers(genes: list[str], vec: np.ndarray, names: tuple[str, ...]) -> dict[str, float]:
        g2i = {g: i for i, g in enumerate(genes)}
        return {nm: round(float(vec[g2i[nm]]), 3) if nm in g2i else -1.0 for nm in names}

    chk_grid = [float(c) for c in payload["chk_grid"]]
    perm_seeds = [int(s) for s in payload["perm_seeds"]]
    swap_cog = float(payload["swap_cognate"])
    tau = float(payload["tau_hours"])

    adj_2w = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.float64)
    adj_1w_0 = np.array([[0.0, 1.0], [0.0, 0.0]], dtype=np.float64)
    adj_1w_1 = np.array([[0.0, 0.0], [1.0, 0.0]], dtype=np.float64)
    adj_0 = np.zeros((2, 2), dtype=np.float64)
    ctx_ctrl = EdgeContext(contact=np.ones((2, 2)), soluble=np.ones((2, 2)), cognate=np.ones((2, 2)), checkpoint_blockade=np.zeros((2, 2)))
    ctx_apd1 = EdgeContext(contact=np.ones((2, 2)), soluble=np.ones((2, 2)), cognate=np.ones((2, 2)), checkpoint_blockade=np.ones((2, 2)))
    ctx_swap = EdgeContext(contact=np.ones((2, 2)), soluble=np.ones((2, 2)), cognate=np.full((2, 2), swap_cog), checkpoint_blockade=np.zeros((2, 2)))

    out_all: dict[str, dict] = {}

    # =========================================================================
    # 1. GSE277569 (Melanoma PDOTS 0h + B7-H3.CAR-T 0h)
    # =========================================================================
    print("[Stage-A] Processing GSE277569 (0h baselines ONLY)...", flush=True)
    p_pdots = fetch(
        "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8524nnn/GSM8524653/suppl/"
        "GSM8524653_10214B_filtered_feature_bc_matrix.h5",
        "GSM8524653_PDOTS_0h.h5",
    )
    p_cart = fetch(
        "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8524nnn/GSM8524655/suppl/"
        "GSM8524655_CARTB_filtered_feature_bc_matrix.h5",
        "GSM8524655_CART_0h.h5",
    )
    sub_pd, syms_pd, qc_pd = read_10x_h5(p_pdots)
    sub_ct, syms_ct, qc_ct = read_10x_h5(p_cart)

    # PDOTS 0h demux: check endogenous TIL fraction vs pure melanoma
    umi_pd = np.asarray(sub_pd.sum(axis=0)).ravel().astype(np.float64)
    ptprc_pd = marker_sums(sub_pd, syms_pd, ("PTPRC",))
    cd3_pd = marker_sums(sub_pd, syms_pd, ("CD3D", "CD3E", "CD3G"))
    cd8_pd = marker_sums(sub_pd, syms_pd, ("CD8A", "CD8B"))
    mel_pd = marker_sums(sub_pd, syms_pd, ("MLANA", "PMEL", "MITF", "DCT", "TYRP1"))

    mel_0_mask = (umi_pd >= 500.0) & (ptprc_pd == 0.0) & (cd3_pd == 0.0) & (cd8_pd == 0.0) & (mel_pd >= 2.0)
    endog_cd3_mask = (umi_pd >= 500.0) & (cd3_pd >= 2.0)
    endog_cd45_mask = (umi_pd >= 500.0) & (ptprc_pd >= 2.0)

    # CAR-T 0h demux: pure CD8+ CAR-T (and check CD4+ fraction)
    umi_ct = np.asarray(sub_ct.sum(axis=0)).ravel().astype(np.float64)
    cd3_ct = marker_sums(sub_ct, syms_ct, ("CD3D", "CD3E", "CD3G"))
    cd8_ct = marker_sums(sub_ct, syms_ct, ("CD8A", "CD8B"))
    cd4_ct = marker_sums(sub_ct, syms_ct, ("CD4",))
    mel_ct = marker_sums(sub_ct, syms_ct, ("MLANA", "PMEL", "MITF", "DCT", "TYRP1"))
    cd8_0_mask = (umi_ct >= 500.0) & (cd3_ct >= 2.0) & (cd8_ct >= 1.0) & (cd4_ct == 0.0) & (mel_ct == 0.0)
    cd4_0_mask = (umi_ct >= 500.0) & (cd3_ct >= 2.0) & (cd4_ct >= 1.0) & (cd8_ct == 0.0)
    all_t_0_mask = (umi_ct >= 500.0) & (cd3_ct >= 2.0) & (mel_ct == 0.0)

    genes_277, mel_0, lib_mel_0 = pseudobulk_log2cpm(sub_pd, syms_pd, mel_0_mask)
    _, tc_0, lib_tc_0 = pseudobulk_log2cpm(sub_ct, syms_ct, cd8_0_mask, ref_genes=genes_277)

    op_v1 = load_v1_operator(genes_277, v1_p)[0]
    op_v2 = load_v2_operator(genes_277, v2_p)[0]

    # Gate & zero-leak check
    s_mel = float(np.sqrt(np.mean(np.square(mel_0))))
    s_tc = float(np.sqrt(np.mean(np.square(tc_0))))
    g_tc_from_mel = float(op_v2._compute_synapse_gate(tc_0, mel_0, s_tc, s_mel, contact=1.0, cognate=1.0, dose=1.0))
    g_mel_from_tc = float(op_v2._compute_synapse_gate(mel_0, tc_0, s_mel, s_tc, contact=1.0, cognate=1.0, dose=1.0))
    st_nt = np.stack([mel_0, mel_0], axis=0)
    op_v2_off = PairwiseCytoSigOperator(op_v2.priors, replace(op_v2.config, synapse_activation_mode="none"))
    mel_leak = float(np.max(np.abs(
        op_v2.rollout(st_nt, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st_nt, relaxation_rate=1.0, edge_context=ctx_ctrl)
        - op_v2_off.rollout(st_nt, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st_nt, relaxation_rate=1.0, edge_context=ctx_ctrl)
    )))

    st0 = np.stack([mel_0, tc_0], axis=0)
    rate_24 = 24.0 / tau
    arrays_277: dict[str, np.ndarray] = {
        "genes": np.asarray(genes_277, dtype=str),
        "mel_0": mel_0.astype(np.float32),
        "tc_0": tc_0.astype(np.float32),
    }
    stab_277: dict[str, dict] = {}
    for arm_name, op in (("v1_baseline", op_v1), ("v2_full", op_v2)):
        for k in (4, 8):
            y_cb = op.rollout(st0, adj_0, n_steps=k, dt=1.0, homeostatic_targets=st0, relaxation_rate=rate_24, edge_context=ctx_ctrl)
            y_2w = op.rollout(st0, adj_2w, n_steps=k, dt=1.0, homeostatic_targets=st0, relaxation_rate=rate_24, edge_context=ctx_ctrl)
            y_1m = op.rollout(st0, adj_1w_0, n_steps=k, dt=1.0, homeostatic_targets=st0, relaxation_rate=rate_24, edge_context=ctx_ctrl)
            y_1t = op.rollout(st0, adj_1w_1, n_steps=k, dt=1.0, homeostatic_targets=st0, relaxation_rate=rate_24, edge_context=ctx_ctrl)
            y_sw = op.rollout(st0, adj_2w, n_steps=k, dt=1.0, homeostatic_targets=st0, relaxation_rate=rate_24, edge_context=ctx_swap)
            y_pd1 = op.rollout(st0, adj_2w, n_steps=k, dt=1.0, homeostatic_targets=st0, relaxation_rate=rate_24, edge_context=ctx_apd1)
            arrays_277[f"{arm_name}__k{k}__mel_2w"] = (y_2w[0] - y_cb[0]).astype(np.float32)
            arrays_277[f"{arm_name}__k{k}__mel_1w"] = (y_1m[0] - y_cb[0]).astype(np.float32)
            arrays_277[f"{arm_name}__k{k}__mel_sw"] = (y_sw[0] - y_cb[0]).astype(np.float32)
            arrays_277[f"{arm_name}__k{k}__mel_apd1"] = (y_pd1[0] - y_cb[0]).astype(np.float32)
            arrays_277[f"{arm_name}__k{k}__tc_2w"] = (y_2w[1] - y_cb[1]).astype(np.float32)
            arrays_277[f"{arm_name}__k{k}__tc_1w"] = (y_1t[1] - y_cb[1]).astype(np.float32)
            arrays_277[f"{arm_name}__k{k}__tc_sw"] = (y_sw[1] - y_cb[1]).astype(np.float32)
            arrays_277[f"{arm_name}__k{k}__tc_apd1"] = (y_pd1[1] - y_cb[1]).astype(np.float32)
            arrays_277[f"{arm_name}__k{k}__tc_rescue"] = (y_pd1[1] - y_2w[1]).astype(np.float32)
            arrays_277[f"{arm_name}__k{k}__mel_cb"] = y_cb[0].astype(np.float32)
            arrays_277[f"{arm_name}__k{k}__tc_cb"] = y_cb[1].astype(np.float32)

        # 5-seed sender_perm at k=4
        pm_m = np.zeros_like(mel_0)
        pm_t = np.zeros_like(tc_0)
        y_cb4 = op.rollout(st0, adj_0, n_steps=4, dt=1.0, homeostatic_targets=st0, relaxation_rate=rate_24, edge_context=ctx_ctrl)
        for sd in perm_seeds:
            rng = np.random.default_rng(sd)
            st_pt = np.stack([mel_0, tc_0[rng.permutation(len(genes_277))]], axis=0)
            st_pm = np.stack([mel_0[rng.permutation(len(genes_277))], tc_0], axis=0)
            ym = op.rollout(st_pt, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st_pt, relaxation_rate=rate_24, edge_context=ctx_ctrl)
            yt = op.rollout(st_pm, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st_pm, relaxation_rate=rate_24, edge_context=ctx_ctrl)
            pm_m += (ym[0] - y_cb4[0]) / len(perm_seeds)
            pm_t += (yt[1] - y_cb4[1]) / len(perm_seeds)
        arrays_277[f"{arm_name}__k4__mel_perm"] = pm_m.astype(np.float32)
        arrays_277[f"{arm_name}__k4__tc_perm"] = pm_t.astype(np.float32)

        stb = op.check_rollout_stability(st0, adj_2w, n_steps=8, dt=1.0, homeostatic_targets=st0, relaxation_rate=rate_24, edge_context=ctx_ctrl)
        stab_277[arm_name] = {
            "contractive": bool(stb["contractive"]),
            "max_rho_off": float(stb["max_rho_off"]),
            "max_real_eig_total": float(stb["max_real_eig_total"]),
        }

    # Checkpoint scale sweep on v2_full (k=4, 24h)
    for chk in chk_grid:
        op_c = PairwiseCytoSigOperator(replace(op_v2.priors, checkpoint_scale=chk), op_v2.config)
        y_c = op_c.rollout(st0, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st0, relaxation_rate=rate_24, edge_context=ctx_ctrl)
        y_b = op_c.rollout(st0, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st0, relaxation_rate=rate_24, edge_context=ctx_apd1)
        arrays_277[f"chk_{chk:.2f}__tc_rescue"] = (y_b[1] - y_c[1]).astype(np.float32)

    out_all["GSE277569"] = {
        "arrays": arrays_277,
        "qc": {
            "pdots_0h_h5": qc_pd,
            "cart_0h_h5": qc_ct,
            "n_mel_0h": int(mel_0_mask.sum()),
            "n_endog_cd3_in_pdots_0h": int(endog_cd3_mask.sum()),
            "n_endog_cd45_in_pdots_0h": int(endog_cd45_mask.sum()),
            "endog_cd3_frac_in_pdots_0h": round(float(endog_cd3_mask.sum()) / max(int((umi_pd >= 500.0).sum()), 1), 4),
            "n_cart_cd8_0h": int(cd8_0_mask.sum()),
            "n_cart_cd4_0h": int(cd4_0_mask.sum()),
            "n_cart_all_cd3_0h": int(all_t_0_mask.sum()),
            "lib_mel_0h": float(lib_mel_0),
            "lib_cart_cd8_0h": float(lib_tc_0),
            "mel_0h_markers": pick_markers(genes_277, mel_0, ("MLANA", "PMEL", "MITF", "CD276", "CD274", "PDCD1LG2", "TGFB1", "B2M", "HLA-A", "CD3D", "CD8A", "PTPRC")),
            "cart_cd8_0h_markers": pick_markers(genes_277, tc_0, ("CD3D", "CD3E", "CD8A", "CD8B", "CD4", "PDCD1", "IFNG", "GZMB", "PRF1", "NKG7", "MLANA", "PMEL")),
            "gate_tc_from_mel": g_tc_from_mel,
            "gate_mel_from_tc": g_mel_from_tc,
            "mel_non_tcell_leak": mel_leak,
            "stability": stab_277,
        },
    }

    # =========================================================================
    # 2. GSE303680 (NSCLC PDTF 48h Isotype controls: BS788 & BS786)
    # =========================================================================
    print("[Stage-A] Processing GSE303680 (Isotype controls ONLY)...", flush=True)
    p_788 = fetch(
        "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9134nnn/GSM9134025/suppl/"
        "GSM9134025_BS788_DP47_feature_bc_matrix.h5",
        "GSM9134025_BS788_Iso.h5",
    )
    p_786 = fetch(
        "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9134nnn/GSM9134032/suppl/"
        "GSM9134032_BS786_DP47_feature_bc_matrix.h5",
        "GSM9134032_BS786_Iso.h5",
    )
    iso_files = {"BS788": p_788, "BS786": p_786}
    genes_303: list[str] | None = None
    tc_303: dict[str, np.ndarray] = {}
    qc_303: dict[str, dict] = {}
    for pid, fp in iso_files.items():
        sub_i, syms_i, qci = read_10x_h5(fp)
        umi = np.asarray(sub_i.sum(axis=0)).ravel().astype(np.float64)
        cd3 = marker_sums(sub_i, syms_i, ("CD3D", "CD3E", "CD3G"))
        cd8 = marker_sums(sub_i, syms_i, ("CD8A", "CD8B"))
        cd4 = marker_sums(sub_i, syms_i, ("CD4",))
        b_m = marker_sums(sub_i, syms_i, ("MS4A1", "CD19"))
        mye = marker_sums(sub_i, syms_i, ("CD14", "LYZ"))
        epi = marker_sums(sub_i, syms_i, ("EPCAM", "KRT8", "KRT18"))
        cd8_mask = (umi >= 500.0) & (cd3 >= 2.0) & (cd8 >= 1.0) & (cd4 == 0.0) & (b_m == 0.0) & (mye == 0.0) & (epi == 0.0)
        gs_i, vec_i, lib_i = pseudobulk_log2cpm(sub_i, syms_i, cd8_mask, ref_genes=genes_303)
        if genes_303 is None:
            genes_303 = gs_i
        tc_303[pid] = vec_i
        qc_303[pid] = {
            "h5": qci,
            "n_cd8_pure": int(cd8_mask.sum()),
            "n_cd3_total": int(((umi >= 500.0) & (cd3 >= 2.0)).sum()),
            "lib_cd8": float(lib_i),
            "markers": pick_markers(genes_303, vec_i, ("CD3D", "CD3E", "CD8A", "CD8B", "CD4", "CD14", "MS4A1", "EPCAM", "PDCD1", "ENTPD1", "IFNG", "GZMB", "PRF1")),
        }

    assert genes_303 is not None
    op_v1_303 = load_v1_operator(genes_303, v1_p)[0]
    op_v2_303 = load_v2_operator(genes_303, v2_p)[0]
    arrays_303: dict[str, np.ndarray] = {"genes": np.asarray(genes_303, dtype=str)}
    for pid, vec in tc_303.items():
        arrays_303[f"{pid}__tc_iso"] = vec.astype(np.float32)
        s_tc = float(np.sqrt(np.mean(np.square(vec))))
        prb = make_tumor_probe(genes_303, s_tc)
        s_prb = float(np.sqrt(np.mean(np.square(prb))))
        qc_303[pid]["gate_tc_from_probe"] = float(op_v2_303._compute_synapse_gate(vec, prb, s_tc, s_prb, contact=1.0, cognate=1.0, dose=1.0))
        qc_303[pid]["gate_probe_from_tc"] = float(op_v2_303._compute_synapse_gate(prb, vec, s_prb, s_tc, contact=1.0, cognate=1.0, dose=1.0))
        st = np.stack([prb, vec], axis=0)
        for h_tag, rate in (("24h", 1.0), ("48h", 2.0)):
            for chk in chk_grid:
                op_c = PairwiseCytoSigOperator(replace(op_v2_303.priors, checkpoint_scale=chk), op_v2_303.config)
                y_c = op_c.rollout(st, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st, relaxation_rate=rate, edge_context=ctx_ctrl)
                y_b = op_c.rollout(st, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st, relaxation_rate=rate, edge_context=ctx_apd1)
                arrays_303[f"{pid}__{h_tag}__chk_{chk:.2f}__tc_rescue"] = (y_b[1] - y_c[1]).astype(np.float32)
                if abs(chk - 0.06) < 1e-9:
                    y_cb = op_c.rollout(st, adj_0, n_steps=4, dt=1.0, homeostatic_targets=st, relaxation_rate=rate, edge_context=ctx_ctrl)
                    arrays_303[f"{pid}__{h_tag}__v2__tc_act"] = (y_b[1] - y_cb[1]).astype(np.float32)
        stb = op_v2_303.check_rollout_stability(st, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st, relaxation_rate=2.0, edge_context=ctx_ctrl)
        qc_303[pid]["stability_48h"] = {
            "contractive": bool(stb["contractive"]),
            "max_rho_off": float(stb["max_rho_off"]),
        }

    out_all["GSE303680"] = {"arrays": arrays_303, "qc": qc_303}

    # =========================================================================
    # 3. GSE345409 (HNSCC CD39-stratified CD8+ TILs 72h untreated controls)
    # =========================================================================
    print("[Stage-A] Processing GSE345409 (Untreated CD39-neg/med/high ONLY)...", flush=True)
    rsem_urls = {
        "CD39_neg": "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM10002nnn/GSM10002835/suppl/GSM10002835_Tcell_N_US_hg38_rsem.genes.results.gz",
        "CD39_med": "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM10002nnn/GSM10002839/suppl/GSM10002839_Tcell_M_US_hg38_rsem.genes.results.gz",
        "CD39_high": "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM10002nnn/GSM10002843/suppl/GSM10002843_Tcell_H_US_hg38_rsem.genes.results.gz",
    }
    genes_345: list[str] | None = None
    tc_345: dict[str, np.ndarray] = {}
    qc_345: dict[str, dict] = {}
    for stratum, url in rsem_urls.items():
        fp = fetch(url, f"GSE345409_{stratum}_US.gz")
        acc: dict[str, float] = {}
        n_nans = 0
        min_v = float("inf")
        max_v = float("-inf")
        with gzip.open(fp, "rt", encoding="utf-8", errors="replace") as f:
            r = csv.DictReader(f, delimiter="\t")
            for row in r:
                g = row["gene_id"].strip().upper()
                v = float(row["expected_count"])
                if np.isnan(v):
                    n_nans += 1
                    continue
                min_v = min(min_v, v)
                max_v = max(max_v, v)
                if g:
                    acc[g] = acc.get(g, 0.0) + v
        if genes_345 is None:
            genes_345 = sorted(acc.keys())
        cnt = np.array([acc.get(g, 0.0) for g in genes_345], dtype=np.float64)
        lib = float(cnt.sum())
        vec = np.log2(cnt / max(lib, 1.0) * 1e6 + 1.0)
        tc_345[stratum] = vec
        qc_345[stratum] = {
            "n_genes": len(genes_345),
            "n_nans": n_nans,
            "min_expected_count": min_v,
            "max_expected_count": max_v,
            "lib_expected_count": lib,
            "markers": pick_markers(genes_345, vec, ("CD3D", "CD3E", "CD8A", "CD8B", "CD4", "CD14", "MS4A1", "CD19", "ENTPD1", "PDCD1", "HAVCR2", "LAG3", "IFNG", "GZMB", "PRF1")),
        }

    assert genes_345 is not None
    op_v2_345 = load_v2_operator(genes_345, v2_p)[0]
    arrays_345: dict[str, np.ndarray] = {"genes": np.asarray(genes_345, dtype=str)}
    for stratum, vec in tc_345.items():
        arrays_345[f"{stratum}__tc_us"] = vec.astype(np.float32)
        s_tc = float(np.sqrt(np.mean(np.square(vec))))
        prb = make_tumor_probe(genes_345, s_tc)
        s_prb = float(np.sqrt(np.mean(np.square(prb))))
        qc_345[stratum]["gate_tc_from_probe"] = float(op_v2_345._compute_synapse_gate(vec, prb, s_tc, s_prb, contact=1.0, cognate=1.0, dose=1.0))
        qc_345[stratum]["gate_probe_from_tc"] = float(op_v2_345._compute_synapse_gate(prb, vec, s_prb, s_tc, contact=1.0, cognate=1.0, dose=1.0))
        st = np.stack([prb, vec], axis=0)
        for h_tag, rate in (("24h", 1.0), ("72h", 3.0)):
            for chk in chk_grid:
                op_c = PairwiseCytoSigOperator(replace(op_v2_345.priors, checkpoint_scale=chk), op_v2_345.config)
                y_c = op_c.rollout(st, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st, relaxation_rate=rate, edge_context=ctx_ctrl)
                y_b = op_c.rollout(st, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st, relaxation_rate=rate, edge_context=ctx_apd1)
                arrays_345[f"{stratum}__{h_tag}__chk_{chk:.2f}__tc_rescue"] = (y_b[1] - y_c[1]).astype(np.float32)
                if abs(chk - 0.06) < 1e-9:
                    y_cb = op_c.rollout(st, adj_0, n_steps=4, dt=1.0, homeostatic_targets=st, relaxation_rate=rate, edge_context=ctx_ctrl)
                    arrays_345[f"{stratum}__{h_tag}__v2__tc_act"] = (y_b[1] - y_cb[1]).astype(np.float32)
        stb = op_v2_345.check_rollout_stability(st, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st, relaxation_rate=3.0, edge_context=ctx_ctrl)
        qc_345[stratum]["stability_72h"] = {
            "contractive": bool(stb["contractive"]),
            "max_rho_off": float(stb["max_rho_off"]),
        }

    out_all["GSE345409"] = {"arrays": arrays_345, "qc": qc_345}
    return out_all


def main() -> None:
    assert_modal_profile()
    payload = {
        "v1_bytes": V1_BUNDLE.read_bytes(),
        "v2_bytes": V2_BUNDLE.read_bytes(),
        "chk_grid": list(CHK_GRID),
        "perm_seeds": list(PERM_SEEDS),
        "swap_cognate": SWAP_COGNATE,
        "tau_hours": TAU_HOURS,
    }

    import modal

    app = modal.App("cellduoreplay-pending-tier1-stage-a")
    image = (
        modal.Image.debian_slim(python_version="3.13")
        .pip_install("numpy", "scipy", "h5py")
        .add_local_dir(str(REPO_ROOT / "simulator"), remote_path="/root/simulator")
        .add_local_dir(str(REPO_ROOT / "cellduoreplay"), remote_path="/root/cellduoreplay")
    )

    @app.function(image=image, timeout=900, serialized=True)
    def run_remote(p: dict) -> dict:
        import sys
        if "/root" not in sys.path:
            sys.path.insert(0, "/root")
        return run_tier1_stage_a_remote(p)

    print("Submitting Tier-1 (GSE277569, GSE303680, GSE345409) Stage-A QC & Freeze to Modal...", flush=True)
    with app.run():
        res = run_remote.remote(payload)

    FROZEN_DIR.mkdir(parents=True, exist_ok=True)
    v1_sha = sha256_file(V1_BUNDLE)
    v2_sha = sha256_file(V2_BUNDLE)
    code_sha = sha256_file(Path(__file__).resolve())
    git_commit = git_head_commit(REPO_ROOT)
    utc_now = datetime.now(timezone.utc).isoformat()

    for gse, data in res.items():
        npz_path = FROZEN_DIR / f"{gse.lower()}_stage_a_preds.npz"
        man_path = FROZEN_DIR / f"{gse.lower()}_stage_a_manifest.json"
        np.savez_compressed(npz_path, **data["arrays"])
        p_sha = sha256_file(npz_path)
        manifest = {
            "study": gse,
            "stage": "STAGE_A_FROZEN",
            "execution": "modal",
            "timestamp_utc": utc_now,
            "git_commit": git_commit,
            "code_sha256": code_sha,
            "v1_bundle_sha256": v1_sha,
            "v2_bundle_sha256": v2_sha,
            "preds_npz_sha256": p_sha,
            "n_genes": int(len(data["arrays"]["genes"])),
            "qc": data["qc"],
        }
        man_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        print(f"\n=== FROZEN {gse} ===", flush=True)
        print(f"  NPZ: {npz_path} | SHA-256: {p_sha}", flush=True)
        print(json.dumps(data["qc"], indent=2), flush=True)


if __name__ == "__main__":
    main()
