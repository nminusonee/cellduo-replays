"""Phase 32 Stage-B (REVEAL): Score frozen GSE254282 Modal predictions against 24h two-sided scRNA-seq outcomes.

Strict Zero-Leakage Protocol:
  - Verifies SHA-256 lock on `gse254282_stage_a_preds.npz` against `gse254282_stage_a_manifest.json` BEFORE scoring.
  - Demultiplexes each 24h co-culture 10x matrix into pure T-cell barcodes (`CD3D+CD3E+CD3G >= 2` & `MPO+LYZ+CD33+MNDA == 0`)
    and pure AML barcodes (`CD3D+CD3E+CD3G+CD247 == 0` & `total_UMI >= 500`), requiring >= 50 cells per side.
  - Evaluates BOTH frozen arms (`v1_baseline` and `p32_return_leg`) on BOTH sides (`AML 24h - Day 0` and `T-cell 24h - Day 0`).
"""
from __future__ import annotations

import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy.io import mmread
from scipy.stats import spearmanr

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from benchmarks.phase30_gse214992_stage_b import score_vector
from benchmarks.phase32_gse254282_stage_a import (
    AML_SAMPLES,
    DAY0_DIR,
    FROZEN_DIR,
    MANIFEST_JSON,
    PREDS_NPZ,
    TCELL_DONORS,
    load_day0_baselines,
)
from cellduoreplay.cli import TCELL_EFFECTOR_GENES

CO24_DIR = REPO_ROOT / "benchmarks" / "phase32_data" / "co24h"
REPORT_JSON = FROZEN_DIR / "gse254282_stage_b_report.json"

CO24_FILES = {
    ("PAPZCL", "LV10_072"): ("GSM8037180", "PAPZCL_24H_072"),
    ("PAPZCL", "LV10_2441"): ("GSM8037181", "PAPZCL_24H_2441"),
    ("PARCEV", "LV10_072"): ("GSM8037184", "PARCEV_24H_072"),
    ("PARCEV", "LV10_2441"): ("GSM8037185", "PARCEV_24H_2441"),
    ("PARCHW", "LV10_072"): ("GSM8037187", "PARCHW_24H_072"),
    ("PARCHW", "LV10_2441"): ("GSM8037188", "PARCHW_24H_2441"),
    ("PATISD", "LV10_072"): ("GSM8037192", "PATISD_24H_072"),
    ("PATISD", "LV10_2441"): ("GSM8037193", "PATISD_24H_2441"),
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def demux_24h_pseudobulk(dir_path: Path, gsm: str, tag: str, genes_ref: list[str]) -> tuple[np.ndarray, np.ndarray, int, int]:
    """Demultiplex 10x 24h co-culture matrix into pure AML and pure T-cell log2(CPM+1) pseudobulks."""
    feat_p = dir_path / f"{gsm}_{tag}_features.tsv.gz"
    mtx_p = dir_path / f"{gsm}_{tag}_matrix.mtx.gz"
    syms: list[str] = []
    with gzip.open(feat_p, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            parts = line.rstrip("\r\n").split("\t")
            sym = (parts[1] if len(parts) >= 2 else parts[0]).strip().upper()
            syms.append(sym)
    with gzip.open(mtx_p, "rb") as f:
        mat = mmread(f).tocsr()  # (n_feat, n_cells)

    sym_to_rows: dict[str, list[int]] = {}
    for r_i, s in enumerate(syms):
        if s:
            sym_to_rows.setdefault(s, []).append(r_i)

    def marker_sum(names: tuple[str, ...]) -> np.ndarray:
        rows = [r for nm in names for r in sym_to_rows.get(nm, ())]
        if not rows:
            return np.zeros(mat.shape[1], dtype=np.float64)
        return np.asarray(mat[rows, :].sum(axis=0)).ravel().astype(np.float64)

    total_umi = np.asarray(mat.sum(axis=0)).ravel().astype(np.float64)
    cd3_3 = marker_sum(("CD3D", "CD3E", "CD3G"))
    cd3_4 = marker_sum(("CD3D", "CD3E", "CD3G", "CD247"))
    myeloid = marker_sum(("MPO", "LYZ", "CD33", "MNDA"))

    t_mask = (total_umi >= 500.0) & (cd3_3 >= 2.0) & (myeloid == 0.0)
    a_mask = (total_umi >= 500.0) & (cd3_4 == 0.0)
    n_t = int(t_mask.sum())
    n_a = int(a_mask.sum())

    def to_log2cpm(mask: np.ndarray) -> np.ndarray:
        if not np.any(mask):
            return np.zeros(len(genes_ref), dtype=np.float64)
        rsum = np.asarray(mat[:, mask].sum(axis=1)).ravel().astype(np.float64)
        acc: dict[str, float] = {}
        for s, v in zip(syms, rsum.tolist()):
            if s:
                acc[s] = acc.get(s, 0.0) + v
        cnt = np.array([acc.get(g, 0.0) for g in genes_ref], dtype=np.float64)
        cpm = cnt / max(float(cnt.sum()), 1.0) * 1e6
        return np.log2(cpm + 1.0)

    return to_log2cpm(a_mask), to_log2cpm(t_mask), n_a, n_t


def main() -> None:
    manifest = json.loads(MANIFEST_JSON.read_text(encoding="utf-8"))
    actual_sha = sha256_file(PREDS_NPZ)
    if actual_sha != manifest["preds_npz_sha256"]:
        raise RuntimeError(f"SHA-256 mismatch! manifest={manifest['preds_npz_sha256']} actual={actual_sha}")
    print(f"SHA-256 VERIFIED: {actual_sha}", flush=True)

    genes, aml0, tc0, _ = load_day0_baselines()
    g2i = {g: i for i, g in enumerate(genes)}
    eff_idx = np.array([g2i[g] for g in TCELL_EFFECTOR_GENES if g in g2i], dtype=np.int64)
    ifng_i = g2i["IFNG"]

    npz = np.load(PREDS_NPZ, allow_pickle=False)
    pairs = [str(x) for x in npz["pairs"].tolist()]
    obs_aml: dict[str, np.ndarray] = {}
    obs_tc: dict[str, np.ndarray] = {}
    cell_qc: dict[str, dict] = {}
    for a in AML_SAMPLES:
        for t in TCELL_DONORS:
            pk = f"{a}__{t}"
            gsm, tag = CO24_FILES[(a, t)]
            a24, t24, na, nt = demux_24h_pseudobulk(CO24_DIR, gsm, tag, genes)
            obs_aml[pk] = a24 - aml0[a].astype(np.float64)
            obs_tc[pk] = t24 - tc0[t].astype(np.float64)
            cell_qc[pk] = {"n_aml": na, "n_tcell": nt}
            print(f"  Demux {pk}: n_aml={na}, n_tcell={nt}", flush=True)

    report = {
        "phase": "phase32",
        "study": "GSE254282",
        "stage": "STAGE_B_REVEALED",
        "preds_npz_sha256": actual_sha,
        "cell_qc": cell_qc,
        "arms": {},
    }

    for arm in ("v1_baseline", "p32_return_leg"):
        aml_2w = npz[f"{arm}__aml_d_2w"]
        aml_1w = npz[f"{arm}__aml_d_1w"]
        aml_sw = npz[f"{arm}__aml_d_swap"]
        aml_pm = npz[f"{arm}__aml_d_perm_mean"]
        tc_2w = npz[f"{arm}__tc_d_2w"]
        tc_1w = npz[f"{arm}__tc_d_1w"]
        tc_sw = npz[f"{arm}__tc_d_swap"]
        tc_pm = npz[f"{arm}__tc_d_perm_mean"]

        a_sc = {"2w": [], "1w": [], "swap": [], "perm": []}
        t_sc = {"2w": [], "1w": [], "swap": [], "perm": []}
        valid_pairs_a, valid_pairs_t = [], []
        pred_tc_ifng, obs_tc_ifng = [], []
        pred_tc_eff, obs_tc_eff = [], []
        max_2w_1w_a, max_2w_1w_t = [], []

        for idx, pk in enumerate(pairs):
            if cell_qc[pk]["n_aml"] >= 50:
                valid_pairs_a.append(pk)
                oa = obs_aml[pk]
                a_sc["2w"].append(score_vector(aml_2w[idx], oa))
                a_sc["1w"].append(score_vector(aml_1w[idx], oa))
                a_sc["swap"].append(score_vector(aml_sw[idx], oa))
                a_sc["perm"].append(score_vector(aml_pm[idx], oa))
                max_2w_1w_a.append(float(np.max(np.abs(aml_2w[idx] - aml_1w[idx]))))
            if cell_qc[pk]["n_tcell"] >= 50:
                valid_pairs_t.append(pk)
                ot = obs_tc[pk]
                t_sc["2w"].append(score_vector(tc_2w[idx], ot))
                t_sc["1w"].append(score_vector(tc_1w[idx], ot))
                t_sc["swap"].append(score_vector(tc_sw[idx], ot))
                t_sc["perm"].append(score_vector(tc_pm[idx], ot))
                max_2w_1w_t.append(float(np.max(np.abs(tc_2w[idx] - tc_1w[idx]))))
                pred_tc_ifng.append(float(tc_2w[idx, ifng_i]))
                obs_tc_ifng.append(float(ot[ifng_i]))
                pred_tc_eff.append(float(tc_2w[idx, eff_idx].mean()))
                obs_tc_eff.append(float(ot[eff_idx].mean()))

        def agg(lst: list[dict]) -> dict:
            if not lst:
                return {}
            return {
                k: round(float(np.mean([d[k] for d in lst])), 4)
                for k in ("p_at_20", "enrichment_x", "dir_acc", "spearman_nz", "pred_l2")
            }

        r_ifng = float(spearmanr(pred_tc_ifng, obs_tc_ifng).statistic) if len(pred_tc_ifng) >= 3 else 0.0
        r_eff = float(spearmanr(pred_tc_eff, obs_tc_eff).statistic) if len(pred_tc_eff) >= 3 else 0.0
        arm_rep = {
            "n_valid_aml": len(valid_pairs_a),
            "n_valid_tcell": len(valid_pairs_t),
            "aml": {k: agg(v) for k, v in a_sc.items()},
            "tcell": {k: agg(v) for k, v in t_sc.items()},
            "mean_max_2w_vs_1w_aml": round(float(np.mean(max_2w_1w_a)), 4) if max_2w_1w_a else 0.0,
            "mean_max_2w_vs_1w_tcell": round(float(np.mean(max_2w_1w_t)), 4) if max_2w_1w_t else 0.0,
            "cross_pair_rho_tcell_ifng": round(r_ifng, 4) if np.isfinite(r_ifng) else 0.0,
            "cross_pair_rho_tcell_eff12": round(r_eff, 4) if np.isfinite(r_eff) else 0.0,
        }
        report["arms"][arm] = arm_rep
        print(f"\n=== {arm} ===", flush=True)
        print(f"  AML   (n={arm_rep['n_valid_aml']}): 2w={arm_rep['aml']['2w']} | 1w={arm_rep['aml']['1w']} | perm={arm_rep['aml']['perm']}", flush=True)
        print(f"  Tcell (n={arm_rep['n_valid_tcell']}): 2w={arm_rep['tcell']['2w']} | 1w={arm_rep['tcell']['1w']} | perm={arm_rep['tcell']['perm']}", flush=True)
        print(f"  Feedback: max|2w-1w| AML={arm_rep['mean_max_2w_vs_1w_aml']}, Tcell={arm_rep['mean_max_2w_vs_1w_tcell']} | cross-pair rho(IFNG)={arm_rep['cross_pair_rho_tcell_ifng']:+.4f}, rho(eff12)={arm_rep['cross_pair_rho_tcell_eff12']:+.4f}", flush=True)

    REPORT_JSON.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote {REPORT_JSON}", flush=True)


if __name__ == "__main__":
    main()
