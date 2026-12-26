"""Phase 30 Stage-B (REVEAL): Score frozen GSE214992 two-way predictions against 16hr endpoints.

Verifies SHA-256 lock on `gse214992_stage_a_preds.npz` BEFORE scoring.
Scores BOTH sides of the co-culture across all 16 NSCLC <-> CD8+ T-cell pairs:
  - Tumor side: NSCLC_16hr[L] - NSCLC_0hr[L]
  - T-cell side (time-matched): Tcell_16hr[L] - Tcell_16hr_unmixed
  - T-cell side (vs 0h): Tcell_16hr[L] - Tcell_0hr
"""
from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_GZ = REPO_ROOT / "benchmarks" / "phase30_data" / "GSE214992_NSCLC_panel_readcounts.txt.gz"
FROZEN_DIR = REPO_ROOT / "benchmarks" / "phase30_frozen"
PREDS_NPZ = FROZEN_DIR / "gse214992_stage_a_preds.npz"
MANIFEST_JSON = FROZEN_DIR / "gse214992_stage_a_manifest.json"
REPORT_JSON = FROZEN_DIR / "gse214992_stage_b_report.json"

OBS_DE_THRESH = 1.0  # |log2(CPM+1) delta| >= 1.0 (~2-fold)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_full_log2cpm(gz_path: Path, cell_lines: list[str]) -> tuple[list[str], dict[str, np.ndarray], dict[str, np.ndarray], dict[str, np.ndarray], np.ndarray, np.ndarray]:
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as f:
        header = f.readline().rstrip("\r\n").split("\t")
        sym_idx = header.index("external_gene_id")

        tu0_col, tu16_col, tc16_col = {}, {}, {}
        tc0_col = tc16_unmix_col = None
        for i, col in enumerate(header):
            if "_NSCLC_0hr_" in col:
                tu0_col[col.split("_")[4]] = i
            elif "_NSCLC_16hr_" in col:
                tu16_col[col.split("_")[4]] = i
            elif col.startswith("5361_52_Tcell_0hr_"):
                tc0_col = i
            elif col.startswith("5361_53_Tcell_16hr_"):
                tc16_unmix_col = i
            elif "_Tcell_16hr_" in col:
                tc16_col[col.split("_")[4]] = i

        idx_list = (
            [tu0_col[l] for l in cell_lines]
            + [tu16_col[l] for l in cell_lines]
            + [tc16_col[l] for l in cell_lines]
            + [tc0_col, tc16_unmix_col]
        )
        n = len(cell_lines)
        acc: dict[str, np.ndarray] = {}
        for line in f:
            row = line.rstrip("\r\n").split("\t")
            sym = row[sym_idx].strip().upper()
            if not sym:
                continue
            vals = np.array([float(row[j]) for j in idx_list], dtype=np.float64)
            if sym not in acc:
                acc[sym] = vals
            else:
                acc[sym] += vals

    genes = sorted(acc.keys())
    mat = np.stack([acc[g] for g in genes], axis=0)  # (G, 3*n + 2)
    cpm = mat / np.maximum(mat.sum(axis=0, keepdims=True), 1.0) * 1e6
    logm = np.log2(cpm + 1.0)

    tu0 = {l: logm[:, k] for k, l in enumerate(cell_lines)}
    tu16 = {l: logm[:, n + k] for k, l in enumerate(cell_lines)}
    tc16 = {l: logm[:, 2 * n + k] for k, l in enumerate(cell_lines)}
    tc0 = logm[:, 3 * n]
    tc16_unmix = logm[:, 3 * n + 1]
    return genes, tu0, tu16, tc16, tc0, tc16_unmix


def score_vector(pred: np.ndarray, obs: np.ndarray, k: int = 20) -> dict:
    nz = np.flatnonzero(np.abs(pred) > 1e-9)
    obs_de = np.abs(obs) >= OBS_DE_THRESH
    base_rate = float(obs_de.mean()) if obs.size else 0.0
    if nz.size == 0:
        return {
            "n_pred_nz": 0,
            "p_at_20": 0.0,
            "base_rate": round(base_rate, 4),
            "enrichment_x": 0.0,
            "dir_acc": 0.0,
            "spearman_nz": 0.0,
            "pred_l2": 0.0,
        }
    order = nz[np.argsort(-np.abs(pred[nz]))]
    top = order[: min(k, order.size)]
    p_at_k = float(obs_de[top].mean())
    enrich = float(p_at_k / base_rate) if base_rate > 0 else 0.0
    dir_acc = float((np.sign(pred[top]) == np.sign(obs[top])).mean())
    sp = 0.0
    if nz.size >= 3 and np.std(pred[nz]) > 0 and np.std(obs[nz]) > 0:
        val = spearmanr(pred[nz], obs[nz]).statistic
        sp = float(val) if np.isfinite(val) else 0.0
    return {
        "n_pred_nz": int(nz.size),
        "p_at_20": round(p_at_k, 4),
        "base_rate": round(base_rate, 4),
        "enrichment_x": round(enrich, 2),
        "dir_acc": round(dir_acc, 4),
        "spearman_nz": round(sp, 4),
        "pred_l2": round(float(np.linalg.norm(pred)), 4),
    }


def summarize_arm(preds: np.ndarray, obs_list: list[np.ndarray]) -> dict:
    per = [score_vector(preds[i], obs_list[i]) for i in range(len(obs_list))]
    keys = ("n_pred_nz", "p_at_20", "base_rate", "enrichment_x", "dir_acc", "spearman_nz", "pred_l2")
    return {k: round(float(np.mean([p[k] for p in per])), 4) for k in keys}


def main() -> None:
    manifest = json.loads(MANIFEST_JSON.read_text(encoding="utf-8"))
    actual_sha = sha256_file(PREDS_NPZ)
    expected_sha = manifest["preds_npz_sha256"]
    if actual_sha != expected_sha:
        raise RuntimeError(f"SHA-256 mismatch! expected={expected_sha}, actual={actual_sha}")

    preds = np.load(PREDS_NPZ, allow_pickle=False)
    cell_lines = [str(x) for x in preds["cell_lines"]]
    genes, tu0, tu16, tc16, tc0, tc16_unmix = load_full_log2cpm(DATA_GZ, cell_lines)

    obs_tumor = [tu16[l] - tu0[l] for l in cell_lines]
    obs_tcell_16h = [tc16[l] - tc16_unmix for l in cell_lines]
    obs_tcell_0h = [tc16[l] - tc0 for l in cell_lines]

    results = {
        "tumor_16h_minus_0h": {
            "two_way": summarize_arm(preds["tumor_d_2w"], obs_tumor),
            "one_way": summarize_arm(preds["tumor_d_1w"], obs_tumor),
            "partner_swap": summarize_arm(preds["tumor_d_swap"], obs_tumor),
            "perm_mean": summarize_arm(preds["tumor_d_perm_mean"], obs_tumor),
        },
        "tcell_16h_minus_unmixed16h": {
            "two_way": summarize_arm(preds["tcell_d_2w"], obs_tcell_16h),
            "one_way": summarize_arm(preds["tcell_d_1w"], obs_tcell_16h),
            "partner_swap": summarize_arm(preds["tcell_d_swap"], obs_tcell_16h),
            "perm_mean": summarize_arm(preds["tcell_d_perm_mean"], obs_tcell_16h),
        },
        "tcell_16h_minus_0h": {
            "two_way": summarize_arm(preds["tcell_d_2w"], obs_tcell_0h),
            "one_way": summarize_arm(preds["tcell_d_1w"], obs_tcell_0h),
            "partner_swap": summarize_arm(preds["tcell_d_swap"], obs_tcell_0h),
            "perm_mean": summarize_arm(preds["tcell_d_perm_mean"], obs_tcell_0h),
        },
    }

    report = {
        "phase": "phase30",
        "study": "GSE214992",
        "stage": "STAGE_B_REVEAL",
        "preds_npz_sha256": actual_sha,
        "n_cell_lines": len(cell_lines),
        "obs_de_thresh": OBS_DE_THRESH,
        "safety": manifest["safety"],
        "results": results,
    }
    REPORT_JSON.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
