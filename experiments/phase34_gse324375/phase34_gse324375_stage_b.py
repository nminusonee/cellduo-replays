"""Phase 34 Stage-B (REVEAL on Modal): Score frozen GSE324375 chained multi-step predictions against 12h & 48h outcomes.

Strict Zero-Leakage Protocol:
  - Verifies SHA-256 lock on `gse324375_stage_a_preds.npz` against `gse324375_stage_a_manifest.json` BEFORE opening outcomes.
  - Fetches unmultiplexed 12h & 48h outcomes on Modal:
      * GSM9574602 (relevant peptide 12h)
      * GSM9574603 (relevant peptide 48h)
      * GSM9574604 (irrelevant peptide 12h)
      * GSM9574605 (irrelevant peptide 48h)
  - Demultiplexes pure B16.F10 melanoma and pure CD8+ T cells using the exact Stage-A lineage marker rules.
  - Scores BOTH `v1_baseline` and `v2_full` across chained step counts `k = 1, 2, 4, 8, 16` at 12h and 48h:
      1. Bounded iterative error curve (`full_mae_ratio` vs `cb_only` across `k = 1..16` and `12h -> 48h`)
      2. Q1 triage (`P@20`, `enrichment_x`, `dir_acc`, `spearman_nz`) vs `one_way`, `partner_swap`, `perm_mean`
      3. Two-way vs one-way lift from 12h to 48h
      4. Cognate specificity (`relevant - irrelevant` contrast at 12h & 48h).
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from benchmarks.phase30_gse214992_stage_b import score_vector
from benchmarks.phase34_gse324375_stage_a import (
    FROZEN_DIR,
    MANIFEST_JSON,
    PREDS_NPZ,
    STEP_COUNTS,
)

REPORT_JSON = FROZEN_DIR / "gse324375_stage_b_report.json"

OUTCOME_URLS = {
    "rel_12h": (
        "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9574nnn/GSM9574602/suppl/"
        "GSM9574602_Masopust_054_A_GEX_filtered_feature_bc_matrix.h5"
    ),
    "rel_48h": (
        "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9574nnn/GSM9574603/suppl/"
        "GSM9574603_Masopust_054_B_GEX_filtered_feature_bc_matrix.h5"
    ),
    "irr_12h": (
        "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9574nnn/GSM9574604/suppl/"
        "GSM9574604_Masopust_054_C_GEX_filtered_feature_bc_matrix.h5"
    ),
    "irr_48h": (
        "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9574nnn/GSM9574605/suppl/"
        "GSM9574605_Masopust_054_D_GEX_filtered_feature_bc_matrix.h5"
    ),
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_outcomes_remote(genes_ref: list[str]) -> dict:
    """Download 12h & 48h H5 outcome matrices on Modal and demultiplex B16 + CD8+ T pseudobulks."""
    import tempfile
    import urllib.request
    from pathlib import Path
    import h5py
    import numpy as np
    from scipy.sparse import csc_matrix

    tmp_dir = Path(tempfile.mkdtemp(prefix="p34_stage_b_"))
    out = {}
    for key, url in OUTCOME_URLS.items():
        h5p = tmp_dir / f"{key}.h5"
        urllib.request.urlretrieve(url, h5p)
        with h5py.File(h5p, "r") as hf:
            grp = hf["matrix"]
            mat = csc_matrix(
                (grp["data"][:], grp["indices"][:], grp["indptr"][:]),
                shape=tuple(grp["shape"][:]),
            )
            feat_names = [g.decode("utf-8").strip().upper() for g in grp["features"]["name"][:]]
            feat_types = [t.decode("utf-8") for t in grp["features"]["feature_type"][:]]

        gex_rows = np.array([i for i, t in enumerate(feat_types) if t == "Gene Expression"], dtype=np.int64)
        sub = mat[gex_rows, :].tocsr()
        gex_syms = [feat_names[i] for i in gex_rows.tolist()]
        sym_to_rows: dict[str, list[int]] = {}
        for idx, s in enumerate(gex_syms):
            if s:
                sym_to_rows.setdefault(s, []).append(idx)

        def msum(names: tuple[str, ...]) -> np.ndarray:
            rows = [r for nm in names for r in sym_to_rows.get(nm, ())]
            if not rows:
                return np.zeros(sub.shape[1], dtype=np.float64)
            return np.asarray(sub[rows, :].sum(axis=0)).ravel().astype(np.float64)

        tot_umi = np.asarray(sub.sum(axis=0)).ravel().astype(np.float64)
        cd3 = msum(("CD3D", "CD3E", "CD3G"))
        cd8 = msum(("CD8A", "CD8B1"))
        ptprc = msum(("PTPRC",))
        mel = msum(("MLANA", "PMEL", "DCT", "TYRP1"))

        t_mask = (tot_umi >= 500.0) & (cd3 >= 2.0) & (cd8 >= 1.0) & (mel == 0.0)
        b16_mask = (tot_umi >= 500.0) & (ptprc == 0.0) & (cd3 == 0.0) & (mel >= 2.0)

        def to_log2cpm(mask: np.ndarray) -> np.ndarray:
            if not np.any(mask):
                return np.zeros(len(genes_ref), dtype=np.float32)
            rsum = np.asarray(sub[:, mask].sum(axis=1)).ravel().astype(np.float64)
            acc: dict[str, float] = {}
            for s, v in zip(gex_syms, rsum.tolist()):
                if s:
                    acc[s] = acc.get(s, 0.0) + v
            cnt = np.array([acc.get(g, 0.0) for g in genes_ref], dtype=np.float64)
            cpm = cnt / max(float(cnt.sum()), 1.0) * 1e6
            return np.log2(cpm + 1.0).astype(np.float32)

        out[key] = {
            "b16": to_log2cpm(b16_mask),
            "tc": to_log2cpm(t_mask),
            "n_b16": int(b16_mask.sum()),
            "n_tc": int(t_mask.sum()),
        }
    return out


def main() -> None:
    manifest = json.loads(MANIFEST_JSON.read_text(encoding="utf-8"))
    actual_sha = sha256_file(PREDS_NPZ)
    if actual_sha != manifest["preds_npz_sha256"]:
        raise RuntimeError(f"SHA-256 mismatch! manifest={manifest['preds_npz_sha256']} actual={actual_sha}")
    print(f"SHA-256 VERIFIED: {actual_sha}", flush=True)

    npz = np.load(PREDS_NPZ, allow_pickle=False)
    genes = [str(g) for g in npz["genes"].tolist()]
    b16_0 = npz["b16_0"].astype(np.float64)
    tc_0 = npz["tc_0"].astype(np.float64)

    import modal
    app = modal.App("cellduoreplay-phase34-gse324375-stage-b")
    image = modal.Image.debian_slim(python_version="3.13").pip_install("numpy", "scipy", "h5py")

    @app.function(image=image, timeout=300, serialized=True)
    def run_fetch(gs: list[str]) -> dict:
        return fetch_outcomes_remote(gs)

    print("Fetching & demultiplexing GSE324375 12h & 48h outcomes on Modal...", flush=True)
    with app.run():
        outcomes = run_fetch.remote(genes)

    for k, v in outcomes.items():
        print(f"  Outcome {k}: n_b16={v['n_b16']}, n_tc={v['n_tc']}", flush=True)

    obs = {
        "12h": {
            "b16": outcomes["rel_12h"]["b16"].astype(np.float64) - b16_0,
            "tc": outcomes["rel_12h"]["tc"].astype(np.float64) - tc_0,
            "b16_abs": outcomes["rel_12h"]["b16"].astype(np.float64),
            "tc_abs": outcomes["rel_12h"]["tc"].astype(np.float64),
            "b16_ddx": outcomes["rel_12h"]["b16"].astype(np.float64) - outcomes["irr_12h"]["b16"].astype(np.float64),
            "tc_ddx": outcomes["rel_12h"]["tc"].astype(np.float64) - outcomes["irr_12h"]["tc"].astype(np.float64),
        },
        "48h": {
            "b16": outcomes["rel_48h"]["b16"].astype(np.float64) - b16_0,
            "tc": outcomes["rel_48h"]["tc"].astype(np.float64) - tc_0,
            "b16_abs": outcomes["rel_48h"]["b16"].astype(np.float64),
            "tc_abs": outcomes["rel_48h"]["tc"].astype(np.float64),
            "b16_ddx": outcomes["rel_48h"]["b16"].astype(np.float64) - outcomes["irr_48h"]["b16"].astype(np.float64),
            "tc_ddx": outcomes["rel_48h"]["tc"].astype(np.float64) - outcomes["irr_48h"]["tc"].astype(np.float64),
        },
    }

    report = {
        "phase": "phase34",
        "study": "GSE324375",
        "stage": "STAGE_B_REVEALED",
        "preds_npz_sha256": actual_sha,
        "outcome_cell_qc": {k: {"n_b16": v["n_b16"], "n_tc": v["n_tc"]} for k, v in outcomes.items()},
        "arms": {},
    }

    for arm in ("v1_baseline", "v2_full"):
        arm_rep = {}
        print(f"\n================ {arm} ================", flush=True)
        for h_key in ("12h", "48h"):
            h_rep = {"by_k": {}}
            for k in STEP_COUNTS:
                b_2w = npz[f"{arm}__{h_key}_k{k}__b16_2w"].astype(np.float64)
                b_1w = npz[f"{arm}__{h_key}_k{k}__b16_1w"].astype(np.float64)
                b_sw = npz[f"{arm}__{h_key}_k{k}__b16_sw"].astype(np.float64)
                b_cb = npz[f"{arm}__{h_key}_k{k}__b16_cb"].astype(np.float64)
                t_2w = npz[f"{arm}__{h_key}_k{k}__tc_2w"].astype(np.float64)
                t_1w = npz[f"{arm}__{h_key}_k{k}__tc_1w"].astype(np.float64)
                t_sw = npz[f"{arm}__{h_key}_k{k}__tc_sw"].astype(np.float64)
                t_cb = npz[f"{arm}__{h_key}_k{k}__tc_cb"].astype(np.float64)

                b_ratio = float(np.mean(np.abs((b_cb + b_2w) - obs[h_key]["b16_abs"])) / np.mean(np.abs(b_cb - obs[h_key]["b16_abs"])))
                t_ratio = float(np.mean(np.abs((t_cb + t_2w) - obs[h_key]["tc_abs"])) / np.mean(np.abs(t_cb - obs[h_key]["tc_abs"])))

                h_rep["by_k"][str(k)] = {
                    "b16_2w": score_vector(b_2w, obs[h_key]["b16"]),
                    "b16_1w": score_vector(b_1w, obs[h_key]["b16"]),
                    "b16_ddx": score_vector(b_2w - b_sw, obs[h_key]["b16_ddx"]),
                    "b16_full_mae_ratio": round(b_ratio, 5),
                    "tc_2w": score_vector(t_2w, obs[h_key]["tc"]),
                    "tc_1w": score_vector(t_1w, obs[h_key]["tc"]),
                    "tc_ddx": score_vector(t_2w - t_sw, obs[h_key]["tc_ddx"]),
                    "tc_full_mae_ratio": round(t_ratio, 5),
                    "b16_2w_minus_1w_l2": round(float(np.linalg.norm(b_2w - b_1w)), 4),
                    "tc_2w_minus_1w_l2": round(float(np.linalg.norm(t_2w - t_1w)), 4),
                }
            # Also score 5-seed perm at k=8
            h_rep["b16_perm_k8"] = score_vector(npz[f"{arm}__{h_key}_k8__b16_perm"].astype(np.float64), obs[h_key]["b16"])
            h_rep["tc_perm_k8"] = score_vector(npz[f"{arm}__{h_key}_k8__tc_perm"].astype(np.float64), obs[h_key]["tc"])
            arm_rep[h_key] = h_rep

            k8 = h_rep["by_k"]["8"]
            k16 = h_rep["by_k"]["16"]
            print(
                f"  [{h_key} k=8]  B16: 2w P@20={k8['b16_2w']['p_at_20']:.3f} (1w={k8['b16_1w']['p_at_20']:.3f}, perm={h_rep['b16_perm_k8']['p_at_20']:.3f}, ddx={k8['b16_ddx']['p_at_20']:.3f}, ratio={k8['b16_full_mae_ratio']:.5f}, ||2w-1w||={k8['b16_2w_minus_1w_l2']:.4f})",
                flush=True,
            )
            print(
                f"  [{h_key} k=8]  TC : 2w P@20={k8['tc_2w']['p_at_20']:.3f} (1w={k8['tc_1w']['p_at_20']:.3f}, perm={h_rep['tc_perm_k8']['p_at_20']:.3f}, ddx={k8['tc_ddx']['p_at_20']:.3f}, ratio={k8['tc_full_mae_ratio']:.5f}, ||2w-1w||={k8['tc_2w_minus_1w_l2']:.4f})",
                flush=True,
            )
            print(
                f"  [{h_key} k=16] B16 ratio={k16['b16_full_mae_ratio']:.5f}, TC ratio={k16['tc_full_mae_ratio']:.5f}",
                flush=True,
            )
        report["arms"][arm] = arm_rep

    REPORT_JSON.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote {REPORT_JSON}", flush=True)


if __name__ == "__main__":
    main()
