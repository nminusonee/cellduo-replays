"""Phase 34 Stage-A (FREEZE on Modal): GSE324375 multi-timepoint two-sided mouse B16.F10 <-> OT-I CD8+ T cells (0h -> 12h -> 48h).

Zero-leakage rule:
  - Downloads ONLY channel 1a (`GSM9574578` GEX + `GSM9574594` HTO) inside Modal and reads ONLY
    Baseline (0h) HTO barcodes (`A0307`, `A0308`, `A0309` / Hashtag 7-9).
  - NEVER reads `12h` or `48h` barcodes or files (`GSM9574602..605`).
  - Runs chained multi-step rollouts (`k = 1, 2, 4, 8, 16` steps) across `12h`, `48h`, and `168h`
    for BOTH `v1_baseline` (`cellduoreplay_v1_mouse.npz`) and `v2_full` (Phase 31 smooth manifold +
    Phase 32 return leg `chk=0.06, sup=0.06` + Phase 33 refractory `strength=1.0, rate=0.15`).
  - Writes `benchmarks/phase34_frozen/gse324375_stage_a_preds.npz` and
    `benchmarks/phase34_frozen/gse324375_stage_a_manifest.json` with SHA-256 lock.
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

BUNDLE_PATH = REPO_ROOT / "benchmarks" / "data" / "v1_bundles" / "cellduoreplay_v1_mouse.npz"
FROZEN_DIR = REPO_ROOT / "benchmarks" / "phase34_frozen"
PREDS_NPZ = FROZEN_DIR / "gse324375_stage_a_preds.npz"
MANIFEST_JSON = FROZEN_DIR / "gse324375_stage_a_manifest.json"

TAU_HOURS = 24.0
HORIZONS = (12.0, 48.0, 168.0)
STEP_COUNTS = (1, 2, 4, 8, 16)
PERM_SEEDS = (401, 402, 403, 404, 405)
SWAP_COGNATE = 0.300


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run_stage_a_remote(payload: dict) -> dict:
    """Download ONLY 0h baseline HTOs on Modal and freeze chained multi-step rollouts."""
    import csv
    import gzip
    import tempfile
    import urllib.request
    from dataclasses import replace
    from pathlib import Path
    import h5py
    import numpy as np
    from scipy.sparse import csc_matrix
    from cellduoreplay.bundle import load_v1_operator
    from simulator.pairwise_cytosig import EdgeContext, PairwiseCytoSigOperator

    tmp_dir = Path(tempfile.mkdtemp(prefix="p34_stage_a_"))
    gex_path = tmp_dir / "GSM9574578_1a.h5"
    hto_path = tmp_dir / "GSM9574594_1a_HTO.csv.gz"
    urllib.request.urlretrieve(
        "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9574nnn/GSM9574578/suppl/"
        "GSM9574578_Masopust_053_1a_GEX_FL_filtered_feature_bc_matrix.h5",
        gex_path,
    )
    urllib.request.urlretrieve(
        "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9574nnn/GSM9574594/suppl/"
        "GSM9574594_Masopust_053_1a_HTO_FL.csv.gz",
        hto_path,
    )

    # Parse HTO csv.gz -> select ONLY Baseline (0h) barcodes: Hashtags A0307, A0308, A0309
    baseline_bcs: set[str] = set()
    with gzip.open(hto_path, "rt", encoding="utf-8", errors="replace") as f:
        r = csv.reader(f)
        hdr = next(r)
        # Rows may be HTOs x barcodes OR barcodes x HTOs; detect orientation
        hto_in_hdr = any(("0307" in h or "Hashtag" in h or "HTO" in h) for h in hdr[1:])
        if hto_in_hdr:
            # Rows = barcodes, cols = HTOs
            base_cols = [i for i, h in enumerate(hdr) if any(t in h for t in ("0307", "0308", "0309", "Hashtag_7", "Hashtag_8", "Hashtag_9", "Hashtag 7", "Hashtag 8", "Hashtag 9"))]
            all_cols = list(range(1, len(hdr)))
            for row in r:
                bc = row[0].strip().split("-")[0]
                vals = np.array([float(row[i]) for i in all_cols], dtype=np.float64)
                if vals.size == 0 or vals.max() < 10.0:
                    continue
                order = np.argsort(-vals)
                top_col = all_cols[int(order[0])]
                second_v = float(vals[order[1]]) if vals.size > 1 else 0.0
                if top_col in base_cols and float(vals[order[0]]) >= 2.0 * (second_v + 1.0):
                    baseline_bcs.add(bc)
        else:
            # Rows = HTOs, cols = barcodes
            bcs = [h.strip().split("-")[0] for h in hdr[1:]]
            hto_names = []
            mat_rows = []
            for row in r:
                hto_names.append(row[0].strip())
                mat_rows.append([float(x) for x in row[1:]])
            hmat = np.asarray(mat_rows, dtype=np.float64)  # (n_hto, n_bc)
            base_rows = [i for i, nm in enumerate(hto_names) if any(t in nm for t in ("0307", "0308", "0309", "7", "8", "9"))]
            for j, bc in enumerate(bcs):
                col = hmat[:, j]
                if col.size == 0 or col.max() < 10.0:
                    continue
                order = np.argsort(-col)
                second_v = float(col[order[1]]) if col.size > 1 else 0.0
                if int(order[0]) in base_rows and float(col[order[0]]) >= 2.0 * (second_v + 1.0):
                    baseline_bcs.add(bc)

    # Read 10x H5 GEX matrix
    with h5py.File(gex_path, "r") as hf:
        grp = hf["matrix"]
        data = grp["data"][:]
        indices = grp["indices"][:]
        indptr = grp["indptr"][:]
        shape = tuple(grp["shape"][:])
        barcodes = [b.decode("utf-8").split("-")[0] for b in grp["barcodes"][:]]
        feat_names = [g.decode("utf-8").strip().upper() for g in grp["features"]["name"][:]]
        feat_types = [t.decode("utf-8") for t in grp["features"]["feature_type"][:]]

    mat = csc_matrix((data, indices, indptr), shape=shape)  # (n_feat, n_cells)
    gex_rows = np.array([i for i, t in enumerate(feat_types) if t == "Gene Expression"], dtype=np.int64)
    gex_mat = mat[gex_rows, :].tocsc()
    gex_syms = [feat_names[i] for i in gex_rows.tolist()]

    bc_keep = np.array([b in baseline_bcs for b in barcodes], dtype=bool)
    if int(bc_keep.sum()) < 200:
        raise RuntimeError(f"Too few baseline 0h barcodes matched: {int(bc_keep.sum())}")
    sub = gex_mat[:, bc_keep].tocsr()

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
    n_t = int(t_mask.sum())
    n_b16 = int(b16_mask.sum())
    if n_t < 50 or n_b16 < 50:
        raise RuntimeError(f"Baseline 0h cell QC failed: n_b16={n_b16}, n_t={n_t}")

    def pseudobulk(mask: np.ndarray) -> tuple[list[str], np.ndarray]:
        rsum = np.asarray(sub[:, mask].sum(axis=1)).ravel().astype(np.float64)
        acc: dict[str, float] = {}
        for s, v in zip(gex_syms, rsum.tolist()):
            if s:
                acc[s] = acc.get(s, 0.0) + v
        gs = sorted(acc.keys())
        cnt = np.array([acc[g] for g in gs], dtype=np.float64)
        cpm = cnt / max(float(cnt.sum()), 1.0) * 1e6
        return gs, np.log2(cpm + 1.0)

    genes, b16_0 = pseudobulk(b16_mask)
    _, tc_0 = pseudobulk(t_mask)

    # Load mouse v1 bundle & build v2_full operator
    bundle_p = tmp_dir / "v1_mouse.npz"
    bundle_p.write_bytes(payload["bundle_bytes"])
    op_v1 = load_v1_operator(genes, bundle_p)[0]

    g2i = {g: i for i, g in enumerate(genes)}
    sup_rec = np.asarray([g2i[g] for g in ("TGFBR1", "TGFBR2") if g in g2i], dtype=np.int64)
    sup_lig = np.asarray([g2i[g] for g in ("TGFB1", "TGFB2") if g in g2i], dtype=np.int64)
    pr_v2 = replace(
        op_v1.priors,
        checkpoint_scale=0.06,
        immunosupp_rec_gene_idx=sup_rec,
        immunosupp_lig_gene_idx=sup_lig,
        immunosupp_scale=0.06,
        immunosupp_km=0.5,
        immunosupp_floor=0.25,
        refractory_strength=1.0,
        refractory_rate=0.15,
        refractory_load_km=1.0,
    )
    cfg_v2 = replace(
        op_v1.config,
        return_leg_mode="unthresh_return_ligands",
        manifold_saturation_mode="smooth",
    )
    op_v2 = PairwiseCytoSigOperator(pr_v2, cfg_v2)

    st0 = np.stack([b16_0, tc_0], axis=0)
    adj_2w = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.float64)
    adj_1w_b16 = np.array([[0.0, 1.0], [0.0, 0.0]], dtype=np.float64)
    adj_1w_tc = np.array([[0.0, 0.0], [1.0, 0.0]], dtype=np.float64)
    adj_0 = np.zeros((2, 2), dtype=np.float64)
    ctx_cog = EdgeContext(contact=np.ones((2, 2)), soluble=np.ones((2, 2)), cognate=np.ones((2, 2)))
    ctx_swap = EdgeContext(
        contact=np.ones((2, 2)),
        soluble=np.ones((2, 2)),
        cognate=np.full((2, 2), float(payload["swap_cognate"]), dtype=np.float64),
    )

    # Zero-leak assertion on pure B16 <-> B16 (non-T-cell negative control)
    st_nt = np.stack([b16_0, b16_0], axis=0)
    op_v2_off = PairwiseCytoSigOperator(pr_v2, replace(cfg_v2, synapse_activation_mode="none"))
    b16_leak = float(
        np.max(
            np.abs(
                op_v2.rollout(st_nt, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st_nt, relaxation_rate=1.0, edge_context=ctx_cog)
                - op_v2_off.rollout(st_nt, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st_nt, relaxation_rate=1.0, edge_context=ctx_cog)
            )
        )
    )
    if b16_leak > 1e-12:
        raise RuntimeError(f"Non-T-cell B16 leak failed: {b16_leak:.3e}")

    horizons = [float(h) for h in payload["horizons"]]
    step_counts = [int(k) for k in payload["step_counts"]]
    perm_seeds = [int(s) for s in payload["perm_seeds"]]
    tau = float(payload["tau_hours"])

    out_arms = {}
    for arm_name, op in (("v1_baseline", op_v1), ("v2_full", op_v2)):
        arm_dict = {}
        stab_records = {}
        for h in horizons:
            h_key = f"{int(h)}h"
            rate = h / tau
            for k in step_counts:
                y_cb = op.rollout(st0, adj_0, n_steps=k, dt=1.0, homeostatic_targets=st0, relaxation_rate=rate, edge_context=ctx_cog)
                y_2w = op.rollout(st0, adj_2w, n_steps=k, dt=1.0, homeostatic_targets=st0, relaxation_rate=rate, edge_context=ctx_cog)
                y_1b = op.rollout(st0, adj_1w_b16, n_steps=k, dt=1.0, homeostatic_targets=st0, relaxation_rate=rate, edge_context=ctx_cog)
                y_1t = op.rollout(st0, adj_1w_tc, n_steps=k, dt=1.0, homeostatic_targets=st0, relaxation_rate=rate, edge_context=ctx_cog)
                y_sw = op.rollout(st0, adj_2w, n_steps=k, dt=1.0, homeostatic_targets=st0, relaxation_rate=rate, edge_context=ctx_swap)
                arm_dict[f"{h_key}_k{k}__b16_2w"] = (y_2w[0] - y_cb[0]).astype(np.float32)
                arm_dict[f"{h_key}_k{k}__b16_1w"] = (y_1b[0] - y_cb[0]).astype(np.float32)
                arm_dict[f"{h_key}_k{k}__b16_sw"] = (y_sw[0] - y_cb[0]).astype(np.float32)
                arm_dict[f"{h_key}_k{k}__tc_2w"] = (y_2w[1] - y_cb[1]).astype(np.float32)
                arm_dict[f"{h_key}_k{k}__tc_1w"] = (y_1t[1] - y_cb[1]).astype(np.float32)
                arm_dict[f"{h_key}_k{k}__tc_sw"] = (y_sw[1] - y_cb[1]).astype(np.float32)
                arm_dict[f"{h_key}_k{k}__b16_cb"] = y_cb[0].astype(np.float32)
                arm_dict[f"{h_key}_k{k}__tc_cb"] = y_cb[1].astype(np.float32)

            # 5-seed sender_perm at k=8 for each horizon
            pm_b = np.zeros_like(b16_0)
            pm_t = np.zeros_like(tc_0)
            y_cb8 = op.rollout(st0, adj_0, n_steps=8, dt=1.0, homeostatic_targets=st0, relaxation_rate=rate, edge_context=ctx_cog)
            for sd in perm_seeds:
                rng = np.random.default_rng(sd)
                st_pt = np.stack([b16_0, tc_0[rng.permutation(len(genes))]], axis=0)
                st_pb = np.stack([b16_0[rng.permutation(len(genes))], tc_0], axis=0)
                yb = op.rollout(st_pt, adj_2w, n_steps=8, dt=1.0, homeostatic_targets=st_pt, relaxation_rate=rate, edge_context=ctx_cog)
                yt = op.rollout(st_pb, adj_2w, n_steps=8, dt=1.0, homeostatic_targets=st_pb, relaxation_rate=rate, edge_context=ctx_cog)
                pm_b += (yb[0] - y_cb8[0]) / len(perm_seeds)
                pm_t += (yt[1] - y_cb8[1]) / len(perm_seeds)
            arm_dict[f"{h_key}_k8__b16_perm"] = pm_b.astype(np.float32)
            arm_dict[f"{h_key}_k8__tc_perm"] = pm_t.astype(np.float32)

            stb = op.check_rollout_stability(st0, adj_2w, n_steps=8, dt=1.0, homeostatic_targets=st0, relaxation_rate=rate, edge_context=ctx_cog)
            stab_records[h_key] = {
                "contractive": bool(stb["contractive"]),
                "max_rho_off": float(stb["max_rho_off"]),
                "max_real_eig_total": float(stb["max_real_eig_total"]),
            }
        out_arms[arm_name] = {"arrays": arm_dict, "stability": stab_records}

    return {
        "genes": np.asarray(genes, dtype=str),
        "b16_0": b16_0.astype(np.float32),
        "tc_0": tc_0.astype(np.float32),
        "n_b16_0h": n_b16,
        "n_tc_0h": n_t,
        "n_baseline_barcodes": int(bc_keep.sum()),
        "b16_non_tcell_leak": b16_leak,
        "arms": out_arms,
    }


def main() -> None:
    payload = {
        "bundle_bytes": BUNDLE_PATH.read_bytes(),
        "horizons": list(HORIZONS),
        "step_counts": list(STEP_COUNTS),
        "tau_hours": TAU_HOURS,
        "swap_cognate": SWAP_COGNATE,
        "perm_seeds": list(PERM_SEEDS),
    }

    import modal
    app = modal.App("cellduoreplay-phase34-gse324375-stage-a")
    image = (
        modal.Image.debian_slim(python_version="3.13")
        .pip_install("numpy", "scipy", "h5py")
        .add_local_dir(str(REPO_ROOT / "simulator"), remote_path="/root/simulator")
        .add_local_dir(str(REPO_ROOT / "cellduoreplay"), remote_path="/root/cellduoreplay")
    )

    @app.function(image=image, timeout=600, serialized=True)
    def run_remote(p: dict) -> dict:
        import sys
        if "/root" not in sys.path:
            sys.path.insert(0, "/root")
        return run_stage_a_remote(p)

    print("Submitting Phase 34 GSE324375 0h-only chained multi-step Stage-A freeze to Modal...", flush=True)
    with app.run():
        out = run_remote.remote(payload)

    FROZEN_DIR.mkdir(parents=True, exist_ok=True)
    save_dict = {
        "genes": out["genes"],
        "b16_0": out["b16_0"],
        "tc_0": out["tc_0"],
    }
    for arm_name, ad in out["arms"].items():
        for k, v in ad["arrays"].items():
            save_dict[f"{arm_name}__{k}"] = v
    np.savez_compressed(PREDS_NPZ, **save_dict)

    preds_sha = sha256_file(PREDS_NPZ)
    safety = {
        arm_name: {
            "all_contractive": all(v["contractive"] for v in ad["stability"].values()),
            "max_rho_off": max(v["max_rho_off"] for v in ad["stability"].values()),
            "by_horizon": ad["stability"],
        }
        for arm_name, ad in out["arms"].items()
    }
    manifest = {
        "phase": "phase34",
        "study": "GSE324375",
        "stage": "STAGE_A_FROZEN",
        "execution": "modal",
        "baseline_source": "GSM9574578 (1a GEX) + GSM9574594 (1a HTO: A0307/A0308/A0309 ONLY)",
        "bundle_sha256": sha256_file(BUNDLE_PATH),
        "preds_npz_sha256": preds_sha,
        "n_genes": int(len(out["genes"])),
        "n_baseline_barcodes": int(out["n_baseline_barcodes"]),
        "n_b16_0h": int(out["n_b16_0h"]),
        "n_tc_0h": int(out["n_tc_0h"]),
        "horizons_hours": list(HORIZONS),
        "step_counts": list(STEP_COUNTS),
        "b16_non_tcell_leak": float(out["b16_non_tcell_leak"]),
        "safety": safety,
    }
    MANIFEST_JSON.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"FROZEN: {PREDS_NPZ}", flush=True)
    print(f"SHA-256: {preds_sha}", flush=True)
    print(f"0h cells: n_b16={out['n_b16_0h']}, n_tc={out['n_tc_0h']}, b16_leak={out['b16_non_tcell_leak']:.3e}", flush=True)
    for arm_name, sf in safety.items():
        print(f"  [{arm_name}] all_contractive={sf['all_contractive']} max_rho_off={sf['max_rho_off']:.6g}", flush=True)


if __name__ == "__main__":
    main()
