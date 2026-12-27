"""Phase 32 Stage-A (FREEZE on Modal): GSE254282 primary human AML (4 patients) <-> T-cell (2 donors) 24h co-culture.

Zero-leakage rule:
  - Reads ONLY the 10 Day-0 baseline 10x matrices in `benchmarks/phase32_data/day0/`
    (2 Day-0 T-cell donors + 4 primary AML Day-0 samples x 2 replicates).
  - ZERO 24h outcome files exist on disk at Stage-A freeze time.
  - Runs BOTH `v1_baseline` and `p32_return_leg` (calibrated on GSE292705:
    checkpoint_scale=0.06, immunosupp_scale=0.06, return_leg_mode="unthresh_return_ligands",
    manifold_saturation_mode="smooth") remotely on Modal.
  - Writes `benchmarks/phase32_frozen/gse254282_stage_a_preds.npz` and
    `benchmarks/phase32_frozen/gse254282_stage_a_manifest.json` with SHA-256 lock.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy.io import mmread

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

DAY0_DIR = REPO_ROOT / "benchmarks" / "phase32_data" / "day0"
BUNDLE_PATH = REPO_ROOT / "benchmarks" / "data" / "v1_bundles" / "cellduoreplay_v1_human.npz"
FROZEN_DIR = REPO_ROOT / "benchmarks" / "phase32_frozen"
PREDS_NPZ = FROZEN_DIR / "gse254282_stage_a_preds.npz"
MANIFEST_JSON = FROZEN_DIR / "gse254282_stage_a_manifest.json"

AML_SAMPLES = ("PAPZCL", "PARCEV", "PARCHW", "PATISD")
TCELL_DONORS = ("LV10_072", "LV10_2441")
DAY0_FILES = {
    "LV10_072": [("GSM8037176", "LV10_072")],
    "LV10_2441": [("GSM8037177", "LV10_2441")],
    "PAPZCL": [("GSM8037178", "PAPZCL_0H_1"), ("GSM8037179", "PAPZCL_0H_2")],
    "PARCEV": [("GSM8037182", "PARCEV_0H_1"), ("GSM8037183", "PARCEV_0H_2")],
    "PARCHW": [("GSM8037189", "PARCHW_0H_1"), ("GSM8037186", "PARCHW_0H_2")],
    "PATISD": [("GSM8037190", "PATISD_0H_1"), ("GSM8037191", "PATISD_0H_2")],
}

HORIZON_HOURS = 24.0
TAU_HOURS = 24.0
STEPS = 4
PERM_SEEDS = (301, 302, 303, 304, 305)
SWAP_COGNATE = 0.300
P32_CHK_SCALE = 0.06
P32_SUP_SCALE = 0.06


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_10x_pseudobulk(dir_path: Path, gsm: str, tag: str) -> tuple[list[str], np.ndarray, int]:
    """Sum UMI counts across all cells in a 10x Day-0 sample (merging duplicate gene symbols)."""
    feat_p = dir_path / f"{gsm}_{tag}_features.tsv.gz"
    mtx_p = dir_path / f"{gsm}_{tag}_matrix.mtx.gz"
    syms: list[str] = []
    with gzip.open(feat_p, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            parts = line.rstrip("\r\n").split("\t")
            sym = (parts[1] if len(parts) >= 2 else parts[0]).strip().upper()
            syms.append(sym)
    with gzip.open(mtx_p, "rb") as f:
        mat = mmread(f).tocsr()
    n_cells = int(mat.shape[1])
    row_sums = np.asarray(mat.sum(axis=1)).ravel().astype(np.float64)
    acc: dict[str, float] = {}
    for sym, val in zip(syms, row_sums.tolist()):
        if not sym:
            continue
        acc[sym] = acc.get(sym, 0.0) + val
    genes = sorted(acc.keys())
    counts = np.array([acc[g] for g in genes], dtype=np.float64)
    return genes, counts, n_cells


def load_day0_baselines() -> tuple[list[str], dict[str, np.ndarray], dict[str, np.ndarray], dict[str, int]]:
    """Load and pseudobulk ONLY Day-0 baselines into log2(CPM + 1)."""
    pooled_counts: dict[str, np.ndarray] = {}
    cell_counts: dict[str, int] = {}
    genes_ref: list[str] | None = None

    for key, specs in DAY0_FILES.items():
        tot = None
        nc_tot = 0
        for gsm, tag in specs:
            g_list, cnt, nc = load_10x_pseudobulk(DAY0_DIR, gsm, tag)
            if genes_ref is None:
                genes_ref = g_list
            elif g_list != genes_ref:
                raise ValueError(f"Gene list mismatch in {gsm}_{tag}")
            tot = cnt if tot is None else (tot + cnt)
            nc_tot += nc
        assert tot is not None
        pooled_counts[key] = tot
        cell_counts[key] = nc_tot

    assert genes_ref is not None
    aml_log: dict[str, np.ndarray] = {}
    tcell_log: dict[str, np.ndarray] = {}
    for k, cnt in pooled_counts.items():
        cpm = cnt / max(float(cnt.sum()), 1.0) * 1e6
        lv = np.log2(cpm + 1.0).astype(np.float32)
        if k in AML_SAMPLES:
            aml_log[k] = lv
        else:
            tcell_log[k] = lv
    return genes_ref, aml_log, tcell_log, cell_counts


def run_simulation_payload(payload: dict) -> dict:
    """Pure simulation core executed remotely on Modal."""
    import tempfile
    from dataclasses import replace
    from pathlib import Path
    import numpy as np
    from cellduoreplay.bundle import load_v1_operator
    from simulator.pairwise_cytosig import EdgeContext, PairwiseCytoSigOperator

    genes = list(payload["genes"])
    aml_names = list(payload["aml_samples"])
    tcell_names = list(payload["tcell_donors"])
    aml_log = {k: np.asarray(payload["aml_log"][k], dtype=np.float64) for k in aml_names}
    tcell_log = {k: np.asarray(payload["tcell_log"][k], dtype=np.float64) for k in tcell_names}
    bundle_bytes = payload["bundle_bytes"]

    with tempfile.NamedTemporaryFile(suffix=".npz", delete=False) as tmp:
        tmp.write(bundle_bytes)
        tmp_path = Path(tmp.name)

    try:
        op_v1 = load_v1_operator(genes, tmp_path)[0]
    finally:
        tmp_path.unlink(missing_ok=True)

    g2i = {g: i for i, g in enumerate(genes)}
    sup_rec = np.asarray([g2i[g] for g in ("TGFBR1", "TGFBR2") if g in g2i], dtype=np.int64)
    sup_lig = np.asarray([g2i[g] for g in ("TGFB1", "TGFB2") if g in g2i], dtype=np.int64)
    pr_p32 = replace(
        op_v1.priors,
        checkpoint_scale=float(payload["p32_chk_scale"]),
        immunosupp_rec_gene_idx=sup_rec,
        immunosupp_lig_gene_idx=sup_lig,
        immunosupp_scale=float(payload["p32_sup_scale"]),
        immunosupp_km=0.5,
        immunosupp_floor=0.25,
    )
    cfg_p32 = replace(
        op_v1.config,
        return_leg_mode="unthresh_return_ligands",
        manifold_saturation_mode="smooth",
    )
    op_p32 = PairwiseCytoSigOperator(pr_p32, cfg_p32)

    adj_2w = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.float64)
    adj_1w_aml = np.array([[0.0, 1.0], [0.0, 0.0]], dtype=np.float64)
    adj_1w_tc = np.array([[0.0, 0.0], [1.0, 0.0]], dtype=np.float64)
    adj_0 = np.zeros((2, 2), dtype=np.float64)
    ctx_cog = EdgeContext(contact=np.ones((2, 2)), soluble=np.ones((2, 2)), cognate=np.ones((2, 2)))
    ctx_swap = EdgeContext(
        contact=np.ones((2, 2)),
        soluble=np.ones((2, 2)),
        cognate=np.full((2, 2), float(payload["swap_cognate"]), dtype=np.float64),
    )
    rate = float(payload["horizon_hours"]) / float(payload["tau_hours"])
    steps = int(payload["steps"])
    perm_seeds = [int(s) for s in payload["perm_seeds"]]

    # Mandatory Stage-A non-T-cell zero-leak assertion (AML <-> AML)
    st_nt = np.stack([aml_log[aml_names[0]], aml_log[aml_names[1]]], axis=0)
    op_p32_off = PairwiseCytoSigOperator(pr_p32, replace(cfg_p32, synapse_activation_mode="none"))
    leak_aml = float(
        np.max(
            np.abs(
                op_p32.rollout(st_nt, adj_2w, n_steps=steps, dt=1.0, homeostatic_targets=st_nt, relaxation_rate=rate, edge_context=ctx_cog)
                - op_p32_off.rollout(st_nt, adj_2w, n_steps=steps, dt=1.0, homeostatic_targets=st_nt, relaxation_rate=rate, edge_context=ctx_cog)
            )
        )
    )

    pairs = [(a, t) for a in aml_names for t in tcell_names]
    out_arms = {}
    for arm_name, op in (("v1_baseline", op_v1), ("p32_return_leg", op_p32)):
        aml_2w, aml_1w, aml_sw, aml_pm = [], [], [], []
        tc_2w, tc_1w, tc_sw, tc_pm = [], [], [], []
        stabs = []
        for a, t in pairs:
            st = np.stack([aml_log[a], tcell_log[t]], axis=0)
            y_cb = op.rollout(st, adj_0, n_steps=steps, dt=1.0, homeostatic_targets=st, relaxation_rate=rate, edge_context=ctx_cog)
            y_2w = op.rollout(st, adj_2w, n_steps=steps, dt=1.0, homeostatic_targets=st, relaxation_rate=rate, edge_context=ctx_cog)
            y_1a = op.rollout(st, adj_1w_aml, n_steps=steps, dt=1.0, homeostatic_targets=st, relaxation_rate=rate, edge_context=ctx_cog)
            y_1t = op.rollout(st, adj_1w_tc, n_steps=steps, dt=1.0, homeostatic_targets=st, relaxation_rate=rate, edge_context=ctx_cog)
            y_sw = op.rollout(st, adj_2w, n_steps=steps, dt=1.0, homeostatic_targets=st, relaxation_rate=rate, edge_context=ctx_swap)

            pm_a = np.zeros_like(y_cb[0])
            pm_t = np.zeros_like(y_cb[1])
            for sd in perm_seeds:
                rng = np.random.default_rng(sd)
                p_idx_t = rng.permutation(len(genes))
                p_idx_a = rng.permutation(len(genes))
                st_pt = np.stack([aml_log[a], tcell_log[t][p_idx_t]], axis=0)
                st_pa = np.stack([aml_log[a][p_idx_a], tcell_log[t]], axis=0)
                ya = op.rollout(st_pt, adj_2w, n_steps=steps, dt=1.0, homeostatic_targets=st_pt, relaxation_rate=rate, edge_context=ctx_cog)
                yt = op.rollout(st_pa, adj_2w, n_steps=steps, dt=1.0, homeostatic_targets=st_pa, relaxation_rate=rate, edge_context=ctx_cog)
                pm_a += (ya[0] - y_cb[0]) / len(perm_seeds)
                pm_t += (yt[1] - y_cb[1]) / len(perm_seeds)

            aml_2w.append((y_2w[0] - y_cb[0]).astype(np.float32))
            aml_1w.append((y_1a[0] - y_cb[0]).astype(np.float32))
            aml_sw.append((y_sw[0] - y_cb[0]).astype(np.float32))
            aml_pm.append(pm_a.astype(np.float32))
            tc_2w.append((y_2w[1] - y_cb[1]).astype(np.float32))
            tc_1w.append((y_1t[1] - y_cb[1]).astype(np.float32))
            tc_sw.append((y_sw[1] - y_cb[1]).astype(np.float32))
            tc_pm.append(pm_t.astype(np.float32))

            stb = op.check_rollout_stability(st, adj_2w, n_steps=steps, dt=1.0, homeostatic_targets=st, relaxation_rate=rate, edge_context=ctx_cog)
            stabs.append({
                "pair": f"{a}__{t}",
                "contractive": bool(stb["contractive"]),
                "max_rho_off": float(stb["max_rho_off"]),
                "max_real_eig_total": float(stb["max_real_eig_total"]),
            })

        out_arms[arm_name] = {
            "aml_d_2w": np.stack(aml_2w, axis=0),
            "aml_d_1w": np.stack(aml_1w, axis=0),
            "aml_d_swap": np.stack(aml_sw, axis=0),
            "aml_d_perm_mean": np.stack(aml_pm, axis=0),
            "tc_d_2w": np.stack(tc_2w, axis=0),
            "tc_d_1w": np.stack(tc_1w, axis=0),
            "tc_d_swap": np.stack(tc_sw, axis=0),
            "tc_d_perm_mean": np.stack(tc_pm, axis=0),
            "stability": stabs,
        }

    return {
        "model_genes": np.asarray(genes, dtype=str),
        "pairs": np.asarray([f"{a}__{t}" for a, t in pairs], dtype=str),
        "non_tcell_aml_leak": leak_aml,
        "arms": out_arms,
    }


def main() -> None:
    print("Loading GSE254282 Day-0 baselines ONLY (zero 24h files on disk)...", flush=True)
    genes, aml_log, tcell_log, cell_counts = load_day0_baselines()
    print(f"  genes={len(genes)}, cell_counts={cell_counts}", flush=True)

    payload = {
        "genes": genes,
        "aml_samples": list(AML_SAMPLES),
        "tcell_donors": list(TCELL_DONORS),
        "aml_log": {k: v.tolist() for k, v in aml_log.items()},
        "tcell_log": {k: v.tolist() for k, v in tcell_log.items()},
        "bundle_bytes": BUNDLE_PATH.read_bytes(),
        "horizon_hours": HORIZON_HOURS,
        "tau_hours": TAU_HOURS,
        "steps": STEPS,
        "swap_cognate": SWAP_COGNATE,
        "perm_seeds": list(PERM_SEEDS),
        "p32_chk_scale": P32_CHK_SCALE,
        "p32_sup_scale": P32_SUP_SCALE,
    }

    import modal
    app = modal.App("cellduoreplay-phase32-gse254282")
    image = (
        modal.Image.debian_slim(python_version="3.13")
        .pip_install("numpy", "scipy")
        .add_local_dir(str(REPO_ROOT / "simulator"), remote_path="/root/simulator")
        .add_local_dir(str(REPO_ROOT / "cellduoreplay"), remote_path="/root/cellduoreplay")
    )

    @app.function(image=image, timeout=600, serialized=True)
    def run_remote(p: dict) -> dict:
        import sys
        if "/root" not in sys.path:
            sys.path.insert(0, "/root")
        return run_simulation_payload(p)

    print("Submitting Phase 32 two-way Stage-A freeze to Modal...", flush=True)
    with app.run():
        out = run_remote.remote(payload)

    FROZEN_DIR.mkdir(parents=True, exist_ok=True)
    save_dict = {
        "model_genes": out["model_genes"],
        "pairs": out["pairs"],
    }
    for arm_name, ad in out["arms"].items():
        for k, v in ad.items():
            if k != "stability":
                save_dict[f"{arm_name}__{k}"] = v
    np.savez_compressed(PREDS_NPZ, **save_dict)

    preds_sha = sha256_file(PREDS_NPZ)
    safety = {}
    for arm_name, ad in out["arms"].items():
        safety[arm_name] = {
            "all_contractive": all(r["contractive"] for r in ad["stability"]),
            "max_rho_off": max(r["max_rho_off"] for r in ad["stability"]),
            "max_real_eig_total": max(r["max_real_eig_total"] for r in ad["stability"]),
            "per_pair": ad["stability"],
        }

    manifest = {
        "phase": "phase32",
        "study": "GSE254282",
        "stage": "STAGE_A_FROZEN",
        "execution": "modal",
        "bundle_sha256": sha256_file(BUNDLE_PATH),
        "preds_npz_sha256": preds_sha,
        "n_genes": len(genes),
        "pairs": [str(x) for x in out["pairs"].tolist()],
        "day0_cell_counts": cell_counts,
        "horizon_hours": HORIZON_HOURS,
        "tau_hours": TAU_HOURS,
        "steps": STEPS,
        "p32_checkpoint_scale": P32_CHK_SCALE,
        "p32_immunosupp_scale": P32_SUP_SCALE,
        "non_tcell_aml_leak": float(out["non_tcell_aml_leak"]),
        "safety": safety,
    }
    MANIFEST_JSON.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"FROZEN: {PREDS_NPZ}", flush=True)
    print(f"SHA-256: {preds_sha}", flush=True)
    print(f"AML-AML non-T-cell leak: {out['non_tcell_aml_leak']:.3e}", flush=True)
    for arm_name, sf in safety.items():
        print(f"  [{arm_name}] all_contractive={sf['all_contractive']} max_rho_off={sf['max_rho_off']:.6g}", flush=True)


if __name__ == "__main__":
    main()
