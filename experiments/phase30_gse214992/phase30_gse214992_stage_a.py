"""Phase 30 Stage-A (FREEZE on Modal): GSE214992 human NSCLC (16 lines) <-> CD8+ T-cell 16h co-culture.

Zero-leakage rule:
  - Reads ONLY `external_gene_id` and the 17 `0hr` baseline columns
    (16 `*_NSCLC_0hr_<LINE>_*` + `5361_52_Tcell_0hr_TGACCAA`).
  - NEVER reads any `16hr` column.
  - Runs the frozen `cellduoreplay_v1_human.npz` operator remotely on Modal.
  - Writes `benchmarks/phase30_frozen/gse214992_stage_a_preds.npz` and
    `benchmarks/phase30_frozen/gse214992_stage_a_manifest.json` with SHA-256 lock.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

DATA_GZ = REPO_ROOT / "benchmarks" / "phase30_data" / "GSE214992_NSCLC_panel_readcounts.txt.gz"
BUNDLE_PATH = REPO_ROOT / "benchmarks" / "data" / "v1_bundles" / "cellduoreplay_v1_human.npz"
FROZEN_DIR = REPO_ROOT / "benchmarks" / "phase30_frozen"
PREDS_NPZ = FROZEN_DIR / "gse214992_stage_a_preds.npz"
MANIFEST_JSON = FROZEN_DIR / "gse214992_stage_a_manifest.json"

CELL_LINES = (
    "LCLC", "H1944", "H441", "H827", "H4006", "H358", "H2030", "H460",
    "H1299", "SW1573", "EBC1", "A549", "H520", "H2122", "H1975", "H3122",
)
TAU_HOURS = 24.0
HORIZON_HOURS = 16.0
STEPS = 4
PERM_SEEDS = (201, 202, 203, 204, 205)
SWAP_COGNATE = 0.300


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_baselines_only(gz_path: Path) -> tuple[list[str], dict[str, np.ndarray], np.ndarray, list[str]]:
    """Read ONLY external_gene_id, 16 NSCLC_0hr columns, and 1 Tcell_0hr column."""
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as f:
        header = f.readline().rstrip("\r\n").split("\t")
        sym_idx = header.index("external_gene_id")

        line_cols: dict[str, int] = {}
        tcell_col: int | None = None
        for i, col in enumerate(header):
            if "_NSCLC_0hr_" in col:
                parts = col.split("_")
                line = parts[4]
                line_cols[line] = i
            elif col.startswith("5361_52_Tcell_0hr_"):
                tcell_col = i

        missing = [l for l in CELL_LINES if l not in line_cols]
        if missing:
            raise ValueError(f"Missing NSCLC_0hr baseline columns: {missing}")
        if tcell_col is None:
            raise ValueError("Missing Tcell_0hr baseline column")

        used_cols = [header[line_cols[l]] for l in CELL_LINES] + [header[tcell_col]]
        # Sum duplicate gene symbols.
        acc_t: dict[str, list[float]] = {}
        acc_c: dict[str, float] = {}
        for line in f:
            row = line.rstrip("\r\n").split("\t")
            sym = row[sym_idx].strip().upper()
            if not sym:
                continue
            vals = [float(row[line_cols[l]]) for l in CELL_LINES]
            tc = float(row[tcell_col])
            if sym not in acc_t:
                acc_t[sym] = vals
                acc_c[sym] = tc
            else:
                prev = acc_t[sym]
                for k in range(len(CELL_LINES)):
                    prev[k] += vals[k]
                acc_c[sym] += tc

    genes = sorted(acc_t.keys())
    tumor_raw = np.array([acc_t[g] for g in genes], dtype=np.float64)  # (G, 16)
    tcell_raw = np.array([acc_c[g] for g in genes], dtype=np.float64)  # (G,)

    # Convert to log2(CPM + 1).
    tumor_cpm = tumor_raw / np.maximum(tumor_raw.sum(axis=0, keepdims=True), 1.0) * 1e6
    tcell_cpm = tcell_raw / max(float(tcell_raw.sum()), 1.0) * 1e6

    tumor_log = {l: np.log2(tumor_cpm[:, k] + 1.0).astype(np.float32) for k, l in enumerate(CELL_LINES)}
    tcell_log = np.log2(tcell_cpm + 1.0).astype(np.float32)
    return genes, tumor_log, tcell_log, used_cols


def run_simulation_payload(payload: dict) -> dict:
    """Pure simulation core executed remotely on Modal."""
    import numpy as np
    import tempfile
    from pathlib import Path
    from cellduoreplay.cli import load_v1_operator
    from simulator.pairwise_cytosig import EdgeContext

    genes = list(payload["genes"])
    lines = list(payload["cell_lines"])
    tumor_log = {l: np.asarray(payload["tumor_log"][l], dtype=np.float64) for l in lines}
    tcell_log = np.asarray(payload["tcell_log"], dtype=np.float64)
    bundle_bytes = payload["bundle_bytes"]

    with tempfile.NamedTemporaryFile(suffix=".npz", delete=False) as tmp:
        tmp.write(bundle_bytes)
        tmp_path = Path(tmp.name)

    try:
        op_model, op_cb, _ = load_v1_operator(
            genes, tmp_path, enable_synapse=True, target_replenished=True
        )
    finally:
        tmp_path.unlink(missing_ok=True)

    m_genes = list(genes)
    def _align(vec: np.ndarray) -> np.ndarray:
        return np.asarray(vec, dtype=np.float64)

    x_tc = _align(tcell_log)
    adj_2w = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.float64)
    adj_1w_t = np.array([[0.0, 1.0], [0.0, 0.0]], dtype=np.float64)  # tumor hears T-cell only
    adj_1w_c = np.array([[0.0, 0.0], [1.0, 0.0]], dtype=np.float64)  # T-cell hears tumor only
    ones2 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.float64)

    ec_full = EdgeContext(contact=ones2, soluble=ones2, cognate=ones2)
    ec_1w_t = EdgeContext(contact=adj_1w_t, soluble=adj_1w_t, cognate=adj_1w_t)
    ec_1w_c = EdgeContext(contact=adj_1w_c, soluble=adj_1w_c, cognate=adj_1w_c)
    ec_swap = EdgeContext(
        contact=ones2,
        soluble=ones2,
        cognate=np.array([[0.0, SWAP_COGNATE], [SWAP_COGNATE, 0.0]], dtype=np.float64),
    )
    rate = float(HORIZON_HOURS / TAU_HOURS)

    tumor_d_2w, tumor_d_1w, tumor_d_swap, tumor_d_perm = [], [], [], []
    tcell_d_2w, tcell_d_1w, tcell_d_swap, tcell_d_perm = [], [], [], []
    stab_records = []

    for l in lines:
        x_tu = _align(tumor_log[l])
        states = np.stack([x_tu, x_tc], axis=0)  # [0]=tumor, [1]=T-cell

        p_cb = op_cb.rollout(
            states, adj_2w, n_steps=STEPS, dt=1.0,
            homeostatic_targets=states, relaxation_rate=rate, edge_context=ec_full,
        )
        p_2w = op_model.rollout(
            states, adj_2w, n_steps=STEPS, dt=1.0,
            homeostatic_targets=states, relaxation_rate=rate, edge_context=ec_full,
        )
        p_1w_t = op_model.rollout(
            states, adj_1w_t, n_steps=STEPS, dt=1.0,
            homeostatic_targets=states, relaxation_rate=rate, edge_context=ec_1w_t,
        )
        p_1w_c = op_model.rollout(
            states, adj_1w_c, n_steps=STEPS, dt=1.0,
            homeostatic_targets=states, relaxation_rate=rate, edge_context=ec_1w_c,
        )
        p_sw = op_model.rollout(
            states, adj_2w, n_steps=STEPS, dt=1.0,
            homeostatic_targets=states, relaxation_rate=rate, edge_context=ec_swap,
        )

        # Sender-permutation control (5 seeds): permute partner genes.
        p_perm_t, p_perm_c = [], []
        for seed in PERM_SEEDS:
            rng = np.random.default_rng(seed)
            perm = rng.permutation(len(m_genes))
            # For tumor prediction, permute T-cell sender
            st_pt = np.stack([x_tu, x_tc[perm]], axis=0)
            p_perm_t.append(op_model.rollout(
                st_pt, adj_2w, n_steps=STEPS, dt=1.0,
                homeostatic_targets=st_pt, relaxation_rate=rate, edge_context=ec_full,
            )[0] - p_cb[0])
            # For T-cell prediction, permute tumor sender
            st_pc = np.stack([x_tu[perm], x_tc], axis=0)
            p_perm_c.append(op_model.rollout(
                st_pc, adj_2w, n_steps=STEPS, dt=1.0,
                homeostatic_targets=st_pc, relaxation_rate=rate, edge_context=ec_full,
            )[1] - p_cb[1])

        stab = op_model.check_rollout_stability(
            states, adj_2w, n_steps=STEPS, dt=1.0,
            homeostatic_targets=states, relaxation_rate=rate, edge_context=ec_full,
        )

        tumor_d_2w.append((p_2w[0] - p_cb[0]).astype(np.float32))
        tumor_d_1w.append((p_1w_t[0] - p_cb[0]).astype(np.float32))
        tumor_d_swap.append((p_sw[0] - p_cb[0]).astype(np.float32))
        tumor_d_perm.append(np.mean(np.stack(p_perm_t, axis=0), axis=0).astype(np.float32))

        tcell_d_2w.append((p_2w[1] - p_cb[1]).astype(np.float32))
        tcell_d_1w.append((p_1w_c[1] - p_cb[1]).astype(np.float32))
        tcell_d_swap.append((p_sw[1] - p_cb[1]).astype(np.float32))
        tcell_d_perm.append(np.mean(np.stack(p_perm_c, axis=0), axis=0).astype(np.float32))

        stab_records.append({
            "line": l,
            "contractive": bool(stab["contractive"]),
            "max_rho_off": float(stab["max_rho_off"]),
            "max_real_eig_total": float(stab["max_real_eig_total"]),
        })

    return {
        "model_genes": np.asarray(m_genes),
        "cell_lines": np.asarray(lines),
        "tumor_d_2w": np.stack(tumor_d_2w, axis=0),
        "tumor_d_1w": np.stack(tumor_d_1w, axis=0),
        "tumor_d_swap": np.stack(tumor_d_swap, axis=0),
        "tumor_d_perm_mean": np.stack(tumor_d_perm, axis=0),
        "tcell_d_2w": np.stack(tcell_d_2w, axis=0),
        "tcell_d_1w": np.stack(tcell_d_1w, axis=0),
        "tcell_d_swap": np.stack(tcell_d_swap, axis=0),
        "tcell_d_perm_mean": np.stack(tcell_d_perm, axis=0),
        "stability": stab_records,
    }


def main() -> None:
    print("Loading GSE214992 0hr baselines ONLY...")
    genes, tumor_log, tcell_log, used_cols = load_baselines_only(DATA_GZ)
    print(f"  genes={len(genes)}, used_cols={len(used_cols)} (16 NSCLC_0hr + 1 Tcell_0hr)")

    bundle_bytes = BUNDLE_PATH.read_bytes()
    payload = {
        "genes": genes,
        "cell_lines": list(CELL_LINES),
        "tumor_log": {l: tumor_log[l].tolist() for l in CELL_LINES},
        "tcell_log": tcell_log.tolist(),
        "bundle_bytes": bundle_bytes,
    }

    import modal
    app = modal.App("cellduoreplay-phase30-gse214992")
    image = (
        modal.Image.debian_slim(python_version="3.13")
        .pip_install("numpy", "scipy")
        .add_local_dir(str(REPO_ROOT / "simulator"), remote_path="/root/simulator")
        .add_local_dir(str(REPO_ROOT / "cellduoreplay"), remote_path="/root/cellduoreplay")
    )

    @app.function(image=image, timeout=300, serialized=True)
    def run_remote(p: dict) -> dict:
        import sys
        if "/root" not in sys.path:
            sys.path.insert(0, "/root")
        return run_simulation_payload(p)

    print("Submitting two-way Stage-A freeze to Modal...")
    with app.run():
        out = run_remote.remote(payload)

    FROZEN_DIR.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        PREDS_NPZ,
        model_genes=out["model_genes"],
        cell_lines=out["cell_lines"],
        tumor_d_2w=out["tumor_d_2w"],
        tumor_d_1w=out["tumor_d_1w"],
        tumor_d_swap=out["tumor_d_swap"],
        tumor_d_perm_mean=out["tumor_d_perm_mean"],
        tcell_d_2w=out["tcell_d_2w"],
        tcell_d_1w=out["tcell_d_1w"],
        tcell_d_swap=out["tcell_d_swap"],
        tcell_d_perm_mean=out["tcell_d_perm_mean"],
    )

    preds_sha = sha256_file(PREDS_NPZ)
    all_contractive = all(r["contractive"] for r in out["stability"])
    max_rho_off = max(r["max_rho_off"] for r in out["stability"])
    max_eig = max(r["max_real_eig_total"] for r in out["stability"])

    manifest = {
        "phase": "phase30",
        "study": "GSE214992",
        "stage": "STAGE_A_FROZEN",
        "execution": "modal",
        "data_sha256": sha256_file(DATA_GZ),
        "bundle_sha256": sha256_file(BUNDLE_PATH),
        "preds_npz_sha256": preds_sha,
        "n_genes_input": len(genes),
        "n_genes_model": int(len(out["model_genes"])),
        "n_cell_lines": len(CELL_LINES),
        "cell_lines": list(CELL_LINES),
        "used_baseline_columns": used_cols,
        "horizon_hours": HORIZON_HOURS,
        "tau_hours": TAU_HOURS,
        "steps": STEPS,
        "swap_cognate": SWAP_COGNATE,
        "perm_seeds": list(PERM_SEEDS),
        "safety": {
            "all_contractive": all_contractive,
            "max_rho_off": max_rho_off,
            "max_real_eig_total": max_eig,
        },
        "stability_per_line": out["stability"],
    }
    MANIFEST_JSON.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"FROZEN: {PREDS_NPZ}")
    print(f"SHA-256: {preds_sha}")
    print(f"Safety: all_contractive={all_contractive}, max_rho_off={max_rho_off:.6g}, max_real_eig_total={max_eig:.6g}")


if __name__ == "__main__":
    main()
