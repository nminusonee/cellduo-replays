"""Phase 29 Stage-A (FREEZE on Modal): GSE215086 human CAR-T + tumor 24h co-culture.

Zero-leakage rule:
  - Reads ONLY `gene_id -> gene_name` from Sheet 2 (`FPKM`) and the 0h baseline columns
    (`unstimulated_1..3`, `fresh_1..3`) from Sheet 1 (`readcounts`).
  - NEVER reads `activated_*`, `hypofunction_*`, `M28Z-BKO_*`, or `M28Z-IKO_*`.
  - Runs the frozen `cellduoreplay_v1_human.npz` operator remotely on Modal.
  - Writes `benchmarks/phase29_frozen/gse215086_stage_a_preds.npz` and
    `benchmarks/phase29_frozen/gse215086_stage_a_manifest.json` with SHA-256 lock.
"""
from __future__ import annotations

import hashlib
import json
import sys
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

DATA_XLSX = REPO_ROOT / "benchmarks" / "data" / "gse215086" / "GSE215086_Human_lowratio_model_readcounts_FPKM.xlsx"
BUNDLE_PATH = REPO_ROOT / "benchmarks" / "data" / "v1_bundles" / "cellduoreplay_v1_human.npz"
FROZEN_DIR = REPO_ROOT / "benchmarks" / "phase29_frozen"
PREDS_NPZ = FROZEN_DIR / "gse215086_stage_a_preds.npz"
MANIFEST_JSON = FROZEN_DIR / "gse215086_stage_a_manifest.json"

ALLOWED_BASELINE_COLS = (
    "unstimulated_1",
    "unstimulated_2",
    "unstimulated_3",
    "fresh_1",
    "fresh_2",
    "fresh_3",
)
MHC_I_PROBE_GENES = ("B2M", "HLA-A", "HLA-B", "HLA-C", "TAPBP")
TAU_HOURS = 24.0
HORIZON_HOURS = 24.0
STEPS = 4
PERM_SEEDS = (101, 102, 103, 104, 105)
SWAP_COGNATE = 0.300


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _col_letter_to_idx(cell_ref: str) -> int:
    col = 0
    for ch in cell_ref:
        if ch.isalpha():
            col = col * 26 + (ord(ch.upper()) - ord("A") + 1)
        else:
            break
    return col - 1


def _load_shared_strings(z: zipfile.ZipFile) -> list[str]:
    if "xl/sharedStrings.xml" not in z.namelist():
        return []
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    root = ET.fromstring(z.read("xl/sharedStrings.xml"))
    out: list[str] = []
    for si in root.findall("m:si", ns):
        out.append("".join(t.text or "" for t in si.findall(".//m:t", ns)))
    return out


def _cell_text(c: ET.Element, sst: list[str], ns: dict[str, str]) -> str:
    t = c.attrib.get("t", "")
    v = c.find("m:v", ns)
    if v is not None and v.text is not None:
        return sst[int(v.text)] if t == "s" else v.text
    is_el = c.find("m:is", ns)
    if is_el is not None:
        return "".join(x.text or "" for x in is_el.findall(".//m:t", ns))
    return ""


def load_baselines_only(xlsx_path: Path) -> tuple[list[str], dict[str, np.ndarray]]:
    """Read ONLY gene_id->gene_name (Sheet 2) and ALLOWED_BASELINE_COLS raw counts (Sheet 1)."""
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(xlsx_path) as z:
        sst = _load_shared_strings(z)

        # Pass 1: gene_id -> gene_name from Sheet 2 ('FPKM'), ignoring ALL expression columns.
        id_to_sym: dict[str, str] = {}
        with z.open("xl/worksheets/sheet2.xml") as fh:
            for _, elem in ET.iterparse(fh, events=("end",)):
                if not elem.tag.endswith("}row"):
                    continue
                rnum = elem.attrib.get("r", "")
                if rnum == "1":
                    elem.clear()
                    continue
                gid = ""
                gname = ""
                for c in elem:
                    cidx = _col_letter_to_idx(c.attrib.get("r", ""))
                    if cidx == 0:
                        gid = _cell_text(c, sst, ns).strip()
                    elif cidx == 1:
                        gname = _cell_text(c, sst, ns).strip().upper()
                        break
                if gid and gname:
                    id_to_sym[gid] = gname
                elem.clear()

        # Pass 2: raw counts for ALLOWED_BASELINE_COLS ONLY from Sheet 1 ('readcounts').
        col_map: dict[int, str] = {}
        acc: dict[str, dict[str, float]] = {}
        with z.open("xl/worksheets/sheet1.xml") as fh:
            for _, elem in ET.iterparse(fh, events=("end",)):
                if not elem.tag.endswith("}row"):
                    continue
                rnum = elem.attrib.get("r", "")
                if rnum == "1":
                    for c in elem:
                        cidx = _col_letter_to_idx(c.attrib.get("r", ""))
                        hdr = _cell_text(c, sst, ns).strip()
                        if hdr in ALLOWED_BASELINE_COLS:
                            col_map[cidx] = hdr
                    missing = [k for k in ALLOWED_BASELINE_COLS if k not in col_map.values()]
                    if missing:
                        raise ValueError(f"Missing baseline columns: {missing}")
                    elem.clear()
                    continue
                gid = ""
                vals: dict[str, float] = {}
                for c in elem:
                    cidx = _col_letter_to_idx(c.attrib.get("r", ""))
                    if cidx == 0:
                        gid = _cell_text(c, sst, ns).strip()
                    elif cidx in col_map:
                        txt = _cell_text(c, sst, ns).strip()
                        if txt:
                            vals[col_map[cidx]] = float(txt)
                sym = id_to_sym.get(gid)
                if sym:
                    slot = acc.setdefault(sym, {k: 0.0 for k in ALLOWED_BASELINE_COLS})
                    for k, v in vals.items():
                        slot[k] += v
                elem.clear()

    genes = sorted(acc.keys())
    out: dict[str, np.ndarray] = {}
    for k in ALLOWED_BASELINE_COLS:
        raw = np.array([acc[g][k] for g in genes], dtype=np.float64)
        total = float(np.sum(raw))
        cpm = raw * (1e6 / total) if total > 0.0 else raw
        out[k] = np.log1p(cpm)
    return genes, out


def _run_stage_a_core(
    genes: list[str],
    bundle_bytes: bytes,
    x_fresh: np.ndarray,
    x_unstim: np.ndarray,
) -> dict[str, np.ndarray | dict]:
    """Pure simulation core (executed remotely inside Modal)."""
    import tempfile
    from pathlib import Path as _Path

    from cellduoreplay.cli import load_v1_operator
    from simulator.pairwise_cytosig import EdgeContext

    with tempfile.NamedTemporaryFile(suffix=".npz", delete=False) as tf:
        tf.write(bundle_bytes)
        tmp_bundle = _Path(tf.name)
    try:
        op_model, op_cb, _ = load_v1_operator(
            genes, tmp_bundle, enable_synapse=True, target_replenished=True
        )
    finally:
        tmp_bundle.unlink(missing_ok=True)

    g2i = {g: i for i, g in enumerate(genes)}
    x_tprobe = np.zeros(len(genes), dtype=np.float64)
    for g in MHC_I_PROBE_GENES:
        if g in g2i:
            x_tprobe[g2i[g]] = 5.0

    adj_2w = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.float64)
    adj_1w = np.array([[0.0, 0.0], [1.0, 0.0]], dtype=np.float64)
    rate = float(HORIZON_HOURS / TAU_HOURS)

    def _sim_arm(x_eff: np.ndarray) -> dict[str, np.ndarray | dict]:
        states = np.stack([x_eff, x_tprobe], axis=0)
        ones2 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.float64)
        ec_full = EdgeContext(
            contact=ones2,
            soluble=ones2,
            cognate=np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.float64),
        )
        ec_one_eff = EdgeContext(
            contact=np.array([[0.0, 1.0], [0.0, 0.0]], dtype=np.float64),
            soluble=np.array([[0.0, 1.0], [0.0, 0.0]], dtype=np.float64),
            cognate=np.array([[0.0, 1.0], [0.0, 0.0]], dtype=np.float64),
        )
        ec_swap = EdgeContext(
            contact=ones2,
            soluble=ones2,
            cognate=np.array([[0.0, SWAP_COGNATE], [SWAP_COGNATE, 0.0]], dtype=np.float64),
        )
        adj_one_eff = np.array([[0.0, 1.0], [0.0, 0.0]], dtype=np.float64)
        p_cb = op_cb.rollout(
            states, adj_2w, n_steps=STEPS, dt=1.0,
            homeostatic_targets=states, relaxation_rate=rate, edge_context=ec_full,
        )[0]
        p_2w = op_model.rollout(
            states, adj_2w, n_steps=STEPS, dt=1.0,
            homeostatic_targets=states, relaxation_rate=rate, edge_context=ec_full,
        )[0]
        p_1w = op_model.rollout(
            states, adj_one_eff, n_steps=STEPS, dt=1.0,
            homeostatic_targets=states, relaxation_rate=rate, edge_context=ec_one_eff,
        )[0]
        p_sw = op_model.rollout(
            states, adj_2w, n_steps=STEPS, dt=1.0,
            homeostatic_targets=states, relaxation_rate=rate, edge_context=ec_swap,
        )[0]

        perm_ds = []
        for seed in PERM_SEEDS:
            rng = np.random.default_rng(seed)
            xp = x_tprobe[rng.permutation(len(genes))]
            st_p = np.stack([x_eff, xp], axis=0)
            p_p = op_model.rollout(
                st_p, adj_2w, n_steps=STEPS, dt=1.0,
                homeostatic_targets=st_p, relaxation_rate=rate, edge_context=ec_full,
            )[0]
            perm_ds.append(p_p - p_cb)

        stab = op_model.check_rollout_stability(
            states, adj_2w, n_steps=STEPS, dt=1.0,
            homeostatic_targets=states, relaxation_rate=rate, edge_context=ec_full,
        )
        return {
            "sig_d_2w": (p_2w - p_cb).astype(np.float32),
            "sig_d_1w": (p_1w - p_cb).astype(np.float32),
            "sig_d_swap": (p_sw - p_cb).astype(np.float32),
            "sig_d_perm_mean": np.mean(np.stack(perm_ds, axis=0), axis=0).astype(np.float32),
            "sig_d_perm_all": np.stack(perm_ds, axis=0).astype(np.float32),
            "stability": {
                "contractive": bool(stab["contractive"]),
                "max_rho_off": float(stab["max_rho_off"]),
                "max_real_eig_total": float(stab["max_real_eig_total"]),
                "t0_rho_off": float(stab["t0"]["rho_off"]),
                "t_end_rho_off": float(stab["t_end"]["rho_off"]),
            },
        }

    return {
        "fresh": _sim_arm(x_fresh),
        "unstim": _sim_arm(x_unstim),
    }


def main() -> None:
    import modal

    FROZEN_DIR.mkdir(parents=True, exist_ok=True)
    if not DATA_XLSX.exists():
        raise FileNotFoundError(f"Missing {DATA_XLSX}")
    if not BUNDLE_PATH.exists():
        raise FileNotFoundError(f"Missing {BUNDLE_PATH}")

    print("[Stage-A] Loading ONLY 0h baseline columns from GSE215086...")
    genes, baselines = load_baselines_only(DATA_XLSX)
    x_fresh = np.mean([baselines["fresh_1"], baselines["fresh_2"], baselines["fresh_3"]], axis=0)
    x_unstim = np.mean(
        [baselines["unstimulated_1"], baselines["unstimulated_2"], baselines["unstimulated_3"]],
        axis=0,
    )
    print(f"[Stage-A] Loaded {len(genes)} HGNC genes across {len(ALLOWED_BASELINE_COLS)} 0h baseline columns.")

    bundle_bytes = BUNDLE_PATH.read_bytes()

    image = (
        modal.Image.debian_slim(python_version="3.13")
        .pip_install("numpy", "scipy")
        .add_local_python_source("cellduoreplay", "simulator")
    )
    app = modal.App("cellduoreplay-phase29-stage-a")

    @app.function(image=image, cpu=2, memory=4096, timeout=300, serialized=True)
    def run_remote(
        g_list: list[str], b_bytes: bytes, xf: np.ndarray, xu: np.ndarray
    ) -> dict:
        return _run_stage_a_core(g_list, b_bytes, xf, xu)

    print("[Stage-A] Submitting frozen rollout to Modal...")
    with app.run():
        res = run_remote.remote(genes, bundle_bytes, x_fresh, x_unstim)

    save_dict: dict[str, np.ndarray] = {"genes": np.asarray(genes, dtype=str)}
    for arm in ("fresh", "unstim"):
        for k in ("sig_d_2w", "sig_d_1w", "sig_d_swap", "sig_d_perm_mean", "sig_d_perm_all"):
            save_dict[f"{arm}_{k}"] = res[arm][k]
    np.savez_compressed(PREDS_NPZ, **save_dict)

    manifest = {
        "study": "GSE215086",
        "phase": "phase29",
        "stage": "STAGE_A_FROZEN",
        "species": "human",
        "bundle_file": str(BUNDLE_PATH.relative_to(REPO_ROOT)).replace("\\", "/"),
        "bundle_sha256": sha256_file(BUNDLE_PATH),
        "input_xlsx_sha256": sha256_file(DATA_XLSX),
        "allowed_baseline_cols": list(ALLOWED_BASELINE_COLS),
        "held_out_cols_unopened": [
            "activated_1", "activated_2", "activated_3",
            "hypofunction_1", "hypofunction_2", "hypofunction_3",
            "M28Z-BKO_1", "M28Z-BKO_2", "M28Z-BKO_3",
            "M28Z-IKO_1", "M28Z-IKO_2", "M28Z-IKO_3",
        ],
        "n_genes": len(genes),
        "horizon_hours": HORIZON_HOURS,
        "steps": STEPS,
        "swap_cognate": SWAP_COGNATE,
        "perm_seeds": list(PERM_SEEDS),
        "preds_npz": str(PREDS_NPZ.relative_to(REPO_ROOT)).replace("\\", "/"),
        "preds_npz_sha256": sha256_file(PREDS_NPZ),
        "executed_on": "modal",
        "stability": {
            "fresh": res["fresh"]["stability"],
            "unstim": res["unstim"]["stability"],
        },
        "preregistered_gates": {
            "G1_fresh_q1_p20": "P@20 >= 0.15 and dir_acc >= 0.65 (activated vs fresh 24h)",
            "G2_fresh_q2_progeny": "PROGENy Spearman >= 0.40 and TCR_effector_sign > 0",
            "G3_controls": "2w P@20 > 1w P@20 and 2w P@20 > 5-seed perm mean P@20",
            "G4_safety": "contractive=True and max_rho_off < 1.0 and max_real_eig_total < 1.0",
        },
    }
    MANIFEST_JSON.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"[Stage-A] FROZEN predictions saved to {PREDS_NPZ}")
    print(f"[Stage-A] preds_npz_sha256 = {manifest['preds_npz_sha256']}")
    print(f"[Stage-A] fresh stability  = {manifest['stability']['fresh']}")
    print(f"[Stage-A] unstim stability = {manifest['stability']['unstim']}")


if __name__ == "__main__":
    main()
