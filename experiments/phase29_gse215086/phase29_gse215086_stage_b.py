"""Phase 29 Stage-B (REVEAL): Score frozen Modal Stage-A predictions against real GSE215086 24h CAR-T co-culture.

Fails closed if `gse215086_stage_a_preds.npz` SHA-256 does not match `gse215086_stage_a_manifest.json`.
"""
from __future__ import annotations

import hashlib
import json
import sys
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from cellduoreplay.cli import load_progeny_from_bundle

DATA_XLSX = REPO_ROOT / "benchmarks" / "data" / "gse215086" / "GSE215086_Human_lowratio_model_readcounts_FPKM.xlsx"
BUNDLE_PATH = REPO_ROOT / "benchmarks" / "data" / "v1_bundles" / "cellduoreplay_v1_human.npz"
FROZEN_DIR = REPO_ROOT / "benchmarks" / "phase29_frozen"
PREDS_NPZ = FROZEN_DIR / "gse215086_stage_a_preds.npz"
MANIFEST_JSON = FROZEN_DIR / "gse215086_stage_a_manifest.json"
REPORT_JSON = FROZEN_DIR / "gse215086_stage_b_report.json"

TCR_EFFECTOR_GENES = (
    "IFNG", "TNF", "GZMB", "GZMA", "PRF1", "IL2",
    "CSF2", "FASLG", "CD69", "TNFRSF9", "CCL3", "CCL4",
)
REVEAL_COLS = (
    "unstimulated_1", "unstimulated_2", "unstimulated_3",
    "fresh_1", "fresh_2", "fresh_3",
    "activated_1", "activated_2", "activated_3",
)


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
    return ["".join(t.text or "" for t in si.findall(".//m:t", ns)) for si in root.findall("m:si", ns)]


def _cell_text(c: ET.Element, sst: list[str], ns: dict[str, str]) -> str:
    t = c.attrib.get("t", "")
    v = c.find("m:v", ns)
    if v is not None and v.text is not None:
        return sst[int(v.text)] if t == "s" else v.text
    is_el = c.find("m:is", ns)
    if is_el is not None:
        return "".join(x.text or "" for x in is_el.findall(".//m:t", ns))
    return ""


def load_reveal_counts(xlsx_path: Path, genes: list[str]) -> dict[str, np.ndarray]:
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(xlsx_path) as z:
        sst = _load_shared_strings(z)
        id_to_sym: dict[str, str] = {}
        with z.open("xl/worksheets/sheet2.xml") as fh:
            for _, elem in ET.iterparse(fh, events=("end",)):
                if not elem.tag.endswith("}row"):
                    continue
                if elem.attrib.get("r", "") == "1":
                    elem.clear()
                    continue
                gid, gname = "", ""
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

        col_map: dict[int, str] = {}
        acc: dict[str, dict[str, float]] = {}
        with z.open("xl/worksheets/sheet1.xml") as fh:
            for _, elem in ET.iterparse(fh, events=("end",)):
                if not elem.tag.endswith("}row"):
                    continue
                if elem.attrib.get("r", "") == "1":
                    for c in elem:
                        cidx = _col_letter_to_idx(c.attrib.get("r", ""))
                        hdr = _cell_text(c, sst, ns).strip()
                        if hdr in REVEAL_COLS:
                            col_map[cidx] = hdr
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
                    slot = acc.setdefault(sym, {k: 0.0 for k in REVEAL_COLS})
                    for k, v in vals.items():
                        slot[k] += v
                elem.clear()

    out: dict[str, np.ndarray] = {}
    for k in REVEAL_COLS:
        raw = np.array([acc.get(g, {}).get(k, 0.0) for g in genes], dtype=np.float64)
        total = float(np.sum(raw))
        out[k] = np.log1p(raw * (1e6 / total) if total > 0.0 else raw)
    return out


def _score_vector(
    pred: np.ndarray,
    obs: np.ndarray,
    genes: list[str],
    progeny: dict[str, dict[str, float]],
    *,
    obs_thresh: float = 1.0,
    top_k: int = 20,
) -> dict[str, float]:
    n = len(genes)
    nz = np.abs(pred) > 1e-6
    n_pred = int(np.sum(nz))
    obs_up = obs >= obs_thresh
    base_rate = float(np.mean(obs_up)) if n > 0 else 0.0

    # Top-K positive precision
    pos_idx = np.where(pred > 1e-6)[0]
    if pos_idx.size == 0:
        p20 = 0.0
    else:
        order = pos_idx[np.argsort(-pred[pos_idx])]
        sel = order[:top_k]
        p20 = float(np.mean(obs_up[sel]))

    # Direction accuracy on top-K |pred|
    if nz.any():
        ord_abs = np.where(nz)[0][np.argsort(-np.abs(pred[nz]))][:top_k]
        dir_acc = float(np.mean(np.sign(pred[ord_abs]) == np.sign(obs[ord_abs])))
    else:
        dir_acc = 0.0

    # PROGENy Spearman
    g2i = {g: i for i, g in enumerate(genes)}
    pw_pred, pw_obs = [], []
    for pw, weights in sorted(progeny.items()):
        p_s, o_s = 0.0, 0.0
        for g, w in weights.items():
            gi = g2i.get(g)
            if gi is not None:
                p_s += float(w) * float(pred[gi])
                o_s += float(w) * float(obs[gi])
        pw_pred.append(p_s)
        pw_obs.append(o_s)
    if np.std(pw_pred) > 0 and np.std(pw_obs) > 0:
        prog_sp = float(spearmanr(pw_pred, pw_obs).statistic)
    else:
        prog_sp = 0.0

    # TCR effector mean delta
    eff_idx = [g2i[g] for g in TCR_EFFECTOR_GENES if g in g2i]
    eff_pred = float(np.mean(pred[eff_idx])) if eff_idx else 0.0
    eff_obs = float(np.mean(obs[eff_idx])) if eff_idx else 0.0
    eff_sign = 1.0 if (eff_pred > 0 and eff_obs > 0) or (eff_pred < 0 and eff_obs < 0) else 0.0

    enr = (p20 / base_rate) if base_rate > 0 else 0.0
    return {
        "n_pred_nz": n_pred,
        "p_at_20": round(p20, 4),
        "base_rate": round(base_rate, 4),
        "enrichment_x": round(enr, 2),
        "dir_acc": round(dir_acc, 4),
        "progeny_spearman": round(prog_sp, 4),
        "tcr_eff_pred": round(eff_pred, 4),
        "tcr_eff_obs": round(eff_obs, 4),
        "tcr_eff_sign": eff_sign,
    }


def main() -> None:
    manifest = json.loads(MANIFEST_JSON.read_text(encoding="utf-8"))
    actual_sha = sha256_file(PREDS_NPZ)
    if actual_sha != manifest["preds_npz_sha256"]:
        raise RuntimeError(
            f"FREEZE LOCK VIOLATION: expected {manifest['preds_npz_sha256']}, got {actual_sha}"
        )
    print(f"[Stage-B] Freeze lock verified: {actual_sha}")

    with np.load(PREDS_NPZ, allow_pickle=False) as z:
        genes = [str(g) for g in z["genes"].tolist()]
        preds = {k: z[k].astype(np.float64) for k in z.files if k != "genes"}

    progeny = load_progeny_from_bundle(BUNDLE_PATH)
    counts = load_reveal_counts(DATA_XLSX, genes)

    x_act = np.mean([counts["activated_1"], counts["activated_2"], counts["activated_3"]], axis=0)
    x_fresh = np.mean([counts["fresh_1"], counts["fresh_2"], counts["fresh_3"]], axis=0)
    x_unstim = np.mean([counts["unstimulated_1"], counts["unstimulated_2"], counts["unstimulated_3"]], axis=0)

    obs_fresh = x_act - x_fresh
    obs_unstim = x_act - x_unstim

    results = {}
    for arm, obs in (("fresh", obs_fresh), ("unstim", obs_unstim)):
        results[arm] = {
            "two_way": _score_vector(preds[f"{arm}_sig_d_2w"], obs, genes, progeny),
            "one_way": _score_vector(preds[f"{arm}_sig_d_1w"], obs, genes, progeny),
            "partner_swap": _score_vector(preds[f"{arm}_sig_d_swap"], obs, genes, progeny),
            "perm_mean": _score_vector(preds[f"{arm}_sig_d_perm_mean"], obs, genes, progeny),
        }

    f2w = results["fresh"]["two_way"]
    f1w = results["fresh"]["one_way"]
    fprm = results["fresh"]["perm_mean"]
    stab = manifest["stability"]["fresh"]

    gates = {
        "G1_fresh_q1_p20": bool(f2w["p_at_20"] >= 0.15 and f2w["dir_acc"] >= 0.65),
        "G2_fresh_q2_progeny": bool(f2w["progeny_spearman"] >= 0.40 and f2w["tcr_eff_sign"] > 0),
        "G3_controls": bool(f2w["p_at_20"] > f1w["p_at_20"] and f2w["p_at_20"] > fprm["p_at_20"]),
        "G4_safety": bool(
            stab["contractive"] and stab["max_rho_off"] < 1.0 and stab["max_real_eig_total"] < 1.0
        ),
    }

    report = {
        "study": "GSE215086",
        "phase": "phase29",
        "stage": "STAGE_B_REVEAL",
        "preds_npz_sha256": actual_sha,
        "gates": gates,
        "gates_passed": f"{sum(gates.values())}/{len(gates)}",
        "results": results,
    }
    REPORT_JSON.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
