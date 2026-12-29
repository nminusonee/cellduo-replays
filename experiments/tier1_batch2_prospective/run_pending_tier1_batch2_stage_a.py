"""Prospective Tier-1 Batch-2 Stage-A (FREEZE on Modal) for PENDINGTESTS.md:
  1. GSE270399: Human CD22.CAR-T +/- MT-SLP-76 (0h -> 5h -> 24h, 10x 5' scRNA-seq)
  2. GSE272300: Human FACS-sorted CD8+ & CD4+ CS1-CAR-T +/- MM1S (24h, bulk RNA-seq)
  3. GSE218791: Human CD19 / CD72 / Empty CAR-T +/- SEM B-ALL (24h, bulk RSEM)
  4. GSE300381: Human CG1.CAR & CG1.ZZ.CAR.LCK T cells + AML (Day 0 -> Day 1 [24h] & Day 5 [120h], bulk Salmon)
  5. GSE220729: Human OVCAR5 + CD8+ supernatant / IFN-g + TNF-a (2h/6h/12h/24h, bulk Salmon)

Strict Zero-Leakage Protocol:
  - Downloads ONLY baseline / unstimulated GSMs inside Modal:
      * GSE270399: GSM8341979 (CAR unstim), GSM8341982 (CAR+SLP-76 unstim)
      * GSE272300: GSE272300_read_counts.txt.gz (reads ONLY Veh-1/2 CD8 & CD4 baseline columns;
        all coVeh/TAK/coTAK outcome columns are immediately discarded without inspection)
      * GSE218791: GSM6756609..6756611 (CD19 notumor 1..3), GSM6756615..6756617 (CD72 notumor 1..3),
        GSM6756621..6756623 (Empty notumor 1..3)
      * GSE300381: 8 day-0 GSMs (GSM9059359..362, GSM9059375..376, GSM9059381..382; L001+L002 summed)
      * GSE220729: 4 unstim GSMs (GSM6813155 2h, GSM6813158 6h, GSM6813170 12h, GSM6813182 24h)
  - NEVER downloads or reads any co-culture / stimulated outcome GSMs.
  - Performs full Stage-A QC (units, NaNs, integer UMI/count check, mapped fraction, marker purity,
    g(probe <- TC) == 0.0 on TCR-zeroed probes, non-T-cell zero-leak < 1e-12 on OVCAR5,
    per-step contractivity max_rho_off < 1.0).
  - Freezes v1_baseline and v2_full predictions to
    `benchmarks/pending_tier1_batch2_frozen/{gse}_stage_a_preds.npz` + SHA-256 manifests.
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

V1_BUNDLE = REPO_ROOT / "benchmarks" / "data" / "v1_bundles" / "cellduoreplay_v1_human.npz"
V2_BUNDLE = REPO_ROOT / "benchmarks" / "data" / "v2_bundles" / "cellduoreplay_v2_human.npz"
ENS_TO_SYM = REPO_ROOT / "benchmarks" / "data" / "external_coculture_phase18" / "raw" / "ens_to_sym.json"
TX2GENE = REPO_ROOT / "benchmarks" / "data" / "phase26_priors" / "gencode_v44_tx2gene.tsv"
FROZEN_DIR = REPO_ROOT / "benchmarks" / "pending_tier1_batch2_frozen"

PERM_SEEDS = (501, 502, 503, 504, 505)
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


def run_batch2_stage_a_remote(study: str, payload: dict) -> tuple[str, dict]:
    import shutil
    import tempfile
    from pathlib import Path

    tmp_dir = Path(tempfile.mkdtemp(prefix=f"tier1_batch2_stage_a_{study}_"))
    try:
        return study, _run_batch2_stage_a_body(study, payload, tmp_dir)
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


def _run_batch2_stage_a_body(study: str, payload: dict, tmp_dir: Path) -> dict:
    import csv
    import gzip
    import json
    import math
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

    ens_raw = json.loads(payload["ens_to_sym_bytes"].decode("utf-8"))
    ens_to_sym: dict[str, str] = {}
    for k, v in ens_raw.items():
        if v and not str(v).startswith("ENSG"):
            ku = str(k).strip().upper()
            vu = str(v).strip().upper()
            ens_to_sym[ku] = vu
            ens_to_sym[ku.split(".")[0]] = vu

    tx2gene: dict[str, str] = {}
    for line in payload["tx2gene_bytes"].decode("utf-8", errors="ignore").splitlines():
        parts = line.strip().split("\t")
        if len(parts) >= 2 and parts[0] and parts[1]:
            tk = parts[0].strip().upper()
            sy = parts[1].strip().upper()
            tx2gene[tk] = sy
            tx2gene[tk.split(".")[0]] = sy

    def map_gene_id(raw_id: str) -> str | None:
        s = raw_id.strip().strip('"').strip("'").upper()
        if not s or s.startswith("__") or s in ("NA", "NAN", "NONE"):
            return None
        if "_ENSG" in s:
            left = s.split("_ENSG", 1)[0].strip()
            if left and not left.startswith("ENSG"):
                return left
            right = "ENSG" + s.split("_ENSG", 1)[1].split(".")[0]
            return ens_to_sym.get(right)
        if s.startswith("ENSG") and "_" in s:
            parts = s.split("_", 1)
            if parts[1] and not parts[1].startswith("ENSG"):
                return parts[1]
            return ens_to_sym.get(parts[0].split(".")[0])
        if s.startswith("ENSG"):
            return ens_to_sym.get(s) or ens_to_sym.get(s.split(".")[0])
        if s.startswith("ENST"):
            return tx2gene.get(s) or tx2gene.get(s.split(".")[0])
        return s

    def fetch(url: str, name: str, timeout: int = 120, max_retries: int = 3) -> Path:
        dst = tmp_dir / name
        last_err: Exception | None = None
        for attempt in range(max_retries):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "CellduoReplay/1.0.1"})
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

    def parse_count_table_gz(path: Path) -> tuple[dict[str, float], dict]:
        """Parse single-sample RSEM or Salmon TSV.GZ to {HGNC: count} + QC."""
        acc: dict[str, float] = {}
        n_rows = 0
        n_mapped_rows = 0
        total_raw_counts = 0.0
        mapped_counts = 0.0
        n_nans = 0
        min_v = float("inf")
        max_v = float("-inf")
        with gzip.open(path, "rt", encoding="utf-8", errors="ignore") as fh:
            header_line = fh.readline()
            delim = "\t" if "\t" in header_line else ","
            header = [c.strip().strip('"') for c in header_line.rstrip("\r\n").split(delim)]
            hl = [c.lower() for c in header]
            # Detect gene ID col and count col
            id_col = 0
            for cand in ("gene_id", "name", "gene", "gene_symbol", "symbol", "target_id"):
                if cand in hl:
                    id_col = hl.index(cand)
                    break
            val_col = None
            for cand in ("expected_count", "numreads", "counts", "count", "est_counts", "read_count"):
                if cand in hl:
                    val_col = hl.index(cand)
                    break
            if val_col is None:
                # Fallback: last numeric column or col 1
                val_col = 4 if len(header) >= 5 else 1
            val_col_name = header[val_col] if val_col < len(header) else f"col_{val_col}"
            for line in fh:
                if not line.strip():
                    continue
                parts = line.rstrip("\r\n").split(delim)
                if len(parts) <= max(id_col, val_col):
                    continue
                raw_id = parts[id_col].strip().strip('"')
                if raw_id.startswith("__"):
                    continue
                try:
                    v = float(parts[val_col])
                except ValueError:
                    continue
                if not math.isfinite(v):
                    n_nans += 1
                    continue
                n_rows += 1
                min_v = min(min_v, v)
                max_v = max(max_v, v)
                total_raw_counts += max(v, 0.0)
                sym = map_gene_id(raw_id)
                if sym:
                    n_mapped_rows += 1
                    mapped_counts += max(v, 0.0)
                    acc[sym] = acc.get(sym, 0.0) + max(v, 0.0)
        qc = {
            "val_col": val_col_name,
            "n_rows": n_rows,
            "n_mapped_rows": n_mapped_rows,
            "mapped_count_frac": round(mapped_counts / max(total_raw_counts, 1.0), 5),
            "n_nans": n_nans,
            "min_val": round(min_v, 4) if n_rows else 0.0,
            "max_val": round(max_v, 2) if n_rows else 0.0,
            "lib_counts": round(mapped_counts, 2),
        }
        return acc, qc

    def counts_to_log2cpm(acc: dict[str, float], genes: list[str]) -> np.ndarray:
        cnt = np.array([acc.get(g, 0.0) for g in genes], dtype=np.float64)
        lib = float(cnt.sum())
        return np.log2(cnt / max(lib, 1.0) * 1e6 + 1.0)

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

    def make_soluble_probe(genes: list[str], rms_ref: float, active_ligands: tuple[str, ...]) -> np.ndarray:
        """Pure soluble-cytokine sender probe for tumor-only supernatant/cytokine assays."""
        g2i = {g: i for i, g in enumerate(genes)}
        probe = np.zeros(len(genes), dtype=np.float64)
        for g in active_ligands:
            if g in g2i:
                probe[g2i[g]] = 3.0 * rms_ref
        return probe

    def pick_markers(genes: list[str], vec: np.ndarray, names: tuple[str, ...]) -> dict[str, float]:
        g2i = {g: i for i, g in enumerate(genes)}
        return {nm: round(float(vec[g2i[nm]]), 3) if nm in g2i else -1.0 for nm in names}

    perm_seeds = [int(s) for s in payload["perm_seeds"]]
    swap_cog = float(payload["swap_cognate"])
    tau = float(payload["tau_hours"])

    adj_2w = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.float64)
    adj_1w_tc = np.array([[0.0, 0.0], [1.0, 0.0]], dtype=np.float64)  # probe(0) -> tc(1)
    adj_1w_tum = np.array([[0.0, 1.0], [0.0, 0.0]], dtype=np.float64)  # probe(1) -> tumor(0)
    adj_0 = np.zeros((2, 2), dtype=np.float64)
    ctx_cog = EdgeContext(contact=np.ones((2, 2)), soluble=np.ones((2, 2)), cognate=np.ones((2, 2)), checkpoint_blockade=np.zeros((2, 2)))
    ctx_noncog = EdgeContext(contact=np.ones((2, 2)), soluble=np.ones((2, 2)), cognate=np.full((2, 2), swap_cog), checkpoint_blockade=np.zeros((2, 2)))
    ctx_sol = EdgeContext(contact=np.zeros((2, 2)), soluble=np.ones((2, 2)), cognate=np.zeros((2, 2)), checkpoint_blockade=np.zeros((2, 2)))

    def freeze_tcell_sample(
        op_v1: PairwiseCytoSigOperator,
        op_v2: PairwiseCytoSigOperator,
        genes: list[str],
        tc_vec: np.ndarray,
        prefix: str,
        horizons: list[tuple[str, float, int]],
        arrays: dict[str, np.ndarray],
        *,
        cognate_ctx: EdgeContext = ctx_cog,
        include_noncog_swap: bool = True,
        check_stability: bool = True,
    ) -> dict:
        s_tc = float(np.sqrt(np.mean(np.square(tc_vec))))
        prb = make_tumor_probe(genes, s_tc)
        s_prb = float(np.sqrt(np.mean(np.square(prb))))
        g_tc = float(op_v2._compute_synapse_gate(tc_vec, prb, s_tc, s_prb, contact=1.0, cognate=1.0, dose=1.0))
        g_prb = float(op_v2._compute_synapse_gate(prb, tc_vec, s_prb, s_tc, contact=1.0, cognate=1.0, dose=1.0))
        if g_prb != 0.0:
            raise RuntimeError(f"TCR-zeroed tumor probe leaked g(probe<-TC)={g_prb} != 0.0 for {prefix}")
        st0 = np.stack([prb, tc_vec], axis=0)
        arrays[f"{prefix}__tc_0"] = tc_vec.astype(np.float32)

        stab_summary: dict[str, dict] = {}
        for arm_name, op in (("v1_baseline", op_v1), ("v2_full", op_v2)):
            for h_tag, hours, k in horizons:
                rate = hours / tau
                y_cb = op.rollout(st0, adj_0, n_steps=k, dt=1.0, homeostatic_targets=st0, relaxation_rate=rate, edge_context=cognate_ctx)
                y_2w = op.rollout(st0, adj_2w, n_steps=k, dt=1.0, homeostatic_targets=st0, relaxation_rate=rate, edge_context=cognate_ctx)
                y_1w = op.rollout(st0, adj_1w_tc, n_steps=k, dt=1.0, homeostatic_targets=st0, relaxation_rate=rate, edge_context=cognate_ctx)
                arrays[f"{prefix}__{arm_name}__{h_tag}__k{k}__tc_2w"] = (y_2w[1] - y_cb[1]).astype(np.float32)
                arrays[f"{prefix}__{arm_name}__{h_tag}__k{k}__tc_1w"] = (y_1w[1] - y_cb[1]).astype(np.float32)
                arrays[f"{prefix}__{arm_name}__{h_tag}__k{k}__tc_cb"] = y_cb[1].astype(np.float32)
                if include_noncog_swap:
                    y_sw = op.rollout(st0, adj_2w, n_steps=k, dt=1.0, homeostatic_targets=st0, relaxation_rate=rate, edge_context=ctx_noncog)
                    arrays[f"{prefix}__{arm_name}__{h_tag}__k{k}__tc_sw"] = (y_sw[1] - y_cb[1]).astype(np.float32)
                # 5-seed sender permutation control
                perm_deltas = []
                for sd in perm_seeds:
                    rng = np.random.default_rng(sd)
                    p_prb = prb[rng.permutation(len(genes))]
                    st_p = np.stack([p_prb, tc_vec], axis=0)
                    yp = op.rollout(st_p, adj_2w, n_steps=k, dt=1.0, homeostatic_targets=st_p, relaxation_rate=rate, edge_context=cognate_ctx)
                    perm_deltas.append(yp[1] - y_cb[1])
                arrays[f"{prefix}__{arm_name}__{h_tag}__k{k}__tc_perm"] = np.mean(perm_deltas, axis=0).astype(np.float32)
                if check_stability and k == horizons[0][2]:
                    stb = op.check_rollout_stability(st0, adj_2w, n_steps=k, dt=1.0, homeostatic_targets=st0, relaxation_rate=rate, edge_context=cognate_ctx)
                    stab_summary[f"{arm_name}__{h_tag}"] = {
                        "contractive": bool(stb["contractive"]),
                        "max_rho_off": round(float(stb["max_rho_off"]), 6),
                    }
        return {
            "gate_tc_from_probe": round(g_tc, 5),
            "gate_probe_from_tc": round(g_prb, 8),
            "stability": stab_summary,
        }

    # =========================================================================
    # 1. GSE270399 — CD22.CAR-T +/- MT-SLP-76 (0h -> 5h -> 24h, scRNA-seq)
    # =========================================================================
    if study == "GSE270399":
        print("[Stage-A] GSE270399 (0h unstimulated GSM8341979 & GSM8341982 ONLY)...", flush=True)
        p_a1 = fetch("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8341nnn/GSM8341979/suppl/GSM8341979_A1_rna.h5", "GSM8341979_A1.h5")
        p_d1 = fetch("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8341nnn/GSM8341982/suppl/GSM8341982_D1_rna.h5", "GSM8341982_D1.h5")
        sub_a1, syms_a1, qc_a1 = read_10x_h5(p_a1)
        sub_d1, syms_d1, qc_d1 = read_10x_h5(p_d1)

        genes_270: list[str] | None = None
        arrays_270: dict[str, np.ndarray] = {}
        qc_270: dict[str, dict] = {}
        vecs_270: dict[str, np.ndarray] = {}

        for tag, sub, syms, h5_qc in (("car", sub_a1, syms_a1, qc_a1), ("car_slp76", sub_d1, syms_d1, qc_d1)):
            umi = np.asarray(sub.sum(axis=0)).ravel().astype(np.float64)
            cd3 = marker_sums(sub, syms, ("CD3D", "CD3E", "CD3G"))
            cd8 = marker_sums(sub, syms, ("CD8A", "CD8B"))
            cd4 = marker_sums(sub, syms, ("CD4",))
            b_tum = marker_sums(sub, syms, ("CD19", "CD22", "MS4A1"))
            cd8_mask = (umi >= 500.0) & (cd3 >= 2.0) & (cd8 >= 1.0) & (cd4 == 0.0) & (b_tum == 0.0)
            allt_mask = (umi >= 500.0) & (cd3 >= 2.0) & (b_tum == 0.0)
            gs, v_cd8, lib_cd8 = pseudobulk_log2cpm(sub, syms, cd8_mask, ref_genes=genes_270)
            if genes_270 is None:
                genes_270 = gs
            _, v_allt, lib_allt = pseudobulk_log2cpm(sub, syms, allt_mask, ref_genes=genes_270)
            vecs_270[f"{tag}_cd8"] = v_cd8
            vecs_270[f"{tag}_allt"] = v_allt
            qc_270[tag] = {
                "h5_qc": h5_qc,
                "n_cd8": int(cd8_mask.sum()),
                "n_allt": int(allt_mask.sum()),
                "n_b_tumor_cells": int(((umi >= 500.0) & (b_tum >= 2.0)).sum()),
                "lib_cd8": round(lib_cd8, 1),
                "lib_allt": round(lib_allt, 1),
                "cd8_markers": pick_markers(genes_270, v_cd8, ("CD3D", "CD3E", "CD3G", "CD247", "CD8A", "CD8B", "CD4", "CD19", "CD22", "IFNG", "GZMB", "PRF1", "TNF", "LCP2")),
            }

        assert genes_270 is not None
        arrays_270["genes"] = np.asarray(genes_270, dtype=str)
        op_v1_270 = load_v1_operator(genes_270, v1_p)[0]
        op_v2_270 = load_v2_operator(genes_270, v2_p)[0]
        for key, vec in vecs_270.items():
            qc_270[f"freeze_{key}"] = freeze_tcell_sample(
                op_v1_270, op_v2_270, genes_270, vec, key,
                horizons=[("5h", 5.0, 4), ("24h", 24.0, 4), ("24h", 24.0, 8)],
                arrays=arrays_270,
                check_stability=key.endswith("_cd8"),
            )
        print("[Stage-A] GSE270399 DONE.", flush=True)
        return {"arrays": arrays_270, "qc": qc_270}

    # =========================================================================
    # 2. GSE272300 — FACS CD8+ & CD4+ CS1-CAR-T +/- MM1S (24h, bulk RNA-seq)
    # =========================================================================
    if study == "GSE272300":
        print("[Stage-A] GSE272300 (Veh-1/2 CD8 & CD4 baseline columns ONLY)...", flush=True)
        p_272 = fetch("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE272nnn/GSE272300/suppl/GSE272300_read_counts.txt.gz", "GSE272300_read_counts.txt.gz")
        with gzip.open(p_272, "rt", encoding="utf-8", errors="ignore") as fh:
            header_line = fh.readline()
            delim = "\t" if "\t" in header_line else ","
            header = [c.strip().strip('"') for c in header_line.rstrip("\r\n").split(delim)]
            base_cols: dict[str, int] = {}
            for idx, col in enumerate(header):
                cl = col.lower().replace("_", "-").replace(" ", "-")
                if "veh" in cl and "co" not in cl and "tak" not in cl:
                    base_cols[col] = idx
            if not base_cols:
                raise RuntimeError(f"Could not identify baseline Veh columns in GSE272300 header: {header}")
            acc_272: dict[str, dict[str, float]] = {col: {} for col in base_cols}
            n_rows_272 = 0
            n_mapped_272 = 0
            n_nans_272 = 0
            min_272 = float("inf")
            max_272 = float("-inf")
            for line in fh:
                if not line.strip():
                    continue
                parts = line.rstrip("\r\n").split(delim)
                raw_id = parts[0].strip().strip('"')
                if raw_id.startswith("__"):
                    continue
                n_rows_272 += 1
                sym = map_gene_id(raw_id)
                if not sym:
                    continue
                n_mapped_272 += 1
                for col, idx in base_cols.items():
                    if idx >= len(parts):
                        continue
                    try:
                        v = float(parts[idx])
                    except ValueError:
                        continue
                    if not math.isfinite(v):
                        n_nans_272 += 1
                        continue
                    min_272 = min(min_272, v)
                    max_272 = max(max_272, v)
                    acc_272[col][sym] = acc_272[col].get(sym, 0.0) + max(v, 0.0)

        genes_272 = sorted({g for d in acc_272.values() for g in d.keys()})
        arrays_272: dict[str, np.ndarray] = {"genes": np.asarray(genes_272, dtype=str)}
        op_v1_272 = load_v1_operator(genes_272, v1_p)[0]
        op_v2_272 = load_v2_operator(genes_272, v2_p)[0]
        qc_272: dict[str, dict] = {
            "matrix_qc": {
                "baseline_columns_used": sorted(base_cols.keys()),
                "n_rows": n_rows_272,
                "n_mapped_rows": n_mapped_272,
                "n_genes": len(genes_272),
                "n_nans": n_nans_272,
                "min_val": round(min_272, 4),
                "max_val": round(max_272, 2),
            }
        }
        for col in sorted(base_cols.keys()):
            safe_key = col.replace(" ", "_").replace("-", "_")
            vec = counts_to_log2cpm(acc_272[col], genes_272)
            lib = float(sum(acc_272[col].values()))
            fr = freeze_tcell_sample(
                op_v1_272, op_v2_272, genes_272, vec, safe_key,
                horizons=[("24h", 24.0, 4)],
                arrays=arrays_272,
                check_stability=("1" in safe_key),
            )
            qc_272[safe_key] = {
                "orig_col": col,
                "lib_counts": round(lib, 1),
                "markers": pick_markers(genes_272, vec, ("CD3D", "CD3E", "CD3G", "CD247", "CD8A", "CD8B", "CD4", "SLAMF7", "SDC1", "IFNG", "GZMB", "PRF1")),
                **fr,
            }
        print("[Stage-A] GSE272300 DONE.", flush=True)
        return {"arrays": arrays_272, "qc": qc_272}

    # =========================================================================
    # 3. GSE218791 — CD19 / CD72 / Empty CAR-T +/- SEM (24h, bulk RSEM)
    # =========================================================================
    if study == "GSE218791":
        print("[Stage-A] GSE218791 (9 notumor baseline GSMs ONLY)...", flush=True)
        notumor_218 = [
            ("CD19_notumor_1", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6756nnn/GSM6756609/suppl/GSM6756609_CD19_notumor_1.rsem.genes.tsv.gz", True),
            ("CD19_notumor_2", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6756nnn/GSM6756610/suppl/GSM6756610_CD19_notumor_2.rsem.genes.tsv.gz", True),
            ("CD19_notumor_3", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6756nnn/GSM6756611/suppl/GSM6756611_CD19_notumor_3.rsem.genes.tsv.gz", True),
            ("CD72_notumor_1", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6756nnn/GSM6756615/suppl/GSM6756615_CD72_notumor_1.rsem.genes.tsv.gz", True),
            ("CD72_notumor_2", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6756nnn/GSM6756616/suppl/GSM6756616_CD72_notumor_2.rsem.genes.tsv.gz", True),
            ("CD72_notumor_3", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6756nnn/GSM6756617/suppl/GSM6756617_CD72_notumor_3.rsem.genes.tsv.gz", True),
            ("Empty_notumor_1", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6756nnn/GSM6756621/suppl/GSM6756621_Empty_notumor_1.rsem.genes.tsv.gz", False),
            ("Empty_notumor_2", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6756nnn/GSM6756622/suppl/GSM6756622_Empty_notumor_2.rsem.genes.tsv.gz", False),
            ("Empty_notumor_3", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6756nnn/GSM6756623/suppl/GSM6756623_Empty_notumor_3.rsem.genes.tsv.gz", False),
        ]
        parsed_218: dict[str, dict[str, float]] = {}
        qc_218: dict[str, dict] = {}
        for name, url, is_cog in notumor_218:
            fp = fetch(url, f"GSE218791_{name}.tsv.gz")
            acc, fqc = parse_count_table_gz(fp)
            parsed_218[name] = acc
            qc_218[name] = {"is_cognate": is_cog, "file_qc": fqc}

        genes_218 = sorted({g for d in parsed_218.values() for g in d.keys()})
        arrays_218: dict[str, np.ndarray] = {"genes": np.asarray(genes_218, dtype=str)}
        op_v1_218 = load_v1_operator(genes_218, v1_p)[0]
        op_v2_218 = load_v2_operator(genes_218, v2_p)[0]
        for name, _, is_cog in notumor_218:
            vec = counts_to_log2cpm(parsed_218[name], genes_218)
            fr = freeze_tcell_sample(
                op_v1_218, op_v2_218, genes_218, vec, name,
                horizons=[("24h", 24.0, 4)],
                arrays=arrays_218,
                cognate_ctx=(ctx_cog if is_cog else ctx_noncog),
                include_noncog_swap=is_cog,
                check_stability=name.endswith("_1"),
            )
            qc_218[name]["markers"] = pick_markers(genes_218, vec, ("CD3D", "CD3E", "CD3G", "CD247", "CD8A", "CD8B", "CD4", "CD19", "CD72", "IFNG", "GZMB", "PRF1"))
            qc_218[name].update(fr)
        print("[Stage-A] GSE218791 DONE.", flush=True)
        return {"arrays": arrays_218, "qc": qc_218}

    # =========================================================================
    # 4. GSE300381 — CG1.CAR & CG1.ZZ.CAR.LCK + AML (Day 0 -> Day 1 & Day 5)
    # =========================================================================
    if study == "GSE300381":
        print("[Stage-A] GSE300381 (8 day-0 baseline GSMs x 2 lanes ONLY)...", flush=True)
        day0_300 = [
            ("CG1_D1", "GSM9059361", "GSM9059361_22_Donor3_UN_D10-DottiCAR_CG1_22_Donor3_UN_D10_S15"),
            ("CG1_D2", "GSM9059359", "GSM9059359_20_Donor4_UN_D10-DottiCAR_CG1_20_Donor4_UN_D10_S13"),
            ("CG1_D3", "GSM9059375", "GSM9059375_S10_Before_1"),
            ("CG1_D4", "GSM9059376", "GSM9059376_S10_Before_3"),
            ("LCK_D1", "GSM9059362", "GSM9059362_23_LCKDnr3_UND10-DottiCAR_CG1_23_LCKDnr3_UND10_S16"),
            ("LCK_D2", "GSM9059360", "GSM9059360_21_LCKDnr4_UND10-DottiCAR_CG1_21_LCKDnr4_UND10_S14"),
            ("LCK_D3", "GSM9059381", "GSM9059381_S10LCK_Before_1"),
            ("LCK_D4", "GSM9059382", "GSM9059382_S10LCK_Before_3"),
        ]
        parsed_300: dict[str, dict[str, float]] = {}
        qc_300: dict[str, dict] = {}
        for name, gsm, stem in day0_300:
            acc_sum: dict[str, float] = {}
            lane_qcs = []
            for lane in ("L001", "L002"):
                url = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9059nnn/{gsm}/suppl/{stem}_{lane}.salmon_ensemblgid.txt.gz"
                fp = fetch(url, f"GSE300381_{name}_{lane}.txt.gz")
                acc_l, fqc = parse_count_table_gz(fp)
                lane_qcs.append(fqc)
                for g, v in acc_l.items():
                    acc_sum[g] = acc_sum.get(g, 0.0) + v
            parsed_300[name] = acc_sum
            qc_300[name] = {"gsm": gsm, "lanes": lane_qcs, "lib_total": round(sum(acc_sum.values()), 1)}

        genes_300 = sorted({g for d in parsed_300.values() for g in d.keys()})
        arrays_300: dict[str, np.ndarray] = {"genes": np.asarray(genes_300, dtype=str)}
        op_v1_300 = load_v1_operator(genes_300, v1_p)[0]
        op_v2_300 = load_v2_operator(genes_300, v2_p)[0]
        for name, _, _ in day0_300:
            vec = counts_to_log2cpm(parsed_300[name], genes_300)
            fr = freeze_tcell_sample(
                op_v1_300, op_v2_300, genes_300, vec, name,
                horizons=[("24h", 24.0, 4), ("120h", 120.0, 8)],
                arrays=arrays_300,
                check_stability=name.endswith("_D1"),
            )
            qc_300[name]["markers"] = pick_markers(genes_300, vec, ("CD3D", "CD3E", "CD3G", "CD247", "CD8A", "CD8B", "CD4", "LCK", "IFNG", "GZMB", "PRF1"))
            qc_300[name].update(fr)
        print("[Stage-A] GSE300381 DONE.", flush=True)
        return {"arrays": arrays_300, "qc": qc_300}

    # =========================================================================
    # 5. GSE220729 — OVCAR5 + CD8+ Supernatant / IFNG + TNF (2h/6h/12h/24h)
    # =========================================================================
    if study == "GSE220729":
        print("[Stage-A] GSE220729 (4 unstim baseline GSMs ONLY)...", flush=True)
        unstim_220 = [
            ("2h", 2.0, "GSM6813155", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6813nnn/GSM6813155/suppl/GSM6813155_5029_1_2h_unstim_ATCACGA_S18_salmon.tsv.gz"),
            ("6h", 6.0, "GSM6813158", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6813nnn/GSM6813158/suppl/GSM6813158_5029_12_6h_unstim_CTTGTAA_S17_salmon.tsv.gz"),
            ("12h", 12.0, "GSM6813170", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6813nnn/GSM6813170/suppl/GSM6813170_5029_23_12h_unstim_ACTGATA_S40_salmon.tsv.gz"),
            ("24h", 24.0, "GSM6813182", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6813nnn/GSM6813182/suppl/GSM6813182_5029_34_24h_unstim_TAGCTTA_S39_salmon.tsv.gz"),
        ]
        parsed_220: dict[str, dict[str, float]] = {}
        qc_220: dict[str, dict] = {}
        for tp, _, gsm, url in unstim_220:
            fp = fetch(url, f"GSE220729_{tp}_unstim.tsv.gz")
            acc, fqc = parse_count_table_gz(fp)
            parsed_220[tp] = acc
            qc_220[tp] = {"gsm": gsm, "file_qc": fqc}

        genes_220 = sorted({g for d in parsed_220.values() for g in d.keys()})
        arrays_220: dict[str, np.ndarray] = {"genes": np.asarray(genes_220, dtype=str)}
        op_v1_220 = load_v1_operator(genes_220, v1_p)[0]
        op_v2_220 = load_v2_operator(genes_220, v2_p)[0]
        op_v2_220_off = PairwiseCytoSigOperator(op_v2_220.priors, replace(op_v2_220.config, synapse_activation_mode="none"))

        ov_24 = counts_to_log2cpm(parsed_220["24h"], genes_220)
        st_nt = np.stack([ov_24, ov_24], axis=0)
        ov_leak = float(np.max(np.abs(
            op_v2_220.rollout(st_nt, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st_nt, relaxation_rate=1.0, edge_context=ctx_cog)
            - op_v2_220_off.rollout(st_nt, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st_nt, relaxation_rate=1.0, edge_context=ctx_cog)
        )))
        if ov_leak >= 1e-12:
            raise RuntimeError(f"Non-T-cell zero-leak FAILED on OVCAR5: {ov_leak}")
        qc_220["ovcar5_non_tcell_leak"] = ov_leak

        probes_220 = {
            "ifng_tnf": ("IFNG", "TNF"),
            "ifng_only": ("IFNG",),
            "tnf_only": ("TNF",),
        }
        for tp, hours, _, _ in unstim_220:
            ov = counts_to_log2cpm(parsed_220[tp], genes_220)
            arrays_220[f"{tp}__ov_unstim"] = ov.astype(np.float32)
            s_ov = float(np.sqrt(np.mean(np.square(ov))))
            rate = hours / tau
            qc_220[tp]["markers"] = pick_markers(genes_220, ov, ("EPCAM", "KRT8", "KRT18", "IFNGR1", "IFNGR2", "TNFRSF1A", "B2M", "CD3D", "CD8A"))
            stab_tp: dict[str, dict] = {}
            for pname, ligs in probes_220.items():
                prb = make_soluble_probe(genes_220, s_ov, ligs)
                st0 = np.stack([ov, prb], axis=0)
                for arm_name, op in (("v1_baseline", op_v1_220), ("v2_full", op_v2_220)):
                    y_cb = op.rollout(st0, adj_0, n_steps=4, dt=1.0, homeostatic_targets=st0, relaxation_rate=rate, edge_context=ctx_sol)
                    y_1w = op.rollout(st0, adj_1w_tum, n_steps=4, dt=1.0, homeostatic_targets=st0, relaxation_rate=rate, edge_context=ctx_sol)
                    arrays_220[f"{tp}__{pname}__{arm_name}__ov_pred"] = (y_1w[0] - y_cb[0]).astype(np.float32)
                    arrays_220[f"{tp}__{pname}__{arm_name}__ov_cb"] = y_cb[0].astype(np.float32)
                    if pname == "ifng_tnf":
                        perm_deltas = []
                        for sd in perm_seeds:
                            rng = np.random.default_rng(sd)
                            p_prb = prb[rng.permutation(len(genes_220))]
                            st_p = np.stack([ov, p_prb], axis=0)
                            yp = op.rollout(st_p, adj_1w_tum, n_steps=4, dt=1.0, homeostatic_targets=st_p, relaxation_rate=rate, edge_context=ctx_sol)
                            perm_deltas.append(yp[0] - y_cb[0])
                        arrays_220[f"{tp}__{pname}__{arm_name}__ov_perm"] = np.mean(perm_deltas, axis=0).astype(np.float32)
                        if tp == "24h":
                            stb = op.check_rollout_stability(st0, adj_1w_tum, n_steps=4, dt=1.0, homeostatic_targets=st0, relaxation_rate=rate, edge_context=ctx_sol)
                            stab_tp[arm_name] = {"contractive": bool(stb["contractive"]), "max_rho_off": round(float(stb["max_rho_off"]), 6)}
            qc_220[tp]["stability"] = stab_tp

        print("[Stage-A] GSE220729 DONE.", flush=True)
        return {"arrays": arrays_220, "qc": qc_220}

    raise ValueError(f"Unknown study: {study}")


def main() -> None:
    assert_modal_profile()
    payload = {
        "v1_bytes": V1_BUNDLE.read_bytes(),
        "v2_bytes": V2_BUNDLE.read_bytes(),
        "ens_to_sym_bytes": ENS_TO_SYM.read_bytes(),
        "tx2gene_bytes": TX2GENE.read_bytes(),
        "perm_seeds": list(PERM_SEEDS),
        "swap_cognate": SWAP_COGNATE,
        "tau_hours": TAU_HOURS,
    }

    import modal

    app = modal.App("cellduoreplay-pending-tier1-batch2-stage-a")
    image = (
        modal.Image.debian_slim(python_version="3.13")
        .pip_install("numpy", "scipy", "h5py")
        .add_local_dir(str(REPO_ROOT / "simulator"), remote_path="/root/simulator")
        .add_local_dir(str(REPO_ROOT / "cellduoreplay"), remote_path="/root/cellduoreplay")
    )

    @app.function(image=image, cpu=2.0, timeout=900, serialized=True)
    def run_remote(study: str, p: dict) -> tuple[str, dict]:
        import sys
        if "/root" not in sys.path:
            sys.path.insert(0, "/root")
        return run_batch2_stage_a_remote(study, p)

    studies = ["GSE270399", "GSE272300", "GSE218791", "GSE300381", "GSE220729"]
    print(f"Submitting {len(studies)} parallel Tier-1 Batch-2 Stage-A Freeze tasks to Modal...", flush=True)
    res: dict[str, dict] = {}
    with modal.enable_output():
        with app.run():
            for gse, data in run_remote.starmap([(s, payload) for s in studies]):
                res[gse] = data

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
            "modal_profile": os.environ.get("MODAL_PROFILE", ""),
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
        print(f"  NPZ: {npz_path} | SHA-256: {p_sha} | n_genes={manifest['n_genes']}", flush=True)


if __name__ == "__main__":
    main()
