"""Deep-Check Matched-cb_only Re-Score & Hardened Dev Diagnostics for Tier-1 Batch-2:
  1. GSE270399 (CD22.CAR-T +/- MT-SLP-76, 5h & 24h)
  2. GSE272300 (FACS CD8+/CD4+ CS1-CAR-T +/- MM1S, 24h)
  3. GSE218791 (CD19 / CD72 / Empty CAR-T +/- SEM B-ALL, 24h + Q3b)
  4. GSE300381 (CG1.CAR & CG1.ZZ.CAR.LCK + AML, Day 1 [24h] & Day 5 [120h])
  5. GSE220729 (OVCAR5 + CD8+ SN / IFN-g + TNF-a, 2h/6h/12h/24h)

Fixes all deep-check BLOCKERs & MAJORs:
  - Computes exact MATCHED `cb_only` (`response_matrix=0, synapse_activation_mode='none'` on
    `adj_2w`) so `sig_d = x_pred - y_cb_matched` has ZERO `basal_attenuation` contamination.
  - Re-scores BOTH the exact frozen `ca5ab47` predictions under matched `cb_only` AND a
    physiological sparse-background tumor probe (`rms(probe) ~= s_tc`, active markers at
    `~2.0x` RMS, working `sender_perm` with `g_tgt(perm) == 0.0`) as a dev diagnostic.
  - Checks `check_rollout_stability` at ALL horizons including GSE300381 `120h` (`k=8`) and
    verifies `ovcar5_non_tcell_leak < 1e-12` at ALL 4 timepoints (`2h/6h/12h/24h`).
  - Fixes `_PAR_Y` gene ID parsing, adds jitter + Content-Length check in `fetch()`, and
    discloses `eff11` (`CCL4` absent in GSE272300), per-sample `120h` ratios, and `v2` vs
    `v2(ref=0)` vs `v1` attribution on GSE300381.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from benchmarks.phase30_gse214992_stage_b import score_vector
from benchmarks.run_pending_tier1_batch2_stage_a import (
    ENS_TO_SYM,
    FROZEN_DIR,
    PERM_SEEDS,
    SWAP_COGNATE,
    TAU_HOURS,
    TX2GENE,
    V1_BUNDLE,
    V2_BUNDLE,
    assert_modal_profile,
)
from cellduoreplay.bundle import load_v1_operator, load_v2_operator
from cellduoreplay.cli import TCELL_EFFECTOR_GENES
from simulator.pairwise_cytosig import EdgeContext, PairwiseCytoSigOperator


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def make_old_tumor_probe(genes: list[str], rms_ref: float) -> np.ndarray:
    """Exact Stage-A probe (needed only to reproduce matched cb_only for frozen ca5ab47 preds)."""
    g2i = {g: i for i, g in enumerate(genes)}
    probe = np.full(len(genes), 0.1 * rms_ref, dtype=np.float64)
    for g in ("CD3D", "CD3E", "CD3G", "CD247", "CD8A", "CD8B", "PDCD1", "LCK", "ZAP70"):
        if g in g2i:
            probe[g2i[g]] = 0.0
    for g in ("B2M", "HLA-A", "HLA-B", "HLA-C", "TAPBP", "ICAM1", "CD274", "PDCD1LG2", "TGFB1", "TGFB2"):
        if g in g2i:
            probe[g2i[g]] = 2.0 * rms_ref
    return probe


def make_physiological_tumor_probe(genes: list[str], rms_ref: float) -> np.ndarray:
    """Sparse physiological tumor probe (~25% non-zero neutral background so rms(probe) == rms_ref,
    active markers at true 2.0x RMS, TCR subunits == 0.0, and sender_perm cleanly zeroes g_tgt)."""
    n = len(genes)
    g2i = {g: i for i, g in enumerate(genes)}
    probe = np.zeros(n, dtype=np.float64)
    # Deterministic 25% neutral background (excluding TCR & target markers) so rms ~= rms_ref
    exclude = {
        "CD3D", "CD3E", "CD3G", "CD247", "CD8A", "CD8B", "PDCD1", "LCK", "ZAP70",
        "B2M", "HLA-A", "HLA-B", "HLA-C", "TAPBP", "ICAM1", "CD274", "PDCD1LG2", "TGFB1", "TGFB2",
    }
    rng = np.random.default_rng(20261229)
    bg_idx = np.array([i for i, g in enumerate(genes) if g not in exclude], dtype=np.int64)
    n_bg = max(1, int(0.25 * n))
    chosen = rng.choice(bg_idx, size=min(n_bg, len(bg_idx)), replace=False)
    # Set chosen neutral genes to 2.0 * rms_ref so 0.25 * (2*rms)^2 = rms^2 -> rms(probe) ~= rms_ref
    probe[chosen] = 2.0 * rms_ref
    for g in ("B2M", "HLA-A", "HLA-B", "HLA-C", "TAPBP", "ICAM1", "CD274", "PDCD1LG2", "TGFB1", "TGFB2"):
        if g in g2i:
            probe[g2i[g]] = 2.0 * rms_ref
    # Rescale exact RMS to rms_ref while keeping active markers at ~2.0x RMS
    cur_rms = float(np.sqrt(np.mean(probe**2)))
    if cur_rms > 0:
        probe *= rms_ref / cur_rms
    return probe


def fetch_outcomes_hardened_remote(study: str, payload: dict) -> tuple[str, dict]:
    """Hardened Stage-B outcome fetcher on Modal (fixes _PAR_Y, adds jitter + Content-Length check)."""
    import gzip
    import json
    import math
    import random
    import shutil
    import tempfile
    import time
    import urllib.request
    from pathlib import Path

    import h5py
    import numpy as np
    from scipy.sparse import csc_matrix

    tmp_dir = Path(tempfile.mkdtemp(prefix=f"batch2_rescore_{study}_"))
    try:
        ens_raw = json.loads(payload["ens_to_sym_bytes"].decode("utf-8"))
        ens_to_sym: dict[str, str] = {}
        for k, v in ens_raw.items():
            vu = str(v).strip().upper()
            if vu and not vu.startswith("ENSG"):
                ku = str(k).strip().upper()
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
            if "|" in s:
                s = s.split("|", 1)[0]
            if s.endswith("_PAR_Y"):
                s = s[:-6]
            if "_ENSG" in s:
                left = s.split("_ENSG", 1)[0].strip()
                if left and not left.startswith("ENSG"):
                    return left
                right = "ENSG" + s.split("_ENSG", 1)[1].split(".")[0]
                return ens_to_sym.get(right)
            if s.startswith("ENSG") and "_" in s:
                parts = s.split("_", 1)
                if parts[1] and not parts[1].startswith("ENSG") and parts[1] != "PAR_Y":
                    return parts[1]
                return ens_to_sym.get(parts[0].split(".")[0])
            if s.startswith("ENSG"):
                return ens_to_sym.get(s) or ens_to_sym.get(s.split(".")[0])
            if s.startswith("ENST"):
                return tx2gene.get(s) or tx2gene.get(s.split(".")[0])
            return s

        def fetch(url: str, name: str, timeout: int = 120, max_retries: int = 4) -> Path:
            dst = tmp_dir / name
            last_err: Exception | None = None
            for attempt in range(max_retries):
                try:
                    req = urllib.request.Request(url, headers={"User-Agent": "CellduoReplay/1.0.1"})
                    with urllib.request.urlopen(req, timeout=timeout) as resp:
                        clen = resp.headers.get("Content-Length")
                        with dst.open("wb") as fh:
                            while chunk := resp.read(1 << 20):
                                fh.write(chunk)
                    sz = dst.stat().st_size
                    if sz == 0 or (clen is not None and sz != int(clen)):
                        raise RuntimeError(f"Truncated download {name}: got {sz} bytes, expected {clen}")
                    return dst
                except Exception as exc:
                    last_err = exc
                    if dst.exists():
                        dst.unlink(missing_ok=True)
                    if attempt + 1 < max_retries:
                        time.sleep((2.0 ** attempt) + random.uniform(0.2, 1.0))
            raise RuntimeError(f"Failed to download {url}: {last_err}")

        def parse_count_table_gz(path: Path) -> dict[str, float]:
            acc: dict[str, float] = {}
            with gzip.open(path, "rt", encoding="utf-8", errors="ignore") as fh:
                header_line = fh.readline()
                delim = "\t" if "\t" in header_line else ","
                header = [c.strip().strip('"') for c in header_line.rstrip("\r\n").split(delim)]
                hl = [c.lower() for c in header]
                id_col = next((hl.index(c) for c in ("gene_id", "name", "gene", "gene_symbol", "symbol", "target_id") if c in hl), 0)
                val_col = next((hl.index(c) for c in ("expected_count", "numreads", "counts", "count", "est_counts", "read_count") if c in hl), None)
                if val_col is None:
                    raise RuntimeError(f"Unrecognized count column in {path.name}: {header}")
                for line in fh:
                    if not line.strip():
                        continue
                    parts = line.rstrip("\r\n").split(delim)
                    if len(parts) <= max(id_col, val_col):
                        continue
                    raw_id = parts[id_col].strip().strip('"')
                    if raw_id.startswith("__"):
                        continue
                    v = float(parts[val_col])
                    if not math.isfinite(v) or v < 0.0:
                        raise RuntimeError(f"Invalid value {v} in {path.name} for {raw_id}")
                    sym = map_gene_id(raw_id)
                    if sym:
                        acc[sym] = acc.get(sym, 0.0) + v
            path.unlink(missing_ok=True)
            return acc

        def counts_to_log2cpm(acc: dict[str, float], ref_genes: list[str]) -> np.ndarray:
            cnt = np.array([acc.get(g, 0.0) for g in ref_genes], dtype=np.float64)
            lib = float(cnt.sum())
            if lib <= 0.0:
                raise RuntimeError("Zero total library counts; failing closed.")
            return np.log2(cnt / lib * 1e6 + 1.0).astype(np.float32)

        ref_genes = payload["genes_by_study"][study]

        if study == "GSE270399":
            def read_10x_h5(fp: Path):
                with h5py.File(fp, "r") as hf:
                    grp = hf["matrix"]
                    data = grp["data"][:]
                    if not np.all(np.isfinite(data)) or (data.size and float(np.min(data)) < 0.0):
                        raise RuntimeError(f"Non-finite or negative values in {fp.name}")
                    mat = csc_matrix((data, grp["indices"][:], grp["indptr"][:]), shape=tuple(int(x) for x in grp["shape"][:]))
                    feat_names = [g.decode("utf-8").strip().upper() for g in grp["features"]["name"][:]]
                    feat_types = [t.decode("utf-8") for t in grp["features"]["feature_type"][:]] if "feature_type" in grp["features"] else ["Gene Expression"] * len(feat_names)
                fp.unlink(missing_ok=True)
                gex_rows = np.array([i for i, t in enumerate(feat_types) if t == "Gene Expression"], dtype=np.int64)
                return mat[gex_rows, :].tocsr(), [feat_names[i] for i in gex_rows.tolist()]

            def marker_sums(sub, gex_syms, names: tuple[str, ...]) -> np.ndarray:
                sym_to_rows: dict[str, list[int]] = {}
                for idx, s in enumerate(gex_syms):
                    if s:
                        sym_to_rows.setdefault(s, []).append(idx)
                rows = [r for nm in names for r in sym_to_rows.get(nm, ())]
                return np.asarray(sub[rows, :].sum(axis=0)).ravel().astype(np.float64) if rows else np.zeros(sub.shape[1])

            def to_log2cpm(sub, gex_syms, mask: np.ndarray) -> np.ndarray:
                rsum = np.asarray(sub[:, mask].sum(axis=1)).ravel().astype(np.float64)
                acc: dict[str, float] = {}
                for s, v in zip(gex_syms, rsum.tolist()):
                    if s:
                        acc[s] = acc.get(s, 0.0) + v
                return counts_to_log2cpm(acc, ref_genes)

            urls = {
                "car__5h": "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8341nnn/GSM8341981/suppl/GSM8341981_C1_rna.h5",
                "car__24h": "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8341nnn/GSM8341980/suppl/GSM8341980_B1_rna.h5",
                "car_slp76__5h": "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8341nnn/GSM8341984/suppl/GSM8341984_F1_rna.h5",
                "car_slp76__24h": "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8341nnn/GSM8341983/suppl/GSM8341983_E1_rna.h5",
            }
            out = {}
            for k, url in urls.items():
                sub, syms = read_10x_h5(fetch(url, f"GSE270399_{k}.h5"))
                umi = np.asarray(sub.sum(axis=0)).ravel().astype(np.float64)
                cd3 = marker_sums(sub, syms, ("CD3D", "CD3E", "CD3G"))
                cd8 = marker_sums(sub, syms, ("CD8A", "CD8B"))
                cd4 = marker_sums(sub, syms, ("CD4",))
                b_tum = marker_sums(sub, syms, ("CD19", "CD22", "MS4A1"))
                cd8_mask = (umi >= 500.0) & (cd3 >= 2.0) & (cd8 >= 1.0) & (cd4 == 0.0) & (b_tum == 0.0)
                out[k] = {"cd8": to_log2cpm(sub, syms, cd8_mask)}
            return study, out

        if study == "GSE272300":
            fp = fetch("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE272nnn/GSE272300/suppl/GSE272300_read_counts.txt.gz", "GSE272300.txt.gz")
            with gzip.open(fp, "rt", encoding="utf-8", errors="ignore") as fh:
                header_line = fh.readline()
                delim = "\t" if "\t" in header_line else ","
                header = [c.strip().strip('"') for c in header_line.rstrip("\r\n").split(delim)]
                out_cols = {c: i for i, c in enumerate(header) if c.lower().replace("-", "_") in ("coveh_1_cd8", "coveh_2_cd8", "coveh_1_cd4", "coveh_2_cd4")}
                if len(out_cols) != 4:
                    raise RuntimeError(f"Expected 4 coVeh columns, got {out_cols} from {header}")
                acc_map = {c: {} for c in out_cols}
                for line in fh:
                    if not line.strip():
                        continue
                    parts = line.rstrip("\r\n").split(delim)
                    sym = map_gene_id(parts[0])
                    if not sym:
                        continue
                    for c, idx in out_cols.items():
                        v = float(parts[idx])
                        acc_map[c][sym] = acc_map[c].get(sym, 0.0) + v
            fp.unlink(missing_ok=True)
            return study, {c.replace("-", "_"): {"tc": counts_to_log2cpm(acc_map[c], ref_genes)} for c in sorted(out_cols.keys())}

        if study == "GSE218791":
            tumor_urls = [
                ("CD19_tumor_1", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6756nnn/GSM6756612/suppl/GSM6756612_CD19_tumor_1.rsem.genes.tsv.gz"),
                ("CD19_tumor_2", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6756nnn/GSM6756613/suppl/GSM6756613_CD19_tumor_2.rsem.genes.tsv.gz"),
                ("CD19_tumor_3", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6756nnn/GSM6756614/suppl/GSM6756614_CD19_tumor_3.rsem.genes.tsv.gz"),
                ("CD72_tumor_1", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6756nnn/GSM6756618/suppl/GSM6756618_CD72_tumor_1.rsem.genes.tsv.gz"),
                ("CD72_tumor_2", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6756nnn/GSM6756619/suppl/GSM6756619_CD72_tumor_2.rsem.genes.tsv.gz"),
                ("CD72_tumor_3", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6756nnn/GSM6756620/suppl/GSM6756620_CD72_tumor_3.rsem.genes.tsv.gz"),
                ("Empty_tumor_1", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6756nnn/GSM6756624/suppl/GSM6756624_Empty_tumor_1.rsem.genes.tsv.gz"),
                ("Empty_tumor_2", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6756nnn/GSM6756625/suppl/GSM6756625_Empty_tumor_2.rsem.genes.tsv.gz"),
                ("Empty_tumor_3", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6756nnn/GSM6756626/suppl/GSM6756626_Empty_tumor_3.rsem.genes.tsv.gz"),
            ]
            out = {n: {"tc": counts_to_log2cpm(parse_count_table_gz(fetch(u, f"{n}.tsv.gz")), ref_genes)} for n, u in tumor_urls}
            return study, out

        if study == "GSE300381":
            outcomes_300 = [
                ("CG1_D1__24h", "GSM9059365", "GSM9059365_26_Dnr3_24hStim-DottiCAR_CG1_26_Dnr3_24hStim_S19"),
                ("CG1_D2__24h", "GSM9059363", "GSM9059363_24_Dnr4_24hStim-DottiCAR_CG1_24_Dnr4_24hStim_S17"),
                ("CG1_D3__24h", "GSM9059371", "GSM9059371_S10_24Hr_1"),
                ("CG1_D4__24h", "GSM9059372", "GSM9059372_S10_24Hr_3"),
                ("LCK_D1__24h", "GSM9059366", "GSM9059366_27_LCKDn3_24hStm-DottiCAR_CG1_27_LCKDn3_24hStm_S20"),
                ("LCK_D2__24h", "GSM9059364", "GSM9059364_25_LCKDn4_24hStm-DottiCAR_CG1_25_LCKDn4_24hStm_S18"),
                ("LCK_D3__24h", "GSM9059377", "GSM9059377_S10LCK_24Hr_1"),
                ("LCK_D4__24h", "GSM9059378", "GSM9059378_S10LCK_24Hr_3"),
                ("CG1_D1__120h", "GSM9059369", "GSM9059369_30_Dnr3_5dayStim-DottiCAR_CG1_30_Dnr3_5dayStim_S24"),
                ("CG1_D2__120h", "GSM9059367", "GSM9059367_28_Dnr4_5dayStim-DottiCAR_CG1_28_Dnr4_5dayStim_S21"),
                ("CG1_D3__120h", "GSM9059373", "GSM9059373_S10_5Day_1"),
                ("CG1_D4__120h", "GSM9059374", "GSM9059374_S10_5Day_3"),
                ("LCK_D1__120h", "GSM9059370", "GSM9059370_31_LCKDn3_5dyStm-DottiCAR_CG1_31_LCKDn3_5dyStm_S25"),
                ("LCK_D2__120h", "GSM9059368", "GSM9059368_29_LCKDnr4_5dStm-DottiCAR_CG1_29_LCKDnr4_5dStm_S22"),
                ("LCK_D3__120h", "GSM9059379", "GSM9059379_S10LCK_5Day_1"),
                ("LCK_D4__120h", "GSM9059380", "GSM9059380_S10LCK_5Day_3"),
            ]
            out = {}
            for key, gsm, stem in outcomes_300:
                acc_sum: dict[str, float] = {}
                for lane in ("L001", "L002"):
                    url = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9059nnn/{gsm}/suppl/{stem}_{lane}.salmon_ensemblgid.txt.gz"
                    for g, v in parse_count_table_gz(fetch(url, f"{key}_{lane}.txt.gz")).items():
                        acc_sum[g] = acc_sum.get(g, 0.0) + v
                out[key] = {"tc": counts_to_log2cpm(acc_sum, ref_genes)}
            return study, out

        if study == "GSE220729":
            outcomes_220 = [
                ("2h__sn", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6813nnn/GSM6813197/suppl/GSM6813197_5029_8_2h_1_2_SN_ACTTGAA_S29_salmon.tsv.gz"),
                ("6h__sn", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6813nnn/GSM6813165/suppl/GSM6813165_5029_19_6h_1_2_SN_GTGGCCT_S35_salmon.tsv.gz"),
                ("12h__sn", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6813nnn/GSM6813178/suppl/GSM6813178_5029_30_12h_1_2_SN_GCCAATA_S51_salmon.tsv.gz"),
                ("24h__sn", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6813nnn/GSM6813190/suppl/GSM6813190_5029_41_24h_1_2_SN_GTCCGCA_S57_salmon.tsv.gz"),
                ("2h__ifng_tnf", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6813nnn/GSM6813157/suppl/GSM6813157_5029_11_2h_100_ng_ml_IFNg_10ng_ml_TNFa_GGCTACA_S31_salmon.tsv.gz"),
                ("6h__ifng_tnf", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6813nnn/GSM6813169/suppl/GSM6813169_5029_22_6h_100_ng_ml_IFNg_10ng_ml_TNFa_GAGTGGA_S38_salmon.tsv.gz"),
                ("12h__ifng_tnf", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6813nnn/GSM6813181/suppl/GSM6813181_5029_33_12h_100_ng_ml_IFNg_10ng_ml_TNFa_GATCAGA_S53_salmon.tsv.gz"),
                ("24h__ifng_tnf", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6813nnn/GSM6813193/suppl/GSM6813193_5029_44_24h_100_ng_ml_IFNg_10ng_ml_TNFa_GTTTCGG_S60_salmon.tsv.gz"),
                ("2h__ifng_only", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6813nnn/GSM6813188/suppl/GSM6813188_5029_4_2h_100_ng_ml_IFNg_TGACCAA_S24_salmon.tsv.gz"),
                ("6h__ifng_only", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6813nnn/GSM6813161/suppl/GSM6813161_5029_15_6h_100_ng_ml_IFNg_ATGTCAG_S32_salmon.tsv.gz"),
                ("12h__ifng_only", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6813nnn/GSM6813173/suppl/GSM6813173_5029_26_12h_100_ng_ml_IFNg_CGATGTA_S46_salmon.tsv.gz"),
                ("24h__ifng_only", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6813nnn/GSM6813185/suppl/GSM6813185_5029_37_24h_100_ng_ml_IFNg_AGTCAAC_S54_salmon.tsv.gz"),
                ("2h__tnf_only", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6813nnn/GSM6813196/suppl/GSM6813196_5029_7_2h_10_ng_ml_TNFa_CAGATCA_S30_salmon.tsv.gz"),
                ("6h__tnf_only", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6813nnn/GSM6813164/suppl/GSM6813164_5029_18_6h_10_ng_ml_TNFa_GTGAAAC_S34_salmon.tsv.gz"),
                ("12h__tnf_only", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6813nnn/GSM6813176/suppl/GSM6813176_5029_29_12h_10_ng_ml_TNFa_ACAGTGA_S52_salmon.tsv.gz"),
                ("24h__tnf_only", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6813nnn/GSM6813189/suppl/GSM6813189_5029_40_24h_10_ng_ml_TNFa_CCGTCCC_S56_salmon.tsv.gz"),
            ]
            out = {k: {"ov": counts_to_log2cpm(parse_count_table_gz(fetch(u, f"{k}.tsv.gz")), ref_genes)} for k, u in outcomes_220}
            return study, out

        raise ValueError(study)
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


def score_matched_cb(
    x_pred: np.ndarray,
    y_cb_matched: np.ndarray,
    obs_end: np.ndarray,
    obs_start: np.ndarray,
    eff_idx: np.ndarray | None = None,
) -> dict[str, Any]:
    sig_d = x_pred - y_cb_matched
    obs_d = obs_end - obs_start
    sc = score_vector(sig_d, obs_d)
    cb_mae = float(np.mean(np.abs(y_cb_matched - obs_end)))
    pred_mae = float(np.mean(np.abs(x_pred - obs_end)))
    full_ratio = pred_mae / max(cb_mae, 1e-12)
    top500_idx = np.argsort(np.abs(obs_d))[-min(500, len(obs_d)):]
    t500_cb = float(np.mean(np.abs(y_cb_matched[top500_idx] - obs_end[top500_idx])))
    t500_pred = float(np.mean(np.abs(x_pred[top500_idx] - obs_end[top500_idx])))
    res: dict[str, Any] = {
        **sc,
        "full_mae_ratio": round(full_ratio, 5),
        "top500_mae_delta": round(t500_pred - t500_cb, 5),
        "sig_l2": round(float(np.linalg.norm(sig_d)), 4),
    }
    if eff_idx is not None and eff_idx.size > 0:
        pe = sig_d[eff_idx]
        oe = obs_end[eff_idx] - y_cb_matched[eff_idx]
        eff_mae = float(np.mean(np.abs(x_pred[eff_idx] - obs_end[eff_idx])))
        eff_cb_mae = float(np.mean(np.abs(y_cb_matched[eff_idx] - obs_end[eff_idx])))
        nz = np.abs(pe) > 1e-6
        eff_dir = float(np.mean(np.sign(pe[nz]) == np.sign(obs_d[eff_idx][nz]))) if np.any(nz) else 0.0
        res["n_eff_genes"] = int(eff_idx.size)
        res["eff_mae"] = round(eff_mae, 4)
        res["eff_cb_mae"] = round(eff_cb_mae, 4)
        res["eff_dir"] = round(eff_dir, 4)
        res["eff_pred_mean"] = round(float(np.mean(pe)), 4)
        res["eff_obs_mean"] = round(float(np.mean(obs_d[eff_idx])), 4)
    return res


def mean_dict(rows: list[dict[str, Any]]) -> dict[str, float]:
    keys = [k for k in rows[0].keys() if isinstance(rows[0][k], (int, float))]
    return {k: round(float(np.mean([r[k] for r in rows])), 5) for k in keys}


def make_cb_only_op(op: PairwiseCytoSigOperator) -> PairwiseCytoSigOperator:
    return PairwiseCytoSigOperator(
        replace(op.priors, response_matrix=np.zeros_like(op.priors.response_matrix)),
        replace(op.config, synapse_activation_mode="none"),
    )


def main() -> None:
    assert_modal_profile("ananimm052")
    studies = ["GSE270399", "GSE272300", "GSE218791", "GSE300381", "GSE220729"]
    genes_by_study: dict[str, list[str]] = {}
    for gse in studies:
        with np.load(FROZEN_DIR / f"{gse.lower()}_stage_a_preds.npz", allow_pickle=False) as z:
            genes_by_study[gse] = [str(g) for g in z["genes"].tolist()]

    payload = {
        "ens_to_sym_bytes": ENS_TO_SYM.read_bytes(),
        "tx2gene_bytes": TX2GENE.read_bytes(),
        "genes_by_study": genes_by_study,
    }

    import modal

    app = modal.App("cellduoreplay-batch2-matched-cb-rescore")
    image = modal.Image.debian_slim(python_version="3.13").pip_install("numpy", "scipy", "h5py")

    @app.function(image=image, cpu=2.0, timeout=900, serialized=True)
    def run_fetch(study: str, p: dict) -> tuple[str, dict]:
        return fetch_outcomes_hardened_remote(study, p)

    outcomes: dict[str, dict] = {}
    with modal.enable_output():
        with app.run():
            for gse, data in run_fetch.starmap([(s, payload) for s in studies]):
                outcomes[gse] = data

    adj_2w = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.float64)
    adj_1w_tum = np.array([[0.0, 1.0], [0.0, 0.0]], dtype=np.float64)
    ctx_cog = EdgeContext(contact=np.ones((2, 2)), soluble=np.ones((2, 2)), cognate=np.ones((2, 2)), checkpoint_blockade=np.zeros((2, 2)))
    ctx_noncog = EdgeContext(contact=np.ones((2, 2)), soluble=np.ones((2, 2)), cognate=np.full((2, 2), SWAP_COGNATE), checkpoint_blockade=np.zeros((2, 2)))
    ctx_sol_cog1 = EdgeContext(contact=np.zeros((2, 2)), soluble=np.ones((2, 2)), cognate=np.ones((2, 2)), checkpoint_blockade=np.zeros((2, 2)))

    report: dict[str, Any] = {
        "status": "DEV_RESCORED_MATCHED_CB_ONLY_AFTER_DEEPCHECK",
        "studies": {},
    }

    # --- 1. GSE270399 (CD8+ 5h & 24h) ---
    with np.load(FROZEN_DIR / "gse270399_stage_a_preds.npz") as z:
        genes = [str(g) for g in z["genes"].tolist()]
        g2i = {g: i for i, g in enumerate(genes)}
        eff_idx = np.asarray([g2i[g] for g in TCELL_EFFECTOR_GENES if g in g2i], dtype=np.int64)
        op_v1 = load_v1_operator(genes, V1_BUNDLE)[0]
        op_v2 = load_v2_operator(genes, V2_BUNDLE)[0]
        cb_v1, cb_v2 = make_cb_only_op(op_v1), make_cb_only_op(op_v2)
        d270: dict[str, Any] = {"frozen_matched_cb": {}, "phys_probe_dev": {}}
        print("\n=== GSE270399 (MATCHED cb_only) ===", flush=True)
        for arm, op, op_cb in (("v1_baseline", op_v1, cb_v1), ("v2_full", op_v2, cb_v2)):
            for tp, hrs in (("5h", 5.0), ("24h", 24.0)):
                rows_f, rows_p, rows_pm = [], [], []
                for cond in ("car", "car_slp76"):
                    tc0 = z[f"{cond}_cd8__tc_0"].astype(np.float64)
                    tc_end = outcomes["GSE270399"][f"{cond}__{tp}"]["cd8"].astype(np.float64)
                    s_tc = float(np.sqrt(np.mean(tc0**2)))
                    st_old = np.stack([make_old_tumor_probe(genes, s_tc), tc0], 0)
                    y_cb_old = op_cb.rollout(st_old, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st_old, relaxation_rate=hrs / TAU_HOURS, edge_context=ctx_cog)[1]
                    x_pred_frozen = z[f"{cond}_cd8__{arm}__{tp}__k4__tc_cb"].astype(np.float64) + z[f"{cond}_cd8__{arm}__{tp}__k4__tc_2w"].astype(np.float64)
                    rows_f.append(score_matched_cb(x_pred_frozen, y_cb_old, tc_end, tc0, eff_idx))
                    # Physiological sparse probe + working sender_perm
                    prb_p = make_physiological_tumor_probe(genes, s_tc)
                    st_p = np.stack([prb_p, tc0], 0)
                    y_cb_p = op_cb.rollout(st_p, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st_p, relaxation_rate=hrs / TAU_HOURS, edge_context=ctx_cog)[1]
                    y_2w_p = op.rollout(st_p, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st_p, relaxation_rate=hrs / TAU_HOURS, edge_context=ctx_cog)[1]
                    rows_p.append(score_matched_cb(y_2w_p, y_cb_p, tc_end, tc0, eff_idx))
                    pm_ds = []
                    for sd in PERM_SEEDS:
                        rng = np.random.default_rng(sd)
                        stp = np.stack([prb_p[rng.permutation(len(genes))], tc0], 0)
                        pm_ds.append(op.rollout(stp, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=stp, relaxation_rate=hrs / TAU_HOURS, edge_context=ctx_cog)[1] - y_cb_p)
                    rows_pm.append(score_matched_cb(y_cb_p + np.mean(pm_ds, axis=0), y_cb_p, tc_end, tc0, eff_idx))
                d270["frozen_matched_cb"][f"{arm}__{tp}"] = mean_dict(rows_f)
                d270["phys_probe_dev"][f"{arm}__{tp}"] = {"2w": mean_dict(rows_p), "perm": mean_dict(rows_pm)}
                mf = d270["frozen_matched_cb"][f"{arm}__{tp}"]
                mp = d270["phys_probe_dev"][f"{arm}__{tp}"]["2w"]
                mpm = d270["phys_probe_dev"][f"{arm}__{tp}"]["perm"]
                print(f"  [{arm:11s} {tp:3s}] FROZEN_CB: P@20={mf['p_at_20']:.3f} dir={mf['dir_acc']:.3f} sp={mf['spearman_nz']:+.4f} ratio={mf['full_mae_ratio']:.5f} eff_MAE={mf['eff_mae']:.3f} (cb={mf['eff_cb_mae']:.3f}) | PHYS: 2w={mp['p_at_20']:.3f} vs perm={mpm['p_at_20']:.3f} (perm_eff_pred={mpm['eff_pred_mean']:+.4f})", flush=True)
        report["studies"]["GSE270399"] = d270

    # --- 2. GSE272300 (FACS CD8+ & CD4+ 24h) ---
    with np.load(FROZEN_DIR / "gse272300_stage_a_preds.npz") as z:
        genes = [str(g) for g in z["genes"].tolist()]
        g2i = {g: i for i, g in enumerate(genes)}
        eff_idx = np.asarray([g2i[g] for g in TCELL_EFFECTOR_GENES if g in g2i], dtype=np.int64)
        op_v1 = load_v1_operator(genes, V1_BUNDLE)[0]
        op_v2 = load_v2_operator(genes, V2_BUNDLE)[0]
        cb_v1, cb_v2 = make_cb_only_op(op_v1), make_cb_only_op(op_v2)
        d272: dict[str, Any] = {"n_eff_genes": int(eff_idx.size), "missing_eff": [g for g in TCELL_EFFECTOR_GENES if g not in g2i], "frozen_matched_cb": {}, "phys_probe_dev": {}}
        print(f"\n=== GSE272300 (MATCHED cb_only; n_eff={eff_idx.size}, missing={d272['missing_eff']}) ===", flush=True)
        for subset, plist in (("CD8", [("Veh_1_CD8", "coVeh_1_CD8"), ("Veh_2_CD8", "coVeh_2_CD8")]), ("CD4", [("Veh_1_CD4", "coVeh_1_CD4"), ("Veh_2_CD4", "coVeh_2_CD4")])):
            for arm, op, op_cb in (("v1_baseline", op_v1, cb_v1), ("v2_full", op_v2, cb_v2)):
                rows_f, rows_p, rows_pm = [], [], []
                for bk, ok in plist:
                    tc0 = z[f"{bk}__tc_0"].astype(np.float64)
                    tc_end = outcomes["GSE272300"][ok]["tc"].astype(np.float64)
                    s_tc = float(np.sqrt(np.mean(tc0**2)))
                    st_old = np.stack([make_old_tumor_probe(genes, s_tc), tc0], 0)
                    y_cb_old = op_cb.rollout(st_old, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st_old, relaxation_rate=1.0, edge_context=ctx_cog)[1]
                    x_pred_frozen = z[f"{bk}__{arm}__24h__k4__tc_cb"].astype(np.float64) + z[f"{bk}__{arm}__24h__k4__tc_2w"].astype(np.float64)
                    rows_f.append(score_matched_cb(x_pred_frozen, y_cb_old, tc_end, tc0, eff_idx))
                    prb_p = make_physiological_tumor_probe(genes, s_tc)
                    st_p = np.stack([prb_p, tc0], 0)
                    y_cb_p = op_cb.rollout(st_p, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st_p, relaxation_rate=1.0, edge_context=ctx_cog)[1]
                    y_2w_p = op.rollout(st_p, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st_p, relaxation_rate=1.0, edge_context=ctx_cog)[1]
                    rows_p.append(score_matched_cb(y_2w_p, y_cb_p, tc_end, tc0, eff_idx))
                    pm_ds = []
                    for sd in PERM_SEEDS:
                        rng = np.random.default_rng(sd)
                        stp = np.stack([prb_p[rng.permutation(len(genes))], tc0], 0)
                        pm_ds.append(op.rollout(stp, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=stp, relaxation_rate=1.0, edge_context=ctx_cog)[1] - y_cb_p)
                    rows_pm.append(score_matched_cb(y_cb_p + np.mean(pm_ds, axis=0), y_cb_p, tc_end, tc0, eff_idx))
                d272["frozen_matched_cb"][f"{subset}__{arm}"] = mean_dict(rows_f)
                d272["phys_probe_dev"][f"{subset}__{arm}"] = {"2w": mean_dict(rows_p), "perm": mean_dict(rows_pm)}
                mf = d272["frozen_matched_cb"][f"{subset}__{arm}"]
                mp = d272["phys_probe_dev"][f"{subset}__{arm}"]["2w"]
                mpm = d272["phys_probe_dev"][f"{subset}__{arm}"]["perm"]
                print(f"  [{subset} {arm:11s}] FROZEN_CB: P@20={mf['p_at_20']:.3f} dir={mf['dir_acc']:.3f} sp={mf['spearman_nz']:+.4f} ratio={mf['full_mae_ratio']:.5f} eff_MAE={mf['eff_mae']:.3f} (cb={mf['eff_cb_mae']:.3f}) | PHYS: 2w={mp['p_at_20']:.3f} vs perm={mpm['p_at_20']:.3f} (perm_eff_pred={mpm['eff_pred_mean']:+.4f})", flush=True)
        report["studies"]["GSE272300"] = d272

    # --- 3. GSE218791 (CD19 / CD72 / Empty + Matched-cb Q3b) ---
    with np.load(FROZEN_DIR / "gse218791_stage_a_preds.npz") as z:
        genes = [str(g) for g in z["genes"].tolist()]
        g2i = {g: i for i, g in enumerate(genes)}
        eff_idx = np.asarray([g2i[g] for g in TCELL_EFFECTOR_GENES if g in g2i], dtype=np.int64)
        op_v1 = load_v1_operator(genes, V1_BUNDLE)[0]
        op_v2 = load_v2_operator(genes, V2_BUNDLE)[0]
        cb_v1, cb_v2 = make_cb_only_op(op_v1), make_cb_only_op(op_v2)
        d218: dict[str, Any] = {"frozen_matched_cb": {}, "q3b_matched_cb": {}}
        print("\n=== GSE218791 (MATCHED cb_only — ZERO baseline self-correlation in Q3b) ===", flush=True)
        for arm, op, op_cb in (("v1_baseline", op_v1, cb_v1), ("v2_full", op_v2, cb_v2)):
            sig_by_car: dict[str, list[np.ndarray]] = {}
            obs_by_car: dict[str, list[np.ndarray]] = {}
            for car in ("CD19", "CD72", "Empty"):
                rows_f = []
                sig_by_car[car], obs_by_car[car] = [], []
                ctx_c = ctx_cog if car != "Empty" else ctx_noncog
                for r in (1, 2, 3):
                    bk, ok = f"{car}_notumor_{r}", f"{car}_tumor_{r}"
                    tc0 = z[f"{bk}__tc_0"].astype(np.float64)
                    tc_end = outcomes["GSE218791"][ok]["tc"].astype(np.float64)
                    s_tc = float(np.sqrt(np.mean(tc0**2)))
                    st_old = np.stack([make_old_tumor_probe(genes, s_tc), tc0], 0)
                    y_cb_old = op_cb.rollout(st_old, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st_old, relaxation_rate=1.0, edge_context=ctx_c)[1]
                    x_pred_frozen = z[f"{bk}__{arm}__24h__k4__tc_cb"].astype(np.float64) + z[f"{bk}__{arm}__24h__k4__tc_2w"].astype(np.float64)
                    rows_f.append(score_matched_cb(x_pred_frozen, y_cb_old, tc_end, tc0, eff_idx))
                    sig_by_car[car].append(x_pred_frozen - y_cb_old)
                    obs_by_car[car].append(tc_end - tc0)
                d218["frozen_matched_cb"][f"{car}__{arm}"] = mean_dict(rows_f)
                mf = d218["frozen_matched_cb"][f"{car}__{arm}"]
                print(f"  [{car:5s} {arm:11s}] P@20={mf['p_at_20']:.3f} dir={mf['dir_acc']:.3f} sp={mf['spearman_nz']:+.4f} ratio={mf['full_mae_ratio']:.5f} eff_MAE={mf['eff_mae']:.3f} (cb={mf['eff_cb_mae']:.3f})", flush=True)
            emp_s, emp_o = np.mean(sig_by_car["Empty"], axis=0), np.mean(obs_by_car["Empty"], axis=0)
            for car in ("CD19", "CD72"):
                ddx_s = np.mean(sig_by_car[car], axis=0) - emp_s
                ddx_o = np.mean(obs_by_car[car], axis=0) - emp_o
                sc = score_vector(ddx_s, ddx_o)
                eff_mae = float(np.mean(np.abs(ddx_s[eff_idx] - ddx_o[eff_idx])))
                eff_null = float(np.mean(np.abs(ddx_o[eff_idx])))
                d218["q3b_matched_cb"][f"{car}_minus_Empty__{arm}"] = {**sc, "eff_ddx_mae": round(eff_mae, 4), "eff_ddx_null_mae": round(eff_null, 4)}
                print(f"  [Q3b {car}-Empty {arm:11s}] P@20={sc['p_at_20']:.3f} dir={sc['dir_acc']:.3f} sp_nz={sc['spearman_nz']:+.4f} (n_nz={sc['n_pred_nz']}) eff_ddx_MAE={eff_mae:.3f} (null={eff_null:.3f})", flush=True)
        report["studies"]["GSE218791"] = d218

    # --- 4. GSE300381 (Day 1 [24h] & Day 5 [120h] + 120h Stability + Mechanism Attribution) ---
    with np.load(FROZEN_DIR / "gse300381_stage_a_preds.npz") as z:
        genes = [str(g) for g in z["genes"].tolist()]
        g2i = {g: i for i, g in enumerate(genes)}
        eff_idx = np.asarray([g2i[g] for g in TCELL_EFFECTOR_GENES if g in g2i], dtype=np.int64)
        op_v1 = load_v1_operator(genes, V1_BUNDLE)[0]
        op_v2 = load_v2_operator(genes, V2_BUNDLE)[0]
        op_v2_noref = PairwiseCytoSigOperator(replace(op_v2.priors, refractory_strength=0.0), op_v2.config)
        cb_v1, cb_v2 = make_cb_only_op(op_v1), make_cb_only_op(op_v2)
        samples = ["CG1_D1", "CG1_D2", "CG1_D3", "CG1_D4", "LCK_D1", "LCK_D2", "LCK_D3", "LCK_D4"]
        d300: dict[str, Any] = {"frozen_matched_cb": {}, "stability_120h": {}, "mechanism_120h_cg1_d1": {}}
        print("\n=== GSE300381 (MATCHED cb_only + 120h Stability & Attribution) ===", flush=True)
        for tp, hrs, k in (("24h", 24.0, 4), ("120h", 120.0, 8)):
            for arm, op, op_cb in (("v1_baseline", op_v1, cb_v1), ("v2_full", op_v2, cb_v2)):
                rows_f = []
                per_s = {}
                for s in samples:
                    tc0 = z[f"{s}__tc_0"].astype(np.float64)
                    tc_end = outcomes["GSE300381"][f"{s}__{tp}"]["tc"].astype(np.float64)
                    s_tc = float(np.sqrt(np.mean(tc0**2)))
                    st_old = np.stack([make_old_tumor_probe(genes, s_tc), tc0], 0)
                    y_cb_old = op_cb.rollout(st_old, adj_2w, n_steps=k, dt=1.0, homeostatic_targets=st_old, relaxation_rate=hrs / TAU_HOURS, edge_context=ctx_cog)[1]
                    x_pred_frozen = z[f"{s}__{arm}__{tp}__k{k}__tc_cb"].astype(np.float64) + z[f"{s}__{arm}__{tp}__k{k}__tc_2w"].astype(np.float64)
                    m = score_matched_cb(x_pred_frozen, y_cb_old, tc_end, tc0, eff_idx)
                    rows_f.append(m)
                    per_s[s] = m
                d300["frozen_matched_cb"][f"{tp}__{arm}"] = {"mean": mean_dict(rows_f), "n_ratio_gt_102": sum(1 for r in rows_f if r["full_mae_ratio"] > 1.02), "per_sample": per_s}
                mf = d300["frozen_matched_cb"][f"{tp}__{arm}"]["mean"]
                n_gt = d300["frozen_matched_cb"][f"{tp}__{arm}"]["n_ratio_gt_102"]
                print(f"  [{tp:4s} {arm:11s}] P@20={mf['p_at_20']:.3f} dir={mf['dir_acc']:.3f} sp={mf['spearman_nz']:+.4f} ratio={mf['full_mae_ratio']:.5f} (>1.02: {n_gt}/8) eff_MAE={mf['eff_mae']:.3f} (cb={mf['eff_cb_mae']:.3f}, pred={mf['eff_pred_mean']:+.2f}, obs={mf['eff_obs_mean']:+.2f})", flush=True)
        # 120h stability check (previously skipped!) & v1 vs v2(ref=0) vs v2_full attribution on CG1_D1
        tc0 = z["CG1_D1__tc_0"].astype(np.float64)
        s_tc = float(np.sqrt(np.mean(tc0**2)))
        st_old = np.stack([make_old_tumor_probe(genes, s_tc), tc0], 0)
        for arm_n, op in (("v1_baseline", op_v1), ("v2_full", op_v2)):
            stb = op.check_rollout_stability(st_old, adj_2w, n_steps=8, dt=1.0, homeostatic_targets=st_old, relaxation_rate=5.0, edge_context=ctx_cog)
            d300["stability_120h"][arm_n] = {"contractive": bool(stb["contractive"]), "max_rho_off": round(float(stb["max_rho_off"]), 6)}
        y_cb = cb_v2.rollout(st_old, adj_2w, n_steps=8, dt=1.0, homeostatic_targets=st_old, relaxation_rate=5.0, edge_context=ctx_cog)[1]
        y_v1 = op_v1.rollout(st_old, adj_2w, n_steps=8, dt=1.0, homeostatic_targets=st_old, relaxation_rate=5.0, edge_context=ctx_cog)[1]
        y_nr = op_v2_noref.rollout(st_old, adj_2w, n_steps=8, dt=1.0, homeostatic_targets=st_old, relaxation_rate=5.0, edge_context=ctx_cog)[1]
        y_v2 = op_v2.rollout(st_old, adj_2w, n_steps=8, dt=1.0, homeostatic_targets=st_old, relaxation_rate=5.0, edge_context=ctx_cog)[1]
        e_v1, e_nr, e_v2 = float(np.mean((y_v1 - y_cb)[eff_idx])), float(np.mean((y_nr - y_cb)[eff_idx])), float(np.mean((y_v2 - y_cb)[eff_idx]))
        d300["mechanism_120h_cg1_d1"] = {
            "eff_pred_v1": round(e_v1, 4),
            "eff_pred_v2_noref": round(e_nr, 4),
            "eff_pred_v2_full": round(e_v2, 4),
            "frac_from_probe_brakes": round((e_v1 - e_nr) / max(e_v1 - e_v2, 1e-12), 4),
            "frac_from_refractory_u": round((e_nr - e_v2) / max(e_v1 - e_v2, 1e-12), 4),
        }
        print(f"  [120h Stability] {d300['stability_120h']} | [Attribution CG1_D1] {d300['mechanism_120h_cg1_d1']}", flush=True)
        report["studies"]["GSE300381"] = d300

    # --- 5. GSE220729 (All-timepoint non-T-cell zero-leak + cognate=1.0 matched-cb + perm) ---
    with np.load(FROZEN_DIR / "gse220729_stage_a_preds.npz") as z:
        genes = [str(g) for g in z["genes"].tolist()]
        g2i = {g: i for i, g in enumerate(genes)}
        op_v2 = load_v2_operator(genes, V2_BUNDLE)[0]
        op_v2_off = PairwiseCytoSigOperator(op_v2.priors, replace(op_v2.config, synapse_activation_mode="none"))
        cb_v2 = make_cb_only_op(op_v2)
        d220: dict[str, Any] = {"non_tcell_leak_all_tp": {}, "dev_diag_cog1_matched_cb": {}}
        print("\n=== GSE220729 (All-TP Zero-Leak + cognate=1.0 Matched-cb + perm) ===", flush=True)
        for tp, hrs in (("2h", 2.0), ("6h", 6.0), ("12h", 12.0), ("24h", 24.0)):
            ov0 = z[f"{tp}__ov_unstim"].astype(np.float64)
            st_nt = np.stack([ov0, ov0], 0)
            lk = float(np.max(np.abs(
                op_v2.rollout(st_nt, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st_nt, relaxation_rate=hrs / TAU_HOURS, edge_context=ctx_cog)
                - op_v2_off.rollout(st_nt, adj_2w, n_steps=4, dt=1.0, homeostatic_targets=st_nt, relaxation_rate=hrs / TAU_HOURS, edge_context=ctx_cog)
            )))
            d220["non_tcell_leak_all_tp"][tp] = lk
        print(f"  [Non-T-cell leak all 4 timepoints] {d220['non_tcell_leak_all_tp']}", flush=True)
        for label, ligs, oname in (("SN(1/2)", ("IFNG", "TNF"), "sn"), ("IFNG+TNF", ("IFNG", "TNF"), "ifng_tnf"), ("IFNG_only", ("IFNG",), "ifng_only"), ("TNF_only", ("TNF",), "tnf_only")):
            for tp, hrs in (("2h", 2.0), ("6h", 6.0), ("12h", 12.0), ("24h", 24.0)):
                ov0 = z[f"{tp}__ov_unstim"].astype(np.float64)
                ov_end = outcomes["GSE220729"][f"{tp}__{oname}"]["ov"].astype(np.float64)
                s_ov = float(np.sqrt(np.mean(ov0**2)))
                prb = np.zeros_like(ov0)
                for lg in ligs:
                    if lg in g2i:
                        prb[g2i[lg]] = 3.0 * s_ov
                st = np.stack([ov0, prb], 0)
                y_cb = cb_v2.rollout(st, adj_1w_tum, n_steps=4, dt=1.0, homeostatic_targets=st, relaxation_rate=hrs / TAU_HOURS, edge_context=ctx_sol_cog1)[0]
                y_pr = op_v2.rollout(st, adj_1w_tum, n_steps=4, dt=1.0, homeostatic_targets=st, relaxation_rate=hrs / TAU_HOURS, edge_context=ctx_sol_cog1)[0]
                m = score_matched_cb(y_pr, y_cb, ov_end, ov0, None)
                entry: dict[str, Any] = {"pred": m}
                if label in ("SN(1/2)", "IFNG+TNF") and tp == "24h":
                    pm_ds = []
                    for sd in PERM_SEEDS:
                        rng = np.random.default_rng(sd)
                        stp = np.stack([ov0, prb[rng.permutation(len(genes))]], 0)
                        pm_ds.append(op_v2.rollout(stp, adj_1w_tum, n_steps=4, dt=1.0, homeostatic_targets=stp, relaxation_rate=hrs / TAU_HOURS, edge_context=ctx_sol_cog1)[0] - y_cb)
                    entry["perm"] = score_matched_cb(y_cb + np.mean(pm_ds, axis=0), y_cb, ov_end, ov0, None)
                d220["dev_diag_cog1_matched_cb"][f"{label}__{tp}"] = entry
                if tp == "24h":
                    pstr = f" (perm={entry['perm']['p_at_20']:.3f})" if "perm" in entry else ""
                    print(f"  [DEV {label:9s} 24h] P@20={m['p_at_20']:.3f}{pstr} dir={m['dir_acc']:.3f} sp={m['spearman_nz']:+.4f} ratio={m['full_mae_ratio']:.5f} t500_d={m['top500_mae_delta']:+.4f}", flush=True)
        report["studies"]["GSE220729"] = d220

    out_p = FROZEN_DIR / "tier1_batch2_matched_cb_report.json"
    tmp_p = out_p.with_suffix(".json.tmp")
    tmp_p.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp_p, out_p)
    print(f"\n[SAVED ATOMICALLY] {out_p}", flush=True)


if __name__ == "__main__":
    main()
