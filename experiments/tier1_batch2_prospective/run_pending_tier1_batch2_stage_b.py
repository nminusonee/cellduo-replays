"""Prospective Tier-1 Batch-2 Stage-B (REVEAL on Modal) for PENDINGTESTS.md:
  1. GSE270399: Human CD22.CAR-T +/- MT-SLP-76 (0h -> 5h -> 24h, scRNA-seq)
  2. GSE272300: Human FACS-sorted CD8+ & CD4+ CS1-CAR-T +/- MM1S (24h, bulk RNA-seq)
  3. GSE218791: Human CD19 / CD72 / Empty CAR-T +/- SEM B-ALL (24h, bulk RSEM + Q3b contrast)
  4. GSE300381: Human CG1.CAR & CG1.ZZ.CAR.LCK T cells + AML (Day 1 [24h] & Day 5 [120h], bulk Salmon)
  5. GSE220729: Human OVCAR5 + CD8+ SN / IFN-g + TNF-a (2h/6h/12h/24h, bulk Salmon)

Strict Zero-Leakage Protocol:
  - Verifies SHA-256 locks on all 5 `{gse}_stage_a_preds.npz` files against their git-locked
    Stage-A manifests BEFORE fetching any Stage-B outcome endpoints.
  - Downloads and preprocesses Stage-B outcomes in 5 parallel Modal containers using the EXACT
    Stage-A gene ID mappings and scRNA-seq lineage marker demux rules.
  - Scores Q1-Q4 lab-utility metrics (`P@20`, `dir_acc`, `spearman_nz`, `full_mae_ratio`,
    `top500_mae_delta`, 12-gene `TCELL_EFFECTOR_GENES`, Q3b cognate-vs-Empty contrasts,
    5h/24h and 2h/6h/12h/24h kinetics, and Day-5 120h refractory adaptation).
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
from scipy.stats import spearmanr

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from benchmarks.phase30_gse214992_stage_b import score_vector
from benchmarks.run_pending_tier1_batch2_stage_a import (
    ENS_TO_SYM,
    FROZEN_DIR,
    TX2GENE,
    assert_modal_profile,
)
from cellduoreplay.cli import TCELL_EFFECTOR_GENES


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_one_study_outcomes_remote(study: str, payload: dict) -> tuple[str, dict]:
    import shutil
    import tempfile
    from pathlib import Path

    tmp_dir = Path(tempfile.mkdtemp(prefix=f"tier1_batch2_stage_b_{study}_"))
    try:
        return study, _fetch_one_study_outcomes_body(study, payload, tmp_dir)
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


def _fetch_one_study_outcomes_body(study: str, payload: dict, tmp_dir: Path) -> dict:
    import gzip
    import json
    import math
    import time
    import urllib.request

    import h5py
    import numpy as np
    from scipy.sparse import csc_matrix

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

    def parse_count_table_gz(path: Path) -> dict[str, float]:
        acc: dict[str, float] = {}
        with gzip.open(path, "rt", encoding="utf-8", errors="ignore") as fh:
            header_line = fh.readline()
            delim = "\t" if "\t" in header_line else ","
            header = [c.strip().strip('"') for c in header_line.rstrip("\r\n").split(delim)]
            hl = [c.lower() for c in header]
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
                val_col = 4 if len(header) >= 5 else 1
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
                    continue
                sym = map_gene_id(raw_id)
                if sym:
                    acc[sym] = acc.get(sym, 0.0) + max(v, 0.0)
        return acc

    def counts_to_log2cpm(acc: dict[str, float], ref_genes: list[str]) -> np.ndarray:
        cnt = np.array([acc.get(g, 0.0) for g in ref_genes], dtype=np.float64)
        lib = float(cnt.sum())
        return np.log2(cnt / max(lib, 1.0) * 1e6 + 1.0).astype(np.float32)

    ref_genes = payload["genes_by_study"][study]

    # 1. GSE270399 (5h & 24h scRNA-seq endpoints)
    if study == "GSE270399":
        print("[Stage-B] Fetching GSE270399 5h & 24h endpoints...", flush=True)

        def read_10x_h5(fp: Path):
            with h5py.File(fp, "r") as hf:
                grp = hf["matrix"]
                mat = csc_matrix(
                    (grp["data"][:], grp["indices"][:], grp["indptr"][:]),
                    shape=tuple(int(x) for x in grp["shape"][:]),
                )
                feat_names = [g.decode("utf-8").strip().upper() for g in grp["features"]["name"][:]]
                if "feature_type" in grp["features"]:
                    feat_types = [t.decode("utf-8") for t in grp["features"]["feature_type"][:]]
                else:
                    feat_types = ["Gene Expression"] * len(feat_names)
            gex_rows = np.array([i for i, t in enumerate(feat_types) if t == "Gene Expression"], dtype=np.int64)
            return mat[gex_rows, :].tocsr(), [feat_names[i] for i in gex_rows.tolist()]

        def marker_sums(sub, gex_syms, names: tuple[str, ...]) -> np.ndarray:
            sym_to_rows: dict[str, list[int]] = {}
            for idx, s in enumerate(gex_syms):
                if s:
                    sym_to_rows.setdefault(s, []).append(idx)
            rows = [r for nm in names for r in sym_to_rows.get(nm, ())]
            if not rows:
                return np.zeros(sub.shape[1], dtype=np.float64)
            return np.asarray(sub[rows, :].sum(axis=0)).ravel().astype(np.float64)

        def to_log2cpm(sub, gex_syms, mask: np.ndarray) -> np.ndarray:
            if not np.any(mask):
                raise RuntimeError("Empty mask in GSE270399 Stage-B")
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
        out: dict[str, dict] = {}
        for k, url in urls.items():
            fp = fetch(url, f"GSE270399_{k}.h5")
            sub, syms = read_10x_h5(fp)
            umi = np.asarray(sub.sum(axis=0)).ravel().astype(np.float64)
            cd3 = marker_sums(sub, syms, ("CD3D", "CD3E", "CD3G"))
            cd8 = marker_sums(sub, syms, ("CD8A", "CD8B"))
            cd4 = marker_sums(sub, syms, ("CD4",))
            b_tum = marker_sums(sub, syms, ("CD19", "CD22", "MS4A1"))
            cd8_mask = (umi >= 500.0) & (cd3 >= 2.0) & (cd8 >= 1.0) & (cd4 == 0.0) & (b_tum == 0.0)
            allt_mask = (umi >= 500.0) & (cd3 >= 2.0) & (b_tum == 0.0)
            out[k] = {
                "cd8": to_log2cpm(sub, syms, cd8_mask),
                "allt": to_log2cpm(sub, syms, allt_mask),
                "n_cd8": int(cd8_mask.sum()),
                "n_allt": int(allt_mask.sum()),
                "n_raw": int(sub.shape[1]),
            }
        print("[Stage-B] GSE270399 DONE.", flush=True)
        return out

    # 2. GSE272300 (coVeh_1/2 CD8 & CD4 outcomes)
    if study == "GSE272300":
        print("[Stage-B] Fetching GSE272300 coVeh endpoints...", flush=True)
        fp = fetch("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE272nnn/GSE272300/suppl/GSE272300_read_counts.txt.gz", "GSE272300_read_counts.txt.gz")
        with gzip.open(fp, "rt", encoding="utf-8", errors="ignore") as fh:
            header_line = fh.readline()
            delim = "\t" if "\t" in header_line else ","
            header = [c.strip().strip('"') for c in header_line.rstrip("\r\n").split(delim)]
            out_cols: dict[str, int] = {}
            for idx, col in enumerate(header):
                cl = col.lower().replace("_", "-").replace(" ", "-")
                if "coveh" in cl:
                    out_cols[col] = idx
            if not out_cols:
                raise RuntimeError(f"Could not find coVeh columns in GSE272300 header: {header}")
            acc_map: dict[str, dict[str, float]] = {c: {} for c in out_cols}
            for line in fh:
                if not line.strip():
                    continue
                parts = line.rstrip("\r\n").split(delim)
                raw_id = parts[0].strip().strip('"')
                if raw_id.startswith("__"):
                    continue
                sym = map_gene_id(raw_id)
                if not sym:
                    continue
                for c, idx in out_cols.items():
                    if idx >= len(parts):
                        continue
                    try:
                        v = float(parts[idx])
                    except ValueError:
                        continue
                    if math.isfinite(v):
                        acc_map[c][sym] = acc_map[c].get(sym, 0.0) + max(v, 0.0)
        out = {
            c.replace(" ", "_").replace("-", "_"): {
                "tc": counts_to_log2cpm(acc_map[c], ref_genes),
                "lib": round(float(sum(acc_map[c].values())), 1),
            }
            for c in sorted(out_cols.keys())
        }
        print("[Stage-B] GSE272300 DONE.", flush=True)
        return out

    # 3. GSE218791 (9 tumor RSEM endpoints)
    if study == "GSE218791":
        print("[Stage-B] Fetching GSE218791 9 tumor endpoints...", flush=True)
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
        out = {}
        for name, url in tumor_urls:
            fp = fetch(url, f"GSE218791_{name}.tsv.gz")
            acc = parse_count_table_gz(fp)
            out[name] = {"tc": counts_to_log2cpm(acc, ref_genes), "lib": round(float(sum(acc.values())), 1)}
        print("[Stage-B] GSE218791 DONE.", flush=True)
        return out

    # 4. GSE300381 (16 outcome GSMs x 2 lanes: Day 1 [24h] and Day 5 [120h])
    if study == "GSE300381":
        print("[Stage-B] Fetching GSE300381 Day 1 & Day 5 endpoints...", flush=True)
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
                fp = fetch(url, f"GSE300381_{key}_{lane}.txt.gz")
                acc_l = parse_count_table_gz(fp)
                for g, v in acc_l.items():
                    acc_sum[g] = acc_sum.get(g, 0.0) + v
            out[key] = {"tc": counts_to_log2cpm(acc_sum, ref_genes), "lib": round(float(sum(acc_sum.values())), 1)}
        print("[Stage-B] GSE300381 DONE.", flush=True)
        return out

    # 5. GSE220729 (16 OVCAR5 soluble endpoints: SN, IFNG+TNF, IFNG, TNF x 2h/6h/12h/24h)
    if study == "GSE220729":
        print("[Stage-B] Fetching GSE220729 16 soluble endpoints...", flush=True)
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
        out = {}
        for key, url in outcomes_220:
            fp = fetch(url, f"GSE220729_{key}.tsv.gz")
            acc = parse_count_table_gz(fp)
            out[key] = {"ov": counts_to_log2cpm(acc, ref_genes), "lib": round(float(sum(acc.values())), 1)}
        print("[Stage-B] GSE220729 DONE.", flush=True)
        return out

    raise ValueError(f"Unknown study: {study}")


def full_metrics(
    pred_d: np.ndarray,
    cb_vec: np.ndarray,
    obs_end: np.ndarray,
    obs_start: np.ndarray,
    eff_idx: np.ndarray | None = None,
) -> dict[str, Any]:
    obs_d = obs_end - obs_start
    sc = score_vector(pred_d, obs_d)
    cb_mae = float(np.mean(np.abs(cb_vec - obs_end)))
    pred_mae = float(np.mean(np.abs((cb_vec + pred_d) - obs_end)))
    full_ratio = pred_mae / max(cb_mae, 1e-12)
    top500_idx = np.argsort(np.abs(obs_d))[-500:]
    t500_cb = float(np.mean(np.abs(cb_vec[top500_idx] - obs_end[top500_idx])))
    t500_pred = float(np.mean(np.abs((cb_vec[top500_idx] + pred_d[top500_idx]) - obs_end[top500_idx])))
    res: dict[str, Any] = {
        **sc,
        "full_mae_ratio": round(full_ratio, 5),
        "top500_mae_delta": round(t500_pred - t500_cb, 5),
        "pred_l2": round(float(np.linalg.norm(pred_d)), 4),
        "obs_l2": round(float(np.linalg.norm(obs_d)), 4),
    }
    if eff_idx is not None and eff_idx.size > 0:
        pe = pred_d[eff_idx]
        oe = obs_d[eff_idx]
        eff_mae = float(np.mean(np.abs(pe - oe)))
        eff_cb_mae = float(np.mean(np.abs(oe)))
        nz = np.abs(pe) > 1e-6
        eff_dir = float(np.mean(np.sign(pe[nz]) == np.sign(oe[nz]))) if np.any(nz) else 0.0
        res["eff12_mae"] = round(eff_mae, 4)
        res["eff12_cb_mae"] = round(eff_cb_mae, 4)
        res["eff12_dir"] = round(eff_dir, 4)
        res["eff12_pred_mean"] = round(float(np.mean(pe)), 4)
        res["eff12_obs_mean"] = round(float(np.mean(oe)), 4)
    return res


def mean_metrics(rows: list[dict[str, Any]]) -> dict[str, float]:
    keys = [k for k in rows[0].keys() if isinstance(rows[0][k], (int, float))]
    return {k: round(float(np.mean([r[k] for r in rows])), 5) for k in keys}


def eval_gse270399(npz: Any, outcomes: dict) -> dict:
    genes = [str(g) for g in npz["genes"].tolist()]
    g2i = {g: i for i, g in enumerate(genes)}
    eff_idx = np.asarray([g2i[g] for g in TCELL_EFFECTOR_GENES if g in g2i], dtype=np.int64)
    rep: dict[str, Any] = {"outcomes_qc": {k: {kk: vv for kk, vv in v.items() if kk not in ("cd8", "allt")} for k, v in outcomes.items()}, "arms": {}}
    print("\n================ GSE270399 STAGE-B REVEAL (0h -> 5h -> 24h) ================", flush=True)
    for pop in ("cd8", "allt"):
        for arm in ("v1_baseline", "v2_full"):
            for tp, k in (("5h", 4), ("24h", 4), ("24h", 8)):
                rows_2w, rows_1w, rows_sw, rows_perm = [], [], [], []
                per_cond = {}
                for cond in ("car", "car_slp76"):
                    pref = f"{cond}_{pop}"
                    tc_0 = npz[f"{pref}__tc_0"].astype(np.float64)
                    tc_end = outcomes[f"{cond}__{tp}"][pop].astype(np.float64)
                    cb = npz[f"{pref}__{arm}__{tp}__k{k}__tc_cb"].astype(np.float64)
                    p2w = npz[f"{pref}__{arm}__{tp}__k{k}__tc_2w"].astype(np.float64)
                    p1w = npz[f"{pref}__{arm}__{tp}__k{k}__tc_1w"].astype(np.float64)
                    psw = npz[f"{pref}__{arm}__{tp}__k{k}__tc_sw"].astype(np.float64)
                    ppm = npz[f"{pref}__{arm}__{tp}__k{k}__tc_perm"].astype(np.float64)
                    m2 = full_metrics(p2w, cb, tc_end, tc_0, eff_idx)
                    m1 = full_metrics(p1w, cb, tc_end, tc_0, eff_idx)
                    ms = full_metrics(psw, cb, tc_end, tc_0, eff_idx)
                    mp = full_metrics(ppm, cb, tc_end, tc_0, eff_idx)
                    per_cond[cond] = {"2w": m2, "1w": m1, "sw": ms, "perm": mp}
                    rows_2w.append(m2); rows_1w.append(m1); rows_sw.append(ms); rows_perm.append(mp)
                key = f"{pop}__{arm}__{tp}__k{k}"
                rep["arms"][key] = {
                    "mean_2w": mean_metrics(rows_2w),
                    "mean_1w": mean_metrics(rows_1w),
                    "mean_sw": mean_metrics(rows_sw),
                    "mean_perm": mean_metrics(rows_perm),
                    "per_cond": per_cond,
                }
                if pop == "cd8" and k == 4:
                    m = rep["arms"][key]["mean_2w"]
                    mp = rep["arms"][key]["mean_perm"]
                    print(f"  [CD8 {arm:11s} {tp:3s} k=4] P@20={m['p_at_20']:.3f} (perm={mp['p_at_20']:.3f}) | dir={m['dir_acc']:.3f} | sp={m['spearman_nz']:+.4f} | ratio={m['full_mae_ratio']:.5f} | t500_d={m['top500_mae_delta']:+.4f} | eff12_MAE={m['eff12_mae']:.3f} (cb={m['eff12_cb_mae']:.3f}, dir={m['eff12_dir']:.2f})", flush=True)
    return rep


def eval_gse272300(npz: Any, outcomes: dict) -> dict:
    genes = [str(g) for g in npz["genes"].tolist()]
    g2i = {g: i for i, g in enumerate(genes)}
    eff_idx = np.asarray([g2i[g] for g in TCELL_EFFECTOR_GENES if g in g2i], dtype=np.int64)
    pairs = {
        "CD8": [("Veh_1_CD8", "coVeh_1_CD8"), ("Veh_2_CD8", "coVeh_2_CD8")],
        "CD4": [("Veh_1_CD4", "coVeh_1_CD4"), ("Veh_2_CD4", "coVeh_2_CD4")],
    }
    rep: dict[str, Any] = {"arms": {}}
    print("\n================ GSE272300 STAGE-B REVEAL (FACS CD8+/CD4+ 24h) ================", flush=True)
    for subset, plist in pairs.items():
        for arm in ("v1_baseline", "v2_full"):
            rows_2w, rows_1w, rows_sw, rows_perm = [], [], [], []
            per_rep = {}
            for base_k, out_k in plist:
                # Match case-insensitively in outcomes
                ok_match = next(k for k in outcomes.keys() if k.lower() == out_k.lower())
                tc_0 = npz[f"{base_k}__tc_0"].astype(np.float64)
                tc_end = outcomes[ok_match]["tc"].astype(np.float64)
                cb = npz[f"{base_k}__{arm}__24h__k4__tc_cb"].astype(np.float64)
                p2w = npz[f"{base_k}__{arm}__24h__k4__tc_2w"].astype(np.float64)
                p1w = npz[f"{base_k}__{arm}__24h__k4__tc_1w"].astype(np.float64)
                psw = npz[f"{base_k}__{arm}__24h__k4__tc_sw"].astype(np.float64)
                ppm = npz[f"{base_k}__{arm}__24h__k4__tc_perm"].astype(np.float64)
                m2 = full_metrics(p2w, cb, tc_end, tc_0, eff_idx)
                m1 = full_metrics(p1w, cb, tc_end, tc_0, eff_idx)
                ms = full_metrics(psw, cb, tc_end, tc_0, eff_idx)
                mp = full_metrics(ppm, cb, tc_end, tc_0, eff_idx)
                per_rep[base_k] = {"2w": m2, "1w": m1, "sw": ms, "perm": mp}
                rows_2w.append(m2); rows_1w.append(m1); rows_sw.append(ms); rows_perm.append(mp)
            key = f"{subset}__{arm}"
            rep["arms"][key] = {
                "mean_2w": mean_metrics(rows_2w),
                "mean_1w": mean_metrics(rows_1w),
                "mean_sw": mean_metrics(rows_sw),
                "mean_perm": mean_metrics(rows_perm),
                "per_rep": per_rep,
            }
            m = rep["arms"][key]["mean_2w"]
            mp = rep["arms"][key]["mean_perm"]
            print(f"  [{subset:3s} {arm:11s}] P@20={m['p_at_20']:.3f} (perm={mp['p_at_20']:.3f}) | dir={m['dir_acc']:.3f} | sp={m['spearman_nz']:+.4f} | ratio={m['full_mae_ratio']:.5f} | t500_d={m['top500_mae_delta']:+.4f} | eff12_MAE={m['eff12_mae']:.3f} (cb={m['eff12_cb_mae']:.3f}, dir={m['eff12_dir']:.2f})", flush=True)
    return rep


def eval_gse218791(npz: Any, outcomes: dict) -> dict:
    genes = [str(g) for g in npz["genes"].tolist()]
    g2i = {g: i for i, g in enumerate(genes)}
    eff_idx = np.asarray([g2i[g] for g in TCELL_EFFECTOR_GENES if g in g2i], dtype=np.int64)
    rep: dict[str, Any] = {"arms": {}, "q3b_contrasts": {}}
    print("\n================ GSE218791 STAGE-B REVEAL (CD19/CD72 vs Empty 24h) ================", flush=True)
    for arm in ("v1_baseline", "v2_full"):
        pred_by_car: dict[str, list[np.ndarray]] = {}
        obs_by_car: dict[str, list[np.ndarray]] = {}
        for car in ("CD19", "CD72", "Empty"):
            rows_2w, rows_perm = [], []
            pred_by_car[car] = []
            obs_by_car[car] = []
            for r in (1, 2, 3):
                bk = f"{car}_notumor_{r}"
                ok = f"{car}_tumor_{r}"
                tc_0 = npz[f"{bk}__tc_0"].astype(np.float64)
                tc_end = outcomes[ok]["tc"].astype(np.float64)
                cb = npz[f"{bk}__{arm}__24h__k4__tc_cb"].astype(np.float64)
                p2w = npz[f"{bk}__{arm}__24h__k4__tc_2w"].astype(np.float64)
                ppm = npz[f"{bk}__{arm}__24h__k4__tc_perm"].astype(np.float64)
                rows_2w.append(full_metrics(p2w, cb, tc_end, tc_0, eff_idx))
                rows_perm.append(full_metrics(ppm, cb, tc_end, tc_0, eff_idx))
                pred_by_car[car].append(p2w)
                obs_by_car[car].append(tc_end - tc_0)
            rep["arms"][f"{car}__{arm}"] = {"mean_2w": mean_metrics(rows_2w), "mean_perm": mean_metrics(rows_perm)}
            m = rep["arms"][f"{car}__{arm}"]["mean_2w"]
            mp = rep["arms"][f"{car}__{arm}"]["mean_perm"]
            print(f"  [{car:5s} {arm:11s}] P@20={m['p_at_20']:.3f} (perm={mp['p_at_20']:.3f}) | dir={m['dir_acc']:.3f} | sp={m['spearman_nz']:+.4f} | ratio={m['full_mae_ratio']:.5f} | t500_d={m['top500_mae_delta']:+.4f} | eff12_MAE={m['eff12_mae']:.3f} (cb={m['eff12_cb_mae']:.3f}, pred={m['eff12_pred_mean']:+.2f}, obs={m['eff12_obs_mean']:+.2f})", flush=True)
        # Q3b contrasts: (CD19 - Empty) and (CD72 - Empty) mean ΔΔx
        emp_p = np.mean(pred_by_car["Empty"], axis=0)
        emp_o = np.mean(obs_by_car["Empty"], axis=0)
        for car in ("CD19", "CD72"):
            ddx_p = np.mean(pred_by_car[car], axis=0) - emp_p
            ddx_o = np.mean(obs_by_car[car], axis=0) - emp_o
            sc = score_vector(ddx_p, ddx_o)
            eff_mae = float(np.mean(np.abs(ddx_p[eff_idx] - ddx_o[eff_idx])))
            eff_null = float(np.mean(np.abs(ddx_o[eff_idx])))
            rep["q3b_contrasts"][f"{car}_minus_Empty__{arm}"] = {
                **sc,
                "eff12_ddx_mae": round(eff_mae, 4),
                "eff12_ddx_null_mae": round(eff_null, 4),
            }
            print(f"  [Q3b {car}-Empty {arm:11s}] P@20_ddx={sc['p_at_20']:.3f} | dir={sc['dir_acc']:.3f} | sp={sc['spearman_nz']:+.4f} | eff12_ddx_MAE={eff_mae:.3f} (null={eff_null:.3f})", flush=True)
    return rep


def eval_gse300381(npz: Any, outcomes: dict) -> dict:
    genes = [str(g) for g in npz["genes"].tolist()]
    g2i = {g: i for i, g in enumerate(genes)}
    eff_idx = np.asarray([g2i[g] for g in TCELL_EFFECTOR_GENES if g in g2i], dtype=np.int64)
    samples = ["CG1_D1", "CG1_D2", "CG1_D3", "CG1_D4", "LCK_D1", "LCK_D2", "LCK_D3", "LCK_D4"]
    rep: dict[str, Any] = {"arms": {}}
    print("\n================ GSE300381 STAGE-B REVEAL (Day 1 [24h] & Day 5 [120h]) ================", flush=True)
    for tp, k in (("24h", 4), ("120h", 8)):
        for arm in ("v1_baseline", "v2_full"):
            rows_all, rows_perm = [], []
            per_s = {}
            for s in samples:
                tc_0 = npz[f"{s}__tc_0"].astype(np.float64)
                tc_end = outcomes[f"{s}__{tp}"]["tc"].astype(np.float64)
                cb = npz[f"{s}__{arm}__{tp}__k{k}__tc_cb"].astype(np.float64)
                p2w = npz[f"{s}__{arm}__{tp}__k{k}__tc_2w"].astype(np.float64)
                ppm = npz[f"{s}__{arm}__{tp}__k{k}__tc_perm"].astype(np.float64)
                m2 = full_metrics(p2w, cb, tc_end, tc_0, eff_idx)
                mp = full_metrics(ppm, cb, tc_end, tc_0, eff_idx)
                per_s[s] = {"2w": m2, "perm": mp}
                rows_all.append(m2); rows_perm.append(mp)
            rep["arms"][f"{tp}__{arm}"] = {"mean_2w": mean_metrics(rows_all), "mean_perm": mean_metrics(rows_perm), "per_sample": per_s}
            m = rep["arms"][f"{tp}__{arm}"]["mean_2w"]
            mp = rep["arms"][f"{tp}__{arm}"]["mean_perm"]
            print(f"  [{tp:4s} {arm:11s}] P@20={m['p_at_20']:.3f} (perm={mp['p_at_20']:.3f}) | dir={m['dir_acc']:.3f} | sp={m['spearman_nz']:+.4f} | ratio={m['full_mae_ratio']:.5f} | t500_d={m['top500_mae_delta']:+.4f} | eff12_MAE={m['eff12_mae']:.3f} (cb={m['eff12_cb_mae']:.3f}, pred={m['eff12_pred_mean']:+.2f}, obs={m['eff12_obs_mean']:+.2f})", flush=True)
    return rep


def eval_gse220729(npz: Any, outcomes: dict) -> dict:
    rep: dict[str, Any] = {"arms": {}, "specificity_24h": {}}
    print("\n================ GSE220729 STAGE-B REVEAL (OVCAR5 2h/6h/12h/24h Soluble) ================", flush=True)
    # Matched probe -> outcome pairs
    pairs = [
        ("ifng_tnf", "sn", "SN(1/2)"),
        ("ifng_tnf", "ifng_tnf", "IFNG+TNF"),
        ("ifng_only", "ifng_only", "IFNG_only"),
        ("tnf_only", "tnf_only", "TNF_only"),
    ]
    for arm in ("v1_baseline", "v2_full"):
        for pname, oname, label in pairs:
            for tp in ("2h", "6h", "12h", "24h"):
                ov_0 = npz[f"{tp}__ov_unstim"].astype(np.float64)
                ov_end = outcomes[f"{tp}__{oname}"]["ov"].astype(np.float64)
                cb = npz[f"{tp}__{pname}__{arm}__ov_cb"].astype(np.float64)
                pred = npz[f"{tp}__{pname}__{arm}__ov_pred"].astype(np.float64)
                m = full_metrics(pred, cb, ov_end, ov_0, None)
                entry = {"pred": m}
                if pname == "ifng_tnf":
                    perm = npz[f"{tp}__{pname}__{arm}__ov_perm"].astype(np.float64)
                    entry["perm"] = full_metrics(perm, cb, ov_end, ov_0, None)
                rep["arms"][f"{arm}__{label}__{tp}"] = entry
                if arm == "v2_full":
                    pstr = f" (perm={entry['perm']['p_at_20']:.3f})" if "perm" in entry else ""
                    print(f"  [v2 {label:9s} {tp:3s}] P@20={m['p_at_20']:.3f}{pstr} | dir={m['dir_acc']:.3f} | sp={m['spearman_nz']:+.4f} | ratio={m['full_mae_ratio']:.5f} | t500_d={m['top500_mae_delta']:+.4f}", flush=True)
    # Cross-cytokine specificity matrix at 24h (v2_full)
    ov_0 = npz["24h__ov_unstim"].astype(np.float64)
    for pname in ("ifng_only", "tnf_only"):
        pred = npz[f"24h__{pname}__v2_full__ov_pred"].astype(np.float64)
        for oname in ("ifng_only", "tnf_only"):
            obs_d = outcomes[f"24h__{oname}"]["ov"].astype(np.float64) - ov_0
            rep["specificity_24h"][f"probe_{pname}__vs__obs_{oname}"] = score_vector(pred, obs_d)
    s_ii = rep["specificity_24h"]["probe_ifng_only__vs__obs_ifng_only"]["p_at_20"]
    s_it = rep["specificity_24h"]["probe_ifng_only__vs__obs_tnf_only"]["p_at_20"]
    s_ti = rep["specificity_24h"]["probe_tnf_only__vs__obs_ifng_only"]["p_at_20"]
    s_tt = rep["specificity_24h"]["probe_tnf_only__vs__obs_tnf_only"]["p_at_20"]
    print(f"  [24h Cross-Cytokine Specificity P@20] IFNG->IFNG={s_ii:.3f} vs IFNG->TNF={s_it:.3f} | TNF->TNF={s_tt:.3f} vs TNF->IFNG={s_ti:.3f}", flush=True)
    return rep


def main() -> None:
    assert_modal_profile("ananimm052")
    studies = ["GSE270399", "GSE272300", "GSE218791", "GSE300381", "GSE220729"]

    # 1. Verify ALL Stage-A SHA-256 locks BEFORE fetching any Stage-B outcomes
    npzs: dict[str, Any] = {}
    mans: dict[str, dict] = {}
    genes_by_study: dict[str, list[str]] = {}
    for gse in studies:
        npz_p = FROZEN_DIR / f"{gse.lower()}_stage_a_preds.npz"
        man_p = FROZEN_DIR / f"{gse.lower()}_stage_a_manifest.json"
        man = json.loads(man_p.read_text(encoding="utf-8"))
        actual_sha = sha256_file(npz_p)
        if actual_sha != man["preds_npz_sha256"]:
            raise RuntimeError(f"SHA-256 mismatch for {gse}: {actual_sha} != {man['preds_npz_sha256']}")
        print(f"[LOCK VERIFIED] {gse} | SHA-256={actual_sha[:16]}...", flush=True)
        npz = np.load(npz_p, allow_pickle=False)
        npzs[gse] = npz
        mans[gse] = man
        genes_by_study[gse] = [str(g) for g in npz["genes"].tolist()]

    # 2. Fetch Stage-B outcomes in 5 parallel Modal containers
    payload = {
        "ens_to_sym_bytes": ENS_TO_SYM.read_bytes(),
        "tx2gene_bytes": TX2GENE.read_bytes(),
        "genes_by_study": genes_by_study,
    }

    import modal

    app = modal.App("cellduoreplay-pending-tier1-batch2-stage-b")
    image = modal.Image.debian_slim(python_version="3.13").pip_install("numpy", "scipy", "h5py")

    @app.function(image=image, cpu=2.0, timeout=900, serialized=True)
    def run_fetch(study: str, p: dict) -> tuple[str, dict]:
        return fetch_one_study_outcomes_remote(study, p)

    print("Fetching Stage-B outcomes in 5 parallel Modal containers...", flush=True)
    outcomes_all: dict[str, dict] = {}
    with modal.enable_output():
        with app.run():
            for gse, data in run_fetch.starmap([(s, payload) for s in studies]):
                outcomes_all[gse] = data

    # 3. Evaluate and write JSON reports
    evaluators = {
        "GSE270399": eval_gse270399,
        "GSE272300": eval_gse272300,
        "GSE218791": eval_gse218791,
        "GSE300381": eval_gse300381,
        "GSE220729": eval_gse220729,
    }
    for gse in studies:
        rep = evaluators[gse](npzs[gse], outcomes_all[gse])
        rep["study"] = gse
        rep["preds_npz_sha256"] = mans[gse]["preds_npz_sha256"]
        rep["stage_a_git_commit"] = mans[gse]["git_commit"]
        out_p = FROZEN_DIR / f"{gse.lower()}_stage_b_report.json"
        out_p.write_text(json.dumps(rep, indent=2) + "\n", encoding="utf-8")
        print(f"[SAVED] {out_p}", flush=True)


if __name__ == "__main__":
    main()
