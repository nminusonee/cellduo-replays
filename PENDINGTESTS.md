# Pending GEO Tests (`PENDINGTESTS.md`)

> Screened strictly under [`CANDIDATE.md`](CANDIDATE.md) (4 mandatory hard gates + [`BURN_TABLE.md`](BURN_TABLE.md) exclusion).
> No expression matrices have been downloaded yet for the remaining **Tier 2** candidates below (`GSE172325`, `GSE282046`). Both remain **untouched** and eligible for leak-free Stage-A freeze -> Stage-B reveal.

---

## Summary Verdict Table

| Study | Priority | Burn Table | Gate 1: Human (`9606`) | Gate 2: Acute `<=72h` | Gate 3: Baselines & Sorting/Demux | Gate 4: `RNA-Seq` Only | Target |
| :--- | :---: | :---: | :---: | :---: | :--- | :---: | :--- |
| **`GSE172325`** | **Tier 2** | PASS | PASS | PASS (`<=24h` breast PDO + TEG co-culture) | **PARTIAL** (Both-side `0h` baselines: 13 bulk PDOs + scRNA-seq unexposed TEGs; post-co-culture scRNA-seq is T-cell side only) | PASS | `Tumour -> T-cell` return-leg differential sensitivity (`13T` sensitive vs `10T` intermediate PDO) |
| **`GSE282046`** | **Tier 2** | PASS | PASS | PASS (`0h -> 12h -> 24h -> 48h` CAR-T co-culture) | **PARTIAL** (`0h` CAR-T baselines for 2 donors + `12h/24h/48h` scRNA-seq; verify tumour presence in `RAW.tar` at Stage-A) | PASS | Human multi-timepoint acute-to-refractory trajectory (`u_i(t)` onset at `48h`, replaces `GSE320177`) |

> **Previously Completed (Archived and Permanently Burned in [`BURN_TABLE.md`](BURN_TABLE.md) -- Do Not Re-Run):**
> - Batch 1: `GSE277569`, `GSE303680`, `GSE345409` -> see [`experiments/tier1_pending_prospective/tier1_pending_prospective_report.md`](experiments/tier1_pending_prospective/tier1_pending_prospective_report.md).
> - Batch 2 (Deep-Check Downgraded & Matched-`cb_only` Rescored): `GSE270399`, `GSE272300`, `GSE218791`, `GSE300381`, `GSE220729` -> see [`experiments/tier1_batch2_prospective/tier1_batch2_prospective_report.md`](experiments/tier1_batch2_prospective/tier1_batch2_prospective_report.md).

---

## Tier 2 Candidates (Conditional -- Partial Gate 3)

### 1. `GSE172325` -- Human Breast Cancer Organoids (PDOs) <-> Engineered T Cells (TEGs) (`<= 24h`)
- **URL:** <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE172325> | **PMID:** `35879361`
- **Organism / Assay:** *Homo sapiens* (`taxid=9606`), bulk RNA-seq (13 untreated breast PDOs) + 10x/SORT-seq scRNA-seq (non-exposed TEGs + TEGs exposed to `10T` vs `13T` PDOs; `n=25` GSMs, `RNA-Seq` only).
- **Why Conditional:** Has real baseline RNA-seq on **both** sides (`10T`/`13T` untreated PDOs + non-exposed TEGs), allowing a leak-free two-sided initialisation to test whether `13T` (100% killed) vs `10T` (51% killed) drives distinct T-cell trajectories. However, post-co-culture profiling is T-cell-only (no post-co-culture tumour RNA-seq) and tumour baseline is bulk vs T-cell scRNA-seq.

### 2. `GSE282046` -- Human CAR-T Multi-Timepoint Tumour Co-Culture (`0h -> 12h -> 24h -> 48h`, scRNA-seq)
- **URL:** <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE282046> | **PMID:** `39572158`
- **Organism / Assay:** *Homo sapiens* (`taxid=9606`), scRNA-seq (`n=8` GSMs, `RNA-Seq` only: `Donor14` & `Donor16` baseline + `12h`, `24h`, `48h` tumour co-culture).
- **Why Conditional:** Clean human acute multi-timepoint trajectory (`0h -> 12h -> 24h -> 48h`, 2 donors) for testing `u_i(t)` refractory onset around `48h`, but lacks a separate tumour `0h` monoculture GSM; Stage-A must check `GSE282046_RAW.tar` to confirm whether tumour cells are captured alongside CAR-T cells or if it is T-cell-only.

---

## Rejected Candidates Log (Do Not Re-Screen)

All accessions below are *Homo sapiens* (`9606`) and non-burned, but **failed** one or more `CANDIDATE.md` hard gates during metadata screening:

| Study | Failing Gate(s) | Reason for Immediate Rejection |
| :--- | :---: | :--- |
| `GSE297912` | Gate 3 | Baseline CRC organoids only (`n=10`); no co-culture or T-cell RNA-seq |
| `GSE351196` | Gate 3 | Lymphoma cell lines +/- ruxolitinib monoculture only; no T-cell co-culture RNA-seq |
| `GSE160752` | Gate 3 | Sorted NK/CD8 cells from treated HGSC organoid co-cultures only; no `0h` or tumour baseline |
| `GSE160154` / `GSE160160` | Gate 2, Gate 3 | Chronic Day 16-28 CAR-T dysfunction (`>72h`); T-cell side only (no tumour baseline) |
| `GSE215037` | Gate 3 | `12h` melanoma TILs sorted post-co-culture (`CD69+` vs `CD69-`) only; no `0h` baseline or tumour RNA-seq |
| `GSE210654` | Gate 3 | Untreated GBM BTIC shRNA knockdown monocultures only; no T-cell co-culture RNA-seq |
| `GSE111360` | Gate 3, Gate 4 | Mixed `OTHER` (VDJ) + `CD45+` fresh tumour vs organoid; no acute `<=72h` anti-PD-1 / co-culture baseline |
| `GSE234706` | Gate 3 | `36h` FACS-sorted ES-2 + T cells (`DMSO` vs `BTYNB`), but no `0h` / monoculture baseline on either side (sibling `GSE234707` already `EXCLUDED`) |
| `GSE302681` | Gate 3 | Post-co-culture CAR-T cells only (`24h` + 5-cycle CAE); no `0h` monoculture or tumour RNA-seq; FPKM only |
| `GSE311792` | Gate 3 | Unsorted bulk lung tumour-oid + CAF + PBMC mixtures (not sorted/demuxed) |
| `GSE347204` | Gate 2, Gate 3 | Day 5 (`120h`) PDO + CAF co-culture (no CD8+ T cells in RNA-seq) |
| `GSE288472` | Gate 3 | H929 myeloma treated with conditioned media only; no T-cell RNA-seq |
| `GSE328224` | Gate 3 | Post-co-culture `24h` CD8+ CAR-T only; no `0h` baseline or tumour RNA-seq; FPKM only |
| `GSE320438` | Gate 3 | CAR-T `0h` + `24h` co-culture (`THP-1`, `OCI-AML3`), but T-cell side only (no tumour baseline or endpoint) |
| `GSE312209` | Gate 3 | Pancreatic duct-like organoid monoculture + `biTcells` scRNA-seq, but no T-cell `0h`/monoculture baseline |
| `GSE298369` | Gate 3 | `24h` CAR-T + DLBCL scRNA-seq (`+/- 1,25(OH)2D3`), but no `0h` / monoculture baseline on either side |
| `GSE291834` | Gate 3 | `72h` CAR-T + 697 B-ALL scRNA-seq (`Mock T` vs `CAR-T`), but no `0h` / monoculture baseline |
| `GSE278601` | Gate 3, Gate 4 | CRISPR `ITK-KO` CAR-T monoculture only; no tumour co-culture |
| `GSE285214` | Gate 2, Gate 3 | Multi-week/year post-infusion PBMC draws (Days 7-1344) + Day 13/23 bulk TCR-T |
| `GSE303868` | Gate 4 | `library_strategy = OTHER` (antibody-demuxed CITE-seq CD45+ RCC PDTF, no `RNA-Seq` tag) |
| `GSE346950` | Gate 3 | Multiome GEX+ATAC of unstimulated vs stimulated CAR-T cells only (no tumour side) |
