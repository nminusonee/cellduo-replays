# Opened-Study Burn Table (`Cellduo Replay`)

This table records every GEO / Zenodo accession that has been opened during prior construction, scalar calibration, prospective freeze-reveal evaluation, negative-control testing, or Stage-A exclusion for [Cellduo Replay](https://github.com/nminusonee/CellduoReplay).

**Study-provenance burn rule:** Never reuse any `EXTERNAL_PRIOR`, `CALIBRATION_OPENED`, or `DEV_OPENED` accession below as a prospective holdout. Every prospective holdout must be a brand-new, untouched accession pre-registered under [`CANDIDATE.md`](CANDIDATE.md) before downloading expression matrices.

---

## Permanently Burned / Non-Prospective Accessions

| Classification | Accessions (Permanently Burned / Non-Prospective) | Allowed Use |
| :--- | :--- | :--- |
| **`EXTERNAL_PRIOR`** | `GSE160311` (FACS human `CAR/TCR/STAR-T` 0-72h), `GSE129486`, `GSE318807`, `GSE147405`, `GSE314128`, `GSE186650`, Zenodo `23896882` / `7074291` | External direction / prior extraction only |
| **`CALIBRATION_OPENED`** | `GSE284664` (MACS-sorted human `N=4` donors `CAR/TCR/RESET/DARIC/UTD` 18h), `GSE223987` *(invalidated)*, `GSE228094`, `GSE201871` *(anti-PD-1 Jurkat + Raji; fail-closed)*, **`GSE292705`** *(Phase 32: primary human CD8+ TILs, 5 GBM patients, ex vivo ctrl / aPD-1 / galunisertib / combi)*, **`GSE196463`** *(Phase 33: primary human CD3+ T cells + CD19+ ALL chronic Day 0/7/14/21)* | External scalar / hyperparameter calibration only |
| **`DEV_OPENED` (Immune-Target)** | `GSE264477`, `GSE185214`, `GSE255888`, `GSE205864`, `GSE272885`, `GSE255002`, `GSE137824`, `GSE215803`, `GSE154040`, **`GSE215086`** *(T-cell-only baseline)*, **`GSE214992`** *(16 NSCLC lines <-> CD8+ T cells, 0h -> 16h)*, **`GSE254282`** *(Phase 32 revealed: 4 primary AML <-> 2 T-cell donors, Day 0 -> 24h)*, **`GSE324375`** *(Phase 34 revealed: mouse B16.F10 <-> OT-I CD8+ T cells, 0h / 12h / 48h two-sided scRNA-seq)*, **`GSE96578`** *(fail-closed / OOD in-vivo PBMC CD8+ anti-PD-1)*, **`GSE277569`** *(Tier-1 diagnostic: human melanoma PDOTS <-> B7-H3.CAR-T +/- anti-PD-1, 0h -> 24h)*, **`GSE303680`** *(Tier-1 diagnostic: human NSCLC PDTFs +/- anti-PD-1, 48h, BS788 & BS786 CD8+ TILs)*, **`GSE270399`** *(Tier-1 Batch-2 dev-rescored: human CD22.CAR-T +/- MT-SLP-76, 0h -> 5h -> 24h scRNA-seq)*, **`GSE272300`** *(Tier-1 Batch-2 dev-rescored: FACS CD8+/CD4+ CS1-CAR-T +/- MM1S, 24h)*, **`GSE218791`** *(Tier-1 Batch-2 dev-rescored: CD19/CD72/Empty CAR-T +/- SEM B-ALL, 24h)*, **`GSE300381`** *(Tier-1 Batch-2 dev-rescored: CG1.CAR / CG1.ZZ.CAR.LCK + AML, Day 0 -> 1 -> 5)*, **`GSE220729`** *(Tier-1 Batch-2 dev-rescored: OVCAR5 + CD8+ supernatant / IFN-g + TNF-a, 2h/6h/12h/24h)* | Dev-grade sanity checks, diagnostics, and ablations only (never prospective) |
| **`DEV_OPENED` (Non-Immune / Neg-Ctrl)** | `GSE168405`, `GSE359667`, `GSE264276`, `GSE135382`, `GSE200084`, `GSE307755`, `GSE205864:DRG+B16` | Zero-leak negative controls (`< 1e-12`) only |
| **`EXCLUDED` (Missing Baselines / Failed Stage-A)** | `GSE234707` *(RNA pull-down, no monoculture)*, `GSE284083` *(bulk co-culture, no monoculture)*, **`GSE345409`** *(Stage-A excluded: severe mitochondrial degradation / zero-count T-cell markers)*, **`GSE320177`** *(Stage-A excluded: mouse, no 0h baseline, batch-confounded)*, **`GSE180834`** *(Stage-A excluded: mouse CRISPR screen + one-sided tumour RNA-seq only)* | Excluded (cannot support leak-free Stage-A freeze) |

---

## Untouched Pending Candidates

See [`PENDINGTESTS.md`](PENDINGTESTS.md) for the current list of untouched, pre-screened GEO candidates and the rejected-candidates metadata log.
