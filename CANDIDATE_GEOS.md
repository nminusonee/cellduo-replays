# Candidate GEO Datasets for Prospective Freeze → Reveal

> Handover list for the next session. **Do not open endpoint expression values before committing SHA-256-locked Stage-A predictions.**

## Selection Criteria (for true two-way tests)
1. **Species:** *Homo sapiens* or *Mus musculus* (matching `cellduoreplay_v1_human.npz` / `cellduoreplay_v1_mouse.npz`).
2. **Design:** Tumor/target + T-cell (or immune) co-culture, acute horizon (`6h–72h`).
3. **Baselines required:** Pre-co-culture (`0h` or monoculture) RNA-seq for **both** populations (tumor alone **and** T-cell alone).
4. **Endpoints:** Post-co-culture RNA-seq for **both** populations (sorted/separated preferred; time-matched unmixed control ideal).
5. **Untouched:** Verify not already listed in `CellduoReplay/benchmarks/study_registry.json`.

---

## Already Tested (archived in this repo)

| Study | Design | Status | Key Outcome |
| :--- | :--- | :---: | :--- |
| **`GSE215086`** | Human CAR-T + tumor 24h co-culture (T-cell baseline only) | Revealed (`phase29_gse215086`) | `P@20 = 0.85 (32.43×)`, `dir_acc = 0.95`, `PROGENy ρ = +0.4286` (one-way only) |
| **`GSE214992`** | Human 16 NSCLC lines ↔ CD8+ T-cell 16h co-culture (both baselines + both endpoints) | Revealed (`phase30_gse214992`) | Tumor vs `0h`: `P@20 = 0.88`, `dir = 0.98`, `ρ = +0.34`; T-cell vs `0h`: `P@20 = 0.83`, `dir = 0.94`, `ρ = +0.60`; T-cell vs unmixed `16h`: `ρ = -0.18` |

---

## Disqualified During Metadata Screening

| Study | Reason Disqualified |
| :--- | :--- |
| **`GSE234706`** (SuperSeries `GSE234708`) | All 8 samples are sorted *post-killing* (`DMSO`/`BTYNB` `ES2` and `Tcells`). No `0h` or monoculture baselines. |
| **`GSE234707`** (sister of `GSE234706`) | `ES-2` RNA pull-down (`input`, `MS2 control`, `PD-L1 3'UTR`), not monoculture RNA-seq. |
| **`GSE284083`** (sister of `GSE234706`) | Bulk `ES-2 + PBMCs` co-culture (`DMSO`, `CUB`, `BTYNB`), no monoculture baselines. |

---

## Priority Candidates to Screen Next (Metadata Only First)

| Study | Samples | Title / Focus | What to Check Before Running Stage-A |
| :--- | :---: | :--- | :--- |
| **`GSE261554`** | 180 | *Targeting Vdac2 overcomes immunotherapy resistance by inducing tumor cell death and inflammation* | Check sub-series / GSM titles for sorted tumor + T-cell arms with `0h`/monoculture baselines and acute (`<=72h`) timepoints. |
| **`GSE266677`** | 60 | *Basophils suppress Tregs to inhibit early tumor metastasis* | Non-canonical immune–immune / tumor axis; verify monoculture baselines for both populations. |
| **`GSE278522`** | 15 | *Bulk RNA sequencing of human basophils and Tregs following ex vivo culture and co-culture with or without loratadine* | Has explicit ex vivo culture + co-culture ± drug (`loratadine`); check if both cell types have monoculture baselines (good out-of-scope / drug-perturbation probe). |
| **`GSE313826`** | 37 | *CAFs promote EMT and classical-to-basal change in pancreatic cancer cells (IL-8 loss)* | Tumor ↔ fibroblast crosstalk (outside v1 T-cell scope — useful as a negative/domain-boundary test). |
| **`GSE296967`** | 30 | *CD105+ fibroblasts support an immunosuppressive niche in breast cancer initiation* | Tumor/stroma crosstalk; check monoculture vs co-culture sorting. |
| **`GSE100828`** | 4 | *Mechanisms of Cancer Resistance to Immunogenic Cytotoxicity* | Very small (`n=4`); verify whether paired pre/post tumor samples exist. |

### Previously Used in `CellduoReplay` Calibration / Validation (DO NOT treat as untouched)
- `GSE284664` (used in Phase 26/27/28 calibration)
- `GSE255002` (burned in Phase 27)
- `GSE160311` (used in Phase 25–28 synapse prior)
- `GSE272885`, `GSE205864`, `GSE137824`, `GSE215803`, `GSE154040` (all burned in Phases 26–28)

---

## Handover Protocol
1. Fetch GSM titles and supplementary file names **only** (never download/print endpoint expression values yet).
2. Confirm both populations have `0h` / monoculture baselines and acute (`<= 72h`) endpoints.
3. Run Stage-A on Modal (`serialized=True`, `python_version="3.13"`), save predictions NPZ + SHA-256 manifest, and **commit before opening endpoints**.
4. Run Stage-B reveal comparing `two_way`, `one_way`, `partner_swap`, and 5-seed `sender_perm` (plus time-matched unmixed controls when available).
5. Archive results under `experiments/phase<N>_<gse>/`, update `INDEX.json` and `README.md`, and log limitations in `CellduoReplay/USEFULFINDS.md`.
