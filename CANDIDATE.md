# GEO Candidate Screening Protocol (`CANDIDATE.md`)

Use this protocol whenever sourcing, triaging, or pre-registering new GEO (`GSE*`) datasets for [Cellduo Replay](https://github.com/nminusonee/CellduoReplay) calibration or prospective Stage-A / Stage-B validation.

## Mandatory 4 Hard Gates (Run Before Any Download or GPU Job)

Every candidate accession must pass **all 4 gates** below and must **not** appear in [`BURN_TABLE.md`](BURN_TABLE.md). If any gate fails, reject immediately and move on rather than forcing a fit or substituting synthetic baselines.

1. **Human (`taxid=9606`)**
   - Required for human-only downstream evaluators such as `google/cellgemma-e4b` (`decoders/parse/`).
   - Check `!Series_sample_taxid = 9606` and verify row identifiers map cleanly to HGNC gene symbols (reject mouse `10090` and unmapped Entrez-only tables for human benchmarks).

2. **Acute `<= 72h` In Vitro / Ex Vivo Co-Culture (or TIL Explant for Anti-PD-1)**
   - Must represent an acute (`<= 72h`) tumour-immune interaction or ex-vivo TIL checkpoint-blockade assay.
   - **Reject** multi-week in-vivo peripheral blood draws (for example, `Cycle1..Cycle4` PBMC timecourses dominated by systemic blood drift).

3. **`0h` / Monoculture Baseline on Both Sides (Tumour + CD8+ T Cells)**
   - Both tumour/target cells and CD8+ T cells must have `0h` or monoculture baseline RNA-seq in the same study/batch.
   - Populations must be **sorted** (FACS/MACS) or **HTO/scRNA-seq demultiplexed** (not bulk unmixed mixtures).
   - Verify purity at Stage-A with lineage markers (for example, `CD8A/CD3D/CD3E` high and `CD4/CD14/MS4A1/CD19` low for CD8+ T cells; `g_eff(non_T_cell) < 1e-3`).

4. **Not a CRISPR Screen (`library_strategy: RNA-Seq` Only)**
   - Reject datasets whose primary assay is sgRNA / CRISPR screening (`!Series_type = Other`, `!Sample_library_strategy = OTHER`).
   - Accept only genuine transcriptome profiling (`Expression profiling by high throughput sequencing` / `RNA-Seq`).

---

## Screening Workflow

1. **Burn-Table Check:**
   - Search [`BURN_TABLE.md`](BURN_TABLE.md) for the `GSE*` accession. If it appears under `EXTERNAL_PRIOR`, `CALIBRATION_OPENED`, `DEV_OPENED`, or `EXCLUDED`, skip it.

2. **Fast GEO Metadata Fetch (No Matrix Download Yet):**
   ```python
   import urllib.request

   def check_geo(gse: str):
       for targ, view in (("self", "brief"), ("gsm", "brief")):
           url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ={targ}&view={view}&form=text"
           txt = urllib.request.urlopen(url, timeout=30).read().decode("utf-8", errors="replace")
           print(f"=== {gse} ({targ}) ===")
           for line in txt.splitlines():
               if line.startswith(("!Series_title", "!Series_overall_design", "!Series_type",
                                   "!Series_sample_taxid", "!Series_supplementary_file",
                                   "^SAMPLE", "!Sample_title", "!Sample_library_strategy",
                                   "!Sample_characteristics_ch1")):
                   print(line[:200])
   ```
   - Verify **Gates 1-4** from the printed metadata before downloading any supplementary file.

3. **Stage-A Matrix Sanity Check (Only After Gates 1-4 Pass):**
   - Download supplementary count matrices into a gitignored folder (`benchmarks/data/...`).
   - Confirm units and signs (non-negative raw counts, `0` NaNs, no batch or annotation mismatch between timepoints).
   - Confirm marker-gene purity directly (GEO metadata occasionally mislabels sorted CD8+ T cells as `PBMC`).
   - Confirm `0h` / monoculture baselines exist on both sides and match post-co-culture genes and normalisation.

4. **Verdict Table Template:**
   | Study | Burn Table | Gate 1: Human (`9606`) | Gate 2: Acute `<=72h` | Gate 3: Both-Side `0h` Baseline | Gate 4: `RNA-Seq` Only | Verdict |
   | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
   | `GSExxxxxx` | PASS/FAIL | PASS/FAIL | PASS/FAIL | PASS/FAIL | PASS/FAIL | ACCEPT / REJECT (reason) |
