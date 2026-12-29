# Prospective GEO Calibration & CellGemma (`google/cellgemma-e4b`) — Blind Re-Evaluation & Final Judgement

> **Date:** 2026-12-28  
> **Repo:** `CellduoReplay`  
> **Compute:** Modal GPU (`gpu=["L4", "A10G"]`, `decoders/parse/`, `match_rms=True`)  
> **Honest v0 Framing:** All CellGemma outputs $R_{\text{CG}}(x_i(0))$ are **precomputed from $t=0$ receiver states only**, NOT closed-loop re-conditioned on $x_i(t)$ at each ODE step. Raw GEO matrices (`benchmarks/data/prospective_geo/`) and CellGemma caches (`benchmarks/cellgemma_caches/`) remain gitignored.

---

## Executive Verdict (Blind Re-Judgement)

**0 of 3 candidate studies in `next_calibration_geo.txt` support their stated calibration/prospective targets.**

| Study | Stated Target | Species | Blind Stage-A / Stage-B Judgement | Root Cause |
| :--- | :--- | :---: | :--- | :--- |
| **`GSE96578`** | Primary human CD8+ `checkpoint_scale` validation | Human (`9606`) | **FAIL-CLOSED / OUT-OF-DOMAIN** (Ran on Modal GPU; `checkpoint_scale` degrades monotonically from `0.00`; all 6 modes have `dir_acc = 0.33–0.35 < 0.50`, `sp = -0.16`) | In-vivo **peripheral blood** CD8+ T cells sampled **3–12 weeks** apart (`Cycle1..4` pembrolizumab, Huang et al. *Nature* 2017), shallow depth (`0.63–0.70M` reads/sample, `PDCD1 = 1.6` mean raw counts), no matched tumor RNA-seq. Not an acute (`<= 72h`) tumor-synapse co-culture. |
| **`GSE320177`** | Slow refractory/exhaustion state $u_i(t)$ around `<= 72h` | Mouse (`10090`) | **EXCLUDED AT STAGE-A** | **No `0h` / pre-exhaustion baseline** exists in GEO (only 72h post-GL261-OVA `exhaustion` [`13,948` genes, batch `1_x`] vs `+24h` anti-CD3e `exhaustion_stim` [`35,588` genes, batch `2_x`], `DMSO` vs `ATRA`, no tumor RNA-seq). Also mouse, incompatible with human `cellgemma-e4b` (`decoders/parse/`). |
| **`GSE180834`** | Solid-tumor `two_way` vs `one_way` parity & `Tumor -> T-cell` return leg | Mouse (`10090`) | **EXCLUDED AT STAGE-A** | 18/42 GSMs are Brie/sublibrary CRISPR screens (`OTHER`). The 24 bulk RNA-seq samples are **one-sided KPC tumor only** (`WT/Rnf31-KO/Vps4b-KO/Stat1-KO` ± OT-I T cells, mouse Entrez IDs) with **no T-cell monoculture or co-culture RNA-seq**. Cannot test `two_way` vs `one_way` return-leg parity; incompatible with human `cellgemma-e4b`. |

---

## 1. Burn-Table Verification & Stage-A Audit

None of `GSE96578`, `GSE320177`, or `GSE180834` appeared in the [`BURN_TABLE.md`](../../BURN_TABLE.md) Opened-Study Burn Table prior to this evaluation.

- **`GSE96578` (`28,383 x 15`, 3 melanoma patients `P1–P3`):**
  - Raw counts are non-negative integers (`0..88,072`, `0` NaNs), shallow library sizes (`0.63M–0.70M` reads/sample).
  - Despite GEO sample metadata labeling `cell type: peripheral blood mononuclear cell`, marker counts confirm **pure sorted human CD8+ T cells**: `CD8A=647.2, CD8B=156.4, CD3E=305.5, CD3D=88.9, NKG7=326.1, GZMB=103.5, PRF1=347.8` vs `CD4=0.9, CD14=1.1, MS4A1=2.9, CD19=0.4, NCAM1=8.0`.
  - Simulator synapse gate with physiological tumor probe (`make_tumor_probe` from `calibrate_phase32_gse292705.py`): `g(TC <- probe) = 1.041–1.059` across `P1–P3`; `PDCD1 = 1.297–2.480 log2CPM`. *(Note: `make_tumor_probe` is a synthetic sender probe with uniform `0.1 * rms_ref` floor, not a real non-T-cell profile; real non-T-cell zero-leak remains validated on `GSE214992` at exact `0.0`.)*
- **`GSE320177` (OT-I mouse CD8+ T cells, PMID 42642387):**
  - Pure CD8+ T cells (`CD8A=8064, CD3D=5285, CD3E=4848` vs `CD4=11, CD14=31, MS4A1=2, KRT8=0`), non-negative counts, `0` NaNs.
  - **Fatal Stage-A gaps:** Missing `0h` / pre-exhaustion baseline; `exhaustion` (`13,948` genes, batch `1_x`) and `exhaustion_stim` (`35,588` genes, batch `2_x`) are confounded by batch and annotation depth; mouse (`taxid=10090`).
- **`GSE180834` (KPC mouse pancreatic cancer, PMID 35379808):**
  - Non-negative counts (`27,179 x 24` RNA-seq samples, `0` NaNs), indexed by mouse Entrez Gene IDs (`497097`, ...).
  - **Fatal Stage-A gaps:** Has KPC monoculture baselines (`Ctrl_1..3` vs `Ctrl_OT1_1..3`), so it could only ever serve as a one-sided mouse `T -> Tumor` test (requiring Entrez-to-symbol mapping + external OT-I probe), **not** a two-way `Tumor <-> T-cell` parity test and **not** a human `cellgemma-e4b` evaluation.

---

## 2. Raw CellGemma LFC Scale & Sparsity (`GSE96578` vs. Dev Caches)

Precomputed `gse96578_parse_cache.npz` (`shape=(3, 28105, 59)`, `covered=51/59`, 8 juxtacrine skipped) on Modal A10 GPUs:

| Study | Role | Receivers | `rms` | `p50` | `p90` | `p95` | `p99` | `max_abs` | `frac > 0.05` | `frac > 0.25` |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`GSE96578`** | Prospective (in-vivo PBMC CD8+ anti-PD-1) | 3 | `0.0231` | `0.0` | `0.0298` | `0.0467` | `0.0897` | `1.6791` | `0.0426` | `0.00043` |
| `GSE214992` | Dev (`16` NSCLC ↔ CD8+ T, `16h`) | 17 | `0.0225` | `0.0` | `0.0224` | `0.0399` | `0.0827` | `1.9637` | `0.0326` | `0.00052` |
| `GSE254282` | Dev (`4` primary AML ↔ `2` T donors, `24h`) | 6 | `0.0240` | `0.0` | `0.0246` | `0.0419` | `0.0841` | `1.9716` | `0.0351` | `0.00053` |

Raw `decoders/parse/` LFC outputs are identically sparse across all three human studies (`p50 = 0.0`, `rms ~ 0.023–0.024`, `< 0.06%` above `0.25`). Raw `response_threshold = 0.25` is unusable without `match_rms=True`.

---

## 3. `GSE96578` `checkpoint_scale` Sweep & 6-Mode CellGemma Ablation (`arm=p32`, `match_rms=True`)

Evaluated with `benchmarks/eval_cellgemma_gse96578.py` using the physiological tumor sender probe (`make_tumor_probe` from `calibrate_phase32_gse292705.py`) and `estimate_feedback_lipschitz`:

### A. `checkpoint_scale` Sweep (`rescue = pred(aPD1) - pred(ctrl)` vs. `obs Post - Pre` on 12-gene `TCELL_EFFECTOR_GENES`)

| `checkpoint_scale` | `mean max|pred_d|` | `C1 eff_MAE` | `C1 full_ratio` | `Post eff_MAE` | `Post full_ratio` |
| :---: | :---: | :---: | :---: | :---: | :---: |
| **`0.00`** | `0.0000` | **`0.5749`** | `1.0000` | **`0.3842`** | `1.0000` |
| `0.02` | `0.0879` | `0.5878` | `1.0001` | `0.3970` | `1.0001` |
| `0.04` | `0.1725` | `0.6002` | `1.0001` | `0.4092` | `1.0001` |
| `0.06` | `0.2539` | `0.6121` | `1.0002` | `0.4217` | `1.0002` |
| `0.10` | `0.4079` | `0.6372` | `1.0004` | `0.4475` | `1.0003` |
| `0.20` | `0.7483` | `0.7048` | `1.0007` | `0.5153` | `1.0006` |

**Result:** Strictly monotonic degradation as `checkpoint_scale` increases (`0.5749 -> 0.7048` on `C1`; `0.3842 -> 0.5153` on `Post`). **Fails closed to `0.00`.**

### B. 6-Mode CellGemma Ablation on `GSE96578`

| Mode | `Act C1 P@20` | `Act C1 dir` | `Act C1 sp` | `Act Post P@20` | `Act Post dir` | `Rescue C1 P@20` | `Rescue C1 dir` | `L_fb` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `cytosig_only` | `0.2167` | `0.333` | `-0.1638` | `0.0833` | `0.350` | `0.2500` | `0.350` | `0.63` |
| `tcell_only_half` | `0.2500` | `0.350` | `-0.1633` | `0.1000` | `0.350` | `0.2500` | `0.350` | `0.37` |
| `tcell_only_full` | `0.2500` | `0.350` | `-0.1588` | `0.1000` | `0.350` | `0.2500` | `0.350` | `0.73` |
| `tumor_only_full` | `0.2167` | `0.333` | `-0.1638` | `0.0833` | `0.350` | `0.2500` | `0.350` | `0.63` |
| `both_half` | `0.2500` | `0.350` | `-0.1633` | `0.1000` | `0.350` | `0.2500` | `0.350` | `0.37` |
| `both_full` | `0.2500` | `0.350` | `-0.1588` | `0.1000` | `0.350` | `0.2500` | `0.350` | `0.73` |

*(Note: `tumor_only_full` ties `cytosig_only` and `both_*` tie `tcell_only_*` because only T-cell outcomes exist and receiver 0 is a synthetic tumor probe. All modes remain locally contractive with `L_fb = 0.37–0.73 < 1.0`.)*

### C. Dev Comparison (`GSE214992` & `GSE254282`, `arm=p32`, `match_rms=True`)

- **`GSE214992` (16 NSCLC ↔ CD8+ T, `16h`):** `cytosig_only` (`Tu 2w P@20 = 0.9000`, `Tc 2w P@20 = 0.8281`, `rho(eff12) = +0.2029`) vs `tcell_only_half` (`Tu 0.9000`, `Tc 0.8281`, `rho(eff12) = +0.3206`, `leak = 0.0`) vs `tumor_only_full`/`both_full` (collapses `Tu P@20` to `0.4500`).
- **`GSE254282` (4 primary AML ↔ 2 T donors, `24h`):** `cytosig_only` (`AML 2w P@20 = 0.6875`, `Tc 0.6750`, `L_fb = 9.21`) vs `both_half` (`AML 2w P@20 = 0.7250`, `dir = 0.856`, `Tc 0.6625`, `L_fb = 4.90`) vs `tumor_only_full`/`both_full` (`AML 2w P@20 = 0.5375`).

---

## 4. Final Takeaways & Recommendations

1. **Do NOT use any of these 3 GEO studies to recalibrate `CellduoReplay v1.0.1`:**
   - `GSE96578` fails closed (`chk = 0.00`, `dir_acc = 0.33–0.35`, `sp = -0.16`) because bulk peripheral blood CD8+ T cells sampled 3–12 weeks apart in vivo are dominated by systemic/homeostatic blood drift rather than an acute `<= 72h` tumor-synapse PD-1 rescue burst. It neither validates nor refutes `checkpoint_scale = 0.06` (which was calibrated on ex-vivo GBM CD8+ TILs in `GSE292705`).
   - `GSE320177` lacks a `0h` baseline and is batch-confounded mouse RNA-seq.
   - `GSE180834` is one-sided mouse KPC tumor RNA-seq + CRISPR screens with no T-cell RNA-seq.
2. **CellGemma (`decoders/parse/`) findings confirmed:**
   - Raw LFC sparsity (`rms ~ 0.023`, `p50 = 0.0`, `frac > 0.25 < 0.06%`) is invariant across all 3 human cohorts; `match_rms=True` is mandatory.
   - On `GSE96578`, `tcell_only_half` slightly improves `L_fb` (`0.63 -> 0.37`) and `Act C1 P@20` (`0.2167 -> 0.2500`), but because the study itself is out-of-domain (`dir_acc = 0.35`, `sp = -0.16`), this is **not** a meaningful prospective win.
3. **Strict selection criteria for the next prospective GEO pool:**
   - **Human (`taxid=9606`)**, **acute `<= 72h` in vitro / ex vivo co-culture** (or TIL explant for anti-PD-1), **sorted/demultiplexed `0h` + post-co-culture baselines on BOTH tumor and CD8+ T-cell sides**, and **no bulk peripheral blood multi-week timecourses**.
