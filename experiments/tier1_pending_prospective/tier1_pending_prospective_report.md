# Tier-1 Pending GEO Diagnostics (`PENDINGTESTS.md`) — Code-Isolated Stage-A/B & CellGemma (`google/cellgemma-e4b`)

> **Date:** 2026-12-29  
> **Repo:** `CellduoReplay` (`v1.0.1` / `cellduoreplay_v2_human.npz` vs `v1_baseline`)  
> **Compute:** Modal (Stage-A/B CPU + `gpu=["L4", "A10G"]` for `google/cellgemma-e4b`, `decoders/parse/`, `match_rms=True`)  
> **Provenance Caveat (Deep-Check Downgrade):** Stage-A downloaded and read **only** `0h`/control GSMs and froze SHA-256-verified `.npz` predictions before Stage-B ran, **but Stage-A manifests were not committed to git prior to Stage-B reveal** (and omitted `git_commit`/`code_sha256` at runtime). Consequently, these results are classified as **code-isolated Stage-A/B diagnostics** rather than strict git-locked prospective holdouts.  
> **Honest v0 Framing:** All CellGemma outputs $R_{\text{CG}}(x_i(0))$ are **precomputed from $t=0$ / control receiver states only**, NOT closed-loop re-conditioned on $x_i(t)$ at each ODE step. Raw GEO matrices and CellGemma caches remain gitignored.

---

## Executive Verdict

| Study | Target | Stage-A QC | Stage-B Verdict | Key Metrics & Caveats |
| :--- | :--- | :---: | :---: | :--- |
| **`GSE277569`** (`n=1` pair) | Solid-tumor two-way PDOTS ↔ B7-H3.CAR-T (`24h`) **AND** acute `+pembrolizumab` `checkpoint_scale` | **PASS** (`5,188` mel, `7,280` CD8+ CAR-T; `0.0` leak; `all_contractive=True`) | **MIXED-PASS (Acute CAR-T & `chk` Direction PASS; Melanoma `perm >= 2w` & `n=1`)** | **`v2_full` CD8+ CAR-T `P@20 = 0.950`** (`v1 0.900`, `perm 0.400`, `dir=0.950`); **Melanoma `co-mono` `P@20 = 0.450`** (`v1 0.350`, ties `perm=0.450`); **Melanoma `co-0h` `2w=0.650 < perm=0.700` & `1w=0.700`**; **`+pembro` `eff_MAE 0.1257 → 0.1214 [0.06] → 0.1140 [0.20]`** (`dir=0.750`, `sp=+0.254`, `full_ratio=0.99974`, **`P@20=0.000`**; no interior optimum in `[0, 0.20]`) |
| **`GSE303680`** (`n=2` pts) | Independent NSCLC CD8+ TIL `checkpoint_scale` (`48h`, `BS788` & `BS786` PDTFs) | **PASS** (`418` & `1,091` pure CD8+ TILs; `PDCD1=3.59/4.55`; `contractive=True`) | **AGGREGATE FAIL** | **All aggregate metrics worsen for `chk > 0`:** `mean eff_MAE 0.4442 → 0.4523 [0.06] → 0.5208 [0.20]`, `mean P@20=0.050`, `mean dir_acc=0.375`, `mean sp=-0.0691`, `full_ratio > 1.0` for both patients (`1.00051`, `1.00142`). Post-hoc `n=1` split: `BS788` `eff_MAE` dips at `chk=0.10` (`0.7608 → 0.7317`) but has `dir_acc=0.400, P@20=0.050, sp=+0.0012`; `BS786` (`ENTPD1=4.43`) `eff_MAE` increases `+29%` (`0.1276` at `chk=0.0` → `0.1646` at `chk=0.06`) |
| **`GSE345409`** | HNSCC CD39-stratified CD8+ TILs ± anti-PD-1 (`72h`, bulk RSEM) | **EXCLUDED AT STAGE-A** | **NOT OPENED** | Verified in raw RSEM files: severe library degradation / mitochondrial dominance (`CD39_med` has `450/26,489` non-zero genes, `ACTB=1`, top 5 all mitochondrial `ATP6/CYTB/ND4L/ND2/ATP8`; `CD3D/CD3E/PDCD1/IFNG/GZMB = 0.0`; `gate_tc_from_probe = 0.0`) |

---

## 1. Stage-A Audit & SHA-256 Locks

- **`GSE277569`** (`gse277569_stage_a_preds.npz`, SHA-256 `00dabacb68b279472f9e3566590013b6cc457043b19bb519fb812e33eba4c513`):
  - `GSM8524653` (PDOTS `0h`): `20,091` HGNC genes, `13,083` cells, integer UMI (`1..2509`), `0` NaNs; `5,188` pure melanoma (`MLANA=9.75, PMEL=10.91, MITF=8.68, CD276=5.18, CD274=2.24, TGFB1=3.85, CD3D=0, PTPRC=0`, trace `CD8A=0.272`); `2,203` (`16.84%`) endogenous `CD3+` TILs excluded at `0h`.
  - `GSM8524655` (CAR-T `0h`): `20,091` HGNC genes, `9,592` cells, integer UMI (`1..2038`), `0` NaNs; `7,280` pure `CD8+` CAR-T (`CD3D=9.81, CD8A=8.17, PDCD1=0.56, IFNG=3.51, GZMB=7.26, CD4=0, MLANA=0`).
  - **Safety:** `g(TC <- MEL) = 1.0595`, `g(MEL <- TC) = 0.0`, **`mel_non_tcell_leak = 0.0`**, `all_contractive = True` (`v1 max_rho_off = 0.0210`, `v2 max_rho_off = 0.0168`).
- **`GSE303680`** (`gse303680_stage_a_preds.npz`, SHA-256 `c5bbd42b30f24876aa0f14d4737134bfc3a5f99fbee76c99a175036f6f64c454`):
  - `BS788` (`GSM9134025`, Isotype): `36,601` GEX genes, `418` pure `CD8+` TILs (`PDCD1=3.593, ENTPD1=2.918, IFNG=3.136`, `CD4/CD14/MS4A1/EPCAM = 0.0`), `g(TC <- probe) = 1.0818`, `max_rho_off = 0.0589`.
  - `BS786` (`GSM9134032`, Isotype): `36,601` GEX genes, `1,091` pure `CD8+` TILs (`PDCD1=4.547, ENTPD1=4.429, IFNG=4.536`, `CD4/CD14/MS4A1/EPCAM = 0.0`), `g(TC <- probe) = 1.0833`, `max_rho_off = 0.0534`.
  - **Probe & Baseline Caveats:** Stage-A initialized `x(0)` from the `48h` Isotype endpoint and integrated forward; the inherited `make_tumor_probe` (`0.1 * rms_ref` uniform floor) leaked `g(probe <- TC) = 0.713 / 0.684` (verified by direct ablation to shift `max|rescue|` by `0.00032` / `0.13%` and `2.4%` relative L2; TCR subunits are now explicitly zeroed in the hardened scripts).
- **`GSE345409`** (`gse345409_stage_a_preds.npz`, SHA-256 `32b7d0f86d62646d28f43c73734084f2832787798a976afc1ae175ac9ed663b4`, Stage-A excluded — outcomes untouched):
  - Raw RSEM audit confirmed catastrophic library degradation: `CD39_med` (`450` non-zero genes, `ACTB=1.0`, `B2M=0.0`), `CD39_neg` (`CD3D=2.0, CD3E=5.0`), `CD39_high` (`CD3D=0, CD3E=0`, `MS4A1=6, CD19=13`); top 5 expressed genes in all 3 strata are mitochondrial (`ATP6, COX1, COX3, CYTB, ND2, ND4, ND4L, ATP8`).

---

## 2. `GSE277569` Stage-B Reveal (`n=1` Pair, `24h` Co-Culture + Anti-PD-1)

**Experimental Confounders:** (1) `mono_24h` retains `n_cd8 = 188` endogenous PDOTS `CD8+` TILs under `cd8_mask`, so `co_24h` (`n_cd8=4,971`) and `apd1_24h` (`n_cd8=5,077`) pool exogenous B7-H3.CAR-T with endogenous TILs (unlike pure `0h` CAR-T); (2) surviving melanoma cells drop `10.7x` (`4,780` in `mono_24h` → `448` in `co_24h`, `516` in `apd1_24h`), violating constant `1:1` stoichiometry.

### A. CellduoReplay `v1_baseline` vs `v2_full` (`k=4`, `24h`; `k=8` matches to 5 decimals)

| Arm | Target & Contrast | `2w P@20` | `1w P@20` | `perm P@20` | `dir_acc` | `spearman_nz` | `full_mae_ratio` |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `v1_baseline` | Melanoma (`co - 0h`) | `0.650` | `0.650` | `0.600` | `0.900` | `+0.0449` | `0.98812` |
| `v2_full` | Melanoma (`co - 0h`) | `0.650` | **`0.700`** | **`0.700`** *(beats `2w`)* | `0.900` | `+0.0466` | `0.98761` |
| `v1_baseline` | Melanoma (`co - mono24h`) | `0.350` | `0.350` | `0.300` | `0.650` | `+0.1277` | `0.96997` |
| `v2_full` | Melanoma (`co - mono24h`) | `0.450` | `0.450` | `0.450` *(ties `2w`)* | `0.650` | `+0.1287` | `0.96958` |
| `v1_baseline` | CD8+ CAR-T (`co - 0h`) | `0.900` | `0.900` | `0.350` | `0.950` | `+0.1451` | `0.98011` |
| **`v2_full`** | CD8+ CAR-T (`co - 0h`) | **`0.950`** | `0.950` | `0.400` | **`0.950`** | `+0.1456` | `0.98094` |

*(On CD8+ CAR-T, `||tc_2w - tc_1w||_2 = 0.0414` = `0.22%` of `pred_l2`; `GSE277569` does **not** demonstrate two-way superiority over one-way/permuted controls on Melanoma.)*

### B. `GSE277569` `checkpoint_scale` Sweep (`24h +pembro - co-culture`, Real Two-Sided PDOTS + CAR-T)

| `checkpoint_scale` | `max|pred_d|` | `eff_MAE` (12-gene) | `full_ratio` | `P@20` | `dir_acc` | `spearman_nz` |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.00` | `0.0000` | `0.1257` | `1.00000` | `0.000` | `0.000` | `+0.0000` |
| `0.02` | `0.0212` | `0.1238` | `0.99990` | `0.000` | `0.750` | `+0.2540` |
| `0.04` | `0.0420` | `0.1226` | `0.99982` | `0.000` | `0.750` | `+0.2540` |
| **`0.06` (`v1.0.1`)** | `0.0626` | `0.1214` | `0.99974` | `0.000` | `0.750` | `+0.2538` |
| `0.10` | `0.1027` | `0.1191` | `0.99960` | `0.000` | `0.750` | `+0.2538` |
| `0.20` | `0.1978` | `0.1140` | `0.99949` | `0.000` | `0.750` | `+0.2535` |

*(Note: `P@20 = 0.000` across all `chk` because only ~14/20,062 genes have `|obs| >= 1.0` on top of strong CAR-T activation, and `eff_MAE` decreases monotonically through `0.20` with no interior minimum in `[0, 0.20]`.)*

### C. `GSE277569` 6-Mode CellGemma Ablation (`v2_full`, `match_rms=True`)

Raw LFC stats (`gse277569_parse_cache.npz`, `shape=(2, 20062, 59)`, `51/59` covered): `rms=0.0315`, `p50=0.0037`, `p99=0.1107`, `frac>0.25=0.00120`.

| Mode | `MEL(0h) 2w (1w)` | `MEL(0h) dir` | `MEL(mono) 2w` | `TC(0h) 2w` | `TC(0h) dir` | `Rescue P@20 (dir)` | `L_fb` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `cytosig_only` | `0.650 (0.700)` | `0.900` | `0.450` | `0.950` | `0.950` | `0.000 (0.750)` | `8.96` |
| **`tcell_only_half`** | **`0.650 (0.700)`** | **`0.900`** | **`0.450`** | **`0.950`** | **`0.950`** | `0.000 (0.750)` | **`5.35`** |
| `tcell_only_full` | `0.650 (0.700)` | `0.900` | `0.450` | `0.950` | `0.950` | `0.000 (0.750)` | `12.11` |
| `tumor_only_full` | `0.250 (0.250)` | `0.700` | `0.150` | `0.950` | `0.950` | `0.000 (0.750)` | `9.38` |
| `both_half` | `0.550 (0.550)` | `0.950` | `0.350` | `0.950` | `0.950` | `0.000 (0.750)` | `5.67` |
| `both_full` | `0.250 (0.250)` | `0.700` | `0.150` | `0.950` | `0.950` | `0.000 (0.750)` | `12.46` |

---

## 3. `GSE303680` Stage-B Reveal (`n=2` Patients, NSCLC PDTFs `48h` `Pembro - Isotype`)

### A. `checkpoint_scale` Sweep (`48h` native horizon)

| `checkpoint_scale` | `mean max|d|` | `Mean eff_MAE` | `BS788 eff_MAE` | `BS786 eff_MAE` | `Mean full_ratio` | `Mean P@20` | `Mean dir_acc` | `Mean sp` |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`0.00`** | `0.0000` | **`0.4442`** | `0.7608` | **`0.1276`** | **`1.00000`** | `0.000` | `0.000` | `+0.0000` |
| `0.02` | `0.0875` | `0.4457` | `0.7536` | `0.1378` | `1.00031` | `0.050` | `0.375` | `-0.0682` |
| `0.04` | `0.1716` | `0.4488` | `0.7467` | `0.1510` | `1.00063` | `0.050` | `0.375` | `-0.0688` |
| `0.06` (`v1.0.1`) | `0.2525` | `0.4523` | `0.7400` | `0.1646` | `1.00097` | `0.050` | `0.375` | `-0.0691` |
| `0.10` | `0.4056` | `0.4674` | `0.7317` | `0.2031` | `1.00172` | `0.050` | `0.375` | `-0.0692` |
| `0.20` | `0.7438` | `0.5208` | `0.7491` | `0.2925` | `1.00384` | `0.050` | `0.375` | `-0.0713` |

*(Per-patient at `chk=0.06`: `BS788` `dir_acc=0.400, P@20=0.050, sp=+0.0012, full_ratio=1.00051`; `BS786` `dir_acc=0.350, P@20=0.050, sp=-0.1394, full_ratio=1.00142`. Aggregate fails closed to `0.00`.)*

### B. `GSE303680` TIL-Only CellGemma Ablation (`48h` Rescue, `v2_full`, `match_rms=True`)

Raw LFC stats (`gse303680_parse_cache.npz`, `shape=(2, 36591, 59)`, `51/59` covered): `rms=0.0228`, `p50=0.0000`, `p99=0.0840`, `frac>0.25=0.00062`.
*(Because `GSE303680` is TIL-only with a synthetic tumor probe, only the 3 T-cell-side modes are distinct; `tumor_only_full`, `both_half`, and `both_full` duplicate `cytosig_only`, `tcell_only_half`, and `tcell_only_full`. The earlier `Act` column was removed because `y_b - y_cb` vs `Pembro - Isotype` is an invalid contrast.)*

| Mode | `Rescue P@20` | `Rescue dir` | `Rescue sp` | `Rescue eff_MAE` | `L_fb` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `cytosig_only` | `0.050` | `0.375` | `-0.0691` | `0.4523` | `110.21` |
| **`tcell_only_half`** | `0.050` | `0.375` | **`-0.0363`** | `0.4523` | **`109.14`** |
| `tcell_only_full` | `0.050` | `0.375` | `-0.0144` | `0.4523` | `181.60` |

---

## 4. Key Takeaways

1. **`GSE277569` (`n=1`) supports acute CAR-T activation (`0.950`) and `+pembro` rescue direction (`dir=0.750, sp=+0.254`), but NOT two-way Melanoma lift:** Melanoma `perm` (`0.700`) and `1w` (`0.700`) beat `2w` (`0.650`), `tc_rescue P@20 = 0.000`, and endogenous TILs + `10.7x` target depletion confound the `24h` co-culture arm.
2. **`GSE303680` (`n=2`) fails closed in aggregate (`chk=0.00` optimal):** Both patients have `dir_acc < 0.50` (`0.400`, `0.350`) and `full_ratio > 1.0`; `BS786`'s high `ENTPD1=4.43` terminal exhaustion illustrates why un-gated PD-1 rescue degrades non-responders (`+29%` `eff_MAE` at `chk=0.06`).
3. **CellGemma (`decoders/parse/`) behavior is consistent across all tested human cohorts:** Raw LFC sparsity (`rms ~ 0.023–0.032`, `frac > 0.25 <= 0.12%`) requires `match_rms=True`; solid-tumor OOD collapse replicates on melanoma (`0.650 → 0.250`); `tcell_only_half` (`0.0, 0.5`) remains the safest blend (`L_fb 8.96 → 5.35` on `GSE277569`).
4. **Protocol lesson:** Always commit Stage-A manifests (with `git_commit` + `code_sha256`) *before* opening Stage-B endpoints on any future Tier-2 holdout (`GSE172325`, `GSE282046`).
