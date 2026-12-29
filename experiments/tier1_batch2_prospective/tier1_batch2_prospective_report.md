# Tier-1 Batch-2 Prospective GEO Validation (`PENDINGTESTS.md`) — Git-Locked Stage-A/B on Modal

> **Date:** 2026-12-29  
> **Repo:** `CellduoReplay` (`v1.0.1` / `cellduoreplay_v2_human.npz` vs `v1_baseline`)  
> **Modal Workspace:** `ananimm052` (5 parallel containers for Stage-A freeze & Stage-B reveal)  
> **Git-Locked Stage-A Commit (BEFORE Stage-B Reveal):** `ca5ab47`  
> **Burn Status:** All 5 accessions (`GSE270399`, `GSE272300`, `GSE218791`, `GSE300381`, `GSE220729`) are permanently burned in `CellduoReplay/AGENTS.md`.

---

## Executive Summary

| Study | Assay & Design | Stage-A QC | Stage-B Verdict | Key Metrics (`v2_full` vs `v1_baseline`) |
| :--- | :--- | :---: | :---: | :--- |
| **`GSE270399`** | Human CD22.CAR-T ± MT-SLP-76 (`0h -> 5h -> 24h`, 10x 5' scRNA-seq, `n=6` GSMs) | **PASS** (`33,514` genes; `1,961`/`3,255` CD8+; `0` NaNs; `g_probe=0.0`; `max_rho=0.0078`) | **PASS (Ultra-Acute 5h & 24h)** | **5h CD8:** `v2 P@20=0.800` (`v1 0.775`, `swap 0.275`), `dir=0.900`, `sp=+0.1891`, `ratio=0.98991`, `t500_d=-0.0977`; **24h CD8:** `v2 P@20=0.575`, `dir=0.775`, `ratio=0.98498`, `eff12_MAE 2.170 -> 1.294 (-40.4%)` |
| **`GSE272300`** | Human FACS-sorted CD8+ & CD4+ CS1-CAR-T ± MM1S (`24h`, bulk RNA-seq, `n=4` pairs) | **PASS** (`25,168` genes; `100%` mapped; `0` NaNs; `g_probe=0.0`; `max_rho=0.0075`) | **PASS (CD8+ & CD4+ 24h)** | **CD8+:** `v2 P@20=0.600`, `dir=0.750`, `ratio=0.98090`, `t500_d=-0.2218`, `eff12_MAE 2.867 -> 1.901 (-33.7%)`; **CD4+:** `v2 P@20=0.725`, `dir=0.875`, `ratio=0.98034`, `t500_d=-0.2106`, `eff12_MAE 3.252 -> 2.291 (-29.6%)` |
| **`GSE218791`** | Human CD19 / CD72 / Empty CAR-T ± SEM B-ALL (`24h`, bulk RSEM, `n=9` pairs) | **PASS** (`43,662` genes; `99.1%` mapped; `0` NaNs; `g_probe=0.0`; `max_rho=0.0030`) | **PASS (Cognate + Q3b Specificity)** | **CD19:** `v2 P@20=0.600`, `dir=0.883`, `ratio=0.98415`, `eff12_MAE 1.443 < v1 1.559`; **Empty:** quiet (`pred=-0.03, obs=-0.17`, `ratio=1.00378`); **Q3b `CD19-Empty`:** `P@20_ddx=0.650, dir=0.900, eff12_ddx_MAE=1.244 < v1 1.356 < null 1.482`; **Q3b `CD72-Empty`:** `v2 P@20_ddx=0.450 > v1 0.400`, `eff12_ddx_MAE=1.350 < v1 1.478` |
| **`GSE300381`** | Human CG1.CAR & CG1.ZZ.CAR.LCK + AML (`Day 0 -> Day 1 [24h] & Day 5 [120h]`, `n=8` pairs) | **PASS** (`42,938` genes; `97.5–99.6%` mapped; `0` NaNs; `g_probe=0.0`; `max_rho=0.0042`) | **PASS (24h Acute + Day-5 `v2` Refractory Win)** | **Day 1 (24h):** `v2 P@20=0.556`, `dir=0.806`, `ratio=0.99839`, `t500_d=-0.2022`, `eff12_MAE 1.671 -> 1.164 (-30.3%)` (`pred=+1.28 vs obs=+1.25`); **Day 5 (120h):** `v1` violates safety (`ratio=1.03005 > 1.02`, `eff12_MAE=2.008`), whereas **`v2_full` restores `ratio=1.01922 <= 1.02` and cuts `eff12_MAE` by `-23.2%` (`1.542`)** |
| **`GSE220729`** | Human OVCAR5 + CD8+ SN / IFN-γ + TNF-α (`2h/6h/12h/24h`, bulk Salmon, `n=4` timepoints) | **PASS** (`26,224` genes; `99.5%` mapped; **`ovcar5_non_tcell_leak=0.0`**; `max_rho=0.0`) | **PROSPECTIVE CONFIG BUG (`cognate=0`) / DEV-DIAG STRONG PASS** | Frozen Stage-A passed `cognate=0.0`, which zeroed soluble paracrine signaling (`max_pos=0.0`, leaving only `-0.017 * own` `basal_attenuation`, `P@20=0.00–0.05`). **Post-reveal dev-grade diagnostic (`cognate=1.0`, matched `cb_only`):** `SN(1/2) 2h..24h P@20 = 0.550 -> 0.850 -> 0.900 -> 0.950 (dir=0.950, sp=+0.4273, t500_d=-0.1909)`; `IFNG+TNF 24h P@20 = 1.000 (dir=1.000, sp=+0.4823)`; **24h cross-cytokine specificity:** `IFNG->IFNG=0.900 vs 0.300`, `TNF->TNF=0.900 vs 0.350` |

---

## 1. Git-Locked Stage-A SHA-256 Digests (`ca5ab47`)

- `GSE270399`: `gse270399_stage_a_preds.npz` — SHA-256 `66bdaa35d4f09af8609aa7325e869e51d95c431d5b47d755bb9d8a320cece5b6`
- `GSE272300`: `gse272300_stage_a_preds.npz` — SHA-256 `d600a1a40fa3ac60a02eab0ad7d40f5ab41e016ddac0d333af1ec99c53c3619b`
- `GSE218791`: `gse218791_stage_a_preds.npz` — SHA-256 `1875ad5fe7488d729fd8c46a89524c9a92d0b63dd917ab1d0d0fa6415ab63930`
- `GSE300381`: `gse300381_stage_a_preds.npz` — SHA-256 `5b563cbbefdc6a8b3c970e697e308ab3691a91c8ac85e03320eb4a58937324e3`
- `GSE220729`: `gse220729_stage_a_preds.npz` — SHA-256 `86386b857ae3224027afcd267a0c77bef0cf41c66d8e81f9dcdfba024df1a4d4`

All 5 hashes were verified at runtime in `run_pending_tier1_batch2_stage_b.py` before fetching any Stage-B endpoints.

---

## 2. Methodological Caveats & Durable Findings

1. **Independent Prospective Replication of `v2_full` Slow Refractory State $u_i(t)$ (`GSE300381` Day 5 / `120h`):**
   - Across 8 donor-construct pairs stimulated with AML for 5 days (`120h`), observed 12-gene effector mean collapses from `+1.25` (Day 1) to `+0.15` (Day 5). `v1_baseline` overshoots (`pred=+1.76`, `full_mae_ratio=1.03005 > 1.02` safety violation, `eff12_MAE=2.008`), whereas `v2_full` contracts via $u_i(t)$ to `pred=+1.27`, restoring **`full_mae_ratio=1.01922 <= 1.02`** and cutting chronic `eff12_MAE` by **`-23.2%` (`1.542`)** while matching Day-1 acute accuracy (`eff12_MAE=1.164`, `pred=+1.28 vs obs=+1.25`).
2. **Synthetic Tumor Probe Uniform-Floor `sender_perm` Pitfall:**
   - In T-cell-only studies using `make_tumor_probe`, assigning a uniform `0.1 * rms_ref` floor to all background genes causes `rms(probe) ≈ 0.1 * rms_ref`, so permuting `probe` leaves `p_prb[MHC-I] / rms(p_prb) ≈ 1.0 > 0.25` and still fires the TCR synapse (`perm` scores close to `2w`). Future synthetic tumor probes should use a sparse (`0.0`) background so `sender_perm` cleanly zeroes `g_tgt`.
3. **`EdgeContext.cognate = 0.0` Zeros Soluble Paracrine Signaling (`GSE220729`):**
   - Passing `cognate = 0.0` in `EdgeContext` multiplied out the `CytoSig` paracrine channel (`max_pos = 0.0`), leaving only `basal_attenuation` (`-0.017 * own`) in the frozen Stage-A predictions. Under the post-reveal dev diagnostic (`cognate = 1.0`, matched `cb_only`), `CellduoReplay` achieves `P@20 = 0.950` on `24h` CD8+ supernatant (`SN(1/2)`), `1.000` on `24h IFNG+TNF`, monotonic `2h -> 24h` kinetics, and `2.6–3.0x` diagonal specificity between `IFNG` and `TNF` (`0.900` vs `0.300/0.350`), while keeping `ovcar5_non_tcell_leak = 0.0`.
