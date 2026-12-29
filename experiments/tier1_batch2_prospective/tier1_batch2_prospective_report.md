# Tier-1 Batch-2 GEO Diagnostics (`PENDINGTESTS.md`) — Deep-Check Downgrade & Matched-`cb_only` Re-Score

> **Date:** 2026-12-29  
> **Repo:** `CellduoReplay` (`v1.0.1` / `cellduoreplay_v2_human.npz` vs `v1_baseline`)  
> **Modal Workspace:** `ananimm052` (5 parallel containers)  
> **Provenance & Deep-Check Downgrade (`FAIL -> DEV_RESCORED`):**
> Stage-A manifests were committed at `ca5ab47` before Stage-B ran, **but** a 3-lens deep-check audit caught 4 `BLOCKER` defects in the original Stage-A/B harness: (1) `y_cb` used `adj_0` (`L_base=0`) instead of matched-`basal_attenuation` `cb_only`, contaminating `spearman_nz`, `full_mae_ratio`, and non-cognate `P@20`; (2) `GSE218791` Q3b `spearman_nz` was algebraically inflated by shared `-c * (x_0(CAR) - x_0(Empty))` baseline noise; (3) `make_tumor_probe`'s uniform `0.1 * rms_ref` floor broke `sender_perm` (`MHC-I / rms ≈ 0.94 >> 0.25`) and put active markers at `~18.9×` RMS; (4) `simulator/pairwise_cytosig.py` had uncommitted local edits (opt-in `cellgemma_weight=0.0`, default OFF) when uploaded to Modal and manifests recorded pre-commit `HEAD` (`2216510`).
> Accordingly, all 5 studies are classified as **dev-rescored diagnostics** (permanently burned in `CellduoReplay/AGENTS.md`) and re-scored below using exact **matched `cb_only`** ([rescore_tier1_batch2_matched_cb.py](./rescore_tier1_batch2_matched_cb.py), [tier1_batch2_matched_cb_report.json](./tier1_batch2_matched_cb_report.json)).

---

## Executive Summary (Matched `cb_only` Re-Score)

| Study | Assay & Design | Safety & Stability | Key Matched-`cb_only` Metrics (`v2_full` vs `v1_baseline` vs null `cb_only`) |
| :--- | :--- | :--- | :--- |
| **`GSE270399`** (`n=2` conds) | Human CD22.CAR-T ± MT-SLP-76 (`0h→5h→24h`, scRNA-seq) | `g_probe=0.0`; `contractive=True` (`max_rho=0.0078`) | **5h CD8+:** `v2 P@20=0.800` (`v1 0.775`), `dir=0.900`, `sp=+0.3475`, `ratio=0.99380`, `eff_MAE=4.190` (`v1 4.102`, `cb 4.950`); **24h CD8+:** `v2 P@20=0.550` (`v1 0.600`), `dir=0.800`, `ratio=0.99491`, `eff_MAE=1.294` (`v1 1.219`, `cb 2.187`). **Phys-probe dev:** `5h 2w=0.750–0.800` vs `perm=0.225–0.275` (`perm_eff=+0.0046`). |
| **`GSE272300`** (`n=2`/subset) | FACS CD8+ & CD4+ CS1-CAR-T ± MM1S (`24h`, bulk, `eff11` — `CCL4` absent) | `g_probe=0.0`; `contractive=True` (`max_rho=0.0075`) | **CD8+:** `v2 P@20=0.600` (`v1 0.600`), `dir=0.775` (`v1 0.825`), `ratio=0.98700`, `eff11_MAE=1.901` (`v1 1.799`, `cb 2.906`); **CD4+:** `v2 P@20=0.700` (`v1 0.750`), `dir=0.875`, `ratio=0.98366`, `eff11_MAE=2.291` (`v1 2.158`, `cb 3.278`). **Phys-probe dev:** `CD8 2w=0.625 vs perm=0.200`; `CD4 2w=0.725 vs perm=0.300`. |
| **`GSE218791`** (`n=3`/arm) | CD19 / CD72 / Empty CAR-T ± SEM B-ALL (`24h`, bulk RSEM) | `g_probe=0.0`; `contractive=True` (`max_rho=0.0030`) | **CD19:** `v2 P@20=0.600` (`v1 0.650`), `dir=0.917`, `eff_MAE=1.443 < v1 1.559` (**both worse than `cb=1.271`**); **CD72:** `v2 P@20=0.433`, `eff_MAE=1.528` (**worse than `cb=1.000`**); **Q3b `CD19-Empty`:** `P@20=0.650, dir=0.900, sp=+0.0367, eff_ddx_MAE=1.247 < v1 1.359 < null 1.482`; **Q3b `CD72-Empty`:** `P@20=0.400, sp=+0.0264, eff_ddx_MAE=1.355` (**worse than `null=1.178`**). |
| **`GSE300381`** (`n=8` pairs) | CG1.CAR & CG1.ZZ.CAR.LCK + AML (`Day 0→1 [24h] & Day 5 [120h]`, bulk Salmon) | `g_probe=0.0`; `24h` & `120h` `contractive=True` (`max_rho=0.0042`) | **Day 1 (`24h`):** `v2 P@20=0.581` (`v1 0.625`), `dir=0.844`, `ratio=0.99099` (`0/8 > 1.02`), `eff_MAE=1.164` (`cb 1.692`, `pred=+1.34 vs obs=+1.25`). **Day 5 (`120h`):** `v2` beats `v1` on `8/8` pairs (`eff_MAE 2.008 → 1.542`, `ratio 1.03097 → 1.02014`), **but** `v2` mean `ratio` still exceeds `1.02` (`4/8 > 1.02`), `eff_MAE=1.542` is `2.44×` worse than `cb=0.632` (`dir=0.419`), and `41.1%` of the `v2`-vs-`v1` drop comes from `~18.9×`-RMS synthetic probe brakes (`58.9%` from `u_i(t)`). |
| **`GSE220729`** (`n=1`/tp) | OVCAR5 + CD8+ SN / IFN-γ + TNF-α (`2h/6h/12h/24h`, bulk Salmon) | **`non_tcell_leak=0.0` at all 4 timepoints** (`2h/6h/12h/24h`) | **Prospective (`cognate=0.0` bug):** failed (`0` positive genes, `P@20=0.00–0.05`). **Dev diagnostic (`cognate=1.0`, matched `cb_only`):** `24h SN(1/2) P@20=0.950` (`perm=0.050`, `dir=0.950, sp=+0.4273, ratio=0.98773, t500_d=-0.1909`); `24h IFNG+TNF P@20=1.000` (`perm=0.050`, `dir=1.000, sp=+0.4823`); `IFNG_only` & `TNF_only` both `P@20=0.900, dir=1.000` (`2.6–3.0×` diagonal specificity). |

---

## Key Methodological Lessons (Locked for Tier-2 Holdouts)

1. **Always subtract matched `cb_only` (`response_matrix=0, synapse_activation_mode="none"` on `adj_2w`), NEVER `adj_0`:** Using `adj_0` injects `-0.017 * L * x_0` across ~18,000 non-signaling genes, corrupting `spearman_nz`, giving 0.5–3.7% free `full_mae_ratio` shrinkage, and creating algebraic self-correlation in Q3b `ΔΔx` contrasts (`GSE218791` `CD72-Empty` `sp` dropped `+0.2230 → +0.0264`).
2. **Use sparse physiological synthetic tumor probes (`rms(probe) ≈ s_tc`, active markers `~2×` RMS):** A uniform `0.1 * rms_ref` background gives `rms(probe) ≈ 0.106 * rms_ref`, both breaking `sender_perm` (`MHC-I / rms ≈ 0.94 >> 0.25`) and inflating checkpoint/TGF-β brakes to `~18.9×` RMS. Switching to a 25% sparse background restored clean `sender_perm` separation (`2w 0.625–0.800` vs `perm 0.200–0.300`).
3. **Require `EdgeContext.cognate=1.0` for soluble tumor-only cytokine assays:** Setting `cognate=0.0` multiplies `para_mult = soluble * cognate * dose = 0.0`.
4. **Enforce clean git tree + full-horizon stability + fail-closed QC in Stage-A:** Assert `git status --porcelain == ""` (or hash `simulator/`+`cellduoreplay/`), run `check_rollout_stability` at every horizon (including `120h`, `k=8`), assert `n_nans == 0`, `min_val >= 0`, `mapped_count_frac >= 0.90`, and strip GENCODE `_PAR_Y` suffixes cleanly.
