# CellGemma (`google/cellgemma-e4b`) × CellduoReplay Integration — Results & Findings

**Date:** 2026-12-28
**Model:** `google/cellgemma-e4b` (Apache 2.0, Gemma 4 E4B, open weights — no `HF_TOKEN` required)
**Stage-2 Decoder:** `decoders/parse/` (Parse Biosciences **PBMC**-specific MLP `ExpressionDecoder`, `input_dim=12`, `hidden_dims=[32, 32, 32]`, `mean_delta_global.json` over 18,330 genes)
**Compute:** Modal GPU (`gpu=["L4", "A10G"]`, HF cache volume `cell-replay-hf-cache`)
**Evaluation Status:** `DEV_OPENED` (dev-grade diagnostics only — NOT prospective)

> **Important v0 framing:** CellGemma responses $R_{\text{CG}}(x_i(0))$ are precomputed once from $t=0$ receiver baselines and blended with CytoSig (`cellgemma_weight`, per-receiver `cellgemma_receiver_weights`). This is **not** closed-loop re-conditioning on $x_i(t)$ at every ODE step.

---

## 1. Raw LFC Scale & Sparsity Sanity Check

Stage-2 `ExpressionDecoder` outputs are **much smaller and sparser** than CytoSig prior vectors:

| Dataset | `rms` | `p50` | `p90` | `p95` | `p99` | `max_abs` | `frac > 0.05` | `frac > 0.25` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Smoke test (full = `mean_delta + residual`) | `0.0843` | `0.0321` | `0.1492` | `0.1816` | `0.2255` | `0.2255` | `37.75%` | **`0.00%`** |
| Smoke test (residual only) | `0.0221` | `0.0000` | `0.0000` | `0.0000` | `0.1676` | `0.1928` | `1.47%` | **`0.00%`** |
| `GSE214992` (17 receivers × 51 cytokines) | `0.0225` | `0.0000` | `0.0224` | `0.0399` | `0.0827` | `1.9637` | `3.26%` | **`0.052%`** |
| `GSE254282` (6 receivers × 51 cytokines) | `0.0240` | `0.0000` | `0.0246` | `0.0419` | `0.0841` | `1.9716` | `3.51%` | **`0.053%`** |

**Finding:** Without per-cytokine RMS matching (`match_rms=True`), CellduoReplay's `response_threshold = 0.25` silently clips **>99.9%** of CellGemma signal.

**Biological smoke-test sanity check:**
- `tcell_smoke | IFNG` → `+IFI27` ranked #1 (canonical ISG)
- `tcell_smoke | TGFB1` → `-TAP1`, `-HLA-C` top downregulated (antigen-presentation suppression)
- `nsclc_smoke | TGFB1` → `-CXCL9`, `-HLA-C`
- Real `GSE214992` baselines on `IFNG` → `+IFI44L`, `+IFIT3`, `+MX1`, `+OAS2`, `+RSAD2`

---

## 2. Dev-Grade Benchmark Results (Phase 32 Arm, RMS-Matched)

### A. `GSE214992` (16 solid-tissue NSCLC lines ↔ CD8+ T cells, 0h → 16h)

| Mode | `(tumor_w, tcell_w)` | Tumor P@20 (2w / 1w) | Tumor `sp` | Tumor `dir_acc` | T-cell P@20 | T-cell `sp` | Cross-line `rho(IFNG)` | Cross-line `rho(eff12)` | `L_fb` | Non-T-cell leak |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `cytosig_only` | `(0.0, 0.0)` | **0.9000** (`0.8969`) | `+0.1387` | **0.978** | **0.8281** | `+0.2830` | **+0.3412** | `+0.2029` | `186.80` | `0.0e+00` |
| **`tcell_only_half`** | **`(0.0, 0.5)`** | **0.9000** (`0.8969`) | `+0.1387` | **0.978** | **0.8281** | `+0.2826` | **+0.3412** | **`+0.3206`** | `186.77` | `0.0e+00` |
| `tcell_only_full` | `(0.0, 1.0)` | **0.9000** (`0.8969`) | `+0.1387` | **0.978** | **0.8281** | `+0.2809` | **+0.3412** | `+0.2824` | `186.78` | `0.0e+00` |
| `tumor_only_full` | `(1.0, 0.0)` | `0.4500` (`0.4594`) | `+0.1435` | `0.828` | `0.8281` | `+0.2830` | `+0.3412` | `+0.2029` | `225.58` | `0.0e+00` |
| `both_half` | `(0.5, 0.5)` | `0.8219` (`0.8406`) | `+0.1381` | `0.931` | `0.8281` | `+0.2826` | `+0.3412` | `+0.3206` | `178.58` | `0.0e+00` |
| `both_full` | `(1.0, 1.0)` | `0.4500` (`0.4594`) | `+0.1435` | `0.828` | `0.8281` | `+0.2809` | `+0.3412` | `+0.2824` | `225.56` | `0.0e+00` |

### B. `GSE254282` (4 primary hematopoietic AML ↔ 2 T-cell donors, Day 0 → 24h)

| Mode | `(tumor_w, tcell_w)` | AML P@20 (2w / 1w) | AML `sp` | AML `dir_acc` | T-cell P@20 (2w / 1w) | T-cell `sp` | T-cell `dir_acc` | `L_fb` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `cytosig_only` | `(0.0, 0.0)` | `0.6875` (`0.7438`) | `-0.1163` | `0.800` | **0.6750** (`0.6750`) | `+0.0601` | `0.700` | `9.21` |
| `tcell_only_half` | `(0.0, 0.5)` | `0.6875` (`0.7438`) | `-0.1163` | `0.800` | `0.6625` (`0.6625`) | `+0.0603` | `0.700` | `5.12` |
| `tcell_only_full` | `(0.0, 1.0)` | `0.6875` (`0.7438`) | `-0.1163` | `0.800` | `0.6562` (`0.6562`) | `+0.0621` | `0.700` | `6.85` |
| `tumor_only_full` | `(1.0, 0.0)` | `0.5375` (`0.5125`) | `-0.1086` | `0.812` | **0.6750** (`0.6750`) | `+0.0601` | `0.700` | `9.17` |
| **`both_half`** | **`(0.5, 0.5)`** | **`0.7250`** (`0.7687`) | `-0.1143` | **`0.856`** | `0.6625` (`0.6625`) | `+0.0603` | `0.700` | **`4.90`** |
| `both_full` | `(1.0, 1.0)` | `0.5375` (`0.5125`) | `-0.1086` | `0.812` | `0.6562` (`0.6562`) | `+0.0621` | `0.700` | `6.79` |

---

## 3. Key Takeaways

1. **Cross-lineage OOD trap confirmed:** Feeding solid-tissue NSCLC (`GSE214992`) through the PBMC-specific `parse` `ExpressionDecoder` cuts Tumor P@20 in half (`0.9000 → 0.4500`), drops `dir_acc` (`0.978 → 0.828`), and breaks `2w > 1w`.
2. **Selective T-cell blending helps on solid tumor co-culture:** On `GSE214992`, `tcell_only_half` (`0.0, 0.5`) raises cross-line `rho(eff12)` from **`+0.2029 → +0.3206`** (+0.118) while preserving Tumor P@20 (`0.9000`), `dir_acc` (`0.978`), T-cell P@20 (`0.8281`), `rho(IFNG)` (`+0.3412`), and `0.0e+00` non-T-cell leak.
3. **In-lineage blending helps on hematopoietic co-culture:** On `GSE254282` (primary AML, myeloid/hematopoietic), `both_half` (`0.5, 0.5`) improves AML P@20 (`0.6875 → 0.7250`), AML `dir_acc` (`0.800 → 0.856`), and halves feedback gain (`L_fb: 9.21 → 4.90`).
4. **50/50 blending beats 100% replacement everywhere:** Even in-lineage, `both_full` (`1.0, 1.0`) degrades AML P@20 (`0.6875 → 0.5375`). Blending preserves CytoSig's dense stability while adding CellGemma's context-specific residual DEGs.
5. **What CellGemma does NOT replace:** CellduoReplay's outer coupled 2-way ODE, L-R engagement (`delta_occ`), `EdgeContext`, geometric-mean TCR/MHC-I gates, `PD-1/TGF-β` return-leg brakes, slow refractory state $u_i(t)$, contractivity controls, mouse support, and Stage-A/B benchmark harness remain strictly orthogonal.

---

## 4. Implementation & Artifacts

- **Adapter:** `CellduoReplay/simulator/cellgemma_adapter.py`
- **Operator wiring:** `CellduoReplay/simulator/pairwise_cytosig.py` (`cellgemma_weight`, `cellgemma_scale`, `cellgemma_receiver_weights`, `_eval_response_drive`, `_eval_response_drive_subset`)
- **Tests:** `CellduoReplay/simulator/test_cellgemma_adapter.py` (**7/7 passed**); full simulator suite (**107/107 passed**)
- **Modal worker:** `CellduoReplay/modal_apps/cellgemma_worker.py` (official 2-stage pipeline, parallel `.starmap` per receiver)
- **Evaluator:** `CellduoReplay/benchmarks/eval_cellgemma_dev.py`
- **Local caches & JSON reports (gitignored):** `CellduoReplay/benchmarks/cellgemma_caches/`
  - `gse214992_parse_cache.npz` (`(17, 38170, 59)`, 51/59 covered)
  - `gse214992_p32_eval.json`
  - `gse254282_parse_cache.npz` (`(6, 36591, 59)`, 51/59 covered)
  - `gse254282_p32_eval.json`
