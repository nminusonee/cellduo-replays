# cellduo-replays

Archived prospective **freeze -> reveal** simulation outcomes, diagnostic evaluations, and the **Opened-Study Burn Table** for [Cellduo Replay](https://github.com/nminusonee/CellduoReplay) (`v1.0.1`).

- **Simulator repository:** [nminusonee/CellduoReplay](https://github.com/nminusonee/CellduoReplay)
- **Opened-Study Burn Table:** [BURN_TABLE.md](BURN_TABLE.md) (every `EXTERNAL_PRIOR`, `CALIBRATION_OPENED`, `DEV_OPENED`, negative-control, and `EXCLUDED` GEO accession)
- **GEO candidate screening protocol:** [CANDIDATE.md](CANDIDATE.md) (4 mandatory hard gates before downloading matrices)
- **Untouched pending GEO candidates:** [PENDINGTESTS.md](PENDINGTESTS.md)
- **Machine-readable index and SHA-256 locks:** [INDEX.json](INDEX.json)
- **Licence:** [MIT](LICENSE)

---

## Two-Stage Freeze-Reveal Protocol

Every prospective experiment directory follows a strict two-stage protocol (matching `benchmarks/PROTOCOL.md` in [Cellduo Replay](https://github.com/nminusonee/CellduoReplay)):

1. **Stage-A (Freeze):** Predictions are generated from `t=0` / monoculture baseline inputs and public design metadata only, serialised to `.npz`, hashed with SHA-256, and committed *before* opening held-out endpoint expression matrices.
2. **Stage-B (Reveal):** Held-out endpoints are scored against the frozen predictions and recorded in a structured JSON report. Studies where a post-hoc audit finds harness or commit-order defects are explicitly downgraded to dev-grade diagnostics rather than reported as prospective holdouts.

---

## Experiment Index

### 1. Prospective Freeze-Reveal Runs (`REVEALED`)

| Experiment | Study | Design | Key Metrics (`v1` / `p32` / `v2` bundle) | Status |
| :--- | :--- | :--- | :--- | :---: |
| [`phase29_gse215086`](experiments/phase29_gse215086/) | `GSE215086` | Human CAR-T + tumour 24h co-culture (`activated - fresh`, T-cell baseline only) | Frozen `v1`: `3/4` gates; `P@20 = 0.85` (`32.43x`), `dir = 0.95`, `PROGENy rho = +0.4286` | Revealed |
| [`phase30_gse214992`](experiments/phase30_gse214992/) | `GSE214992` | Two-way 16 human NSCLC lines <-> CD8+ T-cell 16h co-culture (both baselines + endpoints) | Frozen `v1`: Tumour `P@20 = 0.881` (`16.78x`, `1w = 0.884`), `dir = 0.978`, `sp = +0.337`; T-cell `P@20 = 0.828`, `dir = 0.944`, `sp = +0.596`; `max_rho_off = 0.264` | Revealed |
| [`phase32_gse254282`](experiments/phase32_gse254282/) | `GSE254282` | Two-way 4 primary human AML samples <-> 2 T-cell donors (`Day 0 -> 24h`, scRNA-seq pseudobulk; 8 pairs, 7 distinct outcomes due to upstream GEO duplicate `GSM8037185`/`GSM8037188`) | Frozen `p32_return_leg`: AML `P@20 = 0.688` (`v1 0.606`), T-cell `P@20 = 0.675` (`v1 0.656`), cross-pair `rho(IFNG) = +0.755`, `rho(eff12) = +0.192`; `max_rho_off = 0.156` | Revealed |
| [`phase34_gse324375`](experiments/phase34_gse324375/) | `GSE324375` | Multi-timepoint mouse `B16.F10` <-> `OT-I` CD8+ T cells (`0h -> 12h -> 48h`, chained `k = 1..16`) | Frozen `v2`: `12h` B16 `P@20 = 0.800`; `48h` B16 `2w P@20 = 0.850` (`v1 0.800`); T-cell `ratio = 0.992 (12h), 1.003 (48h)` (`48h` T-cell `dir_acc = 0.10`); `b16_leak = 0.0`, `max_rho_off = 0.120` | Revealed |

### 2. Code-Isolated & Deep-Check-Downgraded Tier-1 Diagnostics

| Experiment | Studies | Provenance & Summary | Report |
| :--- | :--- | :--- | :--- |
| [`tier1_pending_prospective`](experiments/tier1_pending_prospective/) | `GSE277569`, `GSE303680`, `GSE345409` | **Code-isolated Stage-A/B diagnostics** (manifests frozen before Stage-B but not git-committed prior to reveal). `GSE277569` (`n=1` PDOTS <-> B7-H3.CAR-T +/- aPD-1): CAR-T `P@20 = 0.950`, `chk` direction passes (`dir = 0.750`), melanoma `perm >= 2w`. `GSE303680` (`n=2` NSCLC PDTFs +/- aPD-1): aggregate fails closed to `chk = 0.0`. `GSE345409`: excluded at Stage-A (degraded libraries). | [tier1_pending_prospective_report.md](experiments/tier1_pending_prospective/tier1_pending_prospective_report.md) |
| [`tier1_batch2_prospective`](experiments/tier1_batch2_prospective/) | `GSE270399`, `GSE272300`, `GSE218791`, `GSE300381`, `GSE220729` | **Dev-rescored after 3-lens deep-check audit** (`DEV_RESCORED_AFTER_DEEPCHECK`). Re-scored with exact matched `cb_only` (`rescore_tier1_batch2_matched_cb.py`): `GSE270399` 5h CD8 `P@20 = 0.800`, `GSE272300` CD4/CD8 `P@20 = 0.700 / 0.600`, `GSE218791` Q3b `CD19-Empty P@20 = 0.650`, `GSE300381` 24h `ratio = 0.991` & 120h `v2 > v1` on `8/8` pairs, `GSE220729` `0.0` non-T-cell leak across 4 timepoints. | [tier1_batch2_prospective_report.md](experiments/tier1_batch2_prospective/tier1_batch2_prospective_report.md) |

### 3. Exploratory CellGemma (`google/cellgemma-e4b`) Diagnostics

| Experiment | Studies | Provenance & Summary | Report |
| :--- | :--- | :--- | :--- |
| [`cellgemma_dev_integration`](experiments/cellgemma_dev_integration/) | `GSE214992`, `GSE254282` | **Dev-grade ablation** (`DEV_OPENED`) evaluating precomputed `google/cellgemma-e4b` (`decoders/parse/`, `match_rms=True`) blended with CytoSig across 6 modes. | [cellgemma_integration_findings.md](experiments/cellgemma_dev_integration/cellgemma_integration_findings.md) |
| [`cellgemma_gse96578_prospective`](experiments/cellgemma_gse96578_prospective/) | `GSE96578`, `GSE320177`, `GSE180834` | **Blind re-evaluation:** `GSE96578` fails closed to `chk = 0.0` (out-of-domain multi-week peripheral blood draw); `GSE320177` and `GSE180834` excluded at Stage-A. | [prospective_geo_cellgemma_results.md](experiments/cellgemma_gse96578_prospective/prospective_geo_cellgemma_results.md) |

---

## Verifying Archived SHA-256 Locks

Every frozen `.npz` prediction array listed in [`INDEX.json`](INDEX.json) can be verified locally with Python:

```python
import hashlib, json
from pathlib import Path

index = json.loads(Path("INDEX.json").read_text(encoding="utf-8"))
for exp in index["experiments"]:
    npz_path = Path(exp["artifacts"]["predictions"])
    actual = hashlib.sha256(npz_path.read_bytes()).hexdigest()
    assert actual == exp["preds_npz_sha256"], f"Mismatch for {exp['id']}"
print(f"Verified {len(index['experiments'])} archived experiments.")
```
