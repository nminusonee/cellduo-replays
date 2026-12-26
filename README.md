# cellduo-replays

Archived prospective **freeze → reveal** simulation outcomes generated with **CellduoReplay** (executed remotely on Modal).

Every experiment directory follows a strict two-stage protocol:
1. **Stage-A (Freeze):** Predictions are generated using baseline inputs only, serialized to `.npz`, hashed with SHA-256, and committed *before* opening held-out endpoint expression data.
2. **Stage-B (Reveal):** Held-out endpoints are scored against the frozen predictions and recorded in a structured JSON report.

## Experiment Index

| Experiment | Study | Design | Gates | P@20 | Dir Acc | PROGENy ρ | Status |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| [`phase29_gse215086`](experiments/phase29_gse215086/) | `GSE215086` | Human CAR-T + tumor 24h co-culture (`activated - fresh`, T-cell baseline only) | 3/4 | 0.85 (32.43×) | 0.95 | +0.4286 | Revealed |
| [`phase30_gse214992`](experiments/phase30_gse214992/) | `GSE214992` | Two-way 16 NSCLC lines ↔ CD8+ T-cell 16h co-culture (tumor + T-cell baselines) | — | T: 0.88 / C: 0.83 | T: 0.98 / C: 0.94 | T: +0.34 / C: +0.60 | Revealed |

See [`INDEX.json`](INDEX.json) for machine-readable metadata and SHA-256 hashes.
