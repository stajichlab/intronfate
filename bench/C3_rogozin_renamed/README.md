# C3: Rogozin likelihood against MALIN `calculateRASRates`, taxa renamed MALIN-safe

Unparks the B1 likelihood mismatch (cause: MALIN's CLI pairs table rows with tips by sorted-name position, see `../C2_malin_cli_order`).
`run.sbatch` renames B1's Rogozin table and tree (`scripts/malin_safe_names.py`), fits with MALIN, then evaluates intronfate's
log-likelihood at MALIN's fitted parameters (`malin_rates` ignored test). Purgeable: `results/ logs/`.

## Result (2026-11-30, job 32607877, 84 s): equal to all printed digits

| variant | intronfate at MALIN's params | MALIN's own (corrected) | intronfate's own max |
|---|---|---|---|
| default | -17817.4818 | -17817.4818 | -17817.3633 |
| `-opt-eps 1e-10 -opt-round 1000` | -17817.3633 | -17817.3633 | -17817.3633 |
| `-low-loss-levels 1` | -17796.9222 | -17796.9222 | -17796.7474 |

MALIN's default fit stops 0.12 units short of the optimum; tight tolerances reach ours. The `-low-loss-levels 1` model has a different
optimum (probably the extra rate category; not checked).
