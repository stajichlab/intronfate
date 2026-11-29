# B4: BFGS vs EM, the gain <= loss bound, and two carriers

Question: B3 found `score -m likelihood` spending its time in thousands of EM iterations (11,458 for 30 taxa x 10,000 sites at the default tolerance).
Does BFGS with the exact gradient (`--ml-optimizer bfgs`, SPEC §5.5e) reach the same optimum in far fewer E-steps, and what do `--ml-gain-le-loss` and
`--ml-min-carriers 2` change on the same data? Same generator and cells as B3 (`../B2_scaling/make_scaling_data.py`).

**Status: written and unit-tested, not yet run on the HPCC.** The correctness checks are in `crates/intronfate-core/src/likelihood.rs` (`bfgs_*`,
`gain_le_loss_*`, `min_carriers_*`); this folder measures speed and agreement at scale, so no performance claim is made until it has run.

```sh
mkdir -p logs && sbatch --export=ALL,SMOKE=1 run.sbatch ; sbatch run.sbatch    # results/runs.tsv, results/compare.md
python3 -I test_compare.py
```

| File | Role |
|---|---|
| `run.sh` | per cell and mode (`em bfgs em_bound bfgs_bound k1_min2 k2_min2`): wall time, peak RSS, E-steps, lnL, convergence → `results/runs.tsv` |
| `compare.py` | each mode against its reference (`bfgs`, `em_bound`, `bfgs_bound` against `em`; `k2_min2` against `k1_min2`): d lnL, largest change of a branch probability, branches with gain above loss, expected unseen positions |
| `test_compare.py` | fixture test of `compare.py` |

What to read from the results: `bfgs` should match `em` in lnL (BFGS can only be higher, by about the EM tolerance) with branch probabilities within the EM stopping
error, and use far fewer E-steps; `em_bound` and `bfgs_bound` should agree with each other, and equal `em` where no branch has gain above loss; `k2_min2` and `k1_min2`
see the same filtered data, so their lnL values are on different scales and only the fitted gains and the unseen counts are compared.
