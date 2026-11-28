# B3: why the likelihood is slow on the B2 data, and what looser tolerances cost

Question: B2 found `score -m likelihood` taking 1,216 s for 30 taxa x 100,000 sites on simulated data. Is the time the cost of each EM
iteration or the number of iterations, and how much does `--ml-tol`/`--ml-param-tol` save? Same generator as B2
(`../B2_scaling/make_scaling_data.py`), one run per setting, node c16 (AMD Opteron 6376), job 32539795 (4 min).

```sh
mkdir -p logs && sbatch --export=ALL,SMOKE=1 run.sbatch ; sbatch run.sbatch    # results/iterations.tsv, results/trace_<T>_<S>.txt
python3 -I test_read_summary.py
```

## Results

| taxa | sites | tol | wall | EM iterations | lnL |
|---|---|---|---|---|---|
| 10 | 10000 | 1e-6 | 2.20 s | 2578 | -30427.57 |
| 10 | 10000 | 1e-4 | 0.72 s | 763 | -30427.72 |
| 10 | 10000 | 1e-2 | 0.22 s | 148 | -30430.17 |
| 30 | 1000 | 1e-6 | 7.94 s | 3607 | -4742.55 |
| 30 | 1000 | 1e-4 | 1.20 s | 526 | -4742.69 |
| 30 | 1000 | 1e-2 | 0.25 s | 97 | -4743.89 |
| 30 | 10000 | 1e-6 | 104.11 s | 11458 | -47068.83 |
| 30 | 10000 | 1e-4 | 12.75 s | 1372 | -47069.26 |
| 30 | 10000 | 1e-2 | 1.77 s | 169 | -47072.87 |
| 100 | 1000 | 1e-6 | 34.81 s | 3454 | -5553.30 |
| 100 | 1000 | 1e-4 | 6.34 s | 610 | -5553.40 |
| 100 | 1000 | 1e-2 | 1.34 s | 124 | -5554.55 |
| 300 | 1000 | 1e-6 | 45.26 s | 850 | -6718.88 |
| 300 | 1000 | 1e-4 | 22.71 s | 421 | -6718.90 |
| 300 | 1000 | 1e-2 | 6.32 s | 112 | -6719.82 |

(tol pairs: 1e-6 with param-tol 1e-7 is the default; 1e-4 with 1e-5; 1e-2 with 1e-3. All 15 runs converged.)

**Where the time goes.** In the 30 x 10,000 trace the E-steps account for 102.7 s of 104.1 s; the M-step is negligible. The cost is
iterations x E-step (about 9 ms per E-step here, single-threaded, 3e5 cells). The default tolerance runs thousands of iterations because
EM converges linearly, and the trace shows the final cycles improving the log-likelihood by about 1e-4 and then 1e-6.

**What looser tolerances do.** Relative to the default: 1e-4/1e-5 is 2 to 8 times faster (7 to 8 times for 30 taxa) and changes the final lnL by 0.02 to 0.43;
1e-2/1e-3 is 7 to 59 times faster and changes it by 0.9 to 3.6 (on lnL values of -4,700 to -47,000). The lnL is the only
quantity compared here. **Not checked:** whether the fitted parameters, expected gains and losses and the per-site outputs move. The J3b bench
reached the same conclusion on real gamma-class fits (outputs the same to three digits in less than half the iterations), but that does
not cover this model with simulated data, so compare parameters before changing a default.

**What it means for the paper.** The likelihood's cost is a convergence-criterion choice, not a size barrier: a looser
`--ml-tol` makes 30 taxa x 10,000 sites take 12.8 s instead of 104 s. The 30 x 100,000 and 100 x 100,000 cells were not rerun, so no speed
is claimed for them. Cheaper still would be a parallel E-step across sites (not implemented; the per-site likelihoods are independent).
