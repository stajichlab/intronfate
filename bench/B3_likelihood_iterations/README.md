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
quantity compared here. Fitted outputs were then compared with the default run (`compare_params.py`; branches flagged `fixed` are skipped; `results/compare.md`):

| cell | tol | max d gain prob | max d loss prob | rel d expected gains | rel d expected losses | max d site lnL |
|---|---|---|---|---|---|---|
| 100 x 1000 | 1e-4 | 0.00000 | 0.00127 | 0.0000 | 0.0000 | 0.0005 |
| 100 x 1000 | 1e-2 | 0.00004 | 0.00135 | 0.0000 | 0.0000 | 0.0046 |
| 10 x 10000 | 1e-4 | 0.00007 | 0.00099 | 0.0004 | 0.0029 | 0.3118 |
| 10 x 10000 | 1e-2 | 0.00039 | 0.00348 | 0.0020 | 0.0122 | 1.1817 |
| 300 x 1000 | 1e-4 | 0.00000 | 0.00004 | 0.0000 | 0.0000 | 0.0003 |
| 300 x 1000 | 1e-2 | 0.00002 | 0.00011 | 0.0000 | 0.0000 | 0.0018 |
| 30 x 1000 | 1e-4 | 0.00001 | 0.00027 | 0.0000 | 0.0001 | 0.0010 |
| 30 x 1000 | 1e-2 | 0.00012 | 0.00080 | 0.0003 | 0.0008 | 0.0095 |
| 30 x 10000 | 1e-4 | 0.00001 | 0.00032 | 0.0000 | 0.0005 | 0.1002 |
| 30 x 10000 | 1e-2 | 0.00008 | 0.00132 | 0.0005 | 0.0034 | 0.6455 |

At 1e-4/1e-5 no branch gain or loss probability moves by more than 0.0013, expected gains and losses by more than 0.3 %, and the
largest per-site log-likelihood change is 0.31 (10 taxa x 10,000 sites; at most 0.1 in the other cells). At 1e-2/1e-3 loss probabilities move up to 0.0035,
expected losses up to 1.2 % and a site's log-likelihood up to 1.2. So 1e-4/1e-5 reproduces the default to about three digits in 2 to 8 times
less time, and 1e-2/1e-3 is a quick-look setting. Still unchecked: gamma-class and free-level fits on this data (J3b covers gamma on real data), and whether a looser default
changes the golden examples and L1/V1 tests, which pin tight convergence; so the default (1e-6/1e-7) is **not** changed here. Recommended: document
`--ml-tol 1e-4 --ml-param-tol 1e-5` as the setting for large matrices, and decide on the default separately.

**What it means for the paper.** The likelihood's cost is a convergence-criterion choice, not a size barrier: a looser
`--ml-tol` makes 30 taxa x 10,000 sites take 12.8 s instead of 104 s. The 30 x 100,000 and 100 x 100,000 cells were not rerun, so no speed
is claimed for them. Cheaper still would be a parallel E-step across sites (not implemented; the per-site likelihoods are independent).

## Trial: change the constant-rate default to 1e-4/1e-5 (not adopted; job 32556006, branch `exp/ml-tol-default`, not pushed)

One line in `resolve_tol` (`crates/intronfate-cli/src/main.rs`). `cargo test --workspace --release --no-fail-fast` and `scripts/test_doc_samples.py`: **one failure**, the
unit test `tolerances_loosen_only_with_rate_classes_and_never_override_the_user`, which pins the old default. Everything else passed, including the 250
CLI end-to-end tests (golden outputs of every example) and the 50 core unit tests; the ignored MALIN agreement tests (L1, V1) were not run (they need MALIN's
licensed files and set their own tolerances). So the change is small in code, but it would change every constant-rate likelihood output a little (lnL by up to 0.4 here),
so the default is left at 1e-6/1e-7 until the owner decides; if adopted: update that test, USAGE §11 (default and the large-matrix note), OUTPUTS if any sample shows `ml_iterations`, and rerun L1.
