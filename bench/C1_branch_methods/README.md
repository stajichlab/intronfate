# C1: per-branch gains and losses, intronfate Dollo and likelihood against MALIN `DolloParsimony`

**Purgeable** on the HPCC: `repo/ logs/ results/`. The two small result tables are kept here in `results/`.

Input: V6 tier A combined matrix (1,106 families, 15,697 sites, 9 taxa) and `species.nwk`, rooted on *S. punctatus*. `run.sbatch` runs
`score` for Dollo on all sites and on subsets (`--min-taxa 2` no singletons; `--min-observed 9` complete columns), constant-rate
`-m likelihood` (`--ml-tol 1e-4 --ml-param-tol 1e-5`), and MALIN `DolloParsimony` on the exported table and the labelled tree;
`compare_branches.py` (fixture test `test_compare_branches.py`) joins them by the set of tips below each branch.

## Result v2 (2026-11-30, job 32607876, 11 s): with MALIN-safe taxon names the two Dollo implementations agree

The v1 run (job 32601399) is **invalid**: MALIN's CLI pairs table rows with tree tips by position after sorting the table's names
alphabetically, not by name (proved in `../C2_malin_cli_order`). v2 renames taxa `t01-Spunctatus` ... `t09-Anidulans` so the sorted order is
the leaf order (`scripts/malin_safe_names.py`; use `-` not `_`, because MALIN's Newick reader turns `_` into a space). MALIN omits the root
branch, so totals below exclude intronfate's root gains. `run_v2.sbatch`; outputs in `results_v2/` on the HPCC (purgeable).

| MALIN option vs intronfate | MALIN gains / losses | intronfate gains / losses (no root) | largest per-branch difference |
|---|---|---|---|
| `-ambiguous 0` vs `--min-observed 9` | 7,426 / 12,371 | 7,426 / 12,371 | 0 over 16 branches |
| default vs `--min-observed 8` | 8,788 / 14,018 | 8,788 / 13,809 | 66 |

- Complete columns: exact agreement on every branch. Columns with one `?`: gains agree, 209 losses differ: MALIN treats `?` as absent and
  charges losses on tips with no data; intronfate treats `?` as unknown (`../C4_malin_missing_ties`).
- Does not depend on phase codes (MALIN treats 1-3 alike) and agrees with the Rogozin result (V1).
- Rogozin likelihood redone with renamed taxa: see `../C3_rogozin_renamed`.

## v1 result (invalid, kept for the record; job 32601399)

MALIN reported 10,926 gains and 21,914 losses against intronfate's 10,926 and 12,371 on complete columns, with r = 0.37 per-branch;
all of it came from the row/tip misalignment. `results/` holds the v1 tables.

`ml_min2` (likelihood with `--ml-min-carriers 2`) failed in v1 (needs `--min-taxa 2`); the script is fixed and the run not repeated.
