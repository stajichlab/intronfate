# C1: per-branch gains and losses, intronfate Dollo and likelihood against MALIN `DolloParsimony`

**Purgeable** on the HPCC: `repo/ logs/ results/`. The two small result tables are kept here in `results/`.

Input: V6 tier A combined matrix (1,106 families, 15,697 sites, 9 taxa) and `species.nwk`, rooted on *S. punctatus*. `run.sbatch` runs
`score` for Dollo on all sites and on subsets (`--min-taxa 2` no singletons; `--min-observed 9` complete columns), constant-rate
`-m likelihood` (`--ml-tol 1e-4 --ml-param-tol 1e-5`), and MALIN `DolloParsimony` on the exported table and the labelled tree;
`compare_branches.py` (fixture test `test_compare_branches.py`) joins them by the set of tips below each branch.

## Result (2026-11-30, job 32601399, 79 s): the two Dollo implementations do NOT agree on this table

| | gains | losses |
|---|---|---|
| intronfate Dollo, all 15,697 sites | 15,697 | 14,316 |
| intronfate Dollo, complete columns (10,926 sites) | 10,926 | 12,371 |
| MALIN `DolloParsimony` | 10,926 | 21,914 |

- MALIN's gain total equals the number of complete columns (10,926). **Probably a coincidence, not an explanation** (Fable review, unverified): the CLI's default keeps sites with at most one `?`, and its output omits the root's 1,717 sites, so it likely scored 12,643 sites.
- On those same columns MALIN reports 1.8 times the losses, and the per-branch numbers differ in kind, not just size (`results/branches.tsv`):
  the Ccinerea+Cneoformans stem has 917 gains and 9 losses here against 5 gains and 1,869 losses for MALIN; the Spombe tip 874 losses
  against 4,203. Correlation of per-branch losses with MALIN: r = 0.37 for every Dollo variant (0.47 for the likelihood's expected losses).
  Dropping singleton sites does not close the gap, so it is not the explanation.
- This is **not** what the Rogozin table shows (V1: per-branch losses equal MALIN's guide exactly). That table is 0/1 only; this one has
  phase codes (`0` absent, `1`-`3` present with a phase) and `?`.

**Likely cause (Fable review of the jar's bytecode; to be confirmed by C2, not yet run):** MALIN's command-line programs pair table rows with tree tips by *position*, after sorting the table's taxon names alphabetically, not by name. The phase codes are not the cause (MALIN treats 1-3 alike). Fits the data: MALIN's *S. pombe* tip has 31 introns, fewer than *S. cerevisiae*, which is impossible. Superseded text below kept for the record.

**Do not quote a Dollo agreement with MALIN for phase-coded tables.** Candidate causes, none tested: MALIN reads the phase
codes differently (for example a column whose carriers have different codes); the exported taxon-to-tip mapping; MALIN's handling of the
root with a tip child. Cheapest next test: export the same sites as a 0/1 table (all presences as `1`) and score it in both tools; if
they then agree, the phase coding is the cause. This is probably the same fault as the parked likelihood mismatch in B1 (that one is
also on a phase-coded table with `?`, and L1's agreement was on Rogozin and on Chromo23's printed value only).

`ml_min2` (likelihood with `--ml-min-carriers 2`) failed in this run (it needs `--min-taxa 2`); the script is fixed and the run not repeated.
