# H2: Rogozin commands of docs/WALKTHROUGH.md, run as written

`run.sbatch` (4 s on the HPCC): `convert --from-malin`, `score -m dollo,mp,counts` and a one-site `plot` on MALIN's `test/rogozin_introns_table`
and `Rogozin-ecdysozoa.tre`. Result 2026-12-01: 7,221 sites, 2,770 Dollo losses, 1,619 sites needing a loss, 9,007 MP steps (the published values);
the per-branch table printed there is the one in the walkthrough. Purgeable: `results/ logs/`. The MALIN files are not in the repo.
