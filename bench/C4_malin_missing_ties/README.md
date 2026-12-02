# C4: what MALIN `DolloParsimony` does with a `?` cell

Explains the 209 extra losses MALIN reports on nine-fungi columns with one `?` (C1 v2). Every 0/1 column with at most one `?` and at least
one `1` on a 6-tip tree `((t1,t2)a,((t3,t4)b,(t5,t6)c)d)r` (249 columns), one MALIN run each, against an independent reference
(`ref_dollo.py`, test `test_ref_dollo.py`): minimum losses with `?` free, and the same with `?` set to absent. intronfate is scored on all
249 columns at once. `run.sbatch` (about 4 min); purgeable: `results/ logs/`.

## Result (2026-11-30, job 32608683)

| | columns agreeing |
|---|---|
| intronfate vs reference (`?` free) | 249 of 249 |
| MALIN default, 63 complete columns | all |
| MALIN default, 186 columns with a `?` | **186 equal "`?` as absent"**; 90 of them exceed the free-`?` minimum, 96 are identical either way |
| MALIN `-ambiguous 1` | same as default |
| MALIN `-ambiguous 0` | sites with a `?` are not scored (the 132 "neither" rows are zero losses from dropped sites; I did not check the dropped-site output directly) |

**MALIN's `DolloParsimony` treats `?` as absent.** A missing tip inside the carriers' clade is charged a loss. intronfate treats `?` as unknown, so its
count is the minimum number of losses consistent with the observed cells and never exceeds MALIN's. Neither is a bug: they answer different
questions. The extra 209 losses on the nine-fungi columns with one `?` are losses placed on tips with no data. For comparisons with MALIN,
use complete columns (`--min-observed` = number of taxa) or expect MALIN's losses to be higher by the missing-tip losses. Gains are unaffected.
