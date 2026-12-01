# C2: does MALIN's command line pair table rows with tree tips by name or by position?

**Purgeable** on the HPCC: `logs/ results/`. The inputs in `cases/` are tiny and kept in the repo (`generate_cases.py` writes them;
`test_check_c2.py` checks `check_c2.py`'s Dollo against the hand answer).

Tree `(D,(C,(B,A)))`, four sites, rows A 1100, B 0110, C 0010, D 0001. By name the answer is 4 gains (none at the root), 1 loss, presence
A=2 B=2 C=1 D=1. If rows are sorted by name and handed to tips in Newick order, it is 3 printed gains (the root's is not printed), 2 losses,
D=2 C=2 B=1 A=1. `run.sbatch` runs `DolloParsimony` on each case; `check_c2.py` prints both predictions next to MALIN's numbers.

## Result (2026-11-30, second run of job 32605038's inputs, after the checker fix, 15 s)

| case | MALIN | verdict |
|---|---|---|
| `base` | presence D=2 C=2 B=1 A=1, 3 gains, 2 losses | **by position** |
| `shuffled` (row order changed) | identical to `base` | by position (row order ignored) |
| `phase` (presence coded 1-3) | identical to `base` | phase codes are not the cause |
| `renamed` (tips t1..t4 in leaf order) | correct (4 gains, 1 loss, A/t4=2 ...) | consistent with either, as the names now sort in leaf order |
| `rotated` (leaf order A,B,C,D) | correct | cannot tell (leaf order equals sorted order) |
| `tie` (E0 D1 C1 B? A0) | default and `-ambiguous 0.25`: gain on n2, loss charged to tip A; `-ambiguous 0`: column dropped | same tie placement as `score_dollo` |

**MALIN's `DolloParsimony` command line pairs the i-th tip in Newick order with the i-th taxon name in alphabetical order.** (Found
by reading the jar's bytecode, Fable review; confirmed here.) Consequence: a table scored with real taxon names gives wrong per-branch
numbers unless the names already sort in tree order. It explains C1 (nine fungi) and very probably the parked B1 likelihood mismatch.
The earlier agreements (V1 against the guide p. 27, L1 against MALIN's printed fits) compared with numbers MALIN printed itself and
stay valid.

Workaround: rename tips to sort in leaf order (`t01_...`) in both files before using MALIN's CLI. Not yet checked: the GUI.
