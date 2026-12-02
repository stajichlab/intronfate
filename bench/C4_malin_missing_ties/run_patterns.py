#!/usr/bin/env python3
"""C4: every 0/1 column with at most one '?' on a 6-tip tree, one MALIN DolloParsimony run each; compare total losses with the
reference (ref_dollo.py): '?' free, and '?' as absent. Usage: run_patterns.py MALIN_JAR OUTDIR [extra MALIN options...]"""
import itertools, os, re, subprocess, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ref_dollo import min_losses, missing_as_absent

NAMES = ["t1", "t2", "t3", "t4", "t5", "t6"]
NWK = "((t1,t2)a,((t3,t4)b,(t5,t6)c)d)r;"
TREE = ("r", [("a", ["t1", "t2"]), ("d", [("b", ["t3", "t4"]), ("c", ["t5", "t6"])])])


def patterns():
    for s in itertools.product("01?", repeat=6):
        if s.count("?") <= 1 and "1" in s:
            yield "".join(s)


def malin_losses(out):
    """Sum of the loss column of '# Parsimony changes on branches' (root is not printed)."""
    sec = out.split("Parsimony changes on branches")[1]
    return sum(int(l.split("\t")[2]) for l in sec.splitlines() if l and not l.startswith("#") and l.count("\t") == 2)


def main(jar, outdir, *opts):
    os.makedirs(outdir, exist_ok=True)
    open(f"{outdir}/tree.nwk", "w").write(NWK + "\n")
    rows = []
    for p in patterns():
        tab = "".join(f"#ORGANISM {n} {n}\n" for n in NAMES) + "".join(f"{n}\t{c}\n" for n, c in zip(NAMES, p))
        open(f"{outdir}/case.table", "w").write(tab)
        r = subprocess.run(["java", "-Xmx512m", "-cp", jar, "ca.umontreal.iro.evolution.introns.DolloParsimony", *opts,
                            f"{outdir}/case.table", f"{outdir}/tree.nwk"], capture_output=True, text=True)
        col = dict(zip(NAMES, p))
        try:
            m = malin_losses(r.stdout)
        except IndexError:
            m = None  # site dropped by MALIN
        rows.append((p, m, min_losses(TREE, col), missing_as_absent(TREE, col)))
    return rows


if __name__ == "__main__":
    rows = main(sys.argv[1], sys.argv[2], *sys.argv[3:])
    print("pattern\tmalin\tref_free\tref_absent")
    for r in rows:
        print("\t".join(str(x) for x in r))
