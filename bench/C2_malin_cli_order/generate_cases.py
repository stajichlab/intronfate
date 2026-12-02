#!/usr/bin/env python3
"""Write the tiny MALIN input files of C2 into cases/<name>.{table,nwk}. Run: python3 -I generate_cases.py

Tree T = (D,(C,(B,A))). Four sites, 0/1 table. By name the correct classic Dollo answer is: gains 4, losses 1 (on tip A),
tip presence A=2 B=2 C=1 D=1. If MALIN pairs table rows with tips by position after sorting the table's names (A,B,C,D),
tips in Newick order D,C,B,A get the rows of A,B,C,D: tip presence D=2 C=2 B=1 A=1, gains 4, losses 2.
"""
import os

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cases")
ROWS = {"A": "1100", "B": "0110", "C": "0010", "D": "0001"}
TREE = "(D,(C,(B,A)n1)n2)n3;"


def table(rows, order=None):
    names = order or list(rows)
    return "".join(f"#ORGANISM {n} {n}\n" for n in names) + "".join(f"{n}\t{rows[n]}\n" for n in names)


def write(name, tbl, tree):
    open(f"{OUT}/{name}.table", "w").write(tbl)
    open(f"{OUT}/{name}.nwk", "w").write(tree + "\n")


os.makedirs(OUT, exist_ok=True)
write("base", table(ROWS), TREE)
# a. tips renamed t1..t4 in Newick leaf order (D,C,B,A): names now sort in leaf order
ren = {"D": "t1", "C": "t2", "B": "t3", "A": "t4"}
write("renamed", table({ren[k]: v for k, v in ROWS.items()}), "(t1,(t2,(t3,t4)n1)n2)n3;")
# b. rows shuffled: nothing should change if names are what pairs rows with tips
write("shuffled", table(ROWS, ["C", "A", "D", "B"]), TREE)
# c. the same tree rotated (same topology and tip names, different leaf order)
write("rotated", table(ROWS), "(((A,B)n1,C)n2,D)n3;")
# 2. phase codes 1-3 for presence instead of 1 (expect the same answer as base)
phase = {"A": "3100", "B": "0120", "C": "0020", "D": "0001"}
write("phase", table(phase), TREE)
# 3. missing data: one site, tree (E,(D,(C,(B,A)))): E0 D1 C1 B? A0
write("tie", table({"A": "0", "B": "?", "C": "1", "D": "1", "E": "0"}), "(E,(D,(C,(B,A)n1)n2)n3)n4;")
print("wrote", sorted(os.listdir(OUT)))
