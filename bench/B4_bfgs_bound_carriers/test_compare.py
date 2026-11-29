#!/usr/bin/env python3
"""Fixture test of compare.py: two tiny runs with known differences. Run: python3 -I test_compare.py"""
import os
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import compare  # noqa: E402


def write(d, rows, lnl, unseen):
    os.makedirs(d)
    with open(os.path.join(d, "likelihood_branches.tsv"), "w") as fh:
        fh.write("branch\tgain_prob\tloss_prob\tfixed\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    with open(os.path.join(d, "summary_score.tsv"), "w") as fh:
        fh.write(f"ml_log_likelihood\t{lnl}\nml_unobserved_positions\t{unseen}\n")


with tempfile.TemporaryDirectory() as t:
    ref, run = os.path.join(t, "ref"), os.path.join(t, "run")
    write(ref, [("A", 0.10, 0.20, "no"), ("B", 0.30, 0.10, "no"), ("C", 0.5, 0.5, "fixed")], -100.0, 12.0)
    write(run, [("A", 0.25, 0.20, "no"), ("B", 0.10, 0.10, "no"), ("C", 0.9, 0.1, "fixed")], -103.5, 15.0)
    dll, dg, dl, over, u0, u1 = compare.compare(compare.load(ref), compare.load(run))
    assert abs(dll + 3.5) < 1e-12, dll
    assert abs(dg - 0.20) < 1e-12, dg  # branch B (0.30 -> 0.10); the fixed branch C is skipped
    assert abs(dl) < 1e-12, dl
    assert over == 1, over  # A (0.25 > 0.20); the fixed branch C (0.9 > 0.1) is not counted, B is equal
    assert (u0, u1) == (12.0, 15.0)
print("ok")
