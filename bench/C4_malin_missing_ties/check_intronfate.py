#!/usr/bin/env python3
"""Compare intronfate's per-site Dollo losses (dollo_sites.tsv from a matrix built from all patterns, one site per pattern in
run_patterns.patterns() order) with the reference. Usage: check_intronfate.py dollo_sites.tsv"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from run_patterns import patterns, NAMES, TREE
from ref_dollo import min_losses

pats = list(patterns())
rows = [l.rstrip("\n").split("\t") for l in open(sys.argv[1])][1:]
loss = {int(r[1]): int(r[6]) for r in rows}
bad = [(p, loss.get(i), min_losses(TREE, dict(zip(NAMES, p)))) for i, p in enumerate(pats) if loss.get(i) != min_losses(TREE, dict(zip(NAMES, p)))]
print(f"intronfate vs reference (? free): {len(pats) - len(bad)} of {len(pats)} patterns agree")
for b in bad[:20]:
    print("  differs:", *b)
