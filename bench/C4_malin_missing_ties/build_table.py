#!/usr/bin/env python3
"""Write one MALIN table (a site per pattern, phase-less) and the tree for intronfate: build_table.py OUTDIR"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from run_patterns import patterns, NAMES, NWK
d = sys.argv[1]; os.makedirs(d, exist_ok=True)
P = list(patterns())
open(f"{d}/all.table", "w").write("".join(f"#ORGANISM {n} {n}\n" for n in NAMES) + "".join(f"{n}\t{''.join(p[i] for p in P)}\n" for i, n in enumerate(NAMES)))
open(f"{d}/tree.nwk", "w").write(NWK + "\n")
