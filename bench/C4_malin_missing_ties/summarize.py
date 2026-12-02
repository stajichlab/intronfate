#!/usr/bin/env python3
"""Summarise run_patterns.py output (stdin): who MALIN's loss counts follow when a '?' is present."""
import sys
rows = [l.rstrip("\n").split("\t") for l in sys.stdin if not l.startswith("pattern")]
n = {"complete": 0, "q": 0}
kinds = {}
for p, m, f, a in rows:
    q = "?" in p
    n["q" if q else "complete"] += 1
    if m == "None":
        k = "dropped"
    else:
        k = ("=free" if m == f else "") + ("=absent" if m == a else "") or "neither"
        if f == a:
            k = "same-both" if m == f else "neither"
    kinds.setdefault(("q" if q else "complete", k), []).append(p)
for (g, k), v in sorted(kinds.items()):
    print(f"{g:9s} {k:10s} {len(v):4d}  e.g. {' '.join(v[:6])}")
