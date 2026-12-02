#!/usr/bin/env python3
"""Compare MALIN `DolloParsimony` output with classic Dollo computed by name and by position.

  check_c2.py TREE TABLE MALIN_OUT      (0/1 or phase-coded table without '?')

Prints, for the three sources, total gains, total losses and presence per tip; the verdict says which mapping MALIN's numbers follow.
By position = rows sorted by taxon name are given to the tips in Newick leaf order (the hypothesis under test).
"""
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def parse(newick):
    """({node: tips}, {child: parent}, leaf order). Internal nodes must be labelled."""
    s = newick.strip().rstrip(";")
    pos, tips_of, parent = 0, {}, {}
    leaves = []

    def node():
        nonlocal pos
        kids = []
        if s[pos] == "(":
            pos += 1
            kids.append(node())
            while s[pos] == ",":
                pos += 1
                kids.append(node())
            pos += 1
        name = re.match(r"[^,():;]*", s[pos:]).group(0).strip()
        pos += len(name)
        if not kids:
            leaves.append(name)
        t = frozenset([name]) if not kids else frozenset().union(*(tips_of[k] for k in kids))
        tips_of[name] = t
        for k in kids:
            parent[k] = name
        return name

    node()
    return tips_of, parent, leaves


def dollo(tips_of, parent, columns):
    """columns: list of sets of carrier tip names. Returns (gains not at the root, losses, presence per tip)."""
    gains = losses = 0
    pres = {}
    root = next(n for n in tips_of if n not in parent)
    for carriers in columns:
        if not carriers:
            continue
        for t in carriers:
            pres[t] = pres.get(t, 0) + 1
        mrca = min((n for n, t in tips_of.items() if carriers <= t), key=lambda n: len(tips_of[n]))
        if mrca != root:  # MALIN's output has no root branch, so a gain at the root is not printed
            gains += 1
        for v, p in parent.items():
            if tips_of[v] <= tips_of[mrca] and v != mrca and not (tips_of[v] & carriers) and (tips_of[p] & carriers):
                losses += 1
    return gains, losses, pres


def read_table(path):
    rows = {}
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        name, states = line.rstrip("\n").split("\t")
        rows[name] = states
    return rows


def columns_from(rows_by_tip):
    n = len(next(iter(rows_by_tip.values())))
    return [{t for t, r in rows_by_tip.items() if r[i] not in "0?"} for i in range(n)]


def read_malin(path):
    pres, gains, losses, sect = {}, 0.0, 0.0, None
    for line in open(path):
        if line.startswith("# Node"):
            sect = "node"
        elif line.startswith("# Branch"):
            sect = "branch"
        elif line.startswith("#"):
            continue
        elif line.strip() and sect:
            f = line.split()
            if sect == "node":
                pres[f[0]] = int(f[1])
            else:
                gains += float(f[1])
                losses += float(f[2])
    return gains, losses, pres


def main(tree_path, table_path, malin_path):
    tips_of, parent, leaves = parse(open(tree_path).read())
    rows = read_table(table_path)
    by_name = dollo(tips_of, parent, columns_from(rows))
    sorted_names = sorted(rows)
    by_pos = dollo(tips_of, parent, columns_from({tip: rows[nm] for tip, nm in zip(leaves, sorted_names)}))
    mg, ml, mp = read_malin(malin_path)
    mp = {t: mp.get(t, 0) for t in leaves}
    show = lambda g, l, p: f"gains {g:g} losses {l:g} presence " + " ".join(f"{t}={p.get(t, 0)}" for t in leaves)
    print("by name    :", show(*by_name))
    print("by position:", show(*by_pos))
    print("MALIN      :", show(mg, ml, mp))
    ok_name = (mg, ml, mp) == (by_name[0], by_name[1], {t: by_name[2].get(t, 0) for t in leaves})
    ok_pos = (mg, ml, mp) == (by_pos[0], by_pos[1], {t: by_pos[2].get(t, 0) for t in leaves})
    verdict = "BY NAME" if ok_name and not ok_pos else "BY POSITION" if ok_pos and not ok_name else "BOTH (cannot tell)" if ok_name else "NEITHER"
    print("verdict    :", verdict)
    return verdict


if __name__ == "__main__":
    main(*sys.argv[1:4])
