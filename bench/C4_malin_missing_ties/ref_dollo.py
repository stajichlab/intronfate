#!/usr/bin/env python3
"""Reference Dollo on tiny trees, written independently of intronfate.

A tree is a nested tuple: a str is a tip, (name, [children]) an internal node. A column is {tip: '0'|'1'|'?'}.
`min_losses(tree, col)`: gain at the MRCA of the carriers, then the cheapest irreversible present->lost assignment below it; '?' tips
are free (the minimum over both states). `missing_as_absent` scores the same column with every '?' set to '0'.
"""
INF = 10**9


def tips(t):
    return [t] if isinstance(t, str) else [x for c in t[1] for x in tips(c)]


def mrca(t, carriers):
    if isinstance(t, str):
        return t if carriers == {t} else None
    for c in t[1]:
        if carriers <= set(tips(c)):
            return mrca(c, carriers)
    return t


def cost(t, col):
    """(cost if present at t, cost if lost at t) below the gain. A loss is charged once, on the branch where present turns to lost."""
    if isinstance(t, str):
        s = col[t]
        return (0 if s in "1?" else INF, 0 if s in "0?" else INF)
    kids = [cost(c, col) for c in t[1]]
    present = sum(min(p, l + 1) for p, l in kids)
    lost = sum(l for _, l in kids)
    return (present, lost)


def min_losses(tree, col):
    carriers = {k for k, v in col.items() if v == "1"}
    if not carriers:
        return 0
    g = mrca(tree, carriers)
    return cost(g, col)[0] if not isinstance(g, str) else 0


def missing_as_absent(tree, col):
    return min_losses(tree, {k: ("0" if v == "?" else v) for k, v in col.items()})
