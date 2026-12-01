#!/usr/bin/env python3
"""Per-branch gains and losses from several methods in one table, keyed by the set of tips below the branch.

Inputs (all optional except --tree): the labelled tree MALIN read (internal nodes named n1, n2, ...; see
../B1_malin_timing/label_internal_nodes.py), MALIN's `DolloParsimony` output, and `intronfate score` output folders.

  compare_branches.py --tree tree.labelled.nwk --malin malin_dollo.out \
      --dollo all=DIR1 --dollo min2=DIR2 --lik DIR3 > branches.tsv

Columns: tips, then `<label>_gains <label>_losses` per source. `intronfate` gives `dollo_branches.tsv` (gains/losses) and
`likelihood_branches.tsv` (expected_gains/expected_losses); MALIN prints `# Branch gain loss` lines. The root has no branch in MALIN's
output (blank there). Prints totals and the correlation of losses with MALIN to stderr.
"""
import argparse
import math
import re
import sys


def parse_newick(s):
    """Return {node_name: frozenset(tips)} for a Newick whose internal nodes are labelled; the root gets the name 'root'."""
    s = s.strip().rstrip(";")
    pos = 0
    out = {}

    def node():
        nonlocal pos
        kids = []
        if s[pos] == "(":
            pos += 1
            kids.append(node())
            while s[pos] == ",":
                pos += 1
                kids.append(node())
            assert s[pos] == ")", f"bad Newick near {s[pos:pos+20]!r}"
            pos += 1
        m = re.match(r"[^,():;]*", s[pos:])
        name = m.group(0)
        pos += len(name)
        if pos < len(s) and s[pos] == ":":
            pos += 1
            pos += len(re.match(r"[^,():;]*", s[pos:]).group(0))
        tips = frozenset([name]) if not kids else frozenset().union(*(k[1] for k in kids))
        if name:
            out[name] = tips
        return name, tips

    _, tips = node()
    out.setdefault("root", tips)
    return out


def read_malin_branches(path):
    rows, on = {}, False
    for line in open(path):
        if line.startswith("# Branch"):
            on = True
            continue
        if on and line.strip() and not line.startswith("#"):
            f = line.split()
            rows[f[0]] = (float(f[1]), float(f[2]))
    return rows


def read_tsv(path):
    lines = [l.rstrip("\n").split("\t") for l in open(path) if l.strip()]
    head = lines[0]
    return [dict(zip(head, r)) for r in lines[1:]]


def corr(a, b):
    n = len(a)
    if n < 3:
        return float("nan")
    ma, mb = sum(a) / n, sum(b) / n
    sa = math.sqrt(sum((x - ma) ** 2 for x in a))
    sb = math.sqrt(sum((y - mb) ** 2 for y in b))
    return sum((x - ma) * (y - mb) for x, y in zip(a, b)) / (sa * sb) if sa and sb else float("nan")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tree", required=True)
    ap.add_argument("--malin")
    ap.add_argument("--dollo", action="append", default=[], metavar="LABEL=DIR")
    ap.add_argument("--lik", action="append", default=[], metavar="LABEL=DIR")
    ap.add_argument("--rename-map", metavar="FILE", help="TSV new<TAB>old from scripts/malin_safe_names.py: --tree and MALIN's output use the new names")
    a = ap.parse_args(argv)

    names = parse_newick(open(a.tree).read())
    if a.rename_map:
        old = dict(line.rstrip("\n").split("\t") for line in open(a.rename_map) if line.strip())
        names = {n: frozenset(old[t] for t in tips) for n, tips in names.items()}
    key = lambda tips: ",".join(sorted(tips))
    cols = {}  # label -> {tipkey: (gains, losses)}
    if a.malin:
        m = read_malin_branches(a.malin)
        cols["malin"] = {key(names[n]): v for n, v in m.items() if n in names}
        lost = [n for n in m if n not in names]
        if lost:
            print(f"warning: MALIN branches not found in the tree: {lost}", file=sys.stderr)
    for spec in a.dollo:
        label, d = spec.split("=", 1)
        cols[f"dollo_{label}"] = {
            ",".join(sorted(r["tips"].split(","))): (float(r["gains"]), float(r["losses"]))
            for r in read_tsv(f"{d}/dollo_branches.tsv")
        }
    for spec in a.lik:
        label, d = spec.split("=", 1)
        cols[f"ml_{label}"] = {
            ",".join(sorted(r["tips"].split(","))): (float(r["expected_gains"]), float(r["expected_losses"]))
            for r in read_tsv(f"{d}/likelihood_branches.tsv")
        }
    allkeys = sorted({k for c in cols.values() for k in c}, key=lambda k: (-len(k.split(",")), k))
    labels = list(cols)
    print("\t".join(["tips"] + [f"{l}_{x}" for l in labels for x in ("gains", "losses")]))
    for k in allkeys:
        cells = []
        for l in labels:
            g = cols[l].get(k)
            cells += ["", ""] if g is None else [f"{g[0]:.1f}", f"{g[1]:.1f}"]
        print("\t".join([k] + cells))
    root = max(allkeys, key=lambda k: len(k.split(",")))  # the root branch: MALIN does not print it, so totals are also given without it
    for l in labels:
        rest = {k: v for k, v in cols[l].items() if k != root}
        print(f"# {l}: gains {sum(v[0] for v in cols[l].values()):.1f}  losses {sum(v[1] for v in cols[l].values()):.1f}"
              f"   (without the root: gains {sum(v[0] for v in rest.values()):.1f}  losses {sum(v[1] for v in rest.values()):.1f})", file=sys.stderr)
    if "malin" in cols:
        for l in labels:
            if l != "malin":
                diffs = [abs(cols[l][k][i] - cols["malin"][k][i]) for k in cols["malin"] if k in cols[l] for i in (0, 1)]
                print(f"# {l} vs malin: largest per-branch difference {max(diffs):.1f} over {len(diffs) // 2} branches", file=sys.stderr)
    if "malin" in cols:
        for l in labels:
            if l == "malin":
                continue
            common = [k for k in cols["malin"] if k in cols[l]]
            for i, w in ((0, "gains"), (1, "losses")):
                r = corr([cols["malin"][k][i] for k in common], [cols[l][k][i] for k in common])
                print(f"# {l} vs malin {w}: r = {r:.3f} over {len(common)} shared branches", file=sys.stderr)


if __name__ == "__main__":
    main()
