#!/usr/bin/env python3
"""Rename taxa so MALIN's command-line programs pair table rows with the right tips.

MALIN's CLI (DolloParsimony, calculateRASRates, computeRASPosteriors) does not match table rows to tree tips by name: it sorts the
table's taxon names alphabetically and gives the i-th name to the i-th tip in Newick order (bench/C2_malin_cli_order shows this on a
four-taxon table). This script renames every taxon to `t<NN>_<name>`, numbered in the tree's leaf order, so that alphabetical order
and leaf order agree; the original name stays in the suffix and in a map file.

  malin_safe_names.py --table T --tree TREE --out-table T2 --out-tree TREE2 --map MAP

Every tree tip must be a row of the table and every row a tip (an extra row would shift the pairing); otherwise it stops. The tree
is copied with its internal labels and branch lengths. Taxa are renamed on `#ORGANISM name label` lines and on data rows.
`--map` is a two-column TSV: new name, old name (read by bench/C1_branch_methods/compare_branches.py `--rename-map`).
"""
import argparse
import re
import sys

TIP = re.compile(r"(?<=[(,])(\s*)([^,():;\s]+)")


def leaf_order(newick):
    return [m.group(2) for m in TIP.finditer(newick)]


def rename(table_text, tree_text):
    tips = leaf_order(tree_text)
    rows = [l.split(None, 1)[0] for l in table_text.splitlines() if l.strip() and not l.startswith("#")]
    if sorted(rows) != sorted(tips):
        raise SystemExit(f"table rows and tree tips differ: only in table {sorted(set(rows) - set(tips))}, only in tree {sorted(set(tips) - set(rows))}")
    if len(set(tips)) != len(tips):
        raise SystemExit("duplicate tip names in the tree")
    width = max(2, len(str(len(tips))))
    new = {old: f"t{i + 1:0{width}d}-{old}" for i, old in enumerate(tips)}
    assert sorted(new.values()) == [new[t] for t in tips], "renamed names must sort in leaf order"
    tree2 = TIP.sub(lambda m: m.group(1) + new[m.group(2)], tree_text)
    out = []
    for line in table_text.splitlines():
        if line.startswith("#ORGANISM"):
            head, name, *rest = line.split(None, 2)
            out.append(" ".join([head, new[name]] + rest))
        elif line.strip() and not line.startswith("#"):
            name, states = line.split(None, 1)
            out.append(f"{new[name]}\t{states}")
        else:
            out.append(line)
    return "\n".join(out) + "\n", tree2, new


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for a in ("--table", "--tree", "--out-table", "--out-tree", "--map"):
        ap.add_argument(a, required=True)
    a = ap.parse_args(argv)
    t2, tr2, new = rename(open(a.table).read(), open(a.tree).read())
    open(a.out_table, "w").write(t2)
    open(a.out_tree, "w").write(tr2)
    open(a.map, "w").write("".join(f"{v}\t{k}\n" for k, v in new.items()))
    print(f"renamed {len(new)} taxa; first {next(iter(new.values()))}, last {list(new.values())[-1]}", file=sys.stderr)


if __name__ == "__main__":
    main()
