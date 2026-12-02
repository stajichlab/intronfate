#!/usr/bin/env python3
"""Compare the fitted outputs of the B4 modes against the default EM run, per cell.

Usage: compare.py RESULTS_DIR   (reads RESULTS_DIR/data_<T>_<S>/o_<mode>/{likelihood_branches,summary_score}.tsv)

Prints a Markdown table. For `bfgs` and `em_bound`/`bfgs_bound`: change of lnL and the largest change of a branch probability against
`em` (branches flagged `fixed` are skipped), and how many branches have gain above loss in that run. For `k2_min2`: the same against
`k1_min2` (the same filtered data, one-carrier likelihood), plus the expected number of unseen positions in each.
"""
import csv
import glob
import os
import sys

PAIRS = {"bfgs": "em", "em_bound": "em", "bfgs_bound": "em", "k2_min2": "k1_min2"}


def table(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def summary(path):
    d = {}
    with open(path) as fh:
        for line in fh:
            k, _, v = line.rstrip("\n").partition("\t")
            d[k] = v
    return d


def load(d):
    return {"branches": table(os.path.join(d, "likelihood_branches.tsv")), "summary": summary(os.path.join(d, "summary_score.tsv"))}


def free_rows(run):
    return {r["branch"]: r for r in run["branches"] if r.get("fixed", "no") in ("no", "")}


def compare(ref, run):
    """(d lnL, max d gain, max d loss, branches with gain > loss in `run`, expected unseen in ref, in run)."""
    a, b = free_rows(ref), free_rows(run)
    common = [k for k in a if k in b]
    dg = max((abs(float(a[k]["gain_prob"]) - float(b[k]["gain_prob"])) for k in common), default=0.0)
    dl = max((abs(float(a[k]["loss_prob"]) - float(b[k]["loss_prob"])) for k in common), default=0.0)
    over = sum(1 for k in b if float(b[k]["gain_prob"]) > float(b[k]["loss_prob"]) + 1e-9)
    dll = float(run["summary"]["ml_log_likelihood"]) - float(ref["summary"]["ml_log_likelihood"])
    unseen = lambda r: float(r["summary"].get("ml_unobserved_positions", "nan"))
    return dll, dg, dl, over, unseen(ref), unseen(run)


def main(results):
    print("| cell | mode | vs | d lnL | max d gain prob | max d loss prob | branches gain > loss | unseen (ref) | unseen (mode) |")
    print("|---|---|---|---|---|---|---|---|---|")
    for cell in sorted(glob.glob(os.path.join(results, "data_*"))):
        name = os.path.basename(cell)[5:].replace("_", " x ")
        for mode, ref_mode in PAIRS.items():
            r, m = os.path.join(cell, "o_" + ref_mode), os.path.join(cell, "o_" + mode)
            if not (os.path.isdir(r) and os.path.isdir(m)):
                continue
            v = compare(load(r), load(m))
            print(f"| {name} | {mode} | {ref_mode} | {v[0]:.4f} | {v[1]:.5f} | {v[2]:.5f} | {v[3]} | {v[4]:.1f} | {v[5]:.1f} |")


if __name__ == "__main__":
    main(sys.argv[1])
