#!/usr/bin/env python3
"""Compare fitted outputs of runs at different tolerances against the strictest (first) one, per cell.

Usage: compare_params.py RESULTS_DIR   (reads RESULTS_DIR/data_<T>_<S>/o_<tol>/{likelihood_branches,likelihood_sites,summary_score}.tsv)
Prints a Markdown table: max |d gain_prob|, max |d loss_prob| over branches (excluding branches flagged `fixed`), relative change in
total expected gains and losses, and max |d site log-lik|. Tolerances are ordered strictest first (smallest number).
"""
import csv
import glob
import os
import sys


def table(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def summary(path):
    d = {}
    for line in open(path):
        k, _, v = line.rstrip("\n").partition("\t")
        d[k] = v
    return d


def compare(ref, other):
    """ref, other: dicts with branches, sites, summary. Returns (max d gain, max d loss, rel d gains, rel d losses, max d site)."""
    rb = {r["branch"]: r for r in ref["branches"]}
    dg = dl = 0.0
    for r in other["branches"]:
        a = rb[r["branch"]]
        if a["fixed"] != "no" or r["fixed"] != "no":
            continue
        dg = max(dg, abs(float(r["gain_prob"]) - float(a["gain_prob"])))
        dl = max(dl, abs(float(r["loss_prob"]) - float(a["loss_prob"])))
    rs = {r["site"]: float(r["log_lik"]) for r in ref["sites"]}
    ds = max(abs(float(r["log_lik"]) - rs[r["site"]]) for r in other["sites"])
    rel = lambda k: abs(float(other["summary"][k]) - float(ref["summary"][k])) / max(abs(float(ref["summary"][k])), 1e-12)
    return dg, dl, rel("ml_expected_gains"), rel("ml_expected_losses"), ds


def load(d):
    return {"branches": table(os.path.join(d, "likelihood_branches.tsv")), "sites": table(os.path.join(d, "likelihood_sites.tsv")),
            "summary": summary(os.path.join(d, "summary_score.tsv"))}


def main(results):
    print("| cell | tol | max d gain prob | max d loss prob | rel d expected gains | rel d expected losses | max d site lnL |")
    print("|---|---|---|---|---|---|---|")
    for cell in sorted(glob.glob(os.path.join(results, "data_*"))):
        runs = sorted(glob.glob(os.path.join(cell, "o_*")), key=lambda p: float(os.path.basename(p)[2:]))
        runs = [r for r in runs if os.path.isdir(r)]
        if len(runs) < 2:
            continue
        ref = load(runs[0])
        name = os.path.basename(cell)[5:].replace("_", " x ")
        for r in runs[1:]:
            v = compare(ref, load(r))
            print(f"| {name} | {os.path.basename(r)[2:]} | {v[0]:.5f} | {v[1]:.5f} | {v[2]:.4f} | {v[3]:.4f} | {v[4]:.4f} |")


if __name__ == "__main__":
    main(sys.argv[1])
