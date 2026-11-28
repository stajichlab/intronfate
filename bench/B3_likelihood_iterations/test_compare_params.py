#!/usr/bin/env python3
"""Fixture test for compare_params.py. Run: python3 -I test_compare_params.py"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import compare_params as c


def run(gain, loss, fixed="no", eg="100", site="-1.0"):
    return {"branches": [{"branch": "A", "gain_prob": gain, "loss_prob": loss, "fixed": fixed}],
            "sites": [{"site": "1:0", "log_lik": site}], "summary": {"ml_expected_gains": eg, "ml_expected_losses": "50"}}


ref = run("0.10", "0.20")
v = c.compare(ref, run("0.11", "0.25", eg="101", site="-1.5"))
assert abs(v[0] - 0.01) < 1e-12 and abs(v[1] - 0.05) < 1e-12 and abs(v[2] - 0.01) < 1e-12 and v[3] == 0 and v[4] == 0.5
assert c.compare(ref, run("0.9", "0.9", fixed="yes"))[:2] == (0.0, 0.0)  # fixed branches are not compared
print("ok")
