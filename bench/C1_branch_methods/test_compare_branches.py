#!/usr/bin/env python3
"""Fixture test: python3 -I test_compare_branches.py"""
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import compare_branches as cb  # noqa: E402


class T(unittest.TestCase):
    def test_parse_newick(self):
        n = cb.parse_newick("(out,((a,(b,c)n1)n2,d)n3)n0;")
        self.assertEqual(n["n1"], frozenset("bc"))
        self.assertEqual(n["n3"], frozenset(["a", "b", "c", "d"]))
        self.assertEqual(n["root"], frozenset(["out", "a", "b", "c", "d"]))
        self.assertEqual(n["a"], frozenset("a"))

    def test_end_to_end(self):
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/t.nwk", "w").write("(out,((a,(b,c)n1)n2,d)n3)n0;\n")
            open(f"{d}/m.out", "w").write("# Branch\tgain\tloss\nout\t2\t0\nn1\t3\t1\na\t0\t4\n$bad\t1\t1\n")
            os.makedirs(f"{d}/x")
            open(f"{d}/x/dollo_branches.tsv", "w").write(
                "branch\tnode\tn_tips\tgains\tlosses\ttips\nn1\t5\t2\t3\t1\tc,b\nroot\t0\t5\t7\t0\tout,a,b,c,d\n")
            r = subprocess.run([sys.executable, "-I", f"{HERE}/compare_branches.py", "--tree", f"{d}/t.nwk", "--malin", f"{d}/m.out",
                                "--dollo", f"all={d}/x"], capture_output=True, text=True, check=True)
            rows = [l.split("\t") for l in r.stdout.strip().split("\n")]
            self.assertEqual(rows[0], ["tips", "malin_gains", "malin_losses", "dollo_all_gains", "dollo_all_losses"])
            by = {x[0]: x[1:] for x in rows[1:]}
            self.assertEqual(by["b,c"], ["3.0", "1.0", "3.0", "1.0"])  # tip order in intronfate's list does not matter
            self.assertEqual(by["a"], ["0.0", "4.0", "", ""])
            self.assertEqual(by["a,b,c,d,out"], ["", "", "7.0", "0.0"])  # the root: no MALIN branch
            self.assertIn("not found in the tree", r.stderr)

    def test_rename_map_restores_original_names(self):
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/t.nwk", "w").write("(t1_out,(t2_a,t3_b)n1)n0;\n")
            open(f"{d}/map.tsv", "w").write("t1_out\tout\nt2_a\ta\nt3_b\tb\n")
            open(f"{d}/m.out", "w").write("# Branch\tgain\tloss\nt2_a\t1\t0\nn1\t2\t3\n")
            os.makedirs(f"{d}/x")
            open(f"{d}/x/dollo_branches.tsv", "w").write(
                "branch\tnode\tn_tips\tgains\tlosses\ttips\na\t2\t1\t1\t0\ta\nroot\t0\t3\t9\t0\tout,a,b\nn1\t1\t2\t2\t3\ta,b\n")
            r = subprocess.run([sys.executable, "-I", f"{HERE}/compare_branches.py", "--tree", f"{d}/t.nwk", "--malin", f"{d}/m.out",
                                "--dollo", f"all={d}/x", "--rename-map", f"{d}/map.tsv"], capture_output=True, text=True, check=True)
            self.assertIn("a,b\t2.0\t3.0\t2.0\t3.0", r.stdout)
            self.assertIn("largest per-branch difference 0.0", r.stderr)
            self.assertIn("without the root: gains 3.0", r.stderr)  # dollo: 9 at root excluded, 1 + 2 left


if __name__ == "__main__":
    unittest.main()
