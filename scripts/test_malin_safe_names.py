#!/usr/bin/env python3
"""Fixture tests for malin_safe_names.py: python3 -I scripts/test_malin_safe_names.py"""
import os
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import malin_safe_names as m  # noqa: E402

TREE = "(Spunctatus:0.1,(Mmucedo,(B,A)n1:0.2)n2)n3;"
TABLE = "#ORGANISM A Alpha\n#ORGANISM B B\n#ORGANISM Mmucedo M\n#ORGANISM Spunctatus S\nA\t1100\nB\t0110\nMmucedo\t0010\nSpunctatus\t0001\n#MAP x 1 4\n"


class T(unittest.TestCase):
    def test_leaf_order_ignores_internal_labels(self):
        self.assertEqual(m.leaf_order(TREE), ["Spunctatus", "Mmucedo", "B", "A"])

    def test_rename_sorts_in_leaf_order_and_keeps_everything_else(self):
        t2, tr2, new = m.rename(TABLE, TREE)
        self.assertEqual(tr2, "(t1-Spunctatus:0.1,(t2-Mmucedo,(t3-B,t4-A)n1:0.2)n2)n3;".replace("t1-", "t01-").replace("t2-", "t02-").replace("t3-", "t03-").replace("t4-", "t04-"))
        self.assertEqual(sorted(new.values()), [new[t] for t in m.leaf_order(TREE)])
        self.assertIn("#ORGANISM t04-A Alpha", t2)  # the label after the name is kept
        self.assertIn("t04-A\t1100", t2)
        self.assertIn("#MAP x 1 4", t2)

    def test_mismatched_taxa_stop(self):
        with self.assertRaises(SystemExit):
            m.rename(TABLE + "Extra\t1111\n", TREE)

    def test_twelve_taxa_use_two_digits_so_t10_does_not_sort_before_t2(self):
        tree = "(" + ",".join(f"x{i}" for i in range(12)) + ");"
        table = "".join(f"x{i}\t1\n" for i in range(12))
        _, _, new = m.rename(table, tree)
        self.assertEqual(new["x9"], "t10-x9")
        self.assertEqual(new["x0"], "t01-x0")


if __name__ == "__main__":
    unittest.main()
