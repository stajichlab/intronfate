#!/usr/bin/env python3
"""Fixture test: python3 -I test_check_c2.py (after generate_cases.py)"""
import os
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import check_c2 as c  # noqa: E402


class T(unittest.TestCase):
    def setUp(self):
        self.tips, self.parent, self.leaves = c.parse(open(f"{HERE}/cases/base.nwk").read())

    def test_hand_answer_by_name(self):
        rows = c.read_table(f"{HERE}/cases/base.table")
        g, l, p = c.dollo(self.tips, self.parent, c.columns_from(rows))
        self.assertEqual((g, l), (4, 1))  # no site is gained at the root
        self.assertEqual(p, {"A": 2, "B": 2, "C": 1, "D": 1})
        self.assertEqual(self.leaves, ["D", "C", "B", "A"])

    def test_by_position_answer(self):
        rows = c.read_table(f"{HERE}/cases/base.table")
        pos = {tip: rows[nm] for tip, nm in zip(self.leaves, sorted(rows))}
        g, l, p = c.dollo(self.tips, self.parent, c.columns_from(pos))
        self.assertEqual((g, l), (3, 2))  # site 2 (carriers D,C) is gained at the root: not counted
        self.assertEqual(p, {"D": 2, "C": 2, "B": 1, "A": 1})

    def test_phase_codes_same_as_01(self):
        a = c.columns_from(c.read_table(f"{HERE}/cases/phase.table"))
        b = c.columns_from(c.read_table(f"{HERE}/cases/base.table"))
        self.assertEqual(a, b)


if __name__ == "__main__":
    unittest.main()
