import os, sys, unittest
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ref_dollo import min_losses, missing_as_absent

T = ("r", [("a", ["t1", "t2"]), ("d", [("b", ["t3", "t4"]), ("c", ["t5", "t6"])])])


def col(s):
    return dict(zip(["t1", "t2", "t3", "t4", "t5", "t6"], s))


class Ref(unittest.TestCase):
    def test_clade_has_no_loss(self):
        self.assertEqual(min_losses(T, col("110000")), 0)

    def test_scattered_carriers_cost_losses(self):
        self.assertEqual(min_losses(T, col("101010")), 3)  # gain at the root; lost in t2, t4, t6

    def test_missing_tip_inside_carriers_is_free(self):
        # t3 and t5 carry, so the gain is at d. t4 missing: b stays present (free t4); only t6 is lost. As absent, t4 is lost too.
        self.assertEqual(min_losses(T, col("001?10")), 1)
        self.assertEqual(missing_as_absent(T, col("001?10")), 2)

    def test_no_carrier_no_loss(self):
        self.assertEqual(min_losses(T, col("0?0000")), 0)


if __name__ == "__main__":
    unittest.main()
