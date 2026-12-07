import io
import math
import os
import sys
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from interlab.cli import main, synth  # noqa: E402
from interlab.core import (by_material, cochran, cochran_critical, grubbs, grubbs_critical, horwitz_sd,  # noqa: E402
                           precision, read_results)
from interlab.dist import betainc, f_ppf, t_cdf, t_ppf  # noqa: E402


class Distributions(unittest.TestCase):
    def test_t_quantiles_match_tables(self):
        self.assertAlmostEqual(t_ppf(0.975, 10), 2.228, places=3)
        self.assertAlmostEqual(t_ppf(0.99, 6), 3.143, places=3)
        self.assertAlmostEqual(t_ppf(0.95, 1), 6.314, places=3)
        self.assertAlmostEqual(t_ppf(0.025, 10), -2.228, places=3)

    def test_f_quantiles_match_tables(self):
        self.assertAlmostEqual(f_ppf(0.95, 2, 10), 4.103, places=3)
        self.assertAlmostEqual(f_ppf(0.99, 1, 4), 21.198, places=2)

    def test_cdf_round_trip_and_symmetry(self):
        self.assertAlmostEqual(t_cdf(t_ppf(0.9, 7), 7), 0.9, places=9)
        self.assertAlmostEqual(t_cdf(0.0, 5), 0.5, places=12)
        self.assertAlmostEqual(betainc(2, 3, 0.4) + betainc(3, 2, 0.6), 1.0, places=12)


class Criticals(unittest.TestCase):
    def test_cochran_critical_values_match_iso_table(self):
        self.assertAlmostEqual(cochran_critical(5, 2, 0.05), 0.841, places=3)
        self.assertAlmostEqual(cochran_critical(5, 2, 0.01), 0.928, places=3)
        self.assertAlmostEqual(cochran_critical(10, 3, 0.05), 0.445, places=3)

    def test_grubbs_critical_values_match_iso_table(self):
        self.assertAlmostEqual(grubbs_critical(10, 0.05), 2.290, places=3)
        self.assertAlmostEqual(grubbs_critical(10, 0.01), 2.482, places=3)
        self.assertAlmostEqual(grubbs_critical(3, 0.05), 1.154, places=3)   # tables print 1.155


class PrecisionTests(unittest.TestCase):
    def test_balanced_design_by_hand(self):
        # three laboratories, two replicates
        cells = {"A": [10.0, 12.0], "B": [14.0, 16.0], "C": [12.0, 12.0]}
        r = precision(cells, "m", "ppb")
        self.assertAlmostEqual(r.mean, 76.0 / 6)
        # within variances 2, 2, 0 -> s_r^2 = 4/3
        self.assertAlmostEqual(r.s_r ** 2, 4.0 / 3)
        # lab means 11, 15, 12 -> variance 13/3 ; s_L^2 = 13/3 - (4/3)/2
        self.assertAlmostEqual(r.s_L ** 2, 13.0 / 3 - 2.0 / 3)
        self.assertAlmostEqual(r.s_R ** 2, r.s_L ** 2 + r.s_r ** 2)
        self.assertAlmostEqual(r.r_limit, 2.8 * r.s_r)
        self.assertTrue(r.balanced)

    def test_general_formula_equals_balanced_formula(self):
        cells = {"A": [5.1, 5.3, 4.9], "B": [5.8, 6.0, 6.1], "C": [4.4, 4.6, 4.5], "D": [5.0, 5.2, 5.1]}
        r = precision(cells)
        n = 3
        means = [sum(v) / n for v in cells.values()]
        g = sum(means) / 4
        s_xbar2 = sum((m - g) ** 2 for m in means) / 3
        self.assertAlmostEqual(r.s_L ** 2, s_xbar2 - r.s_r ** 2 / n)

    def test_unbalanced_design_is_accepted_and_noted(self):
        r = precision({"A": [10, 11], "B": [12, 13, 12.5], "C": [9.5]})
        self.assertFalse(r.balanced)
        self.assertEqual(r.results, 6)
        self.assertTrue(any("unequal" in n for n in r.notes))

    def test_negative_between_lab_variance_is_set_to_zero(self):
        r = precision({"A": [8, 12], "B": [12, 8], "C": [9, 11]})
        self.assertEqual(r.s_L, 0.0)
        self.assertAlmostEqual(r.s_R, r.s_r)

    def test_horwitz_thompson(self):
        self.assertAlmostEqual(horwitz_sd(10.0, "ppb"), 2.2)                      # 22% below 120 ppb
        self.assertAlmostEqual(horwitz_sd(1.0, "ppm") / 1.0 * 100, 16.0, places=1)  # about 16% at 1 ppm
        self.assertAlmostEqual(horwitz_sd(50.0, "percent"), 0.01 * math.sqrt(0.5) / 0.01)
        with self.assertRaises(ValueError):
            horwitz_sd(-1.0)

    def test_too_few_laboratories(self):
        with self.assertRaises(ValueError):
            precision({"A": [1, 2]})


class OutlierTests(unittest.TestCase):
    def test_cochran_flags_the_noisy_laboratory(self):
        cells = {f"L{i}": [10.0, 10.2] for i in range(1, 8)}
        cells["L8"] = [7.0, 13.0]
        t = cochran(cells)
        self.assertEqual(t.lab, "L8")
        self.assertEqual(t.verdict, "outlier")

    def test_grubbs_flags_the_biased_laboratory(self):
        cells = {f"L{i}": [10.0 + 0.1 * i, 10.1 + 0.1 * i] for i in range(1, 8)}
        cells["L8"] = [16.0, 16.2]
        high, low = grubbs(cells)
        self.assertEqual(high.lab, "L8")
        self.assertEqual(high.verdict, "outlier")
        self.assertEqual(low.verdict, "accepted")

    def test_cochran_needs_equal_replicates(self):
        with self.assertRaises(ValueError):
            cochran({"A": [1, 2], "B": [1, 2, 3], "C": [2, 3]})


class CommandLine(unittest.TestCase):
    def test_synth_then_both_commands(self):
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "x.csv")
            with open(path, "w", encoding="utf-8") as fh:
                fh.write(synth(8, 2, [("m1", 10.0)], 3))
            groups = by_material(read_results(path))
            self.assertEqual(len(groups["m1"]), 8)
            out = io.StringIO()
            with redirect_stdout(out):
                self.assertEqual(main(["precision", path]), 0)
                self.assertEqual(main(["outliers", path]), 0)
            self.assertIn("HorRat", out.getvalue())
            self.assertIn("Grubbs", out.getvalue())

    def test_bad_file_gives_exit_code_2(self):
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "bad.csv")
            with open(path, "w", encoding="utf-8") as fh:
                fh.write("lab,material\nA,m\n")
            err = io.StringIO()
            with redirect_stderr(err):
                self.assertEqual(main(["precision", path]), 2)
            self.assertIn("columns", err.getvalue())


if __name__ == "__main__":
    unittest.main()
