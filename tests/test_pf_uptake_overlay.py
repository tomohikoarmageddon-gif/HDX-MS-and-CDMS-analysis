"""Numerical/model checks for the new standalone PF overlays."""
import csv
import tempfile
import unittest
from unittest.mock import patch
from dataclasses import replace
from pathlib import Path

import pf_uptake_overlay as p
import numpy as np
from hdxrate import k_int_from_sequence


class PFModelTests(unittest.TestCase):
    def setUp(self):
        self.config = p.Config(ph=7, temperature_c=25, d_fraction=.9)

    def test_rates_match_hdxrate_and_internal_context(self):
        seq = "IFGKQGSEKTNVDIEKVMIT"
        rates, mask = p.intrinsic_rates(seq, self.config)
        reference = k_int_from_sequence("A" + seq + "A", 298.15, 7,
                                        d_percentage=90, ph_correction=True)[1:-1]
        np.testing.assert_allclose(rates, reference)
        # Different flanking residues change excluded first-residue rates only.
        alternative = k_int_from_sequence("W" + seq + "G", 298.15, 7,
                                          d_percentage=90, ph_correction=True)[1:-1]
        np.testing.assert_allclose(rates[mask], alternative[mask])
        self.assertEqual(mask.sum(), 18)

    def test_pf_slows_curve_and_plateau_counts_amides(self):
        rates = np.array([2., 3., 4., 0.])
        mask = np.array([False, True, True, False])
        result = p.theoretical_uptake([0, .1, 1e9], rates, mask, 10, .9)
        self.assertEqual(result[0], 0)
        self.assertAlmostEqual(result[-1], 1.8)
        self.assertAlmostEqual(result[1], .9 * (2 - np.exp(-.03) - np.exp(-.04)))
        faster = p.theoretical_uptake([.1], rates, mask, 1, .9)
        self.assertGreater(faster[0], result[1])

    def test_proline_and_n_terminal_exclusion(self):
        _, mask = p.intrinsic_rates("PAPAP", self.config)
        np.testing.assert_array_equal(mask, [False, False, False, True, False])

    def test_pd_is_not_corrected_twice(self):
        a, mask = p.intrinsic_rates("ADEHA", self.config)
        b, _ = p.intrinsic_rates("ADEHA", replace(self.config, ph=7.36, ph_is_pd=True))
        np.testing.assert_allclose(a[mask], b[mask])

    def test_each_source_uses_own_full_d(self):
        wt = p.PeptideRow("WT.csv", "NaCl", "VP1", 1, 5, "AAAAA", "2", 3, 2., {60: [1.]})
        mutant = replace(wt, source="mutant.csv", full_d=1.)
        self.assertEqual(p.scale_factors(wt, 3, self.config), (1.5, 1.))
        self.assertEqual(p.scale_factors(mutant, 3, self.config), (3., 1.))
        raw = replace(self.config, mode="raw")
        self.assertEqual(p.scale_factors(wt, 3, raw), (1., 2. / 3))
        full = replace(self.config, mode="full-d", full_d_d_fraction=.9)
        self.assertAlmostEqual(p.scale_factors(wt, 3, full)[1], 100 / 2.7)
        with self.assertRaises(ValueError):
            p.scale_factors(replace(wt, full_d=None), 3, self.config)

    def test_input_columns_and_charge_baselines_are_preserved(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "sample.csv"
            with path.open("w", newline="") as handle:
                csv.writer(handle).writerows([
                    [""] * 8 + ["60s", "60s", "Full-D", "Full-D"],
                    ["State", "Protein", "Start", "End", "Sequence", "Search RT", "Charge", "Max D"] + ["#D"] * 4,
                    ["NaCl", "VP1", 1, 5, "AAAAA", 0, 2, 3, 1, 1.2, 2, 2.2],
                    ["CaCl2", "VP1", 1, 5, "AAAAA", 0, 3, 3, .5, .7, 1, 1.2]])
            rows = p.read_csv(path)
            self.assertEqual(rows[0].measurements, {60.: [1., 1.2]})
            self.assertEqual(rows[0].full_d, 2.1)
            self.assertEqual(rows[1].full_d, 1.1)
            self.assertEqual(rows[1].charge, "3")

    def test_unknown_sequence_is_rejected_but_title_uses_x(self):
        self.assertEqual(p.consensus(["ADE", "AAE"]), "AXE")
        with self.assertRaises(ValueError):
            p.intrinsic_rates("AXE", self.config)

    def test_observed_max_is_peak_mean_and_theory_is_independent(self):
        row = p.PeptideRow("WT.csv", "NaCl", "VP1", 1, 5, "AAAAA", "2", None, None,
                           {60: [1., 3.], 600: [3., 5.]})
        other_charge = replace(row, charge="3", measurements={60: [2.], 600: [4.]})
        calcium = replace(row, state="CaCl2", measurements={60: [.5], 600: [2.]})
        maxima = p.observed_maxima([row, other_charge, calcium])
        self.assertEqual(maxima[p.series_key(row)], 4.)
        self.assertEqual(maxima[p.series_key(calcium)], 2.)
        config = replace(self.config, mode="observed-max")
        # Full-D retention is deliberately not applied, even with its default setting.
        experimental, theoretical = p.scale_factors(row, 3, config, 4.)
        self.assertEqual(experimental, 25.)
        self.assertAlmostEqual(theoretical, 100 / 2.7)
        self.assertEqual(p.scale_factors(calcium, 3, config, 2.)[1], theoretical)
        rates = np.array([0., 0., 1., 2., 3.])
        mask = np.array([False, False, True, True, True])
        uptake = p.theoretical_uptake([0, .1, 1e9], rates, mask, 1000, .9) * theoretical
        self.assertEqual(uptake[0], 0.)
        self.assertAlmostEqual(uptake[-1], 100.)
        self.assertLess(uptake[1], 1.)
        with self.assertRaises(ValueError):
            p.observed_maxima([replace(row, measurements={60: [-1., 0.]})])

    def test_identical_state_theory_is_displayed_and_exported_once(self):
        with tempfile.TemporaryDirectory() as folder:
            folder = Path(folder)
            input_file = folder / "sample.csv"
            with input_file.open("w", newline="") as handle:
                csv.writer(handle).writerows([
                    [""] * 8 + ["60s", "600s", "Full-D"],
                    ["State", "Protein", "Start", "End", "Sequence", "Search RT", "Charge", "Max D"] + ["#D"] * 3,
                    ["Full", "VP1", 1, 5, "AAAAA", 0, 2, 3, 1, 2, 2.5],
                    ["Empty", "VP1", 1, 5, "AAAAA", 0, 2, 3, .5, 1, 1.5]])
            config = replace(self.config, mode="observed-max", pf_values=(1, 100))
            with patch.object(p, "render_png") as renderer:
                p.run_overlay([input_file], folder / "out", config)
            experiments, theories = renderer.call_args.args[2:4]
            self.assertEqual(len(experiments), 2)
            self.assertEqual(len(theories), 2)
            self.assertEqual({t[4] for t in theories}, {"Theory"})
            csv_file = next((folder / "out").glob("*_graphpad.csv"))
            with csv_file.open(encoding="utf-8-sig") as handle:
                fields = next(csv.reader(handle))
            self.assertEqual(len([f for f in fields if "PF=" in f]), 2)
            self.assertTrue(any("Full N" in f for f in fields))
            self.assertTrue(any("Empty N" in f for f in fields))
            # Different Full-D retention must not be merged in observed #D mode.
            with patch.object(p, "render_png") as renderer:
                p.run_overlay([input_file], folder / "raw", replace(config, mode="raw"))
            self.assertEqual(len(renderer.call_args.args[3]), 4)


if __name__ == "__main__":
    unittest.main()
