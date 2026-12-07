import math
import unittest
from dataclasses import replace

import pdla_pf_profiles as p
import numpy as np
from hdxrate import k_int_from_sequence


class PDLATests(unittest.TestCase):
    def test_internal_rate_matches_hdxrate(self):
        config = p.PDLAConfig()
        expected = k_int_from_sequence('AAAAA', 277.15, 7.4, reference='poly',
                                        d_percentage=90, ph_correction=True)[2]
        self.assertAlmostEqual(p.pdla_intrinsic_rate(config), expected)
        other = k_int_from_sequence('AAAAAAAAA', 277.15, 7.4, reference='poly',
                                    d_percentage=90, ph_correction=True)[4]
        self.assertAlmostEqual(expected, other)

    def test_pf_scale_half_time_and_plateau(self):
        rate = p.pdla_intrinsic_rate(p.PDLAConfig())
        for pf in p.DEFAULT_PFS:
            values = p.uptake_percent([0, math.log(2) * pf / rate, 1e12], rate, pf)
            np.testing.assert_allclose(values, [0, 50, 100], atol=1e-12)
        self.assertGreater(p.uptake_percent([60], rate, 10)[0],
                           p.uptake_percent([60], rate, 100)[0])

    def test_pd_correction_and_invalid_settings(self):
        config = p.PDLAConfig()
        corrected = replace(config, ph=7.76, ph_is_pd=True)
        self.assertAlmostEqual(p.pdla_intrinsic_rate(config), p.pdla_intrinsic_rate(corrected))
        with self.assertRaises(ValueError):
            replace(config, pf_values=(1, 1)).validate()
        with self.assertRaises(ValueError):
            replace(config, time_min_s=0).validate()


if __name__ == '__main__':
    unittest.main()
