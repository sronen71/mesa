"""Sanity checks for the layer and face conventions in shells.py."""

import unittest

import numpy as np
from shells import diagnose


class ShellTests(unittest.TestCase):
    def setUp(self):
        # Mass increases outwards. At index 2 the outer face is at 4.
        m = np.array([1.0, 2.0, 4.0, 5.0, 7.0, 10.0])
        self.d = dict(
            mass=m,
            dm=10 * np.diff(np.r_[0.0, m]),
            si28=np.array([1.0, 1.0, 0.9, 0.1, 0.0, 0.0]),
            mixing_type=np.ones(6),
            log_sig_mix=np.array([-99.0, -99.0, 1.0, -99.0, -99.0, -99.0]),
        )
        self.d.update(o16=1 - self.d["si28"], ca40=np.zeros(6), mg24=np.zeros(6))

    def check(self):
        return diagnose(self.d, ["o16", "ca40", "si28", "mg24"])

    def test_adjacent(self):
        d = self.check()
        self.assertEqual(d["edge"], 4.0)
        self.assertEqual(d["conv_gap"], 0.0)
        self.assertEqual(d["contact"], 1)
        self.assertAlmostEqual(d["inward_O_per_s"], 0.8)
        self.assertAlmostEqual(d["o16_mass_in_Si"], 0.2)

    def test_gap_then_missing_layer(self):
        self.d["mixing_type"][2:4] = 0
        d = self.check()
        self.assertEqual(d["contact"], 0)
        self.assertEqual(d["conv_gap"], 3.0)
        self.d["mixing_type"][:3] = 0
        self.assertIsNone(self.check()["contact"])
        self.assertIsNone(self.check()["conv_gap"])

    def test_no_pair_and_invalid_input(self):
        self.d["o16"][:] = 1.0
        with self.assertRaises(ValueError):
            self.check()
        self.d["si28"][:] = 0.0
        self.assertEqual(self.check()["adjacent"], 0)
        self.assertIsNone(self.check()["edge"])
        self.assertIsNone(self.check()["mg24_to_si28"])


if __name__ == "__main__":
    unittest.main()
