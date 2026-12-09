"""Faithful tests of the pre-registered VoI rules and ranking, without looking at results."""
import os
import sys
import unittest

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
from ranking import ranks_from_matrix, splice_and_score
from voi_run import applicability, clip_obs, sigma_of, update_row


class ApplicabilityTests(unittest.TestCase):
    def test_elt_like_unmeasured_radius_msini_unknown_age(self):
        # All three measurements apply, in the pre-registered order radius, mass, age.
        self.assertEqual(applicability(False, "msini", 0), ["radius", "mass", "age"])

    def test_jwst_measured_mass_known_age(self):
        # A TRAPPIST-like row: radius already measured, mass measured, age known.
        self.assertEqual(applicability(True, "measured", 1), [])

    def test_jwst_mr_unknown_age(self):
        self.assertEqual(applicability(True, "mr", 0), ["mass", "age"])

    def test_measured_mass_not_listed(self):
        self.assertEqual(applicability(False, "measured", 1), ["radius"])


class SigmaTests(unittest.TestCase):
    def test_radius_ten_percent_and_floor(self):
        self.assertAlmostEqual(sigma_of("radius", 1.0), 0.10)
        # Floor 0.1 Rearth when 10% of a tiny radius would be smaller.
        self.assertAlmostEqual(sigma_of("radius", 0.2), 0.1)

    def test_age_clip(self):
        self.assertEqual(clip_obs("age", -1.0), 0.01)
        self.assertEqual(clip_obs("age", 20.0), 13.8)


class RankingTests(unittest.TestCase):
    def test_top10_fraction_and_dead_ranks(self):
        # Two draws, three planets. Planet 0 is first in both; planet 2 is dead in draw 1.
        M = np.array([[3.0, 3.0], [2.0, 2.0], [1.0, 0.0]])
        rk, p10, rmed = ranks_from_matrix(M)
        self.assertEqual(list(p10), [1.0, 1.0, 0.5])
        # Dead draw: n_pos=2, rank = 3.
        self.assertEqual(rk[2, 1], 3)

    def test_splice_changes_only_that_planet_p_top10(self):
        rng = np.random.default_rng(0)
        # More than 10 planets so that "being in the top 10" is not automatic.
        M = rng.random((15, 40))
        names = np.array([f"p{i}" for i in range(15)])
        p0, r0 = splice_and_score(M, names, "p12", M[12])
        self.assertAlmostEqual(p0, ranks_from_matrix(M)[1][12])
        high = np.full(40, 10.0)
        p1, r1 = splice_and_score(M, names, "p12", high)
        self.assertGreater(p1, p0)
        self.assertLess(r1, r0)


class UpdateRowTests(unittest.TestCase):
    def test_replace_flags(self):
        # Minimal namedtuple-like object with _replace, as pandas itertuples rows have.
        from collections import namedtuple
        Row = namedtuple("Row", "radius_measured pl_rade pl_radeerr1 pl_radeerr2 mass_mode pl_bmasse pl_bmasseerr1 pl_bmasseerr2 st_age st_ageerr1 st_ageerr2")
        row = Row(False, np.nan, np.nan, np.nan, "msini", 3.0, 0.2, -0.2, np.nan, np.nan, np.nan)
        r2 = update_row(row, "radius", 1.5, 0.15)
        self.assertTrue(r2.radius_measured)
        self.assertEqual(r2.pl_rade, 1.5)
        self.assertEqual(r2.pl_radeerr1, 0.15)
        self.assertEqual(r2.pl_radeerr2, -0.15)
        # Unrelated fields stay put.
        self.assertEqual(r2.mass_mode, "msini")


if __name__ == "__main__":
    unittest.main()
