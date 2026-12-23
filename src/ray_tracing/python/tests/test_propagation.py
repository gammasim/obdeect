"""Analytic ambient propagation tests independent of telescope geometry."""

import math
import pathlib
import unittest

from obdeect.ray_tracing.propagation import ambient_refractive_index


class TestPropagation(unittest.TestCase):
    def test_exponential_refractivity_matches_reference_lookup(self):
        heights = (0, 1, 2, 3)
        refractivities = [0.0003 * math.exp(-height / 8) for height in heights]
        for altitude in (0, 123, 1000, 1789):
            self.assertAlmostEqual(
                ambient_refractive_index(heights, refractivities, altitude),
                1 + 0.0003 * math.exp(-altitude / 8000),
                places=15,
            )
        self.assertEqual(ambient_refractive_index(heights, refractivities, 3000), 1)
        with self.assertRaisesRegex(ValueError, "upper layer"):
            ambient_refractive_index(heights, refractivities, 2500)

    def test_invalid_profile_rejects(self):
        for altitudes, refractivities in (
            ([0, 1], [0.1]),
            ([0, 1], [0.0, 0.1]),
            ([0, 0], [0.1, 0.2]),
        ):
            with self.assertRaises(ValueError):
                ambient_refractive_index(altitudes, refractivities, 100)


# Golden values of the ambient index on the propagation test table (a fixture shared with the
# propagation tests; the propagation component has no copy of this function).
PROFILE = (
    pathlib.Path(__file__).resolve().parents[3]
    / "propagation/cpp/tests/data/atmprof_ecmwf_north_winter_fixed.dat"
)
GOLDEN = {
    1000.0: 1.000255944992766,
    2180.0: 1.000225191893913,
    4500.0: 1.000177406919158,
    60000.0: 1.0000000583180002,
}


@unittest.skipUnless(PROFILE.exists(), "propagation test data not in this source tree")
class TestAgreesWithPropagation(unittest.TestCase):
    def test_golden_values_shared_with_propagation_cpp_test(self):
        rows = [
            line.split()
            for line in PROFILE.read_text().splitlines()
            if line.strip() and not line.lstrip().startswith("#")
        ]
        altitudes = [float(r[0]) for r in rows]
        refractivities = [float(r[3]) for r in rows]
        for altitude, expected in GOLDEN.items():
            self.assertAlmostEqual(
                ambient_refractive_index(altitudes, refractivities, altitude), expected, delta=1e-12
            )
