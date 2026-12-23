"""Ambient refractive index at the observation level, from an explicit site profile."""

import bisect
import math
from collections.abc import Sequence

from obdeect.ray_tracing.numerics import interval_coefficients

# Nodes of the uniform height grid on which the profile spline is evaluated (39,999 intervals).
AMBIENT_GRID_POINTS = 40_000


def ambient_refractive_index(
    altitudes_km: Sequence[float], refractivities: Sequence[float], observation_level_m: float
) -> float:
    """Return the air index 1 + (n - 1) at the observation level, from a profile of n - 1.

    The profile gives the altitudes (km) and the refractivities n - 1 at the profile's reference
    wavelength, so the returned value is the phase index n at that wavelength. Callers use it as
    the group index of the air: the dispersion term n_g - n is neglected (k_group = 1).

    Model: natural cubic spline of ln(n - 1) against height through the profile levels, sampled
    on a uniform height grid of `AMBIENT_GRID_POINTS` nodes and interpolated linearly in
    ln(n - 1) between nodes. Below the first level the first value is used; at or above the
    last level the index is 1.
    """
    if len(altitudes_km) != len(refractivities):
        raise ValueError("atmospheric profile needs one refractivity per altitude")
    samples = [
        (float(altitude) * 1000, float(index))
        for altitude, index in zip(altitudes_km, refractivities, strict=True)
    ]
    if len(samples) < 2 or any(
        not math.isfinite(h) or not math.isfinite(n) or n <= 0 for h, n in samples
    ):
        raise ValueError("atmospheric profile requires finite positive refractivity")
    heights = [height for height, _ in samples]
    if any(a >= b for a, b in zip(heights, heights[1:])) or not math.isfinite(observation_level_m):
        raise ValueError("invalid atmospheric altitude grid or observation level")
    if observation_level_m <= heights[0]:
        return 1 + samples[0][1]
    if observation_level_m >= heights[-1]:
        return 1
    if observation_level_m > heights[-2]:
        raise ValueError("observation level lies in the atmosphere's extrapolated upper layer")
    coefficients = interval_coefficients(heights, [math.log(n) for _, n in samples], 3)

    def spline(height):
        lower = min(len(heights) - 2, max(0, bisect.bisect_right(heights, height) - 1))
        fraction = (height - heights[lower]) / (heights[lower + 1] - heights[lower])
        return sum(
            coefficient * fraction**power for power, coefficient in enumerate(coefficients[lower])
        )

    step = (heights[-1] - heights[0]) / (AMBIENT_GRID_POINTS - 1)
    coordinate = (observation_level_m - heights[0]) / step
    lower = int(coordinate)
    fraction = coordinate - lower
    first = spline(heights[0] + lower * step)
    second = spline(heights[0] + (lower + 1) * step)
    return 1 + math.exp(first + fraction * (second - first))
