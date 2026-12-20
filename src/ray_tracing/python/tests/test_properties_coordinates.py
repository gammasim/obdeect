import math

import numpy as np
import pytest
from obdeect.ray_tracing.stream import ground_to_telescope_rotation


@pytest.mark.parametrize("zenith", [0.0, 1e-8, 15.0, 47.25, 89.999999, np.nextafter(90.0, 0.0)])
def test_ground_rotation_preserves_pointing_and_roll(zenith):
    # Ground y points west, while azimuth increases eastwards. Increasing zenith
    # at fixed azimuth defines telescope x, even at the zenith limit.
    theta = math.radians(zenith)
    for azimuth in [*range(0, 360, 15), -0.001, 73.125, 359.999]:
        phi = math.radians(azimuth)
        horizontal = np.array([math.cos(phi), -math.sin(phi), 0.0])
        up = np.array([0.0, 0.0, 1.0])
        axis = math.sin(theta) * horizontal + math.cos(theta) * up
        tangent = math.cos(theta) * horizontal - math.sin(theta) * up
        basis = np.column_stack((tangent, np.cross(axis, tangent), axis))
        rotation = ground_to_telescope_rotation(zenith, azimuth)
        context = f"{zenith=}, {azimuth=}"
        np.testing.assert_allclose(rotation @ basis, np.eye(3), rtol=0, atol=4e-15, err_msg=context)
        np.testing.assert_allclose(
            ground_to_telescope_rotation(zenith, azimuth + 360),
            rotation,
            rtol=0,
            atol=4e-15,
            err_msg=context,
        )
