"""Intensity-dependent FADC templates through the Python API (synthetic, on the hex7 fixture).

Every template here is a labelled synthetic shape with round numbers, not a CTAO value. All
photons arrive at the same time, so the photoelectrons of the centre pixel share one arrival time
and the template path gives the template exactly (sim_telarray apply_nonlinear_pulse, sim_signal.c).
"""

import copy

import numpy as np
import pytest
from obdeect.camera import model as camera_model
from obdeect.camera import simulate

PEDESTAL = 400.0  # counts, from the hex7 fixture
AMPLITUDE = 10.0  # counts per mean photoelectron, high gain of the fixture
LOW, HIGH = 50.0, 80.0  # flat template values (peak in single-p.e. units) at 100 and 1000 p.e.


def photons(n, w=1.0):
    """n photons at the centre of the camera, moving along the optical axis, all at t = 0."""
    return {
        "x": np.zeros(n, np.float32),
        "y": np.zeros(n, np.float32),
        "cx": np.zeros(n, np.float32),
        "cy": np.zeros(n, np.float32),
        "cz": np.ones(n, np.float32),
        "t": np.zeros(n, np.float32),
        "w": np.full(n, w, np.float32),
        "wavelength": np.full(n, 400.0, np.float32),
    }


def with_templates(model, low=LOW, high=HIGH):
    """The hex7 fixture with flat intensity-dependent templates on the high gain."""
    templated = copy.deepcopy(model)
    templated["camera"]["signal_chain"]["gain_channels"][0]["intensity_templates"] = [
        {"intensity": 100.0, "pulse_shape": {"x": [-50.0, 50.0], "y": [low, low]}},
        {"intensity": 1000.0, "pulse_shape": {"x": [-50.0, 50.0], "y": [high, high]}},
    ]
    return templated


def run(model, ph):
    camera = simulate.compile_camera(model)
    options = {"seed": 11, "event": 1, "telescope": 3, "allow_weighted": True}
    return simulate.simulate_telescope(camera, ph, forced_readout_time=5.0, **options)


def test_below_lowest_template_is_linear(model):
    """About 36 photoelectrons: below 100 p.e. the trace is the linear one, sample by sample."""
    light = photons(4, w=30.0)
    linear = run(model, light)
    templated = run(with_templates(model), light)
    assert linear.photoelectrons_primary < 100
    np.testing.assert_array_equal(templated.samples, linear.samples)


def test_between_templates_interpolates_linearly_in_intensity(model):
    """About 360 photoelectrons: the high-gain plateau is the linear interpolation of the two
    templates at the effective intensity (the photoelectron count, to a few per cent)."""
    result = run(with_templates(model), photons(4, w=300.0))
    intensity = result.photoelectrons_primary
    assert 100 < intensity < 1000
    weight = (intensity - 100.0) / 900.0
    expected = PEDESTAL + AMPLITUDE * (LOW + weight * (HIGH - LOW))
    plateau = result.samples[0, 0].astype(float)
    assert np.all(np.abs(plateau - expected) < 12.0)
    assert np.all(plateau > PEDESTAL + AMPLITUDE * LOW)
    assert np.all(plateau < PEDESTAL + AMPLITUDE * HIGH)


def test_above_highest_template_holds_the_last_one(model):
    """About 2400 photoelectrons (> 1000): the last template is used, whatever the count."""
    result = run(with_templates(model), photons(4, w=2000.0))
    assert result.photoelectrons_primary > 1000
    # The digitized value is pedestal + amplitude x template (flat, so the sample does not matter).
    np.testing.assert_allclose(result.samples[0, 0], PEDESTAL + AMPLITUDE * HIGH, atol=1.0)
    # The linear trace of the same light is far above the template value (saturated at 4095).
    linear = run(model, photons(4, w=2000.0))
    assert linear.samples[0, 0].max() > PEDESTAL + AMPLITUDE * HIGH + 100


def test_other_pixels_stay_at_the_pedestal(model):
    result = run(with_templates(model), photons(4, w=2000.0))
    np.testing.assert_allclose(result.samples[0, 1:], PEDESTAL, atol=1.0)


@pytest.mark.parametrize(
    ("templates", "message"),
    [
        ([{"intensity": 100.0, "pulse_shape": {"x": [0.0, 1.0], "y": [1.0, 1.0]}}], "at least two"),
        (
            [
                {"intensity": 1000.0, "pulse_shape": {"x": [0.0, 1.0], "y": [1.0, 1.0]}},
                {"intensity": 100.0, "pulse_shape": {"x": [0.0, 1.0], "y": [1.0, 1.0]}},
            ],
            "strictly increasing",
        ),
        (
            [
                {"intensity": 0.5, "pulse_shape": {"x": [0.0, 1.0], "y": [1.0, 1.0]}},
                {"intensity": 100.0, "pulse_shape": {"x": [0.0, 1.0], "y": [1.0, 1.0]}},
            ],
            ">= 1 p.e.",
        ),
    ],
)
def test_invalid_templates_are_rejected(model, templates, message):
    model = copy.deepcopy(model)
    model["camera"]["signal_chain"]["gain_channels"][0]["intensity_templates"] = templates
    with pytest.raises(camera_model.ModelError, match=message):
        camera_model.check(model)


def test_template_curve_must_be_increasing_in_time(model):
    """The curve checks of the native core (Curve::validate) reject a template whose time is not
    strictly increasing."""
    bad = copy.deepcopy(model)
    bad["camera"]["signal_chain"]["gain_channels"][0]["intensity_templates"] = [
        {"intensity": 100.0, "pulse_shape": {"x": [0.0, 1.0], "y": [1.0, 1.0]}},
        {"intensity": 1000.0, "pulse_shape": {"x": [1.0, 0.0], "y": [1.0, 1.0]}},
    ]
    with pytest.raises(ValueError, match="strictly increasing"):
        simulate.compile_camera(bad)
