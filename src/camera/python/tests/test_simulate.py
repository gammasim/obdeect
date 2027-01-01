"""Telescope simulation and the array decision through the Python API (hex7 fixture)."""

import copy
import math

import numpy as np
import pytest
from obdeect.camera import _core, simulate

REQUIRED = ("x", "y", "cx", "cy", "t", "w", "wavelength")


def photons(n, x=0.0, y=0.0, w=1.0, wavelength=400.0, t=0.0, cz=True):
    """n photons at (x, y) in the camera frame, moving straight at the camera (cx = cy = 0)."""
    columns = {
        "x": np.full(n, x, np.float32),
        "y": np.full(n, y, np.float32),
        "cx": np.zeros(n, np.float32),
        "cy": np.zeros(n, np.float32),
        "t": np.full(n, t, np.float32),
        "w": np.full(n, w, np.float32),
        "wavelength": np.full(n, wavelength, np.float32),
    }
    if cz:
        columns["cz"] = np.ones(n, np.float32)
    return columns


def mixed_photons(n, seed=7):
    """Photons over the hex7 camera and its gaps, with integer and fractional weights."""
    rng = np.random.default_rng(seed)
    x = rng.uniform(-0.12, 0.12, n).astype(np.float32)
    y = rng.uniform(-0.12, 0.12, n).astype(np.float32)
    cx = rng.uniform(-0.05, 0.05, n).astype(np.float32)
    cy = rng.uniform(-0.05, 0.05, n).astype(np.float32)
    cz = np.sqrt(1.0 - cx.astype(np.float64) ** 2 - cy.astype(np.float64) ** 2).astype(np.float32)
    weights = rng.choice(np.array([1.0, 3.0, 2.5, 1500.0], dtype=np.float32), n)
    return {
        "x": x,
        "y": y,
        "cx": cx,
        "cy": cy,
        "cz": cz,
        "t": rng.uniform(0.0, 3.0, n).astype(np.float32),
        "w": weights,
        "wavelength": rng.uniform(300.0, 600.0, n).astype(np.float32),
    }


@pytest.fixture
def camera(model):
    return simulate.compile_camera(model)


def run(camera, ph, **kwargs):
    options = {"seed": 11, "event": 1, "telescope": 3, "allow_weighted": True}
    options.update(kwargs)
    return simulate.simulate_telescope(camera, ph, **options)


def test_compiled_camera_properties(camera):
    assert camera.name == "test-hex7"
    assert camera.pixels == 7
    assert camera.gains == 2
    assert camera.n_samples == 40
    assert camera.trigger_groups == 1


def test_compile_rejects_invalid_model(model):
    wrong_schema = copy.deepcopy(model)
    wrong_schema["schema"] = "something.else"
    with pytest.raises(ValueError, match="schema"):
        simulate.compile_camera(wrong_schema)
    bad = copy.deepcopy(model)
    bad["pixels"]["qe_scale"] = [1.0]
    with pytest.raises(ValueError, match="qe_scale"):
        simulate.compile_camera(bad)


def test_no_light_no_trigger(camera):
    empty = photons(0)
    result = run(camera, empty)
    assert not result.triggered
    assert math.isnan(result.time)
    assert result.rows == 0
    assert result.photoelectrons_primary == 0
    assert result.readout_start is None
    assert result.samples is None
    assert result.group_fired.dtype == bool
    assert not result.group_fired.any()


def test_light_in_gap_no_trigger(camera):
    result = run(camera, photons(50, x=5.0, w=100.0))
    assert not result.triggered
    assert result.rows == 50
    assert result.weight_gap == pytest.approx(5000.0)
    assert result.photoelectrons_primary == 0


def test_photoelectron_list_and_trigger_pixels_are_returned(model):
    # Majority trigger with the photo-electron list on: the fired pixels and the sorted list.
    model["trigger"].update(kind="majority", threshold=5.0)
    model["trigger"]["groups"] = [
        {"pixels": list(range(7)), "required": [0] * 7, "multiplicity": 1}
    ]
    model["trigger"]["store_photoelectrons"] = 0
    result = run(simulate.compile_camera(model), photons(4, w=2000.0))
    assert result.triggered
    assert result.pixel_fired.dtype == np.uint8 and result.pixel_fired[0] == 1
    assert result.pixel_fired.max() == 1
    pe = result.photoelectrons
    assert pe is not None
    assert pe["pixel"].dtype == np.uint32 and pe["time"].dtype == np.float32
    assert len(pe["pixel"]) == result.photoelectrons_primary
    pairs = list(zip(pe["pixel"].tolist(), pe["time"].tolist()))
    assert pairs == sorted(pairs)


def test_photoelectron_list_is_off_by_default_and_pixels_only_for_majority(camera):
    result = run(camera, photons(4, w=2000.0))
    assert result.photoelectrons is None
    assert result.pixel_fired.size == 0


def test_bright_pixel_triggers_and_reads_out(camera):
    result = run(camera, photons(4, w=2000.0))
    assert result.triggered
    assert result.first_group == 0
    assert result.group_fired.tolist() == [True]
    assert np.isfinite(result.time)
    # About 0.3 QE at 400 nm times 8000 photons; the binomial spread is a few per cent.
    assert 2200 < result.photoelectrons_primary < 2600
    assert result.photoelectrons_nsb == 0
    assert result.samples.dtype == np.uint16
    assert result.samples.shape == (2, 7, 40)
    assert result.readout_start == pytest.approx(result.time - 10.0, abs=1.0)
    # Pixel 0 (the centre) carries the light; its high-gain trace rises above the pedestal.
    assert result.samples[0, 0].max() > 400


@pytest.mark.parametrize("grouped", [False, True])
def test_response_templates_change_only_the_configured_gain(model, grouped):
    light = photons(4, w=2000.0)
    linear = run(simulate.compile_camera(model), light)
    if grouped:
        model["electronics"]["saturation_grouping_window_ns"] = 2.5
    model["electronics"]["gains"][0]["response_templates"] = [
        {"intensity": 100, "pulse_shape": {"x": [0, 2, 8, 10], "y": [0, 100, 0, 0]}},
        {"intensity": 200, "pulse_shape": {"x": [0, 2, 8, 10], "y": [0, 100, 100, 0]}},
    ]
    response = run(simulate.compile_camera(model), light)
    assert response.time == linear.time
    assert response.readout_start == linear.readout_start
    np.testing.assert_array_equal(response.samples[1], linear.samples[1])
    assert linear.samples[0, 0].max() == 4095
    assert response.samples[0, 0].max() == 1400
    assert np.count_nonzero(response.samples[0, 0] == 1400) == 6


def test_gain_specific_grouping_windows(model):
    # Identical channels isolate the timing decision from thresholds and gain scales.
    electronics = model["electronics"]
    high = electronics["gains"][0]
    high["response_templates"] = [
        {"intensity": 100, "pulse_shape": {"x": [0, 1, 2], "y": [0, 100, 0]}},
        {"intensity": 200, "pulse_shape": {"x": [0, 1, 2], "y": [0, 150, 0]}},
    ]
    low = copy.deepcopy(high)
    electronics["gains"][1] = low
    high["saturation_grouping_window_ns"] = 2.27
    low["saturation_grouping_window_ns"] = 3.25
    light = photons(4, w=2000.0)
    light["t"][2:] = 3.0
    result = run(simulate.compile_camera(model), light)
    assert np.count_nonzero(result.samples[0, 0] > 400) > np.count_nonzero(
        result.samples[1, 0] > 400
    )
    low["saturation_grouping_window_ns"] = 2.27
    same = run(simulate.compile_camera(model), light)
    np.testing.assert_array_equal(result.samples[0], same.samples[0])
    np.testing.assert_array_equal(same.samples[0], same.samples[1])
    electronics["saturation_grouping_window_ns"] = 3.0
    with pytest.raises(ValueError, match="cannot combine shared and gain-specific"):
        simulate.compile_camera(model)


def test_forced_readout_of_untriggered_telescope(camera):
    result = run(camera, photons(0), forced_readout_time=5.0)
    assert not result.triggered
    # Window start: forced time + readout_offset (-10), on the FADC grid of the trace.
    assert result.readout_start == pytest.approx(_grid_start(result, 5.0))
    assert abs(result.readout_start + 5.0) <= 1.0
    assert result.samples.shape == (2, 7, 40)
    # No light and no noise in the hex7 fixture: every sample is the pedestal.
    assert np.all(result.samples[0] == 400)
    assert np.all(result.samples[1] == 400)


def test_readout_disabled(camera):
    result = run(camera, photons(4, w=2000.0), readout=False)
    assert result.triggered
    assert result.samples is None
    assert result.readout_start is None


def test_same_seed_same_result(camera):
    first = run(camera, mixed_photons(500))
    second = run(camera, mixed_photons(500))
    assert first.time == second.time
    assert np.array_equal(first.samples, second.samples)
    other = run(camera, mixed_photons(500), seed=12)
    assert other.photoelectrons_primary != first.photoelectrons_primary


def _assert_same(a, b):
    assert a.triggered == b.triggered
    assert a.time == b.time or (math.isnan(a.time) and math.isnan(b.time))
    assert a.first_group == b.first_group
    assert np.array_equal(a.group_fired, b.group_fired)
    assert np.array_equal(a.group_time, b.group_time, equal_nan=True)
    assert (a.rows, a.photoelectrons_primary, a.photoelectrons_nsb) == (
        b.rows,
        b.photoelectrons_primary,
        b.photoelectrons_nsb,
    )
    assert (a.weight_in, a.weight_gap, a.weight_masked, a.weight_back) == (
        b.weight_in,
        b.weight_gap,
        b.weight_masked,
        b.weight_back,
    )
    assert a.readout_start == b.readout_start
    assert np.array_equal(a.pixel_photoelectrons, b.pixel_photoelectrons)
    assert np.array_equal(a.pixel_nsb_photoelectrons, b.pixel_nsb_photoelectrons)
    assert np.array_equal(a.pixel_first_time, b.pixel_first_time, equal_nan=True)
    if a.samples is None:
        assert b.samples is None
    else:
        assert np.array_equal(a.samples, b.samples)


def test_chunk_size_invariance(camera):
    """Photon identities are first_index + row, so the chunking never changes a result."""
    ph = mixed_photons(3000)
    reference = run(camera, ph, first_index=100)
    assert reference.photoelectrons_primary > 0
    for chunk_rows in (1, 7, 1000):
        _assert_same(reference, run(camera, ph, first_index=100, chunk_rows=chunk_rows))


def test_default_chunking_above_limit(camera):
    """More rows than one 2^16-row chunk: the default split equals a fine split."""
    n = simulate.MAX_CHUNK_ROWS + 5000
    ph = mixed_photons(n, seed=3)
    default = run(camera, ph)
    _assert_same(default, run(camera, ph, chunk_rows=4096))


def test_first_index_sets_photon_identity(camera):
    ph = mixed_photons(400, seed=5)
    shifted = run(camera, ph, first_index=1)
    assert shifted.photoelectrons_primary != run(camera, ph).photoelectrons_primary


def test_missing_cz_is_rejected(camera):
    with pytest.raises(ValueError, match="cz"):
        simulate.simulate_telescope(camera, photons(2, cz=False), seed=1, event=1, telescope=1)
    with pytest.raises(ValueError, match="cz"):
        _core.simulate_telescope(camera, photons(0, cz=False), seed=1, event=1, telescope=1)


def test_negative_cz_is_rejected(camera):
    ph = photons(2, w=10.0, cz=True)
    ph["cz"][:] = -1.0
    with pytest.raises(ValueError, match="cz"):
        run(camera, ph)


def test_photon_dtype_error(camera):
    ph = photons(3)
    ph["w"] = ph["w"].astype(np.float64)
    with pytest.raises(TypeError, match="float32"):
        run(camera, ph)


def test_photon_must_be_array(camera):
    ph = photons(3)
    ph["x"] = [0.0, 0.0, 0.0]
    with pytest.raises(TypeError, match="float32"):
        run(camera, ph)


def test_photon_shape_error(camera):
    ph = photons(4)
    ph["x"] = ph["x"].reshape(2, 2)
    with pytest.raises(ValueError, match="1-D"):
        run(camera, ph)


def test_photon_length_mismatch(camera):
    ph = photons(4)
    ph["y"] = ph["y"][:3]
    with pytest.raises(ValueError, match="rows"):
        run(camera, ph)


def test_missing_and_unknown_photon_columns(camera):
    ph = photons(3)
    del ph["wavelength"]
    with pytest.raises(ValueError, match="wavelength"):
        run(camera, ph)
    ph = photons(3)
    ph["energy"] = np.zeros(3, np.float32)
    with pytest.raises(ValueError, match="unknown"):
        run(camera, ph)


def test_optional_z_column_on_the_camera_plane_is_neutral(camera):
    ph = photons(3)
    base = run(camera, ph)
    with_z = dict(ph, z=np.zeros(3, np.float32))
    res = run(camera, with_z)
    assert res.photoelectrons_primary == base.photoelectrons_primary
    assert np.array_equal(res.pixel_photoelectrons, base.pixel_photoelectrons)


def test_non_contiguous_columns_are_copied(camera):
    ph = mixed_photons(100)
    strided = {name: np.repeat(values, 2)[::2] for name, values in ph.items()}
    _assert_same(run(camera, ph), run(camera, strided))


@pytest.mark.parametrize(
    "option, value, error",
    [
        ("seed", -1, ValueError),
        ("seed", 2**64, ValueError),
        ("reuse", 4096, ValueError),
        ("event", 2**32, ValueError),
        ("first_index", -1, ValueError),
        ("chunk_rows", 0, ValueError),
        ("chunk_rows", 65537, ValueError),
        ("seed", 1.5, TypeError),
        ("seed", True, TypeError),
        ("forced_readout_time", float("nan"), ValueError),
    ],
)
def test_option_errors(camera, option, value, error):
    with pytest.raises(error):
        run(camera, photons(2, w=1.0), **{option: value})


def _two_telescopes(window=5.0, multiplicity=2):
    return {
        "telescopes": [
            {"telescope": 1, "x": 0.0, "y": 0.0, "z": 0.0},
            {"telescope": 2, "x": 100.0, "y": 0.0, "z": 0.0},
        ],
        "groups": [{"telescopes": [1, 2], "multiplicity": multiplicity, "window": window}],
        "pointing_azimuth": 0.0,
        "pointing_zenith": 0.0,
    }


def _triggered(telescope, time, mono=False):
    return {
        "telescope": telescope,
        "triggered": True,
        "trigger_time": time,
        "time_origin": 0.0,
        "delay": 0.0,
        "mono": mono,
    }


def test_decide_array_two_telescope_coincidence():
    decision = simulate.decide_array(_two_telescopes(), [_triggered(1, 10.0), _triggered(2, 12.0)])
    assert decision["accepted"]
    assert decision["telescopes"] == [1, 2]
    assert decision["readout"] == [True, True]
    assert decision["in_coincidence"] == [True, True]
    # Central times are relative to the earliest triggered telescope (EventIO central event).
    assert decision["central_time"] == pytest.approx([0.0, 2.0])
    assert decision["missing"] == []


def test_decide_array_central_time_is_relative_to_earliest():
    # Absolute central time: time_offset (t0) + trigger time + delays (111.5 and 112.5 ns); the
    # reported value is relative to the earliest triggered telescope.
    summaries = [
        {**_triggered(1, 10.0), "time_origin": 100.0, "delay": 1.5},
        {**_triggered(2, 12.0), "time_origin": 101.0, "delay": -0.5},
    ]
    decision = simulate.decide_array(_two_telescopes(), summaries)
    assert decision["accepted"]
    assert decision["central_time"] == pytest.approx([0.0, 1.0])


def test_decide_array_window_too_short():
    decision = simulate.decide_array(
        _two_telescopes(window=1.0), [_triggered(1, 10.0), _triggered(2, 12.0)]
    )
    assert not decision["accepted"]
    assert decision["readout"] == [False, False]
    assert decision["in_coincidence"] == [False, False]


def test_decide_array_single_telescope_is_not_enough():
    decision = simulate.decide_array(_two_telescopes(), [_triggered(1, 10.0)])
    assert not decision["accepted"]
    assert decision["missing"] == [2]


def test_decide_array_mono_accepts_alone():
    decision = simulate.decide_array(_two_telescopes(), [_triggered(1, 10.0, mono=True)])
    assert decision["accepted"]
    assert decision["readout"] == [True, False]


def test_decide_array_rejects_unknown_keys_and_bad_types():
    config = _two_telescopes()
    config["groups"][0]["typo"] = 1
    with pytest.raises(ValueError, match="unknown key 'typo'"):
        simulate.decide_array(config, [])
    with pytest.raises(TypeError):
        simulate.decide_array(_two_telescopes(), "not a list")
    with pytest.raises(ValueError, match="trigger_time"):
        simulate.decide_array(_two_telescopes(), [{"telescope": 1, "triggered": True}])


def test_fractional_weights_need_allow_weighted(camera):
    ph = photons(3, w=2.5)
    with pytest.raises(ValueError, match="allow_weighted"):
        simulate.simulate_telescope(camera, ph, seed=1, event=1, telescope=1)
    result = simulate.simulate_telescope(
        camera, ph, seed=1, event=1, telescope=1, allow_weighted=True
    )
    assert result.rows == 3


def pixel_centre(pixel):
    """Camera-frame centre of a pixel of the hex7 fixture (pixel 0 is the middle one)."""
    if pixel == 0:
        return 0.0, 0.0
    angle = math.radians(30 + 60 * (pixel - 1))
    return 0.05 * math.cos(angle), 0.05 * math.sin(angle)


@pytest.mark.parametrize("pixel", range(7))
def test_light_in_one_pixel_counts_only_there(camera, pixel):
    x, y = pixel_centre(pixel)
    result = run(camera, photons(50, x=x, y=y, w=100.0))
    assert result.photoelectrons_primary > 0
    expected = np.zeros(7, np.uint32)
    expected[pixel] = result.photoelectrons_primary
    assert np.array_equal(result.pixel_photoelectrons, expected)
    assert not result.pixel_nsb_photoelectrons.any()
    first = np.full(7, np.nan)
    first[pixel] = result.pixel_first_time[pixel]
    assert np.isfinite(result.pixel_first_time[pixel])
    assert np.array_equal(result.pixel_first_time, first, equal_nan=True)


def test_pixel_truth_sums_equal_totals(model):
    model["pixels"]["nsb_rate"] = [0.5] * 7
    camera = simulate.compile_camera(model)
    result = run(camera, mixed_photons(800), include_nsb=True)
    assert result.pixel_photoelectrons.dtype == np.uint32
    assert result.pixel_nsb_photoelectrons.dtype == np.uint32
    assert result.pixel_first_time.dtype == np.float64
    assert result.pixel_photoelectrons.shape == (7,)
    assert result.photoelectrons_primary > 0
    assert result.photoelectrons_nsb > 0
    assert int(result.pixel_photoelectrons.sum()) == result.photoelectrons_primary
    assert int(result.pixel_nsb_photoelectrons.sum()) == result.photoelectrons_nsb
    no_primary = result.pixel_photoelectrons == 0
    assert np.isnan(result.pixel_first_time[no_primary]).all()
    assert np.isfinite(result.pixel_first_time[~no_primary]).all()


def test_pixel_first_time_follows_photon_time(camera):
    early = run(camera, photons(50, w=100.0, t=0.0))
    late = run(camera, photons(50, w=100.0, t=5.0))
    assert np.isfinite(early.pixel_first_time[0])
    assert late.pixel_first_time[0] == pytest.approx(early.pixel_first_time[0] + 5.0, abs=1e-6)
    assert np.isnan(early.pixel_first_time[1:]).all()


def _qe_variations(sigma):
    """Run-level variations with only the QE spread (event-level keys are required but zero)."""
    return {
        "qe_relative_sigma": sigma,
        "gain_relative_sigma": 0.0,
        "voltage_relative_sigma": 0.0,
        "sensitivity_relative_sigma": [],
        "pedestal_sigma": [],
        "discriminator_threshold_sigma": 0.0,
        "discriminator_gate_length_sigma": 0.0,
        "discriminator_time_over_threshold_sigma": 0.0,
        "transit_time_sigma": 0.0,
        "pedestal_event_sigma": [],
        "flatfielding": True,
        "voltage": {
            "transit_time": 20.0,
            "transit_time_first_dynode": 9.7,
            "first_dynode_fraction": 0.27,
            "gain_index": 4.0,
        },
    }


def test_realized_camera_keys(model):
    model["variations"] = _qe_variations(0.2)
    realized = simulate.compile_camera(model, seed=5, run=1, telescope=2)
    assert realized.realized is True
    assert realized.run == 1
    assert realized.telescope == 2
    nominal = simulate.compile_camera(model, nominal=True)
    assert nominal.realized is False
    assert nominal.run is None
    assert nominal.telescope is None


def test_realized_cameras_depend_on_run_and_telescope(model):
    model["variations"] = _qe_variations(0.2)
    ph = photons(50, w=100.0)  # pixel 0 only: its QE draw sets the photoelectron count

    def pe(seed=5, **keys):
        camera = simulate.compile_camera(model, seed=seed, **keys)
        return run(camera, ph).pixel_photoelectrons

    base = pe(run=1, telescope=2)
    assert np.array_equal(base, pe(run=1, telescope=2))
    assert not np.array_equal(base, pe(run=1, telescope=3))
    assert not np.array_equal(base, pe(run=2, telescope=2))
    assert not np.array_equal(base, pe(seed=6, run=1, telescope=2))
    nominal = run(simulate.compile_camera(model, nominal=True), ph).pixel_photoelectrons
    assert not np.array_equal(base, nominal)


def test_nominal_compile_raises_with_active_variations(model):
    model["variations"] = _qe_variations(0.2)
    with pytest.raises(ValueError, match="seed, run and telescope are required"):
        simulate.compile_camera(model)
    with pytest.raises(ValueError, match="seed, run and telescope must be given together"):
        simulate.compile_camera(model, seed=1, run=2)
    with pytest.raises(ValueError, match="nominal cannot be combined"):
        simulate.compile_camera(model, seed=1, run=2, telescope=3, nominal=True)


def test_compile_without_variations_is_nominal(model):
    camera = simulate.compile_camera(model)
    assert camera.realized is False
    assert camera.run is None


def _grid_start(result, forced, offset=-10.0, n_max=80):
    """Readout start on the event grid: origin + k, k = floor(forced + offset - origin) clamped to
    the trace. The origin is the grid origin in the ADC frame (trace_start,
    the per-event FADC phase is in the time origin)."""
    origin = result.grid_origin
    k = min(max(math.floor(forced + offset - origin + 1e-9), 0), n_max)
    return origin + k


def test_forced_time_applies_to_untriggered_telescope_only(camera):
    triggered = run(camera, photons(4, w=2000.0), forced_readout_time=-500.0)
    assert triggered.triggered
    assert triggered.readout_start == pytest.approx(triggered.time - 10.0, abs=1.0)


def test_calibration_reads_out_at_forced_time_when_triggered(camera):
    result = run(camera, photons(4, w=2000.0), forced_readout_time=5.0, calibration=True)
    assert result.triggered
    assert result.readout_start == pytest.approx(_grid_start(result, 5.0))
    assert abs(result.readout_start + 5.0) <= 1.0


def test_calibration_needs_forced_time(camera):
    with pytest.raises(ValueError, match="forced_readout_time"):
        run(camera, photons(0), calibration=True)


def test_readout_window_is_clamped_into_the_trace(camera):
    # Trace -20 to 100 ns, 40 samples: a window before the trace starts at -20, after it at 60.
    early = run(camera, photons(0), forced_readout_time=-500.0)
    assert early.readout_start == pytest.approx(early.grid_origin)
    late = run(camera, photons(0), forced_readout_time=500.0)
    assert late.readout_start == pytest.approx(late.grid_origin + 80.0)
    assert late.samples.shape == (2, 7, 40)


def _with_nsb(model, rate=0.2):
    out = copy.deepcopy(model)
    out["pixels"]["nsb_rate"] = [rate] * 7
    return out


def test_nsb_scale_multiplies_background(model):
    counts = {}
    for scale in (1.0, 3.0):
        camera = simulate.compile_camera(_with_nsb(model), nsb_scale=scale)
        assert camera.nsb_scale == scale
        counts[scale] = sum(
            run(camera, photons(0), event=e, include_nsb=True, readout=False).photoelectrons_nsb
            for e in range(300)
        )
    assert 2.9 < counts[3.0] / counts[1.0] < 3.1


def test_nsb_scale_zero_and_invalid(model):
    camera = simulate.compile_camera(_with_nsb(model), nsb_scale=0.0)
    assert run(camera, photons(0), include_nsb=True, readout=False).photoelectrons_nsb == 0
    for bad in (-1.0, float("nan")):
        with pytest.raises(ValueError, match="nsb_scale"):
            simulate.compile_camera(model, nsb_scale=bad)


def test_zenith_auto_scale(model):
    lstn = copy.deepcopy(model)
    lstn["electronics"]["nsb_autoscale_airmass"] = [0.84, 0.29]
    # LSTN-01 coefficients at 20 deg zenith give 1.033.
    camera = simulate.compile_camera(lstn, zenith=math.radians(20.0))
    assert camera.nsb_scale == pytest.approx(1.033, abs=5e-4)
    # Without the model's auto-scale the zenith does not change the scale.
    assert simulate.compile_camera(model, zenith=math.radians(20.0)).nsb_scale == 1.0
    # An active auto-scale needs a zenith or an explicit scale; giving both is an error.
    with pytest.raises(ValueError, match="auto-scale"):
        simulate.compile_camera(lstn)
    with pytest.raises(ValueError, match="not both"):
        simulate.compile_camera(lstn, zenith=0.3, nsb_scale=1.0)
    assert simulate.compile_camera(lstn, nsb_scale=0.5).nsb_scale == 0.5
    lstn["electronics"]["nsb_autoscale_airmass"] = [0.84]
    with pytest.raises(ValueError):
        simulate.compile_camera(lstn)


def test_shift_invariance_in_the_adc_frame(camera):
    # The same light 500 ns later: the time origin moves with the photons (median - fadc_delay),
    # so trigger, trigger time and readout are the same in the event's ADC frame.
    base = run(camera, photons(3, w=500.0, t=0.0))
    late = run(camera, photons(3, w=500.0, t=500.0))
    assert base.triggered and late.triggered
    assert late.time_origin - base.time_origin == pytest.approx(500.0, abs=1e-9)
    # time, readout_start and group times are ADC-frame times (ns from the time origin).
    assert late.time == pytest.approx(base.time, abs=1e-9)
    assert late.readout_start == pytest.approx(base.readout_start, abs=1e-9)
    assert late.photoelectrons_primary == base.photoelectrons_primary
    np.testing.assert_array_equal(late.samples, base.samples)


def test_time_origin_without_photoelectrons_is_zero(camera, model):
    result = run(camera, photons(0), forced_readout_time=-5.0)
    assert result.time_origin == 0.0
    # The grid origin is then trace_start in the ADC frame.
    assert result.grid_origin == pytest.approx(model["electronics"]["trace_start"])


def test_time_origin_of_calibration_event_is_minus_fadc_delay(camera, model):
    # No-signal origin: -fadc_delay, 25.5 + phase ns here
    # (fadc_bins = 120, photon_delay 0, phase within half a sample).
    result = run(camera, photons(0), forced_readout_time=-20.0, calibration=True)
    assert -26.0 < result.time_origin < -25.0


def test_photon_delay_moves_the_time_origin(model):
    base = simulate.compile_camera(model)
    shifted_model = copy.deepcopy(model)
    shifted_model["electronics"]["photon_delay"] = 19.0
    shifted = simulate.compile_camera(shifted_model)
    light = photons(3, w=500.0, t=10.0)
    a = run(base, light)
    b = run(shifted, light)
    # Same key, so the same phase: the origin moves by -photon_delay exactly.
    assert a.time_origin - b.time_origin == pytest.approx(19.0, abs=1e-9)
    # The light sits at fadc_delay in the ADC frame, so the ADC trigger moves with photon_delay.
    assert b.time - a.time == pytest.approx(19.0, abs=1e-9)


def _with_trigger(model, **keys):
    changed = copy.deepcopy(model)
    changed["trigger"].update(keys)
    return simulate.compile_camera(changed)


def test_skip_cut_on_photons_boundary(model):
    # Ten photons of weight 1 and 2.5 (sum 10, exact in float32) on the camera.
    ph = photons(10, w=1.0)
    kept = run(_with_trigger(model, min_photons=10.0), ph)
    assert not kept.skipped
    assert kept.rows == 10
    skipped = run(_with_trigger(model, min_photons=10.0000001), ph)
    assert skipped.skipped
    assert skipped.rows == 10
    assert skipped.weight_in == pytest.approx(10.0)
    assert skipped.photoelectrons_primary == 0
    assert not skipped.triggered
    assert math.isnan(skipped.time)
    assert skipped.readout_start is None
    assert skipped.samples is None
    assert skipped.pixel_photoelectrons.sum() == 0


def test_skip_cut_on_photons_uses_weights(model):
    ph = photons(4, w=2.5)
    assert not run(_with_trigger(model, min_photons=10.0), ph).skipped
    assert run(_with_trigger(model, min_photons=10.5), ph).skipped


def test_skip_cut_uses_photons_fiducial_when_given(model):
    # Four photons of weight 2.5: the weight sum in the camera is 10.
    ph = photons(4, w=2.5)
    # Weight sum below the minimum, photons_fiducial above it: simulated.
    kept = run(_with_trigger(model, min_photons=20.0), ph, photons_fiducial=25.0)
    assert not kept.skipped
    assert kept.rows == 4
    assert kept.weight_in == pytest.approx(10.0)
    assert kept.photons_fiducial == 25.0
    # Weight sum above the minimum, photons_fiducial below it: skipped, weight_in is still the sum.
    skipped = run(_with_trigger(model, min_photons=5.0), ph, photons_fiducial=4.0)
    assert skipped.skipped
    assert skipped.weight_in == pytest.approx(10.0)
    assert skipped.photons_fiducial == 4.0
    assert not skipped.triggered
    # The minimum is strict.
    assert run(_with_trigger(model, min_photons=5.0), ph, photons_fiducial=5.0).skipped is False
    assert run(_with_trigger(model, min_photons=5.0), ph, photons_fiducial=4.999).skipped


def test_skip_cut_without_photons_fiducial_uses_weight_sum(model):
    ph = photons(4, w=2.5)
    below = run(_with_trigger(model, min_photons=20.0), ph)
    assert below.skipped
    assert math.isnan(below.photons_fiducial)
    kept = run(_with_trigger(model, min_photons=5.0), ph)
    assert not kept.skipped
    assert math.isnan(kept.photons_fiducial)


def test_calibration_is_never_skipped_by_photons_fiducial(model):
    ph = photons(4, w=2.5)
    result = run(
        _with_trigger(model, min_photons=20.0),
        ph,
        photons_fiducial=0.0,
        calibration=True,
        forced_readout_time=0.0,
    )
    assert not result.skipped


@pytest.mark.parametrize("value", [-1.0, math.nan, math.inf])
def test_photons_fiducial_must_be_finite_and_not_negative(model, value):
    with pytest.raises(ValueError, match="photons_fiducial"):
        run(_with_trigger(model, min_photons=5.0), photons(4, w=2.5), photons_fiducial=value)


def test_skip_cut_on_photoelectrons_boundary(model):
    # The cut compares the primary photoelectrons detected before electronics; the detection does
    # not depend on the cut, so the count of an uncut run gives the boundary.
    model_nsb = copy.deepcopy(model)
    for index in range(len(model_nsb["pixels"]["nsb_rate"])):
        model_nsb["pixels"]["nsb_rate"][index] = 0.5
    ph = photons(4, w=2000.0)
    n = run(simulate.compile_camera(model_nsb), ph).photoelectrons_primary
    assert n > 100
    kept = run(_with_trigger(model_nsb, min_photoelectrons=n), ph, include_nsb=True)
    assert not kept.skipped
    assert kept.photoelectrons_primary == n
    assert kept.photoelectrons_nsb > 0
    skipped = run(
        _with_trigger(model_nsb, min_photoelectrons=n + 1),
        ph,
        include_nsb=True,
        forced_readout_time=0.0,
    )
    assert skipped.skipped
    # Counts of the photoelectrons detected before the cut; no NSB, trigger or readout.
    assert skipped.photoelectrons_primary == n
    assert skipped.pixel_photoelectrons.sum() == n
    assert skipped.photoelectrons_nsb == 0
    assert skipped.pixel_nsb_photoelectrons.sum() == 0
    assert not skipped.triggered
    assert math.isnan(skipped.time)
    assert skipped.readout_start is None
    assert skipped.samples is None
    assert np.isnan(skipped.pixel_first_time).all()


def test_skip_cut_is_off_by_default_and_for_calibration(model):
    ph = photons(4, w=2000.0)
    camera = _with_trigger(model, min_photoelectrons=10**9, min_photons=0.0)
    off = run(simulate.compile_camera(model), ph)
    assert not off.skipped
    assert off.photoelectrons_primary > 0
    assert run(camera, ph).skipped
    # Calibration events have no photons and are never skipped by the cut.
    calibration = run(camera, photons(0), calibration=True, forced_readout_time=0.0)
    assert not calibration.skipped
    assert calibration.samples is not None


def test_skipped_telescope_is_not_read_out_even_when_forced(model):
    camera = _with_trigger(model, min_photons=1000.0)
    result = run(camera, photons(4, w=100.0), forced_readout_time=5.0)
    assert result.skipped
    assert result.samples is None


@pytest.mark.parametrize("with_filter", [False, True])
def test_skipped_event_counts_qe_weighted_photons(model, camera_filter, with_filter):
    # Photons below the photon cut are not detected, but photons_atm_qe (weight_qe) still sums
    # w * QE(wavelength) * cover(wavelength), the cover of the 2-D filter (the maximum over the
    # angle) when the model has one. Wavelengths sit on the QE and filter nodes (300, 400, 600
    # nm), so the tables are exact and the product order matches the kernel.
    if with_filter:
        model = copy.deepcopy(model)
        model["detection"]["filter"] = camera_filter
    ph = photons(5)
    ph["w"] = np.array([1.0, 2.5, 3.0, 1.0, 2.0], np.float32)
    ph["wavelength"] = np.array([300.0, 400.0, 600.0, 400.0, 300.0], np.float32)
    wavelength = ph["wavelength"].astype(np.float64)
    table = model["detection"]["quantum_efficiency"]
    qe = np.interp(wavelength, table["x"], table["y"])
    cover = np.ones_like(wavelength)
    if with_filter:
        v = np.asarray(camera_filter["v"], float)
        values = np.asarray(camera_filter["values"], float).reshape(len(camera_filter["u"]), v.size)
        cover = np.interp(wavelength, v, values.max(axis=0))
    expected = np.cumsum(ph["w"].astype(np.float64) * (qe * cover))[-1]
    skipped = run(_with_trigger(model, min_photons=1000.0), ph)
    assert skipped.skipped
    assert skipped.weight_in == pytest.approx(9.5)
    assert skipped.photoelectrons_primary == 0
    assert math.isclose(skipped.weight_qe, expected, rel_tol=0.0, abs_tol=0.0)
    # The same photons, not skipped, have the same photons after QE.
    kept = run(_with_trigger(model, min_photons=0.0), ph)
    assert not kept.skipped
    assert math.isclose(kept.weight_qe, expected, rel_tol=0.0, abs_tol=0.0)


def test_nsb_spectrum_changes_nsb_only_and_not_signal(model):
    base = copy.deepcopy(model)
    for index in range(len(base["pixels"]["nsb_rate"])):
        base["pixels"]["nsb_rate"][index] = 0.5
    with_nsb = copy.deepcopy(base)
    # NSB amplitudes half as large on average (mean 0.5 against the signal mean 1).
    with_nsb["spe"]["amplitude_pdf_nsb"] = {"x": [0.0, 0.5, 1.0], "y": [0.0, 1.0, 0.0]}
    ph = photons(4, w=2000.0)
    same = run(simulate.compile_camera(base), ph, include_nsb=False, forced_readout_time=0.0)
    other = run(simulate.compile_camera(with_nsb), ph, include_nsb=False, forced_readout_time=0.0)
    assert same.photoelectrons_primary == other.photoelectrons_primary
    np.testing.assert_array_equal(same.samples, other.samples)
    # Night-sky background on: the DC-coupled samples carry the NSB pulses, drawn from the NSB mean.
    base["electronics"]["fadc_ac_coupled"] = False
    with_nsb["electronics"]["fadc_ac_coupled"] = False
    nsb_base = run(
        simulate.compile_camera(base), photons(0), include_nsb=True, forced_readout_time=0.0, seed=3
    )
    nsb_half = run(
        simulate.compile_camera(with_nsb),
        photons(0),
        include_nsb=True,
        forced_readout_time=0.0,
        seed=3,
    )
    assert nsb_base.photoelectrons_nsb > 0
    assert nsb_half.photoelectrons_nsb == nsb_base.photoelectrons_nsb
    mean_base = nsb_base.samples[0, 0].astype(float).mean()
    mean_half = nsb_half.samples[0, 0].astype(float).mean()
    assert mean_half < mean_base


def test_skipped_status_in_array_decision():
    config = {
        "telescopes": [
            {"telescope": 1, "x": 0.0, "y": 0.0, "z": 0.0},
            {"telescope": 2, "x": 100.0, "y": 0.0, "z": 0.0},
        ],
        "groups": [
            {
                "telescopes": [1, 2],
                "multiplicity": 1,
                "window": 10.0,
                "hard_stereo": False,
                "min_separation": 0.0,
            }
        ],
        "pointing_zenith": 0.0,
        "pointing_azimuth": 0.0,
    }
    triggered = {
        "telescope": 1,
        "triggered": True,
        "trigger_time": 5.0,
        "time_origin": 0.0,
        "delay": 0.0,
    }
    skipped = {
        "telescope": 2,
        "status": "skipped",
        "triggered": False,
        "time_origin": 0.0,
        "trigger_bits": 0,
    }
    decision = simulate.decide_array(config, [triggered, skipped])
    # A skipped telescope is a configured skip: not missing, not in coincidence, not read out.
    assert decision["missing"] == []
    assert decision["in_coincidence"] == [True, False]
    assert decision["readout"] == [True, False]
    failed = dict(skipped, status="failed")
    assert simulate.decide_array(config, [triggered, failed])["missing"] == [2]


def test_sipm_cell_saturation_scales_the_pulses_of_a_crowded_pixel(model):
    """With cells per pixel, a pixel with n primary photo-electrons scales its pulses by
    exp(-(n - 1) / cells); the pixels without saturation are unchanged."""
    many = photons(400, x=float(model["pixels"]["x"][0]), y=float(model["pixels"]["y"][0]), w=1.0)
    plain = run(simulate.compile_camera(model), many)
    saturated_model = copy.deepcopy(model)
    saturated_model["detection"]["pixel_cells"] = 50
    saturated = run(simulate.compile_camera(saturated_model), many)
    # the same photons and seed: the photo-electrons are the same, the pulses are scaled
    assert saturated.photoelectrons_primary == plain.photoelectrons_primary
    # the pedestal is removed with a run without photons (same camera and seed)
    pedestal = np.asarray(
        run(
            simulate.compile_camera(model),
            photons(0),
            calibration=True,
            forced_readout_time=0.0,
            include_nsb=False,
        ).samples,
        dtype=float,
    )
    signal_plain = float(np.asarray(plain.samples, dtype=float).sum() - pedestal.sum())
    signal_saturated = float(np.asarray(saturated.samples, dtype=float).sum() - pedestal.sum())
    assert signal_plain > 0.0
    # all photons are in one pixel: its n photo-electrons scale the whole pixel signal by
    # exp(-(n - 1) / cells), as sim_telarray's sfact
    n = plain.photoelectrons_primary
    assert signal_saturated == pytest.approx(
        signal_plain * math.exp(-(n - 1) / 50),
        rel=0.02,  # 16-bit sample rounding
    )
    # a huge number of cells is no saturation
    huge = copy.deepcopy(model)
    huge["detection"]["pixel_cells"] = 10**9
    unchanged = run(simulate.compile_camera(huge), many)
    assert float(np.asarray(unchanged.samples, dtype=float).sum()) == pytest.approx(
        float(np.asarray(plain.samples, dtype=float).sum())
    )


def test_pixel_cells_must_be_a_non_negative_integer(model):
    bad = copy.deepcopy(model)
    bad["detection"]["pixel_cells"] = -1
    with pytest.raises(ValueError, match="pixel_cells"):
        simulate.compile_camera(bad)
