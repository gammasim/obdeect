"""Channel variations and AC-coupling flags: structure checks in Python, values natively."""

import copy

import pytest
from obdeect.camera import _core
from obdeect.camera import model as camera_model


def apply_variations(model: dict) -> dict:
    """Put the channel variations next to the values they vary (model.md, Layout)."""
    camera = model["camera"]
    camera["photodetector"]["detection_efficiency"]["relative_sigma"] = 0.035
    camera["photodetector"]["gain"]["relative_sigma"] = 0.02
    camera["photodetector"]["pmt"] = {
        "transit_time": 20.0,
        "transit_time_first_dynode": 9.7,
        "first_dynode_fraction": 0.27,
        "gain_index": 4.0,
        "relative_sigma": 0.03,
    }
    camera["photodetector"]["timing"] = {
        "measurement_error": 0.5,
        "photon_jitter": 0.0,
        "event_sigma": 0.2,
    }
    camera["photodetector"]["equalisation"]["flatfielding"] = True
    for gain in camera["signal_chain"]["gain_channels"]:
        gain["sensitivity_relative_sigma"] = 0.02
        gain["pedestal_sigma"] = 0.75
        gain["pedestal_event_sigma"] = 0.04
    camera["signal_chain"]["transit_time_compensation"] = {"step": 0.0, "error": 0.0}
    return model


def test_variations_absent_is_no_variation(model):
    assert camera_model.check(model) is model
    assert _core.validate_model(model) == 7


def test_variations_are_accepted(model):
    apply_variations(model)
    camera_model.check(model)
    assert _core.validate_model(model) == 7


def test_coupling_flags_are_accepted(model):
    model["camera"]["signal_chain"]["coupling"] = True
    model["camera"]["trigger"]["pixel_signal"]["coupling"] = False
    camera_model.check(model)
    assert _core.validate_model(model) == 7


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (
            lambda m: m["camera"]["photodetector"]["pmt"].pop("gain_index"),
            "missing gain_index",
        ),
        (
            lambda m: m["camera"]["photodetector"]["pmt"].update(extra=2),
            "unknown extra",
        ),
        (
            lambda m: m["camera"]["photodetector"]["timing"].pop("photon_jitter"),
            "missing photon_jitter",
        ),
        (
            lambda m: m["camera"]["photodetector"]["detection_efficiency"].update(extra=1),
            "unknown extra",
        ),
    ],
)
def test_variations_structure_errors(model, change, message):
    apply_variations(model)
    model["camera"]["photodetector"]["pmt"] = model["camera"]["photodetector"]["pmt"] or {}
    change(model)
    with pytest.raises(camera_model.ModelError, match=message):
        camera_model.check(model)


def test_variations_native_value_errors(model):
    apply_variations(model)
    model["camera"]["photodetector"]["detection_efficiency"]["relative_sigma"] = -0.1
    with pytest.raises(ValueError, match="qe_relative_sigma"):
        _core.validate_model(model)


def test_pedestal_calibration_sigma_is_optional_per_gain(model):
    apply_variations(model)
    model["camera"]["signal_chain"]["gain_channels"][0]["pedestal_calibration_sigma"] = 0.4
    assert _core.validate_model(model) == 7
    model["camera"]["signal_chain"]["gain_channels"][1]["pedestal_calibration_sigma"] = -0.1
    with pytest.raises(ValueError, match="pedestal_calibration_sigma"):
        _core.validate_model(model)


def test_pmt_first_dynode_fraction_is_bounded(model):
    apply_variations(model)
    model["camera"]["photodetector"]["pmt"]["first_dynode_fraction"] = 1.0
    with pytest.raises(ValueError, match="first_dynode_fraction"):
        _core.validate_model(model)


def test_coupling_flag_must_be_boolean(model):
    model["camera"]["signal_chain"]["coupling"] = 1
    with pytest.raises(ValueError, match="expected true or false"):
        _core.validate_model(model)
    # A structure error is reported by the Python check before the native core is reached.
    bad = copy.deepcopy(model)
    bad["camera"]["signal_chain"]["unknown_flag"] = True
    with pytest.raises(camera_model.ModelError, match="unknown unknown_flag"):
        camera_model.check(bad)


def current_limit_section() -> dict:
    return {"limit": 20.0, "spe_norm": 1.0, "elementary_charge_c": 1.602176634e-19}


def test_optional_variation_settings_are_accepted(model):
    apply_variations(model)
    signal_chain = model["camera"]["signal_chain"]
    signal_chain["sensitivity_shared_between_gains"] = True
    signal_chain["transit_time_compensation"] = {"step": 1.0, "error": 0.1}
    model["camera"]["photodetector"]["timing"]["measurement_error"] = 0.5
    model["camera"]["trigger"]["majority"] = None
    camera_model.check(model)
    assert _core.validate_model(model) == 7


def test_optional_variation_settings_must_be_boolean(model):
    apply_variations(model)
    model["camera"]["signal_chain"]["sensitivity_shared_between_gains"] = 1
    with pytest.raises(ValueError, match="expected true or false"):
        _core.validate_model(model)


def test_shared_sensitivity_needs_equal_sigmas(model):
    apply_variations(model)
    model["camera"]["signal_chain"]["sensitivity_shared_between_gains"] = True
    model["camera"]["signal_chain"]["gain_channels"][1]["sensitivity_relative_sigma"] = 0.03
    with pytest.raises(ValueError, match="sensitivity_shared_between_gains"):
        _core.validate_model(model)


def test_negative_transit_time_error_is_rejected(model):
    apply_variations(model)
    model["camera"]["photodetector"]["timing"]["measurement_error"] = -1.0
    with pytest.raises(ValueError, match="transit_time_error"):
        _core.validate_model(model)


def test_trigger_path_offset_and_current_limit_are_accepted(model):
    model["run"]["trigger_path_offset"] = -3.0
    model["camera"]["trigger"]["current_limit"] = current_limit_section()
    camera_model.check(model)
    assert _core.validate_model(model) == 7


def test_current_limit_structure_errors(model):
    model["camera"]["trigger"]["current_limit"] = current_limit_section()
    model["camera"]["trigger"]["current_limit"].pop("elementary_charge_c")
    with pytest.raises(camera_model.ModelError, match="missing elementary_charge_c"):
        camera_model.check(model)
    model["camera"]["trigger"]["current_limit"] = current_limit_section()
    model["camera"]["trigger"]["current_limit"]["extra"] = 1
    with pytest.raises(camera_model.ModelError, match="unknown extra"):
        camera_model.check(model)


def test_current_limit_native_value_errors(model):
    model["camera"]["trigger"]["current_limit"] = current_limit_section()
    model["camera"]["trigger"]["current_limit"]["limit"] = 0.0
    with pytest.raises(ValueError, match="pixel_current"):
        _core.validate_model(model)


def test_trigger_path_offset_is_not_allowed_for_digital_sums(model):
    model["run"]["trigger_path_offset"] = -3.0
    trigger = model["camera"]["trigger"]
    trigger.update(
        algorithm="digital_sum",
        time_step=1.0,
        pixel_signal=None,
        analog_sum=None,
        digital_sum={
            "threshold": 62,
            "clipping": 85,
            "input_threshold": 0,
            "offset": 0.0,
            "pedestal_subtraction": True,
            "pre_clipping": 0,
            "shaping": [],
            "shaping_centre": 0,
            "prescale": {"multiplier": 1, "divisor": 1},
            "presummation_limit": None,
            "presummation_shift": 0,
            "zero_clipping": "none",
        },
    )
    with pytest.raises(ValueError, match="digital sums"):
        _core.validate_model(model)


def test_photon_delay_must_be_finite(model):
    model["camera"]["signal_chain"]["photon_delay"] = float("nan")
    with pytest.raises(ValueError, match="photon_delay"):
        _core.validate_model(model)


def test_trace_must_hold_whole_fadc_bins(model):
    model["run"]["trace_length"] = 120.5
    with pytest.raises(ValueError, match="whole number of FADC bins"):
        _core.validate_model(model)
