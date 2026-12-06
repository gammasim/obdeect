"""Channel-variations section and AC-coupling flags: structure checks in Python, values natively."""

import copy

import pytest
from obdeect.camera import _core
from obdeect.camera import model as camera_model


def variations_section() -> dict:
    return {
        "qe_relative_sigma": 0.035,
        "gain_relative_sigma": 0.02,
        "voltage_relative_sigma": 0.03,
        "sensitivity_relative_sigma": [0.02, 0.02],
        "pedestal_sigma": [0.75, 0.75],
        "discriminator_threshold_sigma": 0.5,
        "discriminator_gate_length_sigma": 0.1,
        "discriminator_time_over_threshold_sigma": 0.1,
        "transit_time_sigma": 0.2,
        "pedestal_event_sigma": [0.04, 0.04],
        "pedestal_calibration_sigma": [0.0, 0.0],
        "flatfielding": True,
        "voltage": {
            "transit_time": 20.0,
            "transit_time_first_dynode": 9.7,
            "first_dynode_fraction": 0.27,
            "gain_index": 4.0,
        },
    }


def test_variations_absent_is_no_variation(model):
    assert "variations" not in model
    assert camera_model.check(model) is model
    assert _core.validate_model(model) == 7


def test_variations_section_is_accepted(model):
    model["variations"] = variations_section()
    camera_model.check(model)
    assert _core.validate_model(model) == 7


def test_coupling_flags_are_accepted(model):
    model["electronics"]["fadc_ac_coupled"] = True
    model["electronics"]["disc_ac_coupled"] = False
    camera_model.check(model)
    assert _core.validate_model(model) == 7


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (lambda v: v.pop("qe_relative_sigma"), "missing qe_relative_sigma"),
        (lambda v: v.update(extra=1), "unknown extra"),
        (lambda v: v.update(sensitivity_relative_sigma=0.02), "expected a list"),
        (lambda v: v.update(flatfielding=1), "flatfielding: expected true or false"),
        (lambda v: v["voltage"].pop("gain_index"), "missing gain_index"),
        (lambda v: v["voltage"].update(extra=2), "unknown extra"),
    ],
)
def test_variations_structure_errors(model, change, message):
    model["variations"] = variations_section()
    change(model["variations"])
    with pytest.raises(camera_model.ModelError, match=message):
        camera_model.check(model)


def test_variations_native_value_errors(model):
    model["variations"] = variations_section()
    model["variations"]["qe_relative_sigma"] = -0.1
    with pytest.raises(ValueError, match="qe_relative_sigma"):
        _core.validate_model(model)

    model["variations"] = variations_section()
    model["variations"]["pedestal_sigma"] = [0.75, 0.75, 0.75]
    with pytest.raises(ValueError, match="one value per gain"):
        _core.validate_model(model)

    model["variations"] = variations_section()
    model["variations"]["pedestal_calibration_sigma"] = [0.4, 0.6]
    assert _core.validate_model(model) == 7

    model["variations"]["pedestal_calibration_sigma"] = [-0.1, 0.0]
    with pytest.raises(ValueError, match="pedestal_calibration_sigma"):
        _core.validate_model(model)

    model["variations"]["pedestal_calibration_sigma"] = [0.4]
    with pytest.raises(ValueError, match="one value per gain"):
        _core.validate_model(model)

    model["variations"] = variations_section()
    model["variations"]["voltage"]["first_dynode_fraction"] = 1.0
    with pytest.raises(ValueError, match="first_dynode_fraction"):
        _core.validate_model(model)


def test_coupling_flag_must_be_boolean(model):
    model["electronics"]["fadc_ac_coupled"] = 1
    with pytest.raises(ValueError, match="expected true or false"):
        _core.validate_model(model)
    # A structure error is reported by the Python check before the native core is reached.
    bad = copy.deepcopy(model)
    bad["electronics"]["unknown_flag"] = True
    with pytest.raises(camera_model.ModelError, match="unknown unknown_flag"):
        camera_model.check(bad)


def pixel_current_section() -> dict:
    return {"limit_ua": 20.0, "pm_gain": 1.0e4, "spe_norm": 1.0, "elementary_charge_c": 1.609e-19}


def test_optional_variation_settings_are_accepted(model):
    model["variations"] = variations_section()
    model["variations"].update(
        sensitivity_shared_between_gains=True,
        transit_time_error=0.5,
        transit_time_compensate_step=1.0,
        transit_time_compensate_error=0.1,
        discriminator_output_var_percent=10.0,
    )
    model["variations"]["sensitivity_relative_sigma"] = [0.02, 0.02]
    camera_model.check(model)
    assert _core.validate_model(model) == 7


def test_optional_variation_settings_must_be_boolean(model):
    model["variations"] = variations_section()
    model["variations"]["sensitivity_shared_between_gains"] = 1
    with pytest.raises(camera_model.ModelError, match="expected true or false"):
        camera_model.check(model)


def test_shared_sensitivity_needs_equal_sigmas(model):
    model["variations"] = variations_section()
    model["variations"]["sensitivity_shared_between_gains"] = True
    model["variations"]["sensitivity_relative_sigma"] = [0.02, 0.03]
    with pytest.raises(ValueError, match="sensitivity_shared_between_gains"):
        _core.validate_model(model)


def test_negative_transit_time_error_is_rejected(model):
    model["variations"] = variations_section()
    model["variations"]["transit_time_error"] = -1.0
    with pytest.raises(ValueError, match="transit_time_error"):
        _core.validate_model(model)


def test_trigger_path_offset_and_pixel_current_are_accepted(model):
    model["electronics"]["trigger_path_offset"] = -3.0
    model["electronics"]["pixel_current"] = pixel_current_section()
    camera_model.check(model)
    assert _core.validate_model(model) == 7


def test_pixel_current_structure_errors(model):
    model["electronics"]["pixel_current"] = pixel_current_section()
    model["electronics"]["pixel_current"].pop("elementary_charge_c")
    with pytest.raises(camera_model.ModelError, match="missing elementary_charge_c"):
        camera_model.check(model)
    model["electronics"]["pixel_current"] = pixel_current_section()
    model["electronics"]["pixel_current"]["extra"] = 1
    with pytest.raises(camera_model.ModelError, match="unknown extra"):
        camera_model.check(model)


def test_pixel_current_native_value_errors(model):
    model["electronics"]["pixel_current"] = pixel_current_section()
    model["electronics"]["pixel_current"]["limit_ua"] = 0.0
    with pytest.raises(ValueError, match="pixel_current"):
        _core.validate_model(model)


def test_trigger_path_offset_is_not_allowed_for_digital_sums(model):
    model["electronics"]["trigger_path_offset"] = -3.0
    model["trigger"]["kind"] = "digital_sum"
    with pytest.raises(ValueError, match="digital sums"):
        _core.validate_model(model)


def test_photon_delay_must_be_finite(model):
    model["electronics"]["photon_delay"] = float("nan")
    with pytest.raises(ValueError, match="photon_delay"):
        _core.validate_model(model)


def test_trace_must_hold_whole_fadc_bins(model):
    model["electronics"]["trace_length"] = 120.5
    with pytest.raises(ValueError, match="whole number of FADC bins"):
        _core.validate_model(model)
