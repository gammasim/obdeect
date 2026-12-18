"""Camera models: structure checks in Python, value checks in the native core."""

import copy
import json

import pytest
from obdeect.camera import _core, simulate
from obdeect.camera import model as camera_model


def digital_sum_block():
    return {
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
    }


def to_digital_sum(model, **changes):
    """Turn the analog-sum fixture into a digital-sum camera (one kind per camera)."""
    trigger = model["camera"]["trigger"]
    trigger["algorithm"] = "digital_sum"
    trigger["time_step"] = 1.0
    trigger["pixel_signal"] = None
    trigger["analog_sum"] = None
    trigger["digital_sum"] = {**digital_sum_block(), **changes}
    return model


def test_summary(model):
    summary = camera_model.summary(model)
    assert summary["pixels"] == 7
    assert summary["gains"] == 2
    assert summary["trigger"] == "analog_sum"


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (lambda m: m["camera"].pop("trigger"), "missing trigger"),
        (lambda m: m.update(extra=1), "unknown extra"),
        (lambda m: m.update(schema="other"), "schema must be"),
        (lambda m: m.update(schema_version="2.0.0"), "unsupported schema_version"),
        (lambda m: m["camera"]["pixels"].update(shape="octagon"), "pixels.shape"),
        (lambda m: m["camera"]["trigger"].update(algorithm="sum"), "trigger.algorithm"),
        (lambda m: m["camera"]["trigger"].update(pixel_signal=None), "pixel_signal"),
        (lambda m: m["camera"]["signal_chain"].update(gain_channels=[]), "non-empty list"),
        (lambda m: m["camera"]["pixels"]["layout"].pop("nsb_rate"), "missing nsb_rate"),
        (
            lambda m: m["camera"]["signal_chain"]["gain_channels"][1].update(name="mid_gain"),
            "names must be high_gain",
        ),
    ],
)
def test_structure_errors(model, change, message):
    change(model)
    with pytest.raises(camera_model.ModelError, match=message):
        camera_model.check(model)


def test_ignored_settings_are_listed(model):
    model["provenance"]["ignored"] = [{"name": "gain_variation", "value": 0.02}]
    camera_model.check(model)
    assert camera_model.summary(model)["ignored_settings"] == ["gain_variation"]


def test_applied_upstream_is_optional_and_checked(model):
    model["provenance"]["applied_upstream"] = [
        {"name": "camera_transmission", "applied_by": "ray_tracing", "value": 0.9}
    ]
    camera_model.check(model)
    model["provenance"]["applied_upstream"][0]["extra"] = 1
    with pytest.raises(camera_model.ModelError, match=r"applied_upstream\[0\]: unknown extra"):
        camera_model.check(model)


def test_digital_sum_needs_no_analog_pulse(model):
    to_digital_sum(model)
    camera_model.check(model)
    assert _core.validate_model(model) == 7


def test_digital_sum_parameters_and_presum_are_read(model):
    # Digital-sum fields of the FlashCam chain (docs/camera/model.md, "Digital sum").
    to_digital_sum(
        model,
        pedestal_subtraction=False,
        shaping=[1, 1, -1, -1],
        zero_clipping="after_shaping",
        prescale={"multiplier": 42, "divisor": 256},
        presummation_shift=1,
        presummation_limit=127,
    )
    model["camera"]["trigger"]["groups"][0]["presum_from"] = [[1], [], [2], [], [3], [], [4]]
    camera_model.check(model)
    assert _core.validate_model(model) == 7


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (
            lambda m: m["camera"]["trigger"]["digital_sum"].update(colour=1),
            "unknown colour",
        ),
        (
            lambda m: m["camera"]["trigger"]["digital_sum"].update(prescale={"multiplier": 1}),
            "missing divisor",
        ),
        (
            lambda m: m["camera"]["trigger"]["groups"][0].update(presum_from=[1]),
            "one list per member",
        ),
        (
            lambda m: m["camera"]["trigger"]["digital_sum"].update(zero_clipping="sometimes"),
            "zero clipping",
        ),
    ],
)
def test_digital_sum_key_errors(model, change, message):
    to_digital_sum(model)
    change(model)
    with pytest.raises((camera_model.ModelError, ValueError), match=message):
        camera_model.check(model)
        _core.validate_model(model)


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (lambda m: m["camera"]["pixels"]["layout"].update(relative_qe=[1.0]), "relative_qe"),
        (lambda m: m["camera"]["pixels"]["layout"].update(enabled=[2] * 7), "0 or 1"),
        (
            lambda m: m["camera"]["trigger"]["groups"][0]["pixels"].append(9),
            "required flag|outside|unknown pixel",
        ),
        (
            lambda m: m["camera"]["photodetector"]["detection_efficiency"].update(
                x=[1.0, 1.0, 2.0]
            ),
            "increasing",
        ),
        (lambda m: m.update(name=True), "expected a string"),
        (
            lambda m: m["camera"]["readout"]["window"].update(bins=0),
            "bins",
        ),
    ],
)
def test_native_value_errors(model, change, message):
    bad = copy.deepcopy(model)
    change(bad)
    with pytest.raises((ValueError, camera_model.ModelError), match=message):
        camera_model.check(bad)
        _core.validate_model(bad)


def test_optional_trigger_keys(model):
    # Optional majority fields default to inactive values; a model with them is accepted.
    camera_model.check(model)
    _core.validate_model(model)
    trigger = model["camera"]["trigger"]
    trigger.update(
        algorithm="majority",
        time_step=0.25,
        pixel_signal={
            "amplitude": 2.0,
            "coupling": False,
            "pulse_shape": trigger["pixel_signal"]["pulse_shape"],
        },
        analog_sum=None,
        majority={
            "threshold": 20.0,
            "threshold_sigma": 0.0,
            "threshold_scaling": 1.0,
            "gate_length": 4.0,
            "gate_length_sigma": 0.0,
            "gate_strict": True,
            "hysteresis": 0.0,
            "time_over_threshold": 0.5,
            "time_over_threshold_sigma": 0.0,
            "signal_integral_threshold": 0.0,
            "output_amplitude": 42.0,
            "output_amplitude_sigma_percent": 0.0,
            "rise_time": 0.25,
            "fall_time": 0.25,
            "multiplicity_offset": -0.5,
        },
        sector_output={"minimum_time": 0.0, "minimum_signal_sum": 0.0},
    )
    camera_model.check(model)
    assert _core.validate_model(model) == 7


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (
            lambda m: m["camera"]["trigger"]["majority"].update(gate_strict=1),
            "gate_strict",
        ),
        (
            lambda m: m["camera"]["trigger"]["majority"].update(multiplicity_offset=0.6),
            "multiplicity_offset",
        ),
        (
            lambda m: m["camera"]["trigger"]["majority"].update(threshold_scaling=0.0),
            "threshold_scale",
        ),
        (lambda m: m["run"].update(store_photoelectrons=-2), "store_photoelectrons"),
    ],
)
def test_trigger_value_errors(model, change, message):
    trigger = model["camera"]["trigger"]
    trigger["algorithm"] = "majority"
    trigger["analog_sum"] = None
    trigger["majority"] = {
        "threshold": 20.0,
        "threshold_scaling": 1.0,
        "gate_length": 4.0,
        "gate_strict": False,
        "hysteresis": 0.0,
        "signal_integral_threshold": 0.0,
        "output_amplitude": 0.0,
        "rise_time": 0.0,
        "fall_time": 0.0,
        "time_over_threshold": 0.0,
    }
    bad = copy.deepcopy(model)
    change(bad)
    with pytest.raises((ValueError, camera_model.ModelError), match=message):
        camera_model.check(bad)
        _core.validate_model(bad)


def test_load(tmp_path, model):
    path = tmp_path / "camera.json"
    path.write_text(json.dumps(model), encoding="utf-8")
    assert camera_model.load(path) == model
    path.write_text("{", encoding="utf-8")
    with pytest.raises(camera_model.ModelError, match="not valid JSON"):
        camera_model.load(path)


def test_filter_window_angle_reference(model):
    # The window needs its filter table and an angle reference (pixel_normal or camera_axis).
    model["camera"]["entrance"]["window"] = {
        "type": "filter",
        "filter": {
            "u": [0.0, 1.0],
            "v": [300.0, 600.0],
            "values": [1, 1, 0, 0],
            "angle": "pixel_normal",
        },
    }
    camera_model.check(model)
    _core.validate_model(model)
    model["camera"]["entrance"]["window"]["filter"]["angle"] = "camera_axis"
    camera_model.check(model)
    assert _core.validate_model(model) == 7
    model["camera"]["entrance"]["window"]["filter"]["angle"] = "incidence"
    with pytest.raises(camera_model.ModelError, match="angle"):
        camera_model.check(model)
    with pytest.raises(ValueError, match="pixel_normal or camera_axis"):
        _core.validate_model(model)


def test_traced_window_applies_no_filter(model):
    model["camera"]["entrance"]["window"] = {"type": "traced"}
    camera_model.check(model)
    assert _core.validate_model(model) == 7


@pytest.mark.parametrize("multiplicity", [0, -1, 1.5, True])
def test_trigger_group_multiplicity_must_be_an_integer_of_at_least_one(model, multiplicity):
    model["camera"]["trigger"]["groups"][0]["multiplicity"] = multiplicity
    with pytest.raises(camera_model.ModelError, match=r"multiplicity: expected an integer >= 1"):
        camera_model.check(model)


def test_presum_by_trigger_kind(model):
    # Pre-summation: majority and digital sum groups accept it, analog sums do not.
    group = model["camera"]["trigger"]["groups"][0]
    group["pixels"] = [0, 1]
    group["required"] = [0, 0]
    group["multiplicity"] = 1
    group["presum_from"] = [[2, 3], []]
    model["camera"]["trigger"]["algorithm"] = "majority"
    model["camera"]["trigger"]["analog_sum"] = None
    model["camera"]["trigger"]["majority"] = {
        "threshold": 20.0,
        "threshold_scaling": 1.0,
        "gate_length": 4.0,
        "gate_strict": False,
        "hysteresis": 0.0,
        "signal_integral_threshold": 0.0,
        "output_amplitude": 0.0,
        "rise_time": 0.0,
        "fall_time": 0.0,
        "time_over_threshold": 0.0,
    }
    camera_model.check(model)
    assert _core.validate_model(model) == 7
    model["camera"]["trigger"]["algorithm"] = "analog_sum"
    model["camera"]["trigger"]["majority"] = None
    model["camera"]["trigger"]["analog_sum"] = {"threshold": 20.0, "clipping": 0.0, "offset": 0.0}
    with pytest.raises((ValueError, camera_model.ModelError), match="presum_from|pre-summation"):
        camera_model.check(model)
        _core.validate_model(model)


def test_optics_section_is_optional_and_accepted(model):
    camera_model.check(model)
    model["optics"] = {"focal_length": 28.0, "effective_focal_length": 29.237}
    assert camera_model.check(model) is model
    assert _core.validate_model(model) == 7
    model["optics"]["effective_focal_length"] = 0.0  # unknown
    _core.validate_model(model)


@pytest.mark.parametrize(
    ("optics", "message"),
    [
        ({"focal_length": 28.0}, "missing effective_focal_length"),
        ({"effective_focal_length": 29.0}, "missing focal_length"),
        ({"focal_length": 28.0, "effective_focal_length": 0.0, "x": 1}, "unknown x"),
    ],
)
def test_optics_structure_errors(model, optics, message):
    model["optics"] = optics
    with pytest.raises(camera_model.ModelError, match=message):
        camera_model.check(model)


@pytest.mark.parametrize(
    ("focal", "effective"),
    [
        (0.0, 0.0),
        (-28.0, 0.0),
        (28.0, 1.3 * 28.0),
        (28.0, 0.5 * 28.0),
        (28.0, -1.0),
    ],
)
def test_optics_value_errors(model, focal, effective):
    model["optics"] = {"focal_length": focal, "effective_focal_length": effective}
    camera_model.check(model)
    with pytest.raises(ValueError, match="optics"):
        _core.validate_model(model)


def test_pixel_frame_and_mirror_class_are_optional_and_accepted(model):
    assert camera_model.check(model) is model
    assert _core.validate_model(model) == 7
    model["camera"]["pixels"].update(frame="sim_telarray")
    assert camera_model.check(model) is model
    assert _core.validate_model(model) == 7
    model["camera"]["pixels"].update(frame="T", mirror_class=1)
    assert camera_model.check(model) is model
    assert _core.validate_model(model) == 7
    # A dual-mirror camera in the T frame has its pixel normals along -z.
    model["camera"]["pixels"]["mirror_class"] = 2
    layout = model["camera"]["pixels"]["layout"]
    layout["nz"] = [-v for v in layout["nz"]]
    assert camera_model.check(model) is model
    assert _core.validate_model(model) == 7


@pytest.mark.parametrize(("mirror_class", "sign"), [(2, 1.0), (1, -1.0)])
def test_t_frame_normals_must_follow_the_mirror_class(model, mirror_class, sign):
    """Class 2: light along -z, normals with nz < 0; class 1: along +z, nz > 0."""
    model["camera"]["pixels"].update(frame="T", mirror_class=mirror_class)
    layout = model["camera"]["pixels"]["layout"]
    layout["nz"] = [sign * abs(v) for v in layout["nz"]]
    message = f"mirror_class {mirror_class} needs nz [<>] 0"
    with pytest.raises(camera_model.ModelError, match=message):
        camera_model.check(model)
    with pytest.raises(ValueError, match=message):
        _core.validate_model(model)


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (lambda m: m["camera"]["pixels"].update(frame="T"), 'frame "T" needs mirror_class'),
        (lambda m: m["camera"]["pixels"].update(frame=None), None),
        (lambda m: m["camera"]["pixels"].update(mirror_class=2), "is given with"),
        (
            lambda m: m["camera"]["pixels"].update(frame="sim_telarray", mirror_class=1),
            "is given with",
        ),
        (lambda m: m["camera"]["pixels"].update(frame="t", mirror_class=2), "frame"),
        (lambda m: m["camera"]["pixels"].update(frame="telescope", mirror_class=2), "frame"),
        (lambda m: m["camera"]["pixels"].update(frame="T", mirror_class=0), "1 or 2"),
        (lambda m: m["camera"]["pixels"].update(frame="T", mirror_class=3), "1 or 2"),
        (lambda m: m["camera"]["pixels"].update(frame="T", mirror_class=-2), "1 or 2"),
    ],
)
def test_pixel_frame_and_mirror_class_rules(model, change, message):
    change(model)
    if message is None:  # null is the same as absent
        assert camera_model.check(model) is model
        assert _core.validate_model(model) == 7
        return
    with pytest.raises(camera_model.ModelError, match=message):
        camera_model.check(model)
    with pytest.raises(ValueError, match=message):
        _core.validate_model(model)


@pytest.mark.parametrize("mirror_class", [2.0, True, "2"])
def test_mirror_class_must_be_an_integer(model, mirror_class):
    model["camera"]["pixels"].update(frame="T", mirror_class=mirror_class)
    with pytest.raises(camera_model.ModelError, match="1 or 2"):
        camera_model.check(model)
    with pytest.raises(ValueError):
        _core.validate_model(model)


def test_nsb_spectrum_and_skip_cut_are_optional(model):
    # Absent = the NSB uses amplitude_pdf and no telescope is skipped.
    camera_model.check(model)
    model["camera"]["photodetector"]["single_pe_response"]["amplitude_pdf_nsb"] = {
        "x": [0.0, 0.5, 1.0],
        "y": [0.0, 1.0, 0.0],
    }
    model["run"].update(min_photons=250.0, min_photoelectrons=3)
    camera_model.check(model)
    assert _core.validate_model(model) == 7


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (
            lambda m: m["camera"]["photodetector"]["single_pe_response"].update(
                amplitude_pdf_nsb={"x": [1.0, 0.5], "y": [0.0, 1.0]}
            ),
            "increasing",
        ),
        (
            lambda m: m["camera"]["photodetector"]["single_pe_response"].update(
                amplitude_pdf_nsb=[0.0, 1.0]
            ),
            "amplitude_pdf_nsb",
        ),
        (lambda m: m["run"].update(min_photons=-1.0), "min_photons"),
        (lambda m: m["run"].update(min_photoelectrons=-1), "min_photoelectrons"),
        (lambda m: m["run"].update(min_photoelectrons=1.5), "min_photoelectrons"),
    ],
)
def test_nsb_spectrum_and_skip_cut_value_errors(model, change, message):
    bad = copy.deepcopy(model)
    change(bad)
    with pytest.raises((ValueError, camera_model.ModelError), match=message):
        camera_model.check(bad)
        _core.validate_model(bad)


@pytest.mark.parametrize("field", ["enabled", "required"])
def test_native_rejects_out_of_range_byte_values(model, field):
    if field == "enabled":
        model["camera"]["pixels"]["layout"][field][0] = 256
    else:
        model["camera"]["trigger"]["groups"][0][field][0] = 256
    with pytest.raises(ValueError, match="integer out of range"):
        _core.validate_model(model)


def test_spe_mean_uses_camera_sampler():
    assert simulate.spe_mean([0.0, 1.0, 2.0], [0.25, 0.5, 0.25]) == pytest.approx(
        0.9333333333333333, abs=1e-6
    )
    assert simulate.spe_mean([0.0, 2.0, 4.0], [0.25, 0.5, 0.25]) == pytest.approx(
        1.8666666666666667, abs=1e-6
    )
    with pytest.raises(ValueError, match="positive integral"):
        simulate.spe_mean([0.0, 1.0, 2.0], [0.0, 0.0, 0.0])
