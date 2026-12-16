"""Camera models built from resolved simulation-model bundles (obdeect.camera.bundle).

Unit tests use small synthetic bundles written to a temporary directory. The bundle-root test
builds a model from every resolved bundle under OBDEECT_BUNDLE_ROOT, when that is set.
"""

import json
import math
import os
from pathlib import Path

import numpy as np
import pytest
from obdeect.camera import _core, cli
from obdeect.camera import bundle as bundle_model
from obdeect.camera import model as camera_schema

ANALOG_STEP_NS = 0.25
TRACE_START_NS = 0.0
PIXEL_CM = [
    (0.0, 0.0),
    (4.0, 0.0),
    (-4.0, 0.0),
    (2.0, 3.46),
    (-2.0, 3.46),
    (2.0, -3.46),
    (-2.0, -3.46),
]


def _entry(value, instrument="TEL-design"):
    return {
        "value": value,
        "owner": instrument,
        "parameter_version": "1.0.0",
        "schema_version": "1.0.0",
    }


def _ecsv(path, columns, units):
    """Write an ECSV table in the astropy layout (header lines with names and units)."""
    lines = ["# %ECSV 1.0", "# ---"]
    for name in columns:
        unit = f", unit: {units[name]}" if name in units else ""
        lines.append(f"# - {{name: {name}{unit}, datatype: float64}}")
    lines.append(" ".join(columns))
    rows = zip(*columns.values())
    for row in rows:
        lines.append(" ".join(str(item) for item in row))
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")


def _variation(scope, sigma, *, relative=False, shared_across=None):
    item = {
        "scope": scope,
        "relative": relative,
        "distribution": {"type": "gaussian", "sigma": sigma},
    }
    if shared_across is not None:
        item["shared_across"] = shared_across
    return item


def _record(root, path, value, *, instrument="TEL-design"):
    """Store a canonical record (its value) under a path."""
    root["parameters"][path] = _entry(value, instrument)


def _table(root, directory, path, columns, units, name, field="table"):
    """Write an ECSV asset and store its table reference at a field of the record value."""
    relative = f"assets/TEL/{path}/{name}"
    _ecsv(Path(root["dir"]) / relative, columns, units)
    entry = root["parameters"].get(path)
    value = dict(entry["value"]) if entry else {}
    if field == "table":
        value["table"] = relative
    else:
        value[field] = {"table": relative}
    _record(root, path, value)


def make_site_bundle(directory):
    """Write a synthetic site bundle (night-sky scaling and airmass)."""
    parameters = {
        "environment.nsb.airmass_scaling": _entry(
            {
                "airglow_fraction": {"value": 0.84},
                "airmass_model": "garstang_1989",
                "extinction_coefficient": {"value": 0.29},
            },
            "OBS-North",
        ),
        "environment.nsb.scaling": _entry({"value": 1.0}, "OBS-North"),
    }
    _write_document(directory, "OBS-North", parameters)
    return Path(directory)


def _write_document(directory, instrument, parameters, absent=()):
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    document = {
        "format": "ctao.simulation-model.resolved",
        "format_version": "1.0.0",
        "model_version": "8.0.0",
        "instrument": instrument,
        "design": "TEL-design",
        "parameters": parameters,
        "absent": sorted(absent),
    }
    (directory / "model.json").write_text(
        json.dumps(document, indent=2, sort_keys=True), encoding="utf-8"
    )


def make_telescope_bundle(
    directory,
    *,
    algorithm="analog_sum",
    gains=2,
    sipm=False,
    dual=False,
    members_presummed=False,
    overrides=None,
    surface=None,
    modules=None,
    tilted_layout=False,
    intensity_templates=(),
    pixel_rotation=0.0,
):
    """Write a synthetic telescope bundle with a 7-pixel hexagon camera.

    The records follow the canonical layout read by ``bundle_model``. ``overrides`` replaces
    whole records (for the unsupported-feature and error tests).
    """
    directory = Path(directory)
    root = {"dir": directory, "parameters": {}}
    channels = ["high_gain", "low_gain"][:gains]
    _record(root, "telescope.camera.signal_chain.sampling_rate", {"value": 1.0, "unit": "GHz"})
    _record(root, "telescope.camera.readout.simulated_samples", {"value": 40})
    # The digital sum needs a trigger window starting at sample 0 (no discriminator offset).
    _record(
        root,
        "telescope.camera.trigger.simulation_window",
        {"samples": {"value": 40}, "start": {"value": 0 if algorithm == "digital_sum" else 3}},
    )
    _record(
        root, "telescope.camera.readout.window", {"bins": {"value": 16}, "offset": {"value": 4}}
    )
    _record(root, "telescope.camera.photodetector.photon_delay", {"value": 2.0, "unit": "ns"})
    _record(root, "telescope.camera.signal_chain.ac_coupled", {"value": True})
    _record(root, "telescope.camera.signal_chain.gain_channels", channels)
    _record(
        root,
        "telescope.camera.signal_chain.single_photoelectron_amplitude",
        {
            "channels": {
                c: {"value": 25.0 if c == "high_gain" else 1.3, "unit": "count"} for c in channels
            }
        },
    )
    _record(
        root,
        "telescope.camera.signal_chain.noise",
        {"channels": {c: {"value": 6.0, "unit": "count"} for c in channels}},
    )
    _record(
        root,
        "telescope.camera.signal_chain.saturation",
        {"channels": {c: {"value": 4095.0, "unit": "count"} for c in channels}},
    )
    variation = [_variation("channel", 0.02, relative=True)]
    _record(
        root,
        "telescope.camera.signal_chain.sensitivity",
        {
            "channels": {
                c: {"value": 1.0, "unit": "ct / mV", "variations": variation} for c in channels
            }
        },
    )
    if gains == 2:
        _record(root, "telescope.camera.signal_chain.gain_ratio_variation", {"value": 0.0})
    _record(
        root,
        "telescope.camera.signal_chain.pedestal",
        {
            "channels": {
                c: {
                    "nominal": {"value": 400.0, "unit": "count"},
                    "variations": [
                        _variation("channel", 0.4),
                        _variation("event", 0.04, shared_across="telescope_channels"),
                    ],
                }
                for c in channels
            },
        },
    )
    _record(
        root,
        "telescope.camera.photodetector.transit_time_compensation",
        {"uncertainty": {"value": 0.0, "unit": "ns"}, "step": {"value": 0.0, "unit": "ns"}},
    )
    _record(root, "telescope.camera.readout.long_event_window", {"enabled": False})
    _record(root, "telescope.camera.window.global_transmission", {"value": 1.0})
    _record(root, "telescope.camera.window.degradation", {"factor": 1.0})
    _record(root, "telescope.camera.window.model", {"selected": "filter"})
    _table(
        root,
        directory,
        "telescope.camera.window.filter.transmission",
        {"wavelength": [200.0, 1000.0], "transmission": [1.0, 1.0]},
        {"wavelength": "nm"},
        "filter.ecsv",
    )
    _table(
        root,
        directory,
        "telescope.camera.nsb.pixel_rate",
        {"pixel_id": list(range(len(PIXEL_CM))), "pixel_rate": [0.2] * len(PIXEL_CM)},
        {"pixel_rate": "GHz"},
        "nsb_pixel_rate.ecsv",
    )
    if not sipm:
        _record(root, "telescope.camera.photodetector.pmt.collection_efficiency", {"value": 1.0})
    _record(root, "telescope.camera.photodetector.flat_fielding", {"enabled": True})
    _record(
        root,
        "telescope.camera.photodetector.transit_time_variation",
        {
            "photoelectron_jitter": {"value": 0.7, "unit": "ns"},
            "event_jitter": {"value": 0.36, "unit": "ns"},
            "pixel_offset": {"value": 0.0, "unit": "ns"},
            "calibration_uncertainty": {"value": 0.0, "unit": "ns"},
        },
    )
    _record(
        root,
        "telescope.camera.photodetector.gain",
        {"value": 40000.0, "variations": [_variation("channel", 0.02, relative=True)]},
    )
    _table(
        root,
        directory,
        "telescope.camera.photodetector.detection_efficiency",
        {"wavelength": [300.0, 400.0, 500.0], "efficiency": [0.2, 0.3, 0.25]},
        {"wavelength": "nm"},
        "qe.ecsv",
    )
    efficiency = root["parameters"]["telescope.camera.photodetector.detection_efficiency"]
    efficiency["value"]["variations"] = [_variation("channel", 0.06, relative=True)]
    _table(
        root,
        directory,
        "telescope.camera.photodetector.single_photoelectron_response",
        {"amplitude": [0.0, 0.5, 1.0, 1.5], "response": [0.5, 0.4, 0.2, 0.1]},
        {},
        "spe.ecsv",
    )
    time = [float(t) for t in np.arange(0.0, 8.0, 0.5)]
    pulse = [math.exp(-0.5 * (t - 2.0) ** 2) for t in time]
    if intensity_templates:
        # Long form: single-p.e. rows per gain plus intensity-dependent rows.
        rows = {"template_kind": [], "gain": [], "intensity": [], "time": [], "amplitude": []}
        for label in ("HG", "LG"):
            for t, a in zip(time, pulse):
                for key, value in zip(rows, ("single_pe", label, 1.0, t, a)):
                    rows[key].append(value)
        # Synthetic intensity-dependent templates: complete pulses, 50 and 80 times the peak.
        for intensity, peak in ((100.0, 50.0), (1000.0, 80.0)):
            for label in intensity_templates:
                for t, a in zip(time, pulse):
                    for key, value in zip(
                        rows, ("intensity_dependent", label, intensity, t, peak * a)
                    ):
                        rows[key].append(value)
        _table(
            root,
            directory,
            "telescope.camera.signal_chain.pulse_shape",
            rows,
            {"time": "ns"},
            "pulse.ecsv",
        )
    else:
        _table(
            root,
            directory,
            "telescope.camera.signal_chain.pulse_shape",
            {
                "time": time,
                "amplitude": pulse,
                "amplitude_low_gain": [0.5 * a for a in pulse],
            },
            {"time": "ns"},
            "pulse.ecsv",
        )
    _record(root, "telescope.camera.rotation", {"value": 0.0, "unit": "deg"})
    _record(root, "telescope.camera.number_of_pixels", {"value": len(PIXEL_CM)})
    _record(
        root,
        "telescope.camera.pixel.type",
        {
            "value": [
                {
                    "type_id": 1,
                    "light_guide_shape": {
                        "type": "hexagon",
                        "rotation": {"value": 0.0, "unit": "deg"},
                    },
                    "light_guide_diameter": {"value": 0.05, "unit": "m"},
                }
            ]
        },
    )
    layout = {
        "pixel_id": list(range(len(PIXEL_CM))),
        "type_id": [1] * len(PIXEL_CM),
        "x": [p[0] for p in PIXEL_CM],
        "y": [p[1] for p in PIXEL_CM],
        "module": list(modules) if modules is not None else [1] * len(PIXEL_CM),
        "z_offset": [0.0] * len(PIXEL_CM),
        "rotation": [pixel_rotation] + [0.0] * (len(PIXEL_CM) - 1),
        "normal_x": [0.1 if tilted_layout else 0.0] + [0.0] * (len(PIXEL_CM) - 1),
        "normal_y": [0.0] * len(PIXEL_CM),
    }
    _table(
        root,
        directory,
        "telescope.camera.pixel.layout",
        layout,
        {"x": "cm", "y": "cm", "z_offset": "cm", "rotation": "deg"},
        "layout.ecsv",
    )
    ids = list(range(len(PIXEL_CM)))
    _table(
        root,
        directory,
        "telescope.camera.pixel.enabled",
        {"pixel_id": ids, "enabled": [True] * len(PIXEL_CM)},
        {},
        "enabled.ecsv",
    )
    _table(
        root,
        directory,
        "telescope.camera.photodetector.relative_detection_efficiency",
        {"pixel_id": ids, "relative_detection_efficiency": [1.0] * len(PIXEL_CM)},
        {},
        "relative_detection_efficiency.ecsv",
    )
    _table(
        root,
        directory,
        "telescope.camera.photodetector.relative_gain",
        {"pixel_id": ids, "relative_gain": [1.0] * len(PIXEL_CM)},
        {},
        "relative_gain.ecsv",
    )
    _record(
        root, "telescope.optics.design", {"selected": "dual_mirror" if dual else "single_mirror"}
    )
    _record(root, "telescope.optics.focal_length", {"value": 28.0, "unit": "m"})
    if surface is not None:
        _record(root, "telescope.camera.focal_surface", surface)
    _record(
        root, "telescope.derived.effective_focal_length", {"mean": {"value": 29.2, "unit": "m"}}
    )
    _record(root, "telescope.optics.primary.degradation", {"factor": {"value": 0.8}})
    if dual:
        _record(root, "telescope.optics.secondary.degradation", {"factor": {"value": 1.0}})
    _record(root, "telescope.camera.trigger.pixel.maximum_current", {"value": 20.0, "unit": "uA"})
    _record(
        root,
        "telescope.camera.trigger.pixel.signal",
        {"amplitude": {"value": 6.5, "unit": "mV"}, "ac_coupled": {"value": True}},
    )
    _table(
        root,
        directory,
        "telescope.camera.trigger.pixel.signal",
        {"time": time, "amplitude": [math.exp(-0.5 * (t - 2.0) ** 2) for t in time]},
        {"time": "ns"},
        "disc.ecsv",
        field="pulse_shape",
    )
    _record(root, "telescope.camera.trigger.logic", _trigger_logic(algorithm))
    if algorithm == "digital_sum":
        # Pixel-trigger signal inputs are masked for the digital sum.
        root["parameters"].pop("telescope.camera.trigger.pixel.signal")
    if sipm:
        _record(root, "telescope.camera.photodetector.type", {"selected": "sipm"})
        _record(root, "telescope.camera.photodetector.sipm.cell_count", {"value": 14400})
        root["parameters"]["telescope.camera.photodetector.gain"] = _entry({
            "variations": [_variation("channel", 0.05, relative=True)]
        })
    else:
        _record(root, "telescope.camera.photodetector.type", {"selected": "pmt"})
        _record(root, "telescope.camera.photodetector.pmt.gain_voltage_index", {"value": 4.5})
        _record(
            root,
            "telescope.camera.photodetector.pmt.transit_time_voltage_response",
            {
                "total": {"value": 24.7, "unit": "ns"},
                "cathode_to_first_dynode": {"value": 9.0, "unit": "ns"},
                "first_dynode_voltage": {"value": 350.0, "unit": "V"},
                "total_voltage": {"value": 1066.0, "unit": "V"},
                "voltage_variation": {"value": 0.04},
            },
        )
    _write_groups(root, directory, presummed=members_presummed)
    for path, value in (overrides or {}).items():
        root["parameters"][path] = _entry(value)
    _write_document(directory, "TEL-01", root["parameters"])
    return directory


def _trigger_logic(algorithm):
    """Return the value of telescope.camera.trigger.logic for one trigger type."""
    common = {
        "type": algorithm,
        "threshold": {"value": 7.45, "unit": "mV"},
        "delay_compensation": {"value": 0.0, "unit": "ns"},
    }
    if algorithm == "analog_sum":
        return {
            **common,
            "threshold": {"value": 200.0, "unit": "mV"},
            "clipping": {"value": 9999.0, "unit": "mV"},
            "shaping_offset": {"value": 0.0, "unit": "ns"},
        }
    if algorithm == "digital_sum":
        return {
            **common,
            "threshold": {"value": 12.0, "unit": "count"},
            "clipping": {"value": 255.0, "unit": "count"},
            "ignore_below": {"value": 0.0, "unit": "count"},
            "input_clipping": {"value": 1000.0, "unit": "count"},
            "shaping_offset": {"value": 0.0, "unit": "ns"},
            "pedestal_subtraction": {"value": True},
            "shaping_normalization": {"value": False},
            "zero_clipping": {"value": "after_shaping"},
            "prescale": {"multiplier": {"value": 1}, "divisor": {"value": 1}},
            "presum": {"maximum": {"value": None}, "bit_shift": {"value": 0}},
        }
    return {
        **common,
        "threshold": {
            "value": 7.45,
            "unit": "mV",
            "variations": [_variation("channel", 0.25)],
        },
        "threshold_scaling": {"value": 1.0},
        "gate_length": {
            "value": 6.0,
            "unit": "ns",
            "strict": True,
            "variations": [_variation("channel", 0.07)],
        },
        "hysteresis": {"value": 0.0, "unit": "mV"},
        "time_over_threshold": {
            "value": 0.15,
            "unit": "ns",
            "variations": [_variation("channel", 0.01)],
        },
        "signal_integral_threshold": {"value": 0.0, "unit": "mV ns", "variations": []},
        "output_amplitude": {
            "value": 1.0,
            "unit": "mV",
            "variations": [_variation("channel", 0.1, relative=True)],
        },
        "rise_time": {"value": 0.0, "unit": "ns"},
        "fall_time": {"value": 0.0, "unit": "ns"},
        "multiplicity_offset": {"value": -0.5},
        "minimum_time": {"value": 0.5, "unit": "ns"},
        "minimum_signal_sum": {"value": 7.8, "unit": "mV ns"},
    }


def _write_groups(root, directory, *, presummed):
    # Group 0 has its own multiplicity 2; group 1 takes the telescope multiplicity (3).
    groups = {
        "group_id": [0, 1],
        "group_order": [0, 1],
        "use_default_multiplicity": [0, 1],
        "multiplicity": [2, 0],
    }
    _record(root, "telescope.camera.trigger.group.multiplicity", {"value": 3})
    _table(root, directory, "telescope.camera.trigger.group.definition", groups, {}, "groups.ecsv")
    # Original columns: a member is the rows of one member_order; pixel_order 0 is its head.
    members = {
        "group_id": [],
        "member_order": [],
        "pixel_order": [],
        "pixel_id": [],
        "required": [],
    }

    def add(group, member, pixel_order, pixel, required=0):
        members["group_id"].append(group)
        members["member_order"].append(member)
        members["pixel_order"].append(pixel_order)
        members["pixel_id"].append(pixel)
        members["required"].append(required)

    add(0, 0, 0, 0)
    add(0, 1, 0, 1)
    add(0, 2, 0, 2)
    if presummed:
        add(0, 2, 1, 3)
    add(1, 0, 0, 3)
    add(1, 1, 0, 4)
    add(1, 2, 0, 5)
    _table(root, directory, "telescope.camera.trigger.group.members", members, {}, "members.ecsv")


def _load_document(directory):
    return json.loads((Path(directory) / "model.json").read_text(encoding="utf-8"))


def _edit_document(directory, edit):
    """Apply ``edit(parameters)`` to the parameters of a written telescope bundle."""
    document = _load_document(directory)
    edit(document["parameters"])
    (Path(directory) / "model.json").write_text(
        json.dumps(document, indent=2, sort_keys=True), encoding="utf-8"
    )


def _replace_table(directory, path, columns, units, name):
    """Replace the table of an existing record of a written telescope bundle."""
    document = _load_document(directory)
    relative = f"assets/TEL/{path}/{name}"
    _ecsv(Path(directory) / relative, columns, units)
    document["parameters"][path]["value"] = {"table": relative}
    (Path(directory) / "model.json").write_text(
        json.dumps(document, indent=2, sort_keys=True), encoding="utf-8"
    )


def _write_model(tmp_path, bundle_dir, site_dir, **kwargs):
    return bundle_model.camera_model_from_bundle(
        bundle_dir,
        analog_step_ns=ANALOG_STEP_NS,
        trace_start_ns=TRACE_START_NS,
        site_bundle_dir=site_dir,
        **kwargs,
    )


@pytest.fixture
def site(tmp_path):
    return make_site_bundle(tmp_path / "site")


def test_analog_sum_model_is_valid_and_follows_canonical_records(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    model = _write_model(tmp_path, telescope, site)
    camera_schema.check(model)
    _core.validate_model(model)
    assert model["camera"]["trigger"]["algorithm"] == "analog_sum"
    assert model["camera"]["trigger"]["analog_sum"]["threshold"] == pytest.approx(200.0)
    assert model["camera"]["trigger"]["delay_compensation"] == pytest.approx(0.0)
    assert "gate_length" not in model["camera"]["trigger"]["analog_sum"]
    assert model["camera"]["trigger"]["majority"] is None
    assert model["camera"]["trigger"]["time_step"] == pytest.approx(1.0 / (1.0 * 4))
    assert model["run"]["trace_length"] == pytest.approx(40.0 / 1.0)
    assert model["camera"]["readout"]["window"]["bins"] == 16
    assert model["camera"]["readout"]["window"]["offset"] == pytest.approx(-4.0)
    assert model["run"]["trigger_path_offset"] == pytest.approx(-3.0)
    airmass = model["conditions"]["night_sky"]["airmass_scaling"]
    assert airmass["airglow_fraction"] == pytest.approx(0.84)
    assert airmass["extinction_coefficient"] == pytest.approx(0.29)


def test_skip_cuts_and_photoelectron_list_follow_the_sim_telarray_settings(tmp_path, site):
    # Absent settings: no skip cut and no photoelectron list.
    model = _write_model(tmp_path, make_telescope_bundle(tmp_path / "plain"), site)
    assert model["run"]["min_photons"] == 0.0
    assert model["run"]["min_photoelectrons"] == 0
    assert "store_photoelectrons" not in model["run"]
    settings = {
        "software.telescope_simulation.photon_threshold": {"value": 300},
        "software.telescope_simulation.photoelectron_threshold": {"value": 25},
        "software.telescope_simulation.store_photoelectrons": {"value": 20},
    }
    telescope = make_telescope_bundle(tmp_path / "cuts", overrides=settings)
    model = _write_model(tmp_path, telescope, site)
    _core.validate_model(model)
    assert model["run"]["min_photons"] == 300.0
    assert model["run"]["min_photoelectrons"] == 25
    assert model["run"]["store_photoelectrons"] == 20
    # Negative values are off, as in sim_telarray.
    off = {path: {"value": -1} for path in settings}
    model = _write_model(tmp_path, make_telescope_bundle(tmp_path / "off", overrides=off), site)
    assert model["run"]["min_photons"] == 0.0
    assert model["run"]["min_photoelectrons"] == 0
    assert "store_photoelectrons" not in model["run"]


def test_skip_cuts_keep_fractional_photon_threshold_and_reject_bad_values(tmp_path, site):
    fractional = {"software.telescope_simulation.photon_threshold": {"value": 300.5}}
    telescope = make_telescope_bundle(tmp_path / "frac", overrides=fractional)
    model = _write_model(tmp_path, telescope, site)
    assert model["run"]["min_photons"] == pytest.approx(300.5)
    for bad in (float("nan"), float("inf")):
        overrides = {"software.telescope_simulation.photon_threshold": {"value": bad}}
        telescope = make_telescope_bundle(tmp_path / f"bad{bad}", overrides=overrides)
        with pytest.raises(ValueError, match="must be finite"):
            _write_model(tmp_path, telescope, site)
    fractional_count = {"software.telescope_simulation.photoelectron_threshold": {"value": 2.5}}
    telescope = make_telescope_bundle(tmp_path / "count", overrides=fractional_count)
    with pytest.raises(ValueError, match="integer count"):
        _write_model(tmp_path, telescope, site)


def test_high_gain_only_templates(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel", intensity_templates=("HG",))
    high, low = _write_model(tmp_path, telescope, site)["camera"]["signal_chain"]["gain_channels"]
    assert len(high["intensity_templates"]) == 2
    assert "intensity_templates" not in low
    assert low["pulse_shape"] == high["pulse_shape"]


def test_secondary_degradation_map_requires_explicit_ignore(tmp_path, site):
    path = "telescope.optics.secondary.degradation"
    node = {"factor": {"value": 1.0}, "map": {"value": "map.ecsv"}}
    telescope = make_telescope_bundle(tmp_path / "tel", dual=True, overrides={path: node})
    with pytest.raises(ValueError, match="secondary.degradation.map"):
        _write_model(tmp_path, telescope, site)


def test_majority_absolute_sigma_units(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel", algorithm="majority")

    def change_units(parameters):
        fields = parameters["telescope.camera.trigger.logic"]["value"]
        fields["threshold_scaling"]["value"] = 2.0
        for key, unit, scale in (
            ("threshold", "V", 1e-3),
            ("gate_length", "s", 1e-9),
            ("time_over_threshold", "s", 1e-9),
        ):
            fields[key]["unit"] = unit
            fields[key]["value"] *= scale
            fields[key]["variations"][0]["distribution"]["sigma"] *= scale

    _edit_document(telescope, change_units)
    trigger = _write_model(tmp_path, telescope, site)["camera"]["trigger"]["majority"]
    assert trigger["threshold_sigma"] == pytest.approx(0.5)
    assert trigger["gate_length_sigma"] == pytest.approx(0.07)
    assert trigger["time_over_threshold_sigma"] == pytest.approx(0.01)


def test_majority_fields_and_output_variation_in_percent(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel", algorithm="majority")
    model = _write_model(tmp_path, telescope, site)
    trigger = model["camera"]["trigger"]["majority"]
    assert model["camera"]["trigger"]["algorithm"] == "majority"
    assert trigger["gate_strict"] is True
    assert trigger["gate_length"] == pytest.approx(6.0)
    assert trigger["multiplicity_offset"] == pytest.approx(-0.5)
    assert model["camera"]["trigger"]["time_step"] == pytest.approx(0.25)
    assert trigger["output_amplitude_sigma_percent"] == pytest.approx(10.0)
    assert trigger["threshold_sigma"] == pytest.approx(0.25)
    assert trigger["gate_length_sigma"] == pytest.approx(0.07)
    assert model["camera"]["trigger"]["groups"][0]["multiplicity"] == 2


def test_digital_sum_fields(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel", algorithm="digital_sum", gains=1)
    model = _write_model(tmp_path, telescope, site)
    trigger = model["camera"]["trigger"]["digital_sum"]
    assert model["camera"]["trigger"]["algorithm"] == "digital_sum"
    assert trigger["threshold"] == 12
    assert trigger["clipping"] == 255
    assert trigger["zero_clipping"] == "after_shaping"
    assert trigger["prescale"] == {"multiplier": 1, "divisor": 1}
    assert trigger["presummation_limit"] is None
    assert trigger["shaping"] == []
    assert trigger["pedestal_subtraction"] is True
    assert "trigger_path_offset" not in model["run"]
    assert model["camera"]["trigger"]["pixel_signal"] is None


def test_digital_sum_shaping_is_rebinned(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel", algorithm="digital_sum", gains=1)
    _ecsv(
        telescope / "assets/TEL/telescope.camera.trigger.logic.shaping/shape.ecsv",
        {"sample": [0.0, 1.0, 2.0], "coefficient": [1.0, 2.0, 1.0]},
        {},
    )
    document = _load_document(telescope)
    document["parameters"]["telescope.camera.trigger.logic"]["value"]["shaping"] = {
        "table": "assets/TEL/telescope.camera.trigger.logic.shaping/shape.ecsv"
    }
    (telescope / "model.json").write_text(json.dumps(document), encoding="utf-8")
    model = _write_model(tmp_path, telescope, site)
    assert model["camera"]["trigger"]["digital_sum"]["shaping"] == [1, 2, 1]
    assert model["camera"]["trigger"]["digital_sum"]["shaping_centre"] == 1


@pytest.mark.parametrize("zero_clipping", ["none", "after_shaping", "after_presummation"])
def test_digital_sum_zero_clipping_names(tmp_path, site, zero_clipping):
    telescope = make_telescope_bundle(tmp_path / "tel", algorithm="digital_sum", gains=1)
    document = _load_document(telescope)
    document["parameters"]["telescope.camera.trigger.logic"]["value"]["zero_clipping"] = {
        "value": zero_clipping
    }
    (telescope / "model.json").write_text(json.dumps(document), encoding="utf-8")
    model = _write_model(tmp_path, telescope, site)
    assert model["camera"]["trigger"]["digital_sum"]["zero_clipping"] == zero_clipping


def test_one_gain_model(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel", gains=1)
    model = _write_model(tmp_path, telescope, site)
    assert len(model["camera"]["signal_chain"]["gain_channels"]) == 1
    assert model["camera"]["signal_chain"]["sensitivity_shared_between_gains"] is False
    assert "pedestal_sigma" in model["camera"]["signal_chain"]["gain_channels"][0]
    camera_schema.check(model)


def test_two_gain_model_with_shared_sensitivity(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel", gains=2)
    model = _write_model(tmp_path, telescope, site)
    gains = model["camera"]["signal_chain"]["gain_channels"]
    assert len(gains) == 2
    assert gains[1]["amplitude"] == pytest.approx(1.3)
    assert model["camera"]["signal_chain"]["sensitivity_shared_between_gains"] is True
    assert all("pedestal_event_sigma" in gain for gain in gains)


def test_two_gain_sensitivity_difference_is_unsupported(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel", gains=2)
    overrides = {
        "telescope.camera.signal_chain.sensitivity": {
            "channels": {
                "high_gain": {"value": 1.0, "unit": "ct / mV"},
                "low_gain": {"value": 0.5, "unit": "ct / mV"},
            }
        }
    }
    document = _load_document(telescope)
    for path, value in overrides.items():
        document["parameters"][path] = _entry(value)
    (telescope / "model.json").write_text(json.dumps(document), encoding="utf-8")
    with pytest.raises(ValueError, match="sensitivity.channels.low_gain"):
        _write_model(tmp_path, telescope, site)


FILTER_COLUMNS = {"wavelength": [300.0, 400.0, 500.0, 600.0], "transmission": [0.5, 0.6, 0.7, 0.8]}
REFRACTIVE_COLUMNS = {"wavelength": [300.0, 600.0], "refractive_index": [1.5, 1.48]}
TRANSMITTANCE_COLUMNS = {"wavelength": [300.0, 600.0], "transmittance": [0.5, 0.95]}
TRACED_GEOMETRY = {
    "shape": "sphere",
    "radius_of_curvature": {"value": 3.5, "unit": "m"},
    "thickness": {"value": 0.005, "unit": "m"},
    "aperture_diameter": {"value": 1.2, "unit": "m"},
    "outer_diameter": {"value": 1.3, "unit": "m"},
    "flange_offset": {"value": 0.02, "unit": "m"},
}


def _add_window(directory, parameters, tables=None):
    """Add window parameters and their ECSV tables (path: (columns, units, file name))."""
    directory = Path(directory)
    document = _load_document(directory)
    for path, (columns, units, name) in (tables or {}).items():
        relative = f"assets/TEL-design/{path}/{name}"
        _ecsv(directory / relative, columns, units)
        document["parameters"][path] = _entry({"table": relative})
    for path, value in parameters.items():
        document["parameters"][path] = _entry(value)
    (directory / "model.json").write_text(json.dumps(document, indent=2), encoding="utf-8")


def _remove_parameters(directory, paths):
    """Remove parameters from a written telescope bundle (the document only)."""
    document = _load_document(directory)
    for path in paths:
        del document["parameters"][path]
    (Path(directory) / "model.json").write_text(json.dumps(document, indent=2), encoding="utf-8")


def _filter_window(directory):
    _add_window(
        directory,
        {"telescope.camera.window.model": {"selected": "filter"}},
        {
            "telescope.camera.window.filter.transmission": (
                FILTER_COLUMNS,
                {"wavelength": "nm"},
                "camera_filter-1.0.0.ecsv",
            )
        },
    )


def _traced_window(directory):
    _remove_parameters(directory, ["telescope.camera.window.filter.transmission"])
    _add_window(
        directory,
        {
            "telescope.camera.window.model": {"selected": "traced"},
            "telescope.camera.window.traced.geometry": TRACED_GEOMETRY,
        },
        {
            "telescope.camera.window.traced.refractive_index": (
                REFRACTIVE_COLUMNS,
                {"wavelength": "nm"},
                "camera_window_refractive_index-1.0.0.ecsv",
            ),
            "telescope.camera.window.traced.internal_transmittance": (
                TRANSMITTANCE_COLUMNS,
                {"wavelength": "nm"},
                "camera_window_internal_transmittance-1.0.0.ecsv",
            ),
        },
    )


def test_filter_window_is_the_detection_filter(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    _filter_window(telescope)
    model = _write_model(tmp_path, telescope, site)
    window = model["camera"]["entrance"]["window"]
    assert window["type"] == "filter"
    assert window["filter"]["v"] == [300.0, 400.0, 500.0, 600.0]
    assert window["filter"]["values"][:4] == [0.5, 0.6, 0.7, 0.8]
    assert "telescope.camera.window.filter.transmission" in model["provenance"]["parameters"]


def test_traced_window_applies_no_camera_filter(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    _traced_window(telescope)
    model = _write_model(tmp_path, telescope, site)
    assert model["camera"]["entrance"]["window"] == {"type": "traced"}


def test_traced_window_with_a_filter_table_does_not_apply_the_filter(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    _traced_window(telescope)
    _add_window(
        telescope,
        {"telescope.camera.window.model": {"selected": "traced"}},
        {
            "telescope.camera.window.filter.transmission": (
                FILTER_COLUMNS,
                {"wavelength": "nm"},
                "camera_filter-1.0.0.ecsv",
            )
        },
    )
    model = _write_model(tmp_path, telescope, site)
    assert model["camera"]["entrance"]["window"] == {"type": "traced"}


def test_filter_window_with_a_traced_window_applies_the_filter(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    _filter_window(telescope)
    _add_window(
        telescope,
        {
            "telescope.camera.window.traced.geometry": TRACED_GEOMETRY,
        },
    )
    model = _write_model(tmp_path, telescope, site)
    assert model["camera"]["entrance"]["window"]["type"] == "filter"


def test_filter_window_needs_its_transmission_table(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    _remove_parameters(telescope, ["telescope.camera.window.filter.transmission"])
    with pytest.raises(ValueError, match="missing parameter"):
        _write_model(tmp_path, telescope, site)


def test_sipm_camera_has_cell_count_and_no_voltage_relation(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel", sipm=True, gains=1)
    model = _write_model(tmp_path, telescope, site)
    assert model["camera"]["photodetector"]["sipm"]["cell_count"] == 14400
    assert model["camera"]["photodetector"]["collection_efficiency"] == pytest.approx(1.0)
    assert model["camera"]["photodetector"]["pmt"] is None
    assert model["camera"]["photodetector"]["gain"]["value"] == pytest.approx(1.0)


def test_pmt_voltage_relation(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    model = _write_model(tmp_path, telescope, site)
    voltage = model["camera"]["photodetector"]["pmt"]
    assert voltage["transit_time"] == pytest.approx(24.7)
    assert voltage["first_dynode_fraction"] == pytest.approx(350.0 / 1066.0)
    assert voltage["gain_index"] == pytest.approx(4.5)
    assert voltage["relative_sigma"] == pytest.approx(0.04)


def test_pixel_layout_units_are_converted(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    model = _write_model(tmp_path, telescope, site)
    assert model["camera"]["pixels"]["layout"]["x"][1] == pytest.approx(0.04)
    assert model["camera"]["pixels"]["layout"]["y"][3] == pytest.approx(0.0346)
    assert model["camera"]["pixels"]["size"] == pytest.approx(0.05)
    assert model["camera"]["pixels"]["shape"] == "hexagon"


def test_dual_mirror_pixels_are_in_the_telescope_frame(tmp_path, site):
    single = _write_model(tmp_path, make_telescope_bundle(tmp_path / "single"), site)
    model = _write_model(tmp_path, make_telescope_bundle(tmp_path / "dual", dual=True), site)
    camera_schema.check(model)
    _core.validate_model(model)
    pixels, reference = model["camera"]["pixels"], single["camera"]["pixels"]
    assert (pixels["frame"], pixels["mirror_class"]) == ("T", 2)
    assert "frame" not in reference
    assert "mirror_class" not in reference
    assert pixels["rotation"] == pytest.approx(reference["rotation"])
    for key in ("x", "y", "z"):
        assert pixels["layout"][key] == pytest.approx(reference["layout"][key])
    for key in ("nx", "ny", "nz"):
        assert pixels["layout"][key] == pytest.approx([-v for v in reference["layout"][key]])
    assert all(nz < 0 for nz in pixels["layout"]["nz"])


def test_nsb_scale_multiplies_rates_and_switches_autoscale_off(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    model = _write_model(tmp_path, telescope, site, night_sky_scaling=2.0)
    assert model["camera"]["pixels"]["layout"]["nsb_rate"][0] == pytest.approx(0.2 * 0.8 * 2.0)
    assert model["conditions"]["night_sky"]["airmass_scaling"] is None


def test_nsb_rates_are_read_by_pixel_id_and_unit(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    # Rows in reverse order, in MHz: the same rates as 0.2 GHz, matched by pixel id.
    ids = list(range(len(PIXEL_CM)))[::-1]
    rates = [200.0 + 10.0 * pixel_id for pixel_id in ids]
    _replace_table(
        telescope,
        "telescope.camera.nsb.pixel_rate",
        {"pixel_id": ids, "pixel_rate": rates},
        {"pixel_rate": "MHz"},
        "nsb_pixel_rate.ecsv",
    )
    model = _write_model(tmp_path, telescope, site)
    nsb = model["camera"]["pixels"]["layout"]["nsb_rate"]
    expected = [0.2 + 0.01 * pixel_id for pixel_id in range(len(PIXEL_CM))]
    assert nsb == pytest.approx([value * 0.8 for value in expected])


def test_nsb_rate_table_must_cover_the_layout(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    _replace_table(
        telescope,
        "telescope.camera.nsb.pixel_rate",
        {"pixel_id": [0, 1], "pixel_rate": [0.2, 0.2]},
        {"pixel_rate": "GHz"},
        "nsb_pixel_rate.ecsv",
    )
    with pytest.raises(ValueError, match="pixel_rate has 2 pixel ids"):
        _write_model(tmp_path, telescope, site)


def test_unsupported_active_feature_is_rejected_unless_ignored(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    document = _load_document(telescope)
    timing = document["parameters"]["telescope.camera.photodetector.transit_time_variation"]
    timing["value"]["calibration_uncertainty"] = {"value": 0.2, "unit": "ns"}
    (telescope / "model.json").write_text(json.dumps(document), encoding="utf-8")
    with pytest.raises(ValueError, match="transit_time_variation.calibration_uncertainty"):
        _write_model(tmp_path, telescope, site)
    model = _write_model(
        tmp_path,
        telescope,
        site,
        ignore_unsupported=(
            "telescope.camera.photodetector.transit_time_variation.calibration_uncertainty",
        ),
    )
    ignored = model["provenance"]["ignored"]
    assert [entry["name"] for entry in ignored] == [
        "telescope.camera.photodetector.transit_time_variation.calibration_uncertainty"
    ]


def _set_flat_fielding(telescope, value):
    document = _load_document(telescope)
    document["parameters"]["telescope.camera.photodetector.flat_fielding"] = _entry(value)
    (telescope / "model.json").write_text(json.dumps(document), encoding="utf-8")


def test_flatfielding_is_read_from_the_flat_fielding_record(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    _set_flat_fielding(telescope, {"enabled": False})
    model = _write_model(tmp_path, telescope, site)
    assert model["camera"]["photodetector"]["equalisation"]["flatfielding"] is False


def test_ignore_of_inactive_feature_is_rejected(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    with pytest.raises(ValueError, match="not active unsupported"):
        _write_model(
            tmp_path,
            telescope,
            site,
            ignore_unsupported=("telescope.camera.readout.long_event_window",),
        )


def test_presummed_analog_sum_is_rejected(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel", members_presummed=True)
    with pytest.raises(ValueError, match="group.members=presummed pixels"):
        _write_model(tmp_path, telescope, site)


def test_trigger_default_multiplicity_is_read_from_the_record(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    _edit_document(
        telescope,
        lambda parameters: parameters.update({
            "telescope.camera.trigger.group.multiplicity": _entry({"value": 5})
        }),
    )
    model = _write_model(tmp_path, telescope, site)
    # Group 0 keeps its own multiplicity 2; group 1 uses the default 5.
    assert [group["multiplicity"] for group in model["camera"]["trigger"]["groups"]] == [2, 5]


def test_trigger_multiplicity_below_one_is_rejected(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    _replace_table(
        telescope,
        "telescope.camera.trigger.group.definition",
        {
            "group_id": [0, 1],
            "group_order": [0, 1],
            "kind": ["analogsum", "analogsum"],
            "use_default_multiplicity": [0, 0],
            "multiplicity": [2, 0],
        },
        {},
        "groups.ecsv",
    )
    with pytest.raises(ValueError, match="group 1 has multiplicity 0"):
        _write_model(tmp_path, telescope, site)


def test_trigger_member_pixel_orders_must_be_contiguous(tmp_path, site):
    telescope = make_telescope_bundle(
        tmp_path / "tel", algorithm="majority", members_presummed=True
    )
    _replace_table(
        telescope,
        "telescope.camera.trigger.group.members",
        {
            "group_id": [0, 0, 0, 1, 1, 1],
            "member_order": [0, 1, 2, 0, 1, 2],
            "pixel_order": [0, 0, 2, 0, 0, 0],
            "pixel_id": [0, 1, 2, 3, 4, 5],
            "required": [0, 0, 0, 0, 0, 0],
        },
        {},
        "members.ecsv",
    )
    with pytest.raises(ValueError, match="pixel orders must be contiguous"):
        _write_model(tmp_path, telescope, site)


def test_trigger_member_orders_must_be_contiguous(tmp_path, site):
    telescope = make_telescope_bundle(
        tmp_path / "tel", algorithm="majority", members_presummed=True
    )
    _replace_table(
        telescope,
        "telescope.camera.trigger.group.members",
        {
            "group_id": [0, 0, 0, 1, 1, 1],
            "member_order": [0, 2, 3, 0, 1, 2],
            "pixel_order": [0, 0, 0, 0, 0, 0],
            "pixel_id": [0, 1, 2, 3, 4, 5],
            "required": [0, 0, 0, 0, 0, 0],
        },
        {},
        "members.ecsv",
    )
    with pytest.raises(ValueError, match="member orders must be contiguous"):
        _write_model(tmp_path, telescope, site)


def test_trigger_members_may_not_reference_undefined_groups(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    _replace_table(
        telescope,
        "telescope.camera.trigger.group.members",
        {
            "group_id": [0, 1, 2],
            "member_order": [0, 0, 0],
            "pixel_order": [0, 0, 0],
            "pixel_id": [0, 3, 5],
            "required": [0, 0, 0],
        },
        {},
        "members.ecsv",
    )
    with pytest.raises(ValueError, match="undefined group ids \\[2\\]"):
        _write_model(tmp_path, telescope, site)


def test_trigger_group_ids_must_be_unique(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    _replace_table(
        telescope,
        "telescope.camera.trigger.group.definition",
        {
            "group_id": [0, 0],
            "group_order": [0, 1],
            "kind": ["analogsum", "analogsum"],
            "use_default_multiplicity": [0, 0],
            "multiplicity": [2, 2],
        },
        {},
        "groups.ecsv",
    )
    with pytest.raises(ValueError, match="Trigger group ids must be unique"):
        _write_model(tmp_path, telescope, site)


def test_trigger_output_is_independent_of_member_row_order(tmp_path, site):
    telescope = make_telescope_bundle(
        tmp_path / "tel", algorithm="majority", members_presummed=True
    )
    expected = _write_model(tmp_path, telescope, site)["camera"]["trigger"]["groups"]
    _replace_table(
        telescope,
        "telescope.camera.trigger.group.members",
        {
            "group_id": [1, 0, 1, 0, 0, 1, 0],
            "member_order": [2, 2, 0, 1, 0, 1, 2],
            "pixel_order": [0, 1, 0, 0, 0, 0, 0],
            "pixel_id": [5, 3, 3, 1, 0, 4, 2],
            "required": [0, 0, 0, 0, 0, 0, 0],
        },
        {},
        "members.ecsv",
    )
    actual = _write_model(tmp_path, telescope, site)["camera"]["trigger"]["groups"]
    assert actual == expected


def test_required_pixel_of_a_presummed_member_is_rejected(tmp_path, site):
    telescope = make_telescope_bundle(
        tmp_path / "tel", algorithm="majority", members_presummed=True
    )
    _replace_table(
        telescope,
        "telescope.camera.trigger.group.members",
        {
            "group_id": [0, 0, 0, 1, 1, 1],
            "member_order": [0, 1, 1, 0, 1, 2],
            "pixel_order": [0, 0, 1, 0, 0, 0],
            "pixel_id": [0, 1, 3, 3, 4, 5],
            "required": [0, 0, 1, 0, 0, 0],
        },
        {},
        "members.ecsv",
    )
    with pytest.raises(ValueError, match="Only the head of a trigger member may be required"):
        _write_model(tmp_path, telescope, site)


def test_pmt_without_gain_value_is_an_error(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    _edit_document(
        telescope,
        lambda parameters: parameters.update({
            "telescope.camera.photodetector.gain": _entry({"variations": []})
        }),
    )
    with pytest.raises(ValueError, match="photodetector.gain has no value"):
        _write_model(tmp_path, telescope, site)


def test_pmt_without_collection_efficiency_is_an_error(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    _edit_document(
        telescope,
        lambda parameters: parameters.pop(
            "telescope.camera.photodetector.pmt.collection_efficiency"
        ),
    )
    with pytest.raises(ValueError, match="collection_efficiency is required for pmt"):
        _write_model(tmp_path, telescope, site)


def test_zero_collection_efficiency_is_kept(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    _edit_document(
        telescope,
        lambda parameters: parameters.update({
            "telescope.camera.photodetector.pmt.collection_efficiency": _entry({"value": 0.0})
        }),
    )
    model = _write_model(tmp_path, telescope, site)
    assert model["camera"]["photodetector"]["collection_efficiency"] == 0.0


def test_two_gains_without_gain_correlation_are_an_error(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    _edit_document(
        telescope,
        lambda parameters: parameters.pop("telescope.camera.signal_chain.gain_ratio_variation"),
    )
    with pytest.raises(ValueError, match="gain_ratio_variation is required for two gains"):
        _write_model(tmp_path, telescope, site)


@pytest.mark.parametrize("samples", [20, 41])
def test_unequal_trigger_window_is_accepted(tmp_path, site, samples):
    telescope = make_telescope_bundle(tmp_path / "tel")
    _edit_document(
        telescope,
        lambda parameters: parameters.update({
            "telescope.camera.trigger.simulation_window": _entry({
                "samples": {"value": samples},
                "start": {"value": 3},
            })
        }),
    )
    run = _write_model(tmp_path, telescope, site)["run"]
    # disc_bins sets the trigger window length independently of the simulated trace.
    rate = _write_model(tmp_path, telescope, site)["camera"]["digitiser"]["sampling_rate"]
    assert run["trigger_length"] == pytest.approx(samples / rate)
    assert run["trigger_path_offset"] == pytest.approx(-3 / rate)


@pytest.mark.parametrize("unit", ["%", "m"])
def test_efficiency_units(tmp_path, site, unit):
    telescope = make_telescope_bundle(tmp_path / "tel")
    _replace_table(
        telescope,
        "telescope.camera.photodetector.detection_efficiency",
        {"wavelength": [300.0, 400.0], "efficiency": [0.5, 0.8]},
        {"wavelength": "nm", "efficiency": unit},
        "qe.ecsv",
    )
    if unit == "m":
        with pytest.raises(ValueError, match="Cannot convert unit"):
            _write_model(tmp_path, telescope, site)
        return
    model = _write_model(tmp_path, telescope, site)
    curve = model["camera"]["photodetector"]["detection_efficiency"]
    assert curve["y"] == pytest.approx([0.005, 0.008])


def test_non_integer_trigger_window_is_rejected(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    _edit_document(
        telescope,
        lambda parameters: parameters.update({
            "telescope.camera.trigger.simulation_window": _entry({
                "samples": {"value": 20.5},
                "start": {"value": 3},
            })
        }),
    )
    with pytest.raises(ValueError, match="trigger window samples must be an integer"):
        _write_model(tmp_path, telescope, site)


def test_presummed_majority_group_is_kept(tmp_path, site):
    telescope = make_telescope_bundle(
        tmp_path / "tel", algorithm="majority", members_presummed=True
    )
    model = _write_model(tmp_path, telescope, site)
    assert model["camera"]["trigger"]["groups"][0]["presum_from"] == [[], [], [3]]


def test_wrong_bundle_format_is_rejected(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    document = _load_document(telescope)
    document["format"] = "other"
    (telescope / "model.json").write_text(json.dumps(document), encoding="utf-8")
    with pytest.raises(ValueError, match="not a resolved simulation-model bundle"):
        _write_model(tmp_path, telescope, site)


def test_site_bundle_is_required(tmp_path):
    telescope = make_telescope_bundle(tmp_path / "tel")
    with pytest.raises(ValueError, match="site_bundle_dir is required"):
        bundle_model.camera_model_from_bundle(
            telescope, analog_step_ns=ANALOG_STEP_NS, trace_start_ns=TRACE_START_NS
        )


def test_pixel_count_mismatch_is_rejected(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    document = _load_document(telescope)
    document["parameters"]["telescope.camera.number_of_pixels"] = _entry({"value": 9})
    (telescope / "model.json").write_text(json.dumps(document), encoding="utf-8")
    with pytest.raises(ValueError, match="number_of_pixels=9"):
        _write_model(tmp_path, telescope, site)


def test_readout_window_larger_than_trace_is_rejected(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    document = _load_document(telescope)
    document["parameters"]["telescope.camera.readout.window"] = _entry({
        "bins": {"value": 64},
        "offset": {"value": 0},
    })
    (telescope / "model.json").write_text(json.dumps(document), encoding="utf-8")
    with pytest.raises(ValueError, match="readout window"):
        _write_model(tmp_path, telescope, site)


def test_missing_record_names_the_path(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    document = _load_document(telescope)
    del document["parameters"]["telescope.camera.trigger.pixel.maximum_current"]
    (telescope / "model.json").write_text(json.dumps(document), encoding="utf-8")
    with pytest.raises(ValueError, match="telescope.camera.trigger.pixel.maximum_current"):
        _write_model(tmp_path, telescope, site)


def test_provenance_lists_canonical_paths_and_asset_hashes(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    model = _write_model(tmp_path, telescope, site)
    parameters = model["provenance"]["parameters"]
    assert model["provenance"]["model_version"] == "8.0.0"
    assert model["provenance"]["telescope"] == "TEL-01"
    assert "telescope.camera.trigger.logic" in parameters
    assert "environment.nsb.airmass_scaling" in parameters
    assert parameters["telescope.camera.signal_chain.pulse_shape"] == "1.0.0"


def test_model_is_byte_reproducible(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    first = json.dumps(_write_model(tmp_path, telescope, site), sort_keys=True)
    second = json.dumps(_write_model(tmp_path, telescope, site), sort_keys=True)
    assert first == second


# A quadratic focal surface: z(r) = R sum p_i (r / R)^(2 i) with R = 2 m (relative to the vertex,
# z(r) - z(0) = p1 r^2 / R = -0.25 r^2 m).
QUADRATIC_SURFACE = {
    "shape": {
        "type": "normalized_even_polynomial",
        "reference_radius": {"value": 2.0, "unit": "m"},
        "coefficients": {"p0": {"value": 1.0}, "p1": {"value": -0.5}, "p2": {"value": 0.0}},
    }
}


def test_module_optical_axis_height_is_module_mean_of_surface(tmp_path, site):
    """sim_telarray pixels_parallel=3: pixels look along the optical axis, and the module height
    is the mean surface height at the pixel radii (sim_imaging.c:7206, :7225-7226, :7242)."""
    surface = {**QUADRATIC_SURFACE, "pixel_orientation": "module_optical_axis"}
    modules = [1, 1, 1, 2, 2, 2, 2]
    telescope = make_telescope_bundle(tmp_path / "tel", surface=surface, modules=modules)
    model = _write_model(tmp_path, telescope, site)
    radius_squared = np.array([(x / 100.0) ** 2 + (y / 100.0) ** 2 for x, y in PIXEL_CM])
    heights = -0.25 * radius_squared
    expected = np.empty(len(PIXEL_CM))
    for module in (1, 2):
        selected = np.asarray(modules) == module
        expected[selected] = heights[selected].mean()
    assert np.allclose(model["camera"]["pixels"]["layout"]["z"], expected, rtol=0.0, atol=1e-12)
    assert np.allclose(model["camera"]["pixels"]["layout"]["nx"], 0.0, atol=1e-15)
    assert np.allclose(model["camera"]["pixels"]["layout"]["ny"], 0.0, atol=1e-15)
    assert np.allclose(model["camera"]["pixels"]["layout"]["nz"], 1.0, atol=1e-15)


@pytest.mark.parametrize(
    "surface", [None, {**QUADRATIC_SURFACE, "pixel_orientation": "module_focal_surface_normal"}]
)
def test_per_pixel_rotation_is_rejected(tmp_path, site, surface):
    telescope = make_telescope_bundle(tmp_path / "tel", surface=surface, pixel_rotation=15.0)
    with pytest.raises(ValueError, match="Unsupported per-pixel rotation"):
        _write_model(tmp_path, telescope, site)


def test_module_focal_surface_normal_is_normal_at_module_centre(tmp_path, site):
    """sim_telarray pixels_parallel=2: the module normal is (-s x/r, -s y/r) at the module centre
    of gravity, with slope s = dz/dr = 2 p1 r / R = -0.5 r (sim_imaging.c:7262-7266)."""
    surface = {**QUADRATIC_SURFACE, "pixel_orientation": "module_focal_surface_normal"}
    modules = [1, 1, 1, 1, 2, 2, 2]
    telescope = make_telescope_bundle(tmp_path / "tel", surface=surface, modules=modules)
    model = _write_model(tmp_path, telescope, site)
    members = np.asarray(modules) == 1
    x = np.array([p[0] for p in PIXEL_CM])[members] / 100.0
    y = np.array([p[1] for p in PIXEL_CM])[members] / 100.0
    xm, ym = x.mean(), y.mean()
    r = math.hypot(xm, ym)
    slope = -0.5 * r
    assert model["camera"]["pixels"]["layout"]["nx"][0] == pytest.approx(-slope * xm / r)
    assert model["camera"]["pixels"]["layout"]["ny"][0] == pytest.approx(-slope * ym / r)
    assert model["camera"]["pixels"]["layout"]["nx"][0] == pytest.approx(0.5 * xm)


def test_module_optical_axis_rejects_manual_pixel_alignment(tmp_path, site):
    """sim_telarray refuses manual pixel alignment with pixels_parallel=1 (sim_imaging.c:7236)."""
    surface = {**QUADRATIC_SURFACE, "pixel_orientation": "module_optical_axis"}
    telescope = make_telescope_bundle(tmp_path / "tel", surface=surface, tilted_layout=True)
    with pytest.raises(ValueError, match="manual rotations or normals"):
        _write_model(tmp_path, telescope, site)


def test_unknown_pixel_orientation_is_rejected(tmp_path, site):
    surface = {**QUADRATIC_SURFACE, "pixel_orientation": "per_pixel"}
    telescope = make_telescope_bundle(tmp_path / "tel", surface=surface)
    with pytest.raises(ValueError, match="pixel orientation 'per_pixel'"):
        _write_model(tmp_path, telescope, site)


def test_intensity_dependent_templates_are_read_per_gain(tmp_path, site):
    """The templates (ascending intensity, complete pulses, not normalised) are the model's
    intensity_templates of each gain; the single-p.e. pulse stays normalised to 1."""
    telescope = make_telescope_bundle(tmp_path / "tel", intensity_templates=("HG", "LG"))
    model = _write_model(tmp_path, telescope, site)
    assert model["provenance"]["ignored"] == []
    for gain in model["camera"]["signal_chain"]["gain_channels"]:
        templates = gain["intensity_templates"]
        assert [t["intensity"] for t in templates] == [100.0, 1000.0]
        assert max(templates[0]["pulse_shape"]["y"]) == pytest.approx(50.0)
        assert max(templates[1]["pulse_shape"]["y"]) == pytest.approx(80.0)
        assert max(gain["pulse_shape"]["y"]) == pytest.approx(1.0)
    assert (
        "intensity_templates"
        not in _write_model(tmp_path, make_telescope_bundle(tmp_path / "lin"), site)["camera"][
            "signal_chain"
        ]["gain_channels"][0]
    )


def test_pixel_height_is_relative_to_the_focal_vertex(tmp_path, site):
    """The pixel heights exclude p0 (the vertex offset, camera_offset = p0 R in sim_telarray,
    sim_config.c:4508-4510): pixel z = sum_{i>=1} p_i (r/R)^(2i) (sim_imaging.c:7229, :7345). The
    photon hit z of the stream C frame is also measured from the vertex (stream_trace.hpp:194-200),
    so the two references agree. QUADRATIC_SURFACE has p0 = 1 (2 m offset) that must not appear."""
    surface = {**QUADRATIC_SURFACE, "pixel_orientation": "per_pixel"}
    telescope = make_telescope_bundle(tmp_path / "tel", surface=surface)
    with pytest.raises(ValueError, match="pixel orientation 'per_pixel'"):
        _write_model(tmp_path, telescope, site)
    surface = {**QUADRATIC_SURFACE, "pixel_orientation": "module_optical_axis"}
    # One module per pixel: the module height is then the pixel's own surface height.
    telescope = make_telescope_bundle(tmp_path / "tel2", surface=surface, modules=list(range(1, 8)))
    model = _write_model(tmp_path, telescope, site)
    radius_squared = np.array([(x / 100.0) ** 2 + (y / 100.0) ** 2 for x, y in PIXEL_CM])
    assert np.allclose(
        model["camera"]["pixels"]["layout"]["z"], -0.25 * radius_squared, rtol=0.0, atol=1e-12
    )
    # The pixel heights are not offset by the 2 m vertex.
    assert np.max(np.abs(model["camera"]["pixels"]["layout"]["z"])) < 0.5


# ---------------------------------------------------------- bundles under OBDEECT_BUNDLE_ROOT

BUNDLE_ROOT = os.environ.get("OBDEECT_BUNDLE_ROOT")


def _site_of(telescope):
    marker = telescope.split("-")[0][-1:]
    return "OBS-North" if marker == "N" else "OBS-South"


def _bundle_cases():
    """Telescope bundles with a camera; site, illuminator and shared bundles have none."""
    if not BUNDLE_ROOT:
        return []
    cases = []
    for version in sorted(p for p in Path(BUNDLE_ROOT).iterdir() if p.is_dir()):
        for bundle in sorted(p for p in version.iterdir() if (p / "model.json").is_file()):
            document = _load_document(bundle)
            if any(name.startswith("telescope.camera.") for name in document["parameters"]):
                cases.append(bundle)
    return cases


@pytest.mark.skipif(not BUNDLE_ROOT, reason="needs OBDEECT_BUNDLE_ROOT")
@pytest.mark.parametrize(
    "telescope", _bundle_cases(), ids=lambda path: f"{path.parent.name}/{path.name}"
)
def test_bundle_under_bundle_root_builds_a_valid_model(telescope):
    site = telescope.parent / _site_of(telescope.name)
    model = bundle_model.camera_model_from_bundle(
        telescope,
        analog_step_ns=ANALOG_STEP_NS,
        trace_start_ns=TRACE_START_NS,
        site_bundle_dir=site,
    )
    camera_schema.check(model)


def test_build_model_command_writes_the_model(tmp_path, site, capsys):
    telescope = make_telescope_bundle(tmp_path / "tel")
    output = tmp_path / "camera.json"
    argv = [
        "--bundle",
        str(telescope),
        "--site-bundle",
        str(site),
        "--analog-step",
        "0.25",
        "--trace-start",
        "0",
        "--night-sky-scaling",
        "2.0",
        "--output",
        str(output),
    ]
    assert cli.build_model(argv) == 0
    model = json.loads(output.read_text(encoding="utf-8"))
    camera_schema.check(model)
    # A night-sky factor other than 1 makes the zenith auto-scale inactive.
    assert model["conditions"]["night_sky"]["airmass_scaling"] is None
    assert model["camera"]["pixels"]["layout"]["nsb_rate"][0] == pytest.approx(0.2 * 0.8 * 2.0)


def test_pixel_tables_set_enabled_flag_and_relative_gain(tmp_path, site):
    telescope = make_telescope_bundle(tmp_path / "tel")
    ids = list(range(len(PIXEL_CM)))
    _replace_table(
        telescope,
        "telescope.camera.pixel.enabled",
        {"pixel_id": ids, "enabled": [pixel != 3 for pixel in ids]},
        {},
        "enabled.ecsv",
    )
    _replace_table(
        telescope,
        "telescope.camera.photodetector.relative_gain",
        {"pixel_id": ids, "relative_gain": [1.0, 1.0, 1.5, 1.0, 1.0, 1.0, 1.0]},
        {},
        "relative_gain.ecsv",
    )
    layout = _write_model(tmp_path, telescope, site)["camera"]["pixels"]["layout"]
    assert layout["enabled"] == [1, 1, 1, 0, 1, 1, 1]
    assert layout["nsb_rate"][3] == pytest.approx(0.0)
    assert layout["nsb_rate"][0] > 0.0
    assert layout["relative_gain"][2] == pytest.approx(1.5)
    assert layout["relative_qe"] == pytest.approx([1.0] * len(PIXEL_CM))
