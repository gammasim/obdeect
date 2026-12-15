"""Camera model of one telescope built from resolved simulation-model bundles.

A bundle is ``model.json`` plus the ECSV assets it references, read by
``obdeect.stream.model_bundle``. The canonical records hold named fields with units, so this
module reads them directly; table units come from the ECSV headers and are converted explicitly.
The mapping from canonical paths to the fields of ``obdeect.camera.model`` is listed in
``docs/camera/model.md``.
"""

import math

import numpy as np
from obdeect.camera import model as camera_schema
from obdeect.camera import simulate
from obdeect.stream.model_bundle import ModelBundle, convert
from obdeect.stream.window import select_window_branch

# Discriminator sub-bins per FADC sample (analog-sum and majority grid).
DISC_BITS_PER_BIN = 4
# Elementary charge in C (exact SI value).
ELEMENTARY_CHARGE_C = 1.602176634e-19
# Maximum digital-sum shaping length in FADC samples.
MAX_SHAPE_LENGTH = 500
# Digital-sum presummation limit meaning "no limit" (24-bit maximum).
DSUM_PRESUM_NONE = 16777215

GAIN_LABELS = {"high_gain": "HG", "low_gain": "LG"}
# Digital-sum zero clipping: 0 none, 1 after shaping, -1 after presummation (sim_telarray).
ZERO_CLIPPING = ("none", "after_shaping", "after_presummation")
ALGORITHM_KINDS = {"analogsum": "analog_sum", "majority": "majority", "digitalsum": "digital_sum"}
ABS_PATH = "telescope.camera.trigger.analog_sum"
SECTOR_PATH = "telescope.camera.trigger.sector_output"
DSUM_PATH = "telescope.camera.trigger.digital_sum"
MAJ_PATH = "telescope.camera.trigger.majority"
PIX_PATH = "telescope.camera.trigger.pixel.signal"


def _node(bundle, path, required=True):
    """Return the value of a canonical parameter (None when it is absent or declared absent)."""
    if not required and not bundle.has(path):
        return None
    return bundle.value(path)


def _scalar(bundle, path, unit, required=True):
    """Return the quantity of a parameter converted to ``unit`` (None when absent)."""
    node = _node(bundle, path, required)
    return None if node is None else bundle.quantity(node, unit)


def _integer(value, name):
    """Return value as an int; a non-integer (or non-finite) number is an error, never truncated."""
    number = float(value)
    if not math.isfinite(number) or not number.is_integer():
        raise ValueError(f"{name} must be an integer count, found {value}")
    return int(number)


def _count(bundle, path):
    """Return an integer count stored in a {"value"} node."""
    return _integer(_node(bundle, path)["value"], path)


def _table(bundle, path, *keys):
    """Return the ECSV table referenced by a parameter (or by a nested field of its value)."""
    node = bundle.value(path, *keys) if keys else bundle.value(path)
    return bundle.table({"table": node["table"]})


def _variations(distributions, scope, *, relative=None, shared_across=None):
    """Return the Gaussian sigma of the single variation matching scope (0.0 when absent)."""
    matches = []
    for item in distributions or []:
        if item["scope"] != scope:
            continue
        if relative is not None and item["relative"] != relative:
            continue
        if item.get("shared_across") != shared_across:
            continue
        if item["distribution"]["type"] != "gaussian":
            raise ValueError(f"A {scope} variation is not Gaussian; obdeect needs Gaussian ones")
        matches.append(float(item["distribution"]["sigma"]))
    if len(matches) > 1:
        raise ValueError(f"More than one {scope} variation matches")
    return matches[0] if matches else 0.0


def _peak_normalised(values):
    """Return values divided by their maximum, so the peak is 1."""
    peak = float(np.max(values))
    if peak <= 0:
        raise ValueError("Pulse shape has no positive peak to normalise")
    return np.asarray(values, dtype=float) / peak


def _curve(x, y, name):
    """Return a curve dict after checking that x is strictly increasing."""
    x = np.asarray(x, dtype=float)
    if x.size == 0 or not np.all(np.diff(x) > 0):
        raise ValueError(f"Curve {name} needs strictly increasing x values")
    return {"x": x.tolist(), "y": np.asarray(y, dtype=float).tolist()}


def _rotated(x, y, angle_rad):
    """Return x and y rotated counter-clockwise by angle_rad (simtools geometry.rotate)."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    cos, sin = math.cos(angle_rad), math.sin(angle_rad)
    return x * cos - y * sin, x * sin + y * cos


def _field(bundle, path, key, unit, required=True):
    """Return a field of a grouped record (``key`` may be dotted) converted to ``unit``."""
    node = _node(bundle, path, required)
    if node is None:
        return None
    for part in key.split("."):
        node = node[part]
    return convert(float(node["value"]), node.get("unit"), unit)


def _number(item):
    """Return a plain number or a {"value"} node as a float."""
    return float(item["value"]) if isinstance(item, dict) else float(item)


def _selected(bundle, path):
    """Return the selected branch of a selector node."""
    return _node(bundle, path)["selected"]


def _channel_scalar(bundle, path, channel, unit, key=None):
    """Return the value of one gain channel of a channel-valued node."""
    node = _node(bundle, path)["channels"][channel]
    if key is not None:
        node = node[key]
    return convert(float(node["value"]), node.get("unit"), unit)


def _channel_variations(bundle, path, channel, scope, **kwargs):
    """Return the variation sigma of one gain channel (0.0 when the channel has none)."""
    return _variations(_node(bundle, path)["channels"][channel].get("variations"), scope, **kwargs)


def _gain_channels(bundle):
    """Return the gain channel names: one or two, high gain first."""
    channels = _node(bundle, "telescope.camera.signal_chain.gain_channels")
    if channels not in (["high_gain"], ["high_gain", "low_gain"]):
        raise ValueError(f"Unsupported telescope.camera.signal_chain.gain_channels: {channels}")
    return channels


# ---------------------------------------------------------------- pixels and detection


def _pixel_types(bundle):
    """Return the pixel type entries keyed by type_id."""
    types = _node(bundle, "telescope.camera.pixels.types")["value"]
    return {int(entry["type_id"]): entry for entry in types}


def _pixel_shape(pixel_types, type_ids):
    """Return (shape, size in m, base rotation in deg) of the single camera pixel shape."""
    descriptors = set()
    for type_id in sorted(set(type_ids)):
        if type_id not in pixel_types:
            raise ValueError(f"Pixel type {type_id} used by the layout is not defined")
        entry = pixel_types[type_id]
        funnel = entry["funnel_shape"]
        diameter = convert(
            float(entry["funnel_diameter"]["value"]), entry["funnel_diameter"]["unit"], "m"
        )
        rotation = convert(float(funnel["rotation"]["value"]), funnel["rotation"]["unit"], "deg")
        descriptors.add((funnel["type"], diameter, rotation))
    if len(descriptors) != 1:
        raise ValueError(f"All pixel types must share one shape and size, found {descriptors}")
    shape, diameter, rotation = descriptors.pop()
    if shape not in camera_schema.PIXEL_SHAPES:
        raise ValueError(f"Unsupported pixel shape {shape!r}")
    return shape, diameter, rotation


def _pixels_section(bundle, mirrored, nsb_factor):
    """Return the camera.pixels section (shape, size, rotation, layout) and the pixel ids."""
    layout = _table(bundle, "telescope.camera.pixels.layout")
    ids = layout.integers("pixel_id")
    expected = _count(bundle, "telescope.camera.pixels.count")
    if len(ids) != expected:
        raise ValueError(
            f"telescope.camera.pixels.count={expected} does not match layout rows={len(ids)}"
        )
    if len(set(ids)) != len(ids):
        raise ValueError("telescope.camera.pixels.layout contains duplicate pixel_id values")
    if np.any(layout.values("rotation_deg") != 0.0):
        raise ValueError("Unsupported per-pixel rotation_deg in telescope.camera.pixels.layout")
    shape, size, base_deg = _pixel_shape(_pixel_types(bundle), layout.integers("type_id"))
    theta = _scalar(bundle, "telescope.camera.pixels.rotation", "deg")
    theta_rad = math.radians(theta)
    x_m, y_m = layout.values("x_cm", "m"), layout.values("y_cm", "m")
    x, y = _rotated(x_m, y_m, theta_rad)
    nx, ny = _rotated(layout.values("normal_x"), layout.values("normal_y"), theta_rad)
    z = layout.values("z_offset_cm", "m")
    tilt_nx, tilt_ny, tilt_z = _module_placement(bundle, layout, x_m, y_m)
    if tilt_z is not None:
        tilt_nx, tilt_ny = _rotated(tilt_nx, tilt_ny, theta_rad)
        nx, ny, z = nx + tilt_nx, ny + tilt_ny, z + tilt_z
    if mirrored:
        # Dual-mirror telescopes: the layout frame is mirrored (sim_telarray camera map).
        y, z, nx = -y, -z, -nx
    radicand = 1.0 - nx**2 - ny**2
    if np.any(radicand < 0):
        raise ValueError("Pixel normal components exceed unit length in the pixel layout")
    enabled = layout.integers("enabled")
    if any(value not in (0, 1) for value in enabled):
        raise ValueError("Pixel layout column 'enabled' must be 0 or 1")
    offaxis = _offaxis_factors(bundle, x, y)
    rates = _pixel_rates(bundle, ids)
    degradation = _degradation_factor(bundle, mirrored) * nsb_factor
    pixels = {
        "shape": shape,
        "size": size,
        "rotation": math.radians((-1.0 if mirrored else 1.0) * (base_deg + theta)),
        "layout": {
            "id": ids,
            "module": layout.integers("module"),
            "enabled": enabled,
            "x": x.tolist(),
            "y": y.tolist(),
            "z": np.asarray(z, dtype=float).tolist(),
            "nx": nx.tolist(),
            "ny": ny.tolist(),
            "nz": np.sqrt(radicand).tolist(),
            "relative_qe": layout.values("relative_qe").tolist(),
            "relative_gain": layout.values("relative_gain").tolist(),
            "nsb_rate": (rates * degradation * np.asarray(enabled) * offaxis).tolist(),
            "time_offset": [0.0] * len(ids),
        },
    }
    return pixels, ids


def _module_placement(bundle, layout, x, y):
    """Return (nx, ny, z) of the module-level focal-surface placement, or None for a flat surface.

    sim_telarray module-parallel pixels (sim_imaging.c camera_setup_inclined_pixels). The height of
    a module is the mean, over its pixels, of the surface height at each pixel radius
    (``pms[imod].zs / npix``, sim_imaging.c:7206 and :7225), plus the layout offset (:7226). The
    height is relative to the surface vertex (``p0`` is subtracted, as in the legacy export).

    - ``module_focal_surface_normal`` (sim_telarray pixels_parallel 2): the module normal is that of
      the surface at the module centre of gravity (sim_imaging.c:7262-7266).
    - ``module_optical_axis`` (sim_telarray pixels_parallel 3 = 1 + module-parallel): all pixels
      look along the optical axis, normal (0, 0, 1) (sim_imaging.c:7242). Manual alignment
      (rotation or normal components in the layout) conflicts with it (sim_imaging.c:7236).

    The surface is z = R sum_i p_i (r / R)^(2 i) with R the reference radius (m).
    """
    surface = _node(bundle, "telescope.optics.focal_surface")
    if "shape" not in surface:
        return np.zeros(len(x)), np.zeros(len(x)), None
    orientation = surface["pixel_orientation"]
    if orientation not in ("module_focal_surface_normal", "module_optical_axis"):
        raise ValueError(f"Unsupported focal surface pixel orientation {orientation!r}")
    optical_axis = orientation == "module_optical_axis"
    if optical_axis:
        manual = np.any(layout.values("normal_x") != 0.0) or np.any(
            layout.values("normal_y") != 0.0
        )
        if manual:
            raise ValueError(
                "module_optical_axis pixels cannot have manual rotations or normals in the layout "
                "(sim_telarray pixels_parallel=3, sim_imaging.c:7236)"
            )
    shape = surface["shape"]
    if shape["type"] != "normalised_even_polynomial":
        raise ValueError(f"Unsupported focal surface shape {shape['type']!r}")
    radius = convert(
        float(shape["reference_radius"]["value"]), shape["reference_radius"]["unit"], "m"
    )
    coefficients = []
    index = 0
    while f"p{index}" in shape["coefficients"]:
        # Coefficient of r^(2 i) in metres: p_i / R^(2 i - 1).
        value = float(shape["coefficients"][f"p{index}"]["value"])
        coefficients.append(value * radius ** (1 - 2 * index))
        index += 1
    coefficients = np.asarray(coefficients)
    powers = 2 * np.arange(coefficients.size)
    modules = np.asarray(layout.integers("module"))
    nx = np.zeros(len(x))
    ny = np.zeros(len(x))
    z = np.zeros(len(x))
    for module in np.unique(modules):
        members = modules == module
        xm, ym = x[members].mean(), y[members].mean()
        r = math.hypot(xm, ym)
        if not optical_axis and r > 0:
            slope = float(np.sum(powers[1:] * coefficients[1:] * r ** (powers[1:] - 1)))
            nx[members] = -slope * xm / r
            ny[members] = -slope * ym / r
        heights = np.sum(coefficients * np.hypot(x[members], y[members])[:, None] ** powers, axis=1)
        z[members] = heights.mean() - coefficients[0]
    return nx, ny, z


def _pixel_rates(bundle, pixel_ids):
    """Return the intrinsic night-sky rate (GHz) of each pixel id, in the order given.

    The rates are a table (``pixel_id``, ``pixel_rate`` with the unit in its header); rows are
    matched by pixel id, and the table must cover the layout pixels exactly.
    """
    path = "telescope.camera.night_sky.pixel_rate"
    table = _table(bundle, path)
    table_ids = table.integers("pixel_id")
    if len(set(table_ids)) != len(table_ids):
        raise ValueError(f"{path} contains duplicate pixel_id values")
    if set(table_ids) != set(pixel_ids):
        raise ValueError(
            f"{path} has {len(table_ids)} pixel ids; the pixel layout has {len(pixel_ids)} "
            "pixels with different ids"
        )
    rates = dict(zip(table_ids, table.values("pixel_rate", "GHz"), strict=True))
    return np.asarray([rates[pixel_id] for pixel_id in pixel_ids], dtype=float)


def _degradation_factor(bundle, mirrored):
    """Return the product of the mirror and entrance degradation factors."""
    factor = 1.0
    paths = ["telescope.optics.primary.degradation", "telescope.camera.entrance.degradation"]
    if mirrored:
        paths.append("telescope.optics.secondary.degradation")
    for path in paths:
        node = _node(bundle, path, required=False)
        if node is not None:
            factor *= _number(node["factor"])
    return factor


def _offaxis_factors(bundle, x, y):
    """Return the per-pixel night-sky off-axis factors (radial falloff or none)."""
    node = _node(bundle, "telescope.camera.night_sky.off_axis_response")
    if node["function"] == "none":
        return np.ones(len(x))
    if node["function"] != "radial_falloff":
        raise ValueError(f"Unsupported night-sky off-axis function {node['function']!r}")
    amplitude = float(node["amplitude"]["value"])
    power = float(node["power"]["value"])
    outer_power = float(node["outer_power"]["value"])
    reference = convert(
        float(node["reference_radius"]["value"]), node["reference_radius"]["unit"], "m"
    )
    factor = 1.0 / (1.0 + amplitude * (np.hypot(x, y) / reference) ** power)
    return factor**outer_power


def _probability_column(table, name):
    """Read probabilities as fractions, including columns declared in percent."""
    return table.values(name, "1")


def _quantum_efficiency(bundle):
    path = "telescope.camera.photodetector.detection_efficiency"
    table = _table(bundle, path)
    curve = _curve(table.values("wavelength", "nm"), _probability_column(table, "efficiency"), path)
    relative_sigma = _variations(_node(bundle, path).get("variations"), "channel", relative=True)
    return {**curve, "relative_sigma": relative_sigma}


def _light_guide(bundle, path):
    """Return the light-guide curve over incidence angle (rad)."""
    table = _table(bundle, path)
    return _curve(
        table.values("incidence_angle", "rad"), _probability_column(table, "efficiency"), path
    )


def _transmission(bundle):
    """Return the constant camera transmission, which must be in (0, 1]."""
    value = _scalar(bundle, "telescope.camera.entrance.transmission", "1")
    if not 0.0 < value <= 1.0:
        raise ValueError(f"telescope.camera.entrance.transmission must be in (0, 1], not {value}")
    return value


FILTER_PATH = "telescope.camera.entrance.window.filter.transmission"


def _filter_table_2d(wavelength, angle, transmission):
    """Return the 2-D filter {u: rad, v: nm, values: row-major [u][v]} from long-form rows."""
    waves, wave_index = np.unique(wavelength, return_inverse=True)
    angles, angle_index = np.unique(angle, return_inverse=True)
    grid = np.full((angles.size, waves.size), np.nan)
    grid[angle_index, wave_index] = transmission
    if wavelength.size != grid.size or np.isnan(grid).any():
        raise ValueError(f"{FILTER_PATH} needs one row per wavelength and angle pair")
    return {"u": angles.tolist(), "v": waves.tolist(), "values": grid.ravel().tolist()}


# ---------------------------------------------------------------- electronics


def _single_pe_pulse(table, channel):
    """Return (time ns, amplitude) of the single-p.e. pulse of one gain channel.

    Two table layouts are read: long form (``template_kind``, ``gain``, ``time``, ``amplitude``
    with one set of rows per gain and template) and wide form (``time``, ``amplitude`` for the
    high gain and ``amplitude_low_gain`` for the low gain).
    """
    time = table.values("time", "ns")
    if not table.has_column("template_kind"):
        column = "amplitude" if channel == "high_gain" else "amplitude_low_gain"
        return time, table.values(column)
    kinds = table.column("template_kind")
    labels = table.column("gain")
    selected = np.asarray([
        kind == "single_pe" and label == GAIN_LABELS[channel] for kind, label in zip(kinds, labels)
    ])
    if not selected.any():
        raise ValueError(f"The pulse shape has no single_pe rows for {channel}")
    return time[selected], table.values("amplitude")[selected]


def _intensity_templates(table, channel, path):
    """Return the intensity-dependent templates of one gain channel, ascending in intensity.

    Long-form tables only: rows with ``template_kind`` = ``intensity_dependent``, one set of rows
    per intensity (p.e.) and gain. The amplitude is the complete pulse relative to the nominal
    single-p.e. peak and is not normalised (sim_telarray fadc_hg/lg_response_table). Returns an
    empty list when the table has no such rows.
    """
    if not table.has_column("template_kind"):
        return []
    kinds = table.column("template_kind")
    if "intensity_dependent" not in kinds:
        return []
    labels = table.column("gain")
    intensity = table.values("intensity")
    time = table.values("time", "ns")
    amplitude = table.values("amplitude")
    rows = [
        kind == "intensity_dependent" and label == GAIN_LABELS[channel]
        for kind, label in zip(kinds, labels)
    ]
    levels = sorted({float(value) for value, row in zip(intensity, rows) if row})
    templates = []
    for level in levels:
        selected = np.flatnonzero((intensity == level) & np.asarray(rows))
        order = selected[np.argsort(time[selected])]
        templates.append({
            "intensity": level,
            "pulse_shape": _curve(time[order], amplitude[order], path),
        })
    return templates


def _gain_entries(bundle, channels):
    """Return the gain channels: single-p.e. pulse shape, FADC values and variation sigmas."""
    path = "telescope.camera.signal_chain.pulse_shape"
    table = _table(bundle, path)
    pedestal = "telescope.camera.signal_chain.pedestal"
    gains = []
    for channel in channels:
        time, amplitude = _single_pe_pulse(table, channel)
        templates = _intensity_templates(table, channel, path)
        gains.append({
            "name": channel,
            "pulse_shape": _curve(time, _peak_normalised(amplitude), path),
            **({"intensity_templates": templates} if templates else {}),
            "amplitude": _channel_scalar(
                bundle, "telescope.camera.signal_chain.amplitude", channel, "count"
            ),
            "pedestal": _channel_scalar(bundle, pedestal, channel, "count", "nominal"),
            "pedestal_sigma": _channel_variations(bundle, pedestal, channel, "channel"),
            "pedestal_event_sigma": _channel_variations(
                bundle, pedestal, channel, "event", shared_across="telescope_channels"
            ),
            "noise": _channel_scalar(
                bundle, "telescope.camera.signal_chain.noise", channel, "count"
            ),
            "saturation": _channel_scalar(
                bundle, "telescope.camera.signal_chain.saturation", channel, "count"
            ),
            "sensitivity_relative_sigma": _channel_variations(
                bundle,
                "telescope.camera.signal_chain.sensitivity",
                channel,
                "channel",
                relative=True,
            ),
        })
    return gains


def _spe_norm(table):
    """Return the mean single-p.e. amplitude of the camera sampler."""
    sampler_mean = getattr(simulate, "spe_mean", None)
    if sampler_mean is None:
        raise RuntimeError("The installed obdeect camera package does not expose spe_mean")
    return sampler_mean(table.values("amplitude"), table.values("response"))


def _flatfielding(bundle):
    """Return the flat-fielding switch of the equalisation record
    ({flatfielding, adjust_gain?}; adjust_gain is checked in `_active_settings`)."""
    path = "telescope.camera.photodetector.equalisation"
    value = _node(bundle, path)["flatfielding"]
    if not isinstance(value, bool):
        raise ValueError(f"{path}.flatfielding must be true or false, found {value!r}")
    return value


def _flag(bundle, path, key=None):
    """Return a boolean value node (a field of a grouped record when ``key`` is given)."""
    node = _node(bundle, path)
    value = (node if key is None else node[key])["value"]
    if not isinstance(value, bool):
        raise ValueError(f"{path} must be true or false, found {value!r}")
    return value


def _member(bundle, path, key, required=True):
    """Return the value object of one field of a grouped record (None when absent)."""
    record = _node(bundle, path, required)
    if record is None:
        return None
    return record[key] if required else record.get(key)


# ---------------------------------------------------------------- trigger


def _trigger_kind(bundle):
    """Return the trigger algorithm and the trigger-group table (kinds must agree)."""
    algorithm = _selected(bundle, "telescope.camera.trigger.algorithm")
    if algorithm not in ALGORITHM_KINDS.values():
        raise ValueError(f"Unsupported trigger algorithm {algorithm!r}")
    groups = _table(bundle, "telescope.camera.trigger.group.definition")
    kinds = {ALGORITHM_KINDS.get(kind.lower().replace("_", "")) for kind in groups.column("kind")}
    if kinds != {algorithm}:
        raise ValueError(
            f"Trigger groups of kind {sorted(map(str, kinds))} do not match algorithm {algorithm}"
        )
    return algorithm, groups


def _member_rows(members):
    """Return {group_id: {member_order: [rows]}}, rows sorted by pixel_order.

    As sim_telarray and simtools (simtel_file_writer): a member is the rows of one member_order;
    pixel_order 0 is its head, pixel_order 1.. are the pixels pre-summed into it, and only the head
    may be required.
    """
    grouped = {}
    for group_id, member_order, pixel_order, pixel_id, required in zip(
        members.integers("group_id"),
        members.integers("member_order"),
        members.integers("pixel_order"),
        members.integers("pixel_id"),
        members.integers("required"),
        strict=True,
    ):
        if required not in (0, 1):
            raise ValueError(f"Trigger member required flag must be 0 or 1, found {required}")
        row = {
            "role": "head" if pixel_order == 0 else "presummed",
            "pixel_id": pixel_id,
            "pixel_order": pixel_order,
            "required": bool(required),
        }
        grouped.setdefault(group_id, {}).setdefault(member_order, []).append(row)
    for by_member in grouped.values():
        member_orders = sorted(by_member)
        if member_orders != list(range(len(member_orders))):
            raise ValueError("Trigger member orders must be contiguous from 0")
        for rows in by_member.values():
            rows.sort(key=lambda row: row["pixel_order"])
            if [row["pixel_order"] for row in rows] != list(range(len(rows))):
                raise ValueError("Trigger member pixel orders must be contiguous from 0")
            if any(row["required"] for row in rows[1:]):
                raise ValueError("Only the head of a trigger member may be required")
    return grouped


def _default_multiplicity(bundle):
    """Return telescope.camera.trigger.group.default_multiplicity (used by use_default groups)."""
    return _count(bundle, "telescope.camera.trigger.group.default_multiplicity")


def _trigger_groups(bundle, groups, pixel_ids, algorithm, dropped):
    """Return the trigger groups: head pixel ids, required flags and presummation (pixel ids).

    A group with use_default_multiplicity set takes the telescope default multiplicity; otherwise
    its own multiplicity (at least 1) is used.
    """
    members = _member_rows(_table(bundle, "telescope.camera.trigger.group.members"))
    group_ids = groups.integers("group_id")
    if len(set(group_ids)) != len(group_ids):
        raise ValueError("Trigger group ids must be unique")
    undefined = sorted(members.keys() - group_ids)
    if undefined:
        raise ValueError(f"Trigger members refer to undefined group ids {undefined}")
    result = []
    for group_id, use_default, own_multiplicity in sorted(
        zip(
            group_ids,
            groups.integers("use_default_multiplicity"),
            groups.integers("multiplicity"),
            strict=True,
        )
    ):
        if use_default not in (0, 1):
            raise ValueError(f"Trigger group {group_id}: use_default_multiplicity must be 0 or 1")
        multiplicity = _default_multiplicity(bundle) if use_default else own_multiplicity
        if multiplicity < 1:
            raise ValueError(f"Trigger group {group_id} has multiplicity {multiplicity} (< 1)")
        heads, required, presum = [], [], []
        for member_order in range(len(members.get(group_id, {}))):
            rows = members[group_id][member_order]
            head, summed = rows[0], rows[1:]
            if summed and algorithm == "analog_sum":
                if "telescope.camera.trigger.group.members" not in dropped:
                    raise ValueError(f"Trigger group {group_id} pre-sums pixels (analog sum)")
                summed = []
            if head["required"] and algorithm == "digital_sum":
                raise ValueError(f"Trigger group {group_id} requires a member (digital sum)")
            heads.append(_pixel(pixel_ids, head["pixel_id"], group_id))
            required.append(int(head["required"]))
            presum.append([_pixel(pixel_ids, row["pixel_id"], group_id) for row in summed])
        group = {
            "id": group_id,
            "pixels": heads,
            "required": required,
            "multiplicity": multiplicity,
        }
        if any(presum):
            group["presum_from"] = presum
        result.append(group)
    return result


def _pixel(pixel_ids, pixel_id, group_id):
    """Return a pixel id of a trigger group, which must be a pixel of the layout."""
    if pixel_id not in pixel_ids:
        raise ValueError(f"Trigger group {group_id} refers to unknown pixel {pixel_id}")
    return pixel_id


def _discriminator_pulse_shape(bundle):
    """Return the discriminator pulse shape (time in ns, peak 1)."""
    path = PIX_PATH
    table = _table(bundle, path, "pulse_shape")
    return _curve(table.values("time", "ns"), _peak_normalised(table.values("amplitude")), path)


def _majority_sigma(bundle, field, target):
    """Convert an absolute channel variation in the same units as its nominal value."""
    node = _member(bundle, MAJ_PATH, field)
    sigma = _variations(node.get("variations"), "channel", relative=False)
    return convert(sigma, node["unit"], target)


# ---------------------------------------------------------------- unsupported settings


def _enabled(node):
    """Return True when an optional feature node is enabled."""
    return node is not None and node.get("enabled") is True


def _active_settings(bundle, site, algorithm, num_gains, presummed):
    """Return {canonical path: value} of the active features that obdeect cannot represent."""
    active = {}
    if _enabled(_node(bundle, "telescope.camera.readout.long_window", required=False)):
        active["telescope.camera.readout.long_window"] = True
    if _enabled(_node(bundle, "telescope.camera.readout.long_event_threshold", required=False)):
        active["telescope.camera.readout.long_event_threshold"] = True
    if _scalar(bundle, "telescope.camera.trigger.pixel.time_step", "ns") > 0:
        active["telescope.camera.trigger.pixel.time_step"] = True
    # Absent for single-gain cameras (no correlation between gains); a missing value for two
    # gains is an error, not a zero correlation.
    correlation = _scalar(
        bundle, "telescope.camera.signal_chain.gain_correlation", "1", required=False
    )
    if correlation is None and num_gains == 2:
        raise ValueError("telescope.camera.signal_chain.gain_correlation is required for two gains")
    if correlation is not None and correlation != 0:
        active["telescope.camera.signal_chain.gain_correlation"] = True
    if _field(bundle, "telescope.camera.photodetector.timing", "calibration_error", "ns") != 0:
        active["telescope.camera.photodetector.timing.calibration_error"] = True
    if _field(bundle, "telescope.camera.photodetector.timing", "measurement_error", "ns") == -1:
        active["telescope.camera.photodetector.timing.measurement_error"] = -1
    scale = _scalar(
        bundle, "telescope.camera.photodetector.nsb_gain_drop.scale", "GHz", required=False
    )
    if scale is not None and scale > 0:
        active["telescope.camera.photodetector.nsb_gain_drop.scale"] = scale
    saturation = _node(bundle, "telescope.camera.readout.sum_saturation")["channels"]
    if any(channel["value"] is not None for channel in saturation.values()):
        active["telescope.camera.readout.sum_saturation"] = True
    for path in (
        "telescope.optics.primary.degradation",
        "telescope.optics.secondary.degradation",
        "telescope.camera.entrance.degradation",
    ):
        node = _node(bundle, path, required=False)
        if (
            node is not None
            and isinstance(node.get("map"), dict)
            and node["map"]["value"] is not None
        ):
            active[f"{path}.map"] = True
    if num_gains == 2:
        channels = _node(bundle, "telescope.camera.signal_chain.sensitivity")["channels"]
        if channels["low_gain"] != channels["high_gain"]:
            active["telescope.camera.signal_chain.sensitivity.channels.low_gain"] = True
    if presummed:
        active["telescope.camera.trigger.group.members"] = "presummed pixels"
    # sim_telarray scales thresholds and reference amplitudes by adjust_gain
    # (common/sim_config.c:5881, 5922-5927); obdeect.camera.model has no such factor.
    equalisation = _node(bundle, "telescope.camera.photodetector.equalisation")
    adjust_gain = equalisation.get("adjust_gain")
    if adjust_gain is not None and float(adjust_gain["value"]) != 1.0:
        active["telescope.camera.photodetector.equalisation.adjust_gain"] = adjust_gain["value"]
    if algorithm == "majority":
        sigsum_node = _member(bundle, MAJ_PATH, "signal_integral_threshold")
        sigsum = _variations(sigsum_node.get("variations"), "channel")
        if sigsum != 0:
            active["telescope.camera.trigger.majority.signal_integral_threshold"] = sigsum
    if algorithm == "analog_sum":
        shaping = _member(bundle, ABS_PATH, "shaping")
        if shaping is not None:
            active["telescope.camera.trigger.analog_sum.shaping"] = True
    if algorithm == "digital_sum":
        if _member(bundle, DSUM_PATH, "shaping_normalisation")["value"]:
            active["telescope.camera.trigger.digital_sum.shaping_normalisation"] = True
        window = _node(bundle, "software.sim_telarray.trigger_simulation_window")
        if _integer(window["start"]["value"], "trigger window start") != 0:
            active["software.sim_telarray.trigger_simulation_window.start"] = True
    return active


def _resolve_unsupported(active, ignore_unsupported):
    """Raise for unignored unsupported features; return the ignored ones for provenance."""
    if isinstance(ignore_unsupported, str):
        ignore_unsupported = (ignore_unsupported,)
    ignored = sorted(set(ignore_unsupported))
    not_active = sorted(set(ignored) - set(active))
    if not_active:
        raise ValueError(
            f"ignore_unsupported names are not active unsupported features: {not_active}"
        )
    remaining = sorted(f"{name}={value}" for name, value in active.items() if name not in ignored)
    if remaining:
        raise ValueError(
            "Unsupported active camera features (not representable in obdeect.camera.model): "
            + ", ".join(remaining)
        )
    return [{"name": name, "value": active[name]} for name in ignored]


# ---------------------------------------------------------------- model


def camera_model_from_bundle(
    telescope_bundle_dir,
    *,
    analog_step_ns,
    trace_start_ns,
    site_bundle_dir=None,
    night_sky_scaling=None,
    nsb_autoscale=True,
    ignore_unsupported=(),
):
    """Return the obdeect camera model of one telescope as a checked JSON-ready dict.

    Parameters
    ----------
    telescope_bundle_dir : str or path
        Resolved bundle of the telescope instrument (``model.json`` and ``assets/``).
    analog_step_ns : float
        Analog simulation step in ns (no model counterpart).
    trace_start_ns : float
        Start of the simulated trace in ns (no model counterpart).
    site_bundle_dir : str or path
        Resolved bundle of the telescope site (OBS-North or OBS-South); required for the zenith
        night-sky scaling.
    night_sky_scaling : float or None
        Total night-sky pixel-rate factor that replaces the site value ``conditions.night_sky.
        scaling``; None keeps the site value. A factor other than 1 makes the zenith auto-scale
        inactive.
    nsb_autoscale : bool
        False switches the zenith auto-scale off (airglow fraction 0; the extinction term stays).
    ignore_unsupported : iterable of str
        Canonical paths of active unsupported features to drop on purpose. Each name must be
        an active unsupported feature; nothing is ignored by default. They are listed in
        provenance["ignored"].

    Raises
    ------
    ValueError
        When a required record is missing, a value cannot be mapped (the message names the
        path), or an active feature cannot be represented and is not ignored.
    """
    if site_bundle_dir is None:
        raise ValueError("site_bundle_dir is required: the zenith night-sky scaling is site data")
    bundle = ModelBundle(telescope_bundle_dir)
    site = ModelBundle(site_bundle_dir)
    channels = _gain_channels(bundle)
    algorithm, groups = _trigger_kind(bundle)
    optics_type = _selected(bundle, "telescope.optics.type")
    detector = _selected(bundle, "telescope.camera.photodetector.type")
    mirrored = optics_type == "dual_mirror"
    nsb_factor = _night_sky_factor(site, night_sky_scaling)
    presummed = algorithm == "analog_sum" and _has_presummed(bundle)
    active = _active_settings(bundle, site, algorithm, len(channels), presummed)
    ignored = _resolve_unsupported(active, ignore_unsupported)
    dropped = {entry["name"] for entry in ignored}
    steps = {"analog_step_ns": float(analog_step_ns), "trace_start_ns": float(trace_start_ns)}
    pixels, pixel_ids = _pixels_section(bundle, mirrored, nsb_factor)
    pixels["light_guide"] = _light_guide_section(bundle, _pixel_types(bundle))
    sampling = _sampling_sections(bundle, algorithm, steps)
    trigger = _trigger_section(
        bundle,
        algorithm,
        groups,
        set(pixel_ids),
        sampling["digitiser"]["sampling_rate"],
        dropped,
        _table(bundle, "telescope.camera.photodetector.single_pe_response"),
    )
    model = {
        "schema": camera_schema.SCHEMA,
        "schema_version": camera_schema.SCHEMA_VERSION,
        "name": bundle.instrument,
        "camera": {
            "pixels": pixels,
            "entrance": _entrance_section(bundle),
            "photodetector": _photodetector_section(bundle, detector),
            "signal_chain": _signal_chain_section(bundle, channels),
            "digitiser": sampling["digitiser"],
            "readout": sampling["readout"],
            "trigger": trigger,
        },
        "conditions": {
            "night_sky": {
                "airmass_scaling": _airmass_scaling(site, nsb_factor, nsb_autoscale),
            },
        },
        "run": sampling["run"],
        "optics": {
            "focal_length": _field(bundle, "telescope.optics.focal_surface", "focal_length", "m"),
            "effective_focal_length": _field(
                bundle, "telescope.optics.effective_focal_length", "mean", "m"
            ),
        },
    }
    parameters = bundle.provenance()
    parameters.update(site.provenance())
    model["provenance"] = {
        "model_version": bundle.model_version,
        "telescope": bundle.instrument,
        "parameters": parameters,
        "ignored": ignored,
    }
    return camera_schema.check(model)


def _has_presummed(bundle):
    """Return True when a trigger member is pre-summed into its head (pixel_order above 0)."""
    members = _table(bundle, "telescope.camera.trigger.group.members")
    return any(order != 0 for order in members.integers("pixel_order"))


def _pm_gain(bundle, detector):
    """Return the gain of the photodetector in units of 1.

    A SiPM has no gain value: the gain is not applicable there and the neutral value 1 is used.
    For any other detector a missing gain value is an error.
    """
    path = "telescope.camera.photodetector.gain"
    gain = _node(bundle, path)
    if gain.get("value") is None:
        if detector == "sipm":
            return 1.0
        raise ValueError(f"{path} has no value for the {detector} photodetector")
    return convert(float(gain["value"]), gain.get("unit"), "1")


def _light_guide_section(bundle, pixel_types):
    """Return the light-guide curve of the pixels (incidence angle in rad), or None."""
    pixel_paths = {
        entry["lightguide_response"]["incidence_angle"]
        for entry in pixel_types.values()
        if "lightguide_response" in entry
    }
    if not pixel_paths:
        return None
    if len(pixel_paths) > 1:
        raise ValueError(f"Pixel types refer to several light guides: {sorted(pixel_paths)}")
    return _light_guide(bundle, pixel_paths.pop())


def _entrance_section(bundle):
    """Return the entrance: the constant camera transmission and the camera window."""
    window = None
    selection = select_window_branch(bundle)
    if selection == "traced":
        window = {"type": "traced"}
    elif selection == "filter":
        table, angle = _filter_table(bundle)
        window = {"type": "filter", "filter": {**table, "angle": angle}}
    return {"transmission": _transmission(bundle), "window": window}


def _photodetector_section(bundle, detector):
    """Return the photodetector: efficiency, gain, SiPM or PMT, timing and SPE response."""
    spe_path = "telescope.camera.photodetector.single_pe_response"
    spe = _table(bundle, spe_path)
    amplitude = spe.values("amplitude")
    single_pe = {"amplitude_pdf": _curve(amplitude, spe.values("response"), spe_path)}
    if spe.has_column("response_with_ap"):
        single_pe["amplitude_pdf_nsb"] = _curve(amplitude, spe.values("response_with_ap"), spe_path)
    timing = _node(bundle, "telescope.camera.photodetector.timing")
    timing_section = {
        "measurement_error": max(
            0.0, _field(bundle, "telescope.camera.photodetector.timing", "measurement_error", "ns")
        ),
        "photon_jitter": _variations(timing["variations"], "photon"),
        "event_sigma": _variations(timing.get("variations"), "event", shared_across="pixel"),
    }
    gain_node = _node(bundle, "telescope.camera.photodetector.gain")
    collection = _scalar(
        bundle, "telescope.camera.photodetector.collection_efficiency", "1", required=False
    )
    if collection is None:
        if detector != "sipm":
            raise ValueError(
                f"telescope.camera.photodetector.collection_efficiency is required for {detector}"
            )
        # Not applicable to a SiPM: the neutral efficiency 1.
        collection = 1.0
    return {
        "type": detector,
        "detection_efficiency": _quantum_efficiency(bundle),
        "collection_efficiency": collection,
        "gain": {
            "value": _pm_gain(bundle, detector),
            "relative_sigma": _variations(gain_node.get("variations"), "channel", relative=True),
        },
        "sipm": {"cell_count": _count(bundle, "telescope.camera.photodetector.sipm.cell_count")}
        if detector == "sipm"
        else None,
        "pmt": _voltage_relation(bundle, detector),
        "timing": timing_section,
        "single_pe_response": single_pe,
        "equalisation": {"flatfielding": _flatfielding(bundle)},
    }


def _filter_table(bundle):
    """Return ({u, v, values} of the filter window, angle reference), for a filter window.

    A wavelength-only table is angle-independent: it gives two identical incidence-angle rows and
    the reference "pixel_normal". A table with incidence angles is a camera-axis filter.
    """
    table = _table(bundle, FILTER_PATH)
    wavelength = table.values("wavelength", "nm")
    transmission = _probability_column(table, "transmission")
    if not table.has_column("incidence_angle"):
        _curve(wavelength, transmission, FILTER_PATH)
        return {
            "u": [0.0, math.pi / 2],
            "v": wavelength.tolist(),
            "values": transmission.tolist() * 2,
        }, "pixel_normal"
    angle = table.values("incidence_angle", "rad")
    return _filter_table_2d(wavelength, angle, transmission), "camera_axis"


def _signal_chain_section(bundle, channels):
    """Return the signal chain: coupling, photon delay, transit-time compensation and gains."""
    sensitivity = _node(bundle, "telescope.camera.signal_chain.sensitivity")["channels"]
    shared = len(channels) == 2 and sensitivity[channels[0]] == sensitivity[channels[1]]
    compensation = "telescope.camera.signal_chain.transit_time_compensation"
    return {
        "coupling": _flag(bundle, "telescope.camera.signal_chain.coupling"),
        "photon_delay": _scalar(bundle, "telescope.camera.signal_chain.photon_delay", "ns"),
        "sensitivity_shared_between_gains": shared,
        "transit_time_compensation": {
            "step": max(0.0, _field(bundle, compensation, "step", "ns")),
            "error": _field(bundle, compensation, "error", "ns"),
        },
        "gain_channels": _gain_entries(bundle, channels),
    }


def _sampling_sections(bundle, algorithm, steps):
    """Return the digitiser, the readout window and the run settings (sampling and window)."""
    sampling_rate = _scalar(bundle, "telescope.camera.digitiser.sampling_rate", "GHz")
    trace_bins = _count(bundle, "software.sim_telarray.simulated_samples")
    window = _node(bundle, "software.sim_telarray.trigger_simulation_window")
    trigger_bins = _integer(window["samples"]["value"], "trigger window samples")
    if trigger_bins < 1:
        raise ValueError(f"The trigger window ({trigger_bins} samples) must be at least 1")
    trigger_start = _integer(window["start"]["value"], "trigger window start")
    readout = _node(bundle, "telescope.camera.readout.window")
    readout_bins = _integer(readout["bins"]["value"], "readout window bins")
    readout_offset = _integer(readout["offset"]["value"], "readout window offset")
    if readout_bins > trace_bins:
        raise ValueError(
            f"The readout window ({readout_bins} bins) exceeds the {trace_bins} samples"
        )
    run = {
        "analog_step": steps["analog_step_ns"],
        "trace_start": steps["trace_start_ns"],
        "trace_length": trace_bins / sampling_rate,
        **_skip_cuts(bundle),
    }
    if algorithm != "digital_sum":
        # The discriminator window starts trigger_start FADC samples before the trace.
        run["trigger_path_offset"] = -trigger_start / sampling_rate
        # The discriminator window (sim_telarray disc_bins) may differ from the simulated trace.
        # A digital sum is evaluated on the FADC trace, as in sim_telarray (fadc_bins).
        if trigger_bins != trace_bins:
            run["trigger_length"] = trigger_bins / sampling_rate
    return {
        "digitiser": {"sampling_rate": sampling_rate},
        "readout": {"window": {"bins": readout_bins, "offset": -readout_offset / sampling_rate}},
        "run": run,
    }


def _skip_cuts(bundle):
    """Return the telescope skip cuts and the photoelectron list selection of the run.

    They are sim_telarray simulation settings (``software.sim_telarray.minimum_photons``,
    ``minimum_photoelectrons`` and ``store_photoelectrons``), applied by the camera so that it
    skips and stores the telescope events that sim_telarray skips and stores. Negative minima are
    off (0); an absent setting is off. ``store_photoelectrons`` below 0 (or absent) is off and not
    written.
    """
    cuts = {}
    for key, path, cast in (
        ("min_photons", "software.sim_telarray.minimum_photons", float),
        ("min_photoelectrons", "software.sim_telarray.minimum_photoelectrons", int),
    ):
        node = _node(bundle, path, required=False)
        if node is None:
            cuts[key] = cast(0)
        elif cast is int:
            cuts[key] = max(_integer(node["value"], path), 0)
        else:
            number = float(node["value"])
            if not math.isfinite(number):
                raise ValueError(f"{path} must be finite, found {node['value']}")
            cuts[key] = max(number, 0.0)
    node = _node(bundle, "software.sim_telarray.store_photoelectrons", required=False)
    if node is not None:
        store = _integer(node["value"], "software.sim_telarray.store_photoelectrons")
        if store >= 0:
            cuts["store_photoelectrons"] = store
    return cuts


def _airmass_scaling(site, nsb_factor, nsb_autoscale):
    """Return conditions.night_sky.airmass_scaling (None = inactive).

    The zenith auto-scale applies only when the total night-sky scaling is exactly 1. Any other
    scaling is already in the pixel rates, so the auto-scale is inactive. With the switch off
    (``nsb_autoscale`` False) the airglow fraction is 0, which keeps the extinction term.
    """
    airmass = _node(site, "conditions.night_sky.airmass_scaling")
    if airmass["airmass_model"] != "garstang_1989":
        raise ValueError(f"Unsupported airmass model {airmass['airmass_model']!r}")
    if nsb_factor != 1.0:
        return None
    return {
        "airglow_fraction": float(airmass["airglow_fraction"]["value"]) if nsb_autoscale else 0.0,
        "extinction_coefficient": float(airmass["extinction_coefficient"]["value"]),
    }


def _night_sky_factor(site, night_sky_scaling):
    """Return the total night-sky pixel-rate factor: the site value, or the given replacement."""
    if night_sky_scaling is None:
        return _scalar(site, "conditions.night_sky.scaling", "1")
    value = float(night_sky_scaling)
    if not math.isfinite(value) or value < 0.0:
        raise ValueError(f"night_sky_scaling must be a finite number >= 0, not {night_sky_scaling}")
    return value


def _current_limit(bundle, spe_table):
    """Return the pixel DC-current limit and the single-p.e. normalisation."""
    return {
        "limit": _scalar(bundle, "telescope.camera.trigger.pixel.current_limit", "uA"),
        "spe_norm": _spe_norm(spe_table),
        "elementary_charge_c": ELEMENTARY_CHARGE_C,
    }


def _pixel_signal(bundle):
    """Return the discriminator input of the majority and analog-sum kinds."""
    return {
        "amplitude": _field(bundle, PIX_PATH, "amplitude", "mV"),
        "coupling": _flag(bundle, PIX_PATH, "coupling"),
        "pulse_shape": _discriminator_pulse_shape(bundle),
    }


def _delay_compensation(bundle, kind):
    """Return the delay compensation (ns) of a trigger kind; the core applies its sign."""
    return _field(bundle, "telescope.camera.trigger.delay_compensation", kind, "ns")


def _sector_output(bundle):
    """Return the sector output of a majority trigger (minimum time and integral)."""
    return {
        "minimum_time": _field(bundle, SECTOR_PATH, "minimum_time", "ns"),
        "minimum_signal_sum": _field(bundle, SECTOR_PATH, "minimum_signal_sum", "mV ns"),
    }


def _analog_sum_trigger(bundle):
    """Return the analog-sum block (the summed signal is thresholded directly)."""
    base = "telescope.camera.trigger.analog_sum"
    return {
        "threshold": _field(bundle, base, "threshold", "mV"),
        "clipping": _field(bundle, base, "clipping", "mV"),
        "offset": _field(bundle, base, "offset", "ns"),
    }


def _majority_trigger(bundle):
    """Return the majority block. The threshold sigma is scaled with the threshold."""
    base = "telescope.camera.trigger.majority"
    gate = _member(bundle, base, "gate_length")
    scaling = _field(bundle, base, "threshold_scaling", "1")
    block = {
        "threshold": _field(bundle, base, "threshold", "mV"),
        "threshold_sigma": _majority_sigma(bundle, "threshold", "mV") * scaling,
        "threshold_scaling": scaling,
        "gate_length": abs(convert(float(gate["value"]), gate["unit"], "ns")),
        "gate_length_sigma": _majority_sigma(bundle, "gate_length", "ns"),
        "gate_strict": bool(gate["strict"]),
        "hysteresis": _field(bundle, base, "hysteresis", "mV"),
        "time_over_threshold": _field(bundle, base, "time_over_threshold", "ns"),
        "time_over_threshold_sigma": _majority_sigma(bundle, "time_over_threshold", "ns"),
        "signal_integral_threshold": _field(bundle, base, "signal_integral_threshold", "mV ns"),
        "output_amplitude": _field(bundle, base, "output_amplitude", "mV"),
        "output_amplitude_sigma_percent": 100.0
        * _variations(
            _member(bundle, base, "output_amplitude").get("variations"), "channel", relative=True
        ),
        "rise_time": _field(bundle, base, "rise_time", "ns"),
        "fall_time": _field(bundle, base, "fall_time", "ns"),
    }
    offset = _member(bundle, base, "multiplicity_offset", required=False)
    if offset is not None:
        block["multiplicity_offset"] = float(offset["value"])
    return block


def _digital_shape(bundle):
    """Return (taps, centre) of the digital-sum shaping; empty taps mean no shaping.

    The shaping table holds a sample column and a coefficient column (the first two columns).
    The taps are the values at the integer samples (linear interpolation, constant extension),
    and the centre is the coefficient-weighted mean sample index (sim_telarray read_shape).
    """
    path = f"{DSUM_PATH}.shaping"
    if _member(bundle, DSUM_PATH, "shaping") is None:
        return [], 0
    table = _table(bundle, DSUM_PATH, "shaping")
    names = list(table.names)
    if len(names) < 2:
        raise ValueError(f"{path} needs a sample column and a coefficient column")
    time = table.values(names[0])
    coefficient = table.values(names[1])
    bound = int((time[-1] - time[0]) / 1.0) + 1
    if bound >= MAX_SHAPE_LENGTH:
        raise ValueError(f"{path} spans {bound} samples; the limit is {MAX_SHAPE_LENGTH}")
    samples = []
    t = time[0]
    while len(samples) < bound and t < time[-1] + 0.5:
        samples.append(float(np.interp(t, time, coefficient)))
        t += 1.0
    taps = np.asarray(samples)
    total = float(taps.sum())
    if total == 0 and float(taps[taps > 0].sum()) == 0:
        raise ValueError(f"{path} is all zero and cannot be rebinned")
    centre = int(float(np.sum(np.arange(taps.size) * taps)) / total) if total != 0 else 0
    return [_integer(value, "digital-sum shaping tap") for value in taps], centre


def _digital_sum_trigger(bundle):
    """Return the digital-sum block; presummation limit null when there is none."""
    base = DSUM_PATH
    taps, centre = _digital_shape(bundle)
    prescale = _member(bundle, base, "prescale")
    limit = _member(bundle, base, "presummation_limit")["value"]
    limit = None if limit is None else _integer(limit, "presummation_limit")
    zero_clipping = _member(bundle, base, "zero_clipping")["value"]
    if zero_clipping not in ZERO_CLIPPING:
        raise ValueError(f"{base}.zero_clipping: unknown value {zero_clipping!r}")
    return {
        "threshold": _integer(_field(bundle, base, "threshold", "count"), "dsum_threshold"),
        "clipping": _integer(_field(bundle, base, "clipping", "count"), "dsum_clipping"),
        "input_threshold": _integer(
            _field(bundle, base, "input_threshold", "count"), "dsum_input_threshold"
        ),
        "offset": _field(bundle, base, "offset", "ns"),
        "pedestal_subtraction": _flag(bundle, base, "pedestal_subtraction"),
        "pre_clipping": _integer(
            _field(bundle, base, "pre_clipping", "count"), "dsum_pre_clipping"
        ),
        "shaping": taps,
        "shaping_centre": centre,
        "prescale": {
            "multiplier": _integer(prescale["multiplier"]["value"], "prescale multiplier"),
            "divisor": _integer(prescale["divisor"]["value"], "prescale divisor"),
        },
        # No limit: a null value or the 24-bit maximum.
        "presummation_limit": limit if limit is not None and 0 < limit < DSUM_PRESUM_NONE else None,
        "presummation_shift": _integer(
            _member(bundle, base, "presummation_shift")["value"], "dsum_presum_shift"
        ),
        "zero_clipping": zero_clipping,
    }


def _trigger_section(bundle, algorithm, groups, pixel_ids, sampling_rate, dropped, spe_table):
    """Return the trigger section: the groups and the block of the selected trigger kind."""
    time_step = 1.0 / sampling_rate
    if algorithm != "digital_sum":
        time_step /= DISC_BITS_PER_BIN
    trigger = {
        "algorithm": algorithm,
        "groups": _trigger_groups(bundle, groups, pixel_ids, algorithm, dropped),
        "delay_compensation": _delay_compensation(bundle, algorithm),
        "time_step": time_step,
        "current_limit": _current_limit(bundle, spe_table),
        "pixel_signal": None if algorithm == "digital_sum" else _pixel_signal(bundle),
        "analog_sum": None,
        "majority": None,
        "digital_sum": None,
        "sector_output": None,
    }
    if algorithm == "analog_sum":
        trigger["analog_sum"] = _analog_sum_trigger(bundle)
    elif algorithm == "majority":
        trigger["majority"] = _majority_trigger(bundle)
        trigger["sector_output"] = _sector_output(bundle)
    else:
        trigger["digital_sum"] = _digital_sum_trigger(bundle)
    return trigger


def _voltage_out_of_range(numerator, denominator):
    """Return True when the PMT voltage ratio is outside the physical range (sim_telarray)."""
    if denominator == 0.0:
        return numerator >= 1.0
    return numerator >= denominator


def _voltage_relation(bundle, detector):
    """Return the PMT section (None without a PMT).

    As sim_telarray: zero transit times without a total or a voltage ratio; out-of-range values
    are an error. The voltage sigma is the relative sigma of the total voltage.
    """
    if detector != "pmt":
        return None
    base = "telescope.camera.photodetector.pmt.transit_time"
    total = _field(bundle, base, "nominal.total", "ns")
    first = _field(bundle, base, "nominal.cathode_to_first_dynode", "ns")
    numerator = _field(bundle, base, "nominal.first_dynode_voltage", "V")
    denominator = _field(bundle, base, "nominal.total_voltage", "V")
    if total == 0.0 or numerator == 0.0:
        first = numerator = denominator = 0.0
    elif first >= total or _voltage_out_of_range(numerator, denominator):
        raise ValueError(
            f"PMT transit time out of range: total {total} ns, cathode to first dynode {first} ns, "
            f"voltage {numerator} / {denominator}"
        )
    fraction = numerator / denominator if denominator > 0 else numerator
    voltage_sigma = _field(bundle, base, "voltage_variation", "1", required=False)
    return {
        "transit_time": total,
        "transit_time_first_dynode": first,
        "first_dynode_fraction": fraction,
        "gain_index": _scalar(
            bundle, "telescope.camera.photodetector.pmt.gain_voltage_response", "1"
        ),
        "relative_sigma": 0.0 if voltage_sigma is None else voltage_sigma,
    }
