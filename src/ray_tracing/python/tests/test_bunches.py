"""Photon bunches: thinning, unweighting, fractional sizes, frames and invariances."""

import math

import numpy as np
import pytest
from obdeect.ray_tracing import OpticalModel, ThreadPool
from obdeect.ray_tracing.bounds import mirror_support as _mirror_support
from obdeect.ray_tracing.bounds import obscurer_top_z_m as _obscurer_top_z_m
from obdeect.ray_tracing.compile import optical_model_from_records
from obdeect.ray_tracing.compiler import model_hash
from telescopes import dual as telescopes_dual
from telescopes import record, segmented

IDENTITY = np.eye(3)
ORIGIN = (0.0, 0.0, 0.0)
SEED = 20261026
TOWARDS = (0.02, 0.01, math.sqrt(1 - 0.02**2 - 0.01**2))

TRACE_COLUMNS = ("position_m", "direction", "time_ns", "weight")


def compiled(**changes):
    records, files = segmented(**changes)
    return optical_model_from_records(
        records, files.__getitem__, configuration_seed=1, propagation_group_index=1.0
    )


def edited(model, change):
    """A copy of `model` whose document `change(document)` modified."""
    document = model.document
    change(document)
    document["sha256"] = model_hash(document)
    return OpticalModel(document)


def constant_reflectivity(value):
    def change(document):
        document["optics"]["primary"]["reflectivity"] = {
            "wavelength_min_nm": 300.0,
            "wavelength_step_nm": 100.0,
            "incidence_deg": [0.0],
            "values": [[value], [value]],
        }

    return change


def graded_responses(document):
    """Reflectivity falling with wavelength and a degradation gradient over each facet."""
    primary = document["optics"]["primary"]
    primary["reflectivity"] = {
        "wavelength_min_nm": 300.0,
        "wavelength_step_nm": 100.0,
        "incidence_deg": [0.0, 5.0],
        "values": [[0.9, 0.8], [0.8, 0.7], [0.7, 0.6]],
    }
    axis = [-0.6, 0.0, 0.6]
    primary["degradation"] = {
        "x_m": axis,
        "y_m": axis,
        "values": [[0.3, 0.3, 0.3], [0.6, 0.6, 0.6], [0.95, 0.95, 0.95]],
        "outside": "clamp",
    }


def star_bunches(model, count, *, first_id=0, size=1.0, wavelength_nm=400.0, towards=TOWARDS):
    """Star photons as bunches (identity frame, unit 1) and the plane height of their input."""
    photons = model.star_photons(count, seed=SEED, first_id=first_id, towards_source=towards)
    plane_z = float(photons["position_m"][0, 2])
    assert np.all(photons["position_m"][:, 2] == plane_z)
    bunches = {
        "x": photons["position_m"][:, 0].astype(np.float32),
        "y": photons["position_m"][:, 1].astype(np.float32),
        "cx": photons["direction"][:, 0].astype(np.float32),
        "cy": photons["direction"][:, 1].astype(np.float32),
        "time_ns": photons["time_ns"].astype(np.float32),
        "zem": np.full(count, 1000.0, dtype=np.float32),
        "size": np.full(count, size, dtype=np.float32),
        "wavelength_nm": np.full(count, wavelength_nm, dtype=np.float32),
        "bunch_id": np.arange(first_id, first_id + count, dtype=np.uint64),
    }
    return bunches, plane_z


def trace_bunches(model, bunches, plane_z, **options):
    options.setdefault("seed", SEED)
    return model.trace_bunches(
        bunches,
        frame_rotation=options.pop("frame_rotation", IDENTITY),
        frame_offset_m=options.pop("frame_offset_m", ORIGIN),
        length_unit_m=options.pop("length_unit_m", 1.0),
        plane_z=plane_z,
        **options,
    )


def as_photons(bunches, plane_z):
    """The photons of identity-frame bunches, as `trace` takes them (float32 values widened)."""
    n = len(bunches["x"])
    cx = bunches["cx"].astype(np.float64)
    cy = bunches["cy"].astype(np.float64)
    cz = -np.sqrt(np.maximum(0.0, 1.0 - cx * cx - cy * cy))
    position = np.stack(
        [
            bunches["x"].astype(np.float64),
            bunches["y"].astype(np.float64),
            np.full(n, plane_z),
        ],
        axis=1,
    )
    return {
        "position_m": position,
        "direction": np.stack([cx, cy, cz], axis=1),
        "wavelength_nm": bunches["wavelength_nm"].astype(np.float64),
        "time_ns": bunches["time_ns"].astype(np.float64),
        "weight": np.ones(n),
        "photon_id": bunches["bunch_id"],
    }


def constant_acceptance(value):
    return (np.array([100.0, 1000.0]), np.array([0.0, 1.0e6]), np.full((2, 2), value))


def test_without_responses_bunches_equal_traced_photons_bitwise():
    model = compiled(telescope_transmission=None)
    bunches, plane_z = star_bunches(model, 20000)
    out = trace_bunches(model, bunches, plane_z)
    ref = model.trace(as_photons(bunches, plane_z), seed=SEED, detected_only=True)
    assert len(out["weight"]) == len(ref["weight"]) > 1000
    for name in TRACE_COLUMNS:
        assert np.array_equal(out[name], ref[name]), name
    assert np.array_equal(out["wavelength_nm"], np.full(len(ref["weight"]), 400.0))
    assert np.all(out["sub_photon"] == 0)
    assert out["bunch_index"].dtype == np.uint64 and out["sub_photon"].dtype == np.uint32
    detected = model.trace(
        as_photons(bunches, plane_z), seed=SEED, detected_only=True, outputs=["index"]
    )
    assert np.array_equal(out["bunch_index"], detected["index"])


def test_expected_count_with_reflectivity_and_acceptance():
    model = edited(compiled(telescope_transmission=None), constant_reflectivity(0.8))
    n = 200_000
    bunches, plane_z = star_bunches(model, n)
    geometry = model.trace(
        as_photons(bunches, plane_z), seed=SEED, apply_responses=False, detected_only=True
    )
    expected = 0.3 * 0.8 * len(geometry["weight"])
    out = trace_bunches(model, bunches, plane_z, acceptance=constant_acceptance(0.3))
    count = len(out["weight"])
    print(f"expected count: {count} vs {expected:.1f}, limit {5 * math.sqrt(expected):.1f}")
    assert abs(count - expected) < 5 * math.sqrt(expected)
    assert np.all(out["weight"] == 1.0)
    # The thinning already contains the response bound, so the ratio is 1 and the
    # unweighting keeps everything; without it the weight is that ratio.
    kept = trace_bunches(
        model, bunches, plane_z, acceptance=constant_acceptance(0.3), unweighting=False
    )
    assert len(kept["weight"]) == count
    assert np.allclose(kept["weight"], 1.0, rtol=2e-12, atol=0.0)


def test_fractional_sizes():
    model = compiled(telescope_transmission=None)
    n = 100_000
    bunches, plane_z = star_bunches(model, n)
    geometry = model.trace(
        as_photons(bunches, plane_z), seed=SEED, apply_responses=False, detected_only=True
    )
    detected = len(geometry["weight"])
    expected = 2.5 * detected

    whole = {**bunches, "size": np.full(n, 2.5, dtype=np.float32)}
    count_whole = len(trace_bunches(model, whole, plane_z)["weight"])

    # The same photons as bunches of 2.0 and of 0.5 (other ids).
    split = {
        name: np.concatenate([values, values]) for name, values in bunches.items() if name != "size"
    }
    split["size"] = np.concatenate([np.full(n, 2.0), np.full(n, 0.5)]).astype(np.float32)
    split["bunch_id"] = np.arange(2 * n, dtype=np.uint64) + np.uint64(10_000_000)
    count_split = len(trace_bunches(model, split, plane_z)["weight"])

    limit = 5 * math.sqrt(expected)
    print(f"fractional sizes: {count_whole}, {count_split} vs {expected:.1f}, limit {limit:.1f}")
    assert abs(count_whole - expected) < limit
    assert abs(count_split - expected) < limit
    assert abs(count_whole - count_split) < limit


def test_mean_rows_per_bunch_equal_the_size():
    # Vertical light on the mirror at x = 1.25 m, away from the camera shadow: all bunches hit.
    model = compiled(telescope_transmission=None)
    rng = np.random.default_rng(5)
    n = 100_000
    for size in (2.5, 0.5, 3.2):
        bunches = {
            "x": (1.25 + rng.uniform(-0.3, 0.3, n)).astype(np.float32),
            "y": rng.uniform(-0.3, 0.3, n).astype(np.float32),
            "cx": np.zeros(n, dtype=np.float32),
            "cy": np.zeros(n, dtype=np.float32),
            "time_ns": np.zeros(n, dtype=np.float32),
            "zem": np.full(n, 8000.0, dtype=np.float32),
            "size": np.full(n, size, dtype=np.float32),
            "wavelength_nm": np.full(n, 400.0, dtype=np.float32),
            "bunch_id": np.arange(n, dtype=np.uint64),
        }
        out = trace_bunches(model, bunches, 30.0)
        mean = len(out["weight"]) / n
        limit = 5 * math.sqrt(size * n) / n
        print(f"mean rows per bunch of size {size}: {mean:.5f}, limit {limit:.5f}")
        assert abs(mean - np.float32(size)) < limit
        assert np.max(out["sub_photon"]) == math.ceil(size) - 1
        assert np.all(np.diff(out["bunch_index"].astype(np.int64)) >= 0)


def ks_distance(first, second):
    """Two-sample empirical CDF distance, including ties in both samples."""
    first, second = np.sort(first), np.sort(second)
    values = np.concatenate((first, second))
    return np.max(
        np.abs(
            np.searchsorted(first, values, side="right") / len(first)
            - np.searchsorted(second, values, side="right") / len(second)
        )
    )


def test_ks_distance_with_ties_and_unequal_sizes():
    assert ks_distance([0, 0, 1, 2], [0, 1, 1]) == pytest.approx(1 / 4)
    assert ks_distance([1, 1], [1, 1, 1]) == 0
    assert ks_distance([0, 0], [1, 1]) == 1


def test_survivors_follow_the_weighted_trace_distribution():
    model = edited(compiled(telescope_transmission=None), graded_responses)
    n = 400_000
    bunches, plane_z = star_bunches(model, n, wavelength_nm=450.0)
    out = trace_bunches(model, bunches, plane_z)
    # Reference: other photons, traced with weights, then kept with probability = weight.
    reference_bunches, reference_z = star_bunches(
        model, n, first_id=50_000_000, wavelength_nm=450.0
    )
    traced = model.trace(as_photons(reference_bunches, reference_z), seed=SEED, detected_only=True)
    assert np.all(traced["weight"] <= 1.0)
    keep = np.random.default_rng(77).random(len(traced["weight"])) < traced["weight"]
    assert len(out["weight"]) > 20_000 and keep.sum() > 20_000
    for axis in (0, 1):
        first = out["position_m"][:, axis]
        second = traced["position_m"][keep, axis]
        distance = ks_distance(first, second)
        # Asymptotic two-sided KS critical value at alpha=0.001.
        limit = math.sqrt(-0.5 * math.log(0.001 / 2) * (1 / len(first) + 1 / len(second)))
        print(f"KS on axis {axis}: D={distance:.5f}, limit={limit:.5f}")
        assert distance < limit
    # The mean weight also agrees: survivors / traced photons.
    expected = traced["weight"].sum()
    assert abs(len(out["weight"]) - expected) < 5 * math.sqrt(expected)


def test_threads_pool_and_splitting_do_not_change_the_result():
    model = edited(
        compiled(
            telescope_transmission=None,
            mirror_reflection_random_angle=record(
                "mirror_reflection_random_angle", [0.01, 0.2, 0.05], ["deg", "null", "deg"]
            ),
        ),
        graded_responses,
    )
    n = 30_000
    bunches, plane_z = star_bunches(model, n, size=2.5, wavelength_nm=0.0)
    density = (np.array([300.0, 600.0]), np.array([1.0, 1.0]))
    options = {"acceptance": constant_acceptance(0.9), "wavelength_density": density}
    one = trace_bunches(model, bunches, plane_z, threads=1, **options)
    assert len(one["weight"]) > 1000
    four = trace_bunches(model, bunches, plane_z, threads=4, **options)
    pool = ThreadPool(3)
    pooled = trace_bunches(model, bunches, plane_z, pool=pool, **options)
    for other in (four, pooled):
        assert set(other) == set(one)
        for name in one:
            assert np.array_equal(one[name], other[name]), name

    cut = 12345
    first = {name: values[:cut] for name, values in bunches.items()}
    second = {name: values[cut:] for name, values in bunches.items()}
    a = trace_bunches(model, first, plane_z, pool=pool, **options)
    b = trace_bunches(model, second, plane_z, pool=pool, **options)
    b["bunch_index"] = b["bunch_index"] + np.uint64(cut)
    for name in one:
        assert np.array_equal(one[name], np.concatenate([a[name], b[name]])), name

    # Sub-photons of one bunch draw their own scatter: same bunch, other position.
    index = one["bunch_index"].astype(np.int64)
    rows0 = np.flatnonzero(one["sub_photon"] == 0)
    rows1 = np.flatnonzero(one["sub_photon"] == 1)
    common, at0, at1 = np.intersect1d(index[rows0], index[rows1], return_indices=True)
    assert len(common) > 100
    assert np.all(one["position_m"][rows0[at0], 0] != one["position_m"][rows1[at1], 0])


def test_invalid_input_is_rejected_before_tracing():
    model = compiled(telescope_transmission=None)
    bunches, plane_z = star_bunches(model, 100)
    slanted = IDENTITY.copy()
    slanted[0, 0] = 1.0 + 1e-9
    with pytest.raises(ValueError, match="orthonormal"):
        trace_bunches(model, bunches, plane_z, frame_rotation=slanted)
    with pytest.raises(ValueError, match="length unit"):
        trace_bunches(model, bunches, plane_z, length_unit_m=0.0)
    with pytest.raises(ValueError, match="acceptance"):
        trace_bunches(model, bunches, plane_z, acceptance=constant_acceptance(1.01))
    with pytest.raises(ValueError, match="acceptance"):
        trace_bunches(model, bunches, plane_z, acceptance=constant_acceptance(-0.01))
    repeated = (np.array([100.0, 100.0]), np.array([0.0, 1.0e6]), np.full((2, 2), 0.5))
    with pytest.raises(ValueError, match="acceptance"):
        trace_bunches(model, bunches, plane_z, acceptance=repeated)
    unsampled = {**bunches, "wavelength_nm": np.zeros(100, dtype=np.float32)}
    with pytest.raises(ValueError, match="density"):
        trace_bunches(
            model, unsampled, plane_z, wavelength_density=(np.array([0.0, 500.0]), np.ones(2))
        )
    with pytest.raises(ValueError, match="wavelength"):
        trace_bunches(model, unsampled, plane_z)
    with pytest.raises(ValueError, match="same length"):
        trace_bunches(model, {**bunches, "y": bunches["y"][:-1]}, plane_z)


# The bunch-row check reports one message for every bad row (the wavelength clause is the text of
# the C++ error, not the cause of the row): the tests match the message they get.
BAD_ROW_MESSAGE = "invalid size, position, direction, time or wavelength"


@pytest.mark.parametrize(
    ("name", "bad"), [("size", 0.0), ("size", np.nan), ("x", np.inf), ("cx", 1.5)]
)
def test_non_finite_or_out_of_range_bunch_row_is_rejected(name, bad):
    model = compiled(telescope_transmission=None)
    bunches, plane_z = star_bunches(model, 100)
    bunches[name] = bunches[name].copy()
    bunches[name][50] = bad
    with pytest.raises(ValueError, match=BAD_ROW_MESSAGE):
        trace_bunches(model, bunches, plane_z)


def test_bunch_larger_than_the_random_counter_block_is_rejected_up_front():
    # The sub-photon index is a 24-bit random-counter block: a larger bunch is invalid input.
    model = compiled(telescope_transmission=None)
    bunches, plane_z = star_bunches(model, 4)
    bunches["size"] = np.full(4, 2.0**25, dtype=np.float32)
    with pytest.raises(ValueError, match="at most 16777216"):
        trace_bunches(model, bunches, plane_z)


def test_horizontal_bunch_without_cz_is_rejected():
    # Without cz the direction is derived: a horizontal bunch (cx^2 + cy^2 = 1) is rejected.
    model = compiled(telescope_transmission=None)
    bunches, plane_z = star_bunches(model, 100)
    bunches["cx"], bunches["cy"] = bunches["cx"].copy(), bunches["cy"].copy()
    bunches["cx"][50], bunches["cy"][50] = 1.0, 0.0
    with pytest.raises(ValueError, match=BAD_ROW_MESSAGE):
        trace_bunches(model, bunches, plane_z)


def test_sampled_wavelengths_follow_the_density():
    model = compiled(telescope_transmission=None)
    nodes = np.linspace(300.0, 600.0, 301)
    values = 1.0 / nodes**2
    n = 300_000
    bunches, plane_z = star_bunches(model, n, wavelength_nm=0.0)
    out = trace_bunches(model, bunches, plane_z, wavelength_density=(nodes, values))

    # Exact moments of the piecewise linear density (Simpson is exact up to cubics).
    a, b = nodes[:-1], nodes[1:]
    mid = 0.5 * (a + b)
    density_mid = 0.5 * (values[:-1] + values[1:])

    def integral(power):
        return np.sum(
            (b - a)
            / 6
            * (a**power * values[:-1] + 4 * mid**power * density_mid + b**power * values[1:])
        )

    norm = integral(0)
    mean = integral(1) / norm
    sigma = math.sqrt(integral(2) / norm - mean**2)
    count = len(out["wavelength_nm"])
    sampled = out["wavelength_nm"].mean()
    print(f"wavelength mean {sampled:.4f} vs {mean:.4f}, limit {5 * sigma / math.sqrt(count):.4f}")
    assert count > 10_000
    assert abs(sampled - mean) < 5 * sigma / math.sqrt(count)
    assert out["wavelength_nm"].min() >= 300.0 and out["wavelength_nm"].max() <= 600.0


def test_inverse_square_law_gives_wavelengths_in_range():
    model = edited(compiled(telescope_transmission=None), constant_reflectivity(1.0))
    bunches, plane_z = star_bunches(model, 20000, wavelength_nm=0.0)
    out = trace_bunches(model, bunches, plane_z, wavelength_law=(300.0, 600.0), unweighting=False)
    w = out["wavelength_nm"]
    assert len(w) > 1000
    assert np.all((w >= 300.0) & (w <= 600.0))


def test_inverse_square_law_follows_the_law():
    # Density p(l) = (1/l^2) / (1/lo - 1/hi) on [lo, hi] has E[l] = ln(hi/lo) / (1/lo - 1/hi).
    lo, hi = 300.0, 600.0
    model = edited(compiled(telescope_transmission=None), constant_reflectivity(1.0))
    n = 200_000
    bunches, plane_z = star_bunches(model, n, wavelength_nm=0.0)
    out = trace_bunches(model, bunches, plane_z, wavelength_law=(lo, hi), unweighting=False)
    w = out["wavelength_nm"]
    expected = math.log(hi / lo) / (1.0 / lo - 1.0 / hi)
    sd = w.std(ddof=1)
    print(
        f"wavelength mean {w.mean():.4f} vs {expected:.4f}, limit {5 * sd / math.sqrt(len(w)):.4f}"
    )
    assert len(w) > 50_000
    assert abs(w.mean() - expected) < 5 * sd / math.sqrt(len(w))


def test_wavelength_law_with_equal_limits_is_one_wavelength():
    model = edited(compiled(telescope_transmission=None), constant_reflectivity(1.0))
    bunches, plane_z = star_bunches(model, 2000, wavelength_nm=0.0)
    out = trace_bunches(model, bunches, plane_z, wavelength_law=(400.0, 400.0), unweighting=False)
    assert len(out["wavelength_nm"]) > 100
    assert np.all(out["wavelength_nm"] == 400.0)


def test_wavelength_law_rejects_invalid_limits():
    model = compiled(telescope_transmission=None)
    bunches, plane_z = star_bunches(model, 100, wavelength_nm=0.0)
    # lo below 1 nm is rejected.
    for law in (
        (0.0, 600.0),
        (0.5, 0.75),
        (-300.0, 600.0),
        (600.0, 300.0),
        (300.0, np.inf),
    ):
        with pytest.raises(ValueError, match="wavelength law"):
            trace_bunches(model, bunches, plane_z, wavelength_law=law)
    with pytest.raises(ValueError, match="one wavelength law"):
        trace_bunches(
            model,
            bunches,
            plane_z,
            wavelength_law=(300.0, 600.0),
            wavelength_density=(np.array([300.0, 600.0]), np.ones(2)),
        )


def test_frame_places_the_input_plane():
    # Rotating the input frame by 90 degrees about z and shifting it moves the photons.
    model = compiled(telescope_transmission=None)
    bunches, plane_z = star_bunches(model, 20000)
    base = trace_bunches(model, bunches, plane_z)
    rotation = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
    # Input (x, y) = rotation^T (telescope x, y): the same photons, now in a turned frame.
    turned = {
        **bunches,
        "x": bunches["y"].copy(),
        "y": -bunches["x"],
        "cx": bunches["cy"].copy(),
        "cy": -bunches["cx"],
    }
    out = trace_bunches(model, turned, plane_z, frame_rotation=rotation)
    assert np.array_equal(out["bunch_index"], base["bunch_index"])
    assert np.allclose(out["position_m"], base["position_m"], atol=1e-9)
    # Lengths in centimetres.
    centimetres = {
        **bunches,
        "x": bunches["x"] * np.float32(100.0),
        "y": bunches["y"] * np.float32(100.0),
    }
    scaled = trace_bunches(model, centimetres, plane_z * 100.0, length_unit_m=0.01)
    assert abs(len(scaled["weight"]) - len(base["weight"])) < 0.01 * len(base["weight"])


def with_transmission(on_axis):
    """A single-mirror telescope with this on-axis transmission (other values as in `segmented`)."""
    return compiled(
        telescope_transmission=record("telescope_transmission", [on_axis, 1, 0.1, 5.0, 2.0, 0.0])
    )


def test_normalised_transmission_is_off_by_default_and_weights_stay_within_bound():
    model = with_transmission(0.8)
    bunches, plane_z = star_bunches(model, 20000)
    default = trace_bunches(model, bunches, plane_z, unweighting=False)
    off = trace_bunches(model, bunches, plane_z, unweighting=False, normalise_transmission=False)
    assert len(default["weight"]) > 1000
    for name in default:
        assert np.array_equal(default[name], off[name]), name
    # Without unweighting the weights are the ratio t / bound, so they lie in (0, 1].
    assert np.all(off["weight"] > 0.0) and np.all(off["weight"] <= 1.0)


def test_normalised_transmission_count_scales_by_inverse_on_axis():
    # Reflectivity 1: the bound is the on-axis transmission. With unweighting, the
    # normalised bound keeps 1 / on_axis more photons, so N_norm * on_axis ~ N_abs.
    on_axis = 0.8
    model = edited(with_transmission(on_axis), constant_reflectivity(1.0))
    n = 200_000
    bunches, plane_z = star_bunches(model, n)
    absolute = trace_bunches(model, bunches, plane_z, acceptance=constant_acceptance(1.0))
    normalised = trace_bunches(
        model,
        bunches,
        plane_z,
        acceptance=constant_acceptance(1.0),
        normalise_transmission=True,
    )
    n_abs = len(absolute["weight"])
    n_norm = len(normalised["weight"])
    limit = 5 * math.sqrt(n_abs * on_axis)
    print(f"normalised count: {n_norm * on_axis:.1f} vs {n_abs}, limit {limit:.1f}")
    assert n_abs > 1000
    assert abs(n_norm * on_axis - n_abs) < limit
    assert np.all(normalised["weight"] == 1.0)


def test_normalised_transmission_scales_weight_sums_by_inverse_on_axis():
    # Unweighting off: the weights are t / bound, and the thinning keeps more photons,
    # so the expected sum of weights grows by 1 / on_axis. The tolerance uses the
    # plug-in variance sum(w^2) of each output (a Bernoulli sum with w <= 1); the
    # two runs share photons, so this is an approximate check, not a bound.
    on_axis = 0.8
    model = edited(with_transmission(on_axis), constant_reflectivity(1.0))
    n = 200_000
    bunches, plane_z = star_bunches(model, n)
    absolute = trace_bunches(
        model, bunches, plane_z, unweighting=False, acceptance=constant_acceptance(1.0)
    )
    normalised = trace_bunches(
        model,
        bunches,
        plane_z,
        unweighting=False,
        acceptance=constant_acceptance(1.0),
        normalise_transmission=True,
    )
    assert np.all(absolute["weight"] <= 1.0) and np.all(normalised["weight"] <= 1.0)
    sum_abs = absolute["weight"].sum()
    sum_norm = normalised["weight"].sum()
    variance = np.sum(absolute["weight"] ** 2) + on_axis**2 * np.sum(normalised["weight"] ** 2)
    limit = 5 * math.sqrt(variance)
    print(f"weight sums: {on_axis * sum_norm:.1f} vs {sum_abs:.1f}, limit {limit:.1f}")
    assert abs(on_axis * sum_norm - sum_abs) < limit


def test_normalised_transmission_keeps_errors():
    model = with_transmission(0.8)
    bunches, plane_z = star_bunches(model, 100)
    with pytest.raises(ValueError, match="orthonormal"):
        trace_bunches(
            model, bunches, plane_z, normalise_transmission=True, frame_rotation=np.eye(3) * 1.1
        )
    with pytest.raises(ValueError, match="acceptance"):
        trace_bunches(
            model,
            bunches,
            plane_z,
            normalise_transmission=True,
            acceptance=constant_acceptance(1.01),
        )
    broken = {**bunches, "size": np.zeros(100, dtype=np.float32)}
    with pytest.raises(ValueError, match="invalid"):
        trace_bunches(model, broken, plane_z, normalise_transmission=True)


def test_obscurer_top_bounds_square_plate_and_frustum_wall():
    # Tilted square plate: circumradius sqrt(2) x half width = sqrt(2), and the sine of the tilt
    # is 1/sqrt(2), so the top is 1 above the centre.
    square = {
        "centre_m": [0.0, 0.0, 2.0],
        "normal": [1.0, 0.0, 1.0],
        "aperture": "square",
        "diameter_m": 2.0,
    }
    assert _obscurer_top_z_m(square) == pytest.approx(3.0)
    # Tilted frustum: its outer radius is the end radius plus the wall thickness.
    frustum = {
        "start_m": [0.0, 0.0, 0.0],
        "end_m": [1.0, 0.0, 1.0],
        "start_radius_m": 1.0,
        "end_radius_m": 1.0,
        "thickness_m": 0.5,
        "solid": False,
    }
    assert _obscurer_top_z_m(frustum) == pytest.approx(1.0 + 1.5 / math.sqrt(2.0))


def test_input_plane_below_an_incoming_obscurer_is_rejected():
    model = compiled(telescope_transmission=None)
    top = model.max_incoming_obscurer_z_m()
    assert top is not None
    bunches, _ = star_bunches(model, 1000)
    # The default model's incoming obscurer is the camera-front plate, a horizontal disk: its
    # highest point is its centre height.
    plate = next(o for o in model.document["optics"]["obscurers"] if o["name"] == "camera-front")
    assert top == pytest.approx(plate["centre_m"][2])
    with pytest.raises(ValueError, match="input plane below incoming obscurer 'camera-front'"):
        trace_bunches(model, bunches, 0.5 * top)


def test_input_plane_above_an_incoming_obscurer_is_accepted():
    model = compiled(telescope_transmission=None)
    top = model.max_incoming_obscurer_z_m()
    bunches, plane_z = star_bunches(model, 1000)
    assert plane_z > top
    assert "weight" in trace_bunches(model, bunches, plane_z)
    assert "weight" in trace_bunches(model, bunches, 1.02 * top)


def test_plane_height_is_taken_along_the_telescope_axis():
    model = compiled(telescope_transmission=None)
    top = model.max_incoming_obscurer_z_m()
    bunches, _ = star_bunches(model, 1000)
    # Rotation about x by 20 deg: the input z axis makes an angle of 20 deg with the telescope axis.
    angle = math.radians(20.0)
    tilted = np.array([
        [1.0, 0.0, 0.0],
        [0.0, math.cos(angle), -math.sin(angle)],
        [0.0, math.sin(angle), math.cos(angle)],
    ])
    # At the telescope axis the height is input height / cos(angle).
    with pytest.raises(ValueError, match="below incoming obscurer"):
        trace_bunches(model, bunches, 0.5 * top * math.cos(angle), frame_rotation=tilted)
    assert "weight" in trace_bunches(model, bunches, 2.0 * top, frame_rotation=tilted)


def test_tilted_plane_cuts_incoming_obscurer():
    model = compiled(telescope_transmission=None)
    top = model.max_incoming_obscurer_z_m()
    bunches, _ = star_bunches(model, 10)
    angle = math.radians(20.0)
    tilted = np.array([
        [1.0, 0.0, 0.0],
        [0.0, math.cos(angle), -math.sin(angle)],
        [0.0, math.sin(angle), math.cos(angle)],
    ])
    # The input origin is above the plate, but the plane crosses its edge.
    plane_z = (top + 0.01) / math.cos(angle)
    with pytest.raises(ValueError, match="below incoming obscurer 'camera-front'"):
        trace_bunches(
            model,
            bunches,
            plane_z,
            frame_rotation=tilted,
            frame_offset_m=(0.0, math.sin(angle) * plane_z, 0.0),
        )


def test_tilted_plane_above_a_slanted_cylinder_is_accepted():
    # Rotation about x by 20 deg: the plane normal is n = (0, -sin, cos). The cylinder runs from
    # (0, -1, 0) to (0, 1, 1), so its lateral extreme (y = -1, z = 0) is not its highest point
    # (y = 1, z = 1). Its support max n.q is about 0.65, but the old bound (max lateral support
    # + max z) gives about 1.28: the plane at n.p = 1.6 lies above the cylinder everywhere.
    angle = math.radians(20.0)
    tilted = np.array([
        [1.0, 0.0, 0.0],
        [0.0, math.cos(angle), -math.sin(angle)],
        [0.0, math.sin(angle), math.cos(angle)],
    ])
    cylinder = {
        "id": 900,
        "name": "slanted-cylinder",
        "group": "test",
        "legs": ["incoming"],
        "shape": "cylinder",
        "start_m": [0.0, -1.0, 0.0],
        "end_m": [0.0, 1.0, 1.0],
        "diameter_m": 0.1,
    }

    def only_cylinder(document):
        document["optics"]["obscurers"] = [cylinder]

    model = edited(compiled(telescope_transmission=None), only_cylinder)
    bunches, _ = star_bunches(model, 10)
    # The segmented mirror reaches 1.44 along this normal, so the plane lies above it too.
    assert "weight" in trace_bunches(model, bunches, 1.6, frame_rotation=tilted)
    # A plane at n.p = 0.3 passes through the cylinder's low end (height 0 at y = -1): rejected.
    with pytest.raises(ValueError, match="input plane below incoming obscurer 'slanted-cylinder'"):
        trace_bunches(model, bunches, 0.3, frame_rotation=tilted)


def test_simtools_plane_at_60_degrees_is_accepted():
    model = compiled(telescope_transmission=None)
    top = model.max_incoming_obscurer_z_m()
    bunches, _ = star_bunches(model, 10)
    angle = math.radians(60.0)
    tilted = np.array([
        [1.0, 0.0, 0.0],
        [0.0, math.cos(angle), -math.sin(angle)],
        [0.0, math.sin(angle), math.cos(angle)],
    ])
    # simtools uses a one metre margin and a ground-horizontal plane.
    assert "weight" in trace_bunches(
        model, bunches, (top + 1.0) / math.cos(angle), frame_rotation=tilted
    )


def test_plane_height_uses_the_length_unit():
    model = compiled(telescope_transmission=None)
    top = model.max_incoming_obscurer_z_m()
    bunches, _ = star_bunches(model, 1000)
    # Input in centimetres: the same height is 102 * top in input units.
    with pytest.raises(ValueError, match="below incoming obscurer"):
        trace_bunches(model, bunches, 50.0 * top, length_unit_m=0.01)
    assert "weight" in trace_bunches(model, bunches, 102.0 * top, length_unit_m=0.01)


def test_without_incoming_obscurers_no_height_is_rejected():
    model = compiled(
        telescope_transmission=None, camera_body_diameter=record("camera_body_diameter", 0.0, "cm")
    )
    assert model.max_incoming_obscurer_z_m() is None
    bunches, plane_z = star_bunches(model, 1000)
    assert "weight" in trace_bunches(model, bunches, plane_z)


def without_obscurers(model):
    """A copy of `model` without obscurers, so that the mirrors alone limit the input plane."""

    def remove(document):
        document["optics"]["obscurers"] = []

    return edited(model, remove)


def dual_without_obscurers():
    records, files = telescopes_dual()
    return without_obscurers(
        optical_model_from_records(
            records, files.__getitem__, configuration_seed=1, propagation_group_index=1.0
        )
    )


def test_input_plane_below_a_mirror_is_rejected():
    model = dual_without_obscurers()
    top = model.max_mirror_z_m()
    assert top is not None and top > 0.0
    bunches, _ = star_bunches(model, 1000)
    # The highest mirror point lies at `top` on the axis: a plane below it would drop its photons.
    with pytest.raises(ValueError, match="input plane below the primary mirror"):
        trace_bunches(model, bunches, 0.5 * top)
    assert "weight" in trace_bunches(model, bunches, 1.02 * top)


def test_asphere_support_bounds_peak_between_samples():
    # z = -(r² - peak²)² has its maximum halfway between grid points.
    peak = 1000.5 / 2048
    mirror = {
        "asphere": {
            "inner_radius_m": 0.0,
            "outer_radius_m": 1.0,
            "radial_scale_m": 1.0,
            "vertex_z_m": 0.0,
            "coefficients_m": [-(peak**4), 2 * peak**2, -1.0],
        }
    }
    assert _mirror_support(mirror, np.array([0.0, 0.0, 1.0])) >= 0.0


def test_mirror_support_is_the_highest_point_along_the_direction():
    model = dual_without_obscurers()
    asphere = model.document["optics"]["primary"]["asphere"]
    radii = np.linspace(asphere["inner_radius_m"], asphere["outer_radius_m"], 401)
    phi = np.linspace(0.0, 2.0 * np.pi, 720)
    z = np.full(radii.shape, asphere["vertex_z_m"])
    for i, coefficient in enumerate(asphere["coefficients_m"]):
        z += coefficient * (radii / asphere["radial_scale_m"]) ** (2 * i)
    rr, pp = np.meshgrid(radii, phi)
    points = np.stack([rr * np.cos(pp), rr * np.sin(pp), np.broadcast_to(z, rr.shape)], axis=-1)
    for direction in [(0.0, 0.0, 1.0), (0.3, -0.2, 0.93), (-0.5, 0.1, 0.86)]:
        direction = np.asarray(direction) / np.linalg.norm(direction)
        brute = float(np.max(points.reshape(-1, 3) @ direction))
        support = dict(model.mirrors_support(direction))["primary"]
        assert support == pytest.approx(brute, abs=1e-5)
        assert support >= brute - 1e-9
    segmented_model = compiled(telescope_transmission=None)
    centres = [f["centre_m"] for f in segmented_model.document["optics"]["primary"]["facets"]]
    support = dict(segmented_model.mirrors_support(np.array([0.0, 0.0, 1.0])))["primary"]
    assert support >= max(c[2] for c in centres)
