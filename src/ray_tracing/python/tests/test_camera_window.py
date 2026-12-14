"""Camera window of synthetic bundles: the window is described once, by its branch.

A traced window (``telescope.camera.entrance.window.type`` = traced) is compiled into the
optical model as ``camera_window``; a filter window is not (the camera applies it). Each branch
that is not selected must be absent.
"""

import math

import pytest
from obdeect.ray_tracing.errors import ModelError
from telescopes import (
    Asset,
    compile_telescope,
    dual,
    filter_window,
    m,
    segmented,
    traced_window,
)


def build(telescope, **options):
    options.setdefault("seed", 1)
    options.setdefault("propagation_group_index", 1.0)
    return compile_telescope(telescope, **options).document


def test_filter_window_gives_no_traced_window():
    document = build(segmented(filter_window()))
    assert "camera_window" not in document["optics"]


def test_traced_sphere_is_compiled_from_the_geometry_and_tables():
    document = build(segmented(traced_window("sphere")))
    window = document["optics"]["camera_window"]
    focal = document["optics"]["focal_surface"]
    assert window["shape"] == "sphere"
    assert window["id"] == 8  # seven mirrors, focal surface 7
    assert window["axis_direction"] == "positive_z"
    assert window["radius_of_curvature_m"] == pytest.approx(3.5)
    assert window["thickness_m"] == pytest.approx(0.005)
    assert window["aperture_radius_m"] == pytest.approx(0.6)
    assert window["outer_radius_m"] == pytest.approx(0.65)
    sag = 3.5 - math.sqrt(3.5**2 - 0.65**2)
    assert window["outer_apex_z_m"] == pytest.approx(focal["plane_z_m"] - 0.02 - sag)
    assert window["refractive_index"]["wavelength_min_nm"] == 300.0
    assert window["refractive_index"]["incidence_deg"] == [0.0]
    assert window["internal_transmittance"]["values"][0] == [0.0]


def test_traced_flat_window_sits_at_its_flange_offset():
    document = build(segmented(traced_window("flat")))
    window = document["optics"]["camera_window"]
    focal = document["optics"]["focal_surface"]
    assert window["shape"] == "flat"
    assert "radius_of_curvature_m" not in window
    assert window["outer_apex_z_m"] == pytest.approx(focal["plane_z_m"] - 0.02)


def test_traced_window_of_a_dual_mirror_faces_the_primary():
    document = build(dual(traced_window("sphere", radius_of_curvature=m(3.0))))
    window = document["optics"]["camera_window"]
    assert window["axis_direction"] == "negative_z"
    assert window["id"] == 3  # the first id after the focal surface (2)
    assert window["outer_apex_z_m"] != 0.0


def test_traced_window_ids_do_not_collide_with_obscurers():
    document = build(segmented(traced_window("sphere")))
    ids = [document["optics"]["camera_window"]["id"]]
    ids += [o["id"] for o in document["optics"]["obscurers"]]
    assert len(ids) == len(set(ids))


def test_traced_geometry_with_filter_selected_is_rejected():
    changes = traced_window("sphere") | {
        "telescope.camera.entrance.window.type": {"selected": "filter"}
    }
    with pytest.raises(ModelError, match="must not be given"):
        build(segmented(changes))


def test_filter_table_with_traced_window_is_rejected():
    changes = traced_window("sphere") | filter_window()
    changes["telescope.camera.entrance.window.type"] = {"selected": "traced"}
    with pytest.raises(ModelError, match="window.filter.transmission must not be given"):
        build(segmented(changes))


def test_window_without_selector_is_rejected():
    changes = traced_window("sphere") | {"telescope.camera.entrance.window.type": None}
    with pytest.raises(ModelError, match="telescope.camera.entrance.window.type"):
        build(segmented(changes))


@pytest.mark.parametrize(
    ("changes", "message"),
    [
        (traced_window("flat", radius_of_curvature=m(3.5)), "needs exactly"),
        (traced_window("sphere", radius_of_curvature=None), "needs exactly"),
        (traced_window("sphere", aperture_diameter=m(1.4)), "aperture diameter exceeds"),
        (traced_window("sphere", outer_diameter=m(8.0)), "exceeds the radius of curvature"),
        (traced_window("triangle"), "is not 'flat' or 'sphere'"),
    ],
)
def test_invalid_traced_geometry_is_rejected(changes, message):
    with pytest.raises(ModelError, match=message):
        build(segmented(changes))


def _single_row(column: str, value: float) -> Asset:
    text = (
        "# %ECSV 1.0\n# ---\n# datatype:\n"
        "# - {name: wavelength, unit: nm, datatype: float64}\n"
        f"# - {{name: {column}, datatype: float64}}\n# schema: astropy-2.0\n"
        f"wavelength {column}\n589.3 {value}\n"
    )
    return Asset(text, f"{column}-1.0.0.ecsv")


def test_single_row_refractive_index_is_constant():
    changes = traced_window("sphere")
    changes["telescope.camera.entrance.window.traced.refractive_index"] = _single_row(
        "refractive_index", 1.49
    )
    index = build(segmented(changes))["optics"]["camera_window"]["refractive_index"]
    assert len(index["values"]) >= 2
    assert all(row == [pytest.approx(1.49)] for row in index["values"])
    first = index["wavelength_min_nm"]
    last = first + index["wavelength_step_nm"] * (len(index["values"]) - 1)
    assert first <= 589.3 <= last


def test_single_row_internal_transmittance_is_rejected():
    changes = traced_window("sphere")
    changes["telescope.camera.entrance.window.traced.internal_transmittance"] = _single_row(
        "transmittance", 0.95
    )
    with pytest.raises(ModelError, match="two wavelengths"):
        build(segmented(changes))


def test_window_rim_opacity_is_compiled_when_given():
    assert "opaque_rim" not in build(segmented(traced_window("sphere")))["optics"]["camera_window"]
    for value in (True, False):
        window = build(segmented(traced_window("sphere", opaque_rim=value)))["optics"]
        assert window["camera_window"]["opaque_rim"] is value


@pytest.mark.parametrize("value", [0, 1, "false"])
def test_window_rim_opacity_must_be_boolean(value):
    with pytest.raises(ModelError, match="opaque_rim must be a boolean"):
        build(segmented(traced_window("sphere", opaque_rim=value)))


def test_flat_rim_window_is_transparent_and_moves_the_apex():
    plain = build(segmented(traced_window("sphere")))["optics"]["camera_window"]
    window = build(segmented(traced_window("sphere", flat_rim=True)))["optics"]["camera_window"]
    assert window["flat_rim"] is True
    assert window["opaque_rim"] is False
    # The sphere ends at the aperture, so the sag (and the apex) differ from the plain window.
    assert window["outer_apex_z_m"] != plain["outer_apex_z_m"]


def test_flat_rim_excludes_opaque_rim():
    changes = traced_window("sphere", flat_rim=True, opaque_rim=True)
    with pytest.raises(ModelError, match="flat_rim excludes opaque_rim"):
        build(segmented(changes))


def test_flat_rim_requires_a_sphere():
    with pytest.raises(ModelError, match="flat_rim requires shape 'sphere'"):
        build(segmented(traced_window("flat", flat_rim=True)))


def test_flat_rim_must_be_boolean():
    with pytest.raises(ModelError, match="flat_rim must be a boolean"):
        build(segmented(traced_window("sphere", flat_rim=1)))
