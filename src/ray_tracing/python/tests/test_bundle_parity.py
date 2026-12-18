"""Parity of bundle-compiled optical models with the reference optical models.

Runs when OBDEECT_BUNDLE_ROOT (resolved bundles: <root>/<version>/<instrument>/) and
OBDEECT_LEGACY_REFERENCE (legacy outputs: <root>/<version>/<telescope>/optical_model.json) are set.
Compiled with configuration_seed=1, zenith_deg=20.0 and propagation_group_index=1.0003, the
numbers must agree within relative 1e-9 (absolute 1e-12); all other values must be identical.
`sha256`, `provenance` and `notes` are not compared.
"""

import json
import math
import os
from pathlib import Path

import pytest
from obdeect.ray_tracing.importers.bundle import compile_telescope_bundle

BUNDLE_ROOT = os.environ.get("OBDEECT_BUNDLE_ROOT")
LEGACY_REFERENCE = os.environ.get("OBDEECT_LEGACY_REFERENCE")
PARITY_SKIP = pytest.mark.skipif(
    not (BUNDLE_ROOT and LEGACY_REFERENCE),
    reason="set OBDEECT_BUNDLE_ROOT and OBDEECT_LEGACY_REFERENCE to run the parity tests",
)

VERSIONS = ["7.0.0", "8.0.0"]
TELESCOPES = ["LSTN-01", "LSTN-design", "MSTN-01", "LSTS-01", "MSTS-01", "SSTS-01", "SCTS-01"]
ZENITH_DEG = 20.0
PROPAGATION_GROUP_INDEX = 1.0003
IGNORED = ("sha256", "provenance", "notes")
REL, ABS = 1e-9, 1e-12


def site_of(telescope):
    return "OBS-North" if "N-" in telescope else "OBS-South"


def differences(canonical, legacy, path="optics"):
    """Differences between two JSON values (numbers within tolerance, all else identical)."""
    if isinstance(canonical, dict) and isinstance(legacy, dict):
        found = []
        if set(canonical) != set(legacy):
            found.append(f"{path}: keys {sorted(set(canonical) ^ set(legacy))}")
        for key in sorted(set(canonical) & set(legacy)):
            found += differences(canonical[key], legacy[key], f"{path}.{key}")
        return found
    if isinstance(canonical, list) and isinstance(legacy, list):
        if len(canonical) != len(legacy):
            return [f"{path}: length {len(canonical)} vs {len(legacy)}"]
        found = []
        for index, (a, b) in enumerate(zip(canonical, legacy, strict=True)):
            found += differences(a, b, f"{path}[{index}]")
        return found
    numeric = (int, float) and not isinstance(canonical, bool) and not isinstance(legacy, bool)
    if numeric and isinstance(canonical, (int, float)) and isinstance(legacy, (int, float)):
        if not math.isclose(canonical, legacy, rel_tol=REL, abs_tol=ABS):
            return [f"{path}: {canonical!r} vs {legacy!r}"]
        return []
    return [] if canonical == legacy else [f"{path}: {canonical!r} vs {legacy!r}"]


def cases():
    for version in VERSIONS:
        for telescope in TELESCOPES:
            yield pytest.param(version, telescope, id=f"{version}-{telescope}")


@PARITY_SKIP
@pytest.mark.parametrize(("version", "telescope"), list(cases()))
def test_bundle_compilation_matches_the_legacy_optical_model(version, telescope):
    bundles = Path(BUNDLE_ROOT) / version
    legacy = json.loads(
        (Path(LEGACY_REFERENCE) / version / telescope / "optical_model.json").read_text()
    )
    document = compile_telescope_bundle(
        bundles / telescope,
        bundles / site_of(telescope),
        configuration_seed=1,
        zenith_deg=ZENITH_DEG,
        propagation_group_index=PROPAGATION_GROUP_INDEX,
    )
    found = []
    for key in sorted(set(document) | set(legacy)):
        if key in IGNORED:
            continue
        if key not in document or key not in legacy:
            found.append(f"{key}: missing on one side")
            continue
        found += differences(document[key], legacy[key], key)
    assert found == [], "\n".join(found[:20])


# Traced camera window (LSTN development values, simulation-models 8.0.0 with the lst-window data).
# OBDEECT_WINDOW_BUNDLE_ROOT holds the bundles <root>/<instrument>/ (and OBS-North).
# OBDEECT_WINDOW_LEGACY_REFERENCE holds <root>/8.0.0/<telescope>/optical_model.json, written by
# the legacy obdeect importer with camera_window "sphere" (its model has no camera_filter, as the
# traced window masks it). Both are produced outside the repository.
WINDOW_BUNDLE_ROOT = os.environ.get("OBDEECT_WINDOW_BUNDLE_ROOT")
WINDOW_LEGACY_REFERENCE = os.environ.get("OBDEECT_WINDOW_LEGACY_REFERENCE")
WINDOW_TELESCOPES = ["LSTN-01", "LSTN-design"]


@pytest.mark.skipif(
    not (WINDOW_BUNDLE_ROOT and WINDOW_LEGACY_REFERENCE),
    reason="set OBDEECT_WINDOW_BUNDLE_ROOT and OBDEECT_WINDOW_LEGACY_REFERENCE",
)
@pytest.mark.parametrize("telescope", WINDOW_TELESCOPES)
def test_traced_window_compilation_matches_the_legacy_optical_model(telescope):
    bundles = Path(WINDOW_BUNDLE_ROOT)
    legacy = json.loads(
        (Path(WINDOW_LEGACY_REFERENCE) / "8.0.0" / telescope / "optical_model.json").read_text()
    )
    document = compile_telescope_bundle(
        bundles / telescope,
        bundles / site_of(telescope),
        configuration_seed=1,
        zenith_deg=ZENITH_DEG,
        propagation_group_index=PROPAGATION_GROUP_INDEX,
    )
    assert "camera_window" in document["optics"]
    found = []
    for key in sorted(set(document) | set(legacy)):
        if key in IGNORED:
            continue
        if key not in document or key not in legacy:
            found.append(f"{key}: missing on one side")
            continue
        found += differences(document[key], legacy[key], key)
    assert found == [], "\n".join(found[:20])
