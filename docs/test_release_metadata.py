"""Release files at the repository root must agree with each other.

All components are released together, so these checks belong to the repository, not to one
component. They only read files, so no obdeect package needs to be installed.
"""

import re
import tomllib
from pathlib import Path

CITATION = Path(__file__).resolve().parents[1] / "CITATION.cff"
CHANGELOG = Path(__file__).resolve().parents[1] / "CHANGELOG.md"


def test_component_release_metadata_matches_root():
    root = CHANGELOG.parent
    metadata = tomllib.loads((root / "pyproject.toml").read_text(encoding="utf-8"))
    project = metadata["project"]
    assert project["optional-dependencies"]["docs"]
    for path in (root / "src").glob("*/pyproject.toml"):
        component = tomllib.loads(path.read_text(encoding="utf-8"))
        assert "docs" not in component["project"].get("optional-dependencies", {}), path
        for field in ("authors", "license", "license-files", "requires-python", "urls"):
            assert component["project"][field] == project[field], (path, field)
        assert set(project["classifiers"]) <= set(component["project"]["classifiers"]), path
        assert set(metadata["build-system"]["requires"]) <= set(
            component["build-system"]["requires"]
        ), path
        for filename in project["license-files"]:
            assert (path.parent / filename).read_bytes() == (root / filename).read_bytes(), path


def test_propagation_declares_ray_tracing_dependency():
    pyproject = CHANGELOG.parent / "src/propagation/pyproject.toml"
    with pyproject.open("rb") as file:
        metadata = tomllib.load(file)
    dependencies = next(
        entry["result"]
        for entry in metadata["tool"]["dynamic-metadata"]
        if entry.get("field") == "dependencies"
    )
    assert "obdeect-ray-tracing=={project[version]}" in dependencies


def test_meta_package_depends_on_camera():
    pyproject = CHANGELOG.parent / "pyproject.toml"
    with pyproject.open("rb") as file:
        metadata = tomllib.load(file)
    dependencies = next(
        entry["result"]
        for entry in metadata["tool"]["dynamic-metadata"]
        if entry.get("field") == "dependencies"
    )
    assert "obdeect-camera=={project[version]}" in dependencies


def test_citation_version_matches_latest_changelog_release():
    latest = re.search(r"^## \[v?(\d+\.\d+\.\d+)\]", CHANGELOG.read_text(encoding="utf-8"), re.M)
    assert latest is not None, "CHANGELOG.md has no release heading"
    cited = re.search(r"^version:\s*(\S+)", CITATION.read_text(encoding="utf-8"), re.M)
    assert cited is not None, "CITATION.cff has no version"
    assert cited.group(1) == latest.group(1), (
        f"CITATION.cff version {cited.group(1)} must equal the latest CHANGELOG.md release "
        f"{latest.group(1)}"
    )


def test_citation_date_matches_latest_changelog_release():
    latest = re.search(
        r"^## \[v?(\d+\.\d+\.\d+)\](?: - (\d{4}-\d{2}-\d{2}))?",
        CHANGELOG.read_text(encoding="utf-8"),
        re.M,
    )
    assert latest is not None, "CHANGELOG.md has no release heading"
    assert latest.group(2) is not None, "CHANGELOG.md latest release has no date"
    released = re.search(r"^date-released:\s*(\S+)", CITATION.read_text(encoding="utf-8"), re.M)
    assert released is not None, "CITATION.cff has no date-released"
    assert released.group(1) == latest.group(2), (
        f"CITATION.cff date-released {released.group(1)} must equal the latest CHANGELOG.md "
        f"release date {latest.group(2)}"
    )
