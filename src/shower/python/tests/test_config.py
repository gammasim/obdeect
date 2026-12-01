import pytest
from obdeect.shower.config import _artifact, load


def test_rejects_unknown_schema_before_loading_dependencies(tmp_path):
    config = tmp_path / "run.json"
    config.write_text('{"version": 2}')
    with pytest.raises(ValueError, match="version"):
        load(config)


def test_rejects_absolute_artifact_path(tmp_path):
    artifact = tmp_path / "model.json"
    artifact.write_text("{}")
    with pytest.raises(ValueError, match="relative"):
        _artifact(tmp_path / "run.json", str(artifact), "model")
