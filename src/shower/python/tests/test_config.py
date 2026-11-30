import pytest
from obdeect.shower.config import load


def test_rejects_unknown_schema_before_loading_dependencies(tmp_path):
    config = tmp_path / "run.json"
    config.write_text('{"version": 2}')
    with pytest.raises(ValueError, match="version"):
        load(config)
