"""Fixtures shared by the optical-model tests: the segmented model and the stream module."""

import pytest
from obdeect.ray_tracing.compile import optical_model_from_bundle  # noqa: F401  (re-export check)
from telescopes import compile_telescope, segmented


@pytest.fixture
def obdeect_stream():
    return pytest.importorskip("obdeect.stream")


@pytest.fixture(scope="module")
def model():
    return compile_telescope(segmented())
