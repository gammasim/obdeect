"""The package and its native extension import."""

import obdeect.camera as obdeect_camera
from obdeect.camera import _core


def test_version():
    assert isinstance(obdeect_camera.__version__, str)
    assert len(_core.core_version()) == 3
