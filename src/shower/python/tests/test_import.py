"""The package imports and exposes its version."""

import obdeect.shower as obdeect_shower


def test_version():
    assert isinstance(obdeect_shower.__version__, str)
