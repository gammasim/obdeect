"""The EventIO file written by obdeect camera is readable by ctapipe (SimTelEventSource).

Uses the two-telescope, two-event fixture file of test_eventio_output.py. ctapipe is an external
reader that is not a dependency of any package. The test is not collected unless
OBDEECT_REQUIRE_CTAPIPE=1 (see conftest.py); CI installs ctapipe and sets it in a separate step.
Locally: pip install ctapipe && OBDEECT_REQUIRE_CTAPIPE=1 pytest <this file>.
"""

import numpy as np
from test_eventio_output import N_PIXELS, N_SAMPLES, written  # noqa: F401


def test_ctapipe_reads_all_events(written):  # noqa: F811
    from ctapipe.io import SimTelEventSource

    with SimTelEventSource(input_url=written) as source:
        assert sorted(source.subarray.tel) == [1, 2]
        for tel_id in (1, 2):
            assert source.subarray.tel[tel_id].camera.geometry.n_pixels == N_PIXELS
        events = list(source)

    # Event 1 triggers both telescopes; event 2 has no triggered telescope.
    assert len(events) >= 1
    event = events[0]
    assert sorted(event.r1.tel) == [1, 2]
    for tel_id in (1, 2):
        waveform = event.r1.tel[tel_id].waveform
        assert waveform.shape[-2:] == (N_PIXELS, N_SAMPLES)
        # Pixel 0 holds the pulse written in the fixture (calibration-independent check).
        assert np.argmax(waveform[0].max(axis=-1)) == 0
