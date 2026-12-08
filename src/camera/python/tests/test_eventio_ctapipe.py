"""The EventIO file written by obdeect camera is readable by ctapipe (SimTelEventSource).

Uses the two-telescope fixture data of test_eventio_output.py. ctapipe is an external
reader that is not a dependency of any package. The test is not collected unless
OBDEECT_REQUIRE_CTAPIPE=1 (see conftest.py); CI installs ctapipe and sets it in a separate step.
Locally: pip install ctapipe && OBDEECT_REQUIRE_CTAPIPE=1 pytest <this file>.
"""

import numpy as np
import pytest
from obdeect.camera import _core
from test_eventio_output import (
    FOCAL_LENGTH,
    MC_NPE,
    MC_PHOTONS,
    MC_PHOTONS_QE,
    MC_SHOWER,
    N_PIXELS,
    N_SAMPLES,
    START_BIN,
    TRIGGER_TIMES,
    _config,
    _samples,
)


@pytest.fixture
def written_for_ctapipe(tmp_path, model):
    """One triggered array event of two telescopes with the MC run header and MC truth that
    ctapipe's simulation reader requires (the CLI writes both for a simulated stream)."""
    config = _config()
    lit = [
        {
            "telescope": t,
            "triggered": True,
            "trigger_bits": 2,
            "trigger_time": TRIGGER_TIMES[t],
            "time_origin": 0.0,
            "delay": 0.0,
        }
        for t in (1, 2)
    ]
    readouts = [
        {
            "telescope": t,
            "local_count": 0,
            "start_bin": START_BIN[t],
            "readout_time": 5.0,
            "relative_trigger_time": TRIGGER_TIMES[t] - 5.0,
            "samples": _samples(t),
        }
        for t in (1, 2)
    ]
    mc = {
        "shower": MC_SHOWER,
        "telescopes": [1, 2],
        "npe": MC_NPE,
        "photons": MC_PHOTONS,
        "photons_atm_qe": MC_PHOTONS_QE,
    }
    path = tmp_path / "ctapipe_input.simtel"
    writer = _core.EventioWriter(str(path))
    try:
        writer.write_run(11, 1700000000, "test-target", "test-observer", config)
        writer.write_mc_run_header(1, 1.0, 1.0)
        for telescope in (1, 2):
            writer.write_telescope(model, telescope, FOCAL_LENGTH)
        writer.write_event(1, config, lit, readouts, mc)
    finally:
        writer.close()
    return path


def test_ctapipe_reads_the_event(written_for_ctapipe):
    from ctapipe.io import SimTelEventSource

    with SimTelEventSource(input_url=written_for_ctapipe) as source:
        assert sorted(source.subarray.tel) == [1, 2]
        for tel_id in (1, 2):
            assert source.subarray.tel[tel_id].camera.geometry.n_pixels == N_PIXELS
        events = list(source)

    assert len(events) == 1
    event = events[0]
    assert sorted(event.r1.tel) == [1, 2]
    for tel_id in (1, 2):
        waveform = event.r1.tel[tel_id].waveform
        assert waveform.shape[-2:] == (N_PIXELS, N_SAMPLES)
        # Pixel 0 holds the pulse written in the fixture (calibration-independent check).
        assert np.argmax(waveform[0].max(axis=-1)) == 0
