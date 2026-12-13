"""The EventIO file written by obdeect camera is readable by ctapipe (SimTelEventSource).

Uses the two-telescope fixture data of test_eventio_output.py. ctapipe is an external
reader that is not a dependency of any package. The test is not collected unless
OBDEECT_REQUIRE_CTAPIPE=1 (see conftest.py); CI installs ctapipe and sets it in a separate step.
Locally: pip install 'ctapipe[eventio]' && OBDEECT_REQUIRE_CTAPIPE=1 pytest <this file>.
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
    """A triggered array event of two telescopes, then an untriggered one, with the MC run
    header and MC truth that ctapipe's simulation reader requires (the CLI writes both for a
    simulated stream)."""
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
    dark = [
        {"telescope": t, "triggered": False, "trigger_bits": 0, "time_origin": 0.0, "delay": 0.0}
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
        writer.write_event(2, config, dark, [], mc)
    finally:
        writer.close()
    return path


def test_ctapipe_reads_the_event(written_for_ctapipe, model):
    from ctapipe.io import SimTelEventSource

    with SimTelEventSource(input_url=written_for_ctapipe) as source:
        assert sorted(source.subarray.tel) == [1, 2]
        for tel_id in (1, 2):
            assert source.subarray.tel[tel_id].camera.geometry.n_pixels == N_PIXELS
        events = list(source)

    # The file holds a second, untriggered event (2). ctapipe yields array events only when a
    # telescope triggered, so exactly event 1 is expected; any other id or count is a failure.
    assert [e.index.event_id for e in events] == [1]
    event = events[0]
    assert sorted(event.tel) == [1, 2]

    # One photoelectron gives `amplitude` counts at the peak; summed over the samples it gives
    # amplitude x pulse area x sampling rate counts, which the laser calibration converts to 1 pe.
    gain = model["camera"]["signal_chain"]["gain_channels"][0]
    counts_per_pe = gain["amplitude"] * np.trapezoid(
        gain["pulse_shape"]["y"], gain["pulse_shape"]["x"]
    )
    for tel_id in (1, 2):
        tel = event.tel[tel_id]
        # R0: the ADC samples of both gains as written.
        np.testing.assert_array_equal(tel.r0.waveform, _samples(tel_id))
        # R1: pedestal subtracted and in photoelectrons (gain-selected: one channel).
        waveform = tel.r1.waveform
        assert waveform.shape == (1, N_PIXELS, N_SAMPLES)
        np.testing.assert_allclose(waveform[0, 1:], 0.0, atol=1e-5)
        np.testing.assert_allclose(waveform[0, 0, :5], 0.0, atol=1e-5)
        np.testing.assert_allclose(waveform[0, 0, 5:10], (80 + tel_id) / counts_per_pe, rtol=1e-4)
