"""A telescope's detections depend on its identity, independent of record order."""

from itertools import permutations

import numpy as np
from obdeect.ray_tracing.stream import trace_stream
from test_stream import SEED, beam, camera_photons, write_chunks


def test_telescope_order_preserves_detections(model, tmp_path, obdeect_stream):
    beams = {key: beam(257, (-0.01, 0.005), seed=key) for key in (1, 7, 23)}
    expected = {}
    for index, order in enumerate(permutations(beams)):
        source = tmp_path / f"input-{index}.pst"
        output = tmp_path / f"camera-{index}.pst"
        write_chunks(source, {key: beams[key] for key in order}, 37, obdeect_stream)
        trace_stream(model, source, output, seed=SEED, pointing=(0.0, 0.0))
        for key in order:
            columns = camera_photons(output, obdeect_stream, telescope_id=key)
            assert columns["x"].size > 0
            if index == 0:
                expected[key] = columns
                continue
            assert columns.keys() == expected[key].keys()
            for name, values in columns.items():
                np.testing.assert_array_equal(
                    values, expected[key][name], err_msg=f"{order=} {key=} {name=}"
                )
