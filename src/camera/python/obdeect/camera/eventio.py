"""Reader of the EventIO instrument files written by ``obdeect camera run --eventio``.

The reader is the native one (``obdeect/camera/eventio_input.hpp``); it has no dependency on
pyeventio. :func:`read` returns the objects of the file as nested dictionaries:

- ``run``: run header (2000) or None: ``run``, ``time``, ``run_type``, ``tracking_mode``,
  ``reverse_flag``, ``direction_azimuth`` and ``direction_altitude`` (rad), ``fov_offset``,
  ``convergence_depth``, ``convergence_reference``, ``telescope_ids`` (array),
  ``telescope_positions`` (n x 3, m), ``min_telescope_trigger_count``, ``duration``, ``target``,
  ``observer``.
- ``telescopes``: telescope id -> description blocks, each None when absent:

  - ``camera``: camera settings (2002): ``n_pixels``, ``focal_length`` (m), ``pixel_x``,
    ``pixel_y``, ``pixel_size`` (m), ``pixel_area`` (m^2), ``pixel_shape`` (0 circle, 1 hexagon,
    2 square), ``n_mirrors``, ``mirror_area``, ``camera_rotation``.
  - ``organisation``, ``pixel_settings``, ``disabled_pixels``, ``software_settings``,
    ``drive_settings``, ``pointing_correction``: the fields of objects 2003 to 2008 (names as in
    the native reader, ``eventio_input.hpp``).

- ``events``: one dictionary per array event (2010): ``event_id``, ``central`` (central event 2009:
  ``trigger_pattern``, ``data_pattern``, ``triggered_telescopes``, ``trigger_times`` (ns),
  ``telescopes_with_data``, ``teltrg_type_mask``, ``azimuth``, ``altitude`` (rad),
  ``wavefront_speed`` (cm/ns)), ``telescopes`` (telescope id -> ``header`` (2011: ``local_count``,
  ``global_count``, ``readout_time`` (ns), ``relative_trigger_time`` (ns), ``start_readout``, ...),
  ``adc_sums`` (2012: ``sums`` with shape (gains, pixels)) and ``adc_samples`` (2013: ``samples``
  with shape (gains, pixels, samples), uint16)), and ``tracking`` (telescope id -> ``azimuth``,
  ``altitude``, raw, rad).
- ``skipped``: object type -> number of objects of a type that is not read (for example the MC
  objects 2001, 2020 and 2021 that sim_telarray writes, or 2014).
- ``unsupported``: (type, version) -> number of objects whose version or layout is not read; only
  filled with ``skip_unsupported=True``.

Objects of a known type with a version that is not read, or with a layout that is not decoded
(sector tables, per-drawer pixel settings, curved focal surfaces, zero-suppressed ADC data), are
rejected (RuntimeError) by default, and so are payloads that do not match their layout. The format
is described in ``docs/camera/eventio.md``.
"""

from __future__ import annotations

import os

from obdeect.camera import _core


def read(path: str | os.PathLike, *, skip_unsupported: bool = False) -> dict:
    """Read an EventIO instrument file; see the module docstring for the returned dictionary.

    With ``skip_unsupported`` the objects whose version or layout is not read are skipped and
    counted in ``unsupported`` instead of raising RuntimeError.
    """
    return _core.read_eventio(os.fspath(path), skip_unsupported)
