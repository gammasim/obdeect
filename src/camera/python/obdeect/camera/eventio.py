"""Reader of the EventIO instrument files written by ``obdeect camera run --eventio``.

The reader is the native one (``obdeect/camera/eventio_input.hpp``); it has no dependency on
pyeventio. :func:`read` returns the objects of the file as nested dictionaries:

- ``run``: run header (2000) or None: ``run``, ``time``, ``run_type``, ``tracking_mode``,
  ``reverse_flag``, ``direction_azimuth`` and ``direction_altitude`` (rad), ``fov_offset``,
  ``convergence_depth``, ``convergence_reference``, ``telescope_ids`` (array),
  ``telescope_positions`` (n x 3, m), ``min_telescope_trigger_count``, ``duration``, ``target``,
  ``observer``.
- ``telescopes``: telescope id -> description blocks, each None when absent:

  - ``camera``: camera settings (2002 v4 or v5): ``n_pixels``, ``focal_length`` and
    ``effective_focal_length`` (m, 0 in v4), ``pixel_x``, ``pixel_y`` (m, rotated by
    ``-camera_rotation`` for a rotated camera), ``pixel_size`` (m), ``pixel_area`` (m^2),
    ``pixel_shape`` (codes: 0 circle, 2 square, 3 hexagon), ``n_mirrors``,
    ``mirror_area``, ``camera_rotation`` (cam_rot, rad).
  - ``organisation`` (2003): ``n_sectors``, ``sectors`` (per pixel: sector ids), ``sector_type``,
    ``sector_threshold``, ``sector_pixel_threshold`` (per sector); ``pixel_settings`` (2004 v1 or
    v3; v3 adds ``threshold_dac``, ``adc_start``, ``adc_count`` per drawer, ``ref_shape`` (shapes x
    samples, float), ``ref_step``, ``sum_offset``); ``disabled_pixels``, ``software_settings``,
    ``drive_settings``, ``pointing_correction``: the fields of objects 2005 to 2008 (names as in
    the native reader, ``eventio_input.hpp``); ``monitoring`` (camera monitoring 2022 v0, the
    pedestal and noise part: ``n_ped_slices``, ``pedestal`` and ``noise`` as gains x pixels) and
    ``laser_calibration`` (2023 v3: ``calib``, ``tm_calib``, ``flat_fielding`` as gains x pixels,
    ``max_int_frac``, ``max_pixtm_frac`` per gain, ``lascal_id``).

- ``events``: one dictionary per array event (2010): ``event_id``, ``central`` (central event 2009:
  ``trigger_pattern``, ``data_pattern``, ``triggered_telescopes``, ``trigger_times`` (ns),
  ``telescopes_with_data``, ``teltrg_type_mask``, ``azimuth``, ``altitude`` (rad),
  ``wavefront_speed`` (cm/ns), ``teltrg_time_by_type`` (per triggered telescope: type bit -> ns,
  filled when more than one of bits 0-3 fired)), ``telescopes`` (telescope id -> ``header`` (2011
  v4: ``local_count``, ``global_count``, ``trigger_source``, ``trigger_sectors``,
  ``trigger_sector_times`` (ns), ``physical_addresses``, ``readout_time`` (ns),
  ``relative_trigger_time`` (ns), ``start_readout``),
  ``adc_sums`` (2012: ``sums`` with shape (gains, pixels)) and ``adc_samples`` (2013: ``samples``
  with shape (gains, pixels, samples), uint16)), and ``tracking`` (telescope id -> ``azimuth``,
  ``altitude``, raw, rad), and ``mc`` (MC truth of the event with the same id, or None):
  ``photoelectrons`` (telescope id -> photo-electron list 1208: ``npe``, ``n_pixels``, ``flags``,
  ``pixel_ids`` and ``pixel_pe_count`` (listed pixels), ``pe_count`` (per pixel, dense),
  ``pe_pixel`` and ``pe_time`` (ns, one per photo-electron), ``pe_amplitude`` (or None),
  ``photon_count`` (dense or None)) and ``pe_sum`` (2026: ``num_pe``, ``num_pixels``,
  ``pixel_ids``, ``pixel_pe`` per telescope index, and ``photons`` arrays).
- ``calibration_events``: calibration events (2028) in file order, each with the keys of an event
  above (``event_id``, ``central``, ``telescopes`` with ``header``, ``adc_sums`` and
  ``adc_samples``, ``tracking``, ``mc`` None) and ``calibration_type`` (0 dark with the lid closed,
  1 pedestal with the lid open, 2 LED in the lid, 2 + n flat-field laser or LED source n) and
  ``calibration_name`` (``dark``, ``pedestal``, ``led``, ``flatfield_laser_<n>``). They are not in
  ``events``.
- ``mc_without_event``: MC truth whose event id has no array event (event id -> ``mc`` as above).
- ``skipped``: object type -> number of objects of a type that is not read (for example the MC
  objects 2001, 2020 and 2021 of the hessio layout, 2014, or the photo-electron lists of
  calibration events, 2034).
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
