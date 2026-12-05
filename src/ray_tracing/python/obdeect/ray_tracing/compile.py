"""Compile optical models: the importers build documents, `OpticalModel` holds them.

The core model (`model.py`) does not depend on the importers; this module is the thin layer
above both. Everything here is re-exported from `obdeect.ray_tracing`.
"""

from __future__ import annotations

import warnings
from collections.abc import Callable, Mapping
from pathlib import Path
from typing import Any

from obdeect.ray_tracing.importers.simulation_models import compile_model, compile_telescope
from obdeect.ray_tracing.model import OpticalModel

__all__ = [
    "compile_model",
    "compile_telescope",
    "optical_model_from_records",
    "optical_model_from_simulation_models",
]


def optical_model_from_records(
    records: Mapping[str, dict[str, Any]],
    read_file: Callable[[str], str],
    *,
    configuration_seed: int,
    propagation_group_index: float | None = None,
    zenith_deg: float | None = None,
    provenance: dict[str, Any] | None = None,
    camera_window: str | None = None,
) -> OpticalModel:
    """Compile structured simulation-model parameter records into an optical model.

    The importer (`obdeect.ray_tracing.importers.simulation_models`) defines the parameter
    names. `propagation_group_index` is the group index of the air the light travels through
    inside the telescope; pass it explicitly. Without it the former value 1.0 (vacuum) is used
    with a DeprecationWarning, for callers written before the argument existed; a later release
    will require it.
    """
    if propagation_group_index is None:
        warnings.warn(
            "optical_model_from_records without propagation_group_index uses 1.0 (vacuum); "
            "pass the group index of the site air explicitly",
            DeprecationWarning,
            stacklevel=2,
        )
        propagation_group_index = 1.0
    document = compile_model(
        records,
        read_file,
        configuration_seed=configuration_seed,
        zenith_deg=zenith_deg,
        propagation_group_index=propagation_group_index,
        provenance=provenance,
        camera_window=camera_window,
    )
    return OpticalModel(document)


def optical_model_from_simulation_models(
    root: Path,
    model: str,
    version: str,
    *,
    configuration_seed: int,
    zenith_deg: float | None = None,
    propagation_group_index: float | None = None,
    camera_window: str | None = None,
) -> OpticalModel:
    """Compile an optical model from a simulation-models checkout (see `compile_telescope`)."""
    return OpticalModel(
        compile_telescope(
            root,
            model,
            version,
            configuration_seed=configuration_seed,
            zenith_deg=zenith_deg,
            propagation_group_index=propagation_group_index,
            camera_window=camera_window,
        )
    )
