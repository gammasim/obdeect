"""Compile optical models: the importers build documents, `OpticalModel` holds them.

The core model (`model.py`) does not depend on the importers; this module is the thin layer
above them. Everything here is re-exported from `obdeect.ray_tracing`.
"""

from __future__ import annotations

from pathlib import Path

from obdeect.ray_tracing.importers.bundle import compile_telescope_bundle
from obdeect.ray_tracing.model import OpticalModel

__all__ = ["optical_model_from_bundle"]


def optical_model_from_bundle(
    telescope_bundle: Path,
    site_bundle: Path | None = None,
    *,
    configuration_seed: int,
    zenith_deg: float | None = None,
    propagation_group_index: float | None = None,
) -> OpticalModel:
    """Compile an optical model from a resolved telescope bundle (`compile_telescope_bundle`)."""
    return OpticalModel(
        compile_telescope_bundle(
            telescope_bundle,
            site_bundle,
            configuration_seed=configuration_seed,
            zenith_deg=zenith_deg,
            propagation_group_index=propagation_group_index,
        )
    )
