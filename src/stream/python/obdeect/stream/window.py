"""Shared selection rules for the camera-window branches in model bundles."""

from obdeect.stream.model_bundle import BundleError, ModelBundle

WINDOW_PREFIX = "telescope.camera.window."
WINDOW_TYPE = f"{WINDOW_PREFIX}model"


def select_window_branch(bundle: ModelBundle) -> str | None:
    """Return ``filter``, ``traced`` or ``None`` after validating the window selection.

    Records of both representations may be given; the selection decides which one applies.
    """
    # The window's transmission and degradation are independent of its representation.
    if not any(bundle.paths(f"{WINDOW_PREFIX}{name}") for name in ("model", "filter.", "traced.")):
        return None
    selected_node = bundle.value(WINDOW_TYPE)
    selected = selected_node.get("selected") if isinstance(selected_node, dict) else None
    if selected not in ("filter", "traced"):
        raise BundleError(f"{WINDOW_TYPE}: selected {selected!r} is not one of filter, traced")
    return selected
