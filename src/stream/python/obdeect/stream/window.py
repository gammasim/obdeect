"""Shared selection rules for the camera-window branches in model bundles."""

from obdeect.stream.model_bundle import BundleError, ModelBundle

WINDOW_PREFIX = "telescope.camera.entrance.window."
WINDOW_TYPE = f"{WINDOW_PREFIX}type"
OBSOLETE_FILTER = "telescope.camera.entrance.filter"


def select_window_branch(bundle: ModelBundle) -> str | None:
    """Return ``filter``, ``traced`` or ``None`` after validating the window selection."""
    if bundle.has(OBSOLETE_FILTER):
        raise BundleError(f"obsolete {OBSOLETE_FILTER}, use {WINDOW_PREFIX}filter.transmission")
    if not bundle.paths(WINDOW_PREFIX):
        return None
    selected_node = bundle.value(WINDOW_TYPE)
    selected = selected_node.get("selected") if isinstance(selected_node, dict) else None
    if selected not in ("filter", "traced"):
        raise BundleError(f"{WINDOW_TYPE}: selected {selected!r} is not one of filter, traced")
    other = "filter" if selected == "traced" else "traced"
    leftover = bundle.paths(f"{WINDOW_PREFIX}{other}.")
    if leftover:
        raise BundleError(
            f"{WINDOW_TYPE} selects {selected!r}; {', '.join(leftover)} must not be given"
        )
    return selected
