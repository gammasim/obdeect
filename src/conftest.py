"""Classify dedicated test modules by the same filename conventions as CTest."""

MARKERS = {
    "test_properties": "property",
    "test_statistics": "statistical",
    "test_integration": "integration",
}


def pytest_collection_modifyitems(items):
    for item in items:
        for prefix, marker in MARKERS.items():
            if item.path.stem == prefix or item.path.stem.startswith(prefix + "_"):
                item.add_marker(marker)
                break
