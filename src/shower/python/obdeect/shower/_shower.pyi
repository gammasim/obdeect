"""Type stubs for the native shower core (``obdeect.shower._shower``).

Keep in sync with ``src/shower/cpp/bindings/``.
"""

def write_run(run: object, path: str) -> dict:
    """Write a simulated shower run to a photon-stream file; returns the summary."""
