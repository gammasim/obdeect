"""Type stubs for the native shower core (``obdeect.shower._shower``).

Keep in sync with ``src/shower/cpp/bindings/``.
"""

def write_run(config: dict, path: str) -> None:
    """Write a simulated shower run to a photon-stream file ('-' = stdout)."""
