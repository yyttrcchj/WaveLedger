"""Prompt-driven Multiwfn execution API."""

__version__ = '0.2.1.dev1'

def __getattr__(name):
    # Parsing and evidence checks do not require a POSIX pseudo-terminal.
    if name in __all__:
        from importlib import import_module
        return getattr(import_module(".runner", __name__), name)
    raise AttributeError(name)

__all__ = [
    "SUPPORTED_ANALYSES",
    "build_version",
    "execute",
    "fingerprint",
    "resolve_binary",
    "sha256_file",
]
