"""Start of Julia and the one way to call the core."""

import warnings
from functools import cache


@cache
def _bridge():
    import juliacall

    module = juliacall.newmodule("ScientificFittingPython")
    version = module.seval("using ScientificFitting; string(pkgversion(ScientificFitting))")
    if not version.startswith("0.5."):
        raise ImportError(f"scientificfitting 0.5 needs version 0.5 of the Julia package, but found {version}")
    bridge = module.seval("Base.get_extension(ScientificFitting, :ScientificFittingPythonCallExt)")
    if bridge is None:
        raise ImportError("the Julia side of scientificfitting did not load; see the messages above")
    return bridge


def call(name, *args):
    """Call a function of the bridge. Unusable input raises ValueError with the message of the core."""
    value, error, messages = _bridge().call(name, *args)
    for message in messages:
        warnings.warn(message, stacklevel=3)
    if error is not None:
        raise ValueError(error)
    return value
