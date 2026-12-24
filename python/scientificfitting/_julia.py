"""Start of Julia and the one way to call the core."""

import sys
import threading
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
    # Elsewhere Julia's garbage collector can wait forever for a thread that waits for Python.
    if threading.current_thread() is not threading.main_thread():
        raise RuntimeError("fits must run in the main thread; for fits in parallel use processes")
    value, error, messages = _bridge().call(name, *args)
    if messages:
        # The warning names the line of the user's code.
        frame, level = sys._getframe(), 1
        while frame.f_back and frame.f_globals["__name__"].startswith("scientificfitting."):
            frame, level = frame.f_back, level + 1
        for message in messages:
            warnings.warn(message, stacklevel=level)
    if error is not None:
        raise ValueError(error)
    return value
