"""Fit curves to measured data and quote reliable uncertainties.

>>> import scientificfitting as sf
>>> def decay(t, A, tau):
...     return A * np.exp(-t / tau)
>>> result = sf.fit(decay, {"A": 5.0, "tau": 2.0}, sf.XYData(t, y, sigma_y=0.1))
>>> result.confint("tau")

The numerical core is the Julia package ScientificFitting.jl. Julia is installed and
started with the first fit, not with the import.
"""

from ._data import (CountData, CustomCost, EventData, HistogramData, Prior, WhiteningOperator, XYData,
                    exponential_whitening)
from ._fit import Bootstrap, Diagnosis, Result, fit

__version__ = "0.5.0.dev0"
__all__ = ["Bootstrap", "CountData", "CustomCost", "Diagnosis", "EventData", "HistogramData", "Prior",
           "Result", "WhiteningOperator", "XYData", "exponential_whitening", "fit"]
