"""Physical constants (SI) and package data paths."""
from pathlib import Path
import numpy as np

H_PLANCK = 6.62607015e-34   # J s
C_LIGHT = 2.99792458e8      # m/s
K_BOLTZMANN = 1.380649e-23  # J/K

DATA_DIR = Path(__file__).parent / "data"


def positive(name, value, allow_zero=False):
    """Validate a scalar parameter at the public boundary; returns it as float."""
    try:
        v = float(value)
    except (TypeError, ValueError):
        raise ValueError(f"{name} must be a number, got {value!r}") from None
    if not np.isfinite(v) or v < 0 or (v == 0 and not allow_zero):
        raise ValueError(f"{name} must be {'>= 0' if allow_zero else '> 0'}, got {value!r}")
    return v


class Frozen:
    """Mixin: attributes are fixed once ``_freeze()`` has run. An ``LFASTETC`` precomputes its
    rates from the telescope, instrument and sky it was given, so changing one afterwards would
    silently give stale numbers; it raises instead."""

    def __setattr__(self, name, value):
        if self.__dict__.get("_frozen"):
            raise AttributeError(f"{type(self).__name__} is immutable after construction: cannot set "
                                 f"{name!r}; build a new {type(self).__name__} instead")
        object.__setattr__(self, name, value)

    def _freeze(self):
        object.__setattr__(self, "_frozen", True)


THROUGHPUT_DIR = DATA_DIR / "throughput"
SKY_DIR = DATA_DIR / "sky"
CONFIG_DIR = DATA_DIR / "config"
