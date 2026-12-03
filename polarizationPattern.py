"""Angular patterns for the schematic scalar surface (not a metric)."""
import numpy as np


def polarization_pattern(x, y, polarization):
    x, y = np.broadcast_arrays(np.asarray(x, dtype=float), np.asarray(y, dtype=float))
    radius_squared = x*x + y*y
    if polarization == "+":
        numerator = x*x - y*y
    elif polarization == "x":
        numerator = 2*x*y
    else:
        raise ValueError("Polarization must be '+' or 'x'.")
    return np.divide(numerator, radius_squared, out=np.zeros_like(radius_squared),
                     where=radius_squared != 0)


def surface_values(x, y, phase, polarization):
    return np.sin(np.hypot(x, y) + phase) * polarization_pattern(x, y, polarization)
