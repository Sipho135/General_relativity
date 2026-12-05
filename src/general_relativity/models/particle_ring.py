"""Analytical first-order transverse displacement of test particles."""
import math


def initial_positions():
    """Eight distinct particles on a unit ring, in a fixed order."""
    a = 1 / math.sqrt(2)
    return ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0),
            (a, a, 0), (a, -a, 0), (-a, -a, 0), (-a, a, 0))


def wave_strain(time, angular_frequency=2.0, amplitude=0.5):
    """Dimensionless h(t), with frequency in radians per time unit."""
    return amplitude * math.sin(angular_frequency * time)


def deform_positions(positions, strain, polarization):
    """Apply delta x_i = h_ij x_j / 2 to equilibrium positions.

    Positive plus strain stretches x and contracts y. Cross rotates the
    stretch axes by 45 degrees. The longitudinal z coordinate is unchanged.
    """
    if polarization not in ("+", "x"):
        raise ValueError("Polarization must be '+' or 'x'.")
    half = strain / 2
    if polarization == "+":
        return tuple(((1 + half) * x, (1 - half) * y, z)
                     for x, y, z in positions)
    return tuple((x + half * y, y + half * x, z) for x, y, z in positions)
