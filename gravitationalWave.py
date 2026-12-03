"""Illustrate linear gravitational-wave polarizations in the transverse plane."""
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


def animate(polarization, duration=100.0, dt=0.01, fps=100,
            angular_frequency=2.0, amplitude=0.5):
    """Animate one mode; simulation time and display rate are separate."""
    equilibrium = initial_positions()
    deform_positions(equilibrium, 0, polarization)
    if not all(math.isfinite(value) for value in
               (duration, dt, fps, angular_frequency, amplitude)):
        raise ValueError("Animation parameters must be finite.")
    if duration <= 0 or dt <= 0 or fps <= 0:
        raise ValueError("Duration, time step and frame rate must be positive.")
    from vpython import canvas, color, rate, sphere, vector

    scene = canvas(title=f"Gravitational wave: {polarization} polarization")
    scene.range = 1.8
    scene.autoscale = False
    particles = [sphere(radius=0.1, color=color.orange, pos=vector(*position))
                 for position in equilibrium]
    for step in range(math.ceil(duration / dt)):
        rate(fps)
        strain = wave_strain(step * dt, angular_frequency, amplitude)
        positions = deform_positions(equilibrium, strain, polarization)
        for particle, position in zip(particles, positions):
            particle.pos = vector(*position)


def main():
    choice = input("Choose polarization (+ or x): ").strip().lower()
    while choice not in ("+", "x"):
        choice = input("Please enter + or x: ").strip().lower()
    animate(choice)


if __name__ == "__main__":
    main()
