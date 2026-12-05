"""Optional VPython visualization of a test-particle ring."""
import math

from ..models.particle_ring import deform_positions, initial_positions, wave_strain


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
