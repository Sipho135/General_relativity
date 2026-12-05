"""First-order local geodesic-deviation response of free test particles."""
import numpy as np


def strain_tensor(polarizations):
    h = np.asarray(polarizations, dtype=float)
    if h.ndim < 1 or h.shape[-1] != 2 or not np.isfinite(h).all():
        raise ValueError("Supply finite plus/cross pairs.")
    tensor = np.empty(h.shape[:-1]+(2, 2))
    tensor[..., 0, 0], tensor[..., 1, 1] = h[..., 0], -h[..., 0]
    tensor[..., 0, 1] = tensor[..., 1, 0] = h[..., 1]
    return tensor


def ring_positions(particles=16, radius=1.0):
    if not isinstance(particles, int) or particles < 4 or not np.isfinite(radius) or radius <= 0:
        raise ValueError("Use at least four particles and a positive finite radius.")
    angles = np.linspace(0, 2*np.pi, particles, endpoint=False)
    return radius*np.column_stack((np.cos(angles), np.sin(angles)))


def linear_displacement(polarizations, equilibrium):
    return 0.5*np.einsum("...ij,nj->...ni", strain_tensor(polarizations), equilibrium)


def integrate_response(wave, equilibrium):
    """Velocity-Verlet integration of delta_x'' = h_TT'' x0 / 2.

    Wave-consistent initial delta_x=h(0)x0/2 and velocity=h'(0)x0/2
    correspond to a ring already immersed in the incoming wave. An initially
    stationary ring would require different integration constants.
    Using x0 on the RHS consistently discards second-order h*delta_x terms.
    """
    positions = np.asarray(equilibrium, dtype=float)
    if positions.ndim != 2 or positions.shape[1] != 2 or not np.isfinite(positions).all():
        raise ValueError("Equilibrium positions must be a finite (particles,2) array.")
    if 2*np.max(np.linalg.norm(positions, axis=1))*np.max(wave.frequency) > 0.05:
        raise ValueError("The ring diameter must be <= 5% of the shortest wavelength.")
    acceleration = linear_displacement(wave.strain_acceleration, positions)
    displacement = np.empty((len(wave.time),)+positions.shape)
    displacement[0] = linear_displacement(wave.strain[0], positions)
    velocity = linear_displacement(wave.strain_rate[0], positions)
    for index, dt in enumerate(np.diff(wave.time)):
        displacement[index+1] = displacement[index]+dt*velocity+0.5*dt*dt*acceleration[index]
        velocity = velocity+0.5*dt*(acceleration[index]+acceleration[index+1])
    return displacement
