"""Quadrupole circular inspiral driving a distant ring of free test particles.

G=c=1. Positions are local proper-detector separations, not moving TT gauge
coordinates. Geodesic deviation is consistently truncated to first order in h.
"""
import argparse
from dataclasses import dataclass
import json
import math
from pathlib import Path

import numpy as np


@dataclass
class Inspiral:
    time: np.ndarray
    separation: np.ndarray
    phase: np.ndarray
    frequency: np.ndarray
    strain: np.ndarray
    strain_rate: np.ndarray
    strain_acceleration: np.ndarray
    parameters: dict


def quadrupole_inspiral(*, m1=0.5, m2=0.5, start=12.0, stop=10.0,
                       distance=10000.0, inclination=0.0, phase0=0.0,
                       samples_per_cycle=256):
    """Leading Newtonian energy balance; deliberately stop before merger.

    start/stop/distance are lengths, masses are geometric lengths, and
    inclination is the angle to orbital angular momentum in radians.
    Time is retarded observer time relative to the first sample (no redshift).
    """
    if not all(np.isfinite(v) for v in (m1, m2, start, stop, distance, inclination, phase0)):
        raise ValueError("All source parameters must be finite.")
    if m1 <= 0 or m2 <= 0 or distance <= 0 or not start > stop:
        raise ValueError("Require positive masses/distance and start > stop.")
    mass = m1+m2
    if stop < 10*mass:
        raise ValueError("This weak-field toy model requires stop >= 10*(m1+m2).")
    if not 0 <= inclination <= np.pi:
        raise ValueError("Inclination must be in [0, pi].")
    if not isinstance(samples_per_cycle, int) or samples_per_cycle < 32:
        raise ValueError("Use at least 32 samples per shortest wave cycle.")
    f_start = np.sqrt(mass/start**3)/np.pi
    if distance*f_start < 10:
        raise ValueError("Place the ring at least 10 initial wavelengths from the binary.")
    reduced_mass = m1*m2/mass
    a = 64*reduced_mass*mass**2/5
    duration = (start**4-stop**4)/(4*a)
    f_stop = np.sqrt(mass/stop**3)/np.pi
    steps = max(2, math.ceil(duration*f_stop*samples_per_cycle))
    time = np.linspace(0, duration, steps+1)
    radius = (start**4-4*a*time)**0.25
    radius[-1] = stop
    phase = phase0 + 4*np.sqrt(mass)/(5*a)*(start**2.5-radius**2.5)
    omega = 2*np.sqrt(mass/radius**3)
    radius_rate = -a/radius**3
    omega_rate = -1.5*omega*radius_rate/radius
    amplitude = 4*reduced_mass*mass/(distance*radius)
    amplitude_rate = -amplitude*radius_rate/radius
    amplitude_acceleration = 5*amplitude*a*a/radius**8
    cosine, sine = np.cos(phase), np.sin(phase)
    c = np.cos(inclination)
    plus_factor = (1+c*c)/2
    strain = np.column_stack((plus_factor*amplitude*cosine, c*amplitude*sine))
    rate = np.column_stack((plus_factor*(amplitude_rate*cosine-amplitude*omega*sine),
                            c*(amplitude_rate*sine+amplitude*omega*cosine)))
    term1 = amplitude_acceleration-amplitude*omega**2
    term2 = 2*amplitude_rate*omega+amplitude*omega_rate
    acceleration = np.column_stack((plus_factor*(term1*cosine-term2*sine),
                                    c*(term1*sine+term2*cosine)))
    parameters = dict(m1=m1, m2=m2, start=start, stop=stop, distance=distance,
                      inclination=inclination, phase0=phase0,
                      samples_per_cycle=samples_per_cycle)
    return Inspiral(time, radius, phase, omega/(2*np.pi), strain, rate, acceleration, parameters)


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


def export_model(wave, equilibrium, displacement, output_dir, *, frames=180, fps=20):
    """Export unscaled data, plus an explicitly magnified animation."""
    from matplotlib.animation import PillowWriter
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    if not isinstance(frames, int) or frames < 8 or not np.isfinite(fps) or not 1 <= fps <= 100:
        raise ValueError("Use at least 8 frames and a GIF frame rate in [1,100].")
    if frames < 8*wave.time[-1]*np.max(wave.frequency):
        raise ValueError("Increase frames: require at least 8 frames per shortest physical cycle.")
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    analytical = linear_displacement(wave.strain, equilibrium)
    scale = max(float(np.max(np.linalg.norm(analytical, axis=-1))), np.finfo(float).tiny)
    error = float(np.max(np.linalg.norm(displacement-analytical, axis=-1))/scale)
    # Magnify displacement only; physical arrays and source dynamics stay intact.
    gain = 0.2/float(np.max(np.linalg.norm(wave.strain, axis=-1)))
    np.savetxt(output_dir/"waveform.csv", np.column_stack((wave.time, wave.frequency, wave.strain)),
               delimiter=",", header="retarded_time,gw_frequency,h_plus,h_cross", comments="")
    np.savez_compressed(output_dir/"particles.npz", time=wave.time, equilibrium=equilibrium,
                        displacement=displacement, analytical_displacement=analytical)
    manifest = dict(wave.parameters, units="G=c=1", frames=frames, fps=fps, display_gain=gain,
                    maximum_response_error_relative_to_peak_displacement=error,
                    physical_peak_strain=float(np.max(np.linalg.norm(wave.strain, axis=-1))),
                    initial_conditions="wave-consistent displacement and velocity",
                    model="Newtonian circular quadrupole inspiral + first-order geodesic deviation",
                    limitations="No merger, backreaction from test particles, redshift or near-source orbits")
    (output_dir/"run.json").write_text(json.dumps(manifest, indent=2)+"\n")
    fig = Figure(figsize=(8, 6), layout="constrained")
    FigureCanvasAgg(fig)
    source = fig.add_subplot(2, 2, 1)
    ring = fig.add_subplot(2, 2, 2)
    signal = fig.add_subplot(2, 1, 2)
    extent = wave.parameters["start"]
    source.set(xlim=(-extent, extent), ylim=(-extent, extent), aspect="equal",
               title="Leading-order inspiral (source time)")
    bodies = source.scatter([0, 0], [0, 0], s=80, c=["purple", "blue"])
    radius = np.max(np.linalg.norm(equilibrium, axis=1))
    ring.set(xlim=(-1.3*radius, 1.3*radius), ylim=(-1.3*radius, 1.3*radius), aspect="equal",
             title=f"Distant ring: displacement ×{gain:.2g}")
    ring.scatter(*equilibrium.T, facecolors="none", edgecolors="gray", s=35)
    particles = ring.scatter([], [], s=30, c="darkorange")
    signal.plot(wave.time, wave.strain[:, 0], label="h+ (physical)")
    signal.plot(wave.time, wave.strain[:, 1], label="hx (physical)", alpha=0.7)
    cursor = signal.axvline(0, color="black", linewidth=0.8)
    signal.set(xlabel="Retarded time (geometric units)", ylabel="Strain")
    signal.legend(loc="upper left")
    title = fig.suptitle("Inspiral stops at weak-field cutoff; no merger")
    writer = PillowWriter(fps=fps)
    m1, m2 = wave.parameters["m1"], wave.parameters["m2"]
    with writer.saving(fig, str(output_dir/"tidal_particles.gif"), dpi=75):
        for index in np.linspace(0, len(wave.time)-1, frames, dtype=int):
            orbit = wave.separation[index]*np.array([np.cos(wave.phase[index]/2),
                                                     np.sin(wave.phase[index]/2)])
            bodies.set_offsets(np.array([m2/(m1+m2)*orbit, -m1/(m1+m2)*orbit]))
            particles.set_offsets(equilibrium+gain*displacement[index])
            cursor.set_xdata([wave.time[index], wave.time[index]])
            title.set_text(f"t={wave.time[index]:.1f}, separation={wave.separation[index]:.2f}; no merger")
            writer.grab_frame()
    fig.savefig(output_dir/"diagnostics.png", dpi=100)
    fig.clear()
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name, default in dict(m1=0.5, m2=0.5, start=12.0, stop=10.0,
                              distance=10000.0, inclination=0.0).items():
        parser.add_argument(f"--{name}", type=float, default=default)
    parser.add_argument("--frames", type=int, default=180)
    parser.add_argument("--fps", type=float, default=20)
    parser.add_argument("--samples-per-cycle", type=int, default=256)
    parser.add_argument("--phase0", type=float, default=0)
    parser.add_argument("--output-dir", type=Path, default=Path("outputs/tidal_particles"))
    arguments = vars(parser.parse_args())
    output = arguments.pop("output_dir")
    frames, fps = arguments.pop("frames"), arguments.pop("fps")
    try:
        wave = quadrupole_inspiral(**arguments)
        equilibrium = ring_positions()
        displacement = integrate_response(wave, equilibrium)
        report = export_model(wave, equilibrium, displacement, output, frames=frames, fps=fps)
    except ValueError as error:
        parser.error(str(error))
    print(f"Saved {output}; peak physical strain={report['physical_peak_strain']:.3g}")
    print("Response error / peak displacement:", report["maximum_response_error_relative_to_peak_displacement"])


if __name__ == "__main__":
    main()
