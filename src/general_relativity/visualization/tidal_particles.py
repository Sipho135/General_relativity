"""Physical data exports and magnified tidal-particle animation."""
import json
from pathlib import Path
import numpy as np
from ..solvers.tidal_response import linear_displacement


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
