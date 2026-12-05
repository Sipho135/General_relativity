"""Export a schematic scalar polarization surface as a GIF."""
from pathlib import Path

import numpy as np
from matplotlib.animation import PillowWriter
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

from ..models.polarization import polarization_pattern, surface_values


def deformation_gif(filename, polarization="+", fps=20, frames=24, grid_size=31):
    polarization_pattern(0, 0, polarization)
    if not np.isfinite(fps) or fps < 1 or fps > 100:
        raise ValueError("GIF frame rate must be between 1 and 100.")
    if not isinstance(frames, int) or frames < 2:
        raise ValueError("At least two frames are required.")
    if not isinstance(grid_size, int) or grid_size < 3:
        raise ValueError("Grid size must be an integer of at least three.")
    filename = Path(filename)
    filename.parent.mkdir(parents=True, exist_ok=True)
    axis = np.linspace(-15, 15, grid_size)
    x, y = np.meshgrid(axis, axis)
    fig = Figure(figsize=(6, 5), dpi=80, facecolor="black")
    FigureCanvasAgg(fig)
    ax = fig.add_subplot(projection="3d")
    ax.set_facecolor("black")
    ax.set(xlim=(-15, 15), ylim=(-15, 15), zlim=(-1, 1))
    ax.set_box_aspect((1, 1, 0.35))
    ax.view_init(elev=30, azim=60)
    ax.set_axis_off()
    ax.set_title(f"Schematic wave pattern: {polarization} polarization", color="white")
    surface = None
    writer = PillowWriter(fps=fps)
    with writer.saving(fig, str(filename), dpi=80):
        for phase in np.linspace(0, 2*np.pi, frames, endpoint=False):
            if surface is not None:
                surface.remove()
            values = surface_values(x, y, phase, polarization)
            surface = ax.plot_wireframe(x, y, values, color="white", linewidth=0.5)
            writer.grab_frame(facecolor="black")
    fig.clear()
    return filename
