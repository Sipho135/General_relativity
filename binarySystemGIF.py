"""Render the original prescribed binary paths with a headless Python writer."""
from pathlib import Path

import numpy as np
from matplotlib.animation import PillowWriter
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure


def binary_paths(samples=865):
    if not isinstance(samples, int) or samples < 2:
        raise ValueError("At least two path samples are required.")
    theta = np.geomspace(1, 12*np.pi, samples)
    radius = np.log(np.maximum(12*np.pi + 1 - theta, 1))
    path = np.column_stack((radius*np.cos(theta), radius*np.sin(theta)))
    return path, -path


def binary_system_gif(filename, fps=20, frame_stride=12, samples=865):
    if not np.isfinite(fps) or fps < 1 or fps > 100:
        raise ValueError("GIF frame rate must be between 1 and 100.")
    if not isinstance(frame_stride, int) or frame_stride < 1:
        raise ValueError("Frame stride must be a positive integer.")
    path, opposite = binary_paths(samples)
    filename = Path(filename)
    filename.parent.mkdir(parents=True, exist_ok=True)
    fig = Figure(figsize=(6, 5), dpi=80, facecolor="black")
    FigureCanvasAgg(fig)
    ax = fig.add_subplot()
    ax.set_facecolor("black")
    extent = 1.1 * np.max(np.abs(path))
    ax.set(xlim=(-extent, extent), ylim=(-extent, extent), aspect="equal")
    ax.axis("off")
    ax.set_title("Prescribed binary paths", color="white")
    trails = [ax.plot([], [], color=color, linewidth=1)[0] for color in ("magenta", "cyan")]
    bodies = [ax.plot([], [], "o", color=color, markersize=10)[0] for color in ("magenta", "cyan")]
    indices = list(range(0, samples, frame_stride))
    if indices[-1] != samples - 1:
        indices.append(samples - 1)
    writer = PillowWriter(fps=fps)
    with writer.saving(fig, str(filename), dpi=80):
        for index in indices:
            for trajectory, trail, body in zip((path, opposite), trails, bodies):
                trail.set_data(trajectory[:index+1, 0], trajectory[:index+1, 1])
                body.set_data([trajectory[index, 0]], [trajectory[index, 1]])
            writer.grab_frame(facecolor="black")
    fig.clear()
    return filename
