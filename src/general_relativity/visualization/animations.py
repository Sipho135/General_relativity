"""Export the prescribed binary and schematic wave-surface animations."""
from pathlib import Path
from .binary_orbit import binary_system_gif
from .wave_surface import deformation_gif


def export_animations(polarization="+", output_dir="outputs", fps=20):
    if polarization not in ("+", "x", "both"):
        raise ValueError("Polarization must be '+', 'x' or 'both'.")
    output_dir = Path(output_dir)
    outputs = [binary_system_gif(output_dir / "binary_orbit.gif", fps=fps)]
    modes = ("+", "x") if polarization == "both" else (polarization,)
    for mode in modes:
        name = "plus" if mode == "+" else "cross"
        outputs.append(deformation_gif(output_dir / f"wave_surface_{name}.gif",
                                       polarization=mode, fps=fps))
    return outputs
