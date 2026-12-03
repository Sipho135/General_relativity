"""Python replacement for the MATLAB GIF entry point."""
import argparse
from pathlib import Path

from binarySystemGIF import binary_system_gif
from deformationGIF import deformation_gif


def gravitational_effect_animation(polarization="+", output_dir="outputs", fps=20):
    if polarization not in ("+", "x", "both"):
        raise ValueError("Polarization must be '+', 'x' or 'both'.")
    output_dir = Path(output_dir)
    outputs = [binary_system_gif(output_dir / "Binary_system.gif", fps=fps)]
    modes = ("+", "x") if polarization == "both" else (polarization,)
    for mode in modes:
        name = "plus" if mode == "+" else "cross"
        outputs.append(deformation_gif(output_dir / f"Gravitational_effect_{name}.gif",
                                       polarization=mode, fps=fps))
    return outputs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--polarization", choices=("+", "x", "both"), default="+")
    parser.add_argument("--output-dir", type=Path, default=Path("outputs"))
    parser.add_argument("--fps", type=float, default=20)
    args = parser.parse_args()
    try:
        outputs = gravitational_effect_animation(args.polarization, args.output_dir, args.fps)
    except ValueError as error:
        parser.error(str(error))
    for filename in outputs:
        print(filename)


if __name__ == "__main__":
    main()
