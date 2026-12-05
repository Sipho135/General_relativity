"""Drive a distant test-particle ring with a circular quadrupole inspiral."""
import argparse
from pathlib import Path
from ..models.inspiral import quadrupole_inspiral
from ..solvers.tidal_response import ring_positions, integrate_response
from ..visualization.tidal_particles import export_model


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for name, default in dict(m1=0.5, m2=0.5, start=12.0, stop=10.0,
                              distance=10000.0, inclination=0.0).items():
        parser.add_argument(f"--{name}", type=float, default=default)
    parser.add_argument("--frames", type=int, default=180)
    parser.add_argument("--fps", type=float, default=20)
    parser.add_argument("--samples-per-cycle", type=int, default=256)
    parser.add_argument("--phase0", type=float, default=0)
    parser.add_argument("--output-dir", type=Path, default=Path("outputs/tidal_particles"))
    arguments = vars(parser.parse_args(argv))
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
