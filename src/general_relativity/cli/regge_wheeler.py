"""Evolve linear axial Schwarzschild perturbations."""
import argparse
import json
from pathlib import Path
from ..solvers.regge_wheeler import solve_regge_wheeler, free_wave_convergence
from ..visualization.regge_wheeler import export_result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    defaults = dict(mass=1.0, xmin=-100.0, xmax=200.0, dx=0.2, duration=200.0,
                    observer=50.0, center=30.0, width=3.0, amplitude=0.01)
    for name, default in defaults.items():
        parser.add_argument(f"--{name}", type=float, default=default)
    parser.add_argument("--dt", type=float, default=None)
    parser.add_argument("--ell", type=int, default=2)
    parser.add_argument("--direction", choices=("ingoing", "outgoing", "stationary"), default="ingoing")
    parser.add_argument("--output-dir", type=Path, default=Path("outputs/regge_wheeler"))
    parser.add_argument("--convergence", action="store_true", help="Also run the exact free-wave benchmark")
    args = vars(parser.parse_args(argv))
    output_dir = args.pop("output_dir")
    convergence = args.pop("convergence")
    try:
        result = solve_regge_wheeler(**args)
    except (ValueError, FloatingPointError, RuntimeError) as error:
        parser.error(str(error))
    export_result(result, output_dir, args)
    if convergence:
        report = free_wave_convergence()
        (output_dir/"convergence.json").write_text(json.dumps(report, indent=2)+"\n")
        print("Free-wave observed orders:", report["observed_order"])
    print(f"Saved {len(result.times)-1} steps, dx={result.dx:g}, dt={result.dt:g} to {output_dir}")
