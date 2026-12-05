"""Export the binary-path and wave-surface GIFs."""
import argparse
from pathlib import Path
from ..visualization.animations import export_animations


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--polarization", choices=("+", "x", "both"), default="+")
    parser.add_argument("--output-dir", type=Path, default=Path("outputs"))
    parser.add_argument("--fps", type=float, default=20)
    args = parser.parse_args(argv)
    try:
        outputs = export_animations(args.polarization, args.output_dir, args.fps)
    except ValueError as error:
        parser.error(str(error))
    for filename in outputs:
        print(filename)
