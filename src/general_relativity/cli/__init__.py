"""Command-line entry point with lazy subcommand imports."""
import argparse
from importlib import import_module
import sys

COMMANDS = {
    "particle-ring": "particle_ring",
    "animations": "animations",
    "regge-wheeler": "regge_wheeler",
    "tidal-particles": "tidal_particles",
}


def main(argv=None):
    arguments = list(sys.argv[1:] if argv is None else argv)
    parser = argparse.ArgumentParser(prog="gr-toolkit", description="Gravitational-wave models, solvers and animations")
    parser.add_argument("command", choices=COMMANDS)
    if not arguments:
        parser.print_help()
        return
    selected = parser.parse_args(arguments[:1])
    module = import_module(f"{__name__}.{COMMANDS[selected.command]}")
    return module.main(arguments[1:])
