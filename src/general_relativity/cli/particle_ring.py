"""Open the interactive VPython particle ring."""
import argparse
from ..visualization.particle_ring import animate


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args(argv)
    choice = input("Choose polarization (+ or x): ").strip().lower()
    while choice not in ("+", "x"):
        choice = input("Please enter + or x: ").strip().lower()
    animate(choice)
