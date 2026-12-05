# Project structure and migration

Scientific models, time evolution, rendering and command-line parsing now live
in separate packages under `src/general_relativity/`. Install the project
before importing it or running the tests. Dependencies and the executable
entry point are declared once in `pyproject.toml`; requirements files are
convenience installers. No `sys.path` modifications are needed.

## File migration

Paths below are relative to `src/general_relativity/` unless stated otherwise.

| Previous file | New location |
| --- | --- |
| `gravitationalWave.py` | `models/particle_ring.py`, `visualization/particle_ring.py`, `cli/particle_ring.py` |
| `gravtationalWave.py` | Removed misspelled compatibility script; use the particle-ring command |
| `Gravitational_effect_animation.py` | `visualization/animations.py`, `cli/animations.py` |
| `binarySystemGIF.py` | `visualization/binary_orbit.py` |
| `deformationGIF.py` | `visualization/wave_surface.py` |
| `polarizationPattern.py` | `models/polarization.py` |
| `regge_wheeler.py` | `solvers/regge_wheeler.py`, `visualization/regge_wheeler.py`, `cli/regge_wheeler.py` |
| `tidal_particles.py` | `models/inspiral.py`, `solvers/tidal_response.py`, `visualization/tidal_particles.py`, `cli/tidal_particles.py` |
| `requirements-vpython.txt` | Repository root: `requirements_vpython.txt` |
| `Gravitational_wave_NKLSIP004.pdf` | Repository root: `docs/thesis/gravitational_wave_mini_thesis.pdf` |
| `docs/tidal_model.md` | Repository root: `docs/models/tidal_particles.md` |
| `tests/test_gravitational_wave.py` | Repository root: `tests/test_particle_ring.py` |
| `tests/test_python_animations.py` | Repository root: `tests/test_animations.py` |

Reference plots, run manifests and validation files are now grouped under
`examples/regge_wheeler/` and `examples/tidal_particles/`, using
`diagnostics.png`, `run.json` and `validation.json` within each directory.
The original PDF and binary example images are moved without content changes.

## Command migration

| Previous command | Replacement after installation |
| --- | --- |
| `python gravitationalWave.py` | `gr-toolkit particle-ring` |
| `python gravtationalWave.py` | `gr-toolkit particle-ring` |
| `python Gravitational_effect_animation.py --polarization both` | `gr-toolkit animations --polarization both` |
| `python regge_wheeler.py --convergence` | `gr-toolkit regge-wheeler --convergence` |
| `python tidal_particles.py` | `gr-toolkit tidal-particles` |

All previous scientific parameters remain available on the corresponding
subcommand. Use `python -m general_relativity` in place of `gr-toolkit` when
preferred. GIF filenames now use `binary_orbit.gif`, `wave_surface_plus.gif`
and `wave_surface_cross.gif`. Numerical equations, defaults and result array
formats are retained.
