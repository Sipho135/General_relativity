# General Relativity Toolkit

Python models, numerical solvers and animations for gravitational-wave
polarization, a distant test-particle ring and axial Schwarzschild
perturbations. Scientific assumptions and validation accompany each model.

## Install

Use Python 3.10 or later. From this repository:

```bash
python -m venv .venv
```

Activate `.venv` with `source .venv/bin/activate` on Linux/macOS,
`.venv\Scripts\Activate.ps1` in Windows PowerShell, or
`.venv\Scripts\activate.bat` in Windows Command Prompt. Then:

```bash
python -m pip install -e .
```

This installs NumPy, Matplotlib, Pillow and the `gr-toolkit` command.
`python -m pip install -r requirements.txt` is an equivalent editable install.
For the optional interactive VPython display:

```bash
python -m pip install -e ".[vpython]"
```

## Commands

| Command | What it runs |
| --- | --- |
| `gr-toolkit particle-ring` | Interactive plus/cross VPython particle ring |
| `gr-toolkit animations --polarization both` | Prescribed binary paths and schematic surface GIFs |
| `gr-toolkit regge-wheeler --convergence` | Numerical Schwarzschild perturbation and free-wave benchmark |
| `gr-toolkit tidal-particles` | Quadrupole inspiral driving a numerical tidal particle response |

Each command accepts `--help`. The equivalent module entry point is
`python -m general_relativity`, for example:

```bash
python -m general_relativity regge-wheeler --convergence
python -m general_relativity tidal-particles --inclination 1.5707963267948966
```

GIF rendering and numerical solvers work without MATLAB, a browser or FFmpeg.
The VPython command requires a browser and the optional dependency.

## Project layout

| Location | Responsibility |
| --- | --- |
| `src/general_relativity/models/` | Analytical waveforms, particle geometry and polarization patterns |
| `src/general_relativity/solvers/` | Regge–Wheeler evolution and numerical geodesic-deviation response |
| `src/general_relativity/visualization/` | Plots, GIFs, optional VPython rendering and result exports |
| `src/general_relativity/cli/` | Argument parsing and command dispatch |
| `tests/` | Physics regressions, numerical convergence, exports and CLI integration |
| `docs/models/` | Model equations, assumptions and scientific references |
| `docs/thesis/` | Original mini-thesis and manuscript context |
| `examples/regge_wheeler/` | Versioned reference plot, run manifest and validation results |
| `examples/tidal_particles/` | Versioned particle-model plot, run manifest and validation results |
| `outputs/` | Generated runs and build verification; ignored by Git |

All Python filenames use `snake_case`. The old root-level scripts were
replaced with the installed package and unified command. See the
[filename and command migration map](docs/project_structure.md).

## Models and outputs

**Particle ring and schematic GIFs.** The interactive ring applies first-order
plus or cross displacement to eight particles on a unit ring. Both modes use
the same sinusoidal strain. Its default amplitude is deliberately exaggerated.
The binary GIF follows prescribed opposing paths; the scalar surface depicts
angular polarization lobes. Neither is a numerical merger calculation.

The GIF command writes `outputs/binary_orbit.gif`,
`outputs/wave_surface_plus.gif` and `outputs/wave_surface_cross.gif`.
Use `--output-dir` and `--fps` to change the destination and playback speed.

**Schwarzschild solver.** This evolves linear axial perturbations on a fixed
black-hole background, using a second-order finite-difference/leapfrog method
and approximate outgoing boundaries. It exports `waveform.csv`,
`potential.csv`, `snapshots.npz`, `run.json` and `diagnostics.png` under
`outputs/regge_wheeler/`. `--convergence` adds `convergence.json`.
Finite boundaries and omitted nonlinear physics limit interpretation of results.
See [equations and numerical method](docs/models/regge_wheeler.md).

![Schwarzschild numerical evolution](examples/regge_wheeler/diagnostics.png)

**Inspiral-driven particles.** A leading circular quadrupole waveform drives
first-order geodesic deviation for a distant ring. Physical strain and particle
displacements are exported without magnification; the GIF alone magnifies
motion for visibility and labels its gain. Outputs are `waveform.csv`,
`particles.npz`, `run.json`, `diagnostics.png` and `tidal_particles.gif` under
`outputs/tidal_particles/`. The model stops before merger and does not evolve
particles orbiting close to the source. See [the model and its initial
conditions](docs/models/tidal_particles.md).

![Inspiral-driven particles](examples/tidal_particles/diagnostics.png)

The inspiral and Schwarzschild models are independent. Neither computes a full
nonlinear binary merger or extracts quasinormal frequencies.

## Use from Python

```python
from general_relativity.models.inspiral import quadrupole_inspiral
from general_relativity.solvers.regge_wheeler import solve_regge_wheeler
from general_relativity.solvers.tidal_response import integrate_response, ring_positions

wave = quadrupole_inspiral()
displacement = integrate_response(wave, ring_positions())
black_hole = solve_regge_wheeler(duration=100)
```

## Validate

```bash
python -m unittest discover -s tests -v
python -m pip wheel --no-deps --wheel-dir outputs/wheels .
```

Tests cover physical invariants, numerical convergence, real GIF/data export
and the installed command-line interface. CI runs on Python 3.10–3.12 and
verifies a built wheel outside the source tree. The VPython browser itself is
not exercised in headless tests. Reference validation manifests are examples,
not general error bounds for arbitrary parameters.

The [revised mini-thesis](docs/thesis/gravitational_wave_mini_thesis_revised.pdf)
presents the theory, implemented models, convergence results and limitations.
Its [editable source and build instructions](docs/thesis/README.md) accompany
the preserved original PDF. No licence has been selected for the repository.
