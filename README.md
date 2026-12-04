# Gravitational-wave visualizations and Schwarzschild perturbations

Python animations plus a time-domain numerical solver for axial perturbations
of a Schwarzschild black hole. The GIF animations originally written in MATLAB
have been converted to Python; MATLAB is no longer required.

| Component | Purpose |
| --- | --- |
| VPython particle ring | Illustrate plus/cross transverse displacement |
| Binary and surface GIFs | Prescribed paths and schematic angular patterns |
| Regge–Wheeler solver | Numerically evolve a linear black-hole perturbation |
| Inspiral-driven particle ring | Quadrupole waveform driving a numerical geodesic-deviation response |

The animations prescribe their shapes. The numerical solver independently
evolves a PDE on a fixed Schwarzschild background. It does not simulate a
binary merger or solve the full nonlinear Einstein equations, and it does not
fit or extract quasinormal frequencies.

## Install

Use Python 3.10 or later. Create an environment:

```bash
python -m venv .venv
```

Activate it:

- Linux/macOS: `source .venv/bin/activate`
- Windows PowerShell: `.venv\Scripts\Activate.ps1`
- Windows Command Prompt: `.venv\Scripts\activate.bat`

```bash
python -m pip install -r requirements.txt
```

NumPy, Matplotlib and Pillow support the solver and GIF export. They run
without a browser, MATLAB, a graphical desktop or an FFmpeg installation.
For the optional interactive VPython ring, install the extra requirements:

```bash
python -m pip install -r requirements-vpython.txt
python gravitationalWave.py
```

Enter `+` or `x`. Invalid input prompts again. The original command
`python gravtationalWave.py` remains supported.

## Export the converted animations

```bash
python Gravitational_effect_animation.py --polarization both
```

This writes `outputs/Binary_system.gif`, `outputs/Gravitational_effect_plus.gif`
and `outputs/Gravitational_effect_cross.gif`. The default is plus only. Use
`--polarization x`, `--fps 10` or `--output-dir another_folder` to customize it.
Repeating a run overwrites the matching output files.

| Former MATLAB file | Python replacement |
| --- | --- |
| `Gravitational_effect_animation.m` | `Gravitational_effect_animation.py` |
| `binarySystemGIF.m` | `binarySystemGIF.py` |
| `deformationGIF.m` | `deformationGIF.py` |
| `polarizationPattern.m` | `polarizationPattern.py` |

The binary GIF follows two prescribed opposing spiral paths. The scalar
surface is sin(r + phase) times cos(2 theta) for plus or sin(2 theta) for cross;
its center is defined as zero. This surface illustrates angular lobes, not a
spacetime metric or the local plane-wave displacement calculation.

The VPython ring starts with eight distinct particles at unit radius, z = 0,
and display particle radius 0.1. Both modes use h(t) = A sin(omega t), with
A = 0.5 and omega = 2 radians per simulation time unit. The deliberately large
amplitude makes a first-order small-strain approximation visible:

| Mode | x(t) | y(t) | z(t) |
| --- | --- | --- | --- |
| Plus | (1 + h/2) x0 | (1 - h/2) y0 | z0 |
| Cross | x0 + (h/2) y0 | y0 + (h/2) x0 | z0 |

Each frame uses equilibrium positions, avoiding drift and identity swaps.
Cross is plus with axes rotated by 45 degrees. All particles share one z
plane, so the display shows local transverse deformation. Adjust it with
`animate("x", duration=20, dt=0.01, fps=100, amplitude=0.1)` after importing
`animate` from `gravitationalWave`. `dt` advances simulation time; `fps` sets
the requested playback rate.

## Inspiral-driven test particles

```bash
python tidal_particles.py
```

This produces a combined animation of a leading-order circular inspiral, a
magnified distant test-particle ring and its two physical wave polarizations.
It uses quadrupole energy loss and numerically integrates first-order geodesic
deviation. The output folder `outputs/tidal_particles/` contains a GIF,
a diagnostic PNG, unscaled strain CSV, physical particle displacement NPZ
and a JSON manifest with the display magnification and integration error.

The default total mass is 1 in G=c=1 units, with separation decreasing from
12 to 10. Source time and retarded observer time are aligned after removing
the constant propagation delay. The model stops before merger. The ring is
in the distant wave zone and is small relative to the wavelength; it is not
a set of particles orbiting near the binary. Its motion represents proper
separations in a local detector frame, not changes in TT-gauge coordinates.

Use `--inclination 1.5707963267948966` for edge-on, primarily plus polarization,
or `--distance 20000` to halve the physical strain. Magnification adjusts only
the display. See [the equations, assumptions and sources](docs/tidal_model.md).
This toy model is independent of the Regge–Wheeler solver.

![Inspiral-driven test particles](examples/tidal_particles.png)

## Run the numerical solver

```bash
python regge_wheeler.py --convergence
```

The default is an ingoing Gaussian pulse, M = 1, ell = 2, center r* = 30,
width = 3, amplitude = 0.01, observer r* = 50, domain [-100, 200], spacing 0.2,
time step approximately 0.1, and final time 200. Coordinates and times use
geometric units G = c = 1. With M = 1, they can be read in units of M.
For another mass, scale the domain, pulse, observer and duration yourself.

```bash
python regge_wheeler.py --ell 3 --dx 0.1 --duration 150 --observer 60 --output-dir outputs/ell3
```

Outputs:

| File | Contents |
| --- | --- |
| `waveform.csv` | Time and master-function value interpolated at the observer |
| `potential.csv` | Tortoise radius and Regge–Wheeler potential |
| `snapshots.npz` | Arrays `x`, `times`, `psi` for selected full-grid snapshots |
| `run.json` | Input parameters, actual grid spacing/time step, units and limitations |
| `diagnostics.png` | Potential, observer waveform and selected snapshots |
| `convergence.json` | Exact free-wave benchmark, when `--convergence` is supplied |

![Default numerical run](examples/schwarzschild_waveform.png)

### Equation and method

The solver evolves

$$\partial_t^2\psi=\partial_{r_*}^2\psi-V_\ell(r)\psi,$$

$$V_\ell(r)=\left(1-\frac{2M}{r}\right)
\left(\frac{\ell(\ell+1)}{r^2}-\frac{6M}{r^3}\right),\qquad
r_*=r+2M\log\left(\frac{r}{2M}-1\right).$$

Here ell >= 2 specifies an axial gravitational multipole. The tortoise
coordinate is inverted using Newton iteration in log((r-2M)/(2M)), which
avoids subtractive cancellation near the horizon. The potential keeps that
small offset even when the displayed areal radius rounds to 2M.

A centered second-order finite-difference stencil and leapfrog update evolve
the field. A Taylor expansion supplies the initial time level. A conservative
interior stability check requires

$$\Delta t^2\left(\frac{1}{\Delta r_*^2}+\frac{\max V}{4}\right)\leq1.$$

By default dt is half the actual spatial spacing. The final dt is reduced
slightly when needed to end exactly at the requested duration. Unstable steps
are rejected. Initial velocity gives a locally ingoing, outgoing or stationary
Gaussian, controlled with `--direction`; the potential then scatters it.

Both finite boundaries use a first-order Mur outgoing approximation. This is
not an exact radiation boundary for the curved-space potential. Enlarge the
domain and compare results before interpreting late-time tails or ringdown
measurements. Refining the interior grid does not eliminate finite-domain
error. The included convergence tests use times before strong boundary returns.

For the underlying potential and tortoise-coordinate convention, see
[A. Maassen van den Brink, equations (1)–(2)](https://arxiv.org/abs/gr-qc/0303095).
That paper uses 2M = 1; the equations above restore M explicitly.

## Validation

```bash
python -m unittest discover -s tests -v
```

The suite checks particle identities, polarization rotation, real multi-frame
GIF exports, tortoise inversion, known potential values, mass scaling, zero
solutions, linearity, stability rejection and output files. A positive constant
potential is checked against a harmonic oscillator; a free pulse is compared
against its exact travelling-wave solution and checked as it leaves the grid.
Both the exact free-wave benchmark and Schwarzschild waveform self-convergence
show approximately second-order accuracy under successive grid refinement.
VPython browser rendering is not exercised by these headless tests.

GitHub Actions installs the base requirements and runs the suite on Python
3.10, 3.11 and 3.12. `examples/validation.json` records sample convergence and
boundary-extension comparisons, not a general error bound for arbitrary runs.
Reproduce the default example with `python regge_wheeler.py --convergence`.

Generated data and GIFs belong in `outputs/`, which Git ignores. The companion
`Gravitational_wave_NKLSIP004.pdf` is retained. No licence has been selected.
