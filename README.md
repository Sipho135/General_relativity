# Gravitational-wave polarization visualizations

Educational Python and MATLAB animations of gravitational-wave polarization
and prescribed binary paths. Python shows how a plane wave travelling along
z changes the separations of eight particles in the transverse x-y plane.
MATLAB creates a binary-path GIF and a schematic surface GIF.

These are analytical visualizations. They do not evolve Einstein's field
equations, calculate a binary merger waveform, or extract quasinormal modes.
The PDF `Gravitational_wave_NKLSIP004.pdf` is an accompanying document; the
current code and equations below define the implemented behavior.

## Python quick start

Use Python 3.10 or later, a terminal, and a browser for the VPython display.

```bash
python -m venv .venv
```

Activate the environment:

- Linux/macOS: `source .venv/bin/activate`
- Windows PowerShell: `.venv\Scripts\Activate.ps1`
- Windows Command Prompt: `.venv\Scripts\activate.bat`

```bash
python -m pip install -r requirements.txt
python gravitationalWave.py
```

Enter `+` for plus polarization or `x` for cross polarization. Invalid input
prompts again. The original command `python gravtationalWave.py` still works
through a compatibility entry point. NumPy is no longer a direct dependency.

The particles begin on a **unit-radius ring**, with z = 0. Their display radius
is 0.1. Both modes use h(t) = A sin(omega t), with A = 0.5 and omega = 2 radians
per simulation time unit. This deliberately exaggerated amplitude makes the
motion visible; the equations are a first-order, small-strain approximation.

For an equilibrium position (x0, y0, z0), the displayed coordinates are:

| Mode | x(t) | y(t) | z(t) |
| --- | --- | --- | --- |
| Plus | (1 + h/2) x0 | (1 - h/2) y0 | z0 |
| Cross | x0 + (h/2) y0 | y0 + (h/2) x0 | z0 |

Plus stretches one axis while contracting the other. Cross uses axes rotated
by 45 degrees. When h = 0, every particle returns to its own original position.
Each frame is calculated from equilibrium, so deformation does not accumulate.
All particles share the same z plane and wave phase; the animation shows local
transverse deformation rather than a wave travelling across the screen.

To adjust timing and amplitude:

```python
from gravitationalWave import animate

animate("x", duration=20, dt=0.01, fps=100,
        angular_frequency=2.0, amplitude=0.1)
```

`dt` advances simulation time; `fps` controls the requested display frame rate.
Duration, dt and fps must be positive and all parameters must be finite.
Rendering load can make playback slower than the requested rate.

## MATLAB quick start

Open MATLAB with this repository as the current folder. A graphical desktop
and GIF image-writing support are required for the animations.

```matlab
Gravitational_effect_animation()                % Default: plus, outputs/
Gravitational_effect_animation('x')             % Cross, outputs/
Gravitational_effect_animation('+', 'outputs')  % Choose output folder
```

The function creates the output directory and writes:

- `Binary_system.gif`: two prescribed spiral paths, not an orbital integrator.
- `Gravitational_effect_plus.gif` or `Gravitational_effect_cross.gif`:
  a schematic scalar wave surface. Repeating a run overwrites its GIFs.

The surface is sin(r + phase) multiplied by cos(2 theta) for plus or
sin(2 theta) for cross. Its center is defined as zero to avoid an undefined
angle. The angular lobes illustrate the modes; the scalar surface is not a
spacetime metric or the Python plane-wave displacement calculation.
The legacy `deformationGIF` call without a polarization argument defaults to plus.

## Checks

Python checks use only the standard library and do not require VPython:

```bash
python -m unittest discover -s tests -v
```

They cover particle identity at zero strain, transverse motion, analytical
axis stretching, the 45-degree rotation relation, periodicity, consistent
frequency, frame-by-frame updates and invalid input. GitHub Actions runs them
on Python 3.10, 3.11 and 3.12. These headless checks do not verify browser rendering.

MATLAB numerical checks can be run separately, without producing GIFs:

```matlab
addpath('tests');
check_polarization
```

These check angular patterns, rotation, finite values at the origin and invalid
mode rejection. MATLAB checks and graphical rendering are not part of Python CI.

## Files

| File | Purpose |
| --- | --- |
| `gravitationalWave.py` | Pure displacement calculations and VPython animation |
| `gravtationalWave.py` | Original command-line filename compatibility |
| `Gravitational_effect_animation.m` | MATLAB animation entry point |
| `binarySystemGIF.m` | Prescribed binary-path animation |
| `deformationGIF.m` | Schematic surface animation and GIF writer |
| `polarizationPattern.m` | Testable plus/cross angular patterns |
| `tests/` | Python regressions and MATLAB numerical checks |
| `requirements.txt` | Python visualization dependency |

Generated GIFs belong in `outputs/`, which is ignored by Git. No licence has
been selected for this repository.
