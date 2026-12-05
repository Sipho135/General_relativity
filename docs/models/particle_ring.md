# Analytical particle ring and schematic animations

The interactive ring starts with eight particles at unit radius in the x-y
plane, z=0, with display particle radius 0.1. Both modes use
h(t)=A sin(omega t), with defaults A=0.5 and omega=2 radians per simulation
time unit. This deliberately exaggerated amplitude makes a first-order
small-strain formula visible and is not a prediction of nonlinear dynamics.

| Mode | x(t) | y(t) | z(t) |
| --- | --- | --- | --- |
| Plus | (1+h/2)x0 | (1-h/2)y0 | z0 |
| Cross | x0+(h/2)y0 | y0+(h/2)x0 | z0 |

Each frame uses equilibrium positions so deformation does not accumulate.
Cross is plus with its stretch axes rotated by 45 degrees. Every particle is
in the same longitudinal plane; the display shows local transverse deformation.

```python
from general_relativity.visualization.particle_ring import animate

animate("x", duration=20, dt=0.01, fps=100, amplitude=0.1)
```

Simulation time advances by dt while fps specifies the requested playback
rate. Rendering load can slow playback. The optional VPython dependency and
a browser are required only when opening this display.

The exported binary GIF uses prescribed spiral paths, not an orbital
integrator. The wave-surface GIF uses sin(r+phase) multiplied by cos(2 theta)
or sin(2 theta), with the center defined as zero. It is a schematic scalar
surface, not a spacetime metric or a numerical merger waveform.
