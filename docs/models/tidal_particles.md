# An established weak-field model for the particle ring

The particle ring represents neighboring freely falling test masses far from
a binary. First we generate a leading-order binary waveform; then we solve
for the ring's tidal response. The particles have negligible mass and do not
influence the source. This is separate from the Regge–Wheeler PDE solver.

## 1. Source: adiabatic circular inspiral

Use geometric units G=c=1. Let M=m1+m2, mu=m1*m2/M, separation r and distance D.
Newtonian orbital energy and quadrupole luminosity are

$$E=-\frac{\mu M}{2r},\qquad P=\frac{32\mu^2M^3}{5r^5}.$$

Energy balance gives

$$\dot r=-\frac{64\mu M^2}{5r^3},\qquad
r(t)^4=r_0^4-\frac{256\mu M^2}{5}t.$$

Kepler's law fixes orbital frequency Omega=sqrt(M/r^3), while the dominant
wave angular frequency is 2 Omega. The waveform phase is the analytical
integral of that wave frequency. If the inclination i is measured from orbital
angular momentum, the convention used here is

$$A=\frac{4\mu M}{Dr},\quad
h_+=A\frac{1+\cos^2 i}{2}\cos\Phi,\quad
h_\times=A\cos i\sin\Phi.$$

Face-on gives circular polarization; edge-on removes the cross component.
The chirp, frequency and amplitude follow this approximation rather than
being chosen as independent animation curves. Overall phase/sign conventions
are arbitrary but are applied consistently within this implementation.

The source is not integrated through merger. The code requires a cutoff at
r >= 10M, a chosen weak-field guard rather than a calibrated accuracy bound.
Higher post-Newtonian corrections can still matter at these separations.
Nonspinning point masses, circularization, adiabatic evolution and no
cosmological redshift are assumed. Distance must be at least ten initial
wavelengths to stay in the radiation zone.

## 2. Detector: first-order geodesic deviation

For a wave along z, construct

$$H=\begin{pmatrix}h_+&h_\times\\h_\times&-h_+\end{pmatrix}.$$

In the long-wavelength limit, local proper separations obey the tidal equation
L'' = H'' L/2. Write L=L0+delta L and keep only terms linear in h:

$$\delta\ddot{\mathbf L}=\frac12\ddot H\mathbf L_0.$$

The code analytically differentiates the chirping waveform and integrates this
forced equation with velocity-Verlet. It uses the unperturbed positions on
the right-hand side to avoid retaining selected h-squared terms while
neglecting other corrections of that order. Particles stay in the transverse
plane; the ring diameter is limited to 5% of the shortest wavelength.

Initial displacement is H(0)L0/2 and initial velocity is H'(0)L0/2. These
wave-consistent conditions describe a ring already immersed in the wave.
They are not an initially motionless ring when H'(0) is nonzero. With these
conditions the analytical first-order solution is delta L=H(t)L0/2, which
provides a direct check on the numerical integration. Other initial conditions
would add homogeneous constant/linear drift terms.

The displayed positions describe local proper distances. In TT coordinates,
freely falling masses initially at rest can keep fixed coordinate positions;
proper separations still change. These are two descriptions of the same
weak-field detector response, not a coordinate-independent claim that every
coordinate position moves.

## 3. Physical data versus display

Run `gr-toolkit tidal-particles`. Length and time use the same geometric unit;
with the default M=1, read them in units of total mass. Angles are radians.
Masses entered in solar masses need conversion to geometric units first.
The source panel uses orbital phase Phi/2 and barycentric mass ratios.
Observer time is retarded time with the constant light-travel delay removed;
the panels are not a picture of two colocated systems at one global time.

Physical strain and displacement are saved unchanged in `waveform.csv` and
`particles.npz`. The particle animation alone multiplies displacement by a
gain chosen for visibility; `run.json` and the plot title record that gain.
Apparent finite deformation at that magnification is not a nonlinear prediction.
`diagnostics.png` shows the final frame; `tidal_particles.gif` shows evolution.

`--samples-per-cycle` controls the numerical time resolution (default 256),
while `--frames` controls GIF sampling (default 180). Long inspirals require
more GIF frames to avoid aliasing. `--fps` changes playback speed rather than
the physical time axis. The approximate source waveform, numerical response
error and large display magnification are different sources of approximation.

## 4. Checks and primary references

Tests verify energy balance, GW/orbit frequency ratio, the chirp-mass law,
polarization inclination, inverse-distance scaling, analytical time derivatives,
zero response and second-order convergence to delta L=H L0/2. These validate
the implementation of this approximation, not full binary-merger physics.

- Flanagan & Hughes, *The basics of gravitational wave theory*, Section 3,
  especially equations (3.10)–(3.13):
  https://arxiv.org/abs/gr-qc/0501041
- Bertotti, Vecchio & Iess, *Gravitational waves from coalescing binaries and
  Doppler experiments*, Section II.A, equations (2.1)–(2.12):
  https://arxiv.org/abs/gr-qc/9806021

For a future waveform covering inspiral, merger and ringdown, the detector
response could be driven by a calibrated waveform model or numerical-relativity
data instead. This implementation supplies only a leading-order inspiral.
