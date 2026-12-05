# Regge–Wheeler equation and numerical method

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
