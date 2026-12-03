"""Time-domain axial Schwarzschild perturbations in geometric units G=c=1.

Solve psi_tt = psi_xx - V psi on a uniform tortoise-coordinate grid.
This evolves linear perturbations of a fixed black hole, not a binary merger.
"""
import argparse
from dataclasses import dataclass
import json
import math
from pathlib import Path

import numpy as np


def _horizon_offset(tortoise, mass):
    """Solve y + log(y) = x/(2M)-1 with y=(r-2M)/(2M)>0.

    Newton iteration in log(y) avoids subtracting nearly equal radii close
    to the horizon. The potential can use y even if r rounds to 2M.
    """
    if not np.isfinite(mass) or mass <= 0:
        raise ValueError("Mass must be positive and finite.")
    x = np.asarray(tortoise, dtype=float)
    if not np.all(np.isfinite(x)):
        raise ValueError("Tortoise coordinates must be finite.")
    q = x/(2*mass) - 1
    log_y = np.where(q <= 0, q, np.log(np.maximum(q, 1)))
    for _ in range(50):
        y = np.exp(log_y)
        correction = (log_y + y - q)/(1 + y)
        log_y = log_y - correction
        if np.all(np.abs(correction) < 1e-13):
            return np.exp(log_y)
    raise RuntimeError("Tortoise-coordinate inversion did not converge.")


def radius_from_tortoise(tortoise, mass=1.0):
    return 2*mass*(1 + _horizon_offset(tortoise, mass))


def regge_wheeler_potential(tortoise, mass=1.0, ell=2):
    if not isinstance(ell, (int, np.integer)) or ell < 2:
        raise ValueError("Axial gravitational multipole ell must be an integer >= 2.")
    y = _horizon_offset(tortoise, mass)
    radius = 2*mass*(1 + y)
    return (y/(1+y)) * (ell*(ell+1)/radius**2 - 6*mass/radius**3)


@dataclass
class Evolution:
    x: np.ndarray
    potential: np.ndarray
    times: np.ndarray
    waveform: np.ndarray
    snapshot_times: np.ndarray
    snapshots: np.ndarray
    dx: float
    dt: float


def evolve_wave(x, potential, displacement, velocity, *, duration, dt,
                observer, snapshot_stride=20):
    """Second-order centered leapfrog with first-order Mur outgoing boundaries.

    The conservative interior stability bound is dt^2*(1/dx^2+max(V)/4)<=1.
    Boundaries approximate leftward travel at the left edge and rightward
    travel at the right edge. Move them away to assess finite-domain error.
    """
    arrays = [np.asarray(a, dtype=float) for a in (x, potential, displacement, velocity)]
    x, potential, displacement, velocity = arrays
    if x.ndim != 1 or len(x) < 3 or any(a.shape != x.shape for a in arrays):
        raise ValueError("Grid, potential, displacement and velocity must be matching 1D arrays.")
    if not all(np.all(np.isfinite(a)) for a in arrays):
        raise ValueError("Initial arrays must contain only finite values.")
    dx = float(x[1]-x[0])
    if dx <= 0 or not np.allclose(np.diff(x), dx, rtol=1e-10, atol=1e-12):
        raise ValueError("The grid must be uniformly spaced and increasing.")
    if np.any(potential < 0):
        raise ValueError("This solver requires a nonnegative potential.")
    if not all(np.isfinite(v) for v in (duration, dt, observer)) or duration <= 0 or dt <= 0:
        raise ValueError("Duration and time step must be positive and finite; observer must be finite.")
    if not x[0] < observer < x[-1]:
        raise ValueError("Observer must lie strictly inside the grid.")
    if not isinstance(snapshot_stride, int) or snapshot_stride < 1:
        raise ValueError("Snapshot stride must be a positive integer.")
    steps = math.ceil(duration/dt)
    dt = duration/steps  # End exactly at the requested duration.
    if dt*dt*(1/(dx*dx) + np.max(potential)/4) > 1 + 1e-12:
        raise ValueError("Unstable time step: reduce dt or increase grid spacing.")
    current = displacement.copy()
    acceleration = np.zeros_like(current)
    acceleration[1:-1] = (current[2:] - 2*current[1:-1] + current[:-2])/dx**2
    acceleration -= potential*current
    previous = current - dt*velocity + 0.5*dt**2*acceleration
    times = np.linspace(0, duration, steps+1)
    waveform = np.empty(steps+1)
    waveform[0] = np.interp(observer, x, current)
    snapshots, snapshot_times = [current.copy()], [0.0]
    mur = (dt-dx)/(dt+dx)
    for step in range(1, steps+1):
        following = np.empty_like(current)
        following[1:-1] = (
            2*current[1:-1] - previous[1:-1]
            + (dt/dx)**2*(current[2:] - 2*current[1:-1] + current[:-2])
            - dt**2*potential[1:-1]*current[1:-1])
        following[0] = current[1] + mur*(following[1]-current[0])
        following[-1] = current[-2] + mur*(following[-2]-current[-1])
        if not np.all(np.isfinite(following)):
            raise FloatingPointError("Evolution produced nonfinite values.")
        waveform[step] = np.interp(observer, x, following)
        if step % snapshot_stride == 0 or step == steps:
            snapshots.append(following.copy())
            snapshot_times.append(times[step])
        previous, current = current, following
    return Evolution(x.copy(), potential.copy(), times, waveform,
                     np.asarray(snapshot_times), np.asarray(snapshots), dx, dt)


def solve_regge_wheeler(*, mass=1.0, ell=2, xmin=-100.0, xmax=200.0,
                       dx=0.2, dt=None, duration=200.0, observer=50.0,
                       center=30.0, width=3.0, amplitude=0.01, direction="ingoing"):
    parameters = (xmin, xmax, dx, center, width, amplitude, duration, observer)
    if not all(np.isfinite(v) for v in parameters) or xmax <= xmin or dx <= 0 or width <= 0:
        raise ValueError("Require finite parameters, xmin < xmax, dx > 0 and width > 0.")
    if not xmin < center < xmax:
        raise ValueError("Initial pulse center must lie inside the grid.")
    if duration <= 0 or (dt is not None and (not np.isfinite(dt) or dt <= 0)):
        raise ValueError("Duration and time step must be positive and finite.")
    if direction not in ("ingoing", "outgoing", "stationary"):
        raise ValueError("Direction must be ingoing, outgoing or stationary.")
    count = max(3, math.ceil((xmax-xmin)/dx)+1)
    x = np.linspace(xmin, xmax, count)
    actual_dx = float(x[1]-x[0])
    potential = regge_wheeler_potential(x, mass, ell)
    field = amplitude*np.exp(-0.5*((x-center)/width)**2)
    derivative = -(x-center)/width**2*field
    velocity = {"ingoing": derivative, "outgoing": -derivative,
                "stationary": np.zeros_like(field)}[direction]
    requested_dt = 0.5*actual_dx if dt is None else dt
    stride = max(1, math.ceil(duration/requested_dt/100)) if requested_dt > 0 else 1
    return evolve_wave(x, potential, field, velocity, duration=duration,
                       dt=requested_dt, observer=observer, snapshot_stride=stride)


def free_wave_convergence():
    """Before boundary returns: compare a right-moving Gaussian with f(x-t)."""
    spacings, errors = [], []
    for dx in (0.4, 0.2, 0.1):
        x = np.linspace(-30, 30, round(60/dx)+1)
        field = np.exp(-0.5*((x+5)/2)**2)
        velocity = (x+5)/4*field
        result = evolve_wave(x, np.zeros_like(x), field, velocity,
                             duration=4, dt=0.5*dx, observer=0, snapshot_stride=1000)
        exact = np.exp(-0.5*((x-4+5)/2)**2)
        spacings.append(result.dx)
        errors.append(float(np.sqrt(np.mean((result.snapshots[-1]-exact)**2))))
    orders = [math.log(errors[i]/errors[i+1])/math.log(spacings[i]/spacings[i+1])
              for i in range(len(errors)-1)]
    return {"dx": spacings, "rms_error": errors, "observed_order": orders}


def export_result(result, output_dir, parameters):
    """Write portable data, a run manifest and a static diagnostic plot."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    np.savetxt(output_dir/"waveform.csv", np.column_stack((result.times, result.waveform)),
               delimiter=",", header="time,psi", comments="")
    np.savetxt(output_dir/"potential.csv", np.column_stack((result.x, result.potential)),
               delimiter=",", header="tortoise_radius,potential", comments="")
    np.savez_compressed(output_dir/"snapshots.npz", x=result.x,
                        times=result.snapshot_times, psi=result.snapshots)
    manifest = dict(parameters, actual_dx=result.dx, actual_dt=result.dt,
                    steps=len(result.times)-1, points=len(result.x),
                    equation="psi_tt = psi_xx - V_RW psi", units="G=c=1",
                    boundary="First-order Mur approximation at both finite edges",
                    limitations="Linear axial perturbations; finite-boundary error; no QNM fit")
    (output_dir/"run.json").write_text(json.dumps(manifest, indent=2)+"\n")
    fig = Figure(figsize=(9, 8), layout="constrained")
    FigureCanvasAgg(fig)
    axes = fig.subplots(3, 1)
    axes[0].plot(result.x, result.potential, color="purple")
    axes[0].set(xlabel="Tortoise radius r*", ylabel="V_RW",
                title=f"Schwarzschild axial perturbation, M={parameters['mass']}, ell={parameters['ell']}")
    axes[1].plot(result.times, result.waveform, linewidth=1)
    axes[1].set(xlabel="Time t", ylabel="psi at observer",
                title=f"Observer at r*={parameters['observer']}")
    for index in np.unique(np.linspace(0, len(result.snapshots)-1, 4, dtype=int)):
        axes[2].plot(result.x, result.snapshots[index], linewidth=1,
                     label=f"t={result.snapshot_times[index]:.1f}")
    axes[2].set(xlabel="Tortoise radius r*", ylabel="psi")
    axes[2].legend()
    fig.savefig(output_dir/"diagnostics.png", dpi=130)
    fig.clear()
    return output_dir


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    defaults = dict(mass=1.0, xmin=-100.0, xmax=200.0, dx=0.2, duration=200.0,
                    observer=50.0, center=30.0, width=3.0, amplitude=0.01)
    for name, default in defaults.items():
        parser.add_argument(f"--{name}", type=float, default=default)
    parser.add_argument("--dt", type=float, default=None)
    parser.add_argument("--ell", type=int, default=2)
    parser.add_argument("--direction", choices=("ingoing", "outgoing", "stationary"), default="ingoing")
    parser.add_argument("--output-dir", type=Path, default=Path("outputs/regge_wheeler"))
    parser.add_argument("--convergence", action="store_true", help="Also run the exact free-wave benchmark")
    args = vars(parser.parse_args())
    output_dir = args.pop("output_dir")
    convergence = args.pop("convergence")
    try:
        result = solve_regge_wheeler(**args)
    except (ValueError, FloatingPointError, RuntimeError) as error:
        parser.error(str(error))
    export_result(result, output_dir, args)
    if convergence:
        report = free_wave_convergence()
        (output_dir/"convergence.json").write_text(json.dumps(report, indent=2)+"\n")
        print("Free-wave observed orders:", report["observed_order"])
    print(f"Saved {len(result.times)-1} steps, dx={result.dx:g}, dt={result.dt:g} to {output_dir}")


if __name__ == "__main__":
    main()
