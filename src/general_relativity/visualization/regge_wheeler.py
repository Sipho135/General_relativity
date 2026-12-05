"""Export numerical evolution data and diagnostic plots."""
import json
from pathlib import Path
import numpy as np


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
