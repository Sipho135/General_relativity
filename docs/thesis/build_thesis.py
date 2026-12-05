"""Recompute thesis figures/tables and compile the revised LaTeX manuscript.

Requires the installed project, Matplotlib, and Tectonic or pdflatex.
Generated TeX diagnostics go to outputs/thesis_build/, not the source folder.
"""
import argparse
import importlib.metadata
import json
from pathlib import Path
import shutil
import subprocess
import sys
import unittest

import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

from general_relativity.models.inspiral import quadrupole_inspiral
from general_relativity.models.particle_ring import deform_positions
from general_relativity.solvers.regge_wheeler import free_wave_convergence, solve_regge_wheeler
from general_relativity.solvers.tidal_response import integrate_response, linear_displacement, ring_positions

ROOT = Path(__file__).resolve().parents[2]
THESIS = Path(__file__).resolve().parent
FIGURES = THESIS/'figures'


def figure(*args, **kwargs):
    result = Figure(*args, layout='constrained', **kwargs)
    FigureCanvasAgg(result)
    return result


def save_figure(fig, name):
    fig.savefig(FIGURES/f'{name}.pdf')
    fig.clear()


def scientific(value):
    power = int(np.floor(np.log10(abs(value)))) if value else 0
    return rf'${value/10**power:.4f}\times10^{{{power}}}$'


def generate(source_commit, test_count):
    FIGURES.mkdir(exist_ok=True)
    # Analytical polarization geometry; deliberately amplified display strain.
    angles = np.linspace(0, 2*np.pi, 32, endpoint=False)
    reference = np.column_stack((np.cos(angles), np.sin(angles), np.zeros_like(angles)))
    fig = figure(figsize=(7, 4.4))
    axes = fig.subplots(2, 3)
    for row, mode in enumerate(('+', 'x')):
        for col, phase in enumerate((np.pi/2, np.pi, 3*np.pi/2)):
            ax = axes[row, col]
            component = '+' if mode == '+' else r'\times'
            positions = np.asarray(deform_positions(reference, 0.2*np.sin(phase), mode))
            ax.plot(reference[:, 0], reference[:, 1], ':', color='0.7')
            ax.scatter(positions[:, 0], positions[:, 1], s=8, color=('navy' if mode=='+' else 'darkred'))
            ax.set(xlim=(-1.2, 1.2), ylim=(-1.2, 1.2), aspect='equal',
                   title=rf'$h_{{{component}}}$, phase $={phase/np.pi:.1f}\pi$')
            ax.set_xticks([-1, 0, 1]); ax.set_yticks([-1, 0, 1])
    save_figure(fig, 'polarization_patterns')

    wave = quadrupole_inspiral()
    ring = ring_positions()
    displacement = integrate_response(wave, ring)
    exact = linear_displacement(wave.strain, ring)
    peak = float(np.max(np.linalg.norm(exact, axis=-1)))
    response_error = float(np.max(np.linalg.norm(displacement-exact, axis=-1))/peak)
    fig = figure(figsize=(7, 6.5))
    axes = fig.subplots(4, 1, sharex=True)
    axes[0].plot(wave.time, wave.separation, color='navy'); axes[0].set_ylabel(r'$r/M$')
    axes[1].plot(wave.time, wave.strain[:, 0], label=r'$h_+$')
    axes[1].plot(wave.time, wave.strain[:, 1], label=r'$h_\times$', alpha=.7)
    axes[1].legend(ncol=2); axes[1].set_ylabel('Physical strain')
    axes[2].plot(wave.time, exact[:, 0, 0], label='Analytical', linewidth=1.5)
    axes[2].plot(wave.time[::35], displacement[::35, 0, 0], '.', label='Numerical', markersize=3)
    axes[2].set_ylabel(r'$\delta x/M$'); axes[2].legend(ncol=2)
    axes[3].plot(wave.time, displacement[:, 0, 0]-exact[:, 0, 0], color='darkred')
    axes[3].set(xlabel=r'Retarded time $t/M$', ylabel='Absolute error')
    save_figure(fig, 'inspiral_response')

    default = solve_regge_wheeler()
    fig = figure(figsize=(7, 6))
    axes = fig.subplots(3, 1)
    axes[0].plot(default.x, default.potential, color='purple')
    axes[0].set(xlabel=r'$r_*/M$', ylabel=r'$M^2 V_2$')
    axes[1].plot(default.times, default.waveform)
    axes[1].set(xlabel=r'$t/M$', ylabel=r'$\psi(t,r_*=50M)$')
    for index in np.unique(np.linspace(0, len(default.snapshots)-1, 4, dtype=int)):
        axes[2].plot(default.x, default.snapshots[index], label=f't/M={default.snapshot_times[index]:.0f}')
    axes[2].set(xlabel=r'$r_*/M$', ylabel=r'$\psi$'); axes[2].legend(ncol=2)
    save_figure(fig, 'regge_wheeler_evolution')

    free = free_wave_convergence()
    tidal_errors, tidal_dt = [], []
    for samples in (64, 128, 256):
        run = quadrupole_inspiral(samples_per_cycle=samples)
        analytical = linear_displacement(run.strain, ring)
        numerical = integrate_response(run, ring)
        tidal_errors.append(float(np.max(np.linalg.norm(numerical-analytical, axis=-1))))
        tidal_dt.append(float(run.time[1]-run.time[0]))
    tidal_orders = [float(np.log(tidal_errors[i]/tidal_errors[i+1])/np.log(tidal_dt[i]/tidal_dt[i+1])) for i in (0, 1)]
    fig = figure(figsize=(7, 3.6))
    axes = fig.subplots(1, 2)
    for ax, spacing, error, label in ((axes[0], free['dx'], free['rms_error'], r'$\Delta r_*$'),
                                     (axes[1], tidal_dt, tidal_errors, r'$\Delta t$')):
        spacing, error = np.asarray(spacing), np.asarray(error)
        ax.loglog(spacing, error, 'o-', label='Measured')
        ax.loglog(spacing, error[-1]*(spacing/spacing[-1])**2, '--', label='Second order')
        ax.set(xlabel=label, ylabel=('RMS field error' if ax is axes[0] else 'Max displacement error'))
        ax.legend(fontsize=8)
    save_figure(fig, 'convergence')

    coarse, medium, fine = [solve_regge_wheeler(dx=dx, duration=120) for dx in (.4, .2, .1)]
    b = np.interp(coarse.times, medium.times, medium.waveform)
    c = np.interp(coarse.times, fine.times, fine.waveform)
    e1 = float(np.sqrt(np.mean((coarse.waveform-b)**2)))
    e2 = float(np.sqrt(np.mean((b-c)**2)))
    self_order = float(np.log2(e1/e2))
    # Matched dt avoids attributing temporal interpolation differences to boundaries.
    normal = solve_regge_wheeler(dx=.2, dt=.1, duration=350)
    extended = solve_regge_wheeler(dx=.2, dt=.1, duration=350, xmin=-150, xmax=250)
    np.testing.assert_equal(normal.times, extended.times)
    difference = normal.waveform-extended.waveform
    early = normal.times <= 150
    late = normal.times >= 250
    boundary = dict(normal_domain=[-100, 200], extended_domain=[-150, 250],
                    dx=.2, dt=.1, duration=350,
                    early_rms=float(np.sqrt(np.mean(difference[early]**2))),
                    late_rms=float(np.sqrt(np.mean(difference[late]**2))),
                    maximum_difference=float(np.max(np.abs(difference))))
    fig = figure(figsize=(7, 4.8))
    axes = fig.subplots(2, 1, sharex=True)
    axes[0].plot(normal.times, normal.waveform, label='Domain [-100, 200]', linewidth=1)
    axes[0].plot(extended.times, extended.waveform, '--', label='Domain [-150, 250]', linewidth=1)
    axes[0].set_ylabel('Observer waveform'); axes[0].legend()
    axes[1].semilogy(normal.times, np.maximum(np.abs(difference), 1e-18), color='darkred')
    axes[1].set(xlabel=r'$t/M$', ylabel='Absolute difference')
    save_figure(fig, 'boundary_sensitivity')

    results = dict(source_commit=source_commit, tests_passed=test_count,
                   versions={name:importlib.metadata.version(name) for name in ('numpy','matplotlib','Pillow')},
                   free_wave=free,
                   tidal=dict(samples_per_cycle=[64,128,256], dt=tidal_dt, error=tidal_errors,
                              observed_order=tidal_orders, default_peak_strain=float(np.max(np.linalg.norm(wave.strain,axis=1))),
                              default_duration=float(wave.time[-1]), default_samples=len(wave.time),
                              default_relative_response_error=response_error),
                   schwarzschild_self_convergence=dict(rms_differences=[e1,e2], ratio=e1/e2, order=self_order),
                   boundary_sensitivity=boundary)
    (THESIS/'validation_results.json').write_text(json.dumps(results,indent=2)+'\n')
    (THESIS/'results_metadata.tex').write_text(
        rf'\newcommand{{\SourceCommit}}{{\texttt{{{source_commit[:12]}}}}}'+'\n'+
        rf'\newcommand{{\TestCount}}{{{test_count}}}'+'\n'+
        rf'\newcommand{{\TidalErrorPercent}}{{{100*response_error:.3f}}}'+'\n'+
        rf'\newcommand{{\RWOrder}}{{{self_order:.4f}}}'+'\n')
    table = [r'\begin{tabular}{rrrr}',r'\toprule',r'$\Delta r_*$ & RMS error & Reduction factor & Order \\',r'\midrule']
    for i in range(3):
        reduction = '--' if i==0 else f"{free['rms_error'][i-1]/free['rms_error'][i]:.4f}"
        order = '--' if i==0 else f"{free['observed_order'][i-1]:.4f}"
        table.append(f"{free['dx'][i]:.2f} & {scientific(free['rms_error'][i])} & {reduction} & {order}"+r' \\')
    table.extend([r'\bottomrule',r'\end{tabular}'])
    (THESIS/'free_wave_table.tex').write_text('\n'.join(table)+'\n')
    table = [r'\begin{tabular}{rrrr}',r'\toprule',r'Samples/cycle & $\Delta t$ & Max error & Order \\',r'\midrule']
    for i,n in enumerate((64,128,256)):
        order = '--' if i==0 else f'{tidal_orders[i-1]:.4f}'
        table.append(f'{n} & {tidal_dt[i]:.6f} & {scientific(tidal_errors[i])} & {order}'+r' \\')
    table.extend([r'\bottomrule',r'\end{tabular}'])
    (THESIS/'tidal_response_table.tex').write_text('\n'.join(table)+'\n')
    (THESIS/'boundary_metrics.tex').write_text(
        'For the matched-step domain comparison, the early-time RMS difference is '+scientific(boundary['early_rms'])+
        ' for $t/M\\leq150$, and the late-time RMS difference is '+scientific(boundary['late_rms'])+
        ' for $250\\leq t/M\\leq350$. These are differences between two finite-domain calculations, not rigorous error bounds.\n')
    return results


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-commit',default=None)
    parser.add_argument('--skip-tests',action='store_true')
    args=parser.parse_args()
    source=args.source_commit or subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip()
    count=0
    if not args.skip_tests:
        suite=unittest.defaultTestLoader.discover(str(ROOT/'tests'))
        test_run=unittest.TextTestRunner(verbosity=1).run(suite)
        if not test_run.wasSuccessful(): raise SystemExit('Tests failed; thesis not compiled.')
        count=test_run.testsRun
    generate(source,count)
    build=ROOT/'outputs/thesis_build'
    build.mkdir(parents=True,exist_ok=True)
    engine = shutil.which('tectonic') or shutil.which('pdflatex')
    if not engine: raise SystemExit('Install Tectonic or a TeX distribution with pdflatex.')
    if 'tectonic' in Path(engine).name:
        command=[engine,'--keep-logs','--outdir',str(build),'gravitational_wave_mini_thesis_revised.tex']
        passes=1
    else:
        command=[engine,'-interaction=nonstopmode','-halt-on-error',f'-output-directory={build}',
                 'gravitational_wave_mini_thesis_revised.tex']
        passes=3
    for _ in range(passes):
        completed=subprocess.run(command,cwd=THESIS,capture_output=True,text=True)
        if completed.returncode:
            print(completed.stdout[-6000:]); raise SystemExit(completed.returncode)
    destination=THESIS/'gravitational_wave_mini_thesis_revised.pdf'
    shutil.copyfile(build/destination.name,destination)
    print(destination)


if __name__=='__main__':
    main()
