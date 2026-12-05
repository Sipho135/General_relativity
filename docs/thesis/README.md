# Mini-thesis

- `gravitational_wave_mini_thesis_revised.pdf`: revised scientific manuscript.
- `gravitational_wave_mini_thesis_revised.tex`: editable LaTeX source.
- `gravitational_wave_mini_thesis.pdf`: original document, preserved unchanged.
- `build_thesis.py`: regenerate numerical figures, tables and the revised PDF.
- `validation_results.json`: measured errors, parameters, code revision and dependency versions.
- `figures/`: generated vector PDF figures used by the manuscript.
- `*_table.tex`, `results_metadata.tex`, `boundary_metrics.tex`: generated LaTeX inputs.

The revision corrects the original polarization signs, coordinate/measurement
interpretation, units and status of the schematic binary animation. It adds
the implemented quadrupole-driven tidal response, Regge–Wheeler solver,
convergence results, a matched-step boundary comparison and reproducibility
instructions. It does not claim to simulate a nonlinear merger or extract
quasinormal frequencies.

## Rebuild

Install the project, plus Tectonic or a TeX distribution with `pdflatex`:

```bash
python -m pip install -e .
python docs/thesis/build_thesis.py
```

Tectonic is preferred when available and manages its TeX resources. Otherwise
the script invokes `pdflatex` three times to resolve citations and references.
The standard packages used in the source include `amsmath`, `graphicx`,
`booktabs`, `tabularx`, `geometry`, `microtype`, `caption`, `fancyhdr`,
`hyperref`, `listings` and Latin Modern fonts.

The build reruns the project's test suite, recomputes scientific plots and
numerical tables, writes a validation manifest, and compiles the PDF.
Use `--source-commit FULL_GIT_HASH` to record an explicit scientific-source
revision. Without it, the current Git HEAD is recorded. This identifier labels
the code used, not an automatic claim that an arbitrary supplied hash was
checked out; build from the matching revision or unchanged scientific code.
The checked-in revision was built from the recorded scientific baseline.
`--skip-tests` is for typesetting iteration and records zero tests run.

Intermediate TeX files are placed in `outputs/thesis_build/`, which Git ignores.
Physical arrays, display magnification, numerical truncation errors and omitted
physical effects are kept distinct in the text. The new boundary experiment
uses identical time samples on both domains, unlike a comparison involving
interpolated time grids.
