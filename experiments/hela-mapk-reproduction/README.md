# HeLa RAF–MEK–ERK experimental reproduction

Independent research experiment. No backend, RF, existing ODE/SSA, frontend or harness implementation changes.

## Sources

- Fiedler et al. (2016), *Tailored parameter optimization methods for ordinary differential equation models with steady-state constraints*, DOI: https://doi.org/10.1186/s12918-016-0319-7
- PEtab benchmark source: https://github.com/PEtab-dev/petab-benchmark-problems/tree/49900951a5594a757ad5e651684c7f0a59272881/problems/Fiedler_BMCSystBiol2016/v1
- Original experimental CSVs: https://pmc-oa-opendata.s3.amazonaws.com/PMC4994295.1/12918_2016_319_MOESM2_ESM.zip
- Benchmark license: `benchmark-LICENSE`. Original article and its supplementary data: CC BY 4.0; attribution retained above.

## Scope

HeLa cells synchronized using aphidicolin, followed by release. Control, 5 uM Sorafenib and 30 uM U0126 (source identifier `UO126`), 0–10 h. Six species and six reactions; time-dependent upstream activation and ERK-to-RAF feedback. Relative Western blot signals, not survival or clinical efficacy. The kinase inhibition equations are reduced effective descriptions, not full microscopic binding kinetics.

Published benchmark nominal kinetic, blot-scale and noise parameters are used unchanged. No optimization is performed. These parameters were fitted using the supplied measurements: this is reproduction of a fitted experiment, not independent prediction. Estimates near parameter bounds and unknown absolute molecule counts remain limitations.

## Reproduce

Use a separate Python 3.11 environment with `requirements.txt`. Run from any directory:

```sh
python run_check.py
python verify_and_plot.py
```

When invoked outside this directory, use the full script paths. The first script executes all conditions, aligns measurement and reference rows by condition/observable/time/blot, and exports `comparison.csv`, `curves.json` and `result.json`. The second compares against an independent SciPy solver and plots the measured signals and rerun trajectories.

Four t=0 Sorafenib entries in the benchmark originate from the corresponding pretreatment blot columns in the original control CSV; no post-drug values have been invented. All 72 measurement values match the original CSVs exactly; `provenance.json` records the matches.

Plot scaling divides each blot by its saved fitted observation scale, then by the control model peak. This allows comparison between gels but is not an absolute measured phosphorylation percentage. Per-condition R2 values, including negative values, are preserved in `result.json`; overall fit statistics must not conceal condition-specific failures.

This experiment does not establish accuracy at unmeasured concentrations, new drugs, other cell lines, single-cell variability or cell death. No mapping from the existing G12D RF is supplied or implied.
