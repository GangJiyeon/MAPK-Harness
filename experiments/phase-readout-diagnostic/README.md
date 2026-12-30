# Existing MAPK endpoint: initial-phase averaging diagnostic

Uses the unchanged `backend.ode_model.rates` and original parameters. This is a new observation/initial-state hypothesis, not an AGS-calibrated replacement.

A late untreated cycle is sampled uniformly. Matched treated and untreated populations start from those same states. The endpoint is the ratio of ensemble-mean ERK-PP at175/180/185min. The original single-initial-state endpoint is kept separately. Uniform phase distribution is assumed, not measured. No RF fitting, IC50 inversion, alpha/h estimation, new experimental data or operational change.

From the repository root with the existing NumPy/SciPy environment:

```sh
.venv/bin/python experiments/phase-readout-diagnostic/check_phase.py
.venv/bin/python experiments/phase-readout-diagnostic/refine_phase.py
.venv/bin/python experiments/phase-readout-diagnostic/verify_phase.py
```

`check_phase.py` saves the design before computing the41-point drive grid. `refine_phase.py` checks32/64/128-phase quadrature after the16/32 difference was found material; refinement stops at128 irrespective of the outcome. `verify_phase.py` compares selected vectorized paths with scalar Radau integrations.

Finite-grid monotonicity diagnostics do not prove continuous monotonicity or unique response roots. The grid is different from the earlier study41 concentration grid; crossing counts must not be presented as a direct15-to1 improvement. The original source and earlier negative results are not superseded. The study demonstrates sensitivity to the observation assumptions, not prediction of real drug effects.
