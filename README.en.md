# MAPK-Harness

[한국어](README.md) · **English**

A workspace for asking why cells sharing a KRAS G12D mutation respond differently to the same drug
concentration. It is **not an experimentally validated efficacy predictor**: it is a tool that states
its assumptions and runs controlled comparisons inside them. A restricted random forest estimates
cellular potency, one explicitly uncalibrated adapter turns that into an upstream inhibition, and a
published MAPK ODE plus a Gillespie simulation produce the response and its spread. Every result is
conditional on that adapter. Running successfully does not establish that a compound causes the
simulated response.

<img src="docs/architecture.en.svg" alt="SMILES and dose feed a cellular random forest, pass through an uncalibrated bridge into a MAPK ODE and a Gillespie SSA, and produce an AUC reduction and its spread. Three validation layers sit underneath." width="100%">

## What is and is not established

Four different grades of evidence sit in this repository. They do not add up to end-to-end
pharmacological validity, and the table is the honest summary of the whole project.

| Grade | Covers | Does not cover |
|---|---|---|
| **Implemented** | Input → calculation → visualisation, restricted RF, stochastic repeats, follow-up comparison, error blocking and reporting | Anything about real cells |
| **Numerically checked** | Agreement with the original SBML, independent integration, mass balance, integer counts, reproducibility, input/output contracts | That the model is the right model |
| **Statistically evaluated, within series** | Cross-validation inside one assay and one scaffold | External validation, new scaffolds, new cell lines, patients |
| **Unvalidated** | RF → upstream inhibition mapping, real single-cell distributions, molecule counts, microscopic noise, drug time response, cell death | — |

Out of scope by construction: cell death, tumour shrinkage, patient response, efficacy gains from
quantum computation, and any split of variability into causal shares.

## Results

| Measurement | Value | Scope |
|---|---|---|
| Cellular RF (5 shuffled 5-fold seeds) | R² **0.708** · MAE **0.468** pIC50 · Spearman **0.780** | 84 compounds, one assay and scaffold |
| Same, neighbour-cluster holdout (Butina, 23 clusters) | R² **0.647** · MAE **0.539** | Stress test, still within the series |
| Baseline: training-set mean | R² **−0.040** · MAE 0.956 | — |
| ODE vs original SBML/COPASI | max difference **9.8e-7 nM** | All states |
| Harness `adaptive_rules` / `fixed_workflow` | **8/8** and **4/8** tasks · fault detection 100% / 50% · leakage 0% / 50% | Offline, synthetic workflow tasks |
| Tests | **108** (78 Python · 30 frontend) | Run in CI on every push |

RF scores are within-series cross-validation on reused exploratory data; repeated trials overlap, so
the spread is split sensitivity, not a confidence interval. The offline harness baselines are not
LLM agents. The live Gemini fault evaluation never finished: one task completed, two were cut off by
provider 503s and API budget, so there is no LLM success rate to quote.

## How it is checked

1. **Numerical, during computation** — success, finiteness, nonnegativity and conservation of the
   Mos, MEK and ERK totals on every integration; integer nonnegative counts and per-reaction
   substrates on every SSA repeat. A failure discards the result: no partial results, no fallbacks.
2. **Contract, on hand-off** — 12 checks assert that the served prediction is the one that reached
   the simulator: target, endpoint, assay context, declared provenance, the RF value used to
   `rel_tol=1e-12`, the requested dose, the bridge constants, and `drive` recomputed independently.
   The follow-up comparison adds 11 more, which **recompute the reported mean, SD and percentiles
   from the raw samples** rather than trusting the summary.
3. **Tests** — ODE against the published model, SSA invariants, rejection paths, and frontend state
   handling such as a late response never overwriting edited input.

The contract checks deliberately hard-code the bridge constants instead of importing them, so that
changing the adapter makes them fail rather than silently agree.

## The unresolved part: the bridge

The adapter equates a measured cellular IC50 with the model's upstream half-inhibition
concentration. It has never been calibrated. The RF endpoint is a 3-hour AGS pERK IC50 from a
four-parameter fit; the default run summarises a 120-minute ERK AUC. **These are not the same
quantity**, and without the fitted top and bottom the midpoint cannot be read as 50% of untreated
signal. Replacing measured IC50 with held-out RF predictions at 1,000 nM moved the AUC reduction by
a median of **3.06 percentage points and a maximum of 97.72**. At equal relative concentration, two
different drugs give the same `drive` and the same result: mechanism, uptake, delay and maximum
effect are not separated.

What was tried, and why the current state was adopted instead:

| Attempt | Outcome | Decision |
|---|---|---|
| Invert the 3 h endpoint to solve for a multiplier | The oscillatory ODE crossed the half-response level **15 times**; one root neither validates nor identifies the mapping | Rejected · [study/41](study/41-g12d-bridge.md) |
| Read the sensitivity sweep as a confidence interval | An exploratory grid over multiplier 0.1–10 and slope 0.5–2 is not a pharmacological measurement | Reported as exploratory only · [study/44](study/44-bridge-sensitivity.md) |
| Calibrate on ASP2453 instead | Required a large RTK input change and beat no simple baseline | Not adopted · [study/49](study/49-drug-response-feasibility.md) |
| Switch the main model to the HeLa reproduction | Reproduces a published fit, but changes cancer type, drug, ODE and SSA, and still would not validate the G12D bridge | Kept separate · [study/50](study/50-hela-mapk-reproduction.md) |
| Remove the adapter from the served path | Would disable the workspace without resolving anything | Kept, labelled `assumed_not_calibrated` · [ADR-014](docs/adr/ADR-014-current-scope-closure.md) |

Closing the gap needs raw dose–response curves and time-course pERK for this series, which are not
available. Requirements and acceptance criteria are written up in [study/52](study/52-existing-bridge-followup.md).

## Run

```sh
python3.11 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m flask --app backend.main run --host 127.0.0.1 --port 5051   # /stochastic
```

```sh
.venv/bin/python -m unittest discover -s tests      # 78; 5 skip without the local pooled v3 model
node --test tests/frontend_*.test.cjs               # 30
.venv/bin/python -m harness.run                     # offline baselines, no API calls
```

Prediction and simulation need no LLM key. Notebooks and the separate studies need
`requirements-research.txt`; electronic-structure work uses `experiments/g12d/requirements.txt`.
Optional Gemini settings: [.env.example](.env.example) and [harness/README.md](harness/README.md).

## Layout

| Path | Contents |
|---|---|
| `backend/` | Flask app, ODE, Gillespie SSA, virtual population, the bridge, the workspace UI |
| `molbind/` | Cellular and binding RF predictors, featurisation, domain rejection |
| `harness/` | Contract checks, tool-use evaluation, LLM adapters, offline baselines |
| `notebooks/` | Dataset construction, audits, model training and evaluation |
| `experiments/` | G12D contact VQE, HeLa reproduction, phase diagnostic, preserved Sotorasib work |
| `docs/`, `study/` | Decision records and research notes — **[index](docs/)**, including the preserved earlier models and their archive endpoints |
