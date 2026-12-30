# MAPK-Harness

A web experiment workspace for **KRAS G12D cellular-activity prediction and conditional MAPK response comparisons**.

The original question is why responses to KRAS-targeted treatment can differ between cells, motivated by pancreatic cancer. The implemented prototype combines a restricted cellular RF predictor, a published MAPK ODE, reduced Gillespie simulation, a virtual population and bounded LLM/tool checks. The RF assay uses **AGS cells**; the project has not reproduced pancreatic-cancer drug responses or established the causes of real cell-to-cell variation.

**Current status:** existing implementation retained; this iteration closed with the drug-to-signal connection unresolved. The app still passes the RF prediction through an **uncalibrated adapter**. Successful execution does not establish that a compound produces the simulated response. Documentation cleanup has not disabled or scientifically validated this connection. No switch to the separately investigated ASP2453 or HeLa models has been adopted. [Scope decision](docs/adr/ADR-014-current-scope-closure.md).

## User workflow

1. **Input:** choose an example or enter a supported SMILES and concentration.
2. **Simulate:** apply the assumed connection and run ODE/Gillespie calculations. Interpret the output as conditional on that connection, not as experimentally validated drug action.
3. **Inspect:** click a virtual cell to open its intracellular signals in the same observation area. Selection pauses playback; returning to the population preserves the selected cell and time. Read instantaneous activity separately from accumulated signal change.

After a result is available, **additional comparison** opens an optional Gemini-assisted request to fix MEK abundance across the population. Opening the panel makes no API call. A plan request uses one call; numerical inputs remain server-controlled and calculation starts after explicit application.

The workspace uses a population→cell drilldown without observation tabs. Input-molecule details are opened beside the SMILES field. The reference assumption stays visible; prediction evidence, harness checks, time curves and numerical settings remain in details. Molecular inspection includes generated 2D/3D structures and a separate representative quantum benchmark. [Interaction checks](study/47-cell-drilldown.md).

## Calculation flow

```mermaid
flowchart LR
    A[Compound SMILES + concentration] --> B[AGS 3h cellular pERK IC50 RF]
    B -. Unvalidated adapter .-> C[Assumed upstream inhibition]
    C --> D[MEK abundance variation: ODE]
    C --> E[Fixed MEK: Gillespie repeats]
    D --> F[AUC reduction and variability comparison]
    E --> F
```

The result panel separates **RF prediction**, the **uncalibrated connection assumption**, and the **conditional simulation output**. Population colors and intracellular maps share the instantaneous ERK-PP/total-ERK scale; displayed cell count, size and positions stay fixed. The population scene represents eight MEK-level ODE calculations, while stochastic repeats remain in the detailed report. [Display mapping and browser checks](study/57-evidence-ui.md).

The ODE population and fixed-MEK stochastic repeats are **two isolated model experiments**. Their standard deviations are not additive causal contributions.

RF predictions, ODE/SSA outputs and execution-contract checks have different evidence. They do not collectively establish end-to-end pharmacological validity.

## Intrinsic and extrinsic variability

Intrinsic variability is represented by stochastic reaction events at fixed initial molecule counts. Extrinsic variability is represented by assumed cell-to-cell MEK abundance differences relative to the modeled reaction system. This does not imply that differences in extracellular environments have been reproduced.

The app supports controlled comparisons **inside the assumed model**. It has not identified the causes or their relative contributions in real cells. Fixing MEK leaves stochastic variability; the separate mixed-versus-fixed comparison did not establish a consistent variance difference. These findings do not establish absence of a biological MEK effect.

This version retains the existing implementation and defers model replacement. [Whole-project overview and completion scope](study/55-project-overview.md).

## Evidence and assumptions

| Part | Basis | Scope |
|---|---|---|
| Cellular RF | 84 same-scaffold compounds, US11453683 / assay10844_2, AGS 3h pERK/GAPDH | Within-series cellular IC50 estimation; no independent external validation |
| ODE | Kholodenko2000, BioModels BIOMD0000000010 | Reduced Mos–MEK–ERK cascade; rates and original reference checked against SBML/COPASI |
| Gillespie | Direct SSA on the specified reduced reaction system | Exact event simulation of that chosen jump process; microscopic reaction noise and molecule-count scale not experimentally validated |
| RF-to-signal connection | Reference multiplier1, slope1 | Explicitly uncalibrated cellular-endpoint-to-upstream mapping |
| Virtual population | MEK-total variation and repeated stochastic runs | Assumed MEK distribution and molecule-count scale |
| Harness | Code checks of inputs, provenance, numerical outputs and preserved comparison conditions | Execution-contract validation |
| Molecular/VQE detail | Representative G12D contact cluster and classical/ideal-statevector comparison | Auxiliary calculation; no quantum advantage, validated binding energy or energy-to-IC50/ODE conversion established |

Reference connection:

```text
drive = 1 / (1 + dose_nM / predicted_cellular_IC50_nM)
```

It assumes that cellular pERK IC50 equals the model's upstream half-inhibition concentration. That relationship has not been experimentally calibrated. The RF endpoint is measured after **3 hours**; the default simulation summarizes **120-minute ERK AUC**. A 50% change in upstream input does not imply a 50% decrease in ERK output.

The measured IC50 comes from a four-parameter concentration-response fit. Without the fitted top and bottom, its midpoint cannot automatically be equated to 50% of untreated signal. A previous 3-hour endpoint inversion found **multiple half-response crossings** in the oscillatory ODE and was rejected; solving for one multiplier does not validate or uniquely identify the connection. [Connection audit](study/41-g12d-bridge.md).

The no-drug reference retains upstream stimulation and may oscillate. Scene colors represent instantaneous activity. AUC reduction summarizes the selected time window. Cell death, tumor shrinkage and patient response are outside the implemented output.

[ODE source audit](study/42-ode-baseline-audit.md) · [Cellular RF evaluation](study/43-cellular-rf.md) · [Connection sensitivity](study/44-bridge-sensitivity.md).

## Evaluated results

- Cellular RF: five shuffled five-fold split seeds, mean R² **0.708**, MAE **0.468 pIC50**, Spearman **0.780**. Repeated evaluations reuse data.
- Neighbor-cluster holdout within the same series: R² **0.647**, MAE **0.539 pIC50**.
- Known examples use held-out predictions; supported new structures use the full84-compound fit. Domain filters are engineering boundaries, not calibrated confidence.
- Exploratory connection sensitivity: multiplier0.1–10 and slope0.5–2. The primary25-point grid retained stochastic variability after fixing MEK. A consistent reduction in total population variance was not established. These ranges are exploratory assumptions, not measured bounds.
- RF error propagation: for the same84 compounds at1,000nM, replacing measured cellular IC50 with held-out RF predictions changed the model's AUC-reduction output by a median **3.06 percentage points**, with a maximum **97.72 points**. Both calculations use the same assumed adapter; this is an input-error propagation test, not comparison with measured ERK AUC. [Results](study/48-rf-error-propagation.md).
- The primary fixed-versus-mixed MEK comparison already used **1× predicted cellular IC50**, not only10nM. The original comparison and one independent seeded repeat both left the variance difference unresolved. This does not establish absence of a MEK effect in real cells. [Closeout evidence](study/51-current-scope-closure.md).

[Main integration and live checks](study/45-cellular-main.md) · [UI organization and verification](study/46-workspace-cleanup.md).

These RF scores are within-series cross-validation results, not external validation. The numerical model checks establish implementation agreement, not AGS-specific dynamics. No measured single-cell response distribution is available to validate the simulated intrinsic/extrinsic variability.

## Engineering behavior

- Server-derived activity; client overrides of IC50 or bridge parameters rejected.
- Unsupported structures rejected before simulation.
- Previous results and follow-up plans invalidated when inputs change.
- Numerical failures and calculation-budget failures reported without partial success.
- Seeded repeatability, conservation checks and downloadable calculation reports.
- Main RF-to-input harness:12 checks. RF-backed MEK follow-up:12 checks. Gemini classifies the supported request; code performs calculations and generates the report.
- The separate CLI harness has model-info and simulation tools, bounded calls, synthetic faults and offline baselines. A live Gemini normal task completed; the guarded four-fault comparison did **not** fully complete because of provider errors and API-call limits. Offline checks are not a live-LLM success rate. [Recorded outcomes](study/38-harness-guards.md).

## Run locally

Development environment: Python3.11. Local datasets and trained model binaries are excluded from Git. A clean checkout requires these artifacts to be prepared before running the main workspace:

- `data/models/g12d-series/model.joblib` — parent series and preserved binding model.
- `data/models/g12d-cellular-series/model.joblib` — main cellular predictor.

```sh
python3.11 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
# After preparing the local model artifacts:
.venv/bin/python -m flask --app backend.main run --host 127.0.0.1 --port 5051
```

Open [the experiment workspace](http://127.0.0.1:5051/stochastic).

`requirements.txt` covers the workspace and the test suite only. Rebuilding models, running the notebooks or reproducing the separate studies needs the research extras as well:

```sh
.venv/bin/python -m pip install -r requirements-research.txt
```

To rebuild the models, first prepare the audited binding and cellular tables in `data/processed/v4_candidate/`; see the [source audit](study/11-source-audit.md). Then run:

```sh
.venv/bin/python -m notebooks.56_g12d_series
.venv/bin/python -m notebooks.57_g12d_cellular_rf
```

Basic prediction and simulation run without an LLM key. Optional Gemini configuration is documented in [harness/README.md](harness/README.md) and [.env.example](.env.example). Keep API keys in the local `.env` file.

## Verify

```sh
.venv/bin/python -m unittest discover -s tests -v
node --test tests/frontend_*.test.cjs
```

The test suite uses local model/data artifacts, including preserved research models. Live Gemini calls are not required. Numerical implementation checks and input/output tests are separate from biological validation.

The commands above are reproduction instructions, not a claim that the entire suite or live browser/API checks were rerun during this documentation-only closeout. Prior execution evidence retains its original scope and date.

## Molecular and quantum detail

A representative KRAS G12D–MRTX1133 structure, PDB7RPZ, supports a small18-atom capped contact benchmark. Classical active-space and ideal VQE/statevector calculations are compared on the same Hamiltonian. The selected cluster, protonation and active space remain approximations. Electronic energies do not supply RF predictions or signaling parameters. [Reproduction and limits](experiments/g12d/README.md).

## Preserved research and decisions

Earlier models, data audits and design decisions remain available:

- Previous100-compound binding RF: `POST /api/archive/series/predict`.
- Earlier pooled v3 predictor: `/archive/predict`, `POST /api/archive/predict`.
- Earlier Sotorasib G12C work: [experiments/sotorasib](experiments/sotorasib/); saved API at `GET /api/archive/molecular/sotorasib`.
- [Study index](study/README.md), [decision records](docs/adr/), [development log](docs/DEVELOPMENT_LOG.md).
- [README before this cleanup](docs/archive/readme-before-workspace-cleanup.md): preserved historical descriptions and reproduction instructions.
- [README before scope closure](docs/archive/readme-before-scope-closure.md): snapshot before this evidence/limitations update.
- [ASP2453 feasibility](study/49-drug-response-feasibility.md) and [HeLa experimental reproduction](study/50-hela-mapk-reproduction.md): separate investigations, not adopted replacements for the main application.

The root README describes the retained prototype, not completion of the original biological objective. Earlier decisions and negative results remain intact. [Implemented/checked/unresolved inventory](study/51-current-scope-closure.md) · [Bounded follow-up for the existing connection](study/52-existing-bridge-followup.md).
