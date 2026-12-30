# MAPK-Harness

A web experiment workspace for exploring **why MAPK responses can differ under the same assumed drug exposure**.

Enter a supported KRAS G12D compound and concentration, run the simulation, and compare changes in ERK signaling. The project combines a cellular-activity predictor with a published signaling model and stochastic simulation. Experimental evidence, numerical checks and modeling assumptions are recorded separately.

## User workflow

1. **Input:** choose an example or enter a supported SMILES and concentration.
2. **Simulate:** apply the reference connection and run ODE/Gillespie calculations.
3. **Inspect:** click a virtual cell to open its intracellular signals in the same observation area. Selection pauses playback; returning to the population preserves the selected cell and time. Read instantaneous activity separately from accumulated signal change.

After a result is available, **additional comparison** opens an optional Gemini-assisted request to fix MEK abundance across the population. Opening the panel makes no API call. A plan request uses one call; numerical inputs remain server-controlled and calculation starts after explicit application.

The workspace uses a population→cell drilldown without observation tabs. Input-molecule details are opened beside the SMILES field. The reference assumption stays visible; prediction evidence, harness checks, time curves and numerical settings remain in details. Molecular inspection includes generated 2D/3D structures and a separate representative quantum benchmark. [Interaction checks](study/47-cell-drilldown.md).

## Calculation flow

```mermaid
flowchart LR
    A[Compound SMILES + concentration] --> B[AGS 3h cellular pERK IC50 RF]
    B --> C[Assumed upstream inhibition]
    C --> D[MEK abundance variation: ODE]
    C --> E[Fixed MEK: Gillespie repeats]
    D --> F[AUC reduction and variability comparison]
    E --> F
```

The ODE population and fixed-MEK stochastic repeats are **two isolated model experiments**. Their standard deviations are not additive causal contributions.

## Evidence and assumptions

| Part | Basis | Scope |
|---|---|---|
| Cellular RF | 84 same-scaffold compounds, US11453683 / assay10844_2, AGS 3h pERK/GAPDH | Within-series cellular IC50 estimation; no independent external validation |
| ODE | Kholodenko2000, BioModels BIOMD0000000010 | Reduced Mos–MEK–ERK cascade; rates and original reference checked against SBML/COPASI |
| Gillespie | Direct SSA on the reduced reaction system | Exact simulation of the specified jump model; reduced propensities and system size remain assumptions |
| RF-to-signal connection | Reference multiplier1, slope1 | Explicitly uncalibrated cellular-endpoint-to-upstream mapping |
| Virtual population | MEK-total variation and repeated stochastic runs | Assumed MEK distribution and molecule-count scale |
| Harness | Code checks of inputs, provenance, numerical outputs and preserved comparison conditions | Execution-contract validation |

Reference connection:

```text
drive = 1 / (1 + dose_nM / predicted_cellular_IC50_nM)
```

It assumes that cellular pERK IC50 equals the model's upstream half-inhibition concentration. That relationship has not been experimentally calibrated. The RF endpoint is measured after **3 hours**; the default simulation summarizes **120-minute ERK AUC**. A 50% change in upstream input does not imply a 50% decrease in ERK output.

The no-drug reference retains upstream stimulation and may oscillate. Scene colors represent instantaneous activity. AUC reduction summarizes the selected time window. Cell death, tumor shrinkage and patient response are outside the implemented output.

[ODE source audit](study/42-ode-baseline-audit.md) · [Cellular RF evaluation](study/43-cellular-rf.md) · [Connection sensitivity](study/44-bridge-sensitivity.md).

## Evaluated results

- Cellular RF: five shuffled five-fold split seeds, mean R² **0.708**, MAE **0.468 pIC50**, Spearman **0.780**. Repeated evaluations reuse data.
- Neighbor-cluster holdout within the same series: R² **0.647**, MAE **0.539 pIC50**.
- Known examples use held-out predictions; supported new structures use the full84-compound fit. Domain filters are engineering boundaries, not calibrated confidence.
- Exploratory connection sensitivity: multiplier0.1–10 and slope0.5–2. The primary25-point grid retained stochastic variability after fixing MEK. A consistent reduction in total population variance was not established. These ranges are exploratory assumptions, not measured bounds.

[Main integration and live checks](study/45-cellular-main.md) · [UI organization and verification](study/46-workspace-cleanup.md).

## Engineering behavior

- Server-derived activity; client overrides of IC50 or bridge parameters rejected.
- Unsupported structures rejected before simulation.
- Previous results and follow-up plans invalidated when inputs change.
- Numerical failures and calculation-budget failures reported without partial success.
- Seeded repeatability, conservation checks and downloadable calculation reports.
- Main RF-to-input harness:12 checks. RF-backed MEK follow-up:10 checks. Gemini classifies the supported request; code performs calculations and generates the report.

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

## Molecular and quantum detail

A representative KRAS G12D–MRTX1133 structure, PDB7RPZ, supports a small18-atom capped contact benchmark. Classical active-space and ideal VQE/statevector calculations are compared on the same Hamiltonian. The selected cluster, protonation and active space remain approximations. Electronic energies do not supply RF predictions or signaling parameters. [Reproduction and limits](experiments/g12d/README.md).

## Preserved research and decisions

Earlier models, data audits and design decisions remain available:

- Previous100-compound binding RF: `POST /api/archive/series/predict`.
- Earlier pooled v3 predictor: `/archive/predict`, `POST /api/archive/predict`.
- Earlier Sotorasib G12C work: [experiments/sotorasib](experiments/sotorasib/); saved API at `GET /api/archive/molecular/sotorasib`.
- [Study index](study/README.md), [decision records](docs/adr/), [development log](docs/DEVELOPMENT_LOG.md).
- [README before this cleanup](docs/archive/readme-before-workspace-cleanup.md): preserved historical descriptions and reproduction instructions.

The root README describes the current workflow. Earlier evaluation results and decisions retain their original context in the linked records.
