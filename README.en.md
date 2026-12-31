# MAPK-Harness

[한국어](README.md) · **English**

A tool for comparing, by computation, why cells carrying the same KRAS G12D mutation respond
differently to the same drug concentration.

KRAS G12D is a common cancer mutation, and ERK is a protein that carries the cell's growth signal.
The tool predicts drug effect from a compound's structure, then computes how much the ERK signal
drops and how much that differs from cell to cell.

Enter a SMILES string and a dose, and it runs
cellular-activity RF → bridge → MAPK ODE and Gillespie SSA to give an ERK response and the
cell-to-cell spread around it.

*The dose-response data needed to calibrate the bridge was not available. Rather than fitting a
multiplier, the bridge is declared uncalibrated and only a range is reported, from a sensitivity grid.*

<img src="docs/architecture.svg" alt="A SMILES string and a dose enter the cellular RF, pass through an uncalibrated bridge into the MAPK ODE and Gillespie SSA, and produce an AUC drop and cell-to-cell spread. Three layers of checking sit below." width="100%">

![ERK activity in eight virtual cells, with and without the drug](docs/screenshot.png)

*Example 1 at 3,000 nM, minute 37. Computed with the uncalibrated bridge; the signal oscillates, so the gap changes over time.*

## Results

**Model performance** — random 5-fold × 5 seeds, averaged.
IC50 is the dose that halves the signal, and pIC50 is −log10(IC50). RF stands for random forest.

| Path | R² | MAE (pIC50) | Spearman |
|---|---:|---:|---:|
| **Direct cellular pERK RF** | **0.708** | **0.468** | 0.780 |
| Binding RF → linear conversion | 0.657 | 0.529 | 0.794 |
| Binding RF → median-ratio conversion | 0.561 | 0.587 | 0.795 |
| Training-set mean | −0.040 | 0.956 | — |

Near-analogue holdout (Butina, 23 clusters, GroupKFold): R² **0.647** · MAE **0.539**

The direct RF leads the conversion paths mainly because stereochemistry gets its own channel.
In the earlier model, four of seven pairs sharing a fingerprint stayed identical out to radius 10,
and Examples 325 and 326 had measured IC50 values 24.75-fold apart with the same prediction.
More bits did not fix it, so 2,048 stereo-only features were split into a separate channel.

**System checks**

| Item | Value |
|---|---|
| ODE vs the original SBML/COPASI | max difference across all states **9.8e-7 nM** |
| Harness `adaptive_rules` | **8/8** passed · fault detection 100% · leakage 0% |
| Baseline `fixed_workflow` | 4/8 passed · detection 50% · leakage 50% |

Both policies are rule-based, not LLM-driven. The real Gemini fault evaluation was **not finished** —
provider 503s and the API budget stopped it, so there is no success rate to quote.

## How it is checked

1. **During computation** — every integration and SSA repeat is checked for finiteness,
   non-negativity, group-total conservation, and integer counts. If any check fails the result is
   discarded. **No partial results, no silent fallbacks.**
2. **At handover** — 12 contract checks confirm that the predicted value is the value the simulator
   received (`rel_tol=1e-12`, `drive` recomputed independently). The follow-up comparison adds 11
   more, which **recompute reported summaries from the raw samples** instead of trusting them.
3. **Tests** — 108 (Python 78 · frontend 30) run in CI on every push.

The allowed field set on input has no IC50, so a client cannot inject an activity value, and
molecules outside the applicability domain get a refusal instead of a number. The contract checks
**hard-code the bridge constants as literals** so that changing the bridge makes them fail rather
than pass quietly.

## Validation scope and limits

| Status | Covers |
|---|---|
| Checked | numerical match with the published model, invariants, reproducibility, cross-validation inside one assay and one scaffold |
| Not checked | external validation on new scaffolds, cell lines, or patients; RF→upstream inhibition mapping; real single-cell distributions; cell death |
| Out of scope | tumour shrinkage, patient response, any drug-efficacy gain from quantum computation, splitting variability into its causes |

The same split appears in the API response: `status`, `scope`, `limitations[]`, `biological_validation`.

The bridge treats a measured cellular IC50 as the model's upstream half-maximal concentration.

- **Different quantities** — the RF endpoint is a 3-hour AGS pERK IC50; the default run summarises a 120-minute ERK AUC
- **Error amplification** — at 1,000 nM, substituting held-out RF predictions for measured IC50 shifts the AUC drop by a median of 3.06 pp and up to 97.72 pp
- **Drugs are indistinguishable** — at the same relative concentration, different drugs give the same `drive` and the same result

| Attempt | Outcome | Decision |
|---|---|---|
| Back out the multiplier from the 3-hour endpoint | the half-maximal point crossed 15 times in an oscillating ODE; a single root neither identifies nor validates the mapping | rejected · [study/41](study/41-g12d-bridge.md) |
| Replace the main model with the HeLa reproduction | the published fit reproduces, but cancer type, drug, and ODE all change and it still does not validate the G12D bridge | kept separately · [study/50](study/50-hela-mapk-reproduction.md) |
| Drop the bridge from the live path | solves nothing and disables the workspace | kept, labelled `assumed_not_calibrated` · [ADR-014](docs/adr/ADR-014-current-scope-closure.md) |

Closing the gap needs raw dose-response curves and time-course pERK for this series, which were not
obtained. The motivating disease is pancreatic cancer, but the cellular data comes from AGS, a
G12D-mutant gastric line, and the ODE is a Mos–MEK–ERK cascade with no explicit KRAS or RAF.

## Run

```sh
python3.11 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m flask --app backend.main run --host 127.0.0.1 --port 5051   # /stochastic
```

```sh
.venv/bin/python -m unittest discover -s tests      # 78. 5 skip without the local pooled v3 model
node --test tests/frontend_*.test.cjs               # 30
.venv/bin/python -m harness.run                     # offline baseline, no API calls
```

Prediction and simulation work without an LLM key. Notebooks and separate research use
`requirements-research.txt`; electronic-structure work uses `experiments/g12d/requirements.txt`.
Optional Gemini setup: [.env.example](.env.example) · [harness/README.md](harness/README.md).

## Layout

| Path | Contents |
|---|---|
| `backend/` | Flask app, ODE, Gillespie SSA, virtual population, bridge, workspace UI |
| `molbind/` | cellular and binding RF predictors, featurisation, out-of-domain refusal |
| `harness/` | contract checks, tool-use evaluation, LLM adapters, offline baselines |
| `notebooks/` | dataset construction, audits, model training and evaluation |
| `experiments/` | G12D contact VQE, HeLa reproduction, topology diagnostics, archived Sotorasib work |
| `docs/`, `study/` | decision records and research notes — **[index](docs/)** |

## References

| Used for | Source |
|---|---|
| MAPK ODE model | Kholodenko, B. N. (2000). Negative feedback and ultrasensitivity can bring about oscillations in the mitogen-activated protein kinase cascades. *Eur. J. Biochem.*, 267(6), 1583–1588. [DOI](https://doi.org/10.1046/j.1432-1327.2000.01197.x) · [BioModels BIOMD0000000010](https://www.ebi.ac.uk/biomodels/BIOMD0000000010) |
| Stochastic simulation (SSA) | Gillespie, D. T. (1977). Exact stochastic simulation of coupled chemical reactions. *J. Phys. Chem.*, 81(25), 2340–2361. [DOI](https://doi.org/10.1021/j100540a008) |
| Cellular pERK IC50 data | Mirati Therapeutics, Array BioPharma. KRas G12D inhibitors. [US11453683B1](https://patents.google.com/patent/US11453683B1/en) |
| MRTX1133 data review | Wang, X. et al. (2022). Identification of MRTX1133, a noncovalent, potent, and selective KRAS<sup>G12D</sup> inhibitor. *J. Med. Chem.*, 65(4), 3123–3133. [DOI](https://doi.org/10.1021/acs.jmedchem.1c01688) |
| Sensitivity analysis method | Saltelli, A., Annoni, P. (2010). How to avoid a perfunctory sensitivity analysis. *Environ. Model. Softw.*, 25(12), 1508–1517. [DOI](https://doi.org/10.1016/j.envsoft.2010.04.012) |
| HeLa model reproduction | Fiedler, A. et al. (2016). Tailored parameter optimization methods for ordinary differential equation models with steady-state constraints. *BMC Syst. Biol.*, 10, 80. [DOI](https://doi.org/10.1186/s12918-016-0319-7) |
