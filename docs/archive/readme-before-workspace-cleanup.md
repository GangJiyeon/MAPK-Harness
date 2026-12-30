# README 정리 전 기록

현재 실행법은 [루트 README](../../README.md) 참조. 아래 내용은 정리 전 문서의 보존본이며 과거 v3·현재 세포 모델 설명이 함께 포함된 당시 상태. 현재 경로·동작의 기준으로 사용하지 않는 이력.

---

# MAPK-Harness

> **How can MAPK responses vary under the same assumed drug exposure?**

A bounded KRAS **G12D** workflow: **compound SMILES + concentration → restricted AGS3h cellular pERK IC50 RF → explicit assumed bridge → ODE/Gillespie and virtual-population response**.

Open [the experiment workspace](http://127.0.0.1:5051/stochastic). The main screen accepts one assay's chemical series. Unsupported scaffolds, descriptor ranges, charge states and unresolved known sample representations are rejected before simulation. RF IC50 is derived on the server; it cannot be supplied as a hidden client override. Molecular, population and intracellular views share the current experiment.

## Current model and scope

- US11453683 / assay10844_2 **cellular** endpoint: AGS, 3h exposure, pERK/GAPDH, same-scaffold **84 compounds**. Distinguished from binding rows sharing the assay identifier.
- Fixed RF, five shuffled five-fold split seeds: mean R² **0.708**, MAE **0.468 pIC50**, Spearman **0.780**. Neighbor-cluster holdout R²0.647, MAE0.539. Exploratory **within-series** evaluations, not independent external validation.
- Known examples display held-out predictions; supported new structures use the84-compound fit. Domain filters are engineering limits, not calibrated confidence.
- **Cellular pERK IC50 → upstream inhibition remains assumed.** Server-owned reference multiplier1 and slope1, explicitly labeled uncalibrated. The unchanged Mos–MEK–ERK model has no explicit KRAS/RAF binding. Its default120min AUC is not the RF's3h experimental endpoint, cell death or clinical efficacy.
- Optional natural-language MEK-fixed follow-up: Gemini classifies the supported request once; code preserves numerical conditions, cellular prediction and bridge metadata. Main hand-off12 checks and RF-backed follow-up10 checks validate execution contracts.

[Main integration and live checks](../../study/45-cellular-main.md) · [ADR-012](../../docs/adr/ADR-012-cellular-main.md). Earlier100-compound binding model preserved at `/api/archive/series/predict`; older decisions remain in [ADR-009](../../docs/adr/ADR-009-g12d-series.md).

## Evidence and assumptions

The existing84-compound cellular RF is now the main predictor, through an explicit bridge; neither RF was retrained. The predictor still returns a named cellular endpoint and no generic upstream IC50 alias. [RF evaluation](../../study/43-cellular-rf.md). Multiplier0.1–10 and slope0.5–2 were explored as assumptions, not measured bounds: persistence of stochastic variability after fixing MEK survived the primary grid, while a consistent reduction in total population variance was not established. [Sensitivity and limitations](../../study/44-bridge-sensitivity.md).

The zero-drug reference retains upstream stimulation and can oscillate. Scene colors show instantaneous activity; the summary compares AUC over the selected window. Neither is the measured3h pERK IC50.

## Molecular benchmark

A representative **G12D–MRTX1133** structure (RCSB7RPZ) matches the selected scaffold. A deliberately small18-atom capped local contact model was tested with RHF, CASCI and ideal VQE; Qiskit statevector checks agree in the same active space. This is not a full-ligand/protein calculation, binding energy, affinity estimate or quantum advantage. It does not supply RF or MAPK parameters. [Reproduction and limits](../../experiments/g12d/README.md).

## Run the bounded workflow

With the audited local candidate table available:

```sh
.venv/bin/python -m notebooks.56_g12d_series
.venv/bin/python -m notebooks.57_g12d_cellular_rf
.venv/bin/python -m flask --app backend.main run --host 127.0.0.1 --port 5051
```

Model files and raw data are local artifacts excluded from Git. Gemini is optional and requires a local server-side key; baseline prediction and simulation do not call an LLM. [Harness setup](../../harness/README.md).

## Preserved earlier research

The sections below describe the **earlier pooled v3 G12D predictor**, not the current84-compound cellular model. Its UI/API are preserved at `/archive/predict` and `/api/archive/predict`. Previous Sotorasib G12C work remains in `experiments/sotorasib/` and its decision history; it is not shown as G12D evidence.

## Molecular activity and selectivity

The local Flask app estimates G12D biochemical pIC50 from SMILES and converts
it to IC50 in nM. It displays training-set similarity, known input collisions
and interactive 2D and 3D molecular views.

[Evaluation results](#results) · [Run locally](#reproduce) · [Decision log](../../docs/DEVELOPMENT_LOG.md) · [Study notes](../../study/README.md)

## Data

[BindingDB release 202611](../../docs/adr/ADR-000-data-availability.md) provided
3,243,660 measurements. The extraction retained 30,278 KRAS target records.
The G12D filter excluded complexes, required an exact positive IC50 and
retained pIC50 ≤ 10, leaving 3,881 measurements for assay review.

### Reviewed datasets (v3)

The [patent audit and v3 rebuild](../../study/07-v3.md) separated binding and cellular
measurements within two source assay IDs. The app uses RF G trained on v3.
[Earlier v2 results](../../study/02-gcn.md) used different targets and test folds.

The original classifier matched `perk` inside `PerkinElmer`, assigning some
biochemical assays to the cellular group. The [assay review](../../study/01-assay-review.md)
introduced word boundaries and assay-specific rules. Records with conflicting
variant annotations, covalent labeling or unresolved mechanisms were excluded
from training.

| Dataset | Measurements | Aggregated rows | Scaffolds | Patents | Mean pIC50 |
|---|---:|---:|---:|---:|---:|
| Binding | 1,280 | 1,245 | 422 | 9 | 7.59 |
| Nucleotide exchange | 483 | 414 | 163 | 9 | 8.49 |
| **Biochemical (binding + exchange)** | **1,763** | **1,659** | **584** | **18** | **7.81** |
| Cellular | 233 | 228 | 44 | 1 | 5.91 |
| Mixed (biochemical + cellular) | 1,996 | 1,887 | 585 | 18 | 7.58 |

[Dataset construction](../../notebooks/33_build_v3.py) takes the median pIC50
within each combination of ligand InChIKey, SMILES, patent, assay class and
assay ID. The biochemical training table contains 1,658 distinct canonical
structures. Its target mixes two assay mechanisms, with no assay ID as input.

### G12D–WT selectivity

The [selectivity analysis](../../notebooks/14_mutation_pipeline.py) pairs median
exchange-assay measurements by InChIKey for 120 compounds.

```text
selectivity = pIC50(G12D) − pIC50(WT)
range −1.55 to 2.42, median 1.43, sample SD 0.76, 3 negative values
```

The Pearson correlation between G12D potency and selectivity was 0.041.
The two top-five lists had no compounds in common. The current predictor
estimates G12D potency only. WT activity requires separate evidence.

## Results

### RF G and GCN on v3

The [nested evaluation](../../study/08-validation.md) grouped rows by Murcko scaffold.
Each outer fold held out 331 or 332 rows. Three inner folds selected among four RF
settings or chose the training epoch for one GCN architecture. Both models
used the same outer test rows. The table reports means across five folds.

| Model | R² | MAE | RMSE | Spearman ρ | Precision@10 | Recall@10 | EF@10 |
|---|---:|---:|---:|---:|---:|---:|---:|
| RF G | 0.546 | 0.640 | 0.845 | 0.739 | 74% | 21.5% | 7.15 |
| GCN | 0.467 | 0.708 | 0.919 | 0.680 | 62% | 18.2% | 6.02 |

MAE and RMSE use pIC50 units. Each fold defined hits by measured pIC50 at
or above the 33rd-highest value, including ties (33–36 rows). RF G recovered
7.4 hits per ten selections on average. EF compares the hit rate with random
selection. The app reads the saved [regression](../../study/08-compare.csv) and
[ranking](../../study/08-ranking.csv) results for K = 10 and 33.

RF G achieved higher R² in all five folds and was selected for the app.
Its 4,102 features combine 2,048 chiral Morgan bits at radius 2, 2,048
stereo-specific features through radius 5 and six molecular descriptors.
[Final training](../../molbind/train.py) used all 1,659 rows, 300 trees,
`max_features=0.1`, `min_samples_leaf=1` and seed 42. The reported metrics
come from held-out predictions, separate from this full-data fit.

### Earlier experiments

The original 652-row biochemical baseline averaged R² 0.392 on shuffled
scaffold splits and 0.600 on random splits across five seeds. The [RF experiments](../../study/01-experiment.md)
explored fingerprint size, stereochemistry and tree settings. Both the data
and evaluation protocol changed before the v2 comparison. On shared evaluation
rows, fixed model F scored 0.5200 with v1 and 0.5216 with v2 training data.
See the [matched comparison](../../study/01-assay-review.md) for the split details.

## Limitations

- Scaffold separation allows shared patent sources. The [external data audit](../../study/01-external.md)
  identified overlap with existing KRAS data. In a [fixed RF diagnostic](../../study/08-diagnostics.csv),
  mean R² was 0.549 with scaffold splits and 0.087 with patent groups held out.
  Independent external validation remains open.
- [Four stereoisomer pairs](../../study/01-stereo-audit.md) still produce identical
  RF inputs. Examples 325 and 326 differ 24.75-fold in measured IC50.
- Maximum Tanimoto similarity describes structural proximity. Individual
  prediction errors have yet to be calibrated against similarity.
- Biochemical potency alone cannot establish cellular ERK suppression,
  patient response or clinical safety.

## Reproduce

### Prepare the local data

Run from the repository root. The development environment used Python 3.11.14.
Raw data, processed tables and trained weights are excluded from Git.
Place the three extracted BindingDB 202611 files in `data/raw/` with these names:

- `BindingDB_All.tsv`
- `BindingDB_rsid_eaids.tsv`
- `BindingDB_Assays.tsv`

```bash
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
mkdir -p data/processed
python notebooks/02_extract_kras.py
python notebooks/03_classify.py
python notebooks/05_patent_check.py
python notebooks/06_assay_join.py
python notebooks/07_assay_classify.py
python notebooks/08_build_datasets.py
mkdir -p data/raw/patents
for id in US11453683B1 US20230279025A1; do
  curl -fsSL "https://patents.google.com/patent/$id/en" -o "data/raw/patents/$id.html"
done
python notebooks/33_build_v3.py
python notebooks/34_check_v3.py
```

### Train and run the app

```bash
python -m molbind.train
python -m unittest discover -s tests -v
python -m backend.main
```

Training writes `model_g.joblib` and `model_g.json` under `data/processed/v3/`.
Training uses the saved [outer selections](../../study/08-g-outer.csv).
With a trusted local model already present, start with the last command.
Set `MAPK_DATA_VERSION=v2` to use the previous artifact and metrics.
Open [the main simulator](http://127.0.0.1:5050/stochastic); the earlier predictor remains at `/`. Flask serves the UI directly.
The separate Vite starter in `frontend/` is unused.

The prediction and conformer POST endpoints accept JSON with a single `smiles` string.

| Endpoint | Output |
|---|---|
| `/api/predict` | pIC50, IC50 in nM, canonical SMILES, training membership, similarity, stereo collision flag and model ID |
| `/api/conformer` | Elements, coordinates, bonds and generation method |
| `GET /api/molecular/sotorasib` | Saved 77-atom structure, classical/VQE results, assumptions and source commits; no live calculation |

The [viewer](../../study/01-serving.md) supports rotation, zoom, hydrogen display
and reset. RDKit generates one possible conformer with ETKDGv3 and attempts
MMFF94 optimization when parameters are available. This structure is for
display only. It does not establish a protein-bound pose. The app falls back
to 2D when 3D generation is unavailable.

### Verify the MAPK simulation

Run `python -m notebooks.29_reference` from the repository root to compare the
SciPy implementation against COPASI using the [BioModels SBML file](../../data/models/BIOMD0000000010.xml).
This check runs independently of the trained RF. Across 1,441 samples and
eight states the observed maximum absolute error was below 0.000001 nM.

`POST /api/simulate` accepts, for example, `{"dose_nM":10,"ic50_nM":10,"mek_scale":1}`.
It returns paired ERK-PP time courses sampled every five seconds over two hours,
peak values and times, and the relative reduction in integrated activity.

### Rebuild the analysis tables

After dataset preparation, run the selectivity analysis independently.
Run scripts 26–28 in order to regenerate the comparison tables. Script 26
expects the reviewed 1,659-row snapshot. Scripts 27 and 28 reuse saved
outer-fold predictions and update the corresponding results in `study/`.

```bash
python notebooks/14_mutation_pipeline.py
python notebooks/26_nested_g.py --version v3
python notebooks/27_gcn_compare.py --version v3
python notebooks/28_rank.py --version v3
python -m notebooks.35_v3_diagnostics
python notebooks/36_v3_pairs.py
python notebooks/37_v3_oof_check.py
```

The [external overlap audit](../../notebooks/22_external_overlap.py) requires a
separate local JSON snapshot in `data/extcheck/`. It is optional for training
and serving. See the [study index](../../study/README.md) for earlier experiments.

## Research background

Two studies motivate the question about non-genetic variation. [Filippi et al.](https://pubmed.ncbi.nlm.nih.gov/27264188/)
examined sources of variability in MEK–ERK signaling. A [study of heterogeneous EGF responses](https://pmc.ncbi.nlm.nih.gov/articles/PMC5130170/)
examined differences in protein abundance. Their experimental settings differ
from KRAS G12D inhibition in pancreatic cancer.

## Citation

Gilson MK, Liu T, Baitaluk M, Nicola G, Hwang L, Chong J. BindingDB in 2015: A
public database for medicinal chemistry, computational chemistry and systems
pharmacology. *Nucleic Acids Research* 44:D1045–D1053.
doi:[10.1093/nar/gkv1072](https://doi.org/10.1093/nar/gkv1072)
