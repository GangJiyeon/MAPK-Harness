# MAPK-Harness

> **Why do pancreatic cancer cells respond differently to KRAS G12D inhibitors, even when they carry the same mutation and receive the same drug exposure?**

MAPK-Harness studies variation in drug response at two levels.

- **Genetic variation.** How does the activity of the same compound differ across KRAS variants and wild-type KRAS?
- **Non-genetic variation.** With KRAS genotype and drug exposure held constant, how much of the difference in ERK suppression can variation in signaling protein abundance explain?

The engineering question is how reliably an LLM agent can use molecular and
simulation tools to select compounds, trace the evidence behind each choice
and detect faulty results under a fixed evaluation budget.

## Project structure

| Stage | Research question | Method |
|---|---|---|
| 1. Molecular activity | How strongly does a compound inhibit KRAS G12D in biochemical assays? | SMILES, Random Forest and graph convolutional networks |
| 2. MAPK signaling | How does a given level of inhibition change ERK phosphorylation over time? | Ordinary differential equations (ODEs) |
| 3. Virtual cell populations | How does the response vary among cells with different protein abundances? | Paired treated and untreated simulations |
| 4. Sensitivity and validation | Which proteins most influence the magnitude and duration of ERK suppression? | Sensitivity analysis, conservation and numerical stability checks |
| 5. LLM agent harness | How reliably can an agent identify selective candidates and detect tool failures? | Equal-budget search comparisons and fault injection |

**Scope of the results.** The experiments below cover stage 1 and a separate
G12D–wild-type selectivity analysis. Translating biochemical potency into MAPK
inhibition requires assumptions about drug exposure and mechanism. No cellular
simulation or agent evaluation results are reported here.

**Quantum chemistry** is a separate molecular-scale research question. How
closely can a variational quantum eigensolver (VQE) reproduce a classical
reference energy for H₂ or LiH at the same geometry and basis set?

## Molecular activity and selectivity

The local Flask app estimates G12D biochemical pIC50 from SMILES and converts
it to IC50 in nM. It displays training-set similarity, known input collisions
and interactive 2D and 3D molecular views.

[Evaluation results](#results) · [Run locally](#reproduce) · [Decision log](docs/DEVELOPMENT_LOG.md) · [Study notes](study/README.md)

## Data

[BindingDB release 202611](docs/adr/ADR-000-data-availability.md) provided
3,243,660 measurements. The extraction retained 30,278 KRAS target records.
The G12D filter excluded complexes, required an exact positive IC50 and
retained pIC50 ≤ 10, leaving 3,881 measurements for assay review.

### Reviewed datasets (v2)

The original classifier matched `perk` inside `PerkinElmer`, assigning some
biochemical assays to the cellular group. The [assay review](study/01-assay-review.md)
introduced word boundaries and assay-specific rules. Records with conflicting
variant annotations, covalent labeling or unresolved mechanisms were excluded
from training.

| Dataset | Measurements | Aggregated rows | Scaffolds | Patents | Mean pIC50 |
|---|---:|---:|---:|---:|---:|
| Binding | 1,484 | 1,221 | 421 | 8 | 7.41 |
| Nucleotide exchange | 483 | 414 | 163 | 9 | 8.49 |
| **Biochemical (binding + exchange)** | **1,967** | **1,635** | **583** | **17** | **7.68** |
| Cellular | 444 | 437 | 97 | 1 | 7.07 |
| Mixed (biochemical + cellular) | 2,411 | 2,072 | 585 | 18 | 7.55 |

[Dataset construction](notebooks/08_build_datasets.py) takes the median pIC50
within each combination of ligand InChIKey, SMILES, patent, assay class and
assay ID. The biochemical training table contains 1,634 distinct canonical
structures. Its target mixes two assay mechanisms, with no assay ID as input.

### G12D–WT selectivity

The [selectivity analysis](notebooks/14_mutation_pipeline.py) pairs median
exchange-assay measurements by InChIKey for 120 compounds.

```text
selectivity = pIC50(G12D) − pIC50(WT)
range −1.55 to 2.42, median 1.43, sample SD 0.76, 3 negative values
```

The Pearson correlation between G12D potency and selectivity was 0.041.
The two top-five lists had no compounds in common. The current predictor
estimates G12D potency only. WT activity requires separate evidence.

## Results

### RF G and GCN on v2

The [nested evaluation](study/01-nested-g.md) grouped rows by Murcko scaffold.
Each outer fold held out 327 rows. Three inner folds selected among four RF
settings or chose the training epoch for one GCN architecture. Both models
used the same outer test rows. The table reports means across five folds.

| Model | R² | MAE | RMSE | Spearman ρ | Precision@10 | Recall@10 | EF@10 |
|---|---:|---:|---:|---:|---:|---:|---:|
| RF G | 0.628 | 0.575 | 0.777 | 0.788 | 76% | 22.4% | 7.32 |
| GCN | 0.565 | 0.653 | 0.843 | 0.752 | 52% | 15.4% | 5.04 |

MAE and RMSE use pIC50 units. Each fold defined hits by measured pIC50 at
or above the 33rd-highest value, including ties (33–37 rows). RF G recovered
7.6 hits per ten selections on average. EF compares the hit rate with random
selection. The app reads the saved [regression](study/02-compare.csv) and
[ranking](study/02-ranking.csv) results for K = 10 and 33.

RF G achieved higher R² in all five folds and was selected for the app.
Its 4,102 features combine 2,048 chiral Morgan bits at radius 2, 2,048
stereo-specific features through radius 5 and six molecular descriptors.
[Final training](molbind/train.py) used all 1,635 rows, 300 trees,
`max_features=0.1`, `min_samples_leaf=1` and seed 42. The reported metrics
come from held-out predictions, separate from this full-data fit.

### Earlier experiments

The original 652-row biochemical baseline averaged R² 0.392 on shuffled
scaffold splits and 0.600 on random splits across five seeds. The [RF experiments](study/01-experiment.md)
explored fingerprint size, stereochemistry and tree settings. Both the data
and evaluation protocol changed before the v2 comparison. On shared evaluation
rows, fixed model F scored 0.5200 with v1 and 0.5216 with v2 training data.
See the [matched comparison](study/01-assay-review.md) for the split details.

## Limitations

- Scaffold separation allows shared patent sources. The [external data audit](study/01-external.md)
  identified overlap with existing KRAS data. Independent external validation
  and patent-held-out evaluation remain open.
- [Four stereoisomer pairs](study/01-stereo-audit.md) still produce identical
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
```

### Train and run the app

```bash
python -m molbind.train
python -m unittest discover -s tests -v
python -m backend.main
```

Training writes `model_g.joblib` and `model_g.json` under `data/processed/v2/`.
With a trusted local model already present, start with the last command.
Open [the Flask app](http://127.0.0.1:5050/). Flask serves the UI directly.
The separate Vite starter in `frontend/` is unused.

Both POST endpoints accept JSON with a single `smiles` string.

| Endpoint | Output |
|---|---|
| `/api/predict` | pIC50, IC50 in nM, canonical SMILES, training membership, similarity, stereo collision flag and model ID |
| `/api/conformer` | Elements, coordinates, bonds and generation method |

The [viewer](study/01-serving.md) supports rotation, zoom, hydrogen display
and reset. RDKit generates one possible conformer with ETKDGv3 and attempts
MMFF94 optimization when parameters are available. This structure is for
display only. It does not establish a protein-bound pose. The app falls back
to 2D when 3D generation is unavailable.

### Rebuild the analysis tables

After dataset preparation, run the selectivity analysis independently.
Run scripts 26–28 in order to regenerate the comparison tables. Script 26
expects the reviewed 1,635-row snapshot. Scripts 27 and 28 reuse saved
outer-fold predictions and update the corresponding results in `study/`.

```bash
python notebooks/14_mutation_pipeline.py
python notebooks/26_nested_g.py
python notebooks/27_gcn_compare.py
python notebooks/28_rank.py
```

The [external overlap audit](notebooks/22_external_overlap.py) requires a
separate local JSON snapshot in `data/extcheck/`. It is optional for training
and serving. See the [study index](study/README.md) for earlier experiments.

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
