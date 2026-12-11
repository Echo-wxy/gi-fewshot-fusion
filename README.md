# gi-fewshot-fusion

Code and result files for two analyses on public gastrointestinal data:

1. **Few-shot recognition of rare lesions in endoscopic images (HyperKvasir).** A zero-initialized residual adapter on frozen DINOv2 features is trained on common classes and evaluated on held-out rare lesion classes in 1-, 5- and 10-shot episodes, with near-duplicate frames kept apart.
2. **Survival prediction from whole-slide image (WSI) tumor tiles, omics and clinical data (TCGA gastric and colorectal cancer).** Nineteen survival models, including conflict-penalized attention (CPA) fusion anchored on a clinical Cox model, are compared with clinical Cox models under nested, repeated cross-validation. The comparison is repeated with three clinical variable sets of increasing completeness, so that the gain from images and omics can be read against how much the clinical baseline already contains.

## Repository layout

```
src/
  download_data.py   resumable download of all public data
  exp1_endo.py       Study 1: feature extraction, near-duplicate grouping, episodic evaluation, figures
  exp2_extract.py    Study 2: tile features with UNI, ResNet50 or Phikon
  exp2_model.py      Study 2: data preparation, encoders, metrics, MSI/hypermutation tile check
  exp2_v2.py         Study 2: final survival protocol (clinical offset, two-stage fusion, diagnostics,
                     clinical variable sets via --clinical basic|extended|minimal)
scripts/
  run_all.sh                 full pipeline
  make_tables.py             main tables from results/
  per_class.py               per-class 5-shot accuracy from the query-level predictions
  plot_*.py                  figures from results/ (plot_clinical_sets.py: gain over the three clinical baselines)
results/
  study1/   summaries, paired differences, splits, near-duplicate clusters, query-level predictions
  study2/   per-setting summaries, contrasts, fold metrics, diagnostics, fusion weights,
            out-of-fold predictions, cohort tables, MSI tile check, median-split survival analysis
    clinical_sets/  summaries and contrasts for the extended and minimal clinical sets, clinical variable
                    counts for all three sets, and contrasts across sets (cross_set_contrasts.csv)
tests/      consistency checks on the result files
data/       data sources and licenses
```

## Quick start (no GPU, no raw data)

```bash
pip install -r requirements.txt
python scripts/make_tables.py
python scripts/per_class.py
python scripts/plot_study1.py
python scripts/plot_contrasts.py
python scripts/plot_fusion_mechanism.py
python scripts/plot_km.py
python scripts/plot_clinical_sets.py
python -m pytest -q tests
```

Figures are written to `figures/`. All commands finish in under a minute on a laptop.

## Full pipeline

Hardware used: one NVIDIA RTX 4070 (12 GB). Total run time is about one day, most of it tile feature extraction and the Study 2 sensitivity runs.

```bash
export GIFS_ROOT=/path/to/workdir        # data, features and results are written here (about 60 GB)
export HF_TOKEN=...                      # Hugging Face token with access to MahmoodLab/UNI
bash scripts/run_all.sh
```

`run_all.sh` runs, in order: data download, Study 1 (`exp1_endo.py all`, then the overlay-masked repeat), tile feature extraction, Study 2 data preparation and MSI tile check (`exp2_model.py prep` and `taskA`), the main survival analysis (`exp2_v2.py`), the runs with the extended and minimal clinical sets and the four sensitivity runs (ResNet50, Phikon, at most 100 tiles, all tiles).

UNI is a gated model: request access on its Hugging Face page before running the extraction step.

## Main results (values computed by `scripts/make_tables.py` from `results/`)

| Analysis | Value |
|---|---|
| Study 1, 5-shot accuracy on five rare lesion classes, episodic adapter | 61.5% |
| Study 1, same setting, SimpleShot | 55.3% |
| Study 2, pooled C-index of the clinical Cox model, gastric / colorectal | 0.649 / 0.687 |
| Study 2, difference Cox+CPA minus clinical Cox, gastric | −0.003 (95% CI −0.036 to 0.033) |
| Study 2, difference Cox+CPA minus clinical Cox, colorectal | 0.018 (95% CI −0.032 to 0.072) |
| Study 2, pooled C-index of the clinical Cox model, minimal / basic / extended set, gastric | 0.523 / 0.649 / 0.666 |
| Study 2, pooled C-index of the clinical Cox model, minimal / basic / extended set, colorectal | 0.631 / 0.687 / 0.739 |
| Study 2, Cox+CPA minus clinical Cox, minimal / basic / extended set, gastric | 0.054 / −0.003 / −0.007 |
| Study 2, Cox+CPA minus clinical Cox, minimal / basic / extended set, colorectal | 0.038 / 0.018 / 0.002 |

## Method names in the result files

| File label | Description |
|---|---|
| `ProtoNet-Head (ours)` | episodically trained residual adapter |
| `NonEpisodic-Head+NC` | same adapter trained with class-balanced cross-entropy |
| `SimpleShot-CL2N`, `NC-L2N`, `LogReg-CL2N` | training-free baselines on the same features |
| `Clinical-Cox` | Cox model on the clinical variable set of the run (default `basic`: age, sex and pathological stage) |
| `Cox+...` | network with the clinical Cox linear predictor as offset |
| `CPA` | conflict-penalized attention fusion |
| `PORPOISE-style`, `MCAT-style` | re-implementations of published architectures in this framework |

## Clinical variable sets

`exp2_v2.py --clinical` selects the clinical covariates used by the clinical Cox model, the clinical offset of the `Cox+` networks, the stacked Cox model and the clinical branch of every fusion model. PORPOISE-style and MCAT-style models use no clinical input.

| Set | Variables | Output folder suffix |
|---|---|---|
| `minimal` | age, sex | `_clinmin` |
| `basic` | age, sex, AJCC overall stage | none |
| `extended` | age, sex, pathological T, N and M, grade, MSI status (MANTIS score > 0.4), radiotherapy, neoadjuvant therapy, histology and site (ICD-O-3) | `_clinext` |

Category levels are defined within each outer training fold; levels with fewer than 10 training patients are merged into `other`, missing values form their own column, and age is imputed with the training median plus a missing-value indicator. Radiotherapy is recorded after diagnosis, so the extended set is a reference that includes treatment information. Fields recorded after baseline (cancer status, new tumor events, disease-free, progression-free and disease-specific survival) are never used. Each run also writes `clinical_variables.csv` (whole-cohort counts) and `clinical_columns_by_fold.csv` (columns used in each fold).

## Changes

- 1.1.1: four sensitivity result files (gastric cancer, at most 100 tiles per patient) carry the CPA label like all other files; no values changed.
- 1.1.0: the conflict-aware fusion layer is renamed conflict-penalized attention (CPA; formerly DCA) in code and result files; clinical variable sets (`--clinical`) added, with results for the extended and minimal sets and contrasts across sets; `scripts/plot_clinical_sets.py` and a table of all models by clinical set in `scripts/make_tables.py`.
- 1.0.0: first release.

## Data

All inputs are public. Sources and licenses are listed in `data/README.md`.

## License

Code: MIT (see `LICENSE`). Result files: CC BY 4.0. Third-party data keep their original licenses.
