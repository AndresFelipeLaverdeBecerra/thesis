# G6 and M11 — Late Breast Cancer Recurrence Prediction Models

## Overview

G6 (CORE6) and M11 (MIXED11) are transcriptomic-clinical models developed to predict late distant recurrence in estrogen receptor-positive, HER2-negative (ER+/HER2−) breast cancer.

Both models combine the Clinical Treatment Score at 5 years (CTS5) with selected gene expression features using cause-specific Cox proportional hazards regression. They focus on distant recurrence between years 5 and 10 among patients eligible at the five-year landmark.

This implementation provides frozen model parameters and reproducible inference without requiring additional training.

**These models are intended exclusively for research purposes and have not been clinically validated.**

## Development Cohort

The models were developed using clinical and transcriptomic data from the Molecular Taxonomy of Breast Cancer International Consortium (METABRIC).

The development cohort comprised:

- 838 patients with ER+/HER2− breast cancer.
- 80 distant recurrence events.
- 93 competing deaths.
- 665 censored observations.

Both models use ridge regularization (λ = 0.02) for molecular features, while CTS5 remains unpenalized.

## Model Architecture

### G6 — CORE6

G6 combines CTS5 with six gene expression features:

| Gene | Transformation |
|---|---|
| RASA1 | Linear |
| RDH10 | Linear |
| SMC4 | Linear |
| GATA2 | Exponential |
| PREX1 | Exponential |
| ALDH1A3 | Linear |

### M11 — MIXED11

M11 extends G6 by incorporating additional gene expression features and pairwise expression ratios.

| Additional feature | Transformation |
|---|---|
| ITGA9 | Exponential |
| GRB7 | Linear |
| FOXO1 | Linear |
| ERBB2 / GRB7 | Ratio |
| PPARG / FOXO1 | Ratio |

M11 contains nine individual gene expression features and two gene expression ratios, in addition to CTS5.

## Mathematical Formulation

For a gene `g` with expression `x_g` and frozen reference median `m_g`, the exponential transformation is defined as:

```
a_g = 2^(x_g - m_g)
```

Three types of molecular features are considered:

- **Linear:** `f_g = x_g`
- **Exponential:** `f_g = a_g`
- **Ratio:** `f_(g,h) = a_g / a_h`

Each molecular feature is standardized using its frozen reference mean and population standard deviation.

The molecular score is calculated as:

```
Molecular score = Σ β_j × (f_j - μ_j) / σ_j
```

The combined clinical-transcriptomic recurrence predictor is:

```
Risk score = β_c × (CTS5 - μ_c) + Molecular score
```

Where:

- `β_c` is the clinical regression coefficient.
- `β_j` is the regression coefficient of molecular feature `j`.
- `μ_c` is the reference CTS5 mean.
- `μ_j` is the reference mean of molecular feature `j`.
- `σ_j` is the reference population standard deviation of molecular feature `j`.

All coefficients and reference statistics are frozen and provided in `models/FROZEN_MODELS.json`.

The clinical coefficient is expressed on the original CTS5 scale and therefore requires no additional standardization.

A separate cause-specific linear predictor for competing mortality is also available:

```
Death score = death_clinical_beta × CTS5
```

These predictors represent relative risk on the log-hazard scale rather than absolute event probabilities.

## Internal Performance

| Model | Molecular features | AUC | Brier score |
|---|---:|---:|---:|
| G6 | 6 | 0.749082 | 0.084335 |
| M11 | 11 | 0.764133 | 0.081826 |

Performance was evaluated using five-fold cross-validation within the development cohort.

These results are exploratory. Molecular features were selected following retrospective exploration of METABRIC, meaning that the reported performance may be affected by selection bias and should not be interpreted as independent validation.

## Repository Structure

```
├── README.md
├── predict.py
├── models/
│   ├── FROZEN_MODELS.json
│   ├── FROZEN_MODELS.sha256
│   ├── gene_symbols.json
│   └── historical_metrics.json
├── examples/
│   └── synthetic.csv
└── tests/
    └── test_predict.py
```

## Requirements

- Python 3.8 or later.
- No external Python dependencies.

## Usage

### G6 inference

```bash
python predict.py --model G6 --input examples/synthetic.csv --output g6_scores.csv
```

### M11 inference

```bash
python predict.py --model M11 --input examples/synthetic.csv --output m11_scores.csv
```

### Input Data

The input must be a CSV file containing:

- One row per patient or biological sample.
- A previously calculated CTS5 value.
- Gene expression columns identified by Entrez Gene IDs.
- An optional sample identifier (`sample_id`).

Gene expression values must be compatible with the reference expression scale used during model development. Raw sequencing counts, arbitrary standardization, and independently centered expression values should not be substituted without appropriate harmonization.

Missing or invalid input values are rejected rather than imputed. An exponent-range safeguard is applied to transformed expression values.

The file `models/gene_symbols.json` provides the correspondence between Entrez Gene IDs and gene symbols.

The supplied example contains synthetic data and does not include patient-level information.

## Reproducibility

All model coefficients, reference medians, means, standard deviations, and feature transformations are preserved at their original numerical precision.

Model inference does not involve retraining, feature selection, parameter optimization, or recalibration.

The integrity of the frozen model parameters can be verified using the accompanying SHA-256 checksum.

Unit tests can be executed with:

```bash
python -m unittest discover -s tests -v
```

## Limitations

- The models were developed retrospectively using METABRIC.
- Feature selection may introduce optimism into internal performance estimates.
- Independent external validation is necessary to establish generalizability.
- Differences between populations, transcriptomic platforms, and expression preprocessing may affect predictive performance.
- The available frozen parameters do not include baseline hazard functions. Consequently, this implementation provides relative risk scores rather than calibrated absolute recurrence probabilities or cumulative incidence estimates.
- Established clinical CTS5 risk thresholds should not be applied directly to the combined clinical-transcriptomic scores.

## Intended Use

G6 and M11 are provided for academic research, computational reproducibility, methodological comparison, and investigation of transcriptomic mechanisms associated with late breast cancer recurrence.

They are not intended for clinical decision-making, treatment recommendations, or individual patient management.

## Reproducibility and release

The inference implementation is newly written and tested on synthetic data against the original algebra, not verified against historical individual patient predictions. No patient records are included. Before publishing, confirm permission to release the original aggregate parameters and choose a license with the project owners. Do not present this repository as a clinical device or a validated prognostic assay. The GitHub Actions YAML is optional CI, not model serialization.
