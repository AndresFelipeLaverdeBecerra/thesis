# G6 and M11 — frozen late distant recurrence research scores

**Research only. Development-only models; not clinically validated.** G6 (CORE6) and M11 (MIXED11) are fixed cause-specific Cox models developed in METABRIC for distant recurrence during years 5–10 among eligible ER+/HER2− patients at the five-year landmark. This repository reconstructs frozen linear predictors, not absolute recurrence probabilities or training.

## Provenance and scope

The original `models/FROZEN_MODELS.json` is byte-for-byte from `DEVOLVER_genepair08_20261128T031920Z_e602201e.zip`, SHA-256 `9b66eb6b820a0fc765e15e8224c7db4d21c369e09745231d92ce9c7c4f0ff262`. It also contains GENES11 and RATIOS3, retained intact for provenance; the public scoring interface supports G6 and M11 only. Transformations and CTS5 centering were reconstructed from `GENEPAIR08_atribucion_panel_fijo.zip`, `sparse.py` and `model.py`. Gene symbols are from the original feature provenance. No parameters were estimated or changed.

The GP08 source cohort QC records 838 patients, 80 distant recurrence events, 93 competing deaths, and 665 censored observations in the five-year landmark window (stage43). This is distinct from other historical RFS endpoint cohorts. The models use ridge lambda 0.02 on molecular terms; CTS5 is unpenalized. GP08 also fitted a separate CTS5-only cause-specific death model.

| Model | Molecular terms | Historical internal AUC | Historical internal Brier |
|---|---:|---:|---:|
| G6 / CORE6 | 6 | 0.749082 | 0.084335 |
| M11 / MIXED11 | 11 (9 individual + 2 ratios) | 0.764133 | 0.081826 |

These are descriptive five-fold out-of-fold metrics from fixed post-hoc panels selected after exploration of the same METABRIC data. They are not independent estimates or performance of the full-cohort frozen coefficients on unseen patients. Cross-platform normalization and generalization are unresolved. The original export contains no baseline hazards, event times, or patient predictions; calibrated absolute risk and cumulative incidence cannot be reproduced from these parameters alone. Do not apply clinical CTS5 thresholds to the combined predictor.

## Usage

Python 3.8+; no third-party dependencies.

```bash
python predict.py --model G6 --input examples/synthetic.csv --output g6_scores.csv
python predict.py --model M11 --input examples/synthetic.csv --output m11_scores.csv
python -m unittest discover -s tests -v
```

Input: one row per sample, optional `sample_id`, required `CTS5` (already computed on the historical scale), and gene expression columns named by Entrez ID. Expression must already be on the original METABRIC GP08 scale; do not substitute raw counts, arbitrary z-scores, or cohort-specific centering. No missing values are imputed; invalid inputs are rejected. The example is synthetic, not patient data. `models/gene_symbols.json` maps IDs to symbols.

## Exact scoring formula

For gene g with expression x_g and frozen reference median m_g, define a_g = 2^(x_g - m_g). LINEAR uses x_g, EXP uses a_g, and RATIO uses a_g/a_h. For each term j, the frozen feature mean and population SD are mu_j and sigma_j. The molecular score is sum_j beta_j * (f_j-mu_j)/sigma_j. The recurrence linear predictor is molecular score + clinical_beta * (CTS5-clinical_mean). The exported clinical_beta is already on the original CTS5 scale, so do **not** divide it again by clinical_sd. The separate death linear predictor is death_clinical_beta * CTS5, matching the original solver convention. Neither score is a probability. The original exponent-range guard abs(x_g-m_g) < 40 is enforced.

G6 terms: RASA1, RDH10, SMC4, transformed GATA2, transformed PREX1, ALDH1A3. M11 adds transformed ITGA9, GRB7, FOXO1, ERBB2/GRB7 and PPARG/FOXO1 (ratios of the median-centered base-2 exponentials, not ratios of logged expression). All exact numeric parameters are in the original JSON.

## Reproducibility and release

The inference implementation is newly written and tested on synthetic data against the original algebra, not verified against historical individual patient predictions. No patient records are included. Before publishing, confirm permission to release the original aggregate parameters and choose a license with the project owners. Do not present this repository as a clinical device or a validated prognostic assay. The GitHub Actions YAML is optional CI, not model serialization.
