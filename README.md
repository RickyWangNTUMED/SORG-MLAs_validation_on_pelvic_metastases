# SORG Pelvic Metastasis Survival Prediction Validation

## Overview

This repository contains an R analysis pipeline designed to externally validate the SORG spine and extremity machine-learning algorithms for predicting survival in patients with pelvic bone metastases. The pipeline evaluates whether models originally developed for spinal or extremity metastases can be applied to patients with pelvic metastases treated with surgery or radiotherapy.

The analysis assesses model performance at three survival time points: 42 days, 90 days, and 1 year. Results are generated for the overall cohort and for clinically relevant subgroups defined by treatment modality, concurrent skeletal metastatic distribution, pelvic subregion involvement, and weight-bearing lesion status.

## Purpose

The main objectives of this pipeline are to:

1. Import and preprocess the study dataset.
2. Standardize predicted survival probabilities from the SORG spine and extremity models.
3. Define binary survival outcomes at 42 days, 90 days, and 1 year.
4. Classify patients into clinically relevant subgroups.
5. Evaluate model performance using discrimination, calibration, overall performance, and clinical utility.
6. Export tables and figures for manuscript preparation.

## Analysis Workflow

### 1. Data Import and Preprocessing

The code imports the study dataset and performs preprocessing steps required for model validation. These steps include checking required variables, standardizing predicted probabilities, cleaning binary location variables, and preparing survival outcomes.

### 2. Outcome Definition

Survival outcomes are defined at the following time points:

- 42-day survival
- 90-day survival
- 1-year survival

These outcomes are used to evaluate the performance of both the SORG spine and extremity survival prediction models.

### 3. Subgroup Classification

Patients are classified into subgroups according to clinically relevant factors, including:

- Overall cohort
- Treatment modality
  - Surgery
  - Radiotherapy alone
- Concurrent skeletal metastatic distribution
  - Pelvic metastases only
  - Concurrent spine metastases without extremity involvement
  - Concurrent extremity metastases without spine involvement
  - Concurrent spine and extremity metastases
- Pelvic subregion involvement
  - Periacetabular involvement
  - Sacroiliac joint involvement
  - Combined periacetabular and sacroiliac joint involvement
  - Neither periacetabular nor sacroiliac joint involvement
- Weight-bearing versus non-weight-bearing lesion status

### 4. Model Performance Evaluation

Model performance is assessed across several domains.

#### Discrimination

Discrimination is evaluated using the area under the receiver operating characteristic curve (AUROC). The pipeline calculates AUROCs with 95% confidence intervals for each model, time point, and eligible subgroup.

#### Model Comparison

When both the spine and extremity model predictions are available, DeLong tests are used to compare AUROCs between the two models.

#### Calibration

Calibration is assessed using:

- Calibration intercepts
- Calibration slopes
- Calibration plots

These analyses evaluate agreement between predicted and observed survival probabilities.

#### Overall Performance

Overall performance is assessed using Brier scores. The pipeline also calculates bootstrapped 95% confidence intervals for Brier scores and compares model Brier scores with null-model Brier scores.

#### Clinical Utility

Decision-curve analysis is performed to estimate the net benefit of each model across a range of threshold probabilities. This analysis evaluates whether using model predictions provides greater clinical value than treat-all or treat-none strategies.

#### Binary Classification Metrics

The pipeline calculates binary classification metrics using the optimal Youden-index-derived threshold, including:

- Sensitivity
- Specificity
- Positive predictive value
- Negative predictive value
- Accuracy
- F1 score

## Outputs

The pipeline automatically exports numerical and graphical outputs for manuscript preparation, including:

- Summary performance tables
- AUROC estimates with 95% confidence intervals
- DeLong test results
- Calibration intercepts and slopes
- Brier scores with bootstrapped confidence intervals
- Null-model Brier scores
- Binary classification metrics
- ROC curves
- Calibration plots
- Decision-curve plots

## Intended Use

This code is intended for research use in external validation of survival prediction models. The generated outputs can be used to support manuscript tables, figures, and supplementary materials.

## Notes

- The analysis is designed for pelvic bone metastasis cohorts.
- Subgroup analyses should be interpreted cautiously, particularly when subgroup sample sizes are small.
- Model discrimination, calibration, and clinical utility should be considered together when interpreting model performance.
- Lower performance in certain subgroups may indicate the need for pelvic metastasis-specific prognostic tools that incorporate anatomical disease distribution and local structural complexity.

## Citation

If this code or analysis framework is used in future work, please cite the corresponding manuscript or acknowledge the SORG model validation framework as appropriate.
