
# Early Identification and Temporal Dynamics of Temperature-Trajectory Sepsis Subphenotypes: Clinical and Prognostic Implications

## Overview

This repository provides the SQL and R scripts used in the study of early identification and temporal dynamics of temperature-trajectory sepsis subphenotypes.

The study investigates the prognostic value of early 24-hour temperature-trajectory classification, its temporal stability, longitudinal immune and coagulation profiles, and dynamic transitions between subphenotypes.

## Data Source and Study Cohorts

The study is based on the MIMIC-IV version 3.1 database.

Two cohorts were analyzed:

- Primary cohort: 2008–2019.
- Temporal validation cohort: 2020–2022.

## Repository Structure

- `code/01_mimiciv_cohort_extraction.sql`: SQL script for cohort identification, suspected infection time determination, temperature extraction, clinical variable collection, and outcome construction.
- `code/02_complete_analysis.R`: Integrated R script for statistical analyses, figures, and tables.

## Analysis Workflow

1. Run the SQL script in an authorized MIMIC-IV PostgreSQL environment.
2. Export the final analytical dataset from `mimiciv_derived.nontempvar` as `mimiciv.csv`.
3. Prepare `mimiciv2.csv`, containing the `stay_id` list defining the primary cohort.
4. Place both input files in the local project root directory.
5. Run the R analysis script from the project root directory.

The two input CSV files are required for local analysis but are not distributed in this repository.

## Statistical Analyses

The R script includes:

- Temperature-trajectory classification at 24, 48, and 72 hours.
- Classification stability and agreement analyses.
- Baseline characteristics.
- Cox regression analyses of 30-day and 180-day mortality.
- Landmark sensitivity analyses.
- Longitudinal immune and coagulation analyses using generalized linear mixed-effects models.
- Dynamic transition pathway analyses.
- Exploratory intravenous immunoglobulin treatment and propensity score matching analyses.

## Software Requirements

- R version 4.6.0.
- PostgreSQL environment with the MIMIC-IV database schemas.

Required R packages:

`readr`, `dplyr`, `tidyr`, `tibble`, `officer`, `flextable`, `survival`, `ggplot2`, `patchwork`, `scales`, `cowplot`, `mice`, `MatchIt`, `glmmTMB`, `emmeans`, and `car`.

The R script automatically checks and installs missing packages.

## Data Availability

MIMIC-IV is a credentialed-access database available through PhysioNet. Access requires completion of the applicable credentialing and training requirements and acceptance of the data use agreement.

No patient-level data or derived patient-level analytical datasets are distributed in this repository.

## Code Availability

The SQL and R scripts used in this study are publicly available in this repository.

## Citation

Please cite the associated publication when using these scripts.

