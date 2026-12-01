# Early Identification and Temporal Dynamics of Temperature-Trajectory Sepsis Subphenotypes: Clinical and Prognostic Implications

## Overview

This repository provides the SQL and R scripts used in the study of early identification and temporal dynamics of temperature-trajectory sepsis subphenotypes.

The study investigates the prognostic value of early 24-hour temperature-trajectory classification, its temporal stability, longitudinal immune and coagulation profiles, and dynamic transitions between subphenotypes.

## Data Source and Study Cohorts

The study is based on the MIMIC-IV version 3.1 database.

Two cohorts were analyzed:

- **Primary cohort:** 2008–2019.
- **Temporal validation cohort:** 2020–2022.

The primary and temporal validation cohorts were distinguished by matching ICU stay identifiers (`stay_id`) against the historical MIMIC-IV version 2.2 database.

## Repository Structure

- `code/01_mimiciv_cohort_extraction.sql`: SQL script for cohort identification, suspected infection time determination, temperature extraction, clinical variable collection, and outcome construction.
- `code/02_complete_analysis.R`: Integrated R script for statistical analyses, figures, and tables.

## Data Preparation

### 1. Main Analytical Dataset (`mimiciv.csv`)

The main analytical dataset was extracted from the `mimiciv_derived.nontempvar` table in MIMIC-IV version 3.1 using the SQL script provided in this repository.

The resulting dataset contains 16,702 ICU stays, including:

- Primary cohort: 13,612 stays.
- Temporal validation cohort: 3,090 stays.

The final analytical dataset was exported as `mimiciv.csv`.

### 2. Historical Cohort Identification (`mimiciv2.csv`)

The `mimiciv2.csv` file contains the complete list of ICU stay identifiers (`stay_id`) extracted from the `mimiciv_icu.icustays` table in the historical MIMIC-IV version 2.2 database. The file contains 73,181 unique ICU stay identifiers.

These historical identifiers were used as a reference to distinguish the primary cohort from the temporal validation cohort by matching `stay_id` values against `mimiciv.csv`.

ICU stays with matching identifiers were assigned to the primary cohort, whereas those without a match were assigned to the temporal validation cohort.

### 3. Temperature Standardization

The reference mean and standard deviation used for temperature standardization were calculated from the MIMIC-IV derived vital signs table (`mimiciv_derived.vitalsign`).

All non-missing oral temperature measurements within the range of 32–44°C were included. Measurements were identified using the `temperature_site` field, with oral measurements selected irrespective of study cohort or measurement time.

The mean and sample standard deviation were calculated across all eligible temperature measurements, yielding the following reference values:

- **Mean temperature:** 37.00390749°C.
- **Sample standard deviation:** 0.59453999°C.

These fixed reference values were consistently applied throughout temperature-trajectory classification and subsequent analyses.

## Analysis Workflow

1. Execute the SQL script in an authorized PostgreSQL environment containing MIMIC-IV version 3.1.
2. Export the final analytical dataset from `mimiciv_derived.nontempvar` as `mimiciv.csv`.
3. Obtain the complete historical ICU `stay_id` list from MIMIC-IV version 2.2 and save it as `mimiciv2.csv`.
4. Place both input CSV files in the local project root directory.
5. Run the integrated R analysis script to reproduce the statistical analyses, figures, and tables.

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
- Exploratory intravenous immunoglobulin (IVIG) treatment analyses and propensity score matching.

## Software Requirements

- R version 4.6.0.
- PostgreSQL environment with the MIMIC-IV database schemas.

Required R packages:

`readr`, `dplyr`, `tidyr`, `tibble`, `officer`, `flextable`, `survival`, `ggplot2`, `patchwork`, `scales`, `cowplot`, `mice`, `MatchIt`, `glmmTMB`, `emmeans`, and `car`.

The R script automatically checks for and installs missing packages.

## Data Availability

MIMIC-IV is a credentialed-access database available through PhysioNet. Access requires completion of the applicable credentialing and training requirements and acceptance of the data use agreement.

No patient-level data or derived patient-level analytical datasets are distributed in this repository.

## Code Availability

The SQL and R scripts used in this study are publicly available in this repository.

## Citation

Please cite the associated publication when using these scripts.
