# Vaccine Latent Class Analysis

**Analysis of the "Why We Get Vaccinated" Pan-London Campaign Survey**

This R package and collection of scripts performs statistical and linguistic analysis on survey data collected by YouGov for the "Why We Get Vaccinated" campaign. The project aims to understand public attitudes towards vaccination, identify distinct cohorts of respondents, and link these attitudes to demographic factors to inform future public health messaging.

## Overview

The analysis is based on a baseline survey of approximately 2,000 respondents in London. The dataset includes both closed questions (Likert scales, binary choices) and open-text responses.

**Key Goals:**
* **Data Cleaning:** Standardize and preprocess raw survey data from multiple waves.
* **Latent Class Analysis (LCA):** Identify latent subgroups of respondents (e.g., "Skeptics", "Adherers") based on their vaccination behaviors and beliefs.
* **Demographic Profiling:** Use multinomial and logistic regression to understand which demographic groups (Age, Ethnicity, Social Grade, etc.) fall into which latent classes.
* **Outcome Analysis:** Run separate regressions on specific outcomes like MMR uptake, flu vaccine intent, and concern regarding side effects.

## Installation

You can install the development version of `vaccineanalysis` from GitHub:

```r
# install.packages("devtools")
devtools::install_github("n8thangreen/vaccineanalysis")

```

## Project Structure

* **`R/`**: Contains the core package functions, primarily for data preprocessing.
* `preprocess_survey_wave.R`: Cleans raw survey data, renames columns to standard internal names (e.g., `vacc_last_yr`, `concerned`), and factors demographic variables.


* **`scripts/`**: Analysis workflows.
* `latent_class_analysis_wave1.R`: Performs LCA using `poLCA`, selects the optimal number of classes (AIC/BIC), and runs "3-step" regression analysis to predict class membership.
* `separate_regressions_wave1.R`: Fits GLMs for individual survey outcomes against demographic predictors.


* **`figures/`**: Generated plots (e.g., forest plots, ternary plots, predicted probabilities).
* **`tables/`**: LaTeX and image tables summarizing regression results and class profiles.


## Latent Class Analysis (LCA)

The project identifies distinct groups of people based on five key indicators:

1. Flu vaccination history (last winter).
2. Flu vaccination intent (next year).
3. MMR dosage history (for parents).
4. Belief in vaccine effectiveness.
5. Concern regarding adverse effects.

