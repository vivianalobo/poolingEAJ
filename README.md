# Bayesian Joint Graduation of Mortality Tables for Multiple Populations with Age-Varying Smoothness
Bayesian Mortality Pooling Model

Authors
Luiz F. V. de Figueiredo<sup>1</sup>, Viviana G. R. Lobo<sup>1,2</sup>, Mariane B. Alves<sup>1,2</sup>, and Thais C. O. Fonseca<sup>1,2</sup>
1. Department of Statistical Methods, Institute of Mathematics, Federal University of Rio de Janeiro (UFRJ), Brazil
2. Applied Mathematics Laboratory, Institute of Mathematics, Federal University of Rio de Janeiro (UFRJ), Brazil

## Applications

| Application | Coverage | Entry point |
| --- | --- | --- |
| Amazonas, Brazil | 2022–2024, by sex and age group | `Amazonas/section4-amazonas.R` |
| England and Wales | 2010–2012, by sex and single year of age | `England-Wales/section4-england-wales.R` |

## Amazonas, Brazil

The analysis jointly graduates female and male mortality in Manaus, evaluates how borrowing information from Manaus affects mortality estimates for Juruá and Japurá, and compares models for male mortality across Rio Negro, Japurá, and Manaus. The input tables are aggregated by IBGE microregion, sex, year, and age group.

| File | Purpose |
| --- | --- |
| `obt_{F,M}_{2022,2023,2024}.txt` | Six death-count tables, one for each combination of sex and year |
| `exp_{F,M}_{2022,2023,2024}.txt` | Six tables used as exposures, one for each combination of sex and year |
| `amazoniadata.R` | Reads and joins the input tables, harmonizes age groups, and computes mortality rates |
| `multivariatefunc.R` | Fits the multivariate models |
| `predict_dlm_at.R`, `predict_bivar2_att_chain.R` | Predictive functions |
| `funcmetrics.R`, `auxfunc.R` | Evaluation metrics and helper functions |
| `diagnosticconvergence.R` | Effective sample size and Geweke diagnostics for the fitted models |
| `modelcomparison.R` | Supplementary model comparisons for Juruá and Japurá, including WAIC and predictive scores |

`F` denotes female and `M` denotes male. The input tables are semicolon-delimited text files. The preprocessing script combines deaths under age one with deaths at ages 1–4, retains the open-ended age group of 80 and older, and joins the death counts and exposures. The Section 4 script uses `df.agregado`, which pools the three years and calculates the adjusted mortality rate as `(Dx + 0.5) / Ex`, where `Dx` is the pooled death count and `Ex` is the pooled exposure.

The included tables are the inputs used by the analysis. The original data source, extraction queries, and definition of exposure still need to be confirmed to document how to recreate these tables.

### Running the analysis

Install the R packages used across both applications. The `coda` package is used for MCMC diagnostics.

```r
install.packages(c(
  "dplyr", "ggplot2", "BayesMortalityPlus", "patchwork", "stringr",
  "prodlim", "purrr", "tidyr", "scales", "gridExtra", "MASS",
  "stringi", "mvtnorm", "progress", "coda", "tidyverse", "zoo"
))
```

Start R in the `Amazonas/` directory with a UTF-8 locale. The Section 4 script loads its six helper scripts, reads the input tables, and fits the models. It runs several MCMC chains and may take time to complete. To make your run repeatable, set and record an RNG seed before running the analysis.

```r
source("section4-amazonas.R", encoding = "UTF-8", print.eval = TRUE)
```

Run the supplementary analyses in the same R session so they can access the fitted objects.

```r
source("diagnosticconvergence.R", encoding = "UTF-8", print.eval = TRUE)
source("modelcomparison.R", encoding = "UTF-8", print.eval = TRUE)
```

Plots appear on the active graphics device and tables are printed in the R session. The Section 4 script refits the models from the text inputs. The workflow requires only the scripts and tables listed above.

## England and Wales

The supplied CSVs contain death counts and mid-year population estimates for England and Wales, by sex and single year of age, from 2010 through 2012. The script joins the tables by year, age, and sex and calculates crude mortality rates as deaths divided by the mid-year population. Sex codes 1 and 2 denote male and female, respectively. The script excludes age 0 and the open-ended 105+ group. The original script cites `OFS2019` for the data source. The exact release and extraction procedure are not recorded in the supplied files.

| File | Purpose |
| --- | --- |
| `deaths_MYB2.csv` | Death counts |
| `MYB2_mais_OLDAGE.csv` | Mid-year population estimates used as exposures |
| `fitUnivariate.R`, `predict_dlm.R` | Separate age-specific fits and extrapolation |
| `ffbs_-_bivar.R`, `gibbs_missing_data.R` | Bayesian joint fitting and missing-data imputation |
| `predict_bivar2_att_chain.R`, `predict_dlm_at.R` | Predictive simulation at older ages |
| `fitallmodelsNoMissing.R`, `fitallmodelsMissing.R` | Bivariate fits with and without a common term under the complete-data and missing-data scenarios |

### Running the analysis

Install the packages listed above and start R in the `England-Wales/` directory with a UTF-8 locale.

```r
source("section4-england-wales.R", encoding = "UTF-8", print.eval = TRUE)
```

The main illustrations use 2010. The univariate comparisons fit ages 1–104 and 1–100 and extrapolate to age 120. The bivariate analysis also extrapolates the 2010 female and male curves to age 120 and reports ESS and Geweke diagnostics. The script refits the models from the two CSVs, so the archived `outUnivariate.RData` and RDS fits are optional historical outputs.

The missing-data analysis uses the full 2010 male series and masks the following female ages independently. Results for both models are available in `missing_fits`. The example plot uses scenario (a).

| Scenario | Masked female ages |
| --- | --- |
| (a) | 4–8 |
| (b) | 4–10 and 15–17 |
| (c) | 3–16 |
| (d) | 1–25 |
| (e) | 1–16 and 23–41 |
| (f) | 1–45 |

The original Figure 13 code needs a separate three-population fit using female mortality in 2012 as an additional series. The legacy Table 5 script expects saved scenario workspaces under `study3/`. Those inputs were absent from the archive, and the two outputs are outside the included workflow.

## Verification status

Both workflows were reviewed by inspecting the scripts and validating their input files. End-to-end execution in R and numerical verification against the results in the paper are pending.
