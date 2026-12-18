# BARN-CM: replication package

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25338223.svg)](https://doi.org/10.5281/zenodo.25338223)

Code, data and outputs for

> Irawan R., Yong B., Kristiani F. *A Bayesian Decision Analytics Framework for
> Age-Targeted Intervention Portfolio Selection under Contact Matrix
> Uncertainty.* Healthcare Analytics (under review, manuscript HEALTH-D-26-00393).

BARN-CM (Bayesian Age-stratified Robust NPI selection under Contact-Matrix
uncertainty) places a mixture weight on two synthetic contact matrices for
Indonesia (Prem et al. 2017 and the conmat R package) inside an age-structured
SEIR model, calibrates it to first-wave COVID-19 surveillance data in Stan, and
propagates the posterior into probability-based recommendations for
non-pharmaceutical intervention (NPI) portfolios.

The repository has three parts:

1. **`BARN_CM_pipeline.Rmd`**: the complete analysis in R. Knitting it
   reproduces every number, table and figure in the paper.
2. **Input data** (below): the files that must be in the folder before knitting.
3. **`python/compare_with_R.py`**: an independent recomputation in Python of
   key results, for comparison only. It is not needed to run the analysis.

## Contents

| Path | What it is |
|---|---|
| `BARN_CM_pipeline.Rmd` | The analysis pipeline (R Markdown). |
| `MUestimates_Indonesia_clean.xlsx` | Input: Prem et al. (2017) matrices for Indonesia. |
| `pcbi.1005697.s002.zip` | Input: the original Prem et al. (2017) S1 Dataset from PLOS. |
| `KEY_NUMBERS_R1.csv` | Input: key numbers of the first revision, for the reproduction check. |
| `outputs/tables/indonesia_covid_timeseries.csv` | Optional input: an earlier (17 June 2026) COVID-19 download, for the download comparison. |
| `BARN-CM_outputs/data/` | Cached COVID-19 download, generated conmat matrices, weekly fitting series. |
| `BARN-CM_outputs/stan/` | The two Stan programs (mixture model and fixed-matrix model). |
| `BARN-CM_outputs/intermediate/` | Cached Stan fits and heavy computations (RDS). |
| `BARN-CM_outputs/tables/` | All tables as CSV, including `KEY_NUMBERS.csv`. |
| `BARN-CM_outputs/figures/` | All figures as vector PDF. |
| `BARN-CM_outputs/verification/` | `VERIFICATION_LOG.txt` and the files behind it. |
| `BARN-CM_outputs/sessionInfo.txt` | R and package versions of the run that produced the outputs. |
| `python/compare_with_R.py` | Python recomputation of key results (comparison only). |
| `tools/check_manuscript_numbers.py` | Screens the numbers in the manuscript `.tex` against the output tables. |

## Input data

Put these files in the repository folder (they are already included):

| File | Source | Needed for |
|---|---|---|
| `MUestimates_Indonesia_clean.xlsx` | The Indonesia sheets of the five `MUestimates_*_1.xlsx` files in the Prem et al. (2017) archive, one sheet per setting: `MUestimates_all_locations`, `_home`, `_work`, `_school`, `_other_locations`. Values are unchanged; the pipeline checks this against the archive. | All analyses |
| `pcbi.1005697.s002.zip` | Prem et al. (2017), S1 Dataset, https://doi.org/10.1371/journal.pcbi.1005697 (downloaded 24 April 2026; MD5 `f5fbd72327806a88943f7a1f39680c11`) | Provenance check |
| `KEY_NUMBERS_R1.csv` | Output of the first revision | Final reproduction check (V30) |
| `outputs/tables/indonesia_covid_timeseries.csv` | COVID-19 Data Hub download of 17 June 2026 | Optional download comparison (V13) |

Everything else is generated or downloaded by the pipeline:

* population: UN World Population Prospects 2022 (`wpp2022` package), Indonesia 2020;
* conmat matrices: generated with `conmat::extrapolate_polymod()` for that population;
* COVID-19 cases and Oxford policy indices: COVID-19 Data Hub via the `COVID19`
  package, cached in `BARN-CM_outputs/data/covid19_IDN_level1.rds` after the
  first download, so later runs use the same data.

## How to run

1. Install R (the Stan fits were run in R 4.6.0 and the final verified run in
   R 4.6.2; see `sessionInfo.txt`). A C++ toolchain for rstan (Rtools on
   Windows) is needed only to refit the Stan models; a run from the cached
   results compiles nothing.
2. Open `BARN_CM_pipeline.Rmd` from the repository folder and knit it.
   The chunk `setup-packages` installs missing packages (`wpp2022` and `conmat`
   come from GitHub and R-universe). knitr uses the folder of the Rmd as the
   working directory.

If the knit stops in the chunk `setup-packages` (for example "there is no
package called 'wpp2022'"), install the packages once in the RStudio Console
and knit again. `wpp2022` is a large download, hence the longer timeout:

```r
options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = 1200)
pk <- c("tidyverse", "readxl", "openxlsx", "COVID19", "rstan", "bayesplot", "loo",
        "bridgesampling", "deSolve", "sensitivity", "patchwork", "scales", "viridis",
        "ggrepel", "emoa", "remotes")
install.packages(pk[!pk %in% rownames(installed.packages())])
remotes::install_github("PPgp/wpp2022")
install.packages("conmat", repos = c("https://idem-lab.r-universe.dev",
                                     "https://cloud.r-project.org"))
```

* **With the cached results** (as shipped), the Stan fits are loaded from
  `intermediate/` and the run takes well under an hour.
* **From scratch**: delete `BARN-CM_outputs/intermediate/` (and, to
  re-download the COVID-19 series, `BARN-CM_outputs/data/covid19_IDN_level1.rds`)
  and knit. On a laptop with an AMD Ryzen 7 8840HS (8 cores) and 16 GB RAM the
  full run takes about 4 hours, most of it six Stan fits.

Every heavy step is cached in `intermediate/`, so a run that stops resumes
where it stopped. The random seed is 888 throughout (`SEED`).

**Tested on two computers.** The cached run was knitted on two Windows
computers with R 4.6.2 (Windows 11 with loo 2.9.0; Windows 10 with loo 2.10.1).
All 82 key numbers and every output table were identical; loo 2.10 only adds
diagnostic columns (`p_worse`, `diag_diff`, `diag_elpd`) to `L3_loo_compare.csv`.

### Run settings (chunk `run-flags`)

| Setting | Value | Meaning |
|---|---|---|
| `RUN_FIXED_PI_FITS`, `RUN_IDENT_SIM`, `RUN_AGG8_FIT`, `RUN_BRIDGE` | `TRUE` | Fixed-matrix fits, identifiability refits, 8-group fit, bridge sampling |
| `STAN_ITER`, `STAN_WARMUP` | 2000, 1000 | Per chain (4 chains, 4000 post-warmup draws) |
| `K_RHO_GRID` | 101 | Grid for the spectral radius of the mixture C(pi) |
| `N_SOBOL` | 1000 | Base sample size of each Sobol sweep |
| `T_HORIZON`, `T_END_ODE` | 365, 1095 | Policy horizon and ODE length (days) |
| `N_DRAWS`, `N_ODE_SUB` | 4000, 300 | Draws for the decision layer and for the ODE outcomes |
| `N_COST_SIMS` | 2000 | Random cost perturbations |
| `ELIM_THRESHOLD` | 0.90 | Pr(Re < 1) required for the elimination tier |
| `COMP_GRID` | 0.30 to 1.00 | Uniform compliance levels |
| `ALLOW_SKIPPED_CHECKS` | `FALSE` | A verification check that cannot run stops the knit |
| `EXPECTED_MD5`, `EXPECTED_R1` | | Reference hashes and data totals for the verification |
| `BASELINES`, `MAIN_BASELINE` | B0 to B3, B1 | Restrictions assumed in force during calibration |
| `COPULA_RHO` | 0, 0.5, 0.9 | Correlation of compliance across settings |
| `THRESH_GRID` | 0.80 to 0.99 | Threshold sweep |
| `N_IDENT_DRAWS`, `N_SHAPLEY_BOOT` | 500, 100 | Draws for distinguishability; bootstrap replicates for Shapley effects |

## What each part of the pipeline does

Sections follow the Rmd; paper sections in brackets.

**Settings, packages, helpers.** Seed, run flags, packages, output folders and
helper functions for saving tables and figures.

**Data (2.1).**
* *Population*: WPP 2022, Indonesia 2020, 16 five-year age groups (last: 75+).
* *Prem et al. (2017)*: read from `MUestimates_Indonesia_clean.xlsx`. The source
  bands stop at 80; the last band is matched to the population aged 75+.
* *conmat*: `extrapolate_polymod()` predicts the four setting matrices from
  conmat's POLYMOD-fitted models for Indonesia's 2020 population. conmat stores
  rows as the age of the contact, so the matrices are transposed to the Prem
  orientation. A sensitivity variant splits the conmat all-locations matrix by
  Prem's setting shares.
* *COVID-19*: daily new confirmed cases summed into seven-day weeks; the
  fitting window is 30 weeks from 3 March to 28 September 2020 (278,720 cases).

**Verification of inputs (2.6).** Checks V01 to V15, listed below. A failed
check stops the knit.

**Layer 1: compare the two matrices (3.1).** Contacts per person, dominant and
second eigenvalues, trace, Frobenius norm, reciprocity error, leading
eigenvectors, the structural difference after rescaling each matrix by its
dominant eigenvalue, and setting shares. Scale is absorbed by the reproduction
number in calibration; structure is what can change age-targeted decisions.

**Layer 3: Bayesian calibration (2.4, 3.3).**
* Aggregation to 4 (and 8) age groups, population-weighted, keeping total contacts.
* The spectral radius of C(pi) = pi C_conmat + (1 - pi) C_Prem is computed on a
  101-point grid and interpolated inside Stan.
* Age-structured SEIR model with negative-binomial likelihood; parameters pi
  (Beta(1,1)), R_c, latent and infectious periods, reporting fraction, seed,
  dispersion. R_c is the reproduction number under the conditions of the fitting
  window (called `R0` in the code).
* Diagnostics, prior-to-posterior information gain, posterior correlations.
* Identifiability: expected weekly cases under pi = 0 and pi = 1, and refits of
  the full model to data simulated with pi = 0 and pi = 1.
* Discrete comparison: fixed-matrix fits (Prem only, conmat only), PSIS-LOO,
  pseudo-BMA+ and stacking weights, bridge-sampling Bayes factors. The
  pseudo-BMA+ Bayesian bootstrap is seeded and uses 10^5 draws.
* 8-group fit; external consistency (weekly case growth against the Oxford
  stringency index at lags 0 to 2 weeks; a consistency check, not a validation).

**Layer 2: variance decomposition (2.3, 3.2).**
* Outcomes: complete final size from z = 1 - exp(-(R0 / rho(C)) C z), which does
  not depend on the infectious period, and the attack rate by day 365 and peak
  day from ODE runs.
* Three Sobol sweeps (Saltelli/Jansen): global (pi in [0,1], R0 in [1.2,3],
  infectious period in [4,10] days), fixed R0 (at the posterior mean of R_c),
  and posterior-integrated (inputs drawn independently from their posterior
  marginals; an independence approximation).
* Grid decomposition of the complete final size on a 150 x 150 grid of the
  marginal posterior quantiles of pi and R_c: first-order, interaction and
  total indices without Monte Carlo error.

**Layer 4: intervention portfolios, baseline B0 (2.5, appendix).** For every
posterior draw, Re = R_c rho(C_eff) / rho(C) and the complete final size with
K = R_c C_eff / rho(C), for the nine portfolios in `L4_portfolios.csv`. Tiers:
elimination if Pr(Re < 1 | data) >= 0.90, mitigation if <= 0.10, boundary
otherwise. Pareto set outside the elimination tier, probability of being the
cheapest sufficient portfolio, day-365 outcomes on 300 draws.

**Robustness, baseline B0 (2.5.4, appendix).** Contact sources (mixture, Prem
only, conmat only, discrete model averaging with pseudo-BMA+ and Bayes-factor
weights, 8-group posterior), setting split, full and uncertain compliance
(each reduction achieved at Uniform(0.5, 1) of its nominal size), compliance
curves and decision map, priors by importance reweighting, cost perturbations
(+/-30%), threshold 0.95.

**Baselines B0 to B3 (2.5.2, 3.4, 3.5).** The model is calibrated while
restrictions were in force. With multipliers m_pre in force during the window
and C_pre = sum over settings of m_pre[s] C_s:
Re = R_c rho(C_m) / rho(C_pre), implied unmitigated R0 = R_c rho(C) / rho(C_pre).
B0 (none) reproduces Layer 4 exactly; B1 (schools closed, main case), B2 and B3
(B1 with work and other contacts at 70% and 50%). Policy levels in the fitting
window are summarised from the OxCGRT indicators. All scenarios, the portfolio
table, compliance curves and prior reweighting are repeated by baseline.

**Joint-draw decomposition (2.3.2, 3.2).** Outcomes on all 4000 joint posterior
draws. Explained variance Var(E[Y | X_S]) for each input subset S estimated by
GAM (mgcv; `s()` for one input, `te()` for two); reported as given-data
first-order shares and Shapley effects (which sum to one), with 100 bootstrap
replicates, next to the independent-marginal Sobol indices.

**Distinguishability (2.4.3, 3.3.1).** For 500 posterior draws, the largest
weekly gap between expected cases under pi = 0 and pi = 1, in negative-binomial
SDs, for national weekly cases and for weekly cases in the four age groups.

**Costs, correlated compliance, threshold (2.5.3, 2.5.4, 3.5).** Cost-dominance
pairs (a portfolio at least as strict in every setting cannot cost less under
any increasing cost index); linear cost weightings over the simplex (step 0.02)
and four named schemes; compliance from a Gaussian copula with correlation 0,
0.5, 0.9 and Uniform(0.5, 1) margins; threshold sweep 0.80 to 0.99.

**Other outputs.** PSIS-LOO Pareto-k table; a decision dashboard for baseline
B0 (not used in the paper); `KEY_NUMBERS.csv`; verification of outputs.

## Verification

Checks run inside the pipeline. A failed check stops the knit, except V03 and
V13, which compare against downloads that may legitimately change. V13 is
reported as SKIPPED when the optional earlier download
(`outputs/tables/indonesia_covid_timeseries.csv`) is not present. Results are
written to `BARN-CM_outputs/verification/VERIFICATION_LOG.txt`.

| ID | Check |
|---|---|
| V01 to V02 | MD5 of the Prem archive and of the file read by the pipeline |
| V03, V13 | MD5 of the cached COVID-19 download; cumulative cases identical to the June 2026 download on every day of the window |
| V04 to V05 | Prem matrices used equal sheet "Indonesia" of the archive files (all locations and four settings); settings sum to all locations |
| V06 to V08 | Orientation (rows = age of the individual, columns = age of the contact): the reciprocity error N_i C_ij vs N_j C_ji is lower as used than transposed, for every matrix and setting |
| V09 | conmat 0.1.0 matrices regenerated with `extrapolate_polymod()` equal those used; settings sum to all locations |
| V10 to V12 | School contacts concentrated in school ages; population total 272,890,093; 30 consecutive weeks with 278,720 cases from 3 March 2020 |
| V14 to V15 | Aggregation keeps total contacts (4 and 8 groups); spectral-radius grid exact at its end points, interpolation error below 1e-4 |
| V20 to V23 | Baseline B0 reproduces the earlier scenario results, base-case table, compliance grid and final sizes (difference 0) |
| V30 | All 82 key numbers of the first revision reproduced (pseudo-BMA+ weight within four Monte Carlo SDs) |

## Python comparison (optional)

`python/compare_with_R.py` recomputes key results from the input files and the
pipeline outputs with independently written Python code, and reports PASS or
FAIL for each comparison:

* Prem archive MD5, identity of the file used with the archive, setting sums;
* conmat setting sums, population total, orientation of every matrix by reciprocity;
* Layer 1 summary and the structural difference after rescaling;
* the weekly case series rebuilt from the raw download;
* Re for all 4000 draws x 9 portfolios and the complete final size for 200 draws (baseline B0);
* mean Re and Pr(Re < 1) by portfolio for baselines B0 to B3.

```
pip install numpy pandas openpyxl rdata
python python/compare_with_R.py          # run from the repository folder
```

It takes under a minute and exits with status 1 if any comparison fails.
Differences of up to 5e-5 against the CSV tables come from their rounding to
four decimals.

## Data sources and licences

| Data | Source | Version / retrieved | Licence |
|---|---|---|---|
| Contact matrices, Prem et al. (2017) | PLOS Computational Biology, S1 Dataset, doi:10.1371/journal.pcbi.1005697 (file `pcbi.1005697.s002.zip`) | archive files dated 30 March 2017; downloaded 24 April 2026 | CC BY 4.0 |
| Contact matrices, conmat | generated with `conmat::extrapolate_polymod()` (conmat 0.1.0; Tierney et al. 2026, doi:10.21105/joss.08326) from POLYMOD | generated by the pipeline | generated data: CC BY 4.0 (this package) |
| Population, Indonesia 2020 | UN World Population Prospects 2022, via the `wpp2022` R package | wpp2022 1.1-4 | CC BY 3.0 IGO |
| COVID-19 confirmed cases and OxCGRT policy indices | COVID-19 Data Hub (Guidotti & Ardia 2020, doi:10.21105/joss.02376), via the `COVID19` R package, level 1, Indonesia | COVID19 3.0.3; downloaded 7 October 2026 (the 17 June 2026 download gives identical counts over the fitting window) | CC BY (COVID-19 Data Hub output files); please also cite Guidotti & Ardia (2020) and Hale et al. (2021) |

All data are public and aggregate. No individual-level or identifiable data are
used.

## Licence

Code: MIT (see `LICENSE`). Generated data, tables and figures: CC BY 4.0.
Third-party data keep their own licences (table above).

## Version history

* **1.0.1**: more robust package setup on a fresh R installation (CRAN mirror,
  longer download timeout and a fallback for `wpp2022`, binary packages on
  Windows); Stan models are compiled only when a fit has to be run. No change
  to any analysis, number, table or figure.
* **1.0.0**: version used for the revised manuscript.

## Citation

Please cite the paper and this package:

> Irawan, R., Yong, B., & Kristiani, F. (2026). BARN-CM: replication package for
> 'A Bayesian Decision Analytics Framework for Age-Targeted Intervention Portfolio
> Selection under Contact Matrix Uncertainty' (Version 1.0.1) [Computer software].
> Zenodo. https://doi.org/10.5281/zenodo.25392869
> 
```bibtex
@software{Irawan2026BARNCM,
  author    = {Irawan, Robyn and Yong, Benny and Kristiani, Farah},
  title     = {{BARN-CM}: replication package for 'A Bayesian Decision Analytics
               Framework for Age-Targeted Intervention Portfolio Selection under
               Contact Matrix Uncertainty'},
  version   = {1.0.1},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.25392869},
  url       = {https://doi.org/10.5281/zenodo.25392869}
}
```
