# Hybrid choice model estimation in R

Gheyath Chalabi and Hussein Dia, Swinburne University of Technology

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25546400.svg)](https://doi.org/10.5281/zenodo.25546400)

A hybrid choice model adds attitudes, measured by survey questions, to a discrete choice model. This repository has R code for three ways of estimating one:

- **Plug-in:** score the attitude first, then use the score as a variable in the choice model.
- **Integrated two-step:** estimate the measurement model first, then the choice model with the attitude integrated out.
- **Joint:** estimate everything together.

Plug-in estimation is common because joint estimation is thought to be slow. When the attitude matters a lot, it gives a coefficient that is too small. In our simulations the difference was up to 19%. With analytic derivatives, joint estimation with standard errors took 1.3 to 1.5 times the computing time of the plug-in.

![Bias in the attitude coefficient by estimator](results/figures/figure2a.png)

*Bias in the attitude coefficient in the four simulated conditions. The attenuation index grows with the attitude effect and with weaker survey questions. Bars are two Monte Carlo standard errors.*

The code goes with the paper "Plug-in or joint? Estimation targets and computational cost of hybrid choice models, with an application to working from home in Melbourne". Table, figure and equation numbers below are those of the paper.

## Quick start

Only base R is needed. Download the repository (green **Code** button, then **Download ZIP**), open R in the main folder and run

```r
source('examples/quick_start.R')
```

It simulates commuting choices by car, bicycle, bus and train for 500 people, with an attitude towards cycling, and fits the three estimators in about a minute:

```
                 true plug_in plug_in_se two_step two_step_se  joint joint_se
constant_bicycle -0.5  -0.361      0.163   -0.496       0.172 -0.500    0.172
constant_bus     -0.3  -0.277      0.107   -0.263       0.110 -0.262    0.110
constant_train    0.2   0.110      0.089    0.112       0.091  0.112    0.091
time             -0.5  -0.445      0.024   -0.476       0.025 -0.476    0.025
cost             -0.2  -0.176      0.020   -0.184       0.021 -0.184    0.021
attitude          1.5   1.280      0.135    1.373       0.101  1.393    0.099
```

## Your own data

Use `fit_hcm()` in `R/fit_hcm.R`. The example shows how to set up the data.

```r
source('R/fit_hcm.R')
fit <- fit_hcm(choice, terms, person, indicators, alternatives, attitude_in = 'bicycle')
fit$estimates
```

| Argument | What it is |
|---|---|
| `choice` | Name of the chosen alternative, one per choice |
| `terms` | Named list with one matrix per coefficient (rows are choices, columns are alternatives) |
| `person` | Person number for each choice, from 1 to the number of people |
| `indicators` | Three survey questions answered 1 to 5, one row per person |
| `alternatives` | The four names, in the column order used in `terms` |
| `attitude_in` | The alternative with the attitude in its utility |

It covers one attitude, three questions on a five-point scale, and four alternatives that are available to everyone. Any number of variables and of choices per person is fine. Code the three questions so that a higher answer means a stronger attitude, and scale variables so that they are not in the hundreds or thousands. For models with several attitudes or other structures, see [Apollo](https://www.apollochoicemodelling.com) or [Biogeme](https://biogeme.epfl.ch).

## Results in the paper

The Melbourne survey data are not included. We cannot release respondent-level data under the ethics approval and participant consent. A made-up dataset of the same size (726 people, 3,433 workdays) is provided so that the code can be run.

We used R 4.6.1, and the scripts also run on R 4.4.1. Run the scripts from the main folder, for example

    Rscript scripts/02_fit_estimators.R
    Rscript scripts/06_simulation_experiment.R strong 1 2

| Script | What it does | Time |
|---|---|---|
| `01_make_synthetic_benchmark.R` | Creates the synthetic dataset in `data/` | seconds |
| `02_fit_estimators.R` | Plug-in, integrated two-step and joint estimates with standard errors | 1 minute |
| `03_plugin_limit.R` | Exact plug-in limit (Equation 5) against the approximation (Equation 7) | seconds |
| `04_numerical_checks.R` | Derivatives, 161 against 321 nodes, and three routes to the joint estimate | 1 to 2 minutes |
| `05_tables_and_figures.R` | Tables 3, 4, 5, S3 and S4 and Figures 2(a) and 3 from the saved results | seconds |
| `06_simulation_experiment.R` | Simulation for a chosen condition and range of replications | under 1 minute per replication |

The functions are in `R/estimators.R` (estimation) and `R/synthetic_data.R` (synthetic data and simulated choices).

### Data

- `data/generating_values.csv`: true values of the 71 parameters in the four conditions and in the synthetic dataset. The choice coefficients are the joint estimates for Melbourne.
- `data/synthetic_people.csv`, `data/synthetic_workdays.csv`: the synthetic dataset.

Parameters 1 to 55 are the utility coefficients, 56 is the attitude coefficient, 57 to 59 are the log loadings, and 60 to 71 are the thresholds (for each indicator, the first threshold and then three log gaps).

### Saved results

- `simulation_estimates.csv`: estimates and standard errors of all parameters for each simulated dataset
- `simulation_separated.csv`: two datasets in which nobody without a car drives, so the two car ownership coefficients for driving have no finite estimate. We fixed the one for two or more cars at 20 and estimated the rest. Only the attitude coefficient is reported.
- `simulation_seeds.csv`: random seeds
- `contrast_estimates.csv`: probability contrasts in the two strong-effect conditions
- `application_bootstrap.csv`: parametric bootstrap for Melbourne (Table 4)
- `timing_routes.csv`, `timing_covariance_verification.csv`: computing times
- `synthetic_benchmark_estimates.csv`, `synthetic_plugin_limits.csv`: output of scripts 02 and 03

Times are from one workstation (Intel Core i7-13700H, 64 GB RAM, Windows 11, single thread) and will differ on other machines.

### What needs the survey

The simulations in the paper use the survey covariates. Without the survey, the tables listed for script 05 can be rebuilt from the saved results, but the simulated datasets, the bootstrap and the timing runs cannot be regenerated. The Melbourne estimates and contrasts (Figure 2(b), Tables S5 and S6) also need the survey. Script 06 runs the same experiment on the synthetic data. Its covariates are independent of each other, so the numbers will be a bit different from the paper.

## Citation

Please cite the archived version, and the paper once it is published:

> Chalabi, G., Dia, H., 2026. Code and simulation results for "Plug-in or joint? Estimation targets and computational cost of hybrid choice models, with an application to working from home in Melbourne", version 1.0.0 [software]. Zenodo. https://doi.org/10.5281/zenodo.25546400

The Zenodo version is the one used in the paper. Later additions are listed in `NEWS.md`.

## Questions

Open an issue if something is unclear or does not run. Suggestions are welcome.

## Licence

Code: MIT (see `LICENSE`). Data and results in `data/` and `results/`: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
