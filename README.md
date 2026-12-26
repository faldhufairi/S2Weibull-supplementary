# The-S2Weibull-Distribution
R code and simulation results for the **S2W distribution** manuscript.

## Repository Contents

### Simulation Output Files
- **`S2W_simulation_results.csv`** (30,000 rows × 21 columns)  
  Complete replication-level output for all 4 simulation scenarios, 3 sample sizes (`n = 100, 250, 500`), `N = 500` replications per cell, and 5 estimators (`MLE`, `LS`, `WLS`, `AD`, `CvM`). Includes parameter estimates, convergence/validity/boundary flags (indicating estimates reaching the numerical bounds of the valid parameter space), standard errors, 95% confidence interval bounds, uncertainty quantification method, and bootstrap success counts.
- **`S2W_simulation_summary.csv`** (180 rows × 18 columns)  
  Aggregated cell-level summary metrics used to construct the simulation tables in the manuscript, including `true_value`, `mean_estimate`, `bias`, `relative_bias`, `mse`, `rmse`, `empirical_sd`, `mean_se`, `coverage`, `n_valid`, `n_ci`, `valid_rate`, `boundary_rate`, and `bootstrap_success_rate`.

### R Scripts
- **`S2W_simulation_study.R`**: Complete-sample simulation study generating the replication-level and summary CSV files.
- **`S2W_application_and_gof.R`**: Real-data estimation, profile-likelihood 95% confidence intervals, and Kaplan-Meier-based bootstrap goodness-of-fit tests.

### Datasets
- The three real-data applications are loaded directly inside the R scripts.

## How to Use
1. To **audit the simulation tables** directly without re-running the full computation, open `S2W_simulation_summary.csv` (or aggregate from `S2W_simulation_results.csv`).
2. To **reproduce the analyses and bootstrap procedures**, run the R scripts in R with the required packages installed.

## Citation
If you use this code or data, please cite the accompanying *AIMS Mathematics* manuscript.
