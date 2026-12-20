# DSLcn-Heckman: Dimension-Wise Contaminated Normal Heckman Selection Model

This repository provides the pure-R implementation, numerical verification tests, Monte Carlo simulation code, empirical data applications, and LaTeX manuscript sources for:

> **A Dimension-Wise Contaminated Normal Heckman Selection Model: Identifiability, ECM Estimation, and Equation-Specific Outlier Detection**

The `DSLcn` model extends the Heckman selection-contaminated normal (`SLcn`) model of Lim et al. (2026, *Journal of Computational and Graphical Statistics*) by assigning distinct latent contamination indicators and variance inflation factors to the outcome and selection equations via a four-state coordinate-wise normal scale mixture, while preserving an invariant cross-equation correlation $\rho$.

---

## Model Overview

For $i = 1, \dots, n$, the latent outcome and sample selection equations are

$$
Y_{1i} = \mathbf{x}_i^\top \boldsymbol{\beta} + \epsilon_{1i}, \qquad Y_{2i} = \mathbf{w}_i^\top \boldsymbol{\gamma} + \epsilon_{2i},
$$

where $Y_{1i}$ is observed only when $C_i = \mathbb{I}(Y_{2i} > 0) = 1$, and $(\epsilon_{1i}, \epsilon_{2i})^\top$ follows a four-state dimension-wise contaminated normal distribution $\mathrm{DCN}_2(\mathbf{0}, \boldsymbol{\Sigma}, \boldsymbol{\pi}, \nu_{21}, \nu_{22})$ with $\boldsymbol{\Sigma} = \begin{pmatrix} \sigma^2 & \rho\sigma \\ \rho\sigma & 1 \end{pmatrix}$ and regime-specific covariance $\mathbf{D}_{ab}^{-1/2}\boldsymbol{\Sigma}\mathbf{D}_{ab}^{-1/2}$, $\mathbf{D}_{ab} = \operatorname{diag}(\nu_{21}^a, \nu_{22}^b)$ for $(a,b) \in \{0,1\}^2$.

The specification nests:
- **SLn**: Classical bivariate normal Heckman model ($\pi_{00}=1$ or $\nu_{21}=\nu_{22}=1$).
- **SLcn**: Elliptical contaminated normal selection model ($\pi_{10}=\pi_{01}=0$, $\pi_{11}=\nu_1$, $\nu_{21}=\nu_{22}=\nu_2$).
- **IDSLcn**: Independent equation-wise contamination ($\pi_{11} = \nu_{11}\nu_{12}$).

---

## Requirements

- **R** ($\ge 4.1$)
- CRAN packages (automatically checked and installed when running the scripts if missing):
  - `AER`
  - `sampleSelection` (provides `Mroz87` and `RandHIE`)
  - `GJRM.data` (provides `meps`, 2012 Medical Expenditure Panel Survey)
  - `parallel` (base R, used via PSOCK clusters on Windows/Linux/macOS)

All estimation routines (`SLn`, `SLt`, `SLcn`, `IDSLcn`, `DSLcn`), scalar closed-form E-step updates, closed-form CM-steps, analytical score vectors, and empirical information matrices are implemented in pure vectorized R with no C++ compilation dependencies.

---

## Quick Start

```r
source("DSLcn_engine.R")

set.seed(2026)
dat <- rDSLcn(
  n      = 1000,
  beta   = c(1.0, 0.8),
  gamma  = c(0.4, 0.5, -1.2),
  sigma  = 1.0,
  rho    = 0.6,
  pi_vec = c(0.65, 0.15, 0.12, 0.08),
  nu21   = 0.08,
  nu22   = 0.12
)

fit <- fit_DSLcn_hybrid(
  X = dat$X, W = dat$W, V1 = dat$V1, C = dat$C,
  model = "DSLcn",
  majority_typical = TRUE,
  compute_se = TRUE
)

print(round(fit$beta, 4))
print(round(fit$pi_vec, 4))
print(round(c(nu21 = fit$nu21, nu22 = fit$nu22, rho = fit$rho), 4))
print(round(fit$se, 4))

# Equation-specific posterior outlier flags
outcome_outliers   <- which(dat$C == 1 & fit$eps1_hat > 0.5)
selection_outliers <- which(fit$eps2_hat > 0.5)
```

---

## Repository Structure

| File | Description |
| :--- | :--- |
| `DSLcn_engine.R` | Core vectorized R engine: data generators (`rDSLcn`, `rDE_t`), log-likelihood, scalar closed-form E-step, closed-form CM-steps, hybrid ECM-BFGS estimation, analytical score (`score_DSLcn`), empirical SEs, and `SLt` benchmark (`fit_SLt`). |
| `verify_DSLcn_ECM.R` | Numerical verification of ECM log-likelihood monotonicity, step-by-step CM-1 to CM-5 $Q$-ascent, agreement of CM-4/CM-5 closed forms (and degenerate $A_j=0$ branches) with `stats::optimize()`, and boundary checks. |
| `verify_score_info.R` | Per-observation comparison of analytical scores against central finite-difference numerical derivatives and condition-number check of the empirical information matrix $\mathbf{I}_e(\hat{\boldsymbol{\theta}})$. |
| `run_realdata.R` | Replicates the Mroz (1987) ($n=753$, including $B=199$ parallel parametric bootstrap LRT replicates) and unconstrained RAND HIE ($n=5574$) analyses. |
| `run_rand_constrained.R` | Fits `SLcn`, `IDSLcn`, and `DSLcn` on RAND HIE under the majority-typical constraint ($\nu_{11}, \nu_{12} \le 0.5$) with analytical gradients. |
| `verify_meps12_nhanes_clean_999.R` | Runs the 2012 MEPS (`GJRM.data::meps`, $n=10{,}638$) application under the majority-typical constraint, including $B=999$ parallel parametric bootstrap LRT replicates ($p_{\mathrm{boot}} = 0.0050$). |
| `run_simulations.R` | Parallel PSOCK Monte Carlo suite ($R=250$ replications per cell): Study 1 (Normal, SLcn, DSLcn, and misspecified DE-$t$ across $n \in \{500, 1000, 2000\}$) and Study 2 (censoring rates $24.3\%, 43.0\%, 56.2\%$ and $\rho=0$ at $n=1000$), with per-cell `.rds` checkpointing. |
| `resume_simulations.R` | Resumes incomplete Monte Carlo runs from existing `.rds` checkpoints without recomputing finished cells. |
| `make_figures.R` | Generates publication-ready PDF figures (`fig_lambda_dcn.pdf`, `fig_sim_rmse.pdf`, `fig_realdata_outliers.pdf`) from saved `.rds` outputs. |
| `manuscript/` | LaTeX source (`DSLcn_manuscript.tex`) and vector figures. |

---

## Recommended Execution Order

```r
# 1. Verify E-step, CM-steps, and analytical score
source("verify_DSLcn_ECM.R")
source("verify_score_info.R")

# 2. Run empirical applications
source("run_realdata.R")
source("run_rand_constrained.R")
source("verify_meps12_nhanes_clean.R")

# 3. Run Monte Carlo simulations (checkpointed per cell)
source("run_simulations.R")

# 4. Generate manuscript figures
source("make_figures.R")
```

---

## Methodological & Empirical Notes

- **Majority-typical constraint (`majority_typical = TRUE`)**: Because $\Sigma_{22} = 1$ normalizes only the uncontaminated $b=0$ selection component, leaving $\nu_{12} \in (0,1)$ unconstrained can lead to finite-sample scale inversion ($\hat{\nu}_{12} > 0.5$, $\hat{\nu}_{22} \to 0$, and inflated $\hat{\boldsymbol{\gamma}}$), as observed on RAND HIE. Enforcing $\nu_{11}, \nu_{12} \le 0.5$ prevents this behavior.
- **Boundary LRT testing**: Testing $H_0:\mathrm{SLcn}$ inside $\mathrm{DSLcn}$ places $\pi_{10}$ and $\pi_{01}$ on the boundary of $\Delta_3$, so parametric bootstrap (`run_realdata.R`, `verify_meps12_nhanes_clean.R`) is used instead of standard $\chi^2$ critical values.

---

## Citation

If you use this code or refer to the methodology, please cite the repository and the core methodological and data references:

```bibtex
@misc{DSLcn_repo,
  title  = {DSLcn-Heckman: R Implementation and Replication Code for the Dimension-Wise Contaminated Normal Heckman Selection Model},
  year   = {2026},
  url    = {https://github.com/MSQOM2025/DSLcn-Heckman}
}

@article{Lim2026JCGS,
  author  = {Lim, Heeju and Ordo{\~n}ez, Jos{\'e} Alejandro and Punzo, Antonio and Lachos, Victor H.},
  title   = {Heckman Selection-Contaminated Normal Model},
  journal = {Journal of Computational and Graphical Statistics},
  year    = {2026},
  volume  = {35},
  pages   = {963--975}
}

@book{MarraRadice2025,
  author    = {Marra, Giampiero and Radice, Rosalba},
  title     = {Copula Additive Distributional Regression Using R},
  publisher = {Chapman \& Hall/CRC},
  year      = {2025}
}

@article{ToometHenningsen2008,
  author  = {Toomet, Ott and Henningsen, Arne},
  title   = {Sample Selection Models in R: Package sampleSelection},
  journal = {Journal of Statistical Software},
  year    = {2008},
  volume  = {27},
  pages   = {1--23}
}
```

---

## License

This project is released under the MIT License.
