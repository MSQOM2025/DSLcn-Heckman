# ==============================================================================
# run_realdata.R
# Real Data Applications:
#   1) Mroz (1987) Female Labor Force Participation (n = 753)
#   2) RAND Health Insurance Experiment (year == 2, n = 5574)
# Includes parallelized parametric bootstrap LRT for SLcn vs DSLcn on Mroz87
# ==============================================================================

source("DSLcn_engine.R")
library(parallel)

analyze_dataset <- function(name, X, W, V1, C, majority_typical = FALSE) {
  cat("\n======================================================================\n")
  cat("REAL DATA APPLICATION:", name, "\n")
  cat(sprintf("n = %d | Observed (C=1) = %d (%.1f%%) | p = %d, q = %d\n",
              length(C), sum(C == 1L), 100 * mean(C), ncol(X), ncol(W)))
  cat("======================================================================\n")

  t0 <- proc.time()
  fit_sln    <- fit_DSLcn_hybrid(X, W, V1, C, "SLn",    majority_typical = majority_typical)
  fit_slt    <- fit_SLt(X, W, V1, C)
  fit_slcn   <- fit_DSLcn_hybrid(X, W, V1, C, "SLcn",   majority_typical = majority_typical)
  fit_idslcn <- fit_DSLcn_hybrid(X, W, V1, C, "IDSLcn", majority_typical = majority_typical)
  fit_dslcn  <- fit_DSLcn_hybrid(X, W, V1, C, "DSLcn",  majority_typical = majority_typical)
  elapsed <- (proc.time() - t0)[3L]
  cat(sprintf("Fitting completed in %.1f seconds.\n\n", elapsed))

  # Model Comparison Summary Table
  comp <- data.frame(
    Model  = c("SLn", "SLt", "SLcn", "IDSLcn", "DSLcn"),
    k      = c(fit_sln$k_par, fit_slt$k_par, fit_slcn$k_par, fit_idslcn$k_par, fit_dslcn$k_par),
    logLik = round(c(fit_sln$loglik, fit_slt$loglik, fit_slcn$loglik, fit_idslcn$loglik, fit_dslcn$loglik), 3),
    AIC    = round(c(fit_sln$AIC, fit_slt$AIC, fit_slcn$AIC, fit_idslcn$AIC, fit_dslcn$AIC), 3),
    BIC    = round(c(fit_sln$BIC, fit_slt$BIC, fit_slcn$BIC, fit_idslcn$BIC, fit_dslcn$BIC), 3)
  )
  print(comp, row.names = FALSE)

  # Likelihood Ratio Tests
  lrt_slcn_vs_sln   <- 2 * (fit_slcn$loglik - fit_sln$loglik)
  lrt_dslcn_vs_slcn <- 2 * (fit_dslcn$loglik - fit_slcn$loglik)
  lrt_dslcn_vs_id   <- 2 * (fit_dslcn$loglik - fit_idslcn$loglik)
  cat(sprintf("\nLRT (SLcn vs SLn)     = %.3f\n", lrt_slcn_vs_sln))
  cat(sprintf("LRT (DSLcn vs SLcn)   = %.3f (boundary test; see bootstrap below)\n", lrt_dslcn_vs_slcn))
  cat(sprintf("LRT (DSLcn vs IDSLcn) = %.3f (df = 1, p = %.4f)\n",
              lrt_dslcn_vs_id, pchisq(max(lrt_dslcn_vs_id, 0), df = 1, lower.tail = FALSE)))

  # Parameter Estimates Table
  cat("\nOutcome & Selection Estimates (DSLcn vs SLcn vs SLt vs SLn):\n")
  par_names <- c(paste0("O_", colnames(X)), paste0("S_", colnames(W)),
                 "sigma", "rho", "pi00", "pi10", "pi01", "pi11", "nu21(nu)", "nu22")
  fmt <- function(f, is_t = FALSE) {
    if (is_t) {
      c(f$beta, f$gamma, f$sigma, f$rho, NA, NA, NA, NA, f$nu, NA)
    } else {
      c(f$beta, f$gamma, f$sigma, f$rho, f$pi_vec, f$nu21, f$nu22)
    }
  }
  fmt_se <- function(f, is_t = FALSE) {
    if (is_t) {
      c(f$se[1:(ncol(X) + ncol(W) + 2L)], NA, NA, NA, NA, f$se["nu"], NA)
    } else {
      s <- f$se
      c(s[1:(ncol(X) + ncol(W) + 2L)], NA, s["pi10"], s["pi01"], s["pi11"], s["nu21"], s["nu22"])
    }
  }
  tab_est <- data.frame(
    Param    = par_names,
    SLn      = round(fmt(fit_sln), 4),
    SLt      = round(fmt(fit_slt, TRUE), 4),
    SLcn     = round(fmt(fit_slcn), 4),
    IDSLcn   = round(fmt(fit_idslcn), 4),
    DSLcn    = round(fmt(fit_dslcn), 4),
    DSLcn_SE = round(fmt_se(fit_dslcn), 4)
  )
  print(tab_est, row.names = FALSE)

  # Equation-specific outlier counts
  nu11_d <- fit_dslcn$pi_vec[2L] + fit_dslcn$pi_vec[4L]
  nu12_d <- fit_dslcn$pi_vec[3L] + fit_dslcn$pi_vec[4L]
  out_o <- if (nu11_d <= 0.5 && fit_dslcn$nu21 < 0.999) fit_dslcn$eps1_hat > 0.5 else rep(FALSE, length(C))
  out_s <- if (nu12_d <= 0.5 && fit_dslcn$nu22 < 0.999) fit_dslcn$eps2_hat > 0.5 else rep(FALSE, length(C))
  cat("\nEquation-Specific Outlier Classification (DSLcn, threshold 0.5):\n")
  cat(sprintf("  Outcome outliers (all / C=1): %d / %d\n", sum(out_o), sum(out_o[C == 1L])))
  cat(sprintf("  Selection outliers (all / C=1 / C=0): %d / %d / %d\n",
              sum(out_s), sum(out_s[C == 1L]), sum(out_s[C == 0L])))
  cat(sprintf("  Joint (both) outliers: %d | SLcn global outliers (C=1): %d\n",
              sum(out_o & out_s), sum(fit_slcn$eps1_hat[C == 1L] > 0.5)))

  list(comp = comp, tab_est = tab_est,
       fits = list(SLn = fit_sln, SLt = fit_slt, SLcn = fit_slcn,
                   IDSLcn = fit_idslcn, DSLcn = fit_dslcn),
       lrt_dslcn_vs_slcn = lrt_dslcn_vs_slcn)
}

# ------------------------------------------------------------------------------
# Application 1: Mroz (1987) (Lim et al. 2026 Table 1 specification)
# ------------------------------------------------------------------------------
data("Mroz87", package = "sampleSelection")
C_mroz  <- as.integer(Mroz87$lfp == 1)
V1_mroz <- ifelse(C_mroz == 1L, log(Mroz87$wage), NA_real_)
X_mroz  <- model.matrix(~ educ + city, data = Mroz87)
W_mroz  <- model.matrix(~ huswage + kids5 + mtr + fatheduc + educ + city, data = Mroz87)

res_mroz <- analyze_dataset("Mroz (1987) Female Labor Force Participation",
                            X_mroz, W_mroz, V1_mroz, C_mroz, majority_typical = FALSE)

# Parallel Parametric Bootstrap for Boundary LRT (H0: SLcn vs H1: DSLcn) on Mroz87
B_boot <- 199L
n_cores <- max(1L, min(5L, parallel::detectCores(logical = FALSE) - 1L))
cat(sprintf("\nRunning %d parametric bootstrap replicates for Mroz (SLcn vs DSLcn) on %d cores...\n",
            B_boot, n_cores))

cl <- makeCluster(n_cores)
clusterSetRNGStream(cl, iseed = 20261214L)
clusterEvalQ(cl, { SKIP_PKG_CHECK <- TRUE; source("DSLcn_engine.R") })
slcn_mroz <- res_mroz$fits$SLcn
clusterExport(cl, c("X_mroz", "W_mroz", "slcn_mroz"), envir = environment())

boot_lrt <- parSapply(cl, 1:B_boot, function(b) {
  d_b <- rDSLcn(nrow(X_mroz), beta = slcn_mroz$beta, gamma = slcn_mroz$gamma,
                sigma = slcn_mroz$sigma, rho = slcn_mroz$rho,
                pi_vec = slcn_mroz$pi_vec, nu21 = slcn_mroz$nu21, nu22 = slcn_mroz$nu22,
                X = X_mroz, W = W_mroz)
  f0 <- fit_DSLcn_hybrid(d_b$X, d_b$W, d_b$V1, d_b$C, "SLcn",
                         ecm_iter = 150, compute_se = FALSE, n_starts = 2L)
  f1 <- fit_DSLcn_hybrid(d_b$X, d_b$W, d_b$V1, d_b$C, "DSLcn",
                         ecm_iter = 150, compute_se = FALSE, n_starts = 2L)
  2 * (f1$loglik - f0$loglik)
})
stopCluster(cl)
gc()

p_boot <- (1 + sum(boot_lrt >= res_mroz$lrt_dslcn_vs_slcn)) / (B_boot + 1)
cat(sprintf("Mroz87 Boundary LRT = %.3f | Bootstrap 95%% quantile = %.3f | p_boot = %.4f\n",
            res_mroz$lrt_dslcn_vs_slcn, quantile(boot_lrt, 0.95), p_boot))

# ------------------------------------------------------------------------------
# Application 2: RAND Health Insurance Experiment (Cameron & Trivedi 2005)
# ------------------------------------------------------------------------------
data("RandHIE", package = "sampleSelection")
sub_rand <- RandHIE[RandHIE$year == 2 & !is.na(RandHIE$educdec), ]
C_rand  <- as.integer(sub_rand$binexp == 1)
V1_rand <- ifelse(C_rand == 1L, sub_rand$lnmeddol, NA_real_)
# Standardize continuous regressors for numerical stability across 17 covariates
rhs_rand <- ~ logc + idp + lpi + fmde + physlm + disea + hlthg + hlthf +
  hlthp + linc + lfam + educdec + xage + female + child + fchild + black
X_rand <- model.matrix(rhs_rand, data = sub_rand)
W_rand <- X_rand

res_rand <- analyze_dataset("RAND Health Insurance Experiment (Year 2)",
                            X_rand, W_rand, V1_rand, C_rand, majority_typical = FALSE)

saveRDS(list(mroz = res_mroz, boot_lrt_mroz = boot_lrt, p_boot_mroz = p_boot,
             rand = res_rand),
        file = "results_realdata.rds")
cat("\nReal data results saved to 'results_realdata.rds'.\n")