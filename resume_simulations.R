# ==============================================================================
# resume_simulations.R
# Safely resumes ONLY missing Monte Carlo cells and prints all 16 summaries
# ==============================================================================

source("DSLcn_engine.R")
library(parallel)

# Detect R_mc automatically from an existing saved file
existing_files <- list.files(pattern = "^sim_study1_.*\\.rds$")
stopifnot(length(existing_files) > 0L)
sample_obj <- readRDS(existing_files[1L])
R_mc <- length(sample_obj$raw)
cat(sprintf("Detected R_mc = %d from %s.\n", R_mc, existing_files[1L]))

n_cores <- max(1L, min(5L, parallel::detectCores(logical = FALSE) - 1L))

beta_true  <- c(1.0, 0.8)
gamma_base <- c(0.4, 0.5, -1.2)
sigma_true <- 1.0
rho_true   <- 0.6

make_design <- function(n) {
  x1 <- runif(n, -1.5, 1.5)
  X  <- cbind(1, x1)
  W  <- cbind(1, x1, rnorm(n, 0, 1.5))
  list(X = X, W = W)
}

one_rep <- function(rep_id, scenario, n, gamma_vec, rho_val) {
  des <- make_design(n)
  if (scenario == "Normal") {
    d <- rDSLcn(n, beta_true, gamma_vec, sigma_true, rho_val,
                c(1, 0, 0, 0), 1, 1, X = des$X, W = des$W)
  } else if (scenario == "SLcn") {
    d <- rDSLcn(n, beta_true, gamma_vec, sigma_true, rho_val,
                c(0.85, 0, 0, 0.15), 0.10, 0.10, X = des$X, W = des$W)
  } else if (scenario == "DSLcn") {
    d <- rDSLcn(n, beta_true, gamma_vec, sigma_true, rho_val,
                c(0.65, 0.15, 0.12, 0.08), 0.08, 0.12, X = des$X, W = des$W)
  } else if (scenario == "DE_t") {
    d <- rDE_t(n, beta_true, gamma_vec, sigma_true, rho_val,
               df1 = 2.5, df2 = 8.0, X = des$X, W = des$W)
  }

  f_sln   <- fit_DSLcn_hybrid(d$X, d$W, d$V1, d$C, "SLn",    ecm_iter = 150, compute_se = FALSE)
  f_slt   <- fit_SLt(d$X, d$W, d$V1, d$C, compute_se = FALSE)
  f_slcn  <- fit_DSLcn_hybrid(d$X, d$W, d$V1, d$C, "SLcn",   ecm_iter = 150, compute_se = FALSE, n_starts = 2L)
  f_id    <- fit_DSLcn_hybrid(d$X, d$W, d$V1, d$C, "IDSLcn", ecm_iter = 150, compute_se = FALSE, n_starts = 2L)
  f_dslcn <- fit_DSLcn_hybrid(d$X, d$W, d$V1, d$C, "DSLcn",  ecm_iter = 180, compute_se = TRUE,  n_starts = 3L)

  aics <- c(SLn = f_sln$AIC, SLt = f_slt$AIC, SLcn = f_slcn$AIC,
            IDSLcn = f_id$AIC, DSLcn = f_dslcn$AIC)
  bics <- c(SLn = f_sln$BIC, SLt = f_slt$BIC, SLcn = f_slcn$BIC,
            IDSLcn = f_id$BIC, DSLcn = f_dslcn$BIC)

  idx1 <- which(d$C == 1L)
  nu11_h <- f_dslcn$pi_vec[2L] + f_dslcn$pi_vec[4L]
  nu12_h <- f_dslcn$pi_vec[3L] + f_dslcn$pi_vec[4L]
  out1 <- (nu11_h <= 0.5) & (f_dslcn$eps1_hat > 0.5)
  out2 <- (nu12_h <= 0.5) & (f_dslcn$eps2_hat > 0.5)

  tpr1 <- if (sum(d$a_true[idx1] == 1L) > 0) mean(out1[idx1][d$a_true[idx1] == 1L]) else NA_real_
  fpr1 <- if (sum(d$a_true[idx1] == 0L) > 0) mean(out1[idx1][d$a_true[idx1] == 0L]) else NA_real_
  sep1 <- mean(f_dslcn$eps1_hat[idx1][d$a_true[idx1] == 1L]) -
    mean(f_dslcn$eps1_hat[idx1][d$a_true[idx1] == 0L])
  sep2 <- mean(f_dslcn$eps2_hat[d$b_true == 1L]) -
    mean(f_dslcn$eps2_hat[d$b_true == 0L])

  list(
    beta_sln = f_sln$beta, rho_sln = f_sln$rho,
    beta_slt = f_slt$beta, rho_slt = f_slt$rho,
    beta_slcn = f_slcn$beta, rho_slcn = f_slcn$rho,
    beta_dslcn = f_dslcn$beta, gamma_dslcn = f_dslcn$gamma,
    sigma_dslcn = f_dslcn$sigma, rho_dslcn = f_dslcn$rho,
    pi_dslcn = f_dslcn$pi_vec, nu21_dslcn = f_dslcn$nu21, nu22_dslcn = f_dslcn$nu22,
    se_dslcn = f_dslcn$se,
    aic_win = names(which.min(aics)),
    bic_win = names(which.min(bics)),
    lrt_slcn = 2 * (f_dslcn$loglik - f_slcn$loglik),
    tpr1 = tpr1, fpr1 = fpr1, sep1 = sep1, sep2 = sep2,
    miss_rate = 1 - mean(d$C)
  )
}

summarize_cell <- function(res_list, label, rho_val = 0.6) {
  ext <- function(field) do.call(rbind, lapply(res_list, `[[`, field))
  b_dsl  <- ext("beta_dslcn"); g_dsl <- ext("gamma_dslcn")
  s_dsl  <- sapply(res_list, `[[`, "sigma_dslcn")
  r_dsl  <- sapply(res_list, `[[`, "rho_dslcn")
  pi_dsl <- ext("pi_dslcn")
  n21_d  <- sapply(res_list, `[[`, "nu21_dslcn")
  n22_d  <- sapply(res_list, `[[`, "nu22_dslcn")
  se_mat <- ext("se_dslcn")

  est_mat <- cbind(b_dsl, g_dsl, s_dsl, r_dsl, pi_dsl[, 2:4], n21_d, n22_d)
  colnames(est_mat) <- colnames(se_mat)
  # Also report median SE so boundary singularities (e.g. under Normal) remain transparent
  tab <- data.frame(
    Param    = colnames(est_mat),
    ME       = round(colMeans(est_mat, na.rm = TRUE), 4),
    SD       = round(apply(est_mat, 2L, sd, na.rm = TRUE), 4),
    MCSE     = round(colMeans(se_mat, na.rm = TRUE), 4),
    MCSE_med = round(apply(se_mat, 2L, median, na.rm = TRUE), 4)
  )

  rmse <- function(m, tr) sqrt(colMeans((t(t(m) - tr))^2, na.rm = TRUE))
  b_sln  <- ext("beta_sln");  r_sln  <- sapply(res_list, `[[`, "rho_sln")
  b_slt  <- ext("beta_slt");  r_slt  <- sapply(res_list, `[[`, "rho_slt")
  b_slcn <- ext("beta_slcn"); r_slcn <- sapply(res_list, `[[`, "rho_slcn")

  rmse_comp <- data.frame(
    Model  = c("SLn", "SLt", "SLcn", "DSLcn"),
    beta1  = round(c(rmse(b_sln[, 1, drop = FALSE], beta_true[1]),
                     rmse(b_slt[, 1, drop = FALSE], beta_true[1]),
                     rmse(b_slcn[, 1, drop = FALSE], beta_true[1]),
                     rmse(b_dsl[, 1, drop = FALSE], beta_true[1])), 4),
    beta2  = round(c(rmse(b_sln[, 2, drop = FALSE], beta_true[2]),
                     rmse(b_slt[, 2, drop = FALSE], beta_true[2]),
                     rmse(b_slcn[, 2, drop = FALSE], beta_true[2]),
                     rmse(b_dsl[, 2, drop = FALSE], beta_true[2])), 4),
    rho    = round(c(sqrt(mean((r_sln - rho_val)^2)),
                     sqrt(mean((r_slt - rho_val)^2)),
                     sqrt(mean((r_slcn - rho_val)^2)),
                     sqrt(mean((r_dsl - rho_val)^2))), 4)
  )

  aic_tab <- round(100 * prop.table(table(factor(sapply(res_list, `[[`, "aic_win"),
                                                 levels = c("SLn", "SLt", "SLcn", "IDSLcn", "DSLcn")))), 1)
  bic_tab <- round(100 * prop.table(table(factor(sapply(res_list, `[[`, "bic_win"),
                                                 levels = c("SLn", "SLt", "SLcn", "IDSLcn", "DSLcn")))), 1)

  tpr1_m <- mean(sapply(res_list, `[[`, "tpr1"), na.rm = TRUE)
  fpr1_m <- mean(sapply(res_list, `[[`, "fpr1"), na.rm = TRUE)
  sep1_m <- mean(sapply(res_list, `[[`, "sep1"), na.rm = TRUE)
  sep2_m <- mean(sapply(res_list, `[[`, "sep2"), na.rm = TRUE)
  miss_m <- 100 * mean(sapply(res_list, `[[`, "miss_rate"))

  cat("\n----------------------------------------------------------------------\n")
  cat("CELL:", label, sprintf("| Mean missing rate: %.1f%%\n", miss_m))
  cat("----------------------------------------------------------------------\n")
  print(tab, row.names = FALSE)
  cat("\nRMSE Comparison (beta1, beta2, rho):\n")
  print(rmse_comp, row.names = FALSE)
  cat("AIC selection (%): "); print(aic_tab)
  cat("BIC selection (%): "); print(bic_tab)
  cat(sprintf("Outlier checks -> TPR1: %.3f | FPR1: %.3f | sep1: %.3f | sep2: %.3f\n",
              tpr1_m, fpr1_m, sep1_m, sep2_m))

  list(param_tab = tab, rmse_comp = rmse_comp, aic = aic_tab, bic = bic_tab,
       outlier = c(tpr1 = tpr1_m, fpr1 = fpr1_m, sep1 = sep1_m, sep2 = sep2_m),
       miss_pct = miss_m)
}

run_cell_parallel <- function(cl, scenario, n, gamma_vec, rho_val, R_mc) {
  clusterExport(cl, c("scenario", "n", "gamma_vec", "rho_val",
                      "beta_true", "sigma_true", "make_design", "one_rep"),
                envir = environment())
  parLapply(cl, 1:R_mc, function(r) one_rep(r, scenario, n, gamma_vec, rho_val))
}

cl <- NULL
get_cl <- function() {
  if (is.null(cl)) {
    cl <<- makeCluster(n_cores)
    clusterSetRNGStream(cl, iseed = 20261215L)
    clusterEvalQ(cl, { SKIP_PKG_CHECK <- TRUE; source("DSLcn_engine.R") })
  }
  cl
}

# Study 1
study1 <- list()
for (scen in c("Normal", "SLcn", "DSLcn", "DE_t")) {
  for (n_val in c(500L, 1000L, 2000L)) {
    key <- sprintf("%s_n%d", scen, n_val)
    fname <- sprintf("sim_study1_%s.rds", key)
    if (file.exists(fname)) {
      cat(sprintf("[Loaded existing %s]\n", fname))
      obj <- readRDS(fname)
      summ <- summarize_cell(obj$raw, key, rho_true)
      study1[[key]] <- list(summary = summ, raw = obj$raw)
    } else {
      t0 <- proc.time()
      cat(sprintf("[Computing missing cell %s ...]\n", fname))
      raw <- run_cell_parallel(get_cl(), scen, n_val, gamma_base, rho_true, R_mc)
      summ <- summarize_cell(raw, key, rho_true)
      study1[[key]] <- list(summary = summ, raw = raw)
      saveRDS(study1[[key]], file = fname)
      cat(sprintf("  [Saved %s in %.1f sec]\n", fname, (proc.time() - t0)[3L]))
      gc()
    }
  }
}

# Study 2
study2_specs <- list(
  miss15 = list(scen = "DSLcn", n = 1000L, gamma = c(1.60, 0.5, -1.2), rho = 0.6),
  miss30 = list(scen = "DSLcn", n = 1000L, gamma = c(0.40, 0.5, -1.2), rho = 0.6),
  miss50 = list(scen = "DSLcn", n = 1000L, gamma = c(-0.35, 0.5, -1.2), rho = 0.6),
  rho0   = list(scen = "DSLcn", n = 1000L, gamma = c(0.40, 0.5, -1.2), rho = 0.0)
)

study2 <- list()
for (nm in names(study2_specs)) {
  sp <- study2_specs[[nm]]
  fname <- sprintf("sim_study2_%s.rds", nm)
  if (file.exists(fname)) {
    cat(sprintf("[Loaded existing %s]\n", fname))
    obj <- readRDS(fname)
    summ <- summarize_cell(obj$raw, paste0("Study2_", nm), sp$rho)
    study2[[nm]] <- list(summary = summ, raw = obj$raw)
  } else {
    t0 <- proc.time()
    cat(sprintf("[Computing missing cell %s ...]\n", fname))
    raw <- run_cell_parallel(get_cl(), sp$scen, sp$n, sp$gamma, sp$rho, R_mc)
    summ <- summarize_cell(raw, paste0("Study2_", nm), sp$rho)
    study2[[nm]] <- list(summary = summ, raw = raw)
    saveRDS(study2[[nm]], file = fname)
    cat(sprintf("  [Saved %s in %.1f sec]\n", fname, (proc.time() - t0)[3L]))
    gc()
  }
}

if (!is.null(cl)) stopCluster(cl)
saveRDS(list(study1 = lapply(study1, `[[`, "summary"),
             study2 = lapply(study2, `[[`, "summary")),
        file = "results_simulations_summary.rds")
cat("\nALL 16 MONTE CARLO CELLS COMPLETED AND SAVED.\n")