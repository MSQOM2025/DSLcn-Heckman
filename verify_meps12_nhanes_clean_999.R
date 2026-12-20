# ==============================================================================
# verify_meps12_nhanes_clean.R (~60-90 seconds)
# 1) Checks NHANES on clean adults (age >= 20, educ <= 5)
# 2) Runs full table + SEs + B=99 parallel bootstrap LRT on MEPS2012 dvexpend
# ==============================================================================

source("DSLcn_engine.R")
library(parallel)

# Make sure fast polish_bfgs_model from screen_real_datasets.R is active:
# (If starting a fresh R session, source screen_real_datasets.R definitions or paste polish_bfgs_model)

# 1) Clean NHANES check (adults age >= 20, valid educ <= 5)
data("nhanes", package = "ssmodels")
nhanes <- as.data.frame(nhanes)
nh_adult <- nhanes[!is.na(nhanes$age) & nhanes$age >= 20 &
                     !is.na(nhanes$educ) & nhanes$educ <= 5 &
                     !is.na(nhanes$gender) & !is.na(nhanes$race) &
                     !is.na(nhanes$Income) & !is.na(nhanes$bmi), ]
C_nh <- as.integer(!is.na(nh_adult$sbp))
V_nh <- ifelse(C_nh == 1L, log(nh_adult$sbp), NA_real_)
X_nh <- model.matrix(~ age + gender + factor(educ) + factor(race) + bmi, data = nh_adult)
W_nh <- model.matrix(~ age + gender + factor(educ) + factor(race) + bmi + Income, data = nh_adult)

f_nh_slcn  <- fit_DSLcn_hybrid(X_nh, W_nh, V_nh, C_nh, "SLcn",  nu_min = 0.01, ecm_iter = 100, majority_typical = TRUE, n_starts = 2L)
f_nh_id    <- fit_DSLcn_hybrid(X_nh, W_nh, V_nh, C_nh, "IDSLcn",nu_min = 0.01, ecm_iter = 100, majority_typical = TRUE, n_starts = 2L)
f_nh_dslcn <- fit_DSLcn_hybrid(X_nh, W_nh, V_nh, C_nh, "DSLcn", nu_min = 0.01, ecm_iter = 120, majority_typical = TRUE, n_starts = 3L)

cat("=== CLEAN ADULT NHANES (n =", nrow(nh_adult), ", obs =", round(100*mean(C_nh),1), "%) ===\n")
cat(sprintf("SLcn   -> ll=%.2f | AIC=%.2f | BIC=%.2f | rho=%.4f | nu2=%.4f\n",
            f_nh_slcn$loglik, f_nh_slcn$AIC, f_nh_slcn$BIC, f_nh_slcn$rho, f_nh_slcn$nu21))
cat(sprintf("IDSLcn -> ll=%.2f | AIC=%.2f | BIC=%.2f | rho=%.4f | nu21=%.4f, nu22=%.4f\n",
            f_nh_id$loglik, f_nh_id$AIC, f_nh_id$BIC, f_nh_id$rho, f_nh_id$nu21, f_nh_id$nu22))
cat(sprintf("DSLcn  -> ll=%.2f | AIC=%.2f | BIC=%.2f | rho=%.4f | pi=(%.3f,%.3f,%.3f,%.3f) | nu21=%.4f, nu22=%.4f\n",
            f_nh_dslcn$loglik, f_nh_dslcn$AIC, f_nh_dslcn$BIC, f_nh_dslcn$rho,
            f_nh_dslcn$pi_vec[1], f_nh_dslcn$pi_vec[2], f_nh_dslcn$pi_vec[3], f_nh_dslcn$pi_vec[4],
            f_nh_dslcn$nu21, f_nh_dslcn$nu22))

# 2) Full analysis + B=99 bootstrap on MEPS2012 dvexpend (n = 10638)
data("meps", package = "GJRM.data")
meps <- as.data.frame(meps)
meps$linc <- log1p(pmax(meps$income, 0))
C1 <- as.integer(meps$dvisit > 0 & !is.na(meps$dvexpend) & meps$dvexpend > 0)
V1 <- ifelse(C1 == 1L, log(meps$dvexpend), NA_real_)
X1 <- model.matrix(~ general + mental + bmi + age + gender + education +
                     hypertension + hyperlipidemia + factor(region) + factor(ethnicity), data = meps)
W1 <- model.matrix(~ general + mental + bmi + age + gender + education +
                     hypertension + hyperlipidemia + factor(region) + factor(ethnicity) + linc, data = meps)

f1_sln   <- fit_DSLcn_hybrid(X1, W1, V1, C1, "SLn",    nu_min = 0.01, ecm_iter = 80,  majority_typical = TRUE)
f1_slt   <- fit_SLt(X1, W1, V1, C1)
f1_slcn  <- fit_DSLcn_hybrid(X1, W1, V1, C1, "SLcn",   nu_min = 0.01, ecm_iter = 100, majority_typical = TRUE, n_starts = 2L)
f1_id    <- fit_DSLcn_hybrid(X1, W1, V1, C1, "IDSLcn", nu_min = 0.01, ecm_iter = 100, majority_typical = TRUE, n_starts = 2L)
f1_dslcn <- fit_DSLcn_hybrid(X1, W1, V1, C1, "DSLcn",  nu_min = 0.01, ecm_iter = 120, majority_typical = TRUE, n_starts = 3L)

cat("\n=== MEPS2012 dvexpend FULL SUMMARY ===\n")
tab_m12 <- data.frame(
  Param    = c(paste0("O_", colnames(X1)), paste0("S_", colnames(W1)),
               "sigma", "rho", "pi00", "pi10", "pi01", "pi11", "nu21(nu)", "nu22"),
  SLn      = round(c(f1_sln$beta, f1_sln$gamma, f1_sln$sigma, f1_sln$rho, f1_sln$pi_vec, f1_sln$nu21, f1_sln$nu22), 4),
  SLt      = round(c(f1_slt$beta, f1_slt$gamma, f1_slt$sigma, f1_slt$rho, NA, NA, NA, NA, f1_slt$nu, NA), 4),
  SLcn     = round(c(f1_slcn$beta, f1_slcn$gamma, f1_slcn$sigma, f1_slcn$rho, f1_slcn$pi_vec, f1_slcn$nu21, f1_slcn$nu22), 4),
  IDSLcn   = round(c(f1_id$beta, f1_id$gamma, f1_id$sigma, f1_id$rho, f1_id$pi_vec, f1_id$nu21, f1_id$nu22), 4),
  DSLcn    = round(c(f1_dslcn$beta, f1_dslcn$gamma, f1_dslcn$sigma, f1_dslcn$rho, f1_dslcn$pi_vec, f1_dslcn$nu21, f1_dslcn$nu22), 4),
  DSLcn_SE = round(c(f1_dslcn$se[1:(ncol(X1)+ncol(W1)+2L)], NA, f1_dslcn$se[c("pi10","pi01","pi11","nu21","nu22")]), 4)
)
print(tab_m12, row.names = FALSE)

out1 <- f1_dslcn$eps1_hat > 0.5
out2 <- f1_dslcn$eps2_hat > 0.5
cat(sprintf("Outliers (C=1) -> Outcome-only: %d | Selection-only: %d | Joint: %d | Selection(C=0): %d\n",
            sum(out1[C1==1] & !out2[C1==1]),
            sum(!out1[C1==1] & out2[C1==1]),
            sum(out1[C1==1] & out2[C1==1]),
            sum(out2[C1==0])))

# Parallel bootstrap (B = 99) for LRT(DSLcn vs SLcn) on MEPS2012
lrt_obs <- 2 * (f1_dslcn$loglik - f1_slcn$loglik)
B_boot <- 999L
n_cores <- max(1L, min(5L, parallel::detectCores(logical = FALSE) - 1L))
cat(sprintf("\nRunning %d parametric bootstrap replicates for MEPS2012 (SLcn vs DSLcn) on %d cores...\n",
            B_boot, n_cores))
time_start <- Sys.time()
cat("Bootstrap started at:",
    format(time_start, "%Y-%m-%d %H:%M:%S"), "\n")

cl <- makeCluster(n_cores)
clusterSetRNGStream(cl, iseed = 20261219L)
clusterEvalQ(cl, { SKIP_PKG_CHECK <- TRUE; source("DSLcn_engine.R") })
clusterExport(cl, c("X1", "W1", "f1_slcn", "polish_bfgs_model"), envir = environment())

boot_lrt_m12 <- parSapply(cl, 1:B_boot, function(b) {
  d_b <- rDSLcn(nrow(X1), f1_slcn$beta, f1_slcn$gamma, f1_slcn$sigma, f1_slcn$rho,
                f1_slcn$pi_vec, f1_slcn$nu21, f1_slcn$nu22, X = X1, W = W1)
  f0 <- fit_DSLcn_hybrid(d_b$X, d_b$W, d_b$V1, d_b$C, "SLcn",  nu_min = 0.01, ecm_iter = 80,  majority_typical = TRUE, compute_se = FALSE, n_starts = 1L)
  f1 <- fit_DSLcn_hybrid(d_b$X, d_b$W, d_b$V1, d_b$C, "DSLcn", nu_min = 0.01, ecm_iter = 80,  majority_typical = TRUE, compute_se = FALSE, n_starts = 2L)
  2 * (f1$loglik - f0$loglik)
})
stopCluster(cl)
gc()

p_boot_m12 <- (1 + sum(boot_lrt_m12 >= lrt_obs)) / (B_boot + 1)

time_end <- Sys.time()
elapsed <- difftime(time_end, time_start, units = "mins")

cat("Bootstrap finished at:",
    format(time_end, "%Y-%m-%d %H:%M:%S"), "\n")

cat(sprintf("Total Bootstrap time: %.2f minutes\n",
            as.numeric(elapsed)))

cat(sprintf("MEPS2012 Boundary LRT = %.3f | Bootstrap 95%% quantile = %.3f | p_boot = %.4f\n",
            lrt_obs, quantile(boot_lrt_m12, 0.95), p_boot_m12))

saveRDS(list(nh_adult = list(slcn = f_nh_slcn, id = f_nh_id, dslcn = f_nh_dslcn),
             meps12 = list(sln=f1_sln, slt=f1_slt, slcn=f1_slcn, id=f1_id, dslcn=f1_dslcn,
                           tab=tab_m12, boot_lrt=boot_lrt_m12, p_boot=p_boot_m12)),
        file = "results_meps12_nhanes_99.rds")
neg_idx <- which(boot_lrt_m12 < 0)

cat("Negative LRT values:\n")
print(boot_lrt_m12[neg_idx])

cat("\nMinimum LRT:", min(boot_lrt_m12), "\n")
cat("Maximum LRT:", max(boot_lrt_m12), "\n")
cat("5% quantile:", quantile(boot_lrt_m12, 0.05), "\n")
cat("50% quantile:", quantile(boot_lrt_m12, 0.50), "\n")
cat("95% quantile:", quantile(boot_lrt_m12, 0.95), "\n")

rd12 <- readRDS("results_meps12_nhanes.rds")
bl <- rd12$meps12$boot_lrt
cat("Summary of 999 bootstrap LRTs:\n")
print(summary(bl))
cat("Count < -1e-4:", sum(bl < -1e-4), "| Min:", min(bl), "\n")
cat("Quantiles (90%, 95%, 99%):", round(quantile(bl, c(0.90, 0.95, 0.99)), 3), "\n")
cat("Top 10 values:", round(sort(bl, decreasing = TRUE)[1:10], 3), "\n")