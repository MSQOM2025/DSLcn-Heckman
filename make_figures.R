# ==============================================================================
# make_figures.R
# Generates 3 publication-ready PDF figures directly from saved .rds outputs
# ==============================================================================

source("DSLcn_engine.R")

# ------------------------------------------------------------------------------
# Figure 1: Generalized Inverse Mills Ratio lambda^DCN(u) & Derivative
# ------------------------------------------------------------------------------
lambda_dcn <- function(u, pi_vec, nu21, nu22) {
  a_vec <- c(0, 1, 0, 1); b_vec <- c(0, 0, 1, 1)
  nu12 <- pi_vec[3L] + pi_vec[4L]
  denom <- pmax((1 - nu12) * pnorm(u) + nu12 * pnorm(sqrt(nu22) * u), 1e-300)
  num <- numeric(length(u))
  d_num <- numeric(length(u))
  for (m in 1:4) {
    a <- a_vec[m]; b <- b_vec[m]
    sc <- nu22^(b / 2)
    ph <- dnorm(sc * u)
    num   <- num   + pi_vec[m] * (nu21^(-a / 2)) * ph
    d_num <- d_num + pi_vec[m] * (nu21^(-a / 2)) * (nu22^b) * u * ph
  }
  lam <- num / denom
  d_denom <- (1 - nu12) * dnorm(u) + nu12 * sqrt(nu22) * dnorm(sqrt(nu22) * u)
  dlam <- -d_num / denom - lam * (d_denom / denom)
  list(lam = lam, dlam = dlam)
}

u_grid <- seq(-4.5, 4.5, length.out = 400)
res_sln   <- lambda_dcn(u_grid, c(1, 0, 0, 0), 1, 1)
res_slcn  <- lambda_dcn(u_grid, c(0.80, 0, 0, 0.20), 0.15, 0.15)
res_out   <- lambda_dcn(u_grid, c(0.75, 0.20, 0.00, 0.05), 0.08, 0.50)
res_sel   <- lambda_dcn(u_grid, c(0.75, 0.00, 0.20, 0.05), 0.50, 0.08)

pdf("fig_lambda_dcn.pdf", width = 8.2, height = 3.8)
par(mfrow = c(1, 2), mar = c(4.2, 4.4, 2.2, 1.0), las = 1)

plot(u_grid, res_sln$lam, type = "l", lwd = 2, lty = 1, col = "black",
     ylim = c(0, max(res_out$lam, res_sel$lam)),
     xlab = expression(u == w^T * gamma),
     ylab = expression(lambda^{DCN}*(u)),
     main = expression("(a) Generalized correction " * lambda^{DCN}*(u)))
lines(u_grid, res_slcn$lam, lwd = 2, lty = 2, col = "gray40")
lines(u_grid, res_out$lam,  lwd = 2, lty = 3, col = "blue3")
lines(u_grid, res_sel$lam,  lwd = 2, lty = 4, col = "firebrick3")
legend("topright", bty = "n", cex = 0.78, lwd = 2,
       lty = c(1, 2, 3, 4), col = c("black", "gray40", "blue3", "firebrick3"),
       legend = c("SLn",
                  "SLcn (nu1=0.20, nu2=0.15)",
                  "Outcome-heavy (nu21=0.08, nu22=0.50)",
                  "Selection-heavy (nu21=0.50, nu22=0.08)"))

plot(u_grid, res_sln$dlam, type = "l", lwd = 2, lty = 1, col = "black",
     ylim = c(min(res_out$dlam, res_sel$dlam, -1.2), 0.05),
     xlab = expression(u == w^T * gamma),
     ylab = expression(lambda*"'"^{DCN}*(u)),
     main = expression("(b) Derivative " * lambda*"'"^{DCN}*(u)))
lines(u_grid, res_slcn$dlam, lwd = 2, lty = 2, col = "gray40")
lines(u_grid, res_out$dlam,  lwd = 2, lty = 3, col = "blue3")
lines(u_grid, res_sel$dlam,  lwd = 2, lty = 4, col = "firebrick3")
dev.off()

# ------------------------------------------------------------------------------
# Figure 2: Monte Carlo Estimation Error Boxplots (n = 2000, R = 250)
# ------------------------------------------------------------------------------
sim_dsl <- readRDS("sim_study1_DSLcn_n2000.rds")$raw
sim_det <- readRDS("sim_study1_DE_t_n2000.rds")$raw

get_err <- function(raw, true_rho = 0.6, true_b1 = 1.0) {
  list(
    rho = data.frame(
      SLn   = sapply(raw, `[[`, "rho_sln")   - true_rho,
      SLt   = sapply(raw, `[[`, "rho_slt")   - true_rho,
      SLcn  = sapply(raw, `[[`, "rho_slcn")  - true_rho,
      DSLcn = sapply(raw, `[[`, "rho_dslcn") - true_rho
    ),
    b1 = data.frame(
      SLn   = sapply(raw, function(x) x$beta_sln[1])   - true_b1,
      SLt   = sapply(raw, function(x) x$beta_slt[1])   - true_b1,
      SLcn  = sapply(raw, function(x) x$beta_slcn[1])  - true_b1,
      DSLcn = sapply(raw, function(x) x$beta_dslcn[1]) - true_b1
    )
  )
}

e_dsl <- get_err(sim_dsl)
e_det <- get_err(sim_det)

pdf("fig_sim_rmse.pdf", width = 8.4, height = 5.8)
par(mfrow = c(2, 2), mar = c(3.2, 4.2, 2.4, 1.0), las = 1)

boxplot(e_dsl$b1, ylab = expression(hat(beta)[1] - beta[1]),
        main = expression("(a) DSLcn DGP (n=2000): " * beta[1] * " error"),
        col = c("gray90", "gray80", "gray70", "steelblue3"))
abline(h = 0, lty = 2, col = "red3")

boxplot(e_dsl$rho, ylab = expression(hat(rho) - rho),
        main = expression("(b) DSLcn DGP (n=2000): " * rho * " error"),
        col = c("gray90", "gray80", "gray70", "steelblue3"))
abline(h = 0, lty = 2, col = "red3")

boxplot(e_det$b1, ylab = expression(hat(beta)[1] - beta[1]),
        main = expression("(c) DE-t DGP (n=2000): " * beta[1] * " error"),
        col = c("gray90", "gray80", "gray70", "steelblue3"))
abline(h = 0, lty = 2, col = "red3")

boxplot(e_det$rho, ylab = expression(hat(rho) - rho),
        main = expression("(d) DE-t DGP (n=2000): " * rho * " error"),
        col = c("gray90", "gray80", "gray70", "steelblue3"))
abline(h = 0, lty = 2, col = "red3")
dev.off()

# ------------------------------------------------------------------------------
# Figure 3: Real-Data Residuals & Posterior Outlier Diagnostics (Mroz87)
# ------------------------------------------------------------------------------
rd <- readRDS("results_realdata.rds")
fit_m <- rd$mroz$fits$DSLcn

data("Mroz87", package = "sampleSelection")
C_m  <- as.integer(Mroz87$lfp == 1)
V1_m <- ifelse(C_m == 1L, log(Mroz87$wage), NA_real_)
X_m  <- model.matrix(~ educ + city, data = Mroz87)
W_m  <- model.matrix(~ huswage + kids5 + mtr + fatheduc + educ + city, data = Mroz87)

idx1 <- which(C_m == 1L)
u_m  <- as.numeric(W_m[idx1, ] %*% fit_m$gamma)
fitted_m <- as.numeric(X_m[idx1, ] %*% fit_m$beta) +
  fit_m$rho * fit_m$sigma * lambda_dcn(u_m, fit_m$pi_vec, fit_m$nu21, fit_m$nu22)$lam
resid_m  <- V1_m[idx1] - fitted_m
out_o_m  <- fit_m$eps1_hat[idx1] > 0.5

pdf("fig_realdata_outliers.pdf", width = 8.4, height = 3.8)
par(mfrow = c(1, 2), mar = c(4.2, 4.4, 2.2, 1.0), las = 1)

plot(fitted_m[!out_o_m], resid_m[!out_o_m], pch = 19, col = "gray60", cex = 0.65,
     xlim = range(fitted_m), ylim = range(resid_m),
     xlab = "Fitted conditional log-wage", ylab = "Ordinary residual",
     main = "(a) Mroz (1987): Residuals & outcome outliers")
points(fitted_m[out_o_m], resid_m[out_o_m], pch = 19, col = "black",
       cex = 0.6 + 1.4 * fit_m$eps1_hat[idx1][out_o_m])
abline(h = 0, lty = 2, col = "gray35")
legend("bottomleft", bty = "n", pch = 19, col = c("gray60", "black"),
       cex = 0.8, legend = c("Inlier (eps1 <= 0.5)", "Outlier (eps1 > 0.5)"))

plot(fit_m$eps1_hat[idx1], fit_m$eps2_hat[idx1], pch = 19,
     col = ifelse(out_o_m, "black", "gray65"), cex = 0.7,
     xlim = c(0, 1), ylim = c(0, 1),
     xlab = expression(hat(epsilon)[1*i] * " (outcome outlier prob.)"),
     ylab = expression(hat(epsilon)[2*i] * " (selection outlier prob.)"),
     main = "(b) Mroz (1987): Joint posterior outlier probs.")
abline(v = 0.5, h = 0.5, lty = 2, col = "gray40")
dev.off()

cat("Saved: fig_lambda_dcn.pdf, fig_sim_rmse.pdf, fig_realdata_outliers.pdf\n")