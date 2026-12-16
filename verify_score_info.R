# ==============================================================================
# Verification of Analytical Score Vector (Proposition 7) & Empirical Info
# Assumes functions from verify_DSLcn_ECM.R are loaded.
# ==============================================================================

# Individual observed log-likelihood contribution l_i(theta)
loglik_i_DSLcn <- function(X, W, V1, C, beta, gamma, sigma, rho,
                           pi_vec, nu21, nu22) {
  a_vec <- c(0, 1, 0, 1)
  b_vec <- c(0, 0, 1, 1)
  mu1 <- as.numeric(X %*% beta)
  mu2 <- as.numeric(W %*% gamma)
  nu12 <- pi_vec[3] + pi_vec[4]
  s1 <- sqrt(nu21)
  s2 <- sqrt(nu22)
  denom_rho <- sqrt(1 - rho^2)

  ll <- numeric(length(C))
  idx1 <- which(C == 1L)
  if (length(idx1) > 0) {
    M1 <- matrix(-Inf, nrow = length(idx1), ncol = 4)
    for (m in 1:4) {
      if (pi_vec[m] > 0) {
        sd1 <- sigma * (s1^(-a_vec[m]))
        Delta <- ((s2^b_vec[m]) * mu2[idx1] +
                    (rho / sigma) * (s1^a_vec[m]) * (V1[idx1] - mu1[idx1])) / denom_rho
        M1[, m] <- log(pi_vec[m]) +
          dnorm(V1[idx1], mean = mu1[idx1], sd = sd1, log = TRUE) +
          pnorm(Delta, log.p = TRUE)
      }
    }
    ll[idx1] <- logsumexp_rows(M1)
  }
  idx0 <- which(C == 0L)
  if (length(idx0) > 0) {
    M0 <- matrix(-Inf, nrow = length(idx0), ncol = 2)
    if (1 - nu12 > 0) M0[, 1] <- log(1 - nu12) + pnorm(-mu2[idx0], log.p = TRUE)
    if (nu12 > 0)     M0[, 2] <- log(nu12) + pnorm(-s2 * mu2[idx0], log.p = TRUE)
    ll[idx0] <- logsumexp_rows(M0)
  }
  ll
}

# Analytical individual score matrix S (n x (p + q + 7))
score_DSLcn <- function(X, W, V1, C, beta, gamma, sigma, rho,
                        pi_vec, nu21, nu22) {
  n <- length(C); p <- ncol(X); q <- ncol(W)
  a_vec <- c(0, 1, 0, 1)
  b_vec <- c(0, 0, 1, 1)
  mu1 <- as.numeric(X %*% beta)
  mu2 <- as.numeric(W %*% gamma)
  s1 <- sqrt(nu21); s2 <- sqrt(nu22)
  omr2 <- 1 - rho^2
  denom_rho <- sqrt(omr2)

  est <- estep_DSLcn(X, W, V1, C, beta, gamma, sigma, rho, pi_vec, nu21, nu22)
  z_hat <- est$z_hat
  Em <- compute_E_mats(est, mu1, mu2)
  r1_hat <- est$y1_hat - mu1
  r2_hat <- est$y2_hat - mu2

  # Compute z_tilde = z_hat / pi_ab without 0/0 division (Remark 5)
  ll_i <- loglik_i_DSLcn(X, W, V1, C, beta, gamma, sigma, rho, pi_vec, nu21, nu22)
  z_tilde <- matrix(0, n, 4)
  idx1 <- which(C == 1L)
  idx0 <- which(C == 0L)
  for (m in 1:4) {
    if (length(idx1) > 0) {
      sd1 <- sigma * (s1^(-a_vec[m]))
      Delta <- ((s2^b_vec[m]) * mu2[idx1] +
                  (rho / sigma) * (s1^a_vec[m]) * (V1[idx1] - mu1[idx1])) / denom_rho
      z_tilde[idx1, m] <- exp(dnorm(V1[idx1], mu1[idx1], sd1, log = TRUE) +
                                pnorm(Delta, log.p = TRUE) - ll_i[idx1])
    }
    if (length(idx0) > 0) {
      cb <- (s2^b_vec[m]) * mu2[idx0]
      z_tilde[idx0, m] <- exp(pnorm(-cb, log.p = TRUE) - ll_i[idx0])
    }
  }

  # Score blocks
  s_beta_fac  <- numeric(n)
  s_gamma_fac <- numeric(n)
  s_sigma     <- rep(-1 / sigma, n)
  s_rho       <- rep(rho / omr2, n)

  for (m in 1:4) {
    a <- a_vec[m]; b <- b_vec[m]
    sa <- s1^a; sb <- s2^b
    zm <- z_hat[, m]
    s_beta_fac  <- s_beta_fac  + zm * ((nu21^a) * r1_hat[, m] / sigma - rho * sa * sb * r2_hat[, m]) / (sigma * omr2)
    s_gamma_fac <- s_gamma_fac + zm * ((nu22^b) * r2_hat[, m] - (rho / sigma) * sa * sb * r1_hat[, m]) / omr2
    s_sigma     <- s_sigma     + zm * ((nu21^a) * Em$E11[, m] / (sigma^2) - rho * sa * sb * Em$E12[, m] / sigma) / (sigma * omr2)
    s_rho       <- s_rho       + zm * ((1 + rho^2) * sa * sb * Em$E12[, m] / sigma -
                                         rho * ((nu21^a) * Em$E11[, m] / (sigma^2) + (nu22^b) * Em$E22[, m])) / (omr2^2)
  }

  S_beta  <- X * s_beta_fac
  S_gamma <- W * s_gamma_fac
  S_pi    <- cbind(z_tilde[, 2] - z_tilde[, 1],
                   z_tilde[, 3] - z_tilde[, 1],
                   z_tilde[, 4] - z_tilde[, 1])

  # nu21: states (1,0) -> m=2 and (1,1) -> m=4
  s_nu21 <- numeric(n)
  for (m in c(2, 4)) {
    b <- b_vec[m]
    s_nu21 <- s_nu21 + 0.5 * z_hat[, m] *
      (1 / nu21 - (Em$E11[, m] / (sigma^2) - rho * (nu21^(-0.5)) * (s2^b) * Em$E12[, m] / sigma) / omr2)
  }

  # nu22: states (0,1) -> m=3 and (1,1) -> m=4
  s_nu22 <- numeric(n)
  for (m in c(3, 4)) {
    a <- a_vec[m]
    s_nu22 <- s_nu22 + 0.5 * z_hat[, m] *
      (1 / nu22 - (Em$E22[, m] - rho * (s1^a) * (nu22^(-0.5)) * Em$E12[, m] / sigma) / omr2)
  }

  S <- cbind(S_beta, S_gamma, s_sigma, s_rho, S_pi, s_nu21, s_nu22)
  colnames(S) <- c(paste0("beta", 1:p), paste0("gamma", 1:q),
                   "sigma", "rho", "pi10", "pi01", "pi11", "nu21", "nu22")
  S
}

# Numerical per-observation central-difference gradient of l_i(theta)
num_score_DSLcn <- function(X, W, V1, C, beta, gamma, sigma, rho,
                            pi_vec, nu21, nu22, eps = 1e-6) {
  p <- ncol(X); q <- ncol(W)
  theta <- c(beta, gamma, sigma, rho, pi_vec[2:4], nu21, nu22)
  n <- length(C)
  S_num <- matrix(0, n, length(theta))

  eval_ll_i <- function(th) {
    be <- th[1:p]
    ga <- th[(p + 1):(p + q)]
    sg <- th[p + q + 1]
    rh <- th[p + q + 2]
    p10 <- th[p + q + 3]; p01 <- th[p + q + 4]; p11 <- th[p + q + 5]
    p00 <- 1 - p10 - p01 - p11
    n21 <- th[p + q + 6]; n22 <- th[p + q + 7]
    loglik_i_DSLcn(X, W, V1, C, be, ga, sg, rh, c(p00, p10, p01, p11), n21, n22)
  }

  for (j in seq_along(theta)) {
    d <- numeric(length(theta)); d[j] <- eps
    S_num[, j] <- (eval_ll_i(theta + d) - eval_ll_i(theta - d)) / (2 * eps)
  }
  S_num
}

cat("======================================================================\n")
cat("STAGE 4 CHECK: ANALYTICAL SCORE VS NUMERICAL SCORE & EMPIRICAL INFO\n")
cat("======================================================================\n")

# 1. Exact per-unit check at an interior point (for both C=0 and C=1 units)
S_ana <- score_DSLcn(dat_wide$X, dat_wide$W, dat_wide$V1, dat_wide$C,
                     beta = c(0.95, 0.75), gamma = c(0.35, 0.45, -1.1),
                     sigma = 1.05, rho = 0.55, pi_vec = c(0.65, 0.15, 0.12, 0.08),
                     nu21 = 0.12, nu22 = 0.18)
S_num <- num_score_DSLcn(dat_wide$X, dat_wide$W, dat_wide$V1, dat_wide$C,
                         beta = c(0.95, 0.75), gamma = c(0.35, 0.45, -1.1),
                         sigma = 1.05, rho = 0.55, pi_vec = c(0.65, 0.15, 0.12, 0.08),
                         nu21 = 0.12, nu22 = 0.18)

max_err_col <- apply(abs(S_ana - S_num), 2, max)
cat("Max |S_analytical - S_numerical| across ALL n=1500 units by parameter:\n")
print(signif(max_err_col, 3))
stopifnot(max(max_err_col) < 1e-7)

# 2. Check score sum and SEs at an interior 4-state MLE (larger sample where pi11 > 0)
set.seed(20261216)
n_se <- 2500
x1_s <- runif(n_se, -1.5, 1.5)
X_s <- cbind(1, x1_s)
W_s <- cbind(1, x1_s, rnorm(n_se, 0, 1.5))
dat_s <- rDSLcn(n_se, beta = c(1.0, 0.8), gamma = c(0.4, 0.5, -1.2),
                sigma = 1.0, rho = 0.6, pi_vec = c(0.65, 0.13, 0.12, 0.10),
                nu21 = 0.08, nu22 = 0.12, X = X_s, W = W_s)

fit_s <- fit_DSLcn(dat_s$X, dat_s$W, dat_s$V1, dat_s$C, model = "DSLcn", tol = 1e-8, max_iter = 300)
par_s0 <- pack_par(fit_s$beta, fit_s$gamma, fit_s$sigma, fit_s$rho,
                   fit_s$pi_vec, fit_s$nu21, fit_s$nu22)
opt_s <- optim(par_s0, function(par) {
  u <- unpack_par(par, ncol(dat_s$X), ncol(dat_s$W))
  -loglik_DSLcn(dat_s$X, dat_s$W, dat_s$V1, dat_s$C,
                u$beta, u$gamma, u$sigma, u$rho, u$pi_vec, u$nu21, u$nu22)
}, method = "BFGS", control = list(maxit = 1000, reltol = 1e-13))
u_s <- unpack_par(opt_s$par, ncol(dat_s$X), ncol(dat_s$W))

S_mle <- score_DSLcn(dat_s$X, dat_s$W, dat_s$V1, dat_s$C,
                     u_s$beta, u_s$gamma, u_s$sigma, u_s$rho,
                     u_s$pi_vec, u_s$nu21, u_s$nu22)
cat("\nSum of analytical scores at MLE (should be ~0 for interior parameters):\n")
print(signif(colSums(S_mle), 3))

Ie <- crossprod(S_mle)
cat(sprintf("Empirical Info condition number: %.2e\n", kappa(Ie)))
se <- sqrt(diag(solve(Ie)))
est_vec <- c(u_s$beta, u_s$gamma, u_s$sigma, u_s$rho, u_s$pi_vec[2:4], u_s$nu21, u_s$nu22)
true_vec <- c(1.0, 0.8, 0.4, 0.5, -1.2, 1.0, 0.6, 0.13, 0.12, 0.10, 0.08, 0.12)
out_tab <- data.frame(True = true_vec, Est = round(est_vec, 4), SE = round(se, 4))
rownames(out_tab) <- colnames(S_mle)
print(out_tab)