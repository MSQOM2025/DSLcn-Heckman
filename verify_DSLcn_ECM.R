# ==============================================================================
# Numerical Verification of the DSLcn ECM Algorithm and CM-Steps
# Matches Version 3 of:
# "Mathematical Foundations, Likelihood Construction, and Identifiability of
#  the Dimension-Wise Contaminated Normal Heckman Selection Model (DSLcn)"
# ==============================================================================

set.seed(20261214)

# ------------------------------------------------------------------------------
# 0. Numerically Stable Helpers
# ------------------------------------------------------------------------------

logsumexp_rows <- function(M) {
  m <- apply(M, 1, max)
  m + log(rowSums(exp(M - m)))
}

# For Z <= -c: lambda0(c) = phi(c)/Phi(-c), delta0(c) = lambda0*(lambda0 - c)
mills_neg <- function(c_val) {
  lam <- numeric(length(c_val))
  del <- numeric(length(c_val))
  small <- (c_val <= 30)
  if (any(small)) {
    cs <- c_val[small]
    l <- exp(dnorm(cs, log = TRUE) - pnorm(-cs, log.p = TRUE))
    d <- l * (l - cs)
    lam[small] <- l
    del[small] <- pmin(pmax(d, 0), 1 - 1e-15)
  }
  if (any(!small)) {
    cl <- c_val[!small]
    l <- cl + 1 / cl - 2 / (cl^3) + 10 / (cl^5)
    d <- 1 - 1 / (cl^2) + 6 / (cl^4)
    lam[!small] <- l
    del[!small] <- pmin(pmax(d, 0), 1 - 1e-15)
  }
  list(lambda = lam, delta = del)
}

# For Z > -d: lambda1(d) = phi(d)/Phi(d) = lambda0(-d), delta1(d) = delta0(-d)
mills_pos <- function(d_val) {
  mills_neg(-d_val)
}

# ------------------------------------------------------------------------------
# 1. Data Generator: 4-State DCN2 Heckman Selection Model
# ------------------------------------------------------------------------------

rDSLcn <- function(n, beta, gamma, sigma, rho, pi_vec, nu21, nu22,
                   X = NULL, W = NULL) {
  stopifnot(abs(sum(pi_vec) - 1) < 1e-10, all(pi_vec >= 0))
  p <- length(beta)
  q <- length(gamma)
  if (is.null(X)) {
    x1 <- runif(n, -1.5, 1.5)
    X <- cbind(1, x1)
    if (p > 2) X <- cbind(X, matrix(rnorm(n * (p - 2)), n, p - 2))
  }
  if (is.null(W)) {
    w_excl <- rnorm(n, 0, 1)
    W <- cbind(X, w_excl)
    if (ncol(W) > q) W <- W[, 1:q, drop = FALSE]
  }

  states <- sample(1:4, size = n, replace = TRUE, prob = pi_vec)
  a_vec <- c(0, 1, 0, 1)
  b_vec <- c(0, 0, 1, 1)
  a_i <- a_vec[states]
  b_i <- b_vec[states]

  Sigma <- matrix(c(sigma^2, rho * sigma, rho * sigma, 1), 2, 2)
  L <- t(chol(Sigma))
  Z <- t(L %*% matrix(rnorm(2 * n), 2, n))

  eps1 <- (nu21^(-a_i / 2)) * Z[, 1]
  eps2 <- (nu22^(-b_i / 2)) * Z[, 2]

  Y1 <- as.numeric(X %*% beta) + eps1
  Y2 <- as.numeric(W %*% gamma) + eps2
  C  <- as.integer(Y2 > 0)
  V1 <- ifelse(C == 1L, Y1, NA_real_)

  list(X = X, W = W, V1 = V1, C = C, Y1_true = Y1, Y2_true = Y2,
       state_true = states, a_true = a_i, b_true = b_i)
}

# ------------------------------------------------------------------------------
# 2. Observed Log-Likelihood (Proposition 3)
# ------------------------------------------------------------------------------

loglik_DSLcn <- function(X, W, V1, C, beta, gamma, sigma, rho,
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

  # C == 1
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

  # C == 0
  idx0 <- which(C == 0L)
  if (length(idx0) > 0) {
    M0 <- matrix(-Inf, nrow = length(idx0), ncol = 2)
    if (1 - nu12 > 0) {
      M0[, 1] <- log(1 - nu12) + pnorm(-mu2[idx0], log.p = TRUE)
    }
    if (nu12 > 0) {
      M0[, 2] <- log(nu12) + pnorm(-s2 * mu2[idx0], log.p = TRUE)
    }
    ll[idx0] <- logsumexp_rows(M0)
  }

  sum(ll)
}

# ------------------------------------------------------------------------------
# 3. E-Step (Proposition 5) and Q-Function
# ------------------------------------------------------------------------------

estep_DSLcn <- function(X, W, V1, C, beta, gamma, sigma, rho,
                        pi_vec, nu21, nu22) {
  n <- length(C)
  a_vec <- c(0, 1, 0, 1)
  b_vec <- c(0, 0, 1, 1)
  mu1 <- as.numeric(X %*% beta)
  mu2 <- as.numeric(W %*% gamma)
  s1 <- sqrt(nu21)
  s2 <- sqrt(nu22)
  denom_rho <- sqrt(1 - rho^2)

  z_hat    <- matrix(0, n, 4)
  y1_hat   <- matrix(0, n, 4)
  y2_hat   <- matrix(0, n, 4)
  y1sq_hat <- matrix(0, n, 4)
  y2sq_hat <- matrix(0, n, 4)
  y1y2_hat <- matrix(0, n, 4)

  # C == 0
  idx0 <- which(C == 0L)
  if (length(idx0) > 0) {
    log_num0 <- matrix(-Inf, length(idx0), 4)
    for (m in 1:4) {
      if (pi_vec[m] > 0) {
        cb <- (s2^b_vec[m]) * mu2[idx0]
        log_num0[, m] <- log(pi_vec[m]) + pnorm(-cb, log.p = TRUE)
      }
    }
    lse0 <- logsumexp_rows(log_num0)
    z_hat[idx0, ] <- exp(log_num0 - lse0)

    for (m in 1:4) {
      cb <- (s2^b_vec[m]) * mu2[idx0]
      mp <- mills_neg(cb)
      lam0 <- mp$lambda
      del0 <- mp$delta

      y1h <- mu1[idx0] - rho * sigma * (s1^(-a_vec[m])) * lam0
      y2h <- mu2[idx0] - (s2^(-b_vec[m])) * lam0
      y1_hat[idx0, m] <- y1h
      y2_hat[idx0, m] <- y2h
      y1sq_hat[idx0, m] <- y1h^2 + (nu21^(-a_vec[m])) * (sigma^2) * (1 - (rho^2) * del0)
      y2sq_hat[idx0, m] <- y2h^2 + (nu22^(-b_vec[m])) * (1 - del0)
      y1y2_hat[idx0, m] <- y1h * y2h + rho * sigma * (s1^(-a_vec[m])) * (s2^(-b_vec[m])) * (1 - del0)
    }
  }

  # C == 1
  idx1 <- which(C == 1L)
  if (length(idx1) > 0) {
    log_num1 <- matrix(-Inf, length(idx1), 4)
    Delta_mat <- matrix(0, length(idx1), 4)
    mut_mat   <- matrix(0, length(idx1), 4)
    sigt_vec  <- numeric(4)

    for (m in 1:4) {
      sd1 <- sigma * (s1^(-a_vec[m]))
      mut <- mu2[idx1] + (rho / sigma) * (s1^a_vec[m]) * (s2^(-b_vec[m])) * (V1[idx1] - mu1[idx1])
      sigt <- (s2^(-b_vec[m])) * denom_rho
      Delta <- mut / sigt
      mut_mat[, m]   <- mut
      sigt_vec[m]    <- sigt
      Delta_mat[, m] <- Delta

      if (pi_vec[m] > 0) {
        log_num1[, m] <- log(pi_vec[m]) +
          dnorm(V1[idx1], mean = mu1[idx1], sd = sd1, log = TRUE) +
          pnorm(Delta, log.p = TRUE)
      }
    }
    lse1 <- logsumexp_rows(log_num1)
    z_hat[idx1, ] <- exp(log_num1 - lse1)

    for (m in 1:4) {
      mp <- mills_pos(Delta_mat[, m])
      lam1 <- mp$lambda
      del1 <- mp$delta
      sigt <- sigt_vec[m]

      y1h <- V1[idx1]
      y2h <- mut_mat[, m] + sigt * lam1
      y1_hat[idx1, m]   <- y1h
      y2_hat[idx1, m]   <- y2h
      y1sq_hat[idx1, m] <- y1h^2
      y1y2_hat[idx1, m] <- y1h * y2h
      y2sq_hat[idx1, m] <- y2h^2 + (sigt^2) * (1 - del1)
    }
  }

  list(z_hat = z_hat, y1_hat = y1_hat, y2_hat = y2_hat,
       y1sq_hat = y1sq_hat, y2sq_hat = y2sq_hat, y1y2_hat = y1y2_hat)
}

compute_E_mats <- function(est, mu1, mu2) {
  E11 <- est$y1sq_hat - 2 * est$y1_hat * mu1 + mu1^2
  E22 <- est$y2sq_hat - 2 * est$y2_hat * mu2 + mu2^2
  E12 <- est$y1y2_hat - est$y1_hat * mu2 - est$y2_hat * mu1 + mu1 * mu2
  list(E11 = E11, E22 = E22, E12 = E12)
}

Q_DSLcn <- function(est, X, W, beta, gamma, sigma, rho, pi_vec, nu21, nu22) {
  a_vec <- c(0, 1, 0, 1)
  b_vec <- c(0, 0, 1, 1)
  n <- nrow(X)
  mu1 <- as.numeric(X %*% beta)
  mu2 <- as.numeric(W %*% gamma)
  Em <- compute_E_mats(est, mu1, mu2)

  psi <- (sigma^2) * (1 - rho^2)
  rho_star <- rho * sigma
  s1 <- sqrt(nu21)
  s2 <- sqrt(nu22)

  z <- est$z_hat
  term_pi <- matrix(0, n, 4)
  for (m in 1:4) {
    pos <- z[, m] > 0
    if (any(pos)) {
      if (pi_vec[m] <= 0) return(-Inf)
      term_pi[pos, m] <- z[pos, m] * log(pi_vec[m])
    }
  }

  q_val <- sum(term_pi) - 0.5 * n * log(psi)
  for (m in 1:4) {
    a <- a_vec[m]; b <- b_vec[m]
    quad <- (s1^(2 * a)) * Em$E11[, m] -
      2 * rho_star * (s1^a) * (s2^b) * Em$E12[, m] +
      (sigma^2) * (s2^(2 * b)) * Em$E22[, m]
    q_val <- q_val + sum(z[, m] * (a * log(s1) + b * log(s2) - 0.5 * quad / psi))
  }
  q_val
}

# ------------------------------------------------------------------------------
# 4. CM-Steps (Proposition 6, Exhaustive CM-1..CM-5)
# ------------------------------------------------------------------------------

cm4_s1_update <- function(N1, A1, B1, rho_star, psi, s1_curr, nu_min) {
  s_min <- sqrt(nu_min)
  if (N1 <= 0) return(s1_curr)
  c1 <- rho_star * B1 / psi
  if (A1 <= 0) {
    if (c1 >= 0) return(1.0)
    return(min(max(-N1 / c1, s_min), 1.0))
  }
  disc <- (rho_star * B1)^2 + 4 * A1 * psi * N1
  s1_star <- (rho_star * B1 + sqrt(disc)) / (2 * A1)
  min(max(s1_star, s_min), 1.0)
}

cm5_s2_update <- function(N2, A2, B2, rho_star, sigma2, psi, s2_curr, nu_min) {
  s_min <- sqrt(nu_min)
  if (N2 <= 0) return(s2_curr)
  c2 <- rho_star * B2 / psi
  if (A2 <= 0) {
    if (c2 >= 0) return(1.0)
    return(min(max(-N2 / c2, s_min), 1.0))
  }
  disc <- (rho_star * B2)^2 + 4 * sigma2 * A2 * psi * N2
  s2_star <- (rho_star * B2 + sqrt(disc)) / (2 * sigma2 * A2)
  min(max(s2_star, s_min), 1.0)
}

# ------------------------------------------------------------------------------
# 5. Full ECM Fitting Function (Supports DSLcn, IDSLcn, SLcn, SLn)
# ------------------------------------------------------------------------------

init_heckman_2step <- function(X, W, V1, C) {
  p <- ncol(X)
  probit_fit <- suppressWarnings(glm(C ~ W - 1, family = binomial(link = "probit")))
  gamma0 <- coef(probit_fit)
  gamma0[is.na(gamma0)] <- 0
  wg <- as.numeric(W %*% gamma0)
  imr <- mills_pos(wg[C == 1L])$lambda
  ols_fit <- lm(V1[C == 1L] ~ X[C == 1L, , drop = FALSE] + imr - 1)
  cf <- coef(ols_fit)
  cf[is.na(cf)] <- 0
  beta0 <- cf[1:p]
  theta_imr <- cf[p + 1]

  res_ols <- V1[C == 1L] - as.numeric(X[C == 1L, , drop = FALSE] %*% beta0) - theta_imr * imr
  del_imr <- mills_pos(wg[C == 1L])$delta
  sigma2_0 <- mean(res_ols^2) + (theta_imr^2) * mean(del_imr)
  sigma0 <- max(sqrt(max(sigma2_0, 1e-3)), 0.1)
  rho0 <- max(min(theta_imr / sigma0, 0.90), -0.90)
  list(beta = beta0, gamma = gamma0, sigma = sigma0, rho = rho0)
}

fit_DSLcn_single <- function(X, W, V1, C, model = c("DSLcn", "IDSLcn", "SLcn", "SLn"),
                             init = NULL, nu_min = 1e-4, tol = 1e-11, max_iter = 6000,
                             track_Q = FALSE) {
  model <- match.arg(model)
  n <- length(C); p <- ncol(X); q <- ncol(W)
  a_vec <- c(0, 1, 0, 1)
  b_vec <- c(0, 0, 1, 1)

  if (is.null(init)) {
    h2 <- init_heckman_2step(X, W, V1, C)
    beta <- h2$beta; gamma <- h2$gamma; sigma <- h2$sigma; rho <- h2$rho
    if (model == "SLn") {
      pi_vec <- c(1, 0, 0, 0); nu21 <- 1; nu22 <- 1
    } else if (model == "SLcn") {
      pi_vec <- c(0.8, 0, 0, 0.2); nu21 <- 0.2; nu22 <- 0.2
    } else if (model == "IDSLcn") {
      nu11 <- 0.15; nu12 <- 0.15
      pi_vec <- c((1 - nu11) * (1 - nu12), nu11 * (1 - nu12),
                  (1 - nu11) * nu12, nu11 * nu12)
      nu21 <- 0.2; nu22 <- 0.2
    } else {
      pi_vec <- c(0.70, 0.10, 0.10, 0.10); nu21 <- 0.2; nu22 <- 0.2
    }
  } else {
    beta <- init$beta; gamma <- init$gamma; sigma <- init$sigma; rho <- init$rho
    pi_vec <- init$pi_vec; nu21 <- init$nu21; nu22 <- init$nu22
  }

  ll_hist <- numeric(max_iter + 1)
  ll_hist[1] <- loglik_DSLcn(X, W, V1, C, beta, gamma, sigma, rho, pi_vec, nu21, nu22)
  q_audit <- NULL

  for (iter in 1:max_iter) {
    est <- estep_DSLcn(X, W, V1, C, beta, gamma, sigma, rho, pi_vec, nu21, nu22)
    z_hat <- est$z_hat

    if (track_Q && iter <= 5) {
      q0 <- Q_DSLcn(est, X, W, beta, gamma, sigma, rho, pi_vec, nu21, nu22)
    }

    # CM-1: pi_vec
    if (model == "DSLcn") {
      pi_new <- colMeans(z_hat)
    } else if (model == "IDSLcn") {
      nu11 <- mean(z_hat[, 2] + z_hat[, 4])
      nu12 <- mean(z_hat[, 3] + z_hat[, 4])
      pi_new <- c((1 - nu11) * (1 - nu12), nu11 * (1 - nu12),
                  (1 - nu11) * nu12, nu11 * nu12)
    } else if (model == "SLcn") {
      nu1 <- mean(z_hat[, 4])
      pi_new <- c(1 - nu1, 0, 0, nu1)
    } else {
      pi_new <- c(1, 0, 0, 0)
    }
    if (track_Q && iter <= 5) {
      q1 <- Q_DSLcn(est, X, W, beta, gamma, sigma, rho, pi_new, nu21, nu22)
    }

    # CM-2: beta_c
    psi <- (sigma^2) * (1 - rho^2)
    rho_star <- rho * sigma
    s1 <- sqrt(nu21); s2 <- sqrt(nu22)

    inv11 <- (s1^(2 * a_vec)) / psi
    inv12 <- (-rho_star * (s1^a_vec) * (s2^b_vec)) / psi
    inv22 <- ((sigma^2) * (s2^(2 * b_vec))) / psi

    w11 <- as.numeric(z_hat %*% inv11)
    w12 <- as.numeric(z_hat %*% inv12)
    w22 <- as.numeric(z_hat %*% inv22)

    r1 <- rowSums(z_hat * (sweep(est$y1_hat, 2, inv11, "*") + sweep(est$y2_hat, 2, inv12, "*")))
    r2 <- rowSums(z_hat * (sweep(est$y1_hat, 2, inv12, "*") + sweep(est$y2_hat, 2, inv22, "*")))

    H11 <- crossprod(X, w11 * X)
    H12 <- crossprod(X, w12 * W)
    H22 <- crossprod(W, w22 * W)
    H <- rbind(cbind(H11, H12), cbind(t(H12), H22))
    rhs <- c(as.numeric(crossprod(X, r1)), as.numeric(crossprod(W, r2)))

    betac_new <- as.numeric(solve(H, rhs))
    beta_new  <- betac_new[1:p]
    gamma_new <- betac_new[(p + 1):(p + q)]
    if (track_Q && iter <= 5) {
      q2 <- Q_DSLcn(est, X, W, beta_new, gamma_new, sigma, rho, pi_new, nu21, nu22)
    }

    # CM-3: (psi, rho*)
    mu1_new <- as.numeric(X %*% beta_new)
    mu2_new <- as.numeric(W %*% gamma_new)
    Em <- compute_E_mats(est, mu1_new, mu2_new)

    G11 <- sum(z_hat * sweep(Em$E11, 2, s1^(2 * a_vec), "*"))
    G22 <- sum(z_hat * sweep(Em$E22, 2, s2^(2 * b_vec), "*"))
    G12 <- sum(z_hat * sweep(Em$E12, 2, (s1^a_vec) * (s2^b_vec), "*"))

    rho_star_new <- G12 / G22
    psi_new      <- (G11 - 2 * rho_star_new * G12 + (rho_star_new^2) * G22) / n
    sigma2_new   <- psi_new + rho_star_new^2
    sigma_new    <- sqrt(sigma2_new)
    rho_new      <- rho_star_new / sigma_new
    if (track_Q && iter <= 5) {
      q3 <- Q_DSLcn(est, X, W, beta_new, gamma_new, sigma_new, rho_new, pi_new, nu21, nu22)
    }

    # CM-4 and CM-5: nu21, nu22
    if (model == "SLn") {
      nu21_new <- 1; nu22_new <- 1
      if (track_Q && iter <= 5) {
        q4 <- q3; q5 <- q3
      }
    } else if (model == "SLcn") {
      N_c <- sum(z_hat[, 4])
      if (N_c > 0) {
        tr_sum <- sum(z_hat[, 4] * (Em$E11[, 4] - 2 * rho_star_new * Em$E12[, 4] +
                                      sigma2_new * Em$E22[, 4])) / psi_new
        nu_c <- min(max(2 * N_c / tr_sum, nu_min), 1.0)
      } else {
        nu_c <- nu21
      }
      nu21_new <- nu_c; nu22_new <- nu_c
      if (track_Q && iter <= 5) {
        q4 <- Q_DSLcn(est, X, W, beta_new, gamma_new, sigma_new, rho_new, pi_new, nu21_new, nu22_new)
        q5 <- q4
      }
    } else {
      # CM-4 (s1 = sqrt(nu21) holding s2 fixed)
      N1 <- sum(z_hat[, 2] + z_hat[, 4])
      A1 <- sum(z_hat[, 2] * Em$E11[, 2] + z_hat[, 4] * Em$E11[, 4])
      B1 <- sum(z_hat[, 2] * Em$E12[, 2] + z_hat[, 4] * s2 * Em$E12[, 4])
      s1_new <- cm4_s1_update(N1, A1, B1, rho_star_new, psi_new, s1, nu_min)
      nu21_new <- s1_new^2
      if (track_Q && iter <= 5) {
        q4 <- Q_DSLcn(est, X, W, beta_new, gamma_new, sigma_new, rho_new, pi_new, nu21_new, nu22)
      }

      # CM-5 (s2 = sqrt(nu22) holding s1_new fixed)
      N2 <- sum(z_hat[, 3] + z_hat[, 4])
      A2 <- sum(z_hat[, 3] * Em$E22[, 3] + z_hat[, 4] * Em$E22[, 4])
      B2 <- sum(z_hat[, 3] * Em$E12[, 3] + z_hat[, 4] * s1_new * Em$E12[, 4])
      s2_new <- cm5_s2_update(N2, A2, B2, rho_star_new, sigma2_new, psi_new, s2, nu_min)
      nu22_new <- s2_new^2
      if (track_Q && iter <= 5) {
        q5 <- Q_DSLcn(est, X, W, beta_new, gamma_new, sigma_new, rho_new, pi_new, nu21_new, nu22_new)
        q_audit <- rbind(q_audit, data.frame(
          iter = iter, q0 = q0, q1 = q1, q2 = q2, q3 = q3, q4 = q4, q5 = q5,
          d1 = q1 - q0, d2 = q2 - q1, d3 = q3 - q2, d4 = q4 - q3, d5 = q5 - q4
        ))
      }
    }

    beta <- beta_new; gamma <- gamma_new; sigma <- sigma_new; rho <- rho_new
    pi_vec <- pi_new; nu21 <- nu21_new; nu22 <- nu22_new

    ll_new <- loglik_DSLcn(X, W, V1, C, beta, gamma, sigma, rho, pi_vec, nu21, nu22)
    ll_hist[iter + 1] <- ll_new

    if (abs(ll_new - ll_hist[iter]) / (1 + abs(ll_hist[iter])) < tol && iter >= 5) {
      ll_hist <- ll_hist[1:(iter + 1)]
      break
    }
    if (iter == max_iter) ll_hist <- ll_hist[1:(iter + 1)]
  }

  # Final posterior outlier probabilities
  est_final <- estep_DSLcn(X, W, V1, C, beta, gamma, sigma, rho, pi_vec, nu21, nu22)
  eps1_hat <- est_final$z_hat[, 2] + est_final$z_hat[, 4]
  eps2_hat <- est_final$z_hat[, 3] + est_final$z_hat[, 4]

  list(beta = beta, gamma = gamma, sigma = sigma, rho = rho,
       pi_vec = pi_vec, nu21 = nu21, nu22 = nu22,
       loglik = tail(ll_hist, 1), ll_hist = ll_hist,
       n_iter = length(ll_hist) - 1, q_audit = q_audit,
       z_hat = est_final$z_hat, eps1_hat = eps1_hat, eps2_hat = eps2_hat)
}

fit_DSLcn <- function(X, W, V1, C, model = c("DSLcn", "IDSLcn", "SLcn", "SLn"),
                      nu_min = 1e-4, tol = 1e-11, max_iter = 6000) {
  model <- match.arg(model)
  h2 <- init_heckman_2step(X, W, V1, C)

  if (model == "SLn") {
    return(fit_DSLcn_single(X, W, V1, C, model = "SLn", nu_min = nu_min,
                            tol = tol, max_iter = max_iter, track_Q = TRUE))
  }

  if (model == "SLcn") {
    starts <- list(
      c(0.85, 0, 0, 0.15, 0.2, 0.2),
      c(0.70, 0, 0, 0.30, 0.1, 0.1),
      c(0.90, 0, 0, 0.10, 0.4, 0.4)
    )
  } else if (model == "IDSLcn") {
    starts <- list(
      c(0.7225, 0.1275, 0.1275, 0.0225, 0.2, 0.2),
      c(0.5625, 0.1875, 0.1875, 0.0625, 0.1, 0.1),
      c(0.8100, 0.0900, 0.0900, 0.0100, 0.3, 0.3)
    )
  } else {
    starts <- list(
      c(0.70, 0.10, 0.10, 0.10, 0.20, 0.20),
      c(0.70, 0.15, 0.10, 0.05, 0.10, 0.20),
      c(0.70, 0.05, 0.20, 0.05, 0.20, 0.10),
      c(0.80, 0.02, 0.02, 0.16, 0.15, 0.15),
      c(0.60, 0.15, 0.15, 0.10, 0.30, 0.30)
    )
  }

  best <- NULL
  for (s in starts) {
    init_s <- list(beta = h2$beta, gamma = h2$gamma, sigma = h2$sigma, rho = h2$rho,
                   pi_vec = s[1:4], nu21 = s[5], nu22 = s[6])
    cand <- fit_DSLcn_single(X, W, V1, C, model = model, init = init_s,
                             nu_min = nu_min, tol = tol, max_iter = max_iter,
                             track_Q = TRUE)
    if (is.null(best) || cand$loglik > best$loglik) best <- cand
  }
  best
}

# ==============================================================================
# PART 1: Numerical Verification of ECM Algorithm, Monotonicity & Optimality
# ==============================================================================
cat("======================================================================\n")
cat("PART 1: ECM MONOTONICITY, OPTIM/GRADIENT CHECK, AND NESTING ORDER\n")
cat("======================================================================\n")

true_beta  <- c(1.0, 0.8)
true_gamma <- c(0.4, 0.5, -0.7)
true_sigma <- 1.0
true_rho   <- 0.6
true_pi    <- c(0.68, 0.14, 0.12, 0.06)
true_nu21  <- 0.08
true_nu22  <- 0.12

dat <- rDSLcn(n = 1500, beta = true_beta, gamma = true_gamma,
              sigma = true_sigma, rho = true_rho, pi_vec = true_pi,
              nu21 = true_nu21, nu22 = true_nu22)

cat(sprintf("Simulated n=%d | Observed rate=%.1f%%\n", length(dat$C), 100 * mean(dat$C)))

fit_sln   <- fit_DSLcn(dat$X, dat$W, dat$V1, dat$C, model = "SLn")
fit_slcn  <- fit_DSLcn(dat$X, dat$W, dat$V1, dat$C, model = "SLcn")
fit_id    <- fit_DSLcn(dat$X, dat$W, dat$V1, dat$C, model = "IDSLcn")
fit_dslcn <- fit_DSLcn(dat$X, dat$W, dat$V1, dat$C, model = "DSLcn")

# 1A. Strict monotonicity check across ALL iterations
diffs <- diff(fit_dslcn$ll_hist)
cat(sprintf("DSLcn iterations: %d | Min logLik step diff: %.3e\n",
            fit_dslcn$n_iter, min(diffs)))
stopifnot(min(diffs) >= -1e-11)

# 1B. Nesting log-likelihood order check
cat(sprintf("LogLik -> SLn: %.4f | SLcn: %.4f | IDSLcn: %.4f | DSLcn: %.4f\n",
            fit_sln$loglik, fit_slcn$loglik, fit_id$loglik, fit_dslcn$loglik))
stopifnot(fit_dslcn$loglik >= fit_slcn$loglik - 1e-6)
stopifnot(fit_dslcn$loglik >= fit_id$loglik   - 1e-6)
stopifnot(fit_slcn$loglik  >= fit_sln$loglik  - 1e-6)

# 1C. Parameter recovery printout
cat("\nParameter Recovery (True vs DSLcn Estimate):\n")
cat("  beta : ", round(true_beta, 3), " vs ", round(fit_dslcn$beta, 3), "\n")
cat("  gamma: ", round(true_gamma, 3), " vs ", round(fit_dslcn$gamma, 3), "\n")
cat("  sigma: ", true_sigma, " vs ", round(fit_dslcn$sigma, 4), "\n")
cat("  rho  : ", true_rho,   " vs ", round(fit_dslcn$rho, 4), "\n")
cat("  pi   : ", round(true_pi, 3), " vs ", round(fit_dslcn$pi_vec, 3), "\n")
cat("  nu21 : ", true_nu21,  " vs ", round(fit_dslcn$nu21, 4), "\n")
cat("  nu22 : ", true_nu22,  " vs ", round(fit_dslcn$nu22, 4), "\n")

# 1D. Numerical gradient check (unconstrained parameterization) & direct optim() check
pack_par <- function(beta, gamma, sigma, rho, pi_vec, nu21, nu22) {
  eta_pi <- log(pmax(pi_vec[2:4], 1e-12) / pmax(pi_vec[1], 1e-12))
  c(beta, gamma, log(sigma), atanh(rho), eta_pi, qlogis(nu21), qlogis(nu22))
}

unpack_par <- function(par, p, q) {
  beta  <- par[1:p]
  gamma <- par[(p + 1):(p + q)]
  sigma <- exp(par[p + q + 1])
  rho   <- tanh(par[p + q + 2])
  eta_pi <- par[(p + q + 3):(p + q + 5)]
  raw_pi <- c(1, exp(pmin(eta_pi, 30)))
  pi_vec <- raw_pi / sum(raw_pi)
  nu21 <- plogis(par[p + q + 6])
  nu22 <- plogis(par[p + q + 7])
  list(beta = beta, gamma = gamma, sigma = sigma, rho = rho,
       pi_vec = pi_vec, nu21 = nu21, nu22 = nu22)
}

neg_ll_unconstrained <- function(par) {
  u <- unpack_par(par, ncol(dat$X), ncol(dat$W))
  -loglik_DSLcn(dat$X, dat$W, dat$V1, dat$C,
                u$beta, u$gamma, u$sigma, u$rho, u$pi_vec, u$nu21, u$nu22)
}

par_ecm <- pack_par(fit_dslcn$beta, fit_dslcn$gamma, fit_dslcn$sigma,
                    fit_dslcn$rho, fit_dslcn$pi_vec, fit_dslcn$nu21, fit_dslcn$nu22)
grad_num <- numeric(length(par_ecm))
eps_fd <- 1e-6
for (j in seq_along(par_ecm)) {
  dp <- rep(0, length(par_ecm)); dp[j] <- eps_fd
  grad_num[j] <- (neg_ll_unconstrained(par_ecm + dp) -
                    neg_ll_unconstrained(par_ecm - dp)) / (2 * eps_fd)
}
cat(sprintf("\nMax |grad| at ECM solution (unconstrained): %.3e\n", max(abs(grad_num))))

opt_res <- optim(par = par_ecm, fn = neg_ll_unconstrained, method = "BFGS",
                 control = list(maxit = 1000, reltol = 1e-12))
cat(sprintf("Direct BFGS logLik: %.6f | ECM logLik: %.6f | Diff: %.3e\n",
            -opt_res$value, fit_dslcn$loglik, (-opt_res$value) - fit_dslcn$loglik))

u_opt <- unpack_par(opt_res$par, ncol(dat$X), ncol(dat$W))
cat("BFGS estimates -> pi:", round(u_opt$pi_vec, 3),
    "| nu21:", round(u_opt$nu21, 4), "| nu22:", round(u_opt$nu22, 4), "\n")

fit_from_opt <- fit_DSLcn_single(dat$X, dat$W, dat$V1, dat$C, model = "DSLcn",
                                 init = u_opt, tol = 1e-13, max_iter = 200)
cat(sprintf("ECM started at BFGS MLE -> n_iter=%d | logLik=%.6f | diff=%.3e\n",
            fit_from_opt$n_iter, fit_from_opt$loglik,
            fit_from_opt$loglik - (-opt_res$value)))

# 1E. Equation-specific outlier detection check on observed units (C == 1)
idx1 <- which(dat$C == 1L)
auc_like <- function(scores, truth) {
  mean(scores[truth == 1]) - mean(scores[truth == 0])
}
cat(sprintf("Outlier separation E[eps1_hat|a=1]-E[eps1_hat|a=0] on C=1: %.3f\n",
            auc_like(fit_dslcn$eps1_hat[idx1], dat$a_true[idx1])))
cat(sprintf("Outlier separation E[eps2_hat|b=1]-E[eps2_hat|b=0] on C=1: %.3f\n",
            auc_like(fit_dslcn$eps2_hat[idx1], dat$b_true[idx1])))

# ==============================================================================
# PART 2: Exact Q-Ascent Audit, CM-4/CM-5 vs optimize(), and Boundary Tests
# ==============================================================================
cat("\n======================================================================\n")
cat("PART 2: EXACT CM-STEP AUDIT & BOUNDARY/DEGENERATE STRESS TESTS\n")
cat("======================================================================\n")

# 2A. Step-by-step Q-ascent across CM-1..CM-5 (first 5 iterations)
cat("Q-function increments across CM-1..CM-5 (iterations 1..5):\n")
print(round(fit_dslcn$q_audit[, c("iter", "d1", "d2", "d3", "d4", "d5")], 6))
min_q_inc <- min(as.matrix(fit_dslcn$q_audit[, c("d1", "d2", "d3", "d4", "d5")]))
stopifnot(min_q_inc >= -1e-10)

# 2B. Direct comparison of closed-form CM-4 and CM-5 against stats::optimize()
nu_min_test <- 1e-4
s_min_test  <- sqrt(nu_min_test)
test_est <- estep_DSLcn(dat$X, dat$W, dat$V1, dat$C,
                        beta = c(0.9, 0.7), gamma = c(0.3, 0.4, -0.6),
                        sigma = 1.1, rho = 0.55, pi_vec = c(0.7, 0.1, 0.1, 0.1),
                        nu21 = 0.25, nu22 = 0.30)

beta_t <- c(0.95, 0.75); gamma_t <- c(0.35, 0.45, -0.65)
sigma_t <- 1.05; rho_t <- 0.58; pi_t <- c(0.68, 0.12, 0.12, 0.08)
psi_t <- sigma_t^2 * (1 - rho_t^2); rho_star_t <- rho_t * sigma_t
s2_t <- sqrt(0.30)

Em_t <- compute_E_mats(test_est, as.numeric(dat$X %*% beta_t), as.numeric(dat$W %*% gamma_t))
N1_t <- sum(test_est$z_hat[, 2] + test_est$z_hat[, 4])
A1_t <- sum(test_est$z_hat[, 2] * Em_t$E11[, 2] + test_est$z_hat[, 4] * Em_t$E11[, 4])
B1_t <- sum(test_est$z_hat[, 2] * Em_t$E12[, 2] + test_est$z_hat[, 4] * s2_t * Em_t$E12[, 4])

s1_closed <- cm4_s1_update(N1_t, A1_t, B1_t, rho_star_t, psi_t, sqrt(0.25), nu_min_test)
s1_opt <- optimize(function(s1) Q_DSLcn(test_est, dat$X, dat$W, beta_t, gamma_t,
                                        sigma_t, rho_t, pi_t, s1^2, 0.30),
                   interval = c(s_min_test, 1.0), maximum = TRUE, tol = 1e-12)$maximum
cat(sprintf("CM-4 s1 check -> closed: %.10f | optimize(): %.10f | diff: %.3e\n",
            s1_closed, s1_opt, abs(s1_closed - s1_opt)))
stopifnot(abs(s1_closed - s1_opt) < 1e-7)

N2_t <- sum(test_est$z_hat[, 3] + test_est$z_hat[, 4])
A2_t <- sum(test_est$z_hat[, 3] * Em_t$E22[, 3] + test_est$z_hat[, 4] * Em_t$E22[, 4])
B2_t <- sum(test_est$z_hat[, 3] * Em_t$E12[, 3] + test_est$z_hat[, 4] * s1_closed * Em_t$E12[, 4])

s2_closed <- cm5_s2_update(N2_t, A2_t, B2_t, rho_star_t, sigma_t^2, psi_t, s2_t, nu_min_test)
s2_opt <- optimize(function(s2) Q_DSLcn(test_est, dat$X, dat$W, beta_t, gamma_t,
                                        sigma_t, rho_t, pi_t, s1_closed^2, s2^2),
                   interval = c(s_min_test, 1.0), maximum = TRUE, tol = 1e-12)$maximum
cat(sprintf("CM-5 s2 check -> closed: %.10f | optimize(): %.10f | diff: %.3e\n",
            s2_closed, s2_opt, abs(s2_closed - s2_opt)))
stopifnot(abs(s2_closed - s2_opt) < 1e-7)

# 2C. Synthetic unit tests for degenerate A_j == 0 branches (c_j < 0 and c_j >= 0)
cat("\nTesting degenerate A_j == 0 cases against optimize():\n")
N1_d <- 10; psi_d <- 0.64; rho_star_d <- 0.6; B1_d <- -18.0
s1_d_closed <- cm4_s1_update(N1_d, 0, B1_d, rho_star_d, psi_d, 0.5, nu_min_test)
s1_d_opt <- optimize(function(s) N1_d * log(s) + (rho_star_d * B1_d / psi_d) * s,
                     interval = c(s_min_test, 1.0), maximum = TRUE, tol = 1e-12)$maximum
cat(sprintf("  A1=0, c1<0 (interior): closed=%.8f | optimize=%.8f\n", s1_d_closed, s1_d_opt))
stopifnot(abs(s1_d_closed - s1_d_opt) < 1e-7)

s1_d2_closed <- cm4_s1_update(10, 0, 5.0, 0.6, 0.64, 0.5, nu_min_test)
s1_d2_opt <- optimize(function(s) 10 * log(s) + (0.6 * 5.0 / 0.64) * s,
                      interval = c(s_min_test, 1.0), maximum = TRUE, tol = 1e-12)$maximum
cat(sprintf("  A1=0, c1>=0 (boundary): closed=%.8f | optimize=%.8f\n", s1_d2_closed, s1_d2_opt))
stopifnot(abs(s1_d2_closed - s1_d2_opt) < 1e-6)

# 2D. Stress tests on special/boundary data-generating regimes
cat("\nStress-testing special/boundary regimes (n=1000):\n")

dat_norm <- rDSLcn(1000, beta = c(1, 0.5), gamma = c(0.3, 0.4, -0.5),
                   sigma = 1.0, rho = 0.5, pi_vec = c(1, 0, 0, 0), nu21 = 1, nu22 = 1)
fit_norm <- fit_DSLcn(dat_norm$X, dat_norm$W, dat_norm$V1, dat_norm$C,
                      model = "DSLcn", tol = 1e-9, max_iter = 2000)
stopifnot(min(diff(fit_norm$ll_hist)) >= -1e-11)
cat(sprintf("  Pure Normal -> ll_DSLcn=%.3f | nu21_hat=%.3f, nu22_hat=%.3f | rho_hat=%.3f\n",
            fit_norm$loglik, fit_norm$nu21, fit_norm$nu22, fit_norm$rho))

dat_slcn <- rDSLcn(1000, beta = c(1, 0.5), gamma = c(0.3, 0.4, -0.5),
                   sigma = 1.0, rho = 0.6, pi_vec = c(0.85, 0, 0, 0.15), nu21 = 0.1, nu22 = 0.1)
fit_r2_dsl <- fit_DSLcn(dat_slcn$X, dat_slcn$W, dat_slcn$V1, dat_slcn$C,
                        model = "DSLcn", tol = 1e-9, max_iter = 2000)
fit_r2_sl  <- fit_DSLcn(dat_slcn$X, dat_slcn$W, dat_slcn$V1, dat_slcn$C,
                        model = "SLcn", tol = 1e-9, max_iter = 2000)
stopifnot(min(diff(fit_r2_dsl$ll_hist)) >= -1e-11)
cat(sprintf("  True SLcn   -> ll_SLcn=%.3f, ll_DSLcn=%.3f | pi_hat=(%.3f, %.3f, %.3f, %.3f)\n",
            fit_r2_sl$loglik, fit_r2_dsl$loglik,
            fit_r2_dsl$pi_vec[1], fit_r2_dsl$pi_vec[2],
            fit_r2_dsl$pi_vec[3], fit_r2_dsl$pi_vec[4]))

dat_rho0 <- rDSLcn(1200, beta = c(1, 0.7), gamma = c(0.2, 0.6, -0.5),
                   sigma = 1.0, rho = 0.0, pi_vec = c(0.70, 0.15, 0.10, 0.05),
                   nu21 = 0.08, nu22 = 0.12)
fit_rho0 <- fit_DSLcn(dat_rho0$X, dat_rho0$W, dat_rho0$V1, dat_rho0$C,
                      model = "DSLcn", tol = 1e-9, max_iter = 2000)
stopifnot(min(diff(fit_rho0$ll_hist)) >= -1e-11)
cat(sprintf("  Rho = 0     -> rho_hat=%.4f | beta_hat=(%.3f, %.3f) | nu21=%.3f, nu22=%.3f\n",
            fit_rho0$rho, fit_rho0$beta[1], fit_rho0$beta[2], fit_rho0$nu21, fit_rho0$nu22))

cat("\nALL NUMERICAL CHECKS PASSED SUCCESSFULLY.\n")