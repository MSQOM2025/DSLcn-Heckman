# ==============================================================================
# DSLcn_engine.R
# Core Engine for DSLcn, IDSLcn, SLcn, SLt, and SLn Sample Selection Models
# Pure vectorized R (no C++/Rtools compilation required)
# ==============================================================================

if (!exists("SKIP_PKG_CHECK", inherits = FALSE) || !isTRUE(SKIP_PKG_CHECK)) {
  options(timeout = 600)
  required_pkgs <- c("AER", "sampleSelection", "parallel")
  missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace,
                                        logical(1L), quietly = TRUE)]
  if (length(missing_pkgs) > 0L) {
    message("Installing missing packages: ", paste(missing_pkgs, collapse = ", "))
    install.packages(missing_pkgs, repos = "https://cloud.r-project.org",
                     dependencies = TRUE)
  }
}

# ------------------------------------------------------------------------------
# 1. Numerically Stable Helpers
# ------------------------------------------------------------------------------

logsumexp_rows <- function(M) {
  m <- apply(M, 1L, max)
  m + log(rowSums(exp(M - m)))
}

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

mills_pos <- function(d_val) {
  mills_neg(-d_val)
}

# ------------------------------------------------------------------------------
# 2. Data Generators (DSLcn & Non-Elliptical Dimension-Wise Student-t)
# ------------------------------------------------------------------------------

rDSLcn <- function(n, beta, gamma, sigma, rho, pi_vec, nu21, nu22,
                   X = NULL, W = NULL) {
  p <- length(beta); q <- length(gamma)
  if (is.null(X)) {
    x1 <- runif(n, -1.5, 1.5)
    X <- cbind(1, x1)
    if (p > 2L) X <- cbind(X, matrix(rnorm(n * (p - 2L)), n, p - 2L))
  }
  if (is.null(W)) {
    w_excl <- rnorm(n, 0, 1.5)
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

  list(X = X, W = W, V1 = V1, C = C,
       state_true = states, a_true = a_i, b_true = b_i)
}

# Non-elliptical independent dimension-wise Student-t errors (misspecification DGP)
rDE_t <- function(n, beta, gamma, sigma, rho, df1, df2, X = NULL, W = NULL) {
  p <- length(beta); q <- length(gamma)
  if (is.null(X)) {
    x1 <- runif(n, -1.5, 1.5)
    X <- cbind(1, x1)
    if (p > 2L) X <- cbind(X, matrix(rnorm(n * (p - 2L)), n, p - 2L))
  }
  if (is.null(W)) {
    w_excl <- rnorm(n, 0, 1.5)
    W <- cbind(X, w_excl)
    if (ncol(W) > q) W <- W[, 1:q, drop = FALSE]
  }
  Sigma <- matrix(c(sigma^2, rho * sigma, rho * sigma, 1), 2, 2)
  L <- t(chol(Sigma))
  Z <- t(L %*% matrix(rnorm(2 * n), 2, n))

  u1 <- rgamma(n, shape = df1 / 2, rate = df1 / 2)
  u2 <- rgamma(n, shape = df2 / 2, rate = df2 / 2)
  eps1 <- (u1^(-0.5)) * Z[, 1]
  eps2 <- (u2^(-0.5)) * Z[, 2]

  Y1 <- as.numeric(X %*% beta) + eps1
  Y2 <- as.numeric(W %*% gamma) + eps2
  C  <- as.integer(Y2 > 0)
  V1 <- ifelse(C == 1L, Y1, NA_real_)

  list(X = X, W = W, V1 = V1, C = C,
       a_true = as.integer(abs(eps1 / sigma) > 3),
       b_true = as.integer(abs(eps2) > 3))
}

# ------------------------------------------------------------------------------
# 3. Observed Log-Likelihood, E-Step, CM-Steps, and Score for DSLcn Family
# ------------------------------------------------------------------------------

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
  if (length(idx1) > 0L) {
    M1 <- matrix(-Inf, nrow = length(idx1), ncol = 4L)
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
  if (length(idx0) > 0L) {
    M0 <- matrix(-Inf, nrow = length(idx0), ncol = 2L)
    if (1 - nu12 > 0) M0[, 1L] <- log(1 - nu12) + pnorm(-mu2[idx0], log.p = TRUE)
    if (nu12 > 0)     M0[, 2L] <- log(nu12) + pnorm(-s2 * mu2[idx0], log.p = TRUE)
    ll[idx0] <- logsumexp_rows(M0)
  }
  ll
}

loglik_DSLcn <- function(X, W, V1, C, beta, gamma, sigma, rho,
                         pi_vec, nu21, nu22) {
  sum(loglik_i_DSLcn(X, W, V1, C, beta, gamma, sigma, rho, pi_vec, nu21, nu22))
}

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

  z_hat    <- matrix(0, n, 4L)
  y1_hat   <- matrix(0, n, 4L)
  y2_hat   <- matrix(0, n, 4L)
  y1sq_hat <- matrix(0, n, 4L)
  y2sq_hat <- matrix(0, n, 4L)
  y1y2_hat <- matrix(0, n, 4L)

  idx0 <- which(C == 0L)
  if (length(idx0) > 0L) {
    log_num0 <- matrix(-Inf, length(idx0), 4L)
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
      lam0 <- mp$lambda; del0 <- mp$delta
      y1h <- mu1[idx0] - rho * sigma * (s1^(-a_vec[m])) * lam0
      y2h <- mu2[idx0] - (s2^(-b_vec[m])) * lam0
      y1_hat[idx0, m]   <- y1h
      y2_hat[idx0, m]   <- y2h
      y1sq_hat[idx0, m] <- y1h^2 + (nu21^(-a_vec[m])) * (sigma^2) * (1 - (rho^2) * del0)
      y2sq_hat[idx0, m] <- y2h^2 + (nu22^(-b_vec[m])) * (1 - del0)
      y1y2_hat[idx0, m] <- y1h * y2h + rho * sigma * (s1^(-a_vec[m])) * (s2^(-b_vec[m])) * (1 - del0)
    }
  }

  idx1 <- which(C == 1L)
  if (length(idx1) > 0L) {
    log_num1  <- matrix(-Inf, length(idx1), 4L)
    Delta_mat <- matrix(0, length(idx1), 4L)
    mut_mat   <- matrix(0, length(idx1), 4L)
    sigt_vec  <- numeric(4L)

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
      lam1 <- mp$lambda; del1 <- mp$delta; sigt <- sigt_vec[m]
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
  list(
    E11 = est$y1sq_hat - 2 * est$y1_hat * mu1 + mu1^2,
    E22 = est$y2sq_hat - 2 * est$y2_hat * mu2 + mu2^2,
    E12 = est$y1y2_hat - est$y1_hat * mu2 - est$y2_hat * mu1 + mu1 * mu2
  )
}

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

init_heckman_2step <- function(X, W, V1, C) {
  p <- ncol(X)
  probit_fit <- suppressWarnings(glm(C ~ W - 1, family = binomial(link = "probit")))
  gamma0 <- coef(probit_fit)
  gamma0[is.na(gamma0)] <- 0
  wg <- as.numeric(W %*% gamma0)
  imr <- mills_pos(wg[C == 1L])$lambda
  ols_fit <- lm(V1[C == 1L] ~ X[C == 1L, , drop = FALSE] + imr - 1)
  cf <- coef(ols_fit); cf[is.na(cf)] <- 0
  beta0 <- cf[1:p]
  theta_imr <- cf[p + 1L]
  res_ols <- V1[C == 1L] - as.numeric(X[C == 1L, , drop = FALSE] %*% beta0) - theta_imr * imr
  del_imr <- mills_pos(wg[C == 1L])$delta
  sigma2_0 <- mean(res_ols^2) + (theta_imr^2) * mean(del_imr)
  sigma0 <- max(sqrt(max(sigma2_0, 1e-3)), 0.1)
  rho0 <- max(min(theta_imr / sigma0, 0.90), -0.90)
  list(beta = beta0, gamma = gamma0, sigma = sigma0, rho = rho0)
}

fit_DSLcn_ecm_single <- function(X, W, V1, C, model = c("DSLcn", "IDSLcn", "SLcn", "SLn"),
                                 init, nu_min = 1e-4, tol = 1e-8, max_iter = 250) {
  model <- match.arg(model)
  n <- length(C); p <- ncol(X); q <- ncol(W)
  a_vec <- c(0, 1, 0, 1); b_vec <- c(0, 0, 1, 1)

  beta <- init$beta; gamma <- init$gamma; sigma <- init$sigma; rho <- init$rho
  pi_vec <- init$pi_vec; nu21 <- init$nu21; nu22 <- init$nu22
  ll_prev <- loglik_DSLcn(X, W, V1, C, beta, gamma, sigma, rho, pi_vec, nu21, nu22)

  for (iter in 1:max_iter) {
    est <- estep_DSLcn(X, W, V1, C, beta, gamma, sigma, rho, pi_vec, nu21, nu22)
    z_hat <- est$z_hat

    # CM-1
    if (model == "DSLcn") {
      pi_new <- colMeans(z_hat)
    } else if (model == "IDSLcn") {
      nu11 <- mean(z_hat[, 2L] + z_hat[, 4L])
      nu12 <- mean(z_hat[, 3L] + z_hat[, 4L])
      pi_new <- c((1 - nu11) * (1 - nu12), nu11 * (1 - nu12),
                  (1 - nu11) * nu12, nu11 * nu12)
    } else if (model == "SLcn") {
      nu1 <- mean(z_hat[, 4L])
      pi_new <- c(1 - nu1, 0, 0, nu1)
    } else {
      pi_new <- c(1, 0, 0, 0)
    }

    # CM-2
    psi <- (sigma^2) * (1 - rho^2)
    rho_star <- rho * sigma
    s1 <- sqrt(nu21); s2 <- sqrt(nu22)
    inv11 <- (s1^(2 * a_vec)) / psi
    inv12 <- (-rho_star * (s1^a_vec) * (s2^b_vec)) / psi
    inv22 <- ((sigma^2) * (s2^(2 * b_vec))) / psi

    w11 <- as.numeric(z_hat %*% inv11)
    w12 <- as.numeric(z_hat %*% inv12)
    w22 <- as.numeric(z_hat %*% inv22)
    r1 <- rowSums(z_hat * (sweep(est$y1_hat, 2L, inv11, "*") + sweep(est$y2_hat, 2L, inv12, "*")))
    r2 <- rowSums(z_hat * (sweep(est$y1_hat, 2L, inv12, "*") + sweep(est$y2_hat, 2L, inv22, "*")))

    H <- rbind(cbind(crossprod(X, w11 * X), crossprod(X, w12 * W)),
               cbind(crossprod(W, w12 * X), crossprod(W, w22 * W)))
    rhs <- c(as.numeric(crossprod(X, r1)), as.numeric(crossprod(W, r2)))
    betac_new <- tryCatch(as.numeric(solve(H, rhs)), error = function(e) c(beta, gamma))
    beta_new  <- betac_new[1:p]
    gamma_new <- betac_new[(p + 1L):(p + q)]

    # CM-3
    mu1_new <- as.numeric(X %*% beta_new)
    mu2_new <- as.numeric(W %*% gamma_new)
    Em <- compute_E_mats(est, mu1_new, mu2_new)
    G11 <- sum(z_hat * sweep(Em$E11, 2L, s1^(2 * a_vec), "*"))
    G22 <- sum(z_hat * sweep(Em$E22, 2L, s2^(2 * b_vec), "*"))
    G12 <- sum(z_hat * sweep(Em$E12, 2L, (s1^a_vec) * (s2^b_vec), "*"))

    rho_star_new <- G12 / G22
    psi_new      <- max((G11 - 2 * rho_star_new * G12 + (rho_star_new^2) * G22) / n, 1e-8)
    sigma2_new   <- psi_new + rho_star_new^2
    sigma_new    <- sqrt(sigma2_new)
    rho_new      <- max(min(rho_star_new / sigma_new, 0.995), -0.995)

    # CM-4 and CM-5
    if (model == "SLn") {
      nu21_new <- 1; nu22_new <- 1
    } else if (model == "SLcn") {
      N_c <- sum(z_hat[, 4L])
      if (N_c > 0) {
        tr_sum <- sum(z_hat[, 4L] * (Em$E11[, 4L] - 2 * rho_star_new * Em$E12[, 4L] +
                                       sigma2_new * Em$E22[, 4L])) / psi_new
        nu_c <- min(max(2 * N_c / tr_sum, nu_min), 1.0)
      } else {
        nu_c <- nu21
      }
      nu21_new <- nu_c; nu22_new <- nu_c
    } else {
      N1 <- sum(z_hat[, 2L] + z_hat[, 4L])
      A1 <- sum(z_hat[, 2L] * Em$E11[, 2L] + z_hat[, 4L] * Em$E11[, 4L])
      B1 <- sum(z_hat[, 2L] * Em$E12[, 2L] + z_hat[, 4L] * s2 * Em$E12[, 4L])
      s1_new <- cm4_s1_update(N1, A1, B1, rho_star_new, psi_new, s1, nu_min)
      nu21_new <- s1_new^2

      N2 <- sum(z_hat[, 3L] + z_hat[, 4L])
      A2 <- sum(z_hat[, 3L] * Em$E22[, 3L] + z_hat[, 4L] * Em$E22[, 4L])
      B2 <- sum(z_hat[, 3L] * Em$E12[, 3L] + z_hat[, 4L] * s1_new * Em$E12[, 4L])
      s2_new <- cm5_s2_update(N2, A2, B2, rho_star_new, sigma2_new, psi_new, s2, nu_min)
      nu22_new <- s2_new^2
    }

    beta <- beta_new; gamma <- gamma_new; sigma <- sigma_new; rho <- rho_new
    pi_vec <- pi_new; nu21 <- nu21_new; nu22 <- nu22_new

    ll_new <- loglik_DSLcn(X, W, V1, C, beta, gamma, sigma, rho, pi_vec, nu21, nu22)
    if (is.finite(ll_new) && abs(ll_new - ll_prev) / (1 + abs(ll_prev)) < tol && iter >= 5L) {
      ll_prev <- ll_new
      break
    }
    ll_prev <- ll_new
  }

  list(beta = beta, gamma = gamma, sigma = sigma, rho = rho,
       pi_vec = pi_vec, nu21 = nu21, nu22 = nu22, loglik = ll_prev)
}

# Hybrid ECM warm-up + BFGS polish + Empirical SEs
score_DSLcn <- function(X, W, V1, C, beta, gamma, sigma, rho,
                        pi_vec, nu21, nu22) {
  n <- length(C); p <- ncol(X); q <- ncol(W)
  a_vec <- c(0, 1, 0, 1); b_vec <- c(0, 0, 1, 1)
  mu1 <- as.numeric(X %*% beta); mu2 <- as.numeric(W %*% gamma)
  s1 <- sqrt(nu21); s2 <- sqrt(nu22)
  omr2 <- 1 - rho^2; denom_rho <- sqrt(omr2)

  est <- estep_DSLcn(X, W, V1, C, beta, gamma, sigma, rho, pi_vec, nu21, nu22)
  z_hat <- est$z_hat
  Em <- compute_E_mats(est, mu1, mu2)
  r1_hat <- est$y1_hat - mu1
  r2_hat <- est$y2_hat - mu2

  ll_i <- loglik_i_DSLcn(X, W, V1, C, beta, gamma, sigma, rho, pi_vec, nu21, nu22)
  z_tilde <- matrix(0, n, 4L)
  idx1 <- which(C == 1L); idx0 <- which(C == 0L)
  for (m in 1:4) {
    if (length(idx1) > 0L) {
      sd1 <- sigma * (s1^(-a_vec[m]))
      Delta <- ((s2^b_vec[m]) * mu2[idx1] +
                  (rho / sigma) * (s1^a_vec[m]) * (V1[idx1] - mu1[idx1])) / denom_rho
      z_tilde[idx1, m] <- exp(dnorm(V1[idx1], mu1[idx1], sd1, log = TRUE) +
                                pnorm(Delta, log.p = TRUE) - ll_i[idx1])
    }
    if (length(idx0) > 0L) {
      cb <- (s2^b_vec[m]) * mu2[idx0]
      z_tilde[idx0, m] <- exp(pnorm(-cb, log.p = TRUE) - ll_i[idx0])
    }
  }

  s_beta_fac <- numeric(n); s_gamma_fac <- numeric(n)
  s_sigma <- rep(-1 / sigma, n); s_rho <- rep(rho / omr2, n)

  for (m in 1:4) {
    a <- a_vec[m]; b <- b_vec[m]
    sa <- s1^a; sb <- s2^b; zm <- z_hat[, m]
    s_beta_fac  <- s_beta_fac  + zm * ((nu21^a) * r1_hat[, m] / sigma - rho * sa * sb * r2_hat[, m]) / (sigma * omr2)
    s_gamma_fac <- s_gamma_fac + zm * ((nu22^b) * r2_hat[, m] - (rho / sigma) * sa * sb * r1_hat[, m]) / omr2
    s_sigma     <- s_sigma     + zm * ((nu21^a) * Em$E11[, m] / (sigma^2) - rho * sa * sb * Em$E12[, m] / sigma) / (sigma * omr2)
    s_rho       <- s_rho       + zm * ((1 + rho^2) * sa * sb * Em$E12[, m] / sigma -
                                         rho * ((nu21^a) * Em$E11[, m] / (sigma^2) + (nu22^b) * Em$E22[, m])) / (omr2^2)
  }

  S_beta  <- X * s_beta_fac
  S_gamma <- W * s_gamma_fac
  S_pi    <- cbind(z_tilde[, 2L] - z_tilde[, 1L],
                   z_tilde[, 3L] - z_tilde[, 1L],
                   z_tilde[, 4L] - z_tilde[, 1L])

  s_nu21 <- numeric(n)
  for (m in c(2L, 4L)) {
    b <- b_vec[m]
    s_nu21 <- s_nu21 + 0.5 * z_hat[, m] *
      (1 / nu21 - (Em$E11[, m] / (sigma^2) - rho * (nu21^(-0.5)) * (s2^b) * Em$E12[, m] / sigma) / omr2)
  }
  s_nu22 <- numeric(n)
  for (m in c(3L, 4L)) {
    a <- a_vec[m]
    s_nu22 <- s_nu22 + 0.5 * z_hat[, m] *
      (1 / nu22 - (Em$E22[, m] - rho * (s1^a) * (nu22^(-0.5)) * Em$E12[, m] / sigma) / omr2)
  }

  S <- cbind(S_beta, S_gamma, s_sigma, s_rho, S_pi, s_nu21, s_nu22)
  colnames(S) <- c(paste0("beta", 1:p), paste0("gamma", 1:q),
                   "sigma", "rho", "pi10", "pi01", "pi11", "nu21", "nu22")
  S
}

compute_se_model <- function(X, W, V1, C, fit_obj, model) {
  p <- ncol(X); q <- ncol(W)
  S <- score_DSLcn(X, W, V1, C, fit_obj$beta, fit_obj$gamma, fit_obj$sigma,
                   fit_obj$rho, fit_obj$pi_vec, fit_obj$nu21, fit_obj$nu22)
  n_tot <- ncol(S)
  se_out <- rep(NA_real_, n_tot)
  names(se_out) <- colnames(S)

  if (model == "SLn") {
    act <- 1:(p + q + 2L)
    Ie <- crossprod(S[, act, drop = FALSE])
    se_act <- tryCatch(sqrt(diag(solve(Ie))), error = function(e) rep(NA_real_, length(act)))
    se_out[act] <- se_act
    return(se_out)
  }

  if (model == "SLcn") {
    # Transform S_pi11 -> s_nu1 = s_pi11, and s_nu2 = s_nu21 + s_nu22
    S_slcn <- cbind(S[, 1:(p + q + 2L), drop = FALSE],
                    nu1 = S[, "pi11"],
                    nu2 = S[, "nu21"] + S[, "nu22"])
    nu1 <- fit_obj$pi_vec[4L]; nu2 <- fit_obj$nu21
    act <- 1:(p + q + 2L)
    if (nu1 > 1e-4 && nu1 < 1 - 1e-4) act <- c(act, p + q + 3L)
    if (nu1 > 1e-4 && nu2 > 2e-4 && nu2 < 1 - 1e-4) act <- c(act, p + q + 4L)
    Ie <- crossprod(S_slcn[, act, drop = FALSE])
    se_act <- tryCatch(sqrt(diag(solve(Ie))), error = function(e) rep(NA_real_, length(act)))
    se_sub <- rep(NA_real_, ncol(S_slcn)); names(se_sub) <- colnames(S_slcn)
    se_sub[act] <- se_act
    se_out[1:(p + q + 2L)] <- se_sub[1:(p + q + 2L)]
    se_out["pi11"] <- se_sub["nu1"]
    se_out["nu21"] <- se_sub["nu2"]
    se_out["nu22"] <- se_sub["nu2"]
    return(se_out)
  }

  if (model == "IDSLcn") {
    # Parameters: beta, gamma, sigma, rho, nu11, nu12, nu21, nu22
    nu11 <- fit_obj$pi_vec[2L] + fit_obj$pi_vec[4L]
    nu12 <- fit_obj$pi_vec[3L] + fit_obj$pi_vec[4L]
    # Chain rule from (pi10, pi01, pi11) to (nu11, nu12)
    s_nu11 <- (1 - nu12) * S[, "pi10"] - nu12 * S[, "pi01"] + nu12 * S[, "pi11"]
    s_nu12 <- -nu11 * S[, "pi10"] + (1 - nu11) * S[, "pi01"] + nu11 * S[, "pi11"]
    S_id <- cbind(S[, 1:(p + q + 2L), drop = FALSE],
                  nu11 = s_nu11, nu12 = s_nu12,
                  nu21 = S[, "nu21"], nu22 = S[, "nu22"])
    act <- 1:(p + q + 2L)
    if (nu11 > 1e-4 && nu11 < 1 - 1e-4) act <- c(act, p + q + 3L)
    if (nu12 > 1e-4 && nu12 < 1 - 1e-4) act <- c(act, p + q + 4L)
    if (nu11 > 1e-4 && fit_obj$nu21 > 2e-4 && fit_obj$nu21 < 1 - 1e-4) act <- c(act, p + q + 5L)
    if (nu12 > 1e-4 && fit_obj$nu22 > 2e-4 && fit_obj$nu22 < 1 - 1e-4) act <- c(act, p + q + 6L)
    Ie <- crossprod(S_id[, act, drop = FALSE])
    se_act <- tryCatch(sqrt(diag(solve(Ie))), error = function(e) rep(NA_real_, length(act)))
    se_sub <- rep(NA_real_, ncol(S_id)); names(se_sub) <- colnames(S_id)
    se_sub[act] <- se_act
    se_out[1:(p + q + 2L)] <- se_sub[1:(p + q + 2L)]
    se_out["pi10"] <- se_sub["nu11"]
    se_out["pi01"] <- se_sub["nu12"]
    se_out["nu21"] <- se_sub["nu21"]
    se_out["nu22"] <- se_sub["nu22"]
    return(se_out)
  }

  # Full DSLcn: omit boundary weights or nu2j == 1 when inverting Ie
  act <- 1:(p + q + 2L)
  pi_v <- fit_obj$pi_vec
  if (pi_v[1L] > 1e-4) {
    if (pi_v[2L] > 1e-4) act <- c(act, p + q + 3L)
    if (pi_v[3L] > 1e-4) act <- c(act, p + q + 4L)
    if (pi_v[4L] > 1e-4) act <- c(act, p + q + 5L)
  }
  nu11 <- pi_v[2L] + pi_v[4L]
  nu12 <- pi_v[3L] + pi_v[4L]
  if (nu11 > 1e-3 && fit_obj$nu21 > 2e-4 && fit_obj$nu21 < 1 - 1e-4) act <- c(act, p + q + 6L)
  if (nu12 > 1e-3 && fit_obj$nu22 > 2e-4 && fit_obj$nu22 < 1 - 1e-4) act <- c(act, p + q + 7L)

  Ie <- crossprod(S[, act, drop = FALSE])
  se_act <- tryCatch(sqrt(diag(solve(Ie))), error = function(e) rep(NA_real_, length(act)))
  se_out[act] <- se_act
  se_out
}

polish_bfgs_model <- function(X, W, V1, C, fit_obj, model,
                              nu_min = 1e-4, majority_typical = FALSE) {
  p <- ncol(X); q <- ncol(W)
  b0 <- fit_obj$beta; g0 <- fit_obj$gamma
  sg0 <- max(fit_obj$sigma, 1e-3)
  rh0 <- max(min(fit_obj$rho, 0.99), -0.99)

  to_u <- function(val) qlogis(min(max((val - nu_min) / (1 - nu_min), 1e-5), 1 - 1e-5))
  from_u <- function(u) nu_min + (1 - nu_min) * plogis(u)
  d_from_u <- function(u) { qv <- plogis(u); (1 - nu_min) * qv * (1 - qv) }

  if (model == "SLn") {
    par0 <- c(b0, g0, log(sg0), atanh(rh0))
    nll <- function(par) {
      val <- -loglik_DSLcn(X, W, V1, C, par[1:p], par[(p + 1L):(p + q)],
                           exp(par[p + q + 1L]), tanh(par[p + q + 2L]),
                           c(1, 0, 0, 0), 1, 1)
      if (is.finite(val)) val else 1e15
    }
    ngr <- function(par) {
      sg <- exp(par[p + q + 1L]); rh <- tanh(par[p + q + 2L])
      S <- score_DSLcn(X, W, V1, C, par[1:p], par[(p + 1L):(p + q)],
                       sg, rh, c(1, 0, 0, 0), 1, 1)
      g <- colSums(S)
      out <- -c(g[1:(p + q)], g[p + q + 1L] * sg, g[p + q + 2L] * (1 - rh^2))
      if (all(is.finite(out))) out else rep(0, length(par))
    }
    opt <- optim(par0, nll, gr = ngr, method = "BFGS", control = list(maxit = 600, reltol = 1e-11))
    par <- opt$par
    return(list(beta = par[1:p], gamma = par[(p + 1L):(p + q)],
                sigma = exp(par[p + q + 1L]), rho = tanh(par[p + q + 2L]),
                pi_vec = c(1, 0, 0, 0), nu21 = 1, nu22 = 1, loglik = -opt$value))
  }

  if (model == "SLcn") {
    ub_nu1 <- if (majority_typical) 0.5 else 1.0
    nu1_0 <- min(max(fit_obj$pi_vec[4L], 1e-4), ub_nu1 - 1e-4)
    par0 <- c(b0, g0, log(sg0), atanh(rh0), qlogis(nu1_0 / ub_nu1), to_u(fit_obj$nu21))
    nll <- function(par) {
      nu1 <- ub_nu1 * plogis(par[p + q + 3L]); nu2 <- from_u(par[p + q + 4L])
      val <- -loglik_DSLcn(X, W, V1, C, par[1:p], par[(p + 1L):(p + q)],
                           exp(par[p + q + 1L]), tanh(par[p + q + 2L]),
                           c(1 - nu1, 0, 0, nu1), nu2, nu2)
      if (is.finite(val)) val else 1e15
    }
    ngr <- function(par) {
      sg <- exp(par[p + q + 1L]); rh <- tanh(par[p + q + 2L])
      p1 <- plogis(par[p + q + 3L]); nu1 <- ub_nu1 * p1
      nu2 <- from_u(par[p + q + 4L])
      S <- score_DSLcn(X, W, V1, C, par[1:p], par[(p + 1L):(p + q)],
                       sg, rh, c(1 - nu1, 0, 0, nu1), nu2, nu2)
      g <- colSums(S)
      out <- -c(g[1:(p + q)],
                g[p + q + 1L] * sg,
                g[p + q + 2L] * (1 - rh^2),
                g["pi11"] * ub_nu1 * p1 * (1 - p1),
                (g["nu21"] + g["nu22"]) * d_from_u(par[p + q + 4L]))
      if (all(is.finite(out))) out else rep(0, length(par))
    }
    opt <- optim(par0, nll, gr = ngr, method = "BFGS", control = list(maxit = 600, reltol = 1e-11))
    par <- opt$par
    nu1 <- ub_nu1 * plogis(par[p + q + 3L]); nu2 <- from_u(par[p + q + 4L])
    return(list(beta = par[1:p], gamma = par[(p + 1L):(p + q)],
                sigma = exp(par[p + q + 1L]), rho = tanh(par[p + q + 2L]),
                pi_vec = c(1 - nu1, 0, 0, nu1), nu21 = nu2, nu22 = nu2, loglik = -opt$value))
  }

  if (model == "IDSLcn") {
    ub_nu1 <- if (majority_typical) 0.5 else 1.0
    nu11_0 <- min(max(fit_obj$pi_vec[2L] + fit_obj$pi_vec[4L], 1e-4), ub_nu1 - 1e-4)
    nu12_0 <- min(max(fit_obj$pi_vec[3L] + fit_obj$pi_vec[4L], 1e-4), ub_nu1 - 1e-4)
    par0 <- c(b0, g0, log(sg0), atanh(rh0),
              qlogis(nu11_0 / ub_nu1), qlogis(nu12_0 / ub_nu1),
              to_u(fit_obj$nu21), to_u(fit_obj$nu22))
    nll <- function(par) {
      nu11 <- ub_nu1 * plogis(par[p + q + 3L]); nu12 <- ub_nu1 * plogis(par[p + q + 4L])
      pi_v <- c((1 - nu11) * (1 - nu12), nu11 * (1 - nu12), (1 - nu11) * nu12, nu11 * nu12)
      val <- -loglik_DSLcn(X, W, V1, C, par[1:p], par[(p + 1L):(p + q)],
                           exp(par[p + q + 1L]), tanh(par[p + q + 2L]),
                           pi_v, from_u(par[p + q + 5L]), from_u(par[p + q + 6L]))
      if (is.finite(val)) val else 1e15
    }
    ngr <- function(par) {
      sg <- exp(par[p + q + 1L]); rh <- tanh(par[p + q + 2L])
      p1 <- plogis(par[p + q + 3L]); p2 <- plogis(par[p + q + 4L])
      nu11 <- ub_nu1 * p1; nu12 <- ub_nu1 * p2
      pi_v <- c((1 - nu11) * (1 - nu12), nu11 * (1 - nu12), (1 - nu11) * nu12, nu11 * nu12)
      S <- score_DSLcn(X, W, V1, C, par[1:p], par[(p + 1L):(p + q)],
                       sg, rh, pi_v, from_u(par[p + q + 5L]), from_u(par[p + q + 6L]))
      g <- colSums(S)
      g_nu11 <- (1 - nu12) * g["pi10"] - nu12 * g["pi01"] + nu12 * g["pi11"]
      g_nu12 <- -nu11 * g["pi10"] + (1 - nu11) * g["pi01"] + nu11 * g["pi11"]
      out <- -c(g[1:(p + q)],
                g[p + q + 1L] * sg,
                g[p + q + 2L] * (1 - rh^2),
                g_nu11 * ub_nu1 * p1 * (1 - p1),
                g_nu12 * ub_nu1 * p2 * (1 - p2),
                g["nu21"] * d_from_u(par[p + q + 5L]),
                g["nu22"] * d_from_u(par[p + q + 6L]))
      if (all(is.finite(out))) out else rep(0, length(par))
    }
    opt <- optim(par0, nll, gr = ngr, method = "BFGS", control = list(maxit = 700, reltol = 1e-11))
    par <- opt$par
    nu11 <- ub_nu1 * plogis(par[p + q + 3L]); nu12 <- ub_nu1 * plogis(par[p + q + 4L])
    pi_v <- c((1 - nu11) * (1 - nu12), nu11 * (1 - nu12), (1 - nu11) * nu12, nu11 * nu12)
    return(list(beta = par[1:p], gamma = par[(p + 1L):(p + q)],
                sigma = exp(par[p + q + 1L]), rho = tanh(par[p + q + 2L]),
                pi_vec = pi_v, nu21 = from_u(par[p + q + 5L]), nu22 = from_u(par[p + q + 6L]),
                loglik = -opt$value))
  }

  # Full DSLcn
  if (majority_typical) {
    nu11_0 <- min(max(fit_obj$pi_vec[2L] + fit_obj$pi_vec[4L], 1e-4), 0.499)
    nu12_0 <- min(max(fit_obj$pi_vec[3L] + fit_obj$pi_vec[4L], 1e-4), 0.499)
    alpha0 <- min(max(fit_obj$pi_vec[4L] / max(min(nu11_0, nu12_0), 1e-4), 1e-4), 1 - 1e-4)
    par0 <- c(b0, g0, log(sg0), atanh(rh0),
              qlogis(nu11_0 / 0.5), qlogis(nu12_0 / 0.5), qlogis(alpha0),
              to_u(fit_obj$nu21), to_u(fit_obj$nu22))
    nll <- function(par) {
      nu11 <- 0.5 * plogis(par[p + q + 3L]); nu12 <- 0.5 * plogis(par[p + q + 4L])
      pi11 <- plogis(par[p + q + 5L]) * min(nu11, nu12)
      pi_v <- c(1 - nu11 - nu12 + pi11, nu11 - pi11, nu12 - pi11, pi11)
      val <- -loglik_DSLcn(X, W, V1, C, par[1:p], par[(p + 1L):(p + q)],
                           exp(par[p + q + 1L]), tanh(par[p + q + 2L]),
                           pi_v, from_u(par[p + q + 6L]), from_u(par[p + q + 7L]))
      if (is.finite(val)) val else 1e15
    }
    ngr <- function(par) {
      sg <- exp(par[p + q + 1L]); rh <- tanh(par[p + q + 2L])
      p1 <- plogis(par[p + q + 3L]); p2 <- plogis(par[p + q + 4L]); al <- plogis(par[p + q + 5L])
      nu11 <- 0.5 * p1; nu12 <- 0.5 * p2
      m12 <- min(nu11, nu12)
      pi11 <- al * m12
      pi_v <- c(1 - nu11 - nu12 + pi11, nu11 - pi11, nu12 - pi11, pi11)
      S <- score_DSLcn(X, W, V1, C, par[1:p], par[(p + 1L):(p + q)],
                       sg, rh, pi_v, from_u(par[p + q + 6L]), from_u(par[p + q + 7L]))
      g <- colSums(S)
      g10 <- g["pi10"]; g01 <- g["pi01"]; g11 <- g["pi11"]
      if (nu11 <= nu12) {
        g_nu11 <- (1 - al) * g10 - al * g01 + al * g11
        g_nu12 <- g01
      } else {
        g_nu11 <- g10
        g_nu12 <- -al * g10 + (1 - al) * g01 + al * g11
      }
      g_al <- m12 * (g11 - g10 - g01)
      out <- -c(g[1:(p + q)],
                g[p + q + 1L] * sg,
                g[p + q + 2L] * (1 - rh^2),
                g_nu11 * 0.5 * p1 * (1 - p1),
                g_nu12 * 0.5 * p2 * (1 - p2),
                g_al * al * (1 - al),
                g["nu21"] * d_from_u(par[p + q + 6L]),
                g["nu22"] * d_from_u(par[p + q + 7L]))
      if (all(is.finite(out))) out else rep(0, length(par))
    }
    opt <- optim(par0, nll, gr = ngr, method = "BFGS", control = list(maxit = 800, reltol = 1e-11))
    par <- opt$par
    nu11 <- 0.5 * plogis(par[p + q + 3L]); nu12 <- 0.5 * plogis(par[p + q + 4L])
    pi11 <- plogis(par[p + q + 5L]) * min(nu11, nu12)
    pi_v <- c(1 - nu11 - nu12 + pi11, nu11 - pi11, nu12 - pi11, pi11)
    return(list(beta = par[1:p], gamma = par[(p + 1L):(p + q)],
                sigma = exp(par[p + q + 1L]), rho = tanh(par[p + q + 2L]),
                pi_vec = pi_v, nu21 = from_u(par[p + q + 6L]), nu22 = from_u(par[p + q + 7L]),
                loglik = -opt$value))
  } else {
    pi_c <- pmax(fit_obj$pi_vec, 1e-6); pi_c <- pi_c / sum(pi_c)
    par0 <- c(b0, g0, log(sg0), atanh(rh0),
              log(pi_c[2:4] / pi_c[1L]),
              to_u(fit_obj$nu21), to_u(fit_obj$nu22))
    nll <- function(par) {
      eta_pi <- pmin(pmax(par[(p + q + 3L):(p + q + 5L)], -25), 25)
      raw_pi <- c(1, exp(eta_pi)); pi_v <- raw_pi / sum(raw_pi)
      val <- -loglik_DSLcn(X, W, V1, C, par[1:p], par[(p + 1L):(p + q)],
                           exp(par[p + q + 1L]), tanh(par[p + q + 2L]),
                           pi_v, from_u(par[p + q + 6L]), from_u(par[p + q + 7L]))
      if (is.finite(val)) val else 1e15
    }
    ngr <- function(par) {
      sg <- exp(par[p + q + 1L]); rh <- tanh(par[p + q + 2L])
      eta_pi <- pmin(pmax(par[(p + q + 3L):(p + q + 5L)], -25), 25)
      raw_pi <- c(1, exp(eta_pi)); pi_v <- raw_pi / sum(raw_pi)
      S <- score_DSLcn(X, W, V1, C, par[1:p], par[(p + 1L):(p + q)],
                       sg, rh, pi_v, from_u(par[p + q + 6L]), from_u(par[p + q + 7L]))
      g <- colSums(S)
      g_pi <- g[c("pi10", "pi01", "pi11")]
      g_eta <- pi_v[2:4] * (g_pi - sum(pi_v[2:4] * g_pi))
      out <- -c(g[1:(p + q)],
                g[p + q + 1L] * sg,
                g[p + q + 2L] * (1 - rh^2),
                g_eta,
                g["nu21"] * d_from_u(par[p + q + 6L]),
                g["nu22"] * d_from_u(par[p + q + 7L]))
      if (all(is.finite(out))) out else rep(0, length(par))
    }
    opt <- optim(par0, nll, gr = ngr, method = "BFGS", control = list(maxit = 800, reltol = 1e-11))
    par <- opt$par
    eta_pi <- pmin(pmax(par[(p + q + 3L):(p + q + 5L)], -25), 25)
    raw_pi <- c(1, exp(eta_pi)); pi_v <- raw_pi / sum(raw_pi)
    return(list(beta = par[1:p], gamma = par[(p + 1L):(p + q)],
                sigma = exp(par[p + q + 1L]), rho = tanh(par[p + q + 2L]),
                pi_vec = pi_v, nu21 = from_u(par[p + q + 6L]), nu22 = from_u(par[p + q + 7L]),
                loglik = -opt$value))
  }
}

fit_DSLcn_hybrid <- function(X, W, V1, C, model = c("DSLcn", "IDSLcn", "SLcn", "SLn"),
                             nu_min = 1e-4, ecm_iter = 200, majority_typical = TRUE,
                             compute_se = TRUE, n_starts = NULL) {
  model <- match.arg(model)
  n <- length(C); p <- ncol(X); q <- ncol(W)
  h2 <- init_heckman_2step(X, W, V1, C)

  if (model == "SLn") {
    init0 <- list(beta = h2$beta, gamma = h2$gamma, sigma = h2$sigma, rho = h2$rho,
                  pi_vec = c(1, 0, 0, 0), nu21 = 1, nu22 = 1)
    ecm_res <- fit_DSLcn_ecm_single(X, W, V1, C, "SLn", init0, nu_min, 1e-8, ecm_iter)
    best <- polish_bfgs_model(X, W, V1, C, ecm_res, "SLn", nu_min, majority_typical)
    if (best$loglik < ecm_res$loglik) best <- ecm_res
    k_par <- p + q + 2L
  } else {
    if (model == "SLcn") {
      starts <- list(c(0.85, 0, 0, 0.15, 0.15, 0.15),
                     c(0.70, 0, 0, 0.30, 0.08, 0.08),
                     c(0.90, 0, 0, 0.10, 0.35, 0.35))
      k_par <- p + q + 4L
    } else if (model == "IDSLcn") {
      starts <- list(c(0.7225, 0.1275, 0.1275, 0.0225, 0.15, 0.15),
                     c(0.6400, 0.1600, 0.1600, 0.0400, 0.08, 0.08),
                     c(0.8100, 0.0900, 0.0900, 0.0100, 0.30, 0.30))
      k_par <- p + q + 6L
    } else {
      starts <- list(c(0.70, 0.10, 0.10, 0.10, 0.15, 0.15),
                     c(0.70, 0.15, 0.10, 0.05, 0.08, 0.20),
                     c(0.70, 0.05, 0.20, 0.05, 0.20, 0.08),
                     c(0.80, 0.02, 0.02, 0.16, 0.12, 0.12))
      k_par <- p + q + 7L
    }
    if (!is.null(n_starts)) starts <- starts[1:min(n_starts, length(starts))]

    best <- NULL
    for (s in starts) {
      init_s <- list(beta = h2$beta, gamma = h2$gamma, sigma = h2$sigma, rho = h2$rho,
                     pi_vec = s[1:4], nu21 = s[5], nu22 = s[6])
      ecm_res <- fit_DSLcn_ecm_single(X, W, V1, C, model, init_s, nu_min, 1e-7, ecm_iter)
      cand <- polish_bfgs_model(X, W, V1, C, ecm_res, model, nu_min, majority_typical)
      if (cand$loglik < ecm_res$loglik) cand <- ecm_res
      if (is.null(best) || cand$loglik > best$loglik) best <- cand
    }
  }

  best$k_par <- k_par
  best$AIC   <- -2 * best$loglik + 2 * k_par
  best$BIC   <- -2 * best$loglik + k_par * log(n)

  est <- estep_DSLcn(X, W, V1, C, best$beta, best$gamma, best$sigma,
                     best$rho, best$pi_vec, best$nu21, best$nu22)
  best$z_hat <- est$z_hat
  best$eps1_hat <- est$z_hat[, 2L] + est$z_hat[, 4L]
  best$eps2_hat <- est$z_hat[, 3L] + est$z_hat[, 4L]
  best$se <- if (compute_se) compute_se_model(X, W, V1, C, best, model) else NULL
  best
}

# ------------------------------------------------------------------------------
# 4. Exact SLt Model (Marchenko & Genton, 2012) via Multi-Start BFGS
# ------------------------------------------------------------------------------

loglik_SLt <- function(X, W, V1, C, beta, gamma, sigma, rho, nu) {
  mu1 <- as.numeric(X %*% beta)
  mu2 <- as.numeric(W %*% gamma)
  omr2 <- 1 - rho^2
  ll <- numeric(length(C))

  idx1 <- which(C == 1L)
  if (length(idx1) > 0L) {
    z1 <- (V1[idx1] - mu1[idx1]) / sigma
    mut <- mu2[idx1] + rho * z1
    scale_t <- sqrt(omr2 * (nu + z1^2) / (nu + 1))
    ll[idx1] <- dt(z1, df = nu, log = TRUE) - log(sigma) +
      pt(mut / scale_t, df = nu + 1, log.p = TRUE)
  }
  idx0 <- which(C == 0L)
  if (length(idx0) > 0L) {
    ll[idx0] <- pt(-mu2[idx0], df = nu, log.p = TRUE)
  }
  sum(ll)
}

fit_SLt <- function(X, W, V1, C, compute_se = TRUE) {
  n <- length(C); p <- ncol(X); q <- ncol(W)
  h2 <- init_heckman_2step(X, W, V1, C)

  nu_min_t <- 0.5; nu_max_t <- 200.0
  to_ut <- function(nu) qlogis((nu - nu_min_t) / (nu_max_t - nu_min_t))
  from_ut <- function(u) nu_min_t + (nu_max_t - nu_min_t) * plogis(u)

  nll <- function(par) {
    be <- par[1:p]; ga <- par[(p + 1L):(p + q)]
    sg <- exp(par[p + q + 1L]); rh <- tanh(par[p + q + 2L])
    nu <- from_ut(par[p + q + 3L])
    val <- -loglik_SLt(X, W, V1, C, be, ga, sg, rh, nu)
    if (is.finite(val)) val else 1e15
  }

  ngr <- function(par) {
    be <- par[1:p]; ga <- par[(p + 1L):(p + q)]
    sg <- exp(par[p + q + 1L]); rh <- tanh(par[p + q + 2L])
    u_nu <- par[p + q + 3L]; nu <- from_ut(u_nu)
    mu1 <- as.numeric(X %*% be); mu2 <- as.numeric(W %*% ga)
    omr2 <- 1 - rh^2

    s_mu1 <- numeric(n); s_mu2 <- numeric(n); s_lsg <- numeric(n); s_rh <- numeric(n)
    idx1 <- which(C == 1L)
    if (length(idx1) > 0L) {
      z1 <- (V1[idx1] - mu1[idx1]) / sg
      r  <- sqrt(nu + z1^2)
      st <- sqrt(omr2 / (nu + 1))
      u  <- (mu2[idx1] + rh * z1) / (st * r)
      K  <- exp(dt(u, df = nu + 1, log = TRUE) - pt(u, df = nu + 1, log.p = TRUE))
      A  <- -(nu + 1) * z1 / (r^2)
      du_dz1  <- (rh * nu - mu2[idx1] * z1) / (st * (r^3))
      du_dmu2 <- 1 / (st * r)
      du_drh  <- (z1 + rh * mu2[idx1]) / (omr2 * st * r)
      dz1_tot <- A + K * du_dz1
      s_mu1[idx1] <- -dz1_tot / sg
      s_mu2[idx1] <- K * du_dmu2
      s_lsg[idx1] <- -1 - z1 * dz1_tot
      s_rh[idx1]  <- K * du_drh
    }
    idx0 <- which(C == 0L)
    if (length(idx0) > 0L) {
      s_mu2[idx0] <- -exp(dt(mu2[idx0], df = nu, log = TRUE) - pt(-mu2[idx0], df = nu, log.p = TRUE))
    }

    eps_nu <- 1e-5
    d_par <- numeric(length(par)); d_par[p + q + 3L] <- eps_nu
    g_nu <- (nll(par + d_par) - nll(par - d_par)) / (2 * eps_nu)

    out <- c(-as.numeric(crossprod(X, s_mu1)),
             -as.numeric(crossprod(W, s_mu2)),
             -sum(s_lsg),
             -sum(s_rh) * omr2,
             g_nu)
    if (all(is.finite(out))) out else rep(0, length(par))
  }

  best_opt <- NULL
  for (nu0 in c(3, 8, 25)) {
    par0 <- c(h2$beta, h2$gamma, log(h2$sigma), atanh(h2$rho), to_ut(nu0))
    opt <- optim(par0, nll, gr = ngr, method = "BFGS", control = list(maxit = 500, reltol = 1e-11))
    if (is.null(best_opt) || opt$value < best_opt$value) best_opt <- opt
  }

  par <- best_opt$par
  beta <- par[1:p]; gamma <- par[(p + 1L):(p + q)]
  sigma <- exp(par[p + q + 1L]); rho <- tanh(par[p + q + 2L])
  nu <- from_ut(par[p + q + 3L])
  ll <- -best_opt$value
  k_par <- p + q + 3L

  se <- NULL
  if (compute_se) {
    nll_orig <- function(th) {
      sg <- th[p + q + 1L]; rh <- th[p + q + 2L]; nv <- th[p + q + 3L]
      if (sg <= 0 || abs(rh) >= 1 || nv <= 0.1) return(1e15)
      -loglik_SLt(X, W, V1, C, th[1:p], th[(p + 1L):(p + q)], sg, rh, nv)
    }
    th_hat <- c(beta, gamma, sigma, rho, nu)
    H <- optimHess(th_hat, nll_orig)
    se <- tryCatch(sqrt(diag(solve(H))), error = function(e) rep(NA_real_, k_par))
    names(se) <- c(paste0("beta", 1:p), paste0("gamma", 1:q), "sigma", "rho", "nu")
  }

  list(beta = beta, gamma = gamma, sigma = sigma, rho = rho, nu = nu,
       loglik = ll, k_par = k_par,
       AIC = -2 * ll + 2 * k_par, BIC = -2 * ll + k_par * log(n), se = se)
}