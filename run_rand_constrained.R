# ==============================================================================
# run_rand_constrained.R (~30 seconds)
# Fits SLcn, IDSLcn, DSLcn on RandHIE (n=5574) under majority-typical
# constraint (nu11 <= 0.5, nu12 <= 0.5) using fast analytical gradients.
# ==============================================================================

source("DSLcn_engine.R")

# Fast analytical-gradient version of polish_bfgs_model in memory
polish_bfgs_model <- function(X, W, V1, C, fit_obj, model,
                              nu_min = 1e-4, majority_typical = FALSE) {
  p <- ncol(X); q <- ncol(W)
  b0 <- fit_obj$beta; g0 <- fit_obj$gamma
  sg0 <- max(fit_obj$sigma, 1e-3)
  rh0 <- max(min(fit_obj$rho, 0.99), -0.99)
  to_u <- function(val) qlogis(min(max((val - nu_min) / (1 - nu_min), 1e-5), 1 - 1e-5))
  from_u <- function(u) nu_min + (1 - nu_min) * plogis(u)
  d_from_u <- function(u) { qv <- plogis(u); (1 - nu_min) * qv * (1 - qv) }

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
      S <- score_DSLcn(X, W, V1, C, par[1:p], par[(p + 1L):(p + q)],
                       sg, rh, c(1 - nu1, 0, 0, nu1), from_u(par[p + q + 4L]), from_u(par[p + q + 4L]))
      g <- colSums(S)
      out <- -c(g[1:(p + q)], g[p + q + 1L] * sg, g[p + q + 2L] * (1 - rh^2),
                g["pi11"] * ub_nu1 * p1 * (1 - p1),
                (g["nu21"] + g["nu22"]) * d_from_u(par[p + q + 4L]))
      if (all(is.finite(out))) out else rep(0, length(par))
    }
    opt <- optim(par0, nll, gr = ngr, method = "BFGS", control = list(maxit = 400, reltol = 1e-10))
    par <- opt$par; nu1 <- ub_nu1 * plogis(par[p + q + 3L]); nu2 <- from_u(par[p + q + 4L])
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
      out <- -c(g[1:(p + q)], g[p + q + 1L] * sg, g[p + q + 2L] * (1 - rh^2),
                g_nu11 * ub_nu1 * p1 * (1 - p1), g_nu12 * ub_nu1 * p2 * (1 - p2),
                g["nu21"] * d_from_u(par[p + q + 5L]), g["nu22"] * d_from_u(par[p + q + 6L]))
      if (all(is.finite(out))) out else rep(0, length(par))
    }
    opt <- optim(par0, nll, gr = ngr, method = "BFGS", control = list(maxit = 400, reltol = 1e-10))
    par <- opt$par; nu11 <- ub_nu1 * plogis(par[p + q + 3L]); nu12 <- ub_nu1 * plogis(par[p + q + 4L])
    pi_v <- c((1 - nu11) * (1 - nu12), nu11 * (1 - nu12), (1 - nu11) * nu12, nu11 * nu12)
    return(list(beta = par[1:p], gamma = par[(p + 1L):(p + q)],
                sigma = exp(par[p + q + 1L]), rho = tanh(par[p + q + 2L]),
                pi_vec = pi_v, nu21 = from_u(par[p + q + 5L]), nu22 = from_u(par[p + q + 6L]),
                loglik = -opt$value))
  }

  # DSLcn majority_typical = TRUE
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
    nu11 <- 0.5 * p1; nu12 <- 0.5 * p2; m12 <- min(nu11, nu12)
    pi11 <- al * m12; pi_v <- c(1 - nu11 - nu12 + pi11, nu11 - pi11, nu12 - pi11, pi11)
    S <- score_DSLcn(X, W, V1, C, par[1:p], par[(p + 1L):(p + q)],
                     sg, rh, pi_v, from_u(par[p + q + 6L]), from_u(par[p + q + 7L]))
    g <- colSums(S); g10 <- g["pi10"]; g01 <- g["pi01"]; g11 <- g["pi11"]
    if (nu11 <= nu12) { g_nu11 <- (1 - al) * g10 - al * g01 + al * g11; g_nu12 <- g01 }
    else              { g_nu11 <- g10; g_nu12 <- -al * g10 + (1 - al) * g01 + al * g11 }
    g_al <- m12 * (g11 - g10 - g01)
    out <- -c(g[1:(p + q)], g[p + q + 1L] * sg, g[p + q + 2L] * (1 - rh^2),
              g_nu11 * 0.5 * p1 * (1 - p1), g_nu12 * 0.5 * p2 * (1 - p2),
              g_al * al * (1 - al),
              g["nu21"] * d_from_u(par[p + q + 6L]), g["nu22"] * d_from_u(par[p + q + 7L]))
    if (all(is.finite(out))) out else rep(0, length(par))
  }
  opt <- optim(par0, nll, gr = ngr, method = "BFGS", control = list(maxit = 450, reltol = 1e-10))
  par <- opt$par; nu11 <- 0.5 * plogis(par[p + q + 3L]); nu12 <- 0.5 * plogis(par[p + q + 4L])
  pi11 <- plogis(par[p + q + 5L]) * min(nu11, nu12)
  pi_v <- c(1 - nu11 - nu12 + pi11, nu11 - pi11, nu12 - pi11, pi11)
  list(beta = par[1:p], gamma = par[(p + 1L):(p + q)],
       sigma = exp(par[p + q + 1L]), rho = tanh(par[p + q + 2L]),
       pi_vec = pi_v, nu21 = from_u(par[p + q + 6L]), nu22 = from_u(par[p + q + 7L]),
       loglik = -opt$value)
}

data("RandHIE", package = "sampleSelection")
sub_rand <- RandHIE[RandHIE$year == 2 & !is.na(RandHIE$educdec), ]
C_rand  <- as.integer(sub_rand$binexp == 1)
V1_rand <- ifelse(C_rand == 1L, sub_rand$lnmeddol, NA_real_)
rhs_rand <- ~ logc + idp + lpi + fmde + physlm + disea + hlthg + hlthf +
  hlthp + linc + lfam + educdec + xage + female + child + fchild + black
X_rand <- model.matrix(rhs_rand, data = sub_rand)

t0 <- proc.time()
f_slcn_c  <- fit_DSLcn_hybrid(X_rand, X_rand, V1_rand, C_rand, "SLcn",   ecm_iter = 100, majority_typical = TRUE, n_starts = 2L)
f_id_c    <- fit_DSLcn_hybrid(X_rand, X_rand, V1_rand, C_rand, "IDSLcn", ecm_iter = 100, majority_typical = TRUE, n_starts = 2L)
f_dslcn_c <- fit_DSLcn_hybrid(X_rand, X_rand, V1_rand, C_rand, "DSLcn",  ecm_iter = 120, majority_typical = TRUE, n_starts = 3L)
cat(sprintf("Completed in %.1f sec.\n\n", (proc.time() - t0)[3L]))

comp_c <- data.frame(
  Model  = c("SLcn_c", "IDSLcn_c", "DSLcn_c"),
  k      = c(f_slcn_c$k_par, f_id_c$k_par, f_dslcn_c$k_par),
  logLik = round(c(f_slcn_c$loglik, f_id_c$loglik, f_dslcn_c$loglik), 3),
  AIC    = round(c(f_slcn_c$AIC, f_id_c$AIC, f_dslcn_c$AIC), 3),
  BIC    = round(c(f_slcn_c$BIC, f_id_c$BIC, f_dslcn_c$BIC), 3)
)
print(comp_c, row.names = FALSE)
cat(sprintf("LRT (DSLcn_c vs SLcn_c) = %.3f | LRT (DSLcn_c vs IDSLcn_c) = %.3f\n",
            2 * (f_dslcn_c$loglik - f_slcn_c$loglik),
            2 * (f_dslcn_c$loglik - f_id_c$loglik)))

tab_c <- data.frame(
  Param    = c(paste0("O_", colnames(X_rand)), paste0("S_", colnames(X_rand)),
               "sigma", "rho", "pi00", "pi10", "pi01", "pi11", "nu21", "nu22"),
  SLcn_c   = round(c(f_slcn_c$beta, f_slcn_c$gamma, f_slcn_c$sigma, f_slcn_c$rho,
                     f_slcn_c$pi_vec, f_slcn_c$nu21, f_slcn_c$nu22), 4),
  DSLcn_c  = round(c(f_dslcn_c$beta, f_dslcn_c$gamma, f_dslcn_c$sigma, f_dslcn_c$rho,
                     f_dslcn_c$pi_vec, f_dslcn_c$nu21, f_dslcn_c$nu22), 4),
  DSLcn_SE = round(c(f_dslcn_c$se[1:(2*ncol(X_rand)+2)], NA,
                     f_dslcn_c$se[c("pi10","pi01","pi11","nu21","nu22")]), 4)
)
print(tab_c, row.names = FALSE)
cat(sprintf("Outliers (DSLcn_c) -> Outcome (C=1): %d | Selection (all/C=1/C=0): %d/%d/%d | Both: %d\n",
            sum(f_dslcn_c$eps1_hat[C_rand == 1] > 0.5),
            sum(f_dslcn_c$eps2_hat > 0.5),
            sum(f_dslcn_c$eps2_hat[C_rand == 1] > 0.5),
            sum(f_dslcn_c$eps2_hat[C_rand == 0] > 0.5),
            sum((f_dslcn_c$eps1_hat > 0.5) & (f_dslcn_c$eps2_hat > 0.5))))
saveRDS(list(slcn = f_slcn_c, id = f_id_c, dslcn = f_dslcn_c, tab = tab_c),
        file = "results_rand_constrained.rds")