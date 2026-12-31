#' Simulate Confounded Continuous, BYM2 Areal, or Multivariate Spatial Data
#'
#' Generates spatial benchmarks with optional spatial confounding between
#' covariates and latent spatial fields, supporting univariate continuous fields,
#' exact Riebler-scaled BYM2 areal maps, and high-dimensional Visium-style ZINB
#' spatial transcriptomics.
#'
#' @param N Number of sites/spots (for `"bym2"`, must be a square grid if `W` is
#'   not supplied, default `400L`).
#' @param S Number of responses (`1L` for univariate, `>1L` for multivariate
#'   spatial factor simulation).
#' @param K_true True number of spatial factors (for `S > 1L`, default `3L`).
#' @param family Response family: `"gaussian"`, `"binomial"`, `"poisson"`,
#'   `"nb"`, `"zinb"`, or `"gamma"`.
#' @param spatial_type `"continuous"` (default) or `"bym2"`.
#' @param W Optional adjacency matrix for `"bym2"`; if `NULL`, constructs a
#'   queen-rook grid of size \eqn{\lfloor\sqrt{N}\rfloor \times \lfloor\sqrt{N}\rfloor}.
#' @param beta_true Numeric true covariate slope (default `0.6`).
#' @param confound Strength of spatial confounding correlating covariate `x`
#'   with the latent spatial field (default `0.6`).
#' @param sigma_spatial Spatial field SD (default `0.8`).
#' @param phi_bym2 True BYM2 structured mixing proportion \eqn{\phi \in (0, 1)}
#'   (default `0.75`).
#' @param disp Dispersion parameter (`sigma^2` for Gaussian, `theta` for
#'   NB/ZINB, shape for Gamma; default `2.0`).
#' @param pi0 Zero-inflation probability for `"zinb"` (default `0.25`).
#' @param seed Random seed (default `42L`).
#'
#' @return A list with `Y`, `X`, `coords`, `W`, `offset`, `f_true`, `beta_true`,
#'   and `truth`.
#' @example examples/sim_spatial.R
#' @export
sim_spatial <- function(N = 400L, S = 1L, K_true = 3L,
                        family = c("gaussian", "binomial", "poisson", "nb", "zinb", "gamma"),
                        spatial_type = c("continuous", "bym2"),
                        W = NULL, beta_true = 0.6, confound = 0.6,
                        sigma_spatial = 0.8, phi_bym2 = 0.75,
                        disp = 2.0, pi0 = 0.25, seed = 42L) {
  family <- match.arg(family)
  spatial_type <- match.arg(spatial_type)
  if (!is.null(seed)) set.seed(seed)

  if (spatial_type == "bym2") {
    if (is.null(W)) {
      g <- round(sqrt(N))
      N <- g * g
      coords <- as.matrix(expand.grid(x = seq_len(g), y = seq_len(g)))
      W <- matrix(0.0, N, N)
      for (i in seq_len(N)) {
        d1 <- abs(coords[, 1L] - coords[i, 1L]) + abs(coords[, 2L] - coords[i, 2L])
        W[i, d1 == 1] <- 1.0
      }
    } else {
      W <- as.matrix(W); N <- nrow(W)
      coords <- NULL
    }
    bm <- bym2_precision(W)
    z_u <- stats::rnorm(ncol(bm$B)) / sqrt(bm$pen_d)
    u_str <- as.numeric(bm$B %*% z_u)
    v_iid <- stats::rnorm(N)
    v_iid <- v_iid - mean(v_iid)
    f_true <- sigma_spatial * (sqrt(phi_bym2) * u_str + sqrt(1.0 - phi_bym2) * v_iid)
    # Regional broad-scale spatial confounding (top smooth Laplacian modes, Paciorek 2010 regime)
    k_smooth <- min(10L, ncol(bm$B))
    ord_sm <- order(bm$pen_d)[seq_len(k_smooth)]
    f_conf_base <- as.numeric(bm$B[, ord_sm, drop = FALSE] %*% z_u[ord_sm])
    F_true <- matrix(f_true, N, 1L)
  } else {
    coords <- cbind(x = stats::runif(N, 0, 1), y = stats::runif(N, 0, 1))
    # Smooth multi-scale spatial fields
    K_eff <- if (S == 1L) 1L else max(1L, as.integer(K_true))
    F_true <- matrix(0.0, N, K_eff)
    for (k in seq_len(K_eff)) {
      if (k == 1L) {
        fk <- sin(2 * pi * coords[, 1L]) * cos(pi * coords[, 2L])
      } else if (k == 2L) {
        fk <- exp(-((coords[, 1L] - 0.3)^2 + (coords[, 2L] - 0.7)^2) / 0.08) -
              exp(-((coords[, 1L] - 0.75)^2 + (coords[, 2L] - 0.25)^2) / 0.08)
      } else if (k == 3L) {
        fk <- cos(2 * pi * coords[, 2L]) * (coords[, 1L] - 0.5)
      } else {
        cx <- stats::runif(1, 0.2, 0.8); cy <- stats::runif(1, 0.2, 0.8)
        fk <- exp(-((coords[, 1L] - cx)^2 + (coords[, 2L] - cy)^2) / 0.06)
      }
      fk <- as.numeric(scale(fk))
      F_true[, k] <- sigma_spatial * fk
    }
    f_true <- F_true[, 1L]
    f_conf_base <- f_true
  }

  # Spatially confounded covariate x (correlated with structured spatial field!)
  f_std <- as.numeric(scale(f_conf_base))
  x_cov <- confound * f_std + sqrt(max(0.05, 1.0 - confound^2)) * stats::rnorm(N)
  X <- matrix(x_cov, N, 1L, dimnames = list(NULL, "x1"))
  offset <- rep(0.0, N)

  draw_fam <- function(eta) {
    if (family == "gaussian") {
      eta + stats::rnorm(length(eta), 0, sqrt(disp))
    } else if (family == "binomial") {
      stats::rbinom(length(eta), 1L, 1.0 / (1.0 + exp(-eta)))
    } else if (family == "poisson") {
      stats::rpois(length(eta), exp(pmin(10, eta)))
    } else if (family == "nb") {
      stats::rnbinom(length(eta), size = disp, mu = exp(pmin(10, eta)))
    } else if (family == "zinb") {
      cnt <- stats::rnbinom(length(eta), size = disp, mu = exp(pmin(10, eta)))
      ifelse(stats::runif(length(eta)) < pi0, 0L, cnt)
    } else {
      mu <- exp(pmin(10, eta))
      stats::rgamma(length(eta), shape = disp, scale = mu / disp)
    }
  }

  if (S == 1L) {
    b0 <- if (family %in% c("poisson", "nb", "zinb")) 1.0 else 0.2
    eta <- b0 + beta_true * x_cov + f_true + offset
    Y <- draw_fam(eta)
    Lambda_true <- matrix(1.0, 1L, 1L)
    B_true <- c("(Intercept)" = b0, x1 = beta_true)
  } else {
    K_eff <- as.integer(K_true)
    if (K_eff == 0L) {
      F_true <- matrix(0.0, N, 0L)
      Lambda_true <- matrix(0.0, S, 0L)
      eta_sp <- matrix(0.0, N, S)
    } else {
      Lambda_true <- matrix(stats::rnorm(S * K_eff, 0, 0.8), S, K_eff)
      eta_sp <- F_true %*% t(Lambda_true)
    }
    b0_s <- stats::rnorm(S, if (family %in% c("poisson", "nb", "zinb")) 0.8 else 0.0, 0.3)
    b1_s <- stats::rnorm(S, 0, 0.5) * (stats::runif(S) < 0.4)
    if (length(beta_true) == 1L && beta_true == 0) b1_s[] <- 0.0
    Y <- matrix(0.0, N, S)
    for (s in seq_len(S)) {
      eta_s <- b0_s[s] + b1_s[s] * x_cov + eta_sp[, s] + offset
      Y[, s] <- draw_fam(eta_s)
    }
    colnames(Y) <- paste0("Gene", seq_len(S))
    B_true <- rbind("(Intercept)" = b0_s, x1 = b1_s)
  }

  list(
    Y = Y, X = X, coords = coords, W = W, offset = offset,
    f_true = f_true, F_true = F_true, Lambda_true = Lambda_true,
    beta_true = B_true,
    truth = list(sigma_spatial = sigma_spatial, phi_bym2 = phi_bym2,
                 K_true = K_true, disp = disp, pi0 = pi0)
  )
}
