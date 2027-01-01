#' Fast Univariate & Multivariate Spatiotemporal and BYM2 Areal GLMMs
#'
#' Fits univariate or multivariate spatial and spatiotemporal Generalised Linear
#' Mixed Models across Gaussian, Binomial, Poisson, Negative Binomial (`"nb"`),
#' Zero-Inflated Negative Binomial (`"zinb"`), and Gamma outcomes with optional
#' exposure offsets and native missing values (`NA`). Automatically dispatches:
#' \itemize{
#'   \item **Areal Disease Mapping (`W` supplied or `spatial_type = "bym2"`):**
#'     Exact Riebler-scaled BYM2 spectral Laplace-REML jointly estimating total
#'     spatial variance \eqn{\sigma^2} and spatial mixing proportion
#'     \eqn{\phi \in (0, 1)} with exact REML curvature standard errors.
#'   \item **Continuous 2-D/3-D Univariate Spatial GLMMs:** Penalised B-spline
#'     or Matern-3/2 basis with Fellner-Schall Wood REML smoothness selection,
#'     exact spatial-confounding Schur-complement covariances, and spatial-block
#'     Huber-White sandwich SEs.
#'   \item **High-Dimensional Multivariate Spatial Factor Models (`ncol(Y) > 1`):**
#'     Column-major OpenMP alternating Fisher-Newton across \eqn{S} responses
#'     (e.g., 10,000 Visium spots x 100 ZINB genes) with single-pass
#'     Fisher-calibrated automatic spatial factor rank selection (`n_factors = "auto"`)
#'     and per-factor Fellner-Schall REML smoothness.
#' }
#'
#' @param Y Numeric vector (univariate, length \eqn{N}) or \eqn{N \times S}
#'   response matrix (`NA` entries natively supported).
#' @param X Optional \eqn{N \times P} fixed-effect design matrix (an intercept
#'   column is automatically prepended if absent).
#' @param coords Optional \eqn{N \times 2} spatial coordinate matrix for
#'   continuous spatial/spatiotemporal models.
#' @param W Optional \eqn{N \times N} symmetric areal adjacency matrix (e.g.,
#'   from `spdep::nb2mat(..., style = "B")`) for exact BYM2 areal models.
#' @param time Optional numeric vector of length \eqn{N} for 3-D spatiotemporal
#'   modelling.
#' @param offset Optional numeric vector (length \eqn{N}) or \eqn{N \times S}
#'   matrix of log-exposure / library-size offsets (default `NULL` -> zeros).
#' @param family Response distribution: `"gaussian"`, `"binomial"`, `"poisson"`,
#'   `"nb"`, `"zinb"`, or `"gamma"`.
#' @param spatial_type `"auto"` (selects `"bym2"` when `W` is supplied, else
#'   `"bspline"`), `"bym2"`, `"bspline"`, `"matern"`, or `"none"`.
#' @param n_knots Number of 1-D knots per spatial dimension (default `6L`).
#' @param n_factors For multivariate `Y`: `"auto"` (default, Gavish-Donoho
#'   threshold on spatially projected Fisher score residuals) or non-negative
#'   integer \eqn{K}.
#' @param max_factors Maximum spatial factors when `n_factors = "auto"` (default
#'   `10L`).
#' @param rank_mult Multiplier on the random-matrix noise edge for automatic
#'   spatial rank selection (default `1.48`).
#' @param block_id Optional integer vector of geographic block IDs for
#'   spatial-block Huber-White sandwich covariance estimation.
#' @param n_blocks Number of automatic spatial blocks if `block_id` is `NULL`
#'   (default `12L`).
#' @param lam_init Initial smoothness penalty (default `1.0`).
#' @param max_outer Maximum outer REML / alternating iterations (default `20L`).
#' @param ncores Number of OpenMP threads (default `1L`).
#' @param data Optional data frame when `Y` is supplied as a model formula.
#'
#' @return An object of class `"autoSpatial"`.
#' @example examples/spatial_glmm.R
#'
#' @useDynLib autoSpatial, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom stats kmeans median qnorm pnorm pt rnorm rpois rbinom rnbinom
#'   rgamma sd var
#' @export
spatial_glmm <- function(Y, X = NULL, coords = NULL, W = NULL, time = NULL,
                         offset = NULL,
                         family = c("gaussian", "binomial", "poisson", "nb", "zinb", "gamma"),
                         spatial_type = c("auto", "bym2", "bspline", "matern", "none"),
                         n_knots = 6L,
                         n_factors = "auto",
                         max_factors = 10L,
                         rank_mult = 1.48,
                         block_id = NULL,
                         n_blocks = 12L,
                         lam_init = 1.0,
                         max_outer = 20L,
                         ncores = 1L,
                         data = NULL) {
  t0 <- proc.time()[["elapsed"]]
  family <- match.arg(family)
  spatial_type <- match.arg(spatial_type)
  if (is.null(ncores)) ncores <- .hpc_available_cores()
  ncores <- max(1L, as.integer(ncores))
  .prev_thr <- .hpc_with_threads(blas = .hpc_blas_cap(ncores), openmp = ncores)
  on.exit(.hpc_restore_threads(.prev_thr), add = TRUE)
  fam_code <- match(family, c("gaussian", "binomial", "poisson", "nb", "zinb", "gamma")) - 1L

  # Optional formula interface: spatial_glmm(y ~ x1 + trt + offset(log(E)), data = df, coords/W = ...)
  # Also supports an S4 Matrix::sparseMatrix on the LHS (e.g., Visium sparse counts Y_sp ~ x1 + trt)
  fml_meta <- NULL
  if (inherits(Y, "formula")) {
    if (is.null(data)) stop("Supply `data` when passing a formula to spatial_glmm().", call. = FALSE)
    lhs_sp <- NULL
    f_use <- Y
    if (length(Y) == 3L) {
      lv <- tryCatch(eval(Y[[2L]], envir = data, enclos = environment(Y)), error = function(e) NULL)
      if (inherits(lv, "Matrix")) {
        lhs_sp <- lv
        f_use[[2L]] <- NULL
      }
    }
    mf <- stats::model.frame(f_use, data = data, na.action = stats::na.pass)
    tt <- stats::terms(mf)
    y_resp <- if (!is.null(lhs_sp)) lhs_sp else stats::model.response(mf)
    off_mf <- stats::model.offset(mf)
    if (is.null(offset) && !is.null(off_mf)) offset <- off_mf
    X_full <- stats::model.matrix(tt, mf)
    fml_meta <- list(
      formula = Y, terms = stats::delete.response(tt), terms_full = tt,
      xlevels = stats::.getXlevels(tt, mf), contrasts = attr(X_full, "contrasts"),
      assign = attr(X_full, "assign"), na.action = attr(mf, "na.action"),
      model = if (nrow(mf) <= 50000L) mf else NULL
    )
    Y <- y_resp
    X <- X_full
  }

  is_mat <- is.matrix(Y) || is.data.frame(Y) || inherits(Y, "Matrix")
  Y_mat <- if (is_mat) as.matrix(Y) else matrix(as.numeric(Y), ncol = 1L)
  storage.mode(Y_mat) <- "double"
  N <- nrow(Y_mat); S <- ncol(Y_mat)
  if (is.null(colnames(Y_mat))) colnames(Y_mat) <- paste0("Y", seq_len(S))

  # Design matrix X with guaranteed intercept
  if (is.null(X)) {
    X_mat <- matrix(1.0, N, 1L, dimnames = list(NULL, "(Intercept)"))
  } else {
    X_mat <- as.matrix(X)
    storage.mode(X_mat) <- "double"
    if (is.null(colnames(X_mat))) colnames(X_mat) <- paste0("x", seq_len(ncol(X_mat)))
    has_int <- any(apply(X_mat, 2L, function(v) stats::sd(v) < 1e-10 && abs(mean(v) - 1.0) < 1e-6))
    if (!has_int) {
      X_mat <- cbind("(Intercept)" = 1.0, X_mat)
    }
  }
  P <- ncol(X_mat)

  # Offsets
  if (is.null(offset)) {
    Off_mat <- matrix(0.0, N, 1L)
  } else if (is.matrix(offset)) {
    Off_mat <- offset; storage.mode(Off_mat) <- "double"
  } else {
    Off_mat <- matrix(as.numeric(offset), N, 1L)
  }

  # Spatial basis construction
  if (spatial_type == "auto") {
    spatial_type <- if (!is.null(W)) "bym2" else if (!is.null(coords)) "bspline" else "none"
  }
  basis <- NULL
  if (spatial_type == "bym2") {
    if (is.null(W)) stop("Adjacency matrix W is required for spatial_type = 'bym2'.")
    basis <- bym2_precision(W)
  } else if (spatial_type %in% c("bspline", "matern")) {
    if (is.null(coords)) stop("coords is required for continuous spatial_type.")
    basis <- spatial_basis(coords, n_knots = n_knots, time = time, type = spatial_type)
  } else {
    basis <- structure(list(B = matrix(0.0, N, 0L), pen_d = numeric(0),
                            type = "none", N = N), class = "autoSpatial_basis")
  }
  B_mat <- basis$B
  pen_d <- basis$pen_d
  Mb <- ncol(B_mat)

  # Geographic block IDs for spatial-block Huber-White sandwich SEs
  if (is.null(block_id)) {
    block_id <- .make_spatial_blocks(coords = coords, W = W, N = N, n_blocks = n_blocks)
  } else {
    block_id <- as.integer(as.factor(block_id))
  }

  nc <- max(1L, as.integer(ncores))

  if (S == 1L) {
    # ---------------- UNIVARIATE SPATIAL / BYM2 GLMM ----------------
    y_v <- as.numeric(Y_mat[, 1L])
    ok <- !is.na(y_v)
    disp_init <- if (family == "gaussian") max(0.05, stats::var(y_v[ok]) * 0.5)
                 else if (family %in% c("nb", "zinb")) 2.0
                 else if (family == "gamma") 2.0
                 else 1.0
    pi0_init <- if (family == "zinb") min(0.5, max(0.05, mean(y_v[ok] == 0) * 0.5)) else 0.0

    fit_c <- spatial_glm_reml_cpp(
      fam = fam_code, y_vec = y_v, offset_vec = as.numeric(Off_mat[, 1L]),
      X_mat = X_mat, B_mat = B_mat, pen_d_vec = pen_d,
      block_id = block_id, is_bym2 = (spatial_type == "bym2"),
      lam_init = lam_init, phi_init = 0.5,
      disp_init = disp_init, pi0_init = pi0_init,
      max_outer = as.integer(max_outer), ncores = nc
    )
    beta <- as.numeric(fit_c$beta); names(beta) <- colnames(X_mat)
    V_obs <- fit_c$V_obs; V_sand <- fit_c$V_sand
    dimnames(V_obs) <- list(colnames(X_mat), colnames(X_mat))
    dimnames(V_sand) <- list(colnames(X_mat), colnames(X_mat))

    # BYM2 REML SEs on (log_sigma2, logit_phi)
    bym2_info <- NULL
    if (spatial_type == "bym2") {
      H2 <- fit_c$H_reml_bym2
      H2 <- 0.5 * (H2 + t(H2))
      eig2 <- eigen(H2, symmetric = TRUE)
      V2 <- eig2$vectors %*% (t(eig2$vectors) / pmax(eig2$values, 1e-4))
      bym2_info <- list(
        sigma = sqrt(fit_c$sigma2),
        sigma2 = fit_c$sigma2,
        phi = fit_c$phi,
        se_log_sigma2 = sqrt(max(0, V2[1L, 1L])),
        se_logit_phi = sqrt(max(0, V2[2L, 2L])),
        vcov_hyper = V2
      )
    }

    elapsed <- proc.time()[["elapsed"]] - t0
    return(structure(list(
      mode = "univariate",
      family = family,
      spatial_type = spatial_type,
      beta = beta,
      V_obs = V_obs,
      V_sand = V_sand,
      u = fit_c$u,
      f_hat = fit_c$f_hat,
      f_se = fit_c$f_se,
      eta = fit_c$eta,
      fitted = .inv_link_spatial(fit_c$eta, family),
      lambda = fit_c$lambda,
      sigma2 = fit_c$sigma2,
      phi = fit_c$phi,
      bym2 = bym2_info,
      disp = fit_c$disp,
      pi0 = fit_c$pi0,
      edf_spatial = fit_c$edf_spatial,
      loglik = fit_c$loglik,
      reml_ll = fit_c$reml_ll,
      site_ll = fit_c$site_ll,
      converged = fit_c$converged,
      n_iter = fit_c$n_iter,
      elapsed = elapsed,
      basis = basis,
      block_id = block_id,
      X_design = if (N <= 50000L) X_mat else NULL,
      formula = if (!is.null(fml_meta)) fml_meta$formula else NULL,
      terms = if (!is.null(fml_meta)) fml_meta$terms else NULL,
      terms_full = if (!is.null(fml_meta)) fml_meta$terms_full else NULL,
      xlevels = if (!is.null(fml_meta)) fml_meta$xlevels else NULL,
      contrasts = if (!is.null(fml_meta)) fml_meta$contrasts else NULL,
      na.action = if (!is.null(fml_meta)) fml_meta$na.action else NULL,
      model = if (!is.null(fml_meta)) fml_meta$model else NULL,
      call = match.call(),
      meta = list(N = N, S = 1L, P = P, Mb = Mb, x_names = colnames(X_mat),
                  y_names = colnames(Y_mat), fam_code = fam_code)
    ), class = "autoSpatial"))
  } else {
    # ---------------- MULTIVARIATE SPATIAL FACTOR GLMM ----------------
    # Step 1: Null per-gene GLMs (K = 0) to get baseline coefs, dispersions & score residuals
    Bcoef0 <- matrix(0.0, P, S)
    disp0 <- rep(if (family == "gaussian") 1.0 else if (family %in% c("nb", "zinb", "gamma")) 2.0 else 1.0, S)
    pi0_0 <- rep(if (family == "zinb") 0.15 else 0.0, S)
    for (s in seq_len(S)) {
      ys <- Y_mat[, s]; ok <- !is.na(ys)
      m_y <- mean(ys[ok])
      if (family == "gaussian") {
        Bcoef0[1L, s] <- m_y
        disp0[s] <- max(0.05, stats::var(ys[ok]))
      } else if (family == "binomial") {
        p_m <- min(0.95, max(0.05, m_y))
        Bcoef0[1L, s] <- log(p_m / (1.0 - p_m))
      } else {
        off_s <- if (ncol(Off_mat) == 1L) Off_mat[, 1L] else Off_mat[, s]
        Bcoef0[1L, s] <- log(max(0.05, m_y)) - mean(off_s[ok])
      }
      if (family == "zinb") pi0_0[s] <- min(0.6, max(0.05, mean(ys[ok] == 0) * 0.4))
    }

    fit0 <- spatial_multivar_fit_cpp(
      fam = fam_code, Y_mat = Y_mat, Offset_mat = Off_mat, X_mat = X_mat,
      B_mat = B_mat, pen_d_vec = pen_d,
      Bcoef_init = Bcoef0, U_init = matrix(0.0, Mb, 0L), Lam_init = matrix(0.0, S, 0L),
      disp_init = disp0, pi0_init = pi0_0, lam_u_init = numeric(0),
      max_outer = 6L, tol = 1e-4, ncores = nc
    )

    diag0 <- spatial_multivar_diag_cpp(
      fam = fam_code, Y_mat = Y_mat, Offset_mat = Off_mat, X_mat = X_mat,
      F_mat = matrix(0.0, N, 0L), Bcoef = fit0$B_coef, Lam = matrix(0.0, S, 0L),
      disp_vec = fit0$disp, pi0_vec = fit0$pi0, block_id = block_id, ncores = nc
    )

    # Step 2: Single-pass Fisher-calibrated automatic spatial rank via Q_B^T R_score!
    K_sel <- 0L
    hit_cap <- FALSE
    sv_spatial <- numeric(0)
    tau_edge <- NA_real_
    U_init <- matrix(0.0, Mb, 0L)
    Lam_init <- matrix(0.0, S, 0L)

    if (Mb > 0L) {
      # Orthonormalise spatial basis B (also orthogonal to X_mat so covariate signal isn't double counted!)
      qr_X <- qr(X_mat)
      B_perp <- qr.resid(qr_X, B_mat)
      qr_B <- qr(B_perp)
      rk_B <- qr_B$rank
      if (rk_B > 0L) {
        Q_B <- qr.Q(qr_B)[, seq_len(rk_B), drop = FALSE]
        # Z_sp = Q_B^T R_score has unit-variance noise entries under spatial H0!
        Z_sp <- crossprod(Q_B, diag0$R_score) # rk_B x S
        sv <- svd(Z_sp)
        sv_spatial <- sv$d
        # Unknown-noise Gavish-Donoho bulk scaling (exact MP median -> noise scale)
        beta_asp <- min(rk_B, S) / max(rk_B, S)
        mp_med_norm <- 1.0 - 0.16 * beta_asp
        sv_med <- stats::median(sv$d)
        emp_scale <- max(1.0, sv_med / (mp_med_norm * sqrt(max(rk_B, S))))
        tau_edge <- rank_mult * emp_scale * (sqrt(rk_B) + sqrt(S))
        if (is.character(n_factors) && identical(tolower(n_factors), "auto")) {
          K_raw <- sum(sv$d > tau_edge)
          K_cap <- min(as.integer(max_factors), rk_B, S)
          K_sel <- min(K_raw, K_cap)
          hit_cap <- (K_raw >= K_cap && K_cap > 0L)
        } else {
          K_sel <- min(as.integer(n_factors), rk_B, S)
        }
        if (K_sel > 0L) {
          # Warm-start F = Q_B * U_sv * sqrt(N/rk_B), project back onto B_mat via ridge LS
          F_init <- Q_B %*% sv$u[, seq_len(K_sel), drop = FALSE]
          F_sd <- apply(F_init, 2L, stats::sd)
          F_sd[F_sd < 1e-6] <- 1.0
          F_init <- sweep(F_init, 2L, F_sd, "/")
          BtB <- crossprod(B_mat) + diag(1e-3, Mb)
          U_init <- solve(BtB, crossprod(B_mat, F_init))
          Lam_init <- sv$v[, seq_len(K_sel), drop = FALSE] %*%
            diag(sv$d[seq_len(K_sel)] * F_sd / sqrt(N), K_sel, K_sel)
        }
      }
    }

    # Step 3: Full compiled OpenMP alternating Fisher-Newton + per-factor REML
    if (K_sel > 0L) {
      fit_m <- spatial_multivar_fit_cpp(
        fam = fam_code, Y_mat = Y_mat, Offset_mat = Off_mat, X_mat = X_mat,
        B_mat = B_mat, pen_d_vec = pen_d,
        Bcoef_init = fit0$B_coef, U_init = U_init, Lam_init = Lam_init,
        disp_init = fit0$disp, pi0_init = fit0$pi0,
        lam_u_init = rep(lam_init, K_sel),
        max_outer = as.integer(max_outer), tol = 1e-4, ncores = nc
      )
    } else {
      fit_m <- fit0
    }

    diag_m <- spatial_multivar_diag_cpp(
      fam = fam_code, Y_mat = Y_mat, Offset_mat = Off_mat, X_mat = X_mat,
      F_mat = fit_m$F_spatial, Bcoef = fit_m$B_coef, Lam = fit_m$Lambda,
      disp_vec = fit_m$disp, pi0_vec = fit_m$pi0, block_id = block_id, ncores = nc
    )

    B_coef <- fit_m$B_coef
    dimnames(B_coef) <- list(colnames(X_mat), colnames(Y_mat))
    SE_obs <- diag_m$SE_obs; SE_sand <- diag_m$SE_sand
    dimnames(SE_obs) <- dimnames(B_coef); dimnames(SE_sand) <- dimnames(B_coef)
    Lam <- fit_m$Lambda; rownames(Lam) <- colnames(Y_mat)
    if (K_sel > 0L) {
      colnames(Lam) <- paste0("SF", seq_len(K_sel))
      colnames(fit_m$F_spatial) <- paste0("SF", seq_len(K_sel))
      colnames(fit_m$U) <- paste0("SF", seq_len(K_sel))
    }

    elapsed <- proc.time()[["elapsed"]] - t0
    return(structure(list(
      mode = "multivariate",
      family = family,
      spatial_type = spatial_type,
      B_coef = B_coef,
      SE_obs = SE_obs,
      SE_sand = SE_sand,
      U = fit_m$U,
      F_spatial = fit_m$F_spatial,
      Lambda = Lam,
      K_spatial = K_sel,
      hit_cap = hit_cap,
      sv_spatial = sv_spatial,
      tau_edge = tau_edge,
      lam_u = fit_m$lam_u,
      disp = stats::setNames(fit_m$disp, colnames(Y_mat)),
      pi0 = stats::setNames(fit_m$pi0, colnames(Y_mat)),
      loglik = fit_m$loglik,
      site_ll = diag_m$site_ll,
      converged = fit_m$converged,
      n_iter = fit_m$n_iter,
      elapsed = elapsed,
      basis = basis,
      block_id = block_id,
      X_design = if (N <= 50000L) X_mat else NULL,
      formula = if (!is.null(fml_meta)) fml_meta$formula else NULL,
      terms = if (!is.null(fml_meta)) fml_meta$terms else NULL,
      terms_full = if (!is.null(fml_meta)) fml_meta$terms_full else NULL,
      xlevels = if (!is.null(fml_meta)) fml_meta$xlevels else NULL,
      contrasts = if (!is.null(fml_meta)) fml_meta$contrasts else NULL,
      na.action = if (!is.null(fml_meta)) fml_meta$na.action else NULL,
      model = if (!is.null(fml_meta)) fml_meta$model else NULL,
      call = match.call(),
      meta = list(N = N, S = S, P = P, Mb = Mb, x_names = colnames(X_mat),
                  y_names = colnames(Y_mat), fam_code = fam_code,
                  n_knots = n_knots, max_factors = max_factors, rank_mult = rank_mult)
    ), class = "autoSpatial"))
  }
}

.inv_link_spatial <- function(eta, family) {
  if (family == "gaussian") eta
  else if (family == "binomial") 1.0 / (1.0 + exp(-pmax(-18, pmin(18, eta))))
  else exp(pmax(-15, pmin(15, eta)))
}

.make_spatial_blocks <- function(coords, W, N, n_blocks = 12L) {
  nb <- min(max(4L, as.integer(n_blocks)), max(4L, floor(N / 4L)))
  if (!is.null(coords)) {
    sc <- scale(as.matrix(coords)[, 1:2, drop = FALSE])
    sc[is.na(sc)] <- 0.0
    set.seed(1L)
    km <- stats::kmeans(sc, centers = min(nb, nrow(unique(sc))), iter.max = 30L)
    return(as.integer(km$cluster))
  } else if (!is.null(W)) {
    # Spectral graph embedding (Fiedler + next eigenvector) for contiguous areal blocks
    W <- as.matrix(W); W <- 0.5 * (W + t(W)); diag(W) <- 0
    Q <- diag(rowSums(W), N, N) - W
    eig <- eigen(Q, symmetric = TRUE)
    pos <- which(eig$values > 1e-8)
    idx <- rev(pos)[seq_len(min(3L, length(pos)))]
    emb <- eig$vectors[, idx, drop = FALSE]
    set.seed(1L)
    km <- stats::kmeans(emb, centers = min(nb, nrow(unique(emb))), iter.max = 30L)
    return(as.integer(km$cluster))
  } else {
    rep(seq_len(nb), length.out = N)
  }
}
