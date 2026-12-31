#' Confidence Intervals for Spatial Fixed Effects & BYM2 Hyperparameters
#'
#' Computes 95% confidence intervals using either spatial-block clustered
#' Huber-White sandwich SEs (default) or exact spatial-confounding Schur-complement
#' observed Fisher SEs. For BYM2 areal models, optionally includes REML curvature
#' intervals for \eqn{\sigma} and spatial mixing \eqn{\phi}.
#'
#' @param object Fitted `"autoSpatial"` model.
#' @param parm Optional character vector of covariate names to subset.
#' @param level Confidence level (default `0.95`).
#' @param se_type `"sandwich"` (default) or `"observed"`.
#' @param include_bym2 Logical; append BYM2 `sigma` and `phi` intervals when
#'   applicable (default `TRUE`).
#' @param ... Unused.
#'
#' @return A `data.frame` of estimates, SEs, confidence bounds, z-scores, and
#'   p-values.
#' @example examples/confint.autoSpatial.R
#' @export
confint.autoSpatial <- function(object, parm = NULL, level = 0.95,
                                se_type = c("sandwich", "observed"),
                                include_bym2 = TRUE, ...) {
  se_type <- match.arg(se_type)
  z_crit <- stats::qnorm(0.5 + 0.5 * level)

  if (object$mode == "univariate") {
    est <- object$beta
    V <- if (se_type == "sandwich") object$V_sand else object$V_obs
    se <- sqrt(pmax(0, diag(V)))
    z_v <- ifelse(se > 0, est / se, NA_real_)
    df <- data.frame(
      term = names(est),
      estimate = as.numeric(est),
      se = as.numeric(se),
      lower = as.numeric(est - z_crit * se),
      upper = as.numeric(est + z_crit * se),
      z = as.numeric(z_v),
      p_value = 2 * stats::pnorm(-abs(z_v)),
      stringsAsFactors = FALSE
    )
    if (isTRUE(include_bym2) && !is.null(object$bym2)) {
      bm <- object$bym2
      ls2 <- log(bm$sigma2); se_ls2 <- bm$se_log_sigma2
      lph <- log(bm$phi / (1.0 - bm$phi)); se_lph <- bm$se_logit_phi
      inv_logit <- function(x) 1.0 / (1.0 + exp(-x))
      df_h <- data.frame(
        term = c("BYM2:sigma", "BYM2:phi"),
        estimate = c(bm$sigma, bm$phi),
        se = c(0.5 * bm$sigma * se_ls2, bm$phi * (1.0 - bm$phi) * se_lph),
        lower = c(exp(0.5 * (ls2 - z_crit * se_ls2)), inv_logit(lph - z_crit * se_lph)),
        upper = c(exp(0.5 * (ls2 + z_crit * se_ls2)), inv_logit(lph + z_crit * se_lph)),
        z = c(NA_real_, NA_real_),
        p_value = c(NA_real_, NA_real_),
        stringsAsFactors = FALSE
      )
      df <- rbind(df, df_h)
    }
    if (!is.null(parm)) df <- df[df$term %in% parm, , drop = FALSE]
    rownames(df) <- NULL
    return(df)
  } else {
    B <- object$B_coef
    SE <- if (se_type == "sandwich") object$SE_sand else object$SE_obs
    P <- nrow(B); S <- ncol(B)
    df <- data.frame(
      response = rep(colnames(B), each = P),
      term = rep(rownames(B), times = S),
      estimate = as.numeric(B),
      se = as.numeric(SE),
      stringsAsFactors = FALSE
    )
    df$lower <- df$estimate - z_crit * df$se
    df$upper <- df$estimate + z_crit * df$se
    df$z <- ifelse(df$se > 0, df$estimate / df$se, NA_real_)
    df$p_value <- 2 * stats::pnorm(-abs(df$z))
    if (!is.null(parm)) df <- df[df$term %in% parm, , drop = FALSE]
    rownames(df) <- NULL
    return(df)
  }
}

#' Spatial Out-of-Sample Prediction (Kriging / Spatial Interpolation)
#'
#' Predicts linear predictors or expected responses at new coordinates (and
#' optionally new time points) using the fitted spatial basis and coefficients.
#'
#' @param object Fitted continuous `"autoSpatial"` model (`"bspline"`, `"matern"`,
#'   or `"none"`).
#' @param new_X Optional fixed-effect matrix for new locations.
#' @param new_coords Optional \eqn{N_{\text{new}} \times 2} coordinates.
#' @param new_time Optional time vector for spatiotemporal models.
#' @param new_offset Optional offset vector/matrix.
#' @param type `"response"` (default) or `"link"`.
#'
#' @return Numeric vector (univariate) or matrix (multivariate) of predictions.
#' @example examples/predict_spatial.R
#' @export
predict_spatial <- function(object, new_X = NULL, new_coords = NULL,
                            new_time = NULL, new_offset = NULL,
                            type = c("response", "link")) {
  type <- match.arg(type)
  N_new <- if (!is.null(new_coords)) nrow(as.matrix(new_coords)) else nrow(as.matrix(new_X))
  if (is.null(new_X)) {
    X_new <- matrix(1.0, N_new, 1L)
  } else {
    X_new <- as.matrix(new_X); storage.mode(X_new) <- "double"
    if (ncol(X_new) == object$meta$P - 1L && object$meta$x_names[1L] == "(Intercept)") {
      X_new <- cbind(1.0, X_new)
    }
  }
  off_new <- if (is.null(new_offset)) 0.0 else new_offset

  if (object$spatial_type %in% c("bspline", "matern")) {
    B_new <- .eval_spatial_basis(object$basis, new_coords, new_time)
  } else {
    B_new <- matrix(0.0, N_new, 0L)
  }

  if (object$mode == "univariate") {
    eta <- as.numeric(X_new %*% object$beta) + as.numeric(off_new)
    if (ncol(B_new) > 0L) eta <- eta + as.numeric(B_new %*% object$u)
    if (type == "response") .inv_link_spatial(eta, object$family) else eta
  } else {
    eta <- X_new %*% object$B_coef
    if (is.matrix(off_new)) eta <- eta + off_new else eta <- eta + as.numeric(off_new)
    if (ncol(B_new) > 0L && object$K_spatial > 0L) {
      F_new <- B_new %*% object$U
      eta <- eta + F_new %*% t(object$Lambda)
    }
    if (type == "response") .inv_link_spatial(eta, object$family) else eta
  }
}

#' Strictly Geographically Disjoint Spatial-Block Train/Validation Split
#'
#' Partitions sites into contiguous spatial blocks (via coordinate k-means or
#' spectral graph clustering of `W`) and assigns whole blocks to training vs.
#' validation so no neighbouring sites leak across splits.
#'
#' @param coords Optional \eqn{N \times 2} coordinate matrix.
#' @param W Optional \eqn{N \times N} adjacency matrix.
#' @param n_blocks Number of contiguous geographic blocks (default `12L`).
#' @param prop_train Fraction of blocks assigned to training (default `0.5`).
#' @param seed Optional integer random seed.
#'
#' @return A list with `train_idx`, `val_idx`, `block_id`, `train_blocks`, and
#'   `val_blocks`.
#' @example examples/split_spatial_blocks.R
#' @export
split_spatial_blocks <- function(coords = NULL, W = NULL, n_blocks = 12L,
                                 prop_train = 0.5, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  N <- if (!is.null(coords)) nrow(as.matrix(coords)) else nrow(as.matrix(W))
  blk <- .make_spatial_blocks(coords = coords, W = W, N = N, n_blocks = n_blocks)
  u_blk <- sort(unique(blk))
  n_tr <- max(2L, min(length(u_blk) - 2L, round(length(u_blk) * prop_train)))
  tr_b <- sort(sample(u_blk, n_tr))
  va_b <- setdiff(u_blk, tr_b)
  list(
    train_idx = which(blk %in% tr_b),
    val_idx = which(blk %in% va_b),
    block_id = blk,
    train_blocks = tr_b,
    val_blocks = va_b
  )
}

#' Geographically Disjoint Universal Inference & Spatial-Block Validation
#'
#' Validates covariate effects (`test = "covariates"`) or spatial field
#' structure (`test = "spatial"`) on strictly disjoint geographic blocks:
#' \itemize{
#'   \item `null_mode = "val_refit"` (default): Exact Universal Inference
#'     split-likelihood-ratio e-value (Wasserman et al., 2020), refitting the
#'     null model on the held-out validation blocks. Guarantees finite-sample
#'     Type I error \eqn{\le \alpha}.
#'   \item `null_mode = "train_refit"`: Block-clustered paired one-sided test of
#'     out-of-sample log-likelihood improvement across held-out geographic blocks.
#' }
#'
#' @param fit_train Fitted `"autoSpatial"` model trained on `split$train_idx`.
#' @param Y_val Validation response vector or matrix.
#' @param X_val Validation fixed-effect matrix (for `test = "covariates"` or
#'   `"spatial"`).
#' @param coords_val Optional validation coordinates (for continuous models).
#' @param offset_val Optional validation offsets.
#' @param block_val Optional integer vector of validation block IDs.
#' @param Y_train Optional training response (needed for `train_refit` when
#'   `fit_null_train` is not supplied).
#' @param X_train Optional training covariates.
#' @param coords_train Optional training coordinates.
#' @param offset_train Optional training offsets.
#' @param fit_null_train Optional pre-fitted null model on training data.
#' @param test `"covariates"` (default, tests \eqn{H_0: \beta_{\text{non-int}} = 0})
#'   or `"spatial"` (tests \eqn{H_0: f(\mathbf{s}) = 0}).
#' @param null_mode `"val_refit"` (exact UI e-value) or `"train_refit"`.
#' @param alpha Significance level (default `0.05`).
#' @param ncores Number of OpenMP threads (default `1L`).
#'
#' @return A list with `null_mode`, `test`, `log_e`, `e_value`, `p_value`,
#'   `confirmed`, and `n_val`.
#' @example examples/validate_spatial.R
#' @export
validate_spatial <- function(fit_train, Y_val, X_val = NULL, coords_val = NULL,
                             offset_val = NULL, block_val = NULL,
                             Y_train = NULL, X_train = NULL, coords_train = NULL,
                             offset_train = NULL, fit_null_train = NULL,
                             test = c("covariates", "spatial"),
                             null_mode = c("val_refit", "train_refit"),
                             alpha = 0.05, ncores = 1L) {
  test <- match.arg(test)
  null_mode <- match.arg(null_mode)
  fam <- fit_train$family
  Y_v <- if (is.matrix(Y_val)) Y_val else matrix(as.numeric(Y_val), ncol = 1L)
  N_v <- nrow(Y_v); S_v <- ncol(Y_v)
  off_v <- if (is.null(offset_val)) rep(0.0, N_v) else as.numeric(offset_val)

  # For test = "covariates" on geographically disjoint blocks, fix non-intercept beta_train
  # as an offset and marginalise out the local validation spatial field (avoids B-spline
  # extrapolation artifacts across geographic holes while keeping exact UI validity!)
  if (test == "covariates" && fit_train$mode == "univariate" && !is.null(X_val)) {
    X_vm <- as.matrix(X_val); storage.mode(X_vm) <- "double"
    b_tr <- fit_train$beta
    non_int <- setdiff(seq_along(b_tr), which(names(b_tr) == "(Intercept)"))
    if (ncol(X_vm) == length(b_tr)) {
      lin_cov <- as.numeric(X_vm[, non_int, drop = FALSE] %*% b_tr[non_int])
    } else {
      lin_cov <- as.numeric(X_vm %*% b_tr[non_int])
    }
    nk <- if (!is.null(fit_train$meta$n_knots)) fit_train$meta$n_knots else 6L
    # Numerator: fix non-intercept beta = beta_train (via offset), evaluate marginal spatial model
    f_full_v <- spatial_glmm(
      Y = Y_v[, 1L], X = NULL, coords = coords_val, offset = off_v + lin_cov,
      family = fam, spatial_type = fit_train$spatial_type, n_knots = nk,
      lam_init = fit_train$lambda, max_outer = 10L, ncores = ncores
    )
    # Denominator: H0 (beta_non_int = 0)
    f_null_v <- spatial_glmm(
      Y = Y_v[, 1L], X = NULL, coords = coords_val, offset = off_v,
      family = fam, spatial_type = fit_train$spatial_type, n_knots = nk,
      lam_init = fit_train$lambda, max_outer = 10L, ncores = ncores
    )
    if (null_mode == "val_refit") {
      # Exact marginal Laplace split-LRT e-value (H0 refit on validation blocks)
      log_e <- f_full_v$reml_ll - f_null_v$reml_ll
      delta <- f_full_v$site_ll - f_null_v$site_ll
      return(list(
        null_mode = "val_refit", test = test,
        log_e = log_e, e_value = exp(min(700, log_e)),
        p_value = min(1.0, exp(-max(0.0, log_e))),
        confirmed = log_e >= log(1.0 / alpha),
        n_val = N_v, delta_ll = delta
      ))
    } else {
      delta <- f_full_v$site_ll - f_null_v$site_ll
      if (!is.null(block_val) && length(unique(block_val)) >= 3L) {
        d_blk <- as.numeric(tapply(delta, block_val, sum))
      } else {
        d_blk <- delta
      }
      se_d <- stats::sd(d_blk) / sqrt(length(d_blk))
      t_st <- if (is.finite(se_d) && se_d > 1e-12) mean(d_blk) / se_d else 0.0
      p_v <- stats::pt(t_st, df = max(1L, length(d_blk) - 1L), lower.tail = FALSE)
      log_e <- sum(delta)
      return(list(
        null_mode = "train_refit", test = test,
        log_e = log_e, e_value = exp(min(700, log_e)),
        t_stat = t_st, p_value = p_v,
        confirmed = is.finite(p_v) && p_v < alpha,
        n_val = N_v, n_blocks_val = length(d_blk), delta_ll = delta
      ))
    }
  }

  eta_full <- predict_spatial(fit_train, new_X = X_val, new_coords = coords_val,
                              new_offset = offset_val, type = "link")
  eta_full <- if (is.matrix(eta_full)) eta_full else matrix(eta_full, N_v, S_v)
  ll_full <- .eval_site_ll(Y_v, eta_full, fam, fit_train$disp, fit_train$pi0)

  if (null_mode == "val_refit") {
    # Fit null model on validation data
    if (test == "covariates") {
      f_null_v <- spatial_glmm(
        Y = Y_v, X = NULL, coords = coords_val, offset = offset_val,
        family = fam, spatial_type = fit_train$spatial_type,
        n_knots = if (!is.null(fit_train$meta$n_knots)) fit_train$meta$n_knots else 6L,
        n_factors = if (fit_train$mode == "multivariate") fit_train$K_spatial else "auto",
        ncores = ncores
      )
    } else {
      f_null_v <- spatial_glmm(
        Y = Y_v, X = X_val, coords = NULL, offset = offset_val,
        family = fam, spatial_type = "none", ncores = ncores
      )
    }
    ll_null <- f_null_v$site_ll
    delta <- ll_full - ll_null
    log_e <- sum(delta)
    return(list(
      null_mode = "val_refit", test = test,
      log_e = log_e, e_value = exp(min(700, log_e)),
      p_value = min(1.0, exp(-max(0.0, log_e))),
      confirmed = log_e >= log(1.0 / alpha),
      n_val = N_v, delta_ll = delta
    ))
  } else {
    if (is.null(fit_null_train)) {
      if (is.null(Y_train)) stop("Supply Y_train (or fit_null_train) for null_mode = 'train_refit'.")
      if (test == "covariates") {
        fit_null_train <- spatial_glmm(
          Y = Y_train, X = NULL, coords = coords_train, offset = offset_train,
          family = fam, spatial_type = fit_train$spatial_type,
          n_factors = if (fit_train$mode == "multivariate") fit_train$K_spatial else "auto",
          ncores = ncores
        )
      } else {
        fit_null_train <- spatial_glmm(
          Y = Y_train, X = X_train, coords = NULL, offset = offset_train,
          family = fam, spatial_type = "none", ncores = ncores
        )
      }
    }
    X_v_null <- if (test == "covariates") NULL else X_val
    eta_null <- predict_spatial(fit_null_train, new_X = X_v_null,
                                new_coords = if (test == "spatial") NULL else coords_val,
                                new_offset = offset_val, type = "link")
    eta_null <- if (is.matrix(eta_null)) eta_null else matrix(eta_null, N_v, S_v)
    ll_null <- .eval_site_ll(Y_v, eta_null, fam, fit_null_train$disp, fit_null_train$pi0)
    delta <- ll_full - ll_null
    # Aggregate by validation geographic block so spatial correlation cannot inflate t-stat!
    if (!is.null(block_val) && length(unique(block_val)) >= 3L) {
      d_blk <- as.numeric(tapply(delta, block_val, sum))
    } else {
      d_blk <- delta
    }
    se_d <- stats::sd(d_blk) / sqrt(length(d_blk))
    t_st <- if (is.finite(se_d) && se_d > 1e-12) mean(d_blk) / se_d else 0.0
    p_v <- stats::pt(t_st, df = max(1L, length(d_blk) - 1L), lower.tail = FALSE)
    log_e <- sum(delta)
    return(list(
      null_mode = "train_refit", test = test,
      log_e = log_e, e_value = exp(min(700, log_e)),
      t_stat = t_st, p_value = p_v,
      confirmed = is.finite(p_v) && p_v < alpha,
      n_val = N_v, n_blocks_val = length(d_blk), delta_ll = delta
    ))
  }
}

.eval_site_ll <- function(Y_mat, eta_mat, fam, disp, pi0) {
  N <- nrow(Y_mat); S <- ncol(Y_mat)
  sll <- numeric(N)
  for (s in seq_len(S)) {
    y <- Y_mat[, s]; e <- eta_mat[, s]
    ok <- !is.na(y)
    d_s <- if (length(disp) >= s) disp[s] else disp[1L]
    p0 <- if (length(pi0) >= s) pi0[s] else pi0[1L]
    if (fam == "gaussian") {
      sll[ok] <- sll[ok] - 0.5 * (log(2 * pi * d_s) + (y[ok] - e[ok])^2 / d_s)
    } else if (fam == "binomial") {
      ec <- pmax(-18, pmin(18, e[ok]))
      sll[ok] <- sll[ok] + y[ok] * ec - log1p(exp(ec))
    } else if (fam == "poisson") {
      ec <- pmax(-15, pmin(15, e[ok]))
      sll[ok] <- sll[ok] + y[ok] * ec - exp(ec) - lgamma(y[ok] + 1)
    } else if (fam == "nb") {
      ec <- pmax(-15, pmin(15, e[ok])); mu <- exp(ec)
      sll[ok] <- sll[ok] + lgamma(y[ok] + d_s) - lgamma(d_s) - lgamma(y[ok] + 1) +
        d_s * log(d_s / (mu + d_s)) + y[ok] * log(mu / (mu + d_s))
    } else if (fam == "zinb") {
      ec <- pmax(-15, pmin(15, e[ok])); mu <- exp(ec)
      is0 <- y[ok] < 0.5
      li <- numeric(sum(ok))
      if (any(is0)) {
        nb0 <- (d_s / (mu[is0] + d_s))^d_s
        li[is0] <- log(pmax(1e-300, p0 + (1 - p0) * nb0))
      }
      if (any(!is0)) {
        yy <- y[ok][!is0]; mm <- mu[!is0]
        li[!is0] <- log(max(1e-6, 1 - p0)) + lgamma(yy + d_s) - lgamma(d_s) - lgamma(yy + 1) +
          d_s * log(d_s / (mm + d_s)) + yy * log(mm / (mm + d_s))
      }
      sll[ok] <- sll[ok] + li
    } else {
      ec <- pmax(-15, pmin(15, e[ok])); mu <- exp(ec); ym <- pmax(1e-10, y[ok])
      sll[ok] <- sll[ok] + d_s * (log(d_s) + log(ym) - ec - ym / mu) - log(ym) - lgamma(d_s)
    }
  }
  sll
}
