# =============================================================================
# ecosystem.R — Standard stats S3 Methods + emmeans, marginaleffects, DHARMa,
#               and broom Interoperability for autoSpatial
# =============================================================================

#' @importFrom stats coef confint fitted formula logLik model.frame nobs
#'   predict simulate terms vcov
NULL

.onLoad <- function(libname, pkgname) {
  options(marginaleffects_model_classes = unique(c(
    getOption("marginaleffects_model_classes"), "autoSpatial"
  )))
}

.spatial_family_obj <- function(fam) {
  switch(tolower(as.character(fam)),
    gaussian = stats::gaussian(),
    binomial = stats::binomial(),
    poisson = stats::poisson(),
    nb = stats::poisson("log"),
    zinb = stats::poisson("log"),
    gamma = stats::Gamma("log"),
    stats::gaussian()
  )
}

#' Standard Extractor & Prediction Methods for autoSpatial
#'
#' @param object,x,formula A fitted \code{"autoSpatial"} object.
#' @param response Integer index or name of response column (for multivariate fits).
#' @param type For \code{vcov()}: \code{"sandwich"} (default, spatial-block Huber--White)
#'   or \code{"observed"} (Schur-complement Fisher). For \code{predict()}:
#'   \code{"response"} or \code{"link"}.
#' @param newdata Optional new data frame or covariate matrix.
#' @param offset Optional numeric offset on the link scale for \code{predict()}.
#' @param nsim Number of simulated response vectors for \code{simulate()}.
#' @param seed Optional RNG seed for \code{simulate()}.
#' @param ... Further arguments.
#' @name autoSpatial_extractors
#' @example examples/autoSpatial_extractors.R
#' @export
coef.autoSpatial <- function(object, response = 1L, ...) {
  if (identical(object$mode, "univariate")) return(object$beta)
  idx <- if (is.character(response)) match(response[1L], colnames(object$B_coef)) else as.integer(response[1L])
  stats::setNames(as.numeric(object$B_coef[, idx]), rownames(object$B_coef))
}

#' @rdname autoSpatial_extractors
#' @export
vcov.autoSpatial <- function(object, type = c("sandwich", "observed"), response = 1L, ...) {
  type <- match.arg(type)
  if (identical(object$mode, "univariate")) {
    V <- if (type == "sandwich") object$V_sand else object$V_obs
    return(as.matrix(V))
  }
  idx <- if (is.character(response)) match(response[1L], colnames(object$B_coef)) else as.integer(response[1L])
  se_v <- if (type == "sandwich") object$SE_sand[, idx] else object$SE_obs[, idx]
  nm <- rownames(object$B_coef)
  if (!is.null(object$X_design)) {
    C_x <- stats::cov2cor(solve(crossprod(object$X_design) + diag(1e-8, ncol(object$X_design))))
    V <- outer(se_v, se_v) * C_x
  } else {
    V <- diag(se_v^2, length(se_v))
  }
  dimnames(V) <- list(nm, nm)
  V
}

#' @rdname autoSpatial_extractors
#' @export
fitted.autoSpatial <- function(object, ...) {
  if (identical(object$mode, "univariate")) return(as.numeric(object$fitted))
  eta <- object$X_design %*% object$B_coef + if (!is.null(object$F_spatial) && ncol(object$F_spatial) > 0L) tcrossprod(object$F_spatial, object$Lambda) else 0
  .inv_link_spatial(eta, object$family)
}

#' @rdname autoSpatial_extractors
#' @export
predict.autoSpatial <- function(object, newdata = NULL, response = 1L,
                                type = c("response", "link"), offset = NULL, ...) {
  type <- match.arg(type)
  b <- coef.autoSpatial(object, response = response)
  if (is.null(newdata)) {
    eta <- if (identical(object$mode, "univariate")) as.numeric(object$eta)
           else as.numeric(object$X_design %*% b)
  } else {
    off_mf <- NULL
    if (!is.null(object$terms) && is.data.frame(newdata)) {
      mf <- stats::model.frame(object$terms, data = newdata, na.action = stats::na.pass, xlev = object$xlevels)
      off_mf <- stats::model.offset(mf)
      Xm <- stats::model.matrix(object$terms, mf, contrasts.arg = object$contrasts)
    } else {
      Xm <- as.matrix(newdata)
      if (ncol(Xm) == length(b) - 1L && identical(names(b)[1L], "(Intercept)")) Xm <- cbind(`(Intercept)` = 1.0, Xm)
    }
    eff_off <- if (!is.null(offset)) offset else if (!is.null(off_mf)) off_mf else rep(0.0, nrow(Xm))
    eta <- as.numeric(eff_off + Xm %*% b)
  }
  if (type == "link") return(eta)
  .inv_link_spatial(eta, object$family)
}

#' @rdname autoSpatial_extractors
#' @export
nobs.autoSpatial <- function(object, ...) as.integer(object$meta$N)

#' @rdname autoSpatial_extractors
#' @export
logLik.autoSpatial <- function(object, ...) {
  df_v <- object$meta$P * object$meta$S + (if (identical(object$mode, "univariate")) object$edf_spatial else object$K_spatial * object$meta$S)
  structure(as.numeric(object$loglik), nobs = as.integer(object$meta$N),
            df = as.numeric(df_v), class = "logLik")
}

#' @rdname autoSpatial_extractors
#' @export
formula.autoSpatial <- function(x, ...) {
  if (!is.null(x$formula)) return(x$formula)
  covs <- setdiff(x$meta$x_names, "(Intercept)")
  rhs <- if (length(covs)) paste(covs, collapse = " + ") else "1"
  stats::as.formula(paste(x$meta$y_names[1L], "~", rhs))
}

#' @rdname autoSpatial_extractors
#' @export
terms.autoSpatial <- function(x, ...) {
  if (!is.null(x$terms_full)) return(x$terms_full)
  stats::terms(formula.autoSpatial(x))
}

#' @rdname autoSpatial_extractors
#' @export
model.frame.autoSpatial <- function(formula, ...) {
  if (!is.null(formula$model)) return(formula$model)
  if (!is.null(formula$X_design)) {
    covs <- setdiff(colnames(formula$X_design), "(Intercept)")
    return(as.data.frame(formula$X_design[, covs, drop = FALSE]))
  }
  stop("Model frame not stored.", call. = FALSE)
}

#' @rdname autoSpatial_extractors
#' @export
simulate.autoSpatial <- function(object, nsim = 1, seed = NULL, ...) {
  if (!is.null(seed)) set.seed(seed)
  mu <- as.numeric(fitted.autoSpatial(object))
  n <- length(mu); fam <- object$family
  disp <- as.numeric(object$disp[1L]); pi0 <- as.numeric(object$pi0[1L])
  draw_one <- function() {
    if (fam == "gaussian") stats::rnorm(n, mu, sqrt(max(1e-8, disp)))
    else if (fam == "binomial") stats::rbinom(n, 1L, pmin(1 - 1e-12, pmax(1e-12, mu)))
    else if (fam == "poisson") stats::rpois(n, pmax(1e-12, mu))
    else if (fam == "nb") stats::rnbinom(n, mu = pmax(1e-12, mu), size = max(1e-4, disp))
    else if (fam == "zinb") ifelse(stats::rbinom(n, 1L, pi0) == 1L, 0, stats::rnbinom(n, mu = pmax(1e-12, mu), size = max(1e-4, disp)))
    else if (fam == "gamma") stats::rgamma(n, shape = max(1e-4, disp), scale = pmax(1e-12, mu) / max(1e-4, disp))
    else stats::rnorm(n, mu, 1)
  }
  out <- as.data.frame(replicate(as.integer(nsim), draw_one(), simplify = FALSE))
  names(out) <- paste0("sim_", seq_len(as.integer(nsim)))
  out
}

#' @rawNamespace S3method(emmeans::recover_data, autoSpatial)
recover_data.autoSpatial <- function(object, ...) {
  if (is.null(object$terms)) {
    stop("emmeans requires a formula-fitted spatial_glmm() model: spatial_glmm(y ~ x + trt, data = df, ...).", call. = FALSE)
  }
  fcall <- object$call
  fcall$formula <- object$formula
  trms <- stats::delete.response(terms.autoSpatial(object))
  emmeans::recover_data(fcall, trms, object$na.action, frame = object$model, ...)
}

#' @rawNamespace S3method(emmeans::emm_basis, autoSpatial)
emm_basis.autoSpatial <- function(object, trms, xlev, grid,
                                  response = 1L, vcov. = NULL, ...) {
  mf <- stats::model.frame(trms, grid, na.action = stats::na.pass, xlev = xlev)
  X <- stats::model.matrix(trms, mf, contrasts.arg = object$contrasts)
  bhat <- coef.autoSpatial(object, response = response)
  V <- if (is.null(vcov.)) vcov.autoSpatial(object, type = "sandwich", response = response)
       else if (is.function(vcov.)) vcov.(object) else as.matrix(vcov.)
  nbasis <- matrix(NA_real_, 1L, 1L)
  misc <- emmeans::.std.link.labels(.spatial_family_obj(object$family), list())
  list(X = X, bhat = bhat, nbasis = nbasis, V = V,
       dffun = function(k, dfargs) Inf, dfargs = list(), misc = misc)
}

#' @rawNamespace S3method(marginaleffects::get_coef, autoSpatial)
get_coef.autoSpatial <- function(model, response = 1L, ...) coef.autoSpatial(model, response = response)

#' @rawNamespace S3method(marginaleffects::set_coef, autoSpatial)
set_coef.autoSpatial <- function(model, coefs, response = 1L, ...) {
  out <- model
  if (identical(out$mode, "univariate")) {
    cm <- intersect(names(out$beta), names(coefs))
    out$beta[cm] <- coefs[cm]
  } else {
    idx <- if (is.character(response)) match(response[1L], colnames(out$B_coef)) else as.integer(response[1L])
    cm <- intersect(rownames(out$B_coef), names(coefs))
    out$B_coef[cm, idx] <- coefs[cm]
  }
  out
}

#' @rawNamespace S3method(marginaleffects::get_vcov, autoSpatial)
get_vcov.autoSpatial <- function(model, vcov = NULL, response = 1L, ...) {
  if (is.character(vcov) && vcov %in% c("sandwich", "observed")) {
    return(vcov.autoSpatial(model, type = vcov, response = response))
  }
  if (is.matrix(vcov)) return(vcov)
  vcov.autoSpatial(model, type = "sandwich", response = response)
}

#' @rawNamespace S3method(marginaleffects::get_predict, autoSpatial)
get_predict.autoSpatial <- function(model, newdata, type = "response", response = 1L, ...) {
  if (is.null(type) || identical(type, "invlink(link)")) type <- "response"
  pv <- predict.autoSpatial(model, newdata = newdata, response = response, type = type)
  data.frame(rowid = seq_len(nrow(newdata)), estimate = as.numeric(pv), stringsAsFactors = FALSE)
}

#' @rawNamespace S3method(insight::get_data, autoSpatial)
get_data.autoSpatial <- function(x, ...) {
  if (!is.null(x$model)) return(x$model)
  NULL
}

.spatial_effects_sources <- function(mod, response = 1L, vcov_type = "sandwich") {
  fam_eff <- switch(tolower(as.character(mod$family)),
    gaussian = stats::gaussian(),
    binomial = stats::binomial(),
    poisson = stats::poisson(),
    nb = stats::quasipoisson("log"),
    zinb = stats::quasipoisson("log"),
    gamma = stats::Gamma("log"),
    stats::gaussian()
  )
  f_fix <- formula.autoSpatial(mod)
  df_eff <- model.frame.autoSpatial(mod)
  df_eff$.spatial_eff_y <- if (fam_eff$family == "binomial") rep(c(0, 1), length.out = nrow(df_eff)) else if (fam_eff$family == "quasibinomial") rep(0.5, nrow(df_eff)) else rep(1.0, nrow(df_eff))
  f_eff <- stats::update(f_fix, .spatial_eff_y ~ .)
  cl <- call("glm", formula = f_eff, data = df_eff, family = fam_eff)
  if (!is.null(mod$contrasts)) cl$contrasts <- mod$contrasts
  list(
    formula = f_eff,
    call = cl,
    family = fam_eff,
    coefficients = coef.autoSpatial(mod, response = response),
    vcov = as.matrix(vcov.autoSpatial(mod, type = vcov_type, response = response))
  )
}

#' @rawNamespace S3method(effects::effSources, autoSpatial)
effSources.autoSpatial <- function(mod) {
  .spatial_effects_sources(mod)
}

#' @rawNamespace S3method(effects::Effect, autoSpatial)
Effect.autoSpatial <- function(focal.predictors, mod, response = 1L, vcov_type = "sandwich", ...) {
  src <- .spatial_effects_sources(mod, response = response, vcov_type = vcov_type)
  effects::Effect.default(focal.predictors, mod, ..., sources = src)
}

#' @rawNamespace S3method(generics::tidy, autoSpatial)
tidy.autoSpatial <- function(x, conf.int = FALSE, conf.level = 0.95, se_type = "sandwich", ...) {
  ci <- confint.autoSpatial(x, level = conf.level, se_type = se_type)
  out <- data.frame(term = ci$term, estimate = ci$estimate, std.error = ci$se,
                    statistic = ci$z, p.value = ci$p_value, stringsAsFactors = FALSE)
  if ("response" %in% names(ci)) out <- cbind(response = ci$response, out)
  if (isTRUE(conf.int)) { out$conf.low <- ci$lower; out$conf.high <- ci$upper }
  out
}

#' @rawNamespace S3method(generics::glance, autoSpatial)
glance.autoSpatial <- function(x, ...) {
  ll <- logLik.autoSpatial(x)
  data.frame(nobs = x$meta$N, mode = x$mode, spatial_type = x$spatial_type,
             logLik = as.numeric(ll), converged = x$converged, stringsAsFactors = FALSE)
}
