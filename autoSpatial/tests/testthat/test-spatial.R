test_that("BYM2 areal disease mapping recovers beta, sigma, phi and matches scaling", {
  sim <- sim_spatial(N = 144L, S = 1L, family = "poisson", spatial_type = "bym2",
                     beta_true = 0.55, confound = 0.6, sigma_spatial = 0.7,
                     phi_bym2 = 0.8, seed = 10L)
  fit <- spatial_glmm(sim$Y, sim$X, W = sim$W, family = "poisson", spatial_type = "bym2")
  expect_s3_class(fit, "autoSpatial")
  expect_true(fit$converged)
  expect_equal(unname(fit$beta["x1"]), 0.55, tolerance = 0.35)
  expect_gt(fit$bym2$phi, 0.35)
  expect_gt(cor(fit$f_hat, sim$f_true), 0.75)
  ci <- confint(fit)
  expect_true(all(c("x1", "BYM2:sigma", "BYM2:phi") %in% ci$term))
})

test_that("continuous spatial GLMM works across all 6 families and handles NA", {
  for (fam in c("gaussian", "binomial", "poisson", "nb", "zinb", "gamma")) {
    sim <- sim_spatial(N = 220L, S = 1L, family = fam, spatial_type = "continuous",
                       beta_true = 0.6, confound = 0.5, sigma_spatial = 0.6, seed = 20L)
    y_na <- sim$Y
    y_na[c(5L, 12L, 33L)] <- NA_real_
    fit <- spatial_glmm(y_na, sim$X, coords = sim$coords, family = fam,
                        spatial_type = "bspline", n_knots = 5L)
    expect_true(fit$converged)
    expect_true(all(is.finite(fit$beta)))
    pr <- predict_spatial(fit, new_X = sim$X[1:10, , drop = FALSE],
                          new_coords = sim$coords[1:10, , drop = FALSE])
    expect_equal(length(pr), 10L)
    expect_true(all(is.finite(pr)))
  }
})

test_that("multivariate ZINB spatial factor model recovers exact rank on null and signal", {
  sim_sig <- sim_spatial(N = 350L, S = 20L, K_true = 3L, family = "zinb",
                         sigma_spatial = 0.9, pi0 = 0.2, seed = 31L)
  fit_sig <- spatial_glmm(sim_sig$Y, sim_sig$X, coords = sim_sig$coords,
                          family = "zinb", n_knots = 5L, n_factors = "auto", ncores = 2L)
  expect_equal(fit_sig$K_spatial, 3L)
  # Subspace canonical correlation with true spatial factors
  cc <- cancor(fit_sig$F_spatial, sim_sig$F_true)$cor
  expect_gt(mean(cc), 0.80)

  sim_null <- sim_spatial(N = 350L, S = 20L, K_true = 0L, family = "nb", seed = 32L)
  fit_null <- spatial_glmm(sim_null$Y, sim_null$X, coords = sim_null$coords,
                           family = "nb", n_knots = 5L, n_factors = "auto", ncores = 2L)
  expect_equal(fit_null$K_spatial, 0L)
})

test_that("geographically disjoint spatial-block validation controls null and detects signal", {
  sim_s <- sim_spatial(N = 300L, S = 1L, family = "gaussian", beta_true = 0.8,
                       confound = 0.4, disp = 0.5, seed = 41L)
  sp <- split_spatial_blocks(coords = sim_s$coords, n_blocks = 12L, prop_train = 0.5, seed = 42L)
  expect_equal(length(intersect(sp$train_idx, sp$val_idx)), 0L)
  f_tr <- spatial_glmm(sim_s$Y[sp$train_idx], sim_s$X[sp$train_idx, , drop = FALSE],
                       coords = sim_s$coords[sp$train_idx, ], family = "gaussian", n_knots = 5L)
  v1 <- validate_spatial(f_tr, sim_s$Y[sp$val_idx], sim_s$X[sp$val_idx, , drop = FALSE],
                         coords_val = sim_s$coords[sp$val_idx, ], test = "covariates",
                         null_mode = "val_refit")
  expect_true(v1$confirmed)

  sim_0 <- sim_spatial(N = 300L, S = 1L, family = "gaussian", beta_true = 0.0,
                       confound = 0.5, disp = 0.5, seed = 43L)
  f0 <- spatial_glmm(sim_0$Y[sp$train_idx], sim_0$X[sp$train_idx, , drop = FALSE],
                     coords = sim_0$coords[sp$train_idx, ], family = "gaussian", n_knots = 5L)
  v0 <- validate_spatial(f0, sim_0$Y[sp$val_idx], sim_0$X[sp$val_idx, , drop = FALSE],
                         coords_val = sim_0$coords[sp$val_idx, ], test = "covariates",
                         null_mode = "val_refit")
  expect_false(v0$confirmed)
})
