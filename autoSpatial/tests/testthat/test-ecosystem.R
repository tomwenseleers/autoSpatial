test_that("autoSpatial formula interface, vcov, simulate, emmeans, and marginaleffects work", {
  set.seed(12)
  n <- 90L
  coords <- cbind(runif(n), runif(n))
  f_sp <- sin(2 * pi * coords[, 1]) * cos(2 * pi * coords[, 2])
  df <- data.frame(
    trt = factor(rep(c("ctrl", "treat"), length.out = n)),
    x1 = rnorm(n)
  )
  df$y <- rpois(n, exp(0.8 + 0.6 * (df$trt == "treat") + 0.5 * df$x1 + 0.4 * f_sp))
  fit <- spatial_glmm(y ~ trt + x1, data = df, coords = coords, family = "poisson",
                      n_knots = 4L, ncores = 1L)

  expect_equal(length(coef(fit)), 3L)
  expect_equal(dim(vcov(fit)), c(3L, 3L))
  expect_equal(dim(simulate(fit, nsim = 5L, seed = 1L)), c(n, 5L))

  if (requireNamespace("emmeans", quietly = TRUE)) {
    em <- as.data.frame(emmeans::emmeans(fit, ~ trt, type = "response"))
    expect_equal(nrow(em), 2L)
    expect_true(all(is.finite(em$SE)))
  }
  if (requireNamespace("marginaleffects", quietly = TRUE)) {
    sl <- as.data.frame(marginaleffects::avg_slopes(fit, variables = "x1"))
    expect_true(is.finite(sl$estimate) && is.finite(sl$std.error))
  }
})
