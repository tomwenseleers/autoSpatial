# Spatial ecology kriging / interpolation of species abundance counts using a
# Matern-3/2 continuous spatial GLMM
set.seed(51L)
sim <- sim_spatial(
  N = 180L, S = 1L, family = "nb", spatial_type = "continuous",
  beta_true = 0.65, confound = 0.45, sigma_spatial = 0.85, disp = 3.0, seed = 51L
)
colnames(sim$X) <- "moisture"

# Hold out 40 survey stations to assess out-of-sample kriging accuracy
test_idx <- seq(1L, 180L, length.out = 40L)
test_idx <- unique(round(test_idx))
train_idx <- setdiff(seq_len(180L), test_idx)

fit <- spatial_glmm(
  Y = sim$Y[train_idx], X = sim$X[train_idx, , drop = FALSE],
  coords = sim$coords[train_idx, ], family = "nb",
  spatial_type = "matern", n_knots = 5L, ncores = 1L
)

# Krige expected counts and log-link predictors at held-out stations
pred_mu  <- predict_spatial(fit, new_X = sim$X[test_idx, , drop = FALSE],
                            new_coords = sim$coords[test_idx, ], type = "response")
pred_eta <- predict_spatial(fit, new_X = sim$X[test_idx, , drop = FALSE],
                            new_coords = sim$coords[test_idx, ], type = "link")
cat(sprintf("Held-out log-count correlation: %.3f\n",
            cor(log1p(sim$Y[test_idx]), pred_eta)))

# Interpolate over a regular 8x8 map grid at average moisture (x = 0)
grid_xy <- as.matrix(expand.grid(x = seq(0.1, 0.9, length.out = 8L),
                                 y = seq(0.1, 0.9, length.out = 8L)))
grid_mu <- predict_spatial(fit, new_X = matrix(0, nrow(grid_xy), 1L),
                           new_coords = grid_xy, type = "response")
summary(grid_mu)
