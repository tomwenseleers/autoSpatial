# Geographically disjoint Universal Inference & block-clustered validation
# 1. True environmental covariate (beta = 0.8) with spatial confounding
sim_sig <- sim_spatial(
  N = 240L, S = 1L, family = "gaussian", spatial_type = "continuous",
  beta_true = 0.80, confound = 0.45, sigma_spatial = 0.70, disp = 0.50, seed = 41L
)
sp <- split_spatial_blocks(coords = sim_sig$coords, n_blocks = 10L,
                           prop_train = 0.5, seed = 42L)
fit_tr <- spatial_glmm(
  Y = sim_sig$Y[sp$train_idx], X = sim_sig$X[sp$train_idx, , drop = FALSE],
  coords = sim_sig$coords[sp$train_idx, ], family = "gaussian",
  n_knots = 5L, ncores = 1L
)

# Exact Universal Inference e-value (val_refit) & paired block test (train_refit)
v_ui <- validate_spatial(
  fit_tr, Y_val = sim_sig$Y[sp$val_idx],
  X_val = sim_sig$X[sp$val_idx, , drop = FALSE],
  coords_val = sim_sig$coords[sp$val_idx, ],
  test = "covariates", null_mode = "val_refit", ncores = 1L
)
v_blk <- validate_spatial(
  fit_tr, Y_val = sim_sig$Y[sp$val_idx],
  X_val = sim_sig$X[sp$val_idx, , drop = FALSE],
  coords_val = sim_sig$coords[sp$val_idx, ],
  block_val = sp$block_id[sp$val_idx],
  test = "covariates", null_mode = "train_refit", ncores = 1L
)
cat(sprintf("True beta = 0.8 -> UI log_e = %.2f (confirmed = %s) | block p = %.4g\n",
            v_ui$log_e, v_ui$confirmed, v_blk$p_value))

# 2. Spatially confounded null covariate (beta = 0.0 -> UI retains H0)
sim_null <- sim_spatial(
  N = 240L, S = 1L, family = "gaussian", spatial_type = "continuous",
  beta_true = 0.0, confound = 0.55, sigma_spatial = 0.70, disp = 0.50, seed = 43L
)
fit_null <- spatial_glmm(
  Y = sim_null$Y[sp$train_idx], X = sim_null$X[sp$train_idx, , drop = FALSE],
  coords = sim_null$coords[sp$train_idx, ], family = "gaussian",
  n_knots = 5L, ncores = 1L
)
v_null <- validate_spatial(
  fit_null, Y_val = sim_null$Y[sp$val_idx],
  X_val = sim_null$X[sp$val_idx, , drop = FALSE],
  coords_val = sim_null$coords[sp$val_idx, ],
  test = "covariates", null_mode = "val_refit", ncores = 1L
)
cat(sprintf("Null beta = 0.0 -> UI log_e = %.2f (confirmed = %s)\n",
            v_null$log_e, v_null$confirmed))
