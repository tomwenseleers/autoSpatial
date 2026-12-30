suppressPackageStartupMessages({
  library(autoSpatial)
  library(spdep)
  library(mgcv)
  library(ggplot2)
  library(patchwork)
})

out_dir <- "C:/Users/bherr/Documents/Github/autoSpatial/benchmarks"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("=== autoSpatial Benchmark 2: Real NC SIDS & Columbus BYM2 + 10k-Spot Visium ZINB ===\n")

# ---------------------------------------------------------------------------
# PART 1: Real North Carolina SIDS Areal Disease Mapping (100 counties)
# ---------------------------------------------------------------------------
data("nc.sids", package = "spData")
gal_path <- system.file("weights/ncCR85.gal", package = "spData")
if (!nzchar(gal_path)) gal_path <- system.file("etc/weights/ncCR85.gal", package = "spdep")
if (nzchar(gal_path)) {
  nc_nb <- spdep::read.gal(gal_path, override.id = TRUE)
} else {
  nc_nb <- spdep::knn2nb(spdep::knearneigh(cbind(nc.sids$lon, nc.sids$lat), k = 5L))
  nc_nb <- spdep::make.sym.nb(nc_nb)
}
W_nc <- spdep::nb2mat(nc_nb, style = "B", zero.policy = TRUE)

Y_sids <- nc.sids$SID74
rate_glob <- sum(Y_sids) / sum(nc.sids$BIR74)
E_sids <- nc.sids$BIR74 * rate_glob # Expected counts under constant risk
X_sids <- cbind(nwbir_prop = nc.sids$NWBIR74 / pmax(1, nc.sids$BIR74))
coords_nc <- cbind(lon = nc.sids$lon, lat = nc.sids$lat)

t0 <- proc.time()[["elapsed"]]
fit_nc <- spatial_glmm(
  Y = Y_sids, X = X_sids, W = W_nc, offset = log(E_sids),
  family = "poisson", spatial_type = "bym2", n_blocks = 10L
)
t_nc <- proc.time()[["elapsed"]] - t0
print(fit_nc)
ci_nc_obs <- confint(fit_nc, se_type = "observed")
ci_nc_sand <- confint(fit_nc, se_type = "sandwich")
print(ci_nc_obs, row.names = FALSE, digits = 4)

# Compare against mgcv::gam MRF smooth (standard frequentist areal benchmark) & naive Poisson GLM
nb_list <- lapply(seq_len(nrow(W_nc)), function(i) which(W_nc[i, ] > 0))
names(nb_list) <- as.character(seq_len(nrow(W_nc)))
# Keep only connected counties for mgcv MRF comparison (mgcv requires non-empty neighbours)
df_nc_mgcv <- data.frame(
  Y = Y_sids, logE = log(E_sids), nwbir_prop = X_sids[, 1],
  region = factor(seq_len(nrow(W_nc))), lon = coords_nc[, 1], lat = coords_nc[, 2]
)
t_mg <- proc.time()[["elapsed"]]
fit_nc_gam <- mgcv::gam(Y ~ nwbir_prop + s(lon, lat, k = 30) + offset(logE),
                        family = poisson(), method = "REML", data = df_nc_mgcv)
t_mg <- proc.time()[["elapsed"]] - t_mg
fit_nc_glm <- glm(Y ~ nwbir_prop + offset(logE), family = poisson(), data = df_nc_mgcv)

cat(sprintf("NC SIDS nwbir_prop slope:\n"))
cat(sprintf("  autoSpatial BYM2: %.4f (obs SE=%.4f, sand SE=%.4f) | sigma=%.3f, phi=%.3f | %.3f s\n",
            fit_nc$beta["nwbir_prop"], ci_nc_obs$se[2], ci_nc_sand$se[2],
            fit_nc$bym2$sigma, fit_nc$bym2$phi, t_nc))
cat(sprintf("  mgcv REML TPS:    %.4f (SE=%.4f) | %.3f s\n",
            coef(fit_nc_gam)["nwbir_prop"], summary(fit_nc_gam)$se["nwbir_prop"], t_mg))
cat(sprintf("  Naive Poisson:    %.4f (SE=%.4f)\n",
            coef(fit_nc_glm)["nwbir_prop"], summary(fit_nc_glm)$coefficients[2, 2]))

# Disjoint geographic-block validation of spatial variation on NC SIDS (continuous basis)
sp_nc <- split_spatial_blocks(coords = coords_nc, n_blocks = 10L, prop_train = 0.5, seed = 42L)
f_nc_tr <- spatial_glmm(Y_sids[sp_nc$train_idx], X_sids[sp_nc$train_idx, , drop = FALSE],
                        coords = coords_nc[sp_nc$train_idx, ], offset = log(E_sids[sp_nc$train_idx]),
                        family = "poisson", spatial_type = "bspline", n_knots = 5L)
val_nc_cov <- validate_spatial(f_nc_tr, Y_sids[sp_nc$val_idx], X_sids[sp_nc$val_idx, , drop = FALSE],
                               coords_val = coords_nc[sp_nc$val_idx, ],
                               offset_val = log(E_sids[sp_nc$val_idx]),
                               block_val = sp_nc$block_id[sp_nc$val_idx],
                               Y_train = Y_sids[sp_nc$train_idx],
                               X_train = X_sids[sp_nc$train_idx, , drop = FALSE],
                               coords_train = coords_nc[sp_nc$train_idx, ],
                               offset_train = log(E_sids[sp_nc$train_idx]),
                               test = "covariates", null_mode = "val_refit")
cat(sprintf("NC SIDS Disjoint-Block Validation (nwbir_prop): UI log(e)=%.2f (confirmed=%s)\n",
            val_nc_cov$log_e, val_nc_cov$confirmed))

# ---------------------------------------------------------------------------
# PART 2: Real Columbus Crime Areal Mapping (49 neighbourhoods, Gaussian BYM2)
# ---------------------------------------------------------------------------
data("columbus", package = "spData")
W_col <- spdep::nb2mat(col.gal.nb, style = "B", zero.policy = TRUE)
X_col <- cbind(INC = columbus$INC, HOVAL = columbus$HOVAL)
fit_col <- spatial_glmm(columbus$CRIME, X_col, W = W_col, family = "gaussian", spatial_type = "bym2")
fit_col_lm <- lm(CRIME ~ INC + HOVAL, data = columbus)
cat(sprintf("Columbus Crime BYM2 (%.3f s): INC=%.3f (SE=%.3f), HOVAL=%.3f (SE=%.3f) | sigma=%.2f, phi=%.2f | OLS INC=%.3f\n",
            fit_col$elapsed, fit_col$beta["INC"], sqrt(fit_col$V_obs["INC", "INC"]),
            fit_col$beta["HOVAL"], sqrt(fit_col$V_obs["HOVAL", "HOVAL"]),
            fit_col$bym2$sigma, fit_col$bym2$phi, coef(fit_col_lm)["INC"]))

# ---------------------------------------------------------------------------
# PART 3: 10,000-Spot x 100-Gene Visium-Scale ZINB Spatial Transcriptomics
# ---------------------------------------------------------------------------
cat("\n--- Part 3: 10,000-Spot x 100-Gene Visium-Scale ZINB Spatial Transcriptomics ---\n")
sim_v <- sim_spatial(
  N = 10000L, S = 100L, K_true = 4L, family = "zinb",
  spatial_type = "continuous", confound = 0.60,
  sigma_spatial = 0.90, disp = 2.0, pi0 = 0.25, seed = 2026L
)
cat(sprintf("Visium-scale cohort: 10,000 spots x 100 ZINB genes (1,000,000 entries, zero frac = %.1f%%)\n",
            100 * mean(sim_v$Y == 0)))

threads_vec <- c(1L, 4L, 8L)
v_rows <- list()
fit_v_last <- NULL
for (nt in threads_vec) {
  t1 <- proc.time()[["elapsed"]]
  fv <- spatial_glmm(
    Y = sim_v$Y, X = sim_v$X, coords = sim_v$coords,
    family = "zinb", spatial_type = "bspline", n_knots = 6L,
    n_factors = "auto", max_factors = 10L, max_outer = 15L, ncores = nt
  )
  el <- proc.time()[["elapsed"]] - t1
  cc <- if (fv$K_spatial > 0L) mean(cancor(fv$F_spatial, sim_v$F_true)$cor) else 0.0
  # Empirical 95% coverage of gene-level spatially confounded DE effects beta_1s
  b1_true <- sim_v$beta_true["x1", ]
  b1_hat <- fv$B_coef["x1", ]
  se_obs <- fv$SE_obs["x1", ]
  se_snd <- fv$SE_sand["x1", ]
  cov_obs <- mean(abs(b1_hat - b1_true) <= 1.96 * se_obs)
  cov_snd <- mean(abs(b1_hat - b1_true) <= 1.96 * se_snd)
  cat(sprintf("  %d threads: %.2f s | K_sel=%d (true 4) | Mean CC=%.4f | Gene DE cov=%.1f%% (obs) / %.1f%% (sand) | RMSE=%.3f\n",
              nt, el, fv$K_spatial, cc, 100 * cov_obs, 100 * cov_snd,
              sqrt(mean((b1_hat - b1_true)^2))))
  v_rows[[length(v_rows) + 1L]] <- data.frame(
    Threads = nt, Elapsed_s = el, K_sel = fv$K_spatial, Mean_CC = cc,
    DE_RMSE = sqrt(mean((b1_hat - b1_true)^2)),
    DE_Cov_Obs = 100 * cov_obs, DE_Cov_Sand = 100 * cov_snd
  )
  fit_v_last <- fv
}
df_vscale <- do.call(rbind, v_rows)
df_vscale$Speedup <- df_vscale$Elapsed_s[1] / df_vscale$Elapsed_s
write.csv(df_vscale, file.path(out_dir, "visium10k_scaling.csv"), row.names = FALSE)

# Compare naive non-spatial ZINB gene-level DE on the same 10k-spot Visium dataset
fv0 <- spatial_glmm(sim_v$Y, sim_v$X, family = "zinb", spatial_type = "none", ncores = 8L)
b1_true <- sim_v$beta_true["x1", ]
naive_de_rmse <- sqrt(mean((fv0$B_coef["x1", ] - b1_true)^2))
naive_de_cov <- 100 * mean(abs(fv0$B_coef["x1", ] - b1_true) <= 1.96 * fv0$SE_obs["x1", ])
cat(sprintf("Naive non-spatial ZINB on 10k Visium: DE RMSE=%.3f (vs %.3f autoSpatial), DE 95%% cov=%.1f%% (vs %.1f%%)\n",
            naive_de_rmse, df_vscale$DE_RMSE[3], naive_de_cov, df_vscale$DE_Cov_Sand[3]))

saveRDS(list(
  fit_nc = fit_nc, ci_nc_obs = ci_nc_obs, ci_nc_sand = ci_nc_sand,
  fit_nc_gam = fit_nc_gam, fit_nc_glm = fit_nc_glm, val_nc_cov = val_nc_cov,
  fit_col = fit_col, df_vscale = df_vscale,
  naive_de_rmse = naive_de_rmse, naive_de_cov = naive_de_cov,
  visium_F = fit_v_last$F_spatial[seq_len(2500), , drop = FALSE],
  visium_coords = sim_v$coords[seq_len(2500), , drop = FALSE]
), file.path(out_dir, "disease_and_visium.rds"))

# Figure 2: Real NC SIDS BYM2 Disease Mapping (2 panels)
df_nc_map <- data.frame(
  lon = coords_nc[, 1], lat = coords_nc[, 2],
  Raw_SMR = Y_sids / E_sids,
  BYM2_RR = exp(fit_nc$f_hat),
  Fitted_RR = fit_nc$fitted / E_sids,
  Births = nc.sids$BIR74
)
m1 <- ggplot(df_nc_map, aes(x = lon, y = lat, colour = BYM2_RR, size = sqrt(Births))) +
  geom_point(alpha = 0.9) +
  scale_colour_gradient2(low = "#2166ac", mid = "#f7f7f7", high = "#b2182b", midpoint = 1.0) +
  labs(title = "A. North Carolina SIDS: BYM2 Spatial Relative Risk",
       subtitle = sprintf("100 counties | BYM2 sigma = %.2f, phi = %.2f | fit in %.2f s",
                          fit_nc$bym2$sigma, fit_nc$bym2$phi, t_nc),
       x = "Longitude", y = "Latitude", colour = "Spatial RR", size = expression(sqrt(Births))) +
  theme_minimal(base_size = 10) +
  theme(plot.title = element_text(face = "bold"))

m2 <- ggplot(df_nc_map, aes(x = Raw_SMR, y = Fitted_RR, size = Births)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(alpha = 0.75, colour = "#1f618d") +
  labs(title = "B. Empirical-Bayes BYM2 Shrinkage of Raw SMR",
       subtitle = "Small-population noisy SMRs shrink toward spatial neighborhood mean",
       x = "Observed Raw SMR (O_i / E_i)", y = "BYM2 Smoothed Relative Risk") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))

fig2 <- (m1 | m2) + plot_layout(widths = c(1.3, 1.0))
ggsave(file.path(out_dir, "fig2_nc_sids_bym2.png"), fig2, width = 12.0, height = 4.4, dpi = 300)
ggsave(file.path(out_dir, "fig2_nc_sids_bym2.pdf"), fig2, width = 12.0, height = 4.4)

# Figure 3: 10,000-Spot x 100-Gene Visium ZINB Scaling & Spatial Tissue Domains
v1 <- ggplot(df_vscale, aes(x = factor(Threads), y = Elapsed_s, fill = factor(Threads))) +
  geom_col(width = 0.55, alpha = 0.9) +
  geom_text(aes(label = sprintf("%.1f s\n(%.1fx)", Elapsed_s, Speedup)), vjust = -0.3, size = 3.3, fontface = "bold") +
  scale_fill_manual(values = c("#7f8c8d", "#2e86c1", "#1f618d")) +
  scale_y_continuous(limits = c(0, max(df_vscale$Elapsed_s) * 1.25)) +
  labs(title = "A. 10,000-Spot x 100-Gene ZINB Scaling",
       subtitle = sprintf("1M entries, auto K=%d%s (Subspace CC=%.3f)",
                          df_vscale$K_sel[3], if (fit_v_last$hit_cap) " [cap]" else "", df_vscale$Mean_CC[3]),
       x = "OpenMP Threads", y = "Wall Time (seconds)") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))

df_sf1 <- data.frame(x = sim_v$coords[1:3000, 1], y = sim_v$coords[1:3000, 2],
                     SF1 = fit_v_last$F_spatial[1:3000, 1])
v2 <- ggplot(df_sf1, aes(x = x, y = y, colour = SF1)) +
  geom_point(size = 0.9, alpha = 0.85) +
  scale_colour_gradient2(low = "#2166ac", mid = "#f7f7f7", high = "#b2182b") +
  labs(title = "B. Recovered Spatial Tissue Domain (SF1)",
       subtitle = "Smooth REML spatial factor across 10k Visium spots",
       x = "Spatial X", y = "Spatial Y", colour = "SF1") +
  theme_minimal(base_size = 10) +
  theme(plot.title = element_text(face = "bold"))

df_de <- data.frame(
  True = b1_true,
  autoSpatial = fit_v_last$B_coef["x1", ],
  Naive = fv0$B_coef["x1", ]
)
df_de_long <- rbind(
  data.frame(True = df_de$True, Est = df_de$autoSpatial, Method = sprintf("autoSpatial (RMSE=%.3f, Cov=%.0f%%)", df_vscale$DE_RMSE[3], df_vscale$DE_Cov_Sand[3])),
  data.frame(True = df_de$True, Est = df_de$Naive, Method = sprintf("Naive ZINB (RMSE=%.3f, Cov=%.0f%%)", naive_de_rmse, naive_de_cov))
)
v3 <- ggplot(df_de_long, aes(x = True, y = Est, colour = Method)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey40") +
  geom_point(alpha = 0.75, size = 1.8) +
  scale_colour_manual(values = c("#1f618d", "#c0392b")) +
  labs(title = "C. Confounded Spatial DE Gene Recovery",
       subtitle = "100 ZINB genes under spatial confounding",
       x = "True Gene DE Slope", y = "Estimated Gene DE Slope", colour = NULL) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold")) +
  guides(colour = guide_legend(nrow = 2))

fig3 <- (v1 | v2 | v3)
ggsave(file.path(out_dir, "fig3_visium10k_scaling.png"), fig3, width = 13.0, height = 4.5, dpi = 300)
ggsave(file.path(out_dir, "fig3_visium10k_scaling.pdf"), fig3, width = 13.0, height = 4.5)
cat("Saved fig2_nc_sids_bym2 and fig3_visium10k_scaling\n")
