# 1. Geographically disjoint block split for continuous ecological survey sites
sim_c <- sim_spatial(N = 180L, S = 1L, family = "gaussian",
                     spatial_type = "continuous", seed = 71L)
sp_c <- split_spatial_blocks(coords = sim_c$coords, n_blocks = 10L,
                             prop_train = 0.6, seed = 71L)
cat("Continuous split -> train:", length(sp_c$train_idx),
    "| val:", length(sp_c$val_idx),
    "| overlap:", length(intersect(sp_c$train_idx, sp_c$val_idx)), "\n")
cat("Disjoint block IDs -> train:", paste(sp_c$train_blocks, collapse = ","),
    "| val:", paste(sp_c$val_blocks, collapse = ","), "\n")

# 2. Spectral graph block split for an areal BYM2 adjacency matrix W
sim_a <- sim_spatial(N = 100L, S = 1L, family = "poisson",
                     spatial_type = "bym2", seed = 72L)
sp_a <- split_spatial_blocks(W = sim_a$W, n_blocks = 8L,
                             prop_train = 0.5, seed = 72L)
table(block = sp_a$block_id,
      split = ifelse(seq_len(nrow(sim_a$W)) %in% sp_a$train_idx, "train", "val"))
