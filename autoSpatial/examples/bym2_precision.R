# Build a 6x6 lattice of contiguous health districts plus a disconnected island
coords <- as.matrix(expand.grid(x = 1:6, y = 1:6))
n_main <- nrow(coords)
W <- matrix(0, n_main + 1L, n_main + 1L)
for (i in seq_len(n_main)) {
  d1 <- abs(coords[, 1] - coords[i, 1]) + abs(coords[, 2] - coords[i, 2])
  W[i, which(d1 == 1)] <- 1
}

# Exact Riebler-scaled BYM2 eigen-basis handles disconnected components cleanly
bm <- bym2_precision(W)
cat("Connected components:", bm$n_components,
    "| Non-null modes:", ncol(bm$B),
    "| Riebler scale:", round(bm$scale, 4), "\n")

# Verify geometric-mean unit marginal variance on the connected mainland
marg_var <- as.numeric((bm$B^2) %*% (1 / bm$pen_d))
gmean_var <- exp(mean(log(marg_var[marg_var > 1e-10])))
cat("Geometric-mean marginal variance of Q_*^+:", round(gmean_var, 6), "\n")

# Sample a Riebler-scaled BYM2 log-relative-risk field (sigma = 0.8, phi = 0.75)
set.seed(15L)
u_struct <- as.numeric(bm$B %*% (rnorm(ncol(bm$B)) / sqrt(bm$pen_d)))
v_iid <- rnorm(nrow(W))
f_bym2 <- 0.8 * (sqrt(0.75) * u_struct + sqrt(0.25) * v_iid)
summary(f_bym2)
