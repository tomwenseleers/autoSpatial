# Environmental monitoring stations sampled across a 2-D watershed over 4 seasons
set.seed(24L)
N <- 160L
coords <- cbind(lon = runif(N, 0, 10), lat = runif(N, 0, 10))
season <- rep(1:4, length.out = N)

# 1. Centred, roughness-orthogonalised 2-D cubic B-spline basis
b_spline <- spatial_basis(coords, n_knots = 5L, type = "bspline")
cat("2-D B-spline columns:", ncol(b_spline$B),
    "| Max |colMean|:", format(max(abs(colMeans(b_spline$B))), digits = 2), "\n")

# 2. 3-D spatiotemporal B-spline basis combining space + seasonal smooths
b_st <- spatial_basis(coords, n_knots = 5L, time = season, n_time_knots = 3L,
                      type = "bspline")
cat("3-D Spatiotemporal columns:", ncol(b_st$B), "\n")

# 3. Radial Matern-3/2 thin-plate spatial basis and its diagonal penalty spectrum
b_mat <- spatial_basis(coords, n_knots = 5L, type = "matern")
cat("Matern-3/2 columns:", ncol(b_mat$B),
    "| Penalty range:", paste(round(range(b_mat$pen_d), 3), collapse = " .. "), "\n")
