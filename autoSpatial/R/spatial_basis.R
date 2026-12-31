#' Construct Riebler-Scaled BYM2 Areal Eigen-Basis from an Adjacency Matrix
#'
#' Computes the exact scaled Besag ICAR graph Laplacian
#' \eqn{Q_* = (\mathrm{diag}(W \mathbf{1}) - W) / s} following Riebler et al.
#' (2016), where \eqn{s} is the geometric mean of the marginal variances on the
#' non-null connected-component eigenspace so that the structured spatial effect
#' \eqn{\mathbf{u} \sim \mathcal{N}(\mathbf{0}, Q_*^+)} has unit geometric-mean
#' marginal variance. Returns the orthonormal non-null eigenvectors `B` and
#' scaled eigenvalues `pen_d` that diagonalise the exact BYM2 prior covariance
#' \eqn{\sigma^2 (\phi Q_*^+ + (1 - \phi) I_N)}.
#'
#' @param W Symmetric \eqn{N \times N} adjacency matrix (0/1 or nonnegative
#'   weights, e.g., from `spdep::nb2mat(..., style = "B")`).
#' @param tol Eigenvalue threshold for identifying connected-component null
#'   vectors (default `1e-8`).
#'
#' @return A list of class `"autoSpatial_basis"` with `B`, `pen_d`, `scale`,
#'   `n_components`, and `type = "bym2"`.
#' @example examples/bym2_precision.R
#' @export
bym2_precision <- function(W, tol = 1e-8) {
  W <- as.matrix(W)
  storage.mode(W) <- "double"
  N <- nrow(W)
  if (ncol(W) != N) stop("W must be a square symmetric adjacency matrix.")
  W <- 0.5 * (W + t(W))
  diag(W) <- 0.0
  Q <- diag(rowSums(W), N, N) - W
  eig <- eigen(Q, symmetric = TRUE)
  pos <- eig$values > tol
  V_pos <- eig$vectors[, pos, drop = FALSE]
  lam_pos <- eig$values[pos]
  # Marginal variances of unscaled Q^+ = sum_k V_{ik}^2 / lam_k
  marg_var <- as.numeric((V_pos^2) %*% (1.0 / lam_pos))
  gv <- marg_var[marg_var > 1e-12]
  scale_riebler <- exp(mean(log(gv)))
  # Scaled Q_* = scale_riebler * Q has eigenvalues scale_riebler * lam_pos,
  # so marginal variance of Q_*^+ has geometric mean 1.0!
  structure(list(
    B = V_pos,
    pen_d = lam_pos * scale_riebler,
    scale = scale_riebler,
    n_components = sum(!pos),
    N = N,
    type = "bym2"
  ), class = "autoSpatial_basis")
}

#' Build Orthogonalised Continuous 2-D/3-D Spatial or Spatiotemporal Basis
#'
#' Constructs a centred, roughness-orthogonalised spatial or spatiotemporal
#' basis matrix \eqn{B \in \mathbb{R}^{N \times M_b}} with diagonal penalty
#' weights `pen_d`, supporting tensor-product cubic B-splines (`"bspline"`) and
#' radial Matern-3/2 thin-plate bases (`"matern"`).
#'
#' @param coords Numeric \eqn{N \times 2} matrix (or `data.frame`) of spatial
#'   coordinates `(x, y)`.
#' @param n_knots Number of 1-D knots per spatial dimension for `"bspline"`
#'   (default `6L`, yielding up to `n_knots^2 - 1` centred basis functions), or
#'   total number of radial Matern knots when `type = "matern"` (default
#'   `min(49L, n_knots^2)`).
#' @param time Optional numeric vector of length `N` for 3-D spatiotemporal
#'   modelling.
#' @param n_time_knots Number of 1-D B-spline knots for time (default `4L`).
#' @param type `"bspline"` (default) or `"matern"`.
#' @param max_basis Maximum number of retained basis columns (default `80L`).
#'
#' @return An object of class `"autoSpatial_basis"` containing `B`, `pen_d`,
#'   and basis metadata for exact out-of-sample evaluation via
#'   [predict_spatial()].
#' @example examples/spatial_basis.R
#' @export
spatial_basis <- function(coords, n_knots = 6L, time = NULL, n_time_knots = 4L,
                          type = c("bspline", "matern"), max_basis = 80L) {
  type <- match.arg(type)
  coords <- as.matrix(coords)
  storage.mode(coords) <- "double"
  N <- nrow(coords)
  if (ncol(coords) < 2L) stop("coords must have at least 2 columns (x, y).")
  cx <- coords[, 1L]; cy <- coords[, 2L]
  rx <- range(cx, na.rm = TRUE); ry <- range(cy, na.rm = TRUE)
  if (diff(rx) < 1e-12) rx <- rx + c(-0.5, 0.5)
  if (diff(ry) < 1e-12) ry <- ry + c(-0.5, 0.5)

  if (type == "bspline") {
    kx <- max(4L, as.integer(n_knots))
    ky <- kx
    Bx_obj <- .cubic_bspline_1d(cx, rx, kx)
    By_obj <- .cubic_bspline_1d(cy, ry, ky)
    Bx <- Bx_obj$B; By <- By_obj$B
    Dx <- diff(diag(ncol(Bx)), differences = 2L)
    Dy <- diff(diag(ncol(By)), differences = 2L)
    Sx <- crossprod(Dx); Sy <- crossprod(Dy)

    # Row-wise Kronecker product for 2-D tensor spline
    B_raw <- .row_kron(Bx, By)
    S_raw <- kronecker(Sx, diag(ncol(By))) + kronecker(diag(ncol(Bx)), Sy)

    time_obj <- NULL
    if (!is.null(time)) {
      rt <- range(time, na.rm = TRUE)
      if (diff(rt) < 1e-12) rt <- rt + c(-0.5, 0.5)
      kt <- max(3L, as.integer(n_time_knots))
      time_obj <- .cubic_bspline_1d(as.numeric(time), rt, kt)
      Bt <- time_obj$B
      Dt <- diff(diag(ncol(Bt)), differences = 2L)
      St <- crossprod(Dt)
      # Additive space + time + coarse space-time interaction to keep Mb compact
      B_st <- cbind(B_raw, Bt)
      S_st <- matrix(0.0, ncol(B_st), ncol(B_st))
      S_st[seq_len(ncol(B_raw)), seq_len(ncol(B_raw))] <- S_raw
      S_st[(ncol(B_raw) + 1L):ncol(B_st), (ncol(B_raw) + 1L):ncol(B_st)] <- St
      B_raw <- B_st; S_raw <- S_st
    }
    meta <- list(rx = rx, ry = ry, kx = kx, ky = ky,
                 Bx_knots = Bx_obj$knots, By_knots = By_obj$knots,
                 time_obj = time_obj)
  } else {
    # Radial Matern-3/2 knot basis: K(r) = (1 + sqrt(3) r / ell) * exp(-sqrt(3) r / ell)
    n_k <- min(max_basis, max(9L, as.integer(n_knots)^2L), N)
    sx <- (cx - rx[1L]) / diff(rx)
    sy <- (cy - ry[1L]) / diff(ry)
    sc <- cbind(sx, sy)
    set.seed(1L)
    km <- stats::kmeans(sc, centers = min(n_k, nrow(unique(sc))), iter.max = 30L)
    knots_sc <- km$centers
    ell <- max(0.15, 1.5 / sqrt(nrow(knots_sc)))
    B_raw <- .matern32_mat(sc, knots_sc, ell)
    S_raw <- .matern32_mat(knots_sc, knots_sc, ell)
    S_raw <- 0.5 * (S_raw + t(S_raw)) + diag(1e-5, nrow(knots_sc))
    meta <- list(rx = rx, ry = ry, knots_sc = knots_sc, ell = ell)
  }

  # Center columns so spatial field is orthogonal to global intercept
  col_means <- colMeans(B_raw)
  Bc <- sweep(B_raw, 2L, col_means, "-")

  # Orthogonalise penalty S_raw via eigendecomposition so S becomes diagonal!
  S_sym <- 0.5 * (S_raw + t(S_raw))
  eig_S <- eigen(S_sym, symmetric = TRUE)
  # Project into active non-degenerate columns via QR/SVD of Bc * V_S
  # Retain all columns with meaningful spatial variance; keep up to max_basis
  rot <- eig_S$vectors
  pen_all <- pmax(0.0, eig_S$values)
  B_rot <- Bc %*% rot
  col_sd <- sqrt(colMeans(B_rot^2))
  keep <- which(col_sd > 1e-7)
  if (length(keep) > max_basis) {
    # Retain lowest-penalty (smoothest) basis functions first
    ord <- order(pen_all[keep])
    keep <- keep[ord[seq_len(max_basis)]]
  }
  B_final <- B_rot[, keep, drop = FALSE]
  pen_final <- pen_all[keep]
  # Rescale columns to unit RMS for numerical conditioning, adjusting pen_d quadratically!
  rms <- sqrt(colMeans(B_final^2))
  B_final <- sweep(B_final, 2L, rms, "/")
  pen_final <- pen_final / (rms^2)
  # Rescale pen_final so median positive penalty is 1.0
  pos_p <- pen_final[pen_final > 1e-12]
  pen_scale <- if (length(pos_p) > 0L) stats::median(pos_p) else 1.0
  pen_final <- pen_final / pen_scale

  structure(list(
    B = B_final,
    pen_d = pen_final,
    type = type,
    col_means = col_means,
    rot = rot[, keep, drop = FALSE],
    rms = rms,
    pen_scale = pen_scale,
    meta = meta,
    N = N
  ), class = "autoSpatial_basis")
}

.eval_spatial_basis <- function(basis, new_coords, new_time = NULL) {
  if (basis$type == "bym2") {
    stop("Out-of-sample coordinate evaluation requires a continuous basis ('bspline' or 'matern').")
  }
  new_coords <- as.matrix(new_coords)
  cx <- new_coords[, 1L]; cy <- new_coords[, 2L]
  m <- basis$meta
  if (basis$type == "bspline") {
    Bx <- .eval_bspline_1d(cx, m$Bx_knots)
    By <- .eval_bspline_1d(cy, m$By_knots)
    B_raw <- .row_kron(Bx, By)
    if (!is.null(m$time_obj)) {
      if (is.null(new_time)) stop("new_time required for spatiotemporal basis.")
      Bt <- .eval_bspline_1d(as.numeric(new_time), m$time_obj$knots)
      B_raw <- cbind(B_raw, Bt)
    }
  } else {
    sx <- (cx - m$rx[1L]) / diff(m$rx)
    sy <- (cy - m$ry[1L]) / diff(m$ry)
    B_raw <- .matern32_mat(cbind(sx, sy), m$knots_sc, m$ell)
  }
  Bc <- sweep(B_raw, 2L, basis$col_means, "-")
  B_rot <- Bc %*% basis$rot
  sweep(B_rot, 2L, basis$rms, "/")
}

.cubic_bspline_1d <- function(x, rng, n_basis) {
  # Clamped cubic B-spline knot vector with n_basis functions (degree 3)
  n_int <- max(1L, n_basis - 4L)
  interior <- seq(rng[1L], rng[2L], length.out = n_int + 2L)[-c(1L, n_int + 2L)]
  eps <- 1e-6 * diff(rng)
  knots <- c(rep(rng[1L] - eps, 4L), interior, rep(rng[2L] + eps, 4L))
  B <- .eval_bspline_1d(x, knots)
  list(B = B, knots = knots)
}

.eval_bspline_1d <- function(x, knots) {
  # Cox-de Boor recursion for degree 3 B-splines (zero external package deps!)
  deg <- 3L
  n_k <- length(knots)
  n_b <- n_k - deg - 1L
  N <- length(x)
  xc <- pmin(pmax(x, knots[deg + 1L]), knots[n_k - deg] - 1e-10)
  B <- matrix(0.0, N, n_k - 1L)
  for (j in seq_len(n_k - 1L)) {
    B[, j] <- as.numeric(xc >= knots[j] & xc < knots[j + 1L])
  }
  for (d in seq_len(deg)) {
    B_next <- matrix(0.0, N, n_k - 1L - d)
    for (j in seq_len(n_k - 1L - d)) {
      d1 <- knots[j + d] - knots[j]
      d2 <- knots[j + d + 1L] - knots[j + 1L]
      t1 <- if (d1 > 1e-12) ((xc - knots[j]) / d1) * B[, j] else 0.0
      t2 <- if (d2 > 1e-12) ((knots[j + d + 1L] - xc) / d2) * B[, j + 1L] else 0.0
      B_next[, j] <- t1 + t2
    }
    B <- B_next
  }
  B[, seq_len(n_b), drop = FALSE]
}

.row_kron <- function(A, B) {
  N <- nrow(A); ka <- ncol(A); kb <- ncol(B)
  out <- matrix(0.0, N, ka * kb)
  col <- 1L
  for (i in seq_len(ka)) {
    for (j in seq_len(kb)) {
      out[, col] <- A[, i] * B[, j]
      col <- col + 1L
    }
  }
  out
}

.matern32_mat <- function(A, B, ell) {
  na <- nrow(A); nb <- nrow(B)
  out <- matrix(0.0, na, nb)
  c_s <- sqrt(3.0) / ell
  for (j in seq_len(nb)) {
    dx <- A[, 1L] - B[j, 1L]
    dy <- A[, 2L] - B[j, 2L]
    r <- c_s * sqrt(dx * dx + dy * dy)
    out[, j] <- (1.0 + r) * exp(-r)
  }
  out
}
