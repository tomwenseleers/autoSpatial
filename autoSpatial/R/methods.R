#' @export
print.autoSpatial <- function(x, ...) {
  m <- x$meta
  if (x$mode == "univariate") {
    cat(sprintf("autoSpatial Univariate GLMM (%s | spatial = %s | N = %d)\n",
                x$family, x$spatial_type, m$N))
    if (x$spatial_type == "bym2") {
      cat(sprintf("  BYM2 REML: sigma = %.3f, phi = %.3f (spatial mixing) | edf = %.1f\n",
                  x$bym2$sigma, x$bym2$phi, x$edf_spatial))
    } else {
      cat(sprintf("  Wood REML lambda = %.3f | spatial edf = %.1f | disp = %.3f\n",
                  x$lambda, x$edf_spatial, x$disp))
    }
    cat(sprintf("  Log-lik = %.2f | Converged = %s (%.3f s)\n",
                x$loglik, x$converged, x$elapsed))
  } else {
    cat(sprintf("autoSpatial Multivariate Spatial Factor GLMM (%s | spatial = %s | N = %d x S = %d)\n",
                x$family, x$spatial_type, m$N, m$S))
    cat(sprintf("  Spatial factors K = %d%s | Log-lik = %.2f | Converged = %s (%d iters, %.2f s)\n",
                x$K_spatial, if (isTRUE(x$hit_cap)) " [hit cap]" else "",
                x$loglik, x$converged, x$n_iter, x$elapsed))
  }
  invisible(x)
}

#' @export
summary.autoSpatial <- function(object, se_type = c("sandwich", "observed"), ...) {
  se_type <- match.arg(se_type)
  print(object)
  ci <- confint.autoSpatial(object, se_type = se_type)
  cat(sprintf("\nFixed-effect estimates (%s SEs):\n", se_type))
  print(utils::head(ci, 15L), row.names = FALSE, digits = 4)
  invisible(ci)
}

#' Plot Spatial Field or Spatial Factor Maps
#'
#' @param x Fitted `"autoSpatial"` object.
#' @param coords \eqn{N \times 2} coordinate matrix for spatial map plotting.
#' @param factor Integer spatial factor index to display for multivariate fits
#'   (default `1L`).
#' @param ... Unused.
#'
#' @return A `ggplot` object.
#' @example examples/plot.autoSpatial.R
#' @export
plot.autoSpatial <- function(x, coords = NULL, factor = 1L, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2 to plot.")
  if (is.null(coords)) stop("Provide coords (N x 2) to plot the spatial field.")
  coords <- as.matrix(coords)
  X1 <- X2 <- Field <- NULL
  val <- if (x$mode == "univariate") x$f_hat else x$F_spatial[, factor]
  df <- data.frame(X1 = coords[, 1L], X2 = coords[, 2L], Field = as.numeric(val))
  ggplot2::ggplot(df, ggplot2::aes(x = X1, y = X2, colour = Field)) +
    ggplot2::geom_point(size = 2.0) +
    ggplot2::scale_colour_gradient2(low = "#2166ac", mid = "#f7f7f7", high = "#b2182b") +
    ggplot2::labs(title = if (x$mode == "univariate") "Estimated Spatial Field"
                          else sprintf("Estimated Spatial Factor %d", factor),
                  x = "Coordinate 1", y = "Coordinate 2", colour = "f(s)") +
    ggplot2::theme_minimal(base_size = 11)
}
