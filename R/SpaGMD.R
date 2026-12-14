#' Spatially guided matrix denoising
#'
#' Fit a generalized matrix decomposition (GMD) to a spots-by-genes
#' expression matrix using a Gaussian spatial kernel. The decomposition
#' is performed by the package's internal `GMD()` implementation.
#'
#' @param X Finite numeric matrix with spots in rows and genes in columns.
#' @param coords Finite numeric two-column matrix or data frame of spatial
#'   coordinates in the **same spot order** as the rows of `X`.
#' @param bandwidth `"median"`, `"q80"`, or a single positive numeric bandwidth.
#'   Named bandwidths use pairwise Euclidean distances between spots.
#' @param rank numeric cumulative variance threshold strictly between 0 and 1.
#' @param scale_coords Whether to rescale both coordinate axes by the same
#'   factor (the maximum coordinate range). Defaults to `TRUE`.
#' @param return_fit Return the full decomposition as `fit` (default `FALSE`).
#' @param jitter Positive diagonal regularization added to the
#'   Gaussian spatial covariance matrix to improve numerical stability.
#'   Default is 1e-8.
#' @return A list with `Mhat` (denoised spots-by-genes matrix), `h`, `rank_k`,
#'   `pve`, `cumulative_pve`, and `coords`; optionally `fit`.
#' @details The spatial kernel is `exp(-d^2 / (2*h^2))`, normalized by
#'   its spectral norm. Its inverse is supplied as the row-side GMD operator;
#'   the gene-side operator is the identity. This is a public convenience
#'   interface, not a replacement for the numerical functions in
#'   `R/gmd_internal.R`. It does not normalize raw count data.
#' @examples
#' set.seed(1)
#' coordinates <- cbind(x = rep(1:4, each = 3),
#'                      y = rep(1:3, times = 4))
#' X <- matrix(rnorm(12 * 8), nrow = 12, ncol = 8)
#' result <- SpaGMD(X, coordinates,
#'                  bandwidth = "median", rank = 0.90)
#' @export
SpaGMD <- function(X, coords, bandwidth = "q80", rank = 0.95,
                   scale_coords = TRUE, return_fit = FALSE,jitter = 1e-8 ) {
  X <- as.matrix(X)
  coords <- as.matrix(coords)

  if (!is.logical(scale_coords) || length(scale_coords) != 1L || is.na(scale_coords))
    stop("scale_coords must be TRUE or FALSE.")

  if (!is.logical(return_fit) || length(return_fit) != 1L || is.na(return_fit))
    stop("return_fit must be TRUE or FALSE.")

  if (!is.null(rownames(X)) && !is.null(rownames(coords)) &&
      !identical(rownames(X), rownames(coords)))
    stop("X and coords have different row names; align spots before fitting.")

  if (scale_coords) {
    ranges <- apply(coords, 2L, function(v) diff(range(v)))
    factor <- max(ranges)
    if (!is.finite(factor) || factor <= 0) stop("All spots have identical coordinates.")
    coords <- sweep(coords, 2L, apply(coords, 2L, min), "-") / factor
  }
  distances <- as.matrix(stats::dist(coords, method = "euclidean"))
  upper <- distances[upper.tri(distances)]
  if (!any(upper > 0)) stop("All spots have identical coordinates.")

  if (is.character(bandwidth) && length(bandwidth) == 1L) {
    if (!bandwidth %in% c("median", "q80")) stop("bandwidth must be 'median', 'q80', or a positive number.")
    h <- if (bandwidth == "median") stats::median(upper) else
      as.numeric(stats::quantile(upper, probs = 0.8, names = FALSE))
  } else if (is.numeric(bandwidth) && length(bandwidth) == 1L &&
             is.finite(bandwidth) && bandwidth > 0) {
    h <- as.numeric(bandwidth)
  } else stop("bandwidth must be 'median', 'q80', or a positive number.")
  if (h <= 0) stop("Bandwidth is zero; check coordinates or supply a positive bandwidth.")

  # Gaussian spatial covariance with diagonal jitter for numerical stability.
  # h: spatial bandwidth;
  # H: inverse spatial covariance (precision matrix).

  spatial_kernel <- exp(-distances^2 / (2 * (h)^2))
  spatial_kernel <- spatial_kernel + diag(jitter, nrow(spatial_kernel))
  spatial_kernel <- spatial_kernel / norm(spatial_kernel, type = "2")

  H <- tryCatch(solve(spatial_kernel), error = function(e)
    stop("Spatial kernel is not invertible: ", conditionMessage(e), call. = FALSE))

  H <- (H + t(H)) / 2

  # Fit the GMD
  fit <- GMD(X = X, H = H, Q = diag(ncol(X)))
  pve <- as.numeric(fit$D^2 / sum(fit$D^2))
  cum_pve <- cumsum(pve)

  # rank: cumulative proportion of variance to retain (0 < rank < 1).
  # Select the smallest number of components reaching that threshold.
  if (!is.numeric(rank) || length(rank) != 1L ||
      !is.finite(rank) || rank <= 0 || rank >= 1) {
    stop("rank must be a numeric value strictly between 0 and 1.")
  }

  k <- which(cum_pve >= rank)[1L]
  if (is.na(k)) k <- length(pve)

  # Reconstruct M_hat with choosen # of compoennts
  Mhat <- fit$U[, seq_len(k), drop = FALSE] %*%
    (fit$D[seq_len(k)] * t(fit$V[, seq_len(k), drop = FALSE]))
  dimnames(Mhat) <- dimnames(X)


  out <- list(Mhat = Mhat, h = h, rank_k = as.integer(k), pve = pve,
              cumulative_pve = cum_pve, coords = coords)
  if (return_fit) out$fit <- fit
  out
}
