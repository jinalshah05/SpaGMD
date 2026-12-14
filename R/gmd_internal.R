
# ============================================================
# Internal numerical functions for SpaGMD
#
#
# GMD returns:
#   U: left generalized singular vectors
#   V: right generalized singular vectors
#   D: generalized singular values
#   H: corrected row-side operator
#   Q: corrected column-side operator
#   X: matrix used in the decomposition
# ============================================================


# ------------------------------------------------------------
# 1. Positive-definite correction
# ------------------------------------------------------------

.KPD_eig <- function(K, thres = 1e-9,
                     check_negative = FALSE,
                     matrix_name = "K") {

  K <- as.matrix(K)

  if (!is.numeric(K) || nrow(K) != ncol(K) ||
      any(!is.finite(K))) {
    stop(matrix_name, " must be a finite square numeric matrix.")
  }

  if (length(thres) != 1L || !is.numeric(thres) ||
      !is.finite(thres) || thres < 0) {
    stop("thres must be a finite nonnegative scalar.")
  }

  if (!isTRUE(all.equal(K, t(K), tolerance = 1e-8))) {
    stop(matrix_name, " must be symmetric.")
  }

  K <- (K + t(K)) / 2
  E <- eigen(K, symmetric = TRUE)
  values <- E$values

  if (check_negative && min(values) < -1e-5) {
    stop(matrix_name, " has an eigenvalue below -1e-5.")
  }

  keep <- which(values > thres)

  if (length(keep) == 0L) {
    stop(matrix_name, ": no eigenvalue exceeds thres; ",
         "the original KPD correction is undefined in this case")
  }
  if (length(keep) < length(values)) {
    #  KPD rule: replace low eigenvalues with
    # half the smallest eigenvalue that exceeds the threshold.
    replacement <- values[keep[length(keep)]] / 2
    values[values <= thres] <- replacement

    weighted_vectors <- sweep( E$vectors, 2L, sqrt(values), "*")
    K <- tcrossprod(weighted_vectors)
    K <- (K + t(K)) / 2
  }

  list(
    K = K,
    values = values,
    vectors = E$vectors
  )
}


KPD <- function(K, thres = 1e-9) {
  .KPD_eig(K, thres = thres)$K
}


# ------------------------------------------------------------
# 2. One generalized power-iteration update
# ------------------------------------------------------------

get_uv <- function(X, H, Q, u_0, v_0) {

  # u_0 retained for compatibility with original algorithm.
  #the update uses v_0, while u_0 is used by GMD to assess convergence.

  a <- X %*% (Q %*% v_0)

  u_norm2 <- as.numeric( crossprod(a, H %*% a))

  if (!is.finite(u_norm2) || u_norm2 <= 0) {
    stop("Cannot update u: invalid H-weighted norm.")
  }

  u <- a / sqrt(u_norm2)

  b <- crossprod(X, H %*% u)

  v_norm2 <- as.numeric( crossprod(b, Q %*% b))

  if (!is.finite(v_norm2) || v_norm2 <= 0) {
    stop("Cannot update v: invalid Q-weighted norm.")
  }

  d <- sqrt(v_norm2)
  v <- b / d

  # d = u' H X Q v, so GMD does not have to recompute that product.
  list(u = u, v = v, d = d)
}


# ------------------------------------------------------------
# 3. Internal generalized matrix decomposition
# ------------------------------------------------------------

GMD <- function(X, H, Q,
                K = NULL,
                scale = FALSE,
                svd = TRUE,
                tol = 1e-3,
                max_iter = 10000L,
                kpd_threshold = 2e-3) {

  X <- as.matrix(X)
  H <- as.matrix(H)
  Q <- as.matrix(Q)

  if (!is.numeric(X) || any(!is.finite(X))) {
    stop("X must be a finite numeric matrix.")
  }

  n <- nrow(X)
  p <- ncol(X)

  if (!identical(dim(H), c(n, n))) {
    stop("H must be an n x n matrix.")
  }

  if (!identical(dim(Q), c(p, p))) {
    stop("Q must be a p x p matrix.")
  }


  # Correct/check H and Q only once each.
  H_result <- .KPD_eig(
    H,
    thres = kpd_threshold,
    check_negative = TRUE,
    matrix_name = "H"
  )

  Q_result <- .KPD_eig(
    Q,
    thres = kpd_threshold,
    check_negative = TRUE,
    matrix_name = "Q"
  )

  H <- H_result$K
  Q <- Q_result$K

  # ----------------------------------------------------------
  # Optional generalized scaling
  # ----------------------------------------------------------

  if (scale || svd) {
    sm.H <- chol(H)
  }

  if (scale) {
    if (n < 2L) stop("scale = TRUE requires n >= 2")

    # Reuse eigenvectors/eigenvalues from Q's KPD correction.
    vectors.Q <- Q_result$vectors
    leading.Q <- Q_result$values[1L]

    Q <- Q / leading.Q

    transformed <- sm.H %*% X %*% vectors.Q
    transformed <- base::scale(transformed)

    if (any(!is.finite(transformed))) {
      stop(
        "Generalized scaling produced nonfinite values; ",
        "check for zero-variance transformed columns."
      )
    }

    X <- backsolve(
      sm.H,
      transformed %*% t(vectors.Q)
    ) * sqrt(n / (n - 1))
  }

  # ----------------------------------------------------------
  # SVD-based GMD (default)
  # ----------------------------------------------------------

  if (svd) {
   # Crucially, factor Q AFTER any rescaling above.
    sm.Q <- chol(Q)

    X.svd <- base::svd(sm.H %*% X %*% t(sm.Q))

    # Solve triangular systems instead of forming explicit inverses.
    U <- backsolve(sm.H, X.svd$u)
    V <- backsolve(sm.Q, X.svd$v)
    D <- X.svd$d

  } else {

    # --------------------------------------------------------
    # Legacy generalized power iteration
    # --------------------------------------------------------

    if (is.null(K) || length(K) != 1L || !is.numeric(K) || !is.finite(K) ||
        K != floor(K) || K < 2L || K - 1L > min(n, p)) {
      stop(
        "For svd = FALSE, K - 1 must be ",
        "between 1 and min(n, p)."
      )
    }

    if (length(tol) != 1L || !is.numeric(tol) || !is.finite(tol) || tol <= 0) {
      stop("tol must be positive.")
    }

    if (length(max_iter) != 1L ||
        !is.numeric(max_iter) ||
        !is.finite(max_iter) ||
        max_iter < 1L ||
        max_iter != floor(max_iter)) {
      stop("max_iter must be a positive integer.")
    }

    X_0 <- X
    u_0 <- c(1, rep(0, n - 1L))
    v_0 <- c(1, rep(0, p - 1L))
    k <- as.integer(K - 1L)

    U <- matrix(0, n, k)
    V <- matrix(0, p, k)
    D <- numeric(k)

    for (iter in seq_len(k)) {

      error <- Inf
      for (step in seq_len(max_iter)) {

        update <- get_uv(X_0, H, Q, u_0, v_0)

        u <- update$u
        v <- update$v

        error <- sqrt(sum((u - u_0)^2)) +sqrt(sum((v - v_0)^2))
        u_0 <- u
        v_0 <- v
        if (error <= tol) break
      }

      if (error > tol) {
        stop(
          "Power iteration failed to converge for ",
          "component ", iter, "."
        )
      }

      U[, iter] <- u
      V[, iter] <- v
      D[iter] <- update$d

      X_0 <- X_0 - update$d * tcrossprod(u, v)
    }
  }

  list(
    U = U,
    V = V,
    D = D,
    H = H,
    Q = Q,
    X = X
  )
}

