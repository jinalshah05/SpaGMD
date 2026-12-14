test_that("bundled breast cancer file is accessible", {
  expect_true(file.exists(breast_cancer_file()))
  x <- load_breast_cancer()
  expect_true(is.matrix(x) || is.data.frame(x))
  expect_gt(nrow(x), 1L)
  expect_gt(ncol(x), 1L)
})

test_that("SpaGMD validates inputs", {
  set.seed(1)
  X <- matrix(rnorm(6 * 4), 6, 4)
  coords <- cbind(x = 1:6, y = c(0, 1, 0, 1, 0, 1))
  expect_error(SpaGMD(X, coords[1:5, ]), "coords")
  expect_error(SpaGMD(X, coords, bandwidth = "bad"), "bandwidth")
  expect_error(SpaGMD(X, coords, rank = "bad"), "rank")
})

test_that("SpaGMD reconstructs a matrix of the original dimensions", {
  set.seed(1)
  X <- matrix(rnorm(6 * 4), 6, 4)
  coords <- cbind(x = 1:6, y = c(0, 1, 0, 1, 0, 1))
  fit <- SpaGMD(X, coords, bandwidth = "median", rank = 2L)
  expect_identical(dim(fit$Mhat), dim(X))
  expect_identical(fit$rank_k, 2L)
  expect_true(is.finite(fit$h) && fit$h > 0)
})
