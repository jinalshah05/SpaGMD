# Spatially guided matrix denoising

Fit a generalized matrix decomposition (GMD) to a spots-by-genes
expression matrix using a Gaussian spatial kernel. The decomposition is
performed by the package's internal `GMD()` implementation.

## Usage

``` r
SpaGMD(
  X,
  coords,
  bandwidth = "q80",
  rank = 0.95,
  scale_coords = TRUE,
  return_fit = FALSE,
  jitter = 1e-08
)
```

## Arguments

- X:

  Finite numeric matrix with spots in rows and genes in columns.

- coords:

  Finite numeric two-column matrix or data frame of spatial coordinates
  in the **same spot order** as the rows of `X`.

- bandwidth:

  `"median"`, `"q80"`, or a single positive numeric bandwidth. Named
  bandwidths use pairwise Euclidean distances between spots.

- rank:

  numeric cumulative variance threshold strictly between 0 and 1.

- scale_coords:

  Whether to rescale both coordinate axes by the same factor (the
  maximum coordinate range). Defaults to `TRUE`.

- return_fit:

  Return the full decomposition as `fit` (default `FALSE`).

- jitter:

  Positive diagonal regularization added to the Gaussian spatial
  covariance matrix to improve numerical stability. Default is 1e-8.

## Value

A list with `Mhat` (denoised spots-by-genes matrix), `h`, `rank_k`,
`pve`, `cumulative_pve`, and `coords`; optionally `fit`.

## Details

The spatial kernel is `exp(-d^2 / (2*h^2))`, normalized by its spectral
norm. Its inverse is supplied as the row-side GMD operator; the
gene-side operator is the identity. This is a public convenience
interface, not a replacement for the numerical functions in
`R/gmd_internal.R`. It does not normalize raw count data.

## Examples

``` r
set.seed(1)
coordinates <- cbind(x = rep(1:4, each = 3),
                     y = rep(1:3, times = 4))
X <- matrix(rnorm(12 * 8), nrow = 12, ncol = 8)
result <- SpaGMD(X, coordinates,
                 bandwidth = "median", rank = 0.90)
```
