# Getting started with SpaGMD

## Overview

SpaGMD (spatial generalized matrix decomposition) denoises spatial
transcriptomics expression matrices by combining a spatial covariance
model with a low-rank approximation. The resulting **spots x genes**
matrix can be used as the input to existing SVG detection or spatial
gene-module identification methods. SpaGMD does not itself test genes
for spatial variability.

This vignette demonstrates the complete workflow using the human breast
cancer count data, including **gene filtering**, **normalization**,
**coordinate extraction**, and **SpaGMD reconstruction**. The same steps
can be applied to your own spatial transcriptomics dataset.

## How the denoising works

An observed spatial expression matrix contains a mixture of structured
biological expression and measurement noise. SpaGMD assumes that
normalized expression can be decomposed into a **low-rank signal** and a
**residual noise matrix**. The low-rank component represents expression
programs shared by multiple genes: these may reflect spatial patterns,
co-expressed gene modules, or shared variation that is not spatially
organized. The noise is modeled with a matrix-variate Gaussian
distribution, allowing correlation among nearby spatial locations while
assuming independence across genes.

This model helps separate two sources of spatial structure. Both a true
biological pattern and technical noise may appear smooth across tissue
locations, but shared gene-expression programs can be represented in a
low-dimensional gene subspace. SpaGMD estimates that subspace while
taking the spatial covariance of the residual noise into account.

![](images/Figure1-01.png)

More specifically, SpaGMD builds on **generalized matrix decomposition
(GMD)**. It uses a Gaussian spatial covariance matrix $`\Sigma_h`$ to
represent residual correlation between spots, and its inverse
$`Q = \Sigma_h^{-1}`$ to weight the reconstruction error. The gene-side
weight is the identity matrix, $`R = I`$, corresponding to the
assumption that residual noise is independent across genes.
Computationally, the method uses spatial-covariance factorization and
singular value decomposition to estimate the low-rank signal. The
reconstruction rank is chosen from the cumulative proportion of weighted
variance retained.

**Importantly, SpaGMD does not smooth each gene by averaging neighboring
spots.** Spatial coordinates inform the decomposition, and the returned
denoised matrix has the same dimensions and ordering as the original
normalized expression matrix. It can therefore replace the original
expression input in existing SVG detection or gene-module identification
workflows without changing those downstream algorithms.

``` r

library(SpaGMD)
```

## 1. Load the breast cancer counts

The package dataset is loaded with
[`data()`](https://rdrr.io/r/utils/data.html). It creates the object
`rawcount`, with **genes in rows and spots in columns**. Spot names
encode their two-dimensional locations as `x`-separated coordinates.

``` r

data("Layer2_BC_Count", package = "SpaGMD")
dim(rawcount)
#> [1] 14789   251
```

The original dataset contains 14,789 genes and 251 spatial locations.
There is no need to read a `.rds` file from the working directory.

## 2. Remove low-count genes

We retain genes with at least **100 total raw counts summed over all
spatial spots**, consistent with the primary breast cancer analysis.

``` r

counts <- rawcount[rowSums(rawcount) >= 100, , drop = FALSE]
dim(counts)
#> [1] 1510  251
```

For the primary analysis, this retains 1,510 genes. The cutoff is an
analytical choice, not a requirement imposed by SpaGMD. It can be based
on speicfic scientific question and data.

## 3. Normalize expression

We follow the breast cancer analysis’s MERINGUE normalization: counts
per million (CPM), pseudocount 1, and log transformation. The counts are
transposed because
[`SpaGMD()`](https://jinalshah05.github.io/SpaGMD/reference/SpaGMD.md)
requires **spots in rows and genes in columns**. One can use any other
library normalization method.

``` r

topk_normlog <- MERINGUE::normalizeCounts(as.matrix(counts), normFactor = NULL,
  depthScale = 1e6, pseudo = 1, log = TRUE, verbose = FALSE)
X <- t(as.matrix(topk_normlog))
dim(X)
#> [1]  251 1510
```

Importantly,
[`SpaGMD()`](https://jinalshah05.github.io/SpaGMD/reference/SpaGMD.md)
does not filter raw counts or normalize expression automatically.

## 4. Extract and align spatial coordinates

For this dataset, spot names encode two coordinates separated by `"x"`.
Parse them into a **spots x 2** data frame. The coordinate row order
must exactly match `X`.

``` r

spot_ids <- rownames(X)
xy <- strsplit(spot_ids, "x", fixed = TRUE)
stopifnot(all(lengths(xy) == 2L))

coords <- as.data.frame(t(vapply(xy, as.numeric, numeric(2))))
names(coords) <- c("x", "y")
rownames(coords) <- spot_ids
stopifnot(all(is.finite(as.matrix(coords))), identical(rownames(X), rownames(coords)))
head(coords)
#>                   x     y
#> 17.907x4.967 17.907 4.967
#> 18.965x5.003 18.965 5.003
#> 18.954x5.995 18.954 5.995
#> 17.846x5.993 17.846 5.993
#> 20.016x6.019 20.016 6.019
#> 20.889x6.956 20.889 6.956
```

When using another dataset, read its spatial coordinates directly from
its metadata instead of parsing the spot names.

## 5. Fit SpaGMD

`bandwidth = "q80"` sets the Gaussian spatial bandwidth to the 80th
percentile of pairwise spot distances. `rank = 0.95` selects the
smallest reconstruction rank reaching 95% cumulative explained variance.
With `scale_coords = TRUE`, the coordinate axes are rescaled using a
common factor before bandwidth estimation.

``` r

fit <- SpaGMD(X, coords = coords, bandwidth = "q80", rank = 0.95, scale_coords = TRUE)
Mhat <- fit$Mhat

dim(Mhat)                       # spots x genes, same dimensions as X
fit$h                          # bandwidth used in the chosen coordinate system
fit$rank_k                     # selected number of components
head(fit$cumulative_pve)       # cumulative explained-variance proportions
```

The denoised expression matrix `Mhat` can be passed to the same
downstream SVG detection or gene-module methods used on `X`; no
downstream method needs to be rewritten.

## 6. Bandwidth, rank, and numerical details

- **Bandwidth:** `"median"` or `"q80"` uses the median or 80th
  percentile of pairwise Euclidean spatial distances. A positive numeric
  bandwidth can also be supplied.
- **Rank:** Supply a numeric cumulative-variance fraction strictly
  between 0 and 1, such as `rank = 0.80`, `0.90`, or `0.95`.
- **Coordinate scaling:** `scale_coords = TRUE` scales both axes by the
  same factor, preserving aspect ratio. `FALSE` uses original coordinate
  units. A numeric bandwidth must be expressed in the units of the
  selected coordinate system.
- **Kernel:** SpaGMD constructs a Gaussian spatial covariance with
  entries `exp(-d^2 / (2(h*c)^2))`, adds a small diagonal jitter to
  stabilize inversion, and uses the inverse as the spatial precision
  matrix. The gene-side weighting matrix is the identity.
- **Output:** `Mhat` is the reconstructed expression matrix; `h`,
  `rank_k`, `pve`, `cumulative_pve`, and `coords` summarize the fit.
  With `return_fit = TRUE`, the underlying decomposition is also
  returned.
- 

## Learn more

See
[`?SpaGMD`](https://jinalshah05.github.io/SpaGMD/reference/SpaGMD.md)
for parameter documentation, and the project `README.md` for
installation and a shorter quick-start example. For reproducibility,
record the count filter, normalization method, coordinate-scaling
option, selected bandwidth, and cumulative-variance threshold.
