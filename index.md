# SpaGMD

# SpaGMD

**SpaGMD** is an R package for spatially informed denoising of spatial
transcriptomics data using generalized matrix decomposition (GMD). It
uses spatial covariance information to estimate a low-rank expression
matrix that can be passed to existing spatially variable gene (SVG)
detection and gene-module workflows.

SpaGMD is a **preprocessing method**. The main function,
[`SpaGMD()`](https://jinalshah05.github.io/SpaGMD/reference/SpaGMD.md),
accepts normalized expression with **spots in rows and genes in
columns**, along with the matching two-dimensional spot coordinates.

## How SpaGMD works

Spatial transcriptomics measurements contain both biological expression
patterns and technical variation. SpaGMD represents normalized
expression as a **low-rank signal plus residual noise**. The low-rank
signal captures expression programs shared across multiple genes,
including spatially organized patterns and other shared variation. The
residual noise is modeled as spatially correlated across locations but
independent across genes. This distinction helps SpaGMD identify shared
signal even when the noise itself varies across nearby locations.

SpaGMD uses a Gaussian spatial covariance kernel to account for spatial
dependence in the noise when estimating the low-rank signal. Unlike
averaging expression across neighboring spots, it uses spatial
information to determine which **gene-expression directions** to retain.
The resulting denoised matrix has the same spots-by-genes dimensions as
the input, so it can be passed directly to existing SVG detection and
gene-module analysis methods.

## Installation

``` r

# Install the development version from GitHub (once published):
# install.packages("remotes")
remotes::install_github("jinalshah05/SpaGMD", build_vignettes = TRUE)
library(SpaGMD)
```

## Quick start: human breast cancer data

The example dataset contains raw counts for **14,789 genes across 251
spatial locations**. It is included as a package dataset:
`data("Layer2_BC_Count", package = "SpaGMD")` creates the object
`rawcount` (genes x spots).

``` r

library(SpaGMD)
data("Layer2_BC_Count", package = "SpaGMD")

# 1. Filter low-count genes (genes x spots).
counts <- rawcount[rowSums(rawcount) >= 100, , drop = FALSE]

# 2. CPM + log normalization; transpose to spots x genes.
topk_normlog <- MERINGUE::normalizeCounts(as.matrix(counts), normFactor = NULL,
  depthScale = 1e6, pseudo = 1, log = TRUE, verbose = FALSE)
X <- t(as.matrix(topk_normlog))

# 3. Extract spot coordinates from names such as "12x34".
xy <- strsplit(rownames(X), "x", fixed = TRUE)
coords <- as.data.frame(t(vapply(xy, as.numeric, numeric(2))))
names(coords) <- c("x", "y")
rownames(coords) <- rownames(X)

# 4. Reconstruct expression using q80 bandwidth and 95% retained variance.
fit <- SpaGMD(X, coords = coords, bandwidth = "q80", rank = 0.95, scale_coords = TRUE)
Mhat <- fit$Mhat

# The denoised result has the same spots x genes dimensions as X.
dim(Mhat)
#> [1]  251 1510
fit$h
#> [1] 0.5759716
fit$rank_k
#> [1] 188
```

[`SpaGMD()`](https://jinalshah05.github.io/SpaGMD/reference/SpaGMD.md)
**does not filter or normalize counts**: preprocessing is done
explicitly above. Full-data decomposition can be computationally
intensive. See the getting-started vignette for a smaller worked example
and further explanation.

## Main arguments and output

| Argument | Meaning |
|----|----|
| `X` | Numeric **spots x genes** expression matrix (already normalized). |
| `coords` | Numeric **spots x 2** coordinates, in exactly the same spot order as `X`. |
| `bandwidth` | `"median"`, `"q80"`, or a positive numeric bandwidth. Named rules use pairwise Euclidean distances in the chosen coordinate system. |
| `rank` | Numeric fraction strictly between 0 and 1, e.g. `0.80`, `0.90`, or `0.95`; select the smallest rank attaining that cumulative variance fraction. |
| `scale_coords` | `TRUE` rescales both axes by one common factor; `FALSE` retains original coordinate units. |
| `return_fit` | `TRUE` includes the underlying GMD fit in the result. |

The returned list includes `Mhat` (denoised spots x genes expression),
`h` (bandwidth), `rank_k` (selected component count), `pve`,
`cumulative_pve`, and the coordinates used for fitting.

The spatial covariance is formed from the Gaussian kernel
`exp(-d^2 / (2(h*c)^2))`, with a small positive diagonal jitter for
numerical stability; the corresponding inverse is the spatial precision
matrix. This is **not** a spatial moving average of neighboring gene
expression values.

## Further documentation

- Tutorial: `vignette("getting-started", package = "SpaGMD")`
- Main function:
  [`?SpaGMD`](https://jinalshah05.github.io/SpaGMD/reference/SpaGMD.md)

## Citation and development

If you use SpaGMD in research, please cite the accompanying SpaGMD
manuscript when a public citation becomes available.
