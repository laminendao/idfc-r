# idfc (R) — Interpretable Divisive Feature Clustering

[![R-CMD-check](https://github.com/laminendao/idfc-r/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/laminendao/idfc-r/actions/workflows/R-CMD-check.yaml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE.md)
[![DOI](https://zenodo.org/badge/github/1510597780.svg)](https://doi.org/10.5281/zenodo.25614096)

R implementation of **IDFC**. The method reduces the dimension of correlated data while keeping
**original, interpretable features**: it groups the features into unidimensional clusters, sets
aside **atypical features**, and keeps one **prototype** per cluster.

A Python version with identical results is available at
[laminendao/idfc-py](https://github.com/laminendao/idfc-py).

Method: Ndao, Youness, Niang & Saporta (2026). *Explainable Remaining Useful Life Prediction Using
Interpretable Divisive Feature Clustering*. Applied Stochastic Models in Business and Industry,
42:e70084. https://doi.org/10.1002/asmb.70084

## Algorithm

1. **Initialisation (VARCLUS).** Divisive clustering: a cluster is split while its second eigenvalue
   exceeds `maxeigval2`. With `method = "local"`, each cluster is then split by the sign of its
   features' loadings, and clusters with fewer than `min_cluster_size` features start in an
   atypical group.
2. **Refinement (CLV with the K+1 strategy).** Port of `CLV_kmeans(strategy = "kplusone")` from
   [ClustVarLV](https://CRAN.R-project.org/package=ClustVarLV), extended to accept an initial
   atypical group. A feature joins no cluster when its proximity to every latent component falls
   below `rho`.
3. **Selection.** The feature most correlated with its cluster's latent component becomes the
   prototype.

The test suite checks that the CLV step reproduces `ClustVarLV::CLV_kmeans` and that the whole
pipeline returns the same results as the Python package.

## Installation

```r
# install.packages("remotes")
remotes::install_github("laminendao/idfc-r")
```

## Usage

```r
library(idfc)

fit <- idfc(X, method = "local", rho = 0.5)   # X: numeric data frame
fit                    # clusters, prototypes, atypical features
summary(fit)           # correlations with the latent components (Table 3)
fit$selected           # "Ps30" "Nf" "P30" "BPR"
X_red <- predict(fit, X)
```

| Argument | Default | Role |
|---|---|---|
| `method` | `"local"` | `"local"`: groups positively correlated features (centroid). `"directional"`: ignores the sign (first PC) |
| `rho` | `0.5` | K+1 threshold; `0` disables the atypical group |
| `maxeigval2` | `1` | VARCLUS stopping rule |
| `split_signs` | `TRUE` | Split VARCLUS clusters by loading sign (local only) |
| `min_cluster_size` | `2` | Initialisation only: smaller VARCLUS clusters start in the atypical group (`1` = off) |
| `prototype` | `"r2"` | `"r2"` or `"cor"` (signed, local only) |
| `include_atypical` | `TRUE` | Keep atypical features in the selection (IDFC_K+1 vs IDFC_K) |
| `init_labels` | `NULL` | User-supplied initial partition instead of VARCLUS |

`varclus()` and `clv_kmeans()` are also exported and can be used on their own.

## Example: C-MAPSS FD001

`inst/examples/cmapss_fd001.R` runs IDFC on the preprocessed FD001 subset of the NASA C-MAPSS
turbofan dataset. It finds three clusters, which match the engine's physical architecture
(prototypes Ps30, Nf and P30). BPR is flagged as atypical.

## Citation

If you use `idfc`, please cite the article (DOI [10.1002/asmb.70084](https://doi.org/10.1002/asmb.70084))
and the software (DOI [10.5281/zenodo.25614096](https://doi.org/10.5281/zenodo.25614096)).
In R, `citation("idfc")` prints both references.

## License

MIT © Mouhamadou Lamine Ndao
