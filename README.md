
<img src = "man/figures/spcaMethods_logo.png" align = "left" height = "80" alt = "spcaMethods logo" />

# Package spcaMethods

<!-- badges: start -->

[![R-CMD-check](https://github.com/merolagio/spcaMethods/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/merolagio/spcaMethods/actions/workflows/R-CMD-check.yaml)
[![GitHub
version](https://img.shields.io/github/r-package/v/merolagio/spcaMethods/main)](https://github.com/merolagio/spcaMethods)
[![CRAN
status](https://www.r-pkg.org/badges/version/spcaMethods)](https://CRAN.R-project.org/package=spcaMethods)
[![License](https://img.shields.io/badge/license-AGPL--3-blue.svg)](https://www.gnu.org/licenses/agpl-3.0.en.html)
[![Lifecycle:
maturing](https://img.shields.io/badge/lifecycle-maturing-blue.svg)](https://lifecycle.r-lib.org/articles/stages.html)
[![Project Status:
Active](https://img.shields.io/badge/status-active-success.svg)](https://github.com/merolagio/spcaMethods)
<!-- badges: end -->

# spcaMethods

**spcaMethods** provides sparse principal component analysis (SPCA)
methods and data generators for comparing them. Use it with
[**spca**](https://github.com/merolagio/spca) to fit least-squares
sparse components, compare selected variables and assess how closely
sparse components reproduce ordinary principal components (PCs).

| Task | Functions in spcaMethods |
|----|----|
| Fit Zou, Hastie and Tibshirani’s SPCA | `spca_zou()`, `spca_zou_seq()` |
| Fit sparse singular value decomposition | `spca_rsvd()` |
| Fit truncated or generalised power methods | `spca_tpower()`, `spca_gpower()` |
| Threshold ordinary PC weights | `spca_naive()` |
| Generate data with unstructured or blocked covariance | `generate_data()`, `generate_grouped_data()` |
| Assess recovery of a known signal | `evaluate_signal_recovery()` |

## Installation

Use R 4.3 or later. **spcaMethods** requires **spca** 2.0.0 or later.
Until that version reaches CRAN, install **spca** from GitHub first.
Both packages compile C++ code. On Windows, install the [Rtools version
for your R
installation](https://cran.r-project.org/bin/windows/Rtools/).

``` r
install.packages("remotes")
remotes::install_github("merolagio/spca@main")
remotes::install_github("merolagio/spcaMethods@main")
```

## Compare four methods at the same sparsity

### 1. Generate a dataset

We simulate 200 observations on 12 variables in two correlated groups.
The target signal fraction is 80%. Keep the simulation object so that
you can assess signal recovery after fitting the models.

``` r
library(spcaMethods)
library(spca)

sim = generate_grouped_data(
  n = 200, p = 12, n_groups = 2, vaf = 0.80,
  between = 0.25, stand = TRUE, seed = 42
)
X = sim$X
```

For unstructured data, replace the simulation above with the following
and use the same fitting steps.

``` r
sim = generate_data(n = 200, r = 2, p = 12, vaf = 0.80,
                    stand = TRUE, seed = 42)
X = sim$X
```

For your own data, use a numeric matrix with observations in rows and
variables in columns. Remove constant columns and handle missing values
before standardising with `X = scale(X)`. Skip the signal recovery step.

### 2. Choose the number of variables per component

Fit ordinary PCA as a reference. Then use correlated least-squares SPCA
(cSPCA) with a 95% approximation target. The cardinality of a component
is the number of nonzero weights.

``` r
pc = spca::pca(X, n_comps = 2, screeplot = FALSE)
cfit = spca::spca(X, n_comps = 2, method = "cspca", alpha = 0.95)
k = cfit$cardinality
print(k)
#> [1] 4 6
```

### 3. Fit the other methods

Use the cardinalities selected by cSPCA for all three fits. For Zou’s
method, `sparse = "varnum"` makes `para` specify the requested number of
variables per component.

``` r
zou = spca_zou(X, n_comps = 2, para = k, sparse = "varnum")
rsvd = spca_rsvd(X, n_comps = 2, cardinality = k)
tp = spca_tpower(X, n_comps = 2, cardinality = k)
```

### 4. Compare the fits

Pass the estimated weights to `spca::new_spca()` with the same data and
reference PCA. This puts all four fits on a common basis for comparison.

``` r
fits = list(
  cSPCA = cfit,
  zSPCA = new_spca(zou$weights, X = X, pca_obj = pc),
  rSPCA = new_spca(rsvd$weights, X = X, pca_obj = pc),
  tSPCA = new_spca(tp$weights, X = X, pca_obj = pc)
)
compare_spca(fits, plot_weights = FALSE)
#> Summary statistics
#>        C1.M1  C1.M2  C1.M3  C1.M4  C2.M1  C2.M2  C2.M3  C2.M4 
#> Vexp    50.0%  46.9%  47.4%  47.4%  21.6%  27.0%   2.3%  26.9%
#> Cvexp   50.0%  46.9%  47.4%  47.4%  71.6%  73.9%  49.7%  74.3%
#> Rvexp   95.1%  89.2%  90.1%  90.3%  95.9% 119.9%  10.3% 119.4%
#> Rcvexp  95.1%  89.2%  90.1%  90.3%  95.3%  98.4%  66.2%  99.0%
#> Card        4      4      4      4      6      6      6      6
#> abs_r    0.97   0.91   0.92   0.92   0.96   0.69   0.39   0.71
```

M1 to M4 follow the order of the fitted models in `fits`. Check the
`Card` row first. In this example, each method uses four variables for
the first component and six for the second. For the first two components
together, read `Rcvexp` under C2. The `abs_r` row shows how closely each
sparse component correlates with the corresponding PC, ignoring sign.

For example, TPower retains about 99% of the variance explained by the
first two PCs, yet its second component has an absolute correlation of
only 0.71 with PC2. The corresponding figures for cSPCA are 95% and
0.96. A good joint approximation can therefore coexist with quite
different individual components.

``` r
compare_spca(fits, contributions = FALSE, print_tables = FALSE,
             print_summary = FALSE)
```

<img src="man/figures/README-weights-1.png" alt="Weights selected by the four methods for each component"  />

### 5. Assess signal recovery

For simulated data, compare the fitted reconstruction with the known
signal. Setting `cumulative = FALSE` evaluates both components jointly.

``` r
evaluate_signal_recovery(fits$zSPCA, sim, cumulative = FALSE)
#> Signal recovery | spca | sample | all components 
#>  comps signal  noise purity   loss    pev    vaf
#>      2 0.9498 0.1978 0.9082 0.1222 0.7388 0.7064
```

Here, `signal` and `noise` report the fractions of available signal and
noise variance retained in the reconstruction. The sample `vaf` can
differ from the target supplied to the generator.

## Further information

See `?spcaMethods::generate_grouped_data`, `?spcaMethods::spca_zou` and
`?spca::compare_spca` for the available options. For reproducible
research, record the package versions and the seed used to generate the
data.

Report problems on
[GitHub](https://github.com/merolagio/spcaMethods/issues).

License: [AGPL-3](https://www.gnu.org/licenses/agpl-3.0.html).
