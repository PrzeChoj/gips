# Changelog

## gips 1.3.1.9000

#### Update to functions

- New
  [`sample_gips_precision()`](https://przechoj.github.io/gips/reference/sample_gips_precision.md)
  draws a precision matrix from the prior for a specified cyclic
  permutation group and hyperparameters `delta` and `D`.

#### Faster posterior probabilities

With `return_probabilities = TRUE`,
[`find_MAP()`](https://przechoj.github.io/gips/reference/find_MAP.md)
now selects a representative generator for each cyclic group one cycle
at a time, even for permutations of very large order. MH uses this
algorithm for all dimensions.

The table shows median times for the full MH run, including posterior
probabilities.

| permutation size      |     10 |     24 |     50 |
|-----------------------|-------:|-------:|-------:|
| Previous algorithm    | 0.56 s | 2.03 s | 8.84 s |
| New algorithm         | 0.30 s | 0.47 s | 0.89 s |
| Median paired speedup |  1.82× |  4.32× | 10.20× |

At `p = 24`, the median paired speedup for the probability calculation
alone was **32.0×**.

See [issue](https://github.com/PrzeChoj/gips/issues/131)
[\#131](https://github.com/PrzeChoj/gips/issues/131) for the R code to
reproduce the benchmark.

#### Bugfixes

- [`gips_perm()`](https://przechoj.github.io/gips/reference/gips_perm.md)
  now raises an error when `x` is already a `gips_perm` object, instead
  of silently returning a different permutation
  ([\#127](https://github.com/PrzeChoj/gips/issues/127)).
- Improved detection of numerically singular matrices and added warnings
  for ill-conditioned matrices in posterior calculations and
  likelihood-ratio tests. Fixed several issues with posterior
  comparisons, optimization continuation, numerical formatting, and
  plots.

## gips 1.3.1

CRAN release: 2026-11-08

#### Update to functions

- `find_MAP(return_probabilities = TRUE)` now normalizes posterior
  weights over distinct visited cyclic groups for MH instead of using
  visit frequencies. This is faster and more acurate. See
  ([\#120](https://github.com/PrzeChoj/gips/issues/120)).
- Improved performance of BF probability calculations and MH search.
- Input validation now requires exactly symmetric `S` and `D_matrix` and
  rejects `p <= 1`, incomplete permutations, invalid permutation sizes,
  and `NULL` entries in multi-sample `D_matrix`. Projection and
  decomposition helpers now also validate permutations.
- [`find_MAP()`](https://przechoj.github.io/gips/reference/find_MAP.md)
  now rejects further optimization when the last optimizer was BF,
  including after
  [`forget_perms()`](https://przechoj.github.io/gips/reference/forget_perms.md).
- `plot(type = "n0")` now uses a linear y-axis by default and supports
  all optimization histories. Logarithmic plots now correctly display
  values 1 and 2.

#### Bugfixes:

- Corrected the declared minimum R version to 4.0.0 to reflect existing
  code requirements and fixed compilation with C++11.
- Fixed duplicated boundary states when continuing MH, including after
  HC stages, and corrected MH acceptance rates to count only eligible
  proposals. [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) now report actual
  posterior evaluation counts.
- The likelihood-ratio test in
  [`summary()`](https://rdrr.io/r/base/summary.html) now requires at
  least `p` effective observations and preserves precision for very
  small p-values.
- Improved positive-definiteness checks and log-determinant calculations
  in [`logLik()`](https://rdrr.io/r/stats/logLik.html), likelihood-ratio
  tests, and posterior calculations. Summaries now distinguish
  insufficient observations from projected covariance matrices that are
  not numerically positive definite.
- Fixed posterior comparisons for small non-scalar `D_matrix` values,
  calculations for nearly scalar priors, and rejection of
  positive-definite priors with small eigenvalues.
- Fixed
  [`get_structure_constants()`](https://przechoj.github.io/gips/reference/get_structure_constants.md)
  for permutations with very large order (above 3e17)
  ([\#122](https://github.com/PrzeChoj/gips/issues/122)).
- Fixed swapped row and column labels in single-sample heatmaps; names
  on only one axis now label both axes.
  [`gips()`](https://przechoj.github.io/gips/reference/gips.md) warns
  when row and column names differ within a covariance matrix, including
  in multi-sample input.
- Posterior trajectory plots now report a clear error recommending the
  logarithmic scale when exponentiation overflows or all values
  underflow to zero.

## gips 1.3.0

CRAN release: 2026-07-26

#### Multi-sample support

[`gips()`](https://przechoj.github.io/gips/reference/gips.md) now
accepts a **list of covariance matrices** and a vector of sample sizes,
enabling Bayesian model selection with a shared permutation symmetry
across G independent groups:

``` r

g <- gips(list(S1, S2, S3), c(n1, n2, n3))
g_MAP <- find_MAP(g, optimizer = "BF")
```

Each group has its own covariance matrix `Sigma_g` and can have its own
prior hyperparameters `D_matrix_g` and `delta_g`, but all share the same
symmetry group Gamma. The MLE exists when `min(n_g) >= n0`. **All
existing single-sample usage is fully unchanged**.

## gips 1.2.4

#### Performance gain

[`project_matrix()`](https://przechoj.github.io/gips/reference/project_matrix.md)
is now implemented in C++ internally. Additionally, several internal
calculations used by
[`log_posteriori_of_gips()`](https://przechoj.github.io/gips/reference/log_posteriori_of_gips.md)
and `find_MAP(optimizer = "BF")` were optimized.

For Brute Force optimization:

| permutation size |      6 |      7 |       8 |        9 |         10 |
|------------------|-------:|-------:|--------:|---------:|-----------:|
| v1.2.3           | 1.26 s | 4.06 s | 30.19 s | 4.35 min | 1 h 46 min |
| v1.2.4           | 0.52 s | 1.89 s | 10.34 s | 1.21 min |  12.14 min |

For
[`log_posteriori_of_gips()`](https://przechoj.github.io/gips/reference/log_posteriori_of_gips.md)
evaluated on 1000 random permutations of a given size:

| permutation size |     30 |     50 |     100 |     200 |      300 |
|------------------|-------:|-------:|--------:|--------:|---------:|
| v1.2.3           | 2.31 s | 2.31 s | 11.70 s | 46.49 s | 110.17 s |
| v1.2.4           | 0.84 s | 1.26 s |  3.24 s | 15.73 s |  39.47 s |

The above tables are based on the code from [Pull
Request](https://github.com/PrzeChoj/gips/pull/99#issuecomment-4847288063)
[\#99](https://github.com/PrzeChoj/gips/issues/99).

#### Update to functions

- [`find_MAP()`](https://przechoj.github.io/gips/reference/find_MAP.md)
  now uses its precomputed cyclic-subgroup generators for
  `optimizer = "BF"` through `perm_size = 10`; Brute Force is the
  default through this size.
- Added caching for `find_MAP(optimizer = "MH")` to store computed
  values. This reduces computation time for the Markov chain,
  particularly when the acceptance rate is low.
- Improved `find_MAP(optimizer = "MH")` with a forced move mechanism:
  when the cache is full (all neighbors have been evaluated), the
  algorithm now makes a probabilistic move based on the cached values
  instead of exiting early, which improves exploration of the
  permutation space. See
  [\#115](https://github.com/PrzeChoj/gips/issues/115).
- [`plot.gips()`](https://przechoj.github.io/gips/reference/plot.gips.md)
  now uses `ggplot2` for all plot types.
- `plot.gips(type = "all", "best", "both", or "n0")` is now much faster
  for large iteration counts.
- [`project_matrix()`](https://przechoj.github.io/gips/reference/project_matrix.md):
  The `precomputed_equal_indices` parameter is no longer used and will
  be removed in v1.4.0.

#### Bugfixes:

- Documentation improvements: grammar and style corrections in roxygen
  comments, vignettes, and error messages.
- `plot.gips(type = "n0")` works properly after multiple optimizations.
  See [\#114](https://github.com/PrzeChoj/gips/issues/114).

## gips 1.2.3

CRAN release: 2025-03-18

#### Performance gain

There was a significant speed improvement in
[`get_structure_constants()`](https://przechoj.github.io/gips/reference/get_structure_constants.md),
which is used internally by posterior calculations. For 1000 random
permutations of a given size:

| permutation size |     30 |     50 |    100 |    200 |     300 |
|------------------|-------:|-------:|-------:|-------:|--------:|
| v1.2.2           | 0.09 s | 0.10 s | 0.25 s |  ~10 s |   ~25 s |
| v1.2.3           | 0.07 s | 0.08 s | 0.10 s | 0.17 s | ~0.20 s |

This change consequently improved
[`log_posteriori_of_gips()`](https://przechoj.github.io/gips/reference/log_posteriori_of_gips.md).
For 1000 random permutations of a given size:

| permutation size |     30 |     50 |    100 |     200 |      300 |
|------------------|-------:|-------:|-------:|--------:|---------:|
| v1.2.2           | 1.50 s | 2.49 s | 7.08 s | 55.25 s | 169.77 s |
| v1.2.3           | 1.29 s | 2.24 s | 6.84 s | 31.73 s |  85.10 s |

#### Update to functions

- [`plot.gips()`](https://przechoj.github.io/gips/reference/plot.gips.md)
  can get `type = "n0"`, which will plot the change of `n0` along the
  “MH” optimization. Handy for deciding of burn-in time;
- `find_MAP(optimizer = "MH")` tracks the `n0` along the optimization;
- [`summary.gips()`](https://przechoj.github.io/gips/reference/summary.gips.md)
  calculates Likelihood-Ratio test.

## gips 1.2.2

#### Bugfixes:

- [`logLik.gips()`](https://przechoj.github.io/gips/reference/logLik.gips.md)
  will return an object of class `logLik`;
- Better Vignettes titles.

## gips 1.2.1

CRAN release: 2023-08-12

#### Bugfix:

- One test on alternative BLAS/LAPACK has an alternative check for a
  singular matrix. Found by CRAN’s ATLAS test.

## gips 1.2.0

CRAN release: 2023-08-07

#### New functions

- [`BIC.gips()`](https://przechoj.github.io/gips/reference/AIC.gips.md)
- [`AIC.gips()`](https://przechoj.github.io/gips/reference/AIC.gips.md)
- [`logLik.gips()`](https://przechoj.github.io/gips/reference/logLik.gips.md)
- [`as.character.gips()`](https://przechoj.github.io/gips/reference/as.character.gips.md)

#### Update to functions

- [`gips()`](https://przechoj.github.io/gips/reference/gips.md) has a
  new default `D_matrix = mean(diag(S)) * diag(p)`;
- [`summary.gips()`](https://przechoj.github.io/gips/reference/summary.gips.md)
  calculates `AIC`, `BIC`, and `n_parameters` (number of free parameters
  in the covariance matrix);
- [`get_probabilities_from_gips()`](https://przechoj.github.io/gips/reference/get_probabilities_from_gips.md)
  will return a sorted vector;
- [`compare_posteriories_of_perms()`](https://przechoj.github.io/gips/reference/compare_posteriories_of_perms.md)
  and
  [`compare_log_posteriories_of_perms()`](https://przechoj.github.io/gips/reference/compare_posteriories_of_perms.md)
  have a new parameter `digits`;
- Everywhere a permutation was expected, the `gips` object can now be
  passed and interpreted as a permutation. Those are:
  - `perm` in
    [`gips()`](https://przechoj.github.io/gips/reference/gips.md),
    [`project_matrix()`](https://przechoj.github.io/gips/reference/project_matrix.md),
    [`prepare_orthogonal_matrix()`](https://przechoj.github.io/gips/reference/prepare_orthogonal_matrix.md),
    [`get_structure_constants()`](https://przechoj.github.io/gips/reference/get_structure_constants.md),
    [`calculate_gamma_function()`](https://przechoj.github.io/gips/reference/calculate_gamma_function.md);
  - `perm1` and `perm2` in
    [`compare_posteriories_of_perms()`](https://przechoj.github.io/gips/reference/compare_posteriories_of_perms.md),
    [`compare_log_posteriories_of_perms()`](https://przechoj.github.io/gips/reference/compare_posteriories_of_perms.md);
  - `x` in
    [`gips_perm()`](https://przechoj.github.io/gips/reference/gips_perm.md);
- [`plot.gips()`](https://przechoj.github.io/gips/reference/plot.gips.md)
  can get `type = "MLE"`, which is an alias for `type = "heatmap"`;
- `find_MAP(optimizer = "BF")` is 3 times faster;
- `find_MAP(optimizer = "BF")` is default for `perm_size <= 9`.

#### Bugfixes:

- Sometimes, `post_probabilities` underflows to 0. This is appropriately
  validated now;
- `NaN`s should not occur in
  [`find_MAP()`](https://przechoj.github.io/gips/reference/find_MAP.md)
  for `D_matrix <- diag(ncol(S)) * d` when `1000 < d < 1e300`;
- When `NaN`s do occur in
  [`find_MAP()`](https://przechoj.github.io/gips/reference/find_MAP.md),
  they will throw an error (used to show a warning);
- `Inf` better handled in
  [`print.gips()`](https://przechoj.github.io/gips/reference/print.gips.md);
- `print.*()` functions will print `\n` in the end;
- Slightly different punctuation in
  [`print.gips()`](https://przechoj.github.io/gips/reference/print.gips.md);
- Tremendous vignettes and documentation improvements;
- Proper testing of examples;
- `delta` parameter of
  [`gips()`](https://przechoj.github.io/gips/reference/gips.md) has to
  be bigger than `1`. We used to restrict it to bigger than `2`;
- [`project_matrix()`](https://przechoj.github.io/gips/reference/project_matrix.md)
  shows a warning when the non-positive-semi-definite matrix is passed
  as an `S` argument;
- [`project_matrix()`](https://przechoj.github.io/gips/reference/project_matrix.md)
  preserves [`colnames()`](https://rdrr.io/r/base/colnames.html) and
  [`rownames()`](https://rdrr.io/r/base/colnames.html) of a matrix;
- `D_matrix` is checked for containing any `NaN` or `Inf` values;
- Absurdly long structure constants vectors may overflow an `integer`.
  Now we use `double`;
- [`compare_log_posteriories_of_perms()`](https://przechoj.github.io/gips/reference/compare_posteriories_of_perms.md)
  and
  [`compare_posteriories_of_perms()`](https://przechoj.github.io/gips/reference/compare_posteriories_of_perms.md)
  show an error when given two incomparable `gips` objects (with
  different parameters).

## gips 1.0.0

CRAN release: 2022-10-13

- This is the first release of gips.
