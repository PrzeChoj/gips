test_that("default hyperparameters give the same draws as explicit values", {
  draw <- function(...) withr::with_seed(23, sample_gips_precision(...))

  D <- diag(c(1, 2, 4))
  expect_identical(draw("()", D = D), draw("()", 3, D))
  expect_identical(draw("(1,3)", delta = 2.5), draw("(1,3)", 2.5, diag(3)))

  perm <- gips_perm("(1,2)", size = 4)
  expect_identical(draw(perm), draw(perm, 3, diag(4)))
})

test_that("the identity in cycle notation needs an explicit dimension", {
  expect_error(sample_gips_precision("()"), "size at least 2")
})

test_that("a three-cycle gives the two independent gamma eigenvalues", {
  delta <- 2.5
  D <- diag(c(1, 2, 4))
  D[1, 2] <- D[2, 1] <- 0.5
  P <- matrix(1 / 3, 3, 3)
  Q <- diag(3) - P
  expected <- withr::with_seed(23, {
    x <- rgamma(1, delta / 2, rate = sum(D * P) / 2)
    y <- rgamma(1, delta - 1, rate = sum(D * Q) / 2)
    x * P + y * Q
  })
  actual <- withr::with_seed(23, sample_gips_precision("(1,2,3)", delta, D))
  expect_equal(actual, expected)
})

test_that("a complex block preserves its imaginary entries under scaling", {
  perm <- gips_perm("(1,2,3)(4,5,6)", 6)
  U <- prepare_orthogonal_matrix(perm)
  # Upper Cholesky factor in the Fourier basis. The off-diagonal tile
  # in the complex block represents 0.25 + 0.5i.
  R <- diag(c(1, 2, 2, 2, 1, 1))
  R[1, 2] <- 0.75
  R[3:4, 5:6] <- matrix(c(0.25, 0.5, -0.5, 0.25), 2)
  D <- tcrossprod(U %*% t(R))
  standard <- withr::with_seed(19, sample_gips_precision(perm, 3.5, diag(6)))
  scaled <- withr::with_seed(19, sample_gips_precision(perm, 3.5, D))
  block <- crossprod(U, scaled %*% U)
  expect_equal(R %*% block %*% t(R), crossprod(U, standard %*% U))
  expect_gt(abs(block[4, 5]), 1e-8)
  sigma <- c(2, 3, 1, 5, 6, 4)
  expect_identical(scaled[sigma, sigma], scaled)
  expect_silent(chol(scaled))
})

test_that("a rank-one prior is rejected before sampling", {
  D <- matrix(c(2, 4, 4, 8), 2)
  expect_error(
    withr::with_seed(514, sample_gips_precision("()", D = D)),
    "positive-definite matrix"
  )
})

test_that("a numerically singular draw is reported", {
  expect_error(
    withr::with_seed(23, sample_gips_precision("(1,2,3)", 1 + 1e-10, diag(3))),
    "double precision"
  )
  # For this draw all entries can round to the same value even when chol()
  # succeeds on the resulting rank-one matrix.
  expect_error(
    withr::with_seed(140, sample_gips_precision("(1,2,3)", 1.01, diag(3))),
    "double precision"
  )
})

test_that("a non-finite draw reports the stage of the overflow", {
  expect_error(
    withr::with_seed(11, sample_gips_precision("()", 100, 1e-307 * diag(3))),
    "Non-finite result while reconstructing K"
  )
})

test_that("the eigenvalue check accepts well-conditioned draws at small scale", {
  ordinary <- withr::with_seed(11, sample_gips_precision("(1,2,3)", 3, diag(3)))
  tiny <- withr::with_seed(11, sample_gips_precision("(1,2,3)", 3, 1e300 * diag(3)))
  expect_equal(tiny * 1e300, ordinary)
})
