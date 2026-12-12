test_that("log_posteriori_of_gips returns proper values", {
  # The value of log_posteriori_of_gips on matrix should the same as the projection of the matrix
  # and S2 == pi_c(S1)
  c_perm <- permutations::as.cycle(permutations::as.word(c(2, 1)))
  id_perm <- permutations::id

  S1 <- matrix(c(1, 0.5, 0.5, 2), nrow = 2, byrow = TRUE) / 100
  S2 <- matrix(c(1.5, 0.5, 0.5, 1.5), nrow = 2, byrow = TRUE) / 100

  D_matrix <- diag(nrow = 2)

  expect_equal(
    log_posteriori_of_gips(gips(S1, 100,
      perm = c_perm, D_matrix = D_matrix,
      was_mean_estimated = FALSE
    )),
    log_posteriori_of_gips(gips(S2, 100,
      perm = c_perm, D_matrix = D_matrix,
      was_mean_estimated = FALSE
    ))
  )

  # Those values were calculated by hand:

  expect_equal(
    exp(log_posteriori_of_gips(gips(S1 * 2, 100,
      perm = c_perm,
      D_matrix = D_matrix * 2, was_mean_estimated = FALSE
    ))),
    6^(-103 / 2) * gamma(103 / 2) * gamma(103 / 2) / (pi / 4)
  )
  expect_equal(
    exp(log_posteriori_of_gips(gips(S1 * 2, 100,
      perm = id_perm,
      D_matrix = D_matrix * 2, was_mean_estimated = FALSE
    ))),
    (23 / 4)^(-52) * gamma(52) * gamma(51.5) * sqrt(2 * pi) / (pi / sqrt(2))
  )
  expect_equal(
    exp(log_posteriori_of_gips(gips(S2 * 2, 100,
      perm = id_perm,
      D_matrix = D_matrix * 2, was_mean_estimated = FALSE
    ))),
    6^(-52) * gamma(52) * gamma(51.5) * sqrt(2 * pi) / (pi / sqrt(2))
  )
})

test_that("the log posterior handles integer inputs whose product exceeds the integer range", {
  S <- diag(c(50000L, 40000L))
  integer_model <- gips(S, 50000L, was_mean_estimated = FALSE)
  double_model <- gips(S, 50000, was_mean_estimated = FALSE)

  log_weight <- log_posteriori_of_gips(integer_model)
  expect_true(is.finite(log_weight))
  expect_identical(log_weight, log_posteriori_of_gips(double_model))
})

test_that("the log posterior is finite at the first double above delta = 1", {
  delta <- 1 + .Machine$double.eps
  g <- gips(diag(6), 12, perm = "(1,2,3)(4,5,6)", delta = delta)

  # With n_eff = 11, the prior Gamma arguments are delta/2 and (delta+1)/2
  # in the real block, and delta-1 and delta in the complex block.
  expect_silent(log_weight <- log_posteriori_of_gips(g))
  expect_equal(log_weight, -77.87617116644986, tolerance = 1e-12)
})

test_that("log_posteriori_of_gips matches the p=5 closed-form integral ratio", {
  # Chojecki et al., "A new class of colored Gaussian graphical models with
  # explicit normalizing constants", arXiv:2601.16945.
  # EJS_2026.pdf, p. 65, equations (35)-(36):
  # I(delta + n, D + U) / I(delta, D) = 5^(-5/2).
  # This checks the full normalizing-constant ratio, not just its Gamma part.
  Z <- rbind(
    c(1, 1, 1, 1, 1),
    c(1, -1, 1, -1, 0)
  )
  n <- nrow(Z)
  g <- gips(
    S = crossprod(Z) / n,
    number_of_observations = n,
    delta = 3,
    D_matrix = diag(5),
    was_mean_estimated = FALSE,
    perm = "(1,2,3,4)(5)"
  )

  expect_equal(log_posteriori_of_gips(g), -5 / 2 * log(5), tolerance = 1e-12)
})

test_that("posterior ratios with a non-scalar prior are invariant to common scaling", {
  S <- diag(c(1, 2.4))
  priors <- list(
    unequal_diagonal = diag(c(1, 2)),
    off_diagonal = matrix(c(2, 0.5, 0.5, 1), nrow = 2)
  )
  log_ratio <- function(S, D) {
    log_weights <- vapply(c("()", "(1,2)"), function(perm) {
      g <- gips(S, 20, D_matrix = D, perm = perm, was_mean_estimated = TRUE)
      log_posteriori_of_gips(g)
    }, numeric(1))
    unname(log_weights[1] - log_weights[2])
  }

  for (D in priors) {
    reference <- log_ratio(S, D)
    for (scale in c(1e-8, 1e-6, 1e6, 1e8)) {
      expect_equal(
        log_ratio(S * scale, D * scale), reference,
        tolerance = 1e-10, info = paste("scale =", scale)
      )
    }
  }
})

test_that("the scalar-prior shortcut agrees with the general calculation", {
  # Force the general path in a local copy without changing the namespace.
  general_phi_part <- calculate_phi_part
  environment(general_phi_part) <- list2env(
    list(is_scalar_identity_matrix = function(...) FALSE),
    parent = environment(calculate_phi_part)
  )
  perm <- gips_perm("(1,2,3,4)(5)", 5)
  constants <- get_structure_constants(perm)
  Z <- rbind(c(1, 1, 1, 1, 1), c(1, -1, 1, -1, 0))

  for (scale in c(1e-8, 1, 1e8)) {
    U <- crossprod(Z) * scale
    D <- diag(5) * scale
    expect_equal(
      calculate_phi_part(perm, 2, U, 3, D, constants),
      general_phi_part(perm, 2, U, 3, D, constants),
      tolerance = 1e-12, info = paste("scale =", scale)
    )
  }
})

test_that("nearly scalar priors retain their full posterior contribution", {
  general_phi_part <- calculate_phi_part
  environment(general_phi_part) <- list2env(
    list(is_scalar_identity_matrix = function(...) FALSE),
    parent = environment(calculate_phi_part)
  )
  perm <- gips_perm("(1,2,3,4)(5)", 5)
  constants <- get_structure_constants(perm)
  n <- 1000

  for (scale in c(1e-6, 1, 1e6)) {
    U <- n * diag(5) * scale
    D <- diag(c(1, 1, 1, 1, 1 + 8e-7)) * scale
    actual <- calculate_phi_part(perm, n, U, 3, D, constants)
    expected <- general_phi_part(perm, n, U, 3, D, constants)

    # Check absolute error: the large log values would hide this difference
    # under a relative tolerance.
    expect_equal(actual - expected, 0, tolerance = 1e-10,
                 info = paste("scale =", scale))
  }
})

test_that("log_posteriori_of_perm returns proper values", {
  S1 <- matrix(c(1, 0.5, 0.5, 2), nrow = 2, byrow = TRUE) / 100

  expect_silent(log_posteriori_of_perm(
    perm_proposal = "(1,2)", S = S1,
    number_of_observations = 100,
    3, D_matrix = NULL
  ))
})

test_that("log_posteriori_of_gips has the desired property", {
  # Example from the paper chapter 5
  # This test is randomized.
  # It is mathematically possible the Z variables will be drawn such that
  # the test fails. However, it is highly unlikely.
  # See ISSUE#9 for discussion.

  id_perm <- permutations::id

  p <- 10
  n <- 20

  mu <- numeric(p)
  sigma_matrix <- matrix(numeric(p * p), nrow = p)
  for (i in 1:p) {
    for (j in 1:p) {
      sigma_matrix[i, j] <- 1 - min(abs(i - j), p - abs(i - j)) / p
    }
    sigma_matrix[i, i] <- 1 + 1 / p
  }

  Z <- MASS::mvrnorm(n, mu = mu, Sigma = sigma_matrix)
  S <- crossprod(Z) / n

  actual_permutation <- permutations::as.cycle(permutations::as.word(c(2:p, 1)))

  actual_permutation_function_value <- log_posteriori_of_gips(gips(S, n, perm = actual_permutation, was_mean_estimated = FALSE))
  another_permutation_function_value <- log_posteriori_of_gips(gips(S, n, perm = id_perm, was_mean_estimated = FALSE))

  # We want the posteriori to have a bigger value for the real permutation than for the another
  expect_gt(
    actual_permutation_function_value,
    another_permutation_function_value
  )
})

test_that("calculate phi_part returns proper values", {
  gips_example_perm <- gips_perm(example_perm, 6)
  D_matrix <- matrix(c(
    10, 1, 1, 2, 2, 3,
    1, 10, 1, 2, 2, 3,
    1, 1, 10, 2, 2, 3,
    2, 2, 2, 12, 4, 5,
    2, 2, 2, 4, 12, 5,
    3, 3, 3, 5, 5, 14
  ), byrow = TRUE, ncol = 6) * 2
  delta <- 3
  n <- 1
  U_matrix <- diag(6) * 2
  structure_constants <- get_structure_constants(gips_example_perm)
  expected_phi_part <- log(2206^(-3) * 100^(-3 / 2) * 9^(-2)) - log(1680^(-5 / 2) * 81^(-1) * 8^(-3 / 2))

  expect_equal(
    calculate_phi_part(
      gips_example_perm, n, U_matrix, delta, D_matrix,
      structure_constants
    ),
    expected_phi_part
  )
})

test_that("calculate_block_determinants returns proper values", {
  block_diagonal_matrix <- matrix(c(
    2, 1, 0, 0, 0,
    1, 2, 0, 0, 0,
    0, 0, 2, 0, 0,
    0, 0, 0, 5, 0,
    0, 0, 0, 0, 0.2
  ), byrow = TRUE, ncol = 5)

  expect_equal(
    exp(calculate_log_determinants_of_block_matrices(
      block_diagonal_matrix,
      c(2, 3, 5)
    )),
    c(3, 2, 1)
  )
})

test_that("block log-determinants reject non-positive-definite later blocks", {
  for (diagonal in list(c(1, 0), c(1, -1e-8), c(-1e-8, -1e-8))) {
    # The last case has a positive determinant despite not being positive definite.
    expect_error(
      calculate_log_determinants_of_block_matrices(
        diag(c(2, diagonal)), c(1, 3)
      ),
      "Block 2 of the supplied matrix",
      class = "not_positive_definite_block"
    )
  }
})

test_that("block log-determinants accept small positive eigenvalues", {
  expect_equal(
    calculate_log_determinants_of_block_matrices(
      diag(c(2, 1, 1e-12)), c(1, 3)
    ),
    c(log(2), log(1e-12))
  )
})

test_that("posterior calculation rejects non-positive-definite D + U", {
  # S passes PSD tolerance, but this small prior cannot offset its negative part.
  g <- gips(
    diag(c(1, -1e-8)), 10, D_matrix = 1e-10 * diag(2),
    was_mean_estimated = FALSE
  )
  expect_error(
    log_posteriori_of_gips(g),
    "projected \\(D \\+ U\\) / 2",
    class = "not_positive_definite_block"
  )
})

test_that("posterior calculation allows singular S with a positive definite prior", {
  g <- gips(
    diag(c(1, 0)), 10, D_matrix = diag(2), was_mean_estimated = FALSE
  )
  expect_true(is.finite(log_posteriori_of_gips(g)))
})

test_that("ill-conditioned D + U triggers one warning per posterior calculation", {
  S <- matrix(1, 3, 3)
  g <- gips(S, 100000, D_matrix = 1e-8 * diag(3), perm = "(123)")
  cls <- "gips_ill_conditioned_posterior"

  # The numerical discrepancy between generators depends on the BLAS.
  expect_warning(value <- log_posteriori_of_gips(g), class = cls)
  expect_true(is.finite(value))
  for (compare in list(compare_log_posteriories_of_perms, compare_posteriories_of_perms)) {
    expect_silent(expect_warning(compare(g, "(132)", print_output = FALSE), class = cls))
  }
  expect_silent(expect_warning(expect_output(print(g)), class = cls))
  expect_silent(log_posteriori_of_gips(gips(S, 100000)))
})

test_that("the conditioning check uses the effective sample size", {
  S <- diag(c(1, 0))
  D <- 1.5 * sqrt(.Machine$double.eps) * diag(2)
  # rcond(D + n_eff * S) crosses the threshold between n_eff = 1 and 2.
  expect_silent(log_posteriori_of_gips(gips(S, 2, D_matrix = D)))
  expect_warning(
    compare_log_posteriories_of_perms(
      "()", "(12)", S, 2L, D_matrix = D, was_mean_estimated = FALSE, print_output = FALSE
    ),
    class = "gips_ill_conditioned_posterior"
  )
})

test_that("extreme scales alone do not trigger the posterior warning", {
  small <- .Machine$double.xmin * diag(3)
  large <- 1e308 * matrix(c(1, 0.8, 0.8, 1), 2)
  for (S in list(small, large)) {
    D <- 0.1 * diag(diag(S))
    expect_silent(warn_if_ill_conditioned_posterior(S, 1, D))
  }
})

test_that("compare_posteriories_of_perms properly calculates", {
  gips_example_perm <- gips_perm(example_perm, 6)
  gips_example_perm2 <- gips_perm(example_perm2, 6)
  gips_id <- gips_perm("()", 6)

  g <- gips(matrix_invariant_by_example_perm, 14, perm = gips_example_perm, D_matrix = diag(1, 6))
  g2 <- gips(matrix_invariant_by_example_perm, 14, perm = gips_example_perm2, D_matrix = diag(1, 6))

  expect_equal(
    compare_log_posteriories_of_perms(g, example_perm, print_output = FALSE),
    0
  )
  expect_equal(
    compare_posteriories_of_perms(g, example_perm, print_output = FALSE),
    1
  )
  expect_equal(
    compare_posteriories_of_perms(g, gips_example_perm, print_output = FALSE),
    1
  )

  expect_equal(
    compare_posteriories_of_perms(g2, g, print_output = FALSE),
    94914.44395167663
  )
  expect_equal(
    compare_posteriories_of_perms(gips_example_perm2, g, print_output = FALSE),
    94914.44395167663
  )

  expect_equal(
    expect_output(
      compare_posteriories_of_perms(g, g2, print_output = TRUE),
      "times more likely than the \\(1,2,3,4,5\\) permutation\\.\\nThat means, the second permutation is more likely\\."
    ),
    1 / 94914.44395167663
  )
  expect_equal(
    expect_output(
      compare_log_posteriories_of_perms(g, g2, print_output = TRUE),
      "times more likely than the \\(1,2,3,4,5\\) permutation\\.\\nThat means, the second permutation is more likely\\."
    ),
    -log(94914.44395167663)
  )

  expect_equal(
    compare_posteriories_of_perms(g, print_output = FALSE),
    compare_posteriories_of_perms(g, gips_id, print_output = FALSE)
  )

  expect_output(compare_posteriories_of_perms(g2, "(34)"))
  expect_output(compare_posteriories_of_perms("(34)", g2))

  g3 <- gips(matrix_invariant_by_example_perm, 14, perm = "(1234)", D_matrix = diag(1, 6))
  expect_output(compare_posteriories_of_perms(g, g3, print_output = TRUE),
    regexp = "is 1\\.693 times"
  ) # 3 numbers after decimal
  expect_output(
    compare_posteriories_of_perms(g, g3,
      print_output = TRUE,
      digits = 5
    ),
    regexp = "is 1\\.69318 times"
  ) # 5 numbers after decimal
  expect_output(
    compare_posteriories_of_perms(g, g3,
      print_output = TRUE,
      digits = 0
    ),
    regexp = "is 2 times"
  ) # 0 numbers after decimal
  expect_output(
    compare_posteriories_of_perms(g, g3,
      print_output = TRUE,
      digits = +Inf
    ),
    regexp = "is 1\\.69317733127"
  ) # a lot numbers after decimal
  expect_output(
    compare_posteriories_of_perms(g2, g,
      print_output = TRUE,
      digits = -3
    ),
    regexp = "is 95000 times"
  ) # round on the lest of decimal


  expect_output(compare_log_posteriories_of_perms(g, g3, print_output = TRUE),
    regexp = "is exp\\(0\\.527\\) times"
  ) # 3 numbers after decimal
  expect_output(
    compare_log_posteriories_of_perms(g, g3,
      print_output = TRUE,
      digits = 5
    ),
    regexp = "is exp\\(0\\.52661\\) times"
  ) # 5 numbers after decimal
  expect_output(
    compare_log_posteriories_of_perms(g, g3,
      print_output = TRUE,
      digits = 0
    ),
    regexp = "is exp\\(1\\) times"
  ) # 0 numbers after decimal
  expect_output(
    compare_log_posteriories_of_perms(g, g3,
      print_output = TRUE,
      digits = +Inf
    ),
    regexp = "is exp\\(0\\.52660684147"
  ) # a lot numbers after decimal
  expect_output(
    compare_log_posteriories_of_perms(g2, g,
      print_output = TRUE,
      digits = -1
    ),
    regexp = "is exp\\(10\\) times"
  ) # round on the lest of decimal

  # mean was not estimated
  g4 <- gips(matrix_invariant_by_example_perm, 14, perm = "(1234)", was_mean_estimated = FALSE)
  expect_equal(compare_posteriories_of_perms("(1243)", g4, print_output = FALSE), 1)
})

test_that("compare_log_posteriories_of_perms validates standalone arguments", {
  S <- diag(1.1, 4)

  S_error <- rlang::catch_cnd(compare_log_posteriories_of_perms(
    "()", "(1,2)", S = NULL, number_of_observations = 13,
    print_output = FALSE
  ))
  expect_match(conditionMessage(S_error), "`S` must be a matrix", fixed = TRUE)

  n_error <- rlang::catch_cnd(compare_log_posteriories_of_perms(
    "()", "(1,2)", S = S, number_of_observations = list(13),
    print_output = FALSE
  ))
  expect_match(conditionMessage(n_error), "`number_of_observations` must be a single whole number", fixed = TRUE)
  expect_match(conditionMessage(n_error), "type `list`", fixed = TRUE)

  D_error <- rlang::catch_cnd(compare_log_posteriories_of_perms(
    "()", "(1,2)", S = S, number_of_observations = 13,
    D_matrix = diag(3), print_output = FALSE
  ))
  expect_match(conditionMessage(D_error), "same shape", fixed = TRUE)

  mean_error <- rlang::catch_cnd(compare_log_posteriories_of_perms(
    "()", "(1,2)", S = S, number_of_observations = 13,
    was_mean_estimated = "TRUE", print_output = FALSE
  ))
  expect_match(conditionMessage(mean_error), "`was_mean_estimated` must be a logic value", fixed = TRUE)

  n_with_mean_error <- rlang::catch_cnd(compare_log_posteriories_of_perms(
    "()", "(1,2)", S = S, number_of_observations = 1,
    was_mean_estimated = TRUE, print_output = FALSE
  ))
  expect_match(conditionMessage(n_with_mean_error), "`number_of_observations` must be at least 2", fixed = TRUE)

  perm2_error <- rlang::catch_cnd(compare_log_posteriories_of_perms(
    "()", gips_perm("(1,2,3,4)", 5), S = S,
    number_of_observations = 13, print_output = FALSE
  ))
  expect_match(conditionMessage(perm2_error), "`perm2` must have the `size` attribute", fixed = TRUE)
})

test_that("compare_posteriories_of_perms refuse to compare different parameters", {
  g1 <- gips(matrix_invariant_by_example_perm, 14, perm = "(1234)", D_matrix = diag(4, 6), delta = 3)
  g2 <- gips(matrix_invariant_by_example_perm, 14, perm = "(1243)", D_matrix = diag(1, 6), delta = 3)
  g3 <- gips(matrix_invariant_by_example_perm, 14, perm = "(1256)", D_matrix = diag(1, 6), delta = 10)

  expect_error(compare_posteriories_of_perms(g1, g2), class = "different_parameters")
  expect_error(compare_posteriories_of_perms(g1, g3), class = "different_parameters")
  expect_error(compare_posteriories_of_perms(g2, g3), class = "different_parameters")

  g4 <- gips(matrix_invariant_by_example_perm[1:5, 1:5], 14, perm = "(1235)", D_matrix = diag(1, 5), delta = 10)
  expect_error(compare_posteriories_of_perms(g2, g4), class = "different_parameters")

  matrix_invariant_by_example_perm2 <- matrix_invariant_by_example_perm
  matrix_invariant_by_example_perm2[1, 1] <- 70
  g5 <- gips(matrix_invariant_by_example_perm2, 14, perm = "(1235)", D_matrix = diag(1, 6), delta = 10)
  expect_error(compare_posteriories_of_perms(g4, g5), class = "different_parameters")

  g6 <- gips(matrix_invariant_by_example_perm2, 140, perm = "(1235)", D_matrix = diag(1, 6), delta = 10)
  expect_error(compare_posteriories_of_perms(g5, g6), class = "different_parameters")

  g7 <- gips(matrix_invariant_by_example_perm2, 140, perm = "(1235)", D_matrix = diag(1, 6), delta = 10, was_mean_estimated = FALSE)
  expect_error(compare_posteriories_of_perms(g6, g7), class = "different_parameters")
})

test_that("posterior comparisons reject small differences in delta and sample sizes", {
  expect_mismatch <- function(a, b) {
    for (compare in list(compare_log_posteriories_of_perms, compare_posteriories_of_perms)) {
      expect_error(compare(a, b, print_output = FALSE), class = "different_parameters")
      expect_error(compare(b, a, print_output = FALSE), class = "different_parameters")
    }
  }

  S <- diag(4)
  expect_mismatch(
    gips(S, 300, delta = 1 + 1e-8),
    gips(S, 300, delta = 1 + 1e-14, perm = "(1234)")
  )
  expect_mismatch(gips(S, 1e8), gips(S, 1e8 + 1, perm = "(1234)"))

  Ss <- list(S, S)
  expect_mismatch(
    gips(Ss, c(10, 300), delta = c(3, 1 + 1e-8)),
    gips(Ss, c(10, 300), delta = c(3, 1 + 1e-14), perm = "(1234)")
  )
  expect_mismatch(gips(Ss, c(10, 1e8)), gips(Ss, c(10, 1e8 + 1), perm = "(1234)"))
})

test_that("posterior comparisons accept the same delta close to one", {
  a <- gips(diag(4), 300, delta = 1 + 1e-14)
  b <- gips(diag(4), 300, delta = 1 + 1e-14, perm = "(1234)")
  log_ratio <- compare_log_posteriories_of_perms(a, b, print_output = FALSE)
  expect_true(is.finite(log_ratio))
  expect_equal(compare_log_posteriories_of_perms(b, a, print_output = FALSE), -log_ratio)
})

test_that("compare_posteriories_of_perms accepts equivalent numeric parameter types", {
  S <- matrix(c(1, 0.2, 0.2, 1.5), nrow = 2)

  g_n_integer <- gips(S, 10L, delta = 3, perm = "(1,2)")
  g_n_double <- gips(S, 10, delta = 3, perm = "()")
  expect_no_error(compare_log_posteriories_of_perms(
    g_n_integer, g_n_double, print_output = FALSE
  ))

  g_delta_integer <- gips(S, 10, delta = 3L, perm = "(1,2)")
  g_delta_double <- gips(S, 10, delta = 3, perm = "()")
  expect_no_error(compare_log_posteriories_of_perms(
    g_delta_integer, g_delta_double, print_output = FALSE
  ))
})
