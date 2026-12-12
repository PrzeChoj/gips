test_that("orthogonal matrix fulfills condition from example 6", {
  example_basis <- diag(6)
  gips_example_perm <- gips_perm(example_perm, 6)

  U_Gamma <- prepare_orthogonal_matrix(gips_example_perm, example_basis)
  tested_matrix <- t(U_Gamma) %*% matrix_invariant_by_example_perm %*% U_Gamma
  tested_elements <- tested_matrix
  tested_elements[1:3, 1:3] <- 0
  tested_elements[4, 4] <- 0
  tested_elements[5, 5] <- 0
  tested_elements[6, 6] <- 0
  expect_equal(
    tested_elements,
    matrix(rep(0, 6 * 6), ncol = 6)
  )
  expect_true(isSymmetric(tested_matrix[1:3, 1:3]))
  expect_equal(tested_matrix[4, 4], tested_matrix[5, 5])
})

test_that("prepare_orthogonal_matrix works for example", {
  example_orth_matrix <- matrix(c(
    rep(1 / sqrt(3), 3), rep(0, 3),
    rep(0, 3), rep(1 / sqrt(2), 2), 0,
    rep(0, 5), 1,
    sqrt(2 / 3), rep(-sqrt(1 / 6), 2), rep(0, 3),
    0, 1 / sqrt(2), -1 / sqrt(2), rep(0, 3),
    rep(0, 3), 1 / sqrt(2), -1 / sqrt(2), 0
  ), nrow = 6)
  example_basis <- diag(6)

  gips_example_perm <- gips_perm(example_perm, 6)
  expect_equal(
    prepare_orthogonal_matrix(gips_example_perm, example_basis),
    example_orth_matrix
  )
})

test_that("get_v_matrix_for_subcycle works for 3-length cycle", {
  example_v_object <- list(
    matrix(c(
      rep(1 / sqrt(3), 3), rep(0, 3),
      sqrt(2 / 3), rep(-sqrt(1 / 6), 2), rep(0, 3),
      0, 1 / sqrt(2), -1 / sqrt(2), rep(0, 3)
    ), nrow = 6),
    matrix(c(
      rep(0, 3), 1 / sqrt(2), 1 / sqrt(2), 0,
      rep(0, 3), 1 / sqrt(2), -1 / sqrt(2), 0
    ), nrow = 6),
    matrix(c(rep(0, 5), 1), nrow = 6)
  )
  example_basis <- diag(6)

  expect_equal(
    get_v_matrix_for_subcycle(
      1:3,
      example_basis
    ),
    example_v_object[[1]]
  )
})

test_that("get_v_matrix_for_subcycle works for 2-length cycle", {
  example_v_object <- list(
    matrix(c(
      rep(1 / sqrt(3), 3), rep(0, 3),
      sqrt(2 / 3), rep(-sqrt(1 / 6), 2), rep(0, 3),
      0, 1 / sqrt(2), -1 / sqrt(2), rep(0, 3)
    ), nrow = 6),
    matrix(c(
      rep(0, 3), 1 / sqrt(2), 1 / sqrt(2), 0,
      rep(0, 3), 1 / sqrt(2), -1 / sqrt(2), 0
    ), nrow = 6),
    matrix(c(rep(0, 5), 1), nrow = 6)
  )
  example_basis <- diag(6)

  expect_equal(
    get_v_matrix_for_subcycle(
      4:5,
      example_basis
    ),
    example_v_object[[2]]
  )
})

test_that("get_v_matrix_for_subcycle works for identity", {
  example_v_object <- list(
    matrix(c(
      rep(1 / sqrt(3), 3), rep(0, 3),
      sqrt(2 / 3), rep(-sqrt(1 / 6), 2), rep(0, 3),
      0, 1 / sqrt(2), -1 / sqrt(2), rep(0, 3)
    ), nrow = 6),
    matrix(c(
      rep(0, 3), 1 / sqrt(2), 1 / sqrt(2), 0,
      rep(0, 3), 1 / sqrt(2), -1 / sqrt(2), 0
    ), nrow = 6),
    matrix(c(rep(0, 5), 1), nrow = 6)
  )
  example_basis <- diag(6)

  expect_equal(
    get_v_matrix_for_subcycle(
      6,
      example_basis
    ),
    example_v_object[[3]]
  )
})

test_that("arrange_v_object works for example", {
  example_v_object <- list(
    matrix(c(
      rep(1 / sqrt(3), 3), rep(0, 3),
      sqrt(2 / 3), rep(-sqrt(1 / 6), 2), rep(0, 3),
      0, 1 / sqrt(2), -1 / sqrt(2), rep(0, 3)
    ), nrow = 6),
    matrix(c(
      rep(0, 3), 1 / sqrt(2), 1 / sqrt(2), 0,
      rep(0, 3), 1 / sqrt(2), -1 / sqrt(2), 0
    ), nrow = 6),
    matrix(c(rep(0, 5), 1), nrow = 6)
  )
  example_orth_matrix <- matrix(c(
    rep(1 / sqrt(3), 3), rep(0, 3),
    rep(0, 3), rep(1 / sqrt(2), 2), 0,
    rep(0, 5), 1,
    sqrt(2 / 3), rep(-sqrt(1 / 6), 2), rep(0, 3),
    0, 1 / sqrt(2), -1 / sqrt(2), rep(0, 3),
    rep(0, 3), 1 / sqrt(2), -1 / sqrt(2), 0
  ), nrow = 6)

  expect_equal(
    arrange_v_object(example_v_object),
    example_orth_matrix
  )
})

test_that("gips object can be passed as perm", {
  gperm <- gips_perm("(1,2,3)(4,5)", 5)
  expect_silent(U_Gamma1 <- prepare_orthogonal_matrix(gperm))
  g <- gips(diag(5), 14, perm = gperm)
  expect_silent(U_Gamma2 <- prepare_orthogonal_matrix(g))
  expect_equal(U_Gamma1, U_Gamma2)
})

test_that("prepare_orthogonal_matrix requires complete permutations for either basis path", {
  incomplete <- new_gips_perm(list(1:2), 3)
  complete <- gips_perm("(1,2)", 3)

  for (basis in list(NULL, diag(3))) {
    expect_error(
      prepare_orthogonal_matrix(incomplete, basis = basis), "complete permutation",
      fixed = TRUE, class = "rlang_error"
    )

    U <- prepare_orthogonal_matrix(complete, basis = basis)
    expect_equal(dim(U), c(3L, 3L))
    expect_equal(crossprod(U), diag(3))
  }
})

test_that("prepare_orthogonal_matrix checks the size and entries of a supplied basis", {
  perm <- gips_perm("(1,2)", 2)
  for (basis in list(diag(3), matrix(0, 3, 2), c(1, 0))) {
    expect_error(prepare_orthogonal_matrix(perm, basis = basis), "2 x 2 matrix")
  }
  for (value in list(NA_real_, NaN, Inf, 1i, "one")) {
    expect_error(prepare_orthogonal_matrix(perm, basis = matrix(value, 2, 2)),
                 "finite real numbers")
  }
})

test_that("prepare_orthogonal_matrix requires orthonormal basis columns", {
  perm <- gips_perm("(1,2)", 2)
  reflection <- diag(c(-1, 1))
  rotation <- matrix(c(1, 1, -1, 1), 2) / sqrt(2)
  for (basis in list(reflection, rotation)) {
    expect_equal(prepare_orthogonal_matrix(perm, basis = basis),
                 basis %*% prepare_orthogonal_matrix(perm))
  }

  repeated_column <- cbind(c(1, 0), c(1, 0))
  for (basis in list(diag(c(2, 1)), repeated_column)) {
    expect_error(prepare_orthogonal_matrix(perm, basis = basis), "orthonormal")
  }
})

test_that("supplied bases of sizes zero and one retain their matrix dimensions", {
  expect_equal(prepare_orthogonal_matrix(gips_perm(permutations::nullword, 0), basis = diag(0)),
               diag(0))
  expect_equal(prepare_orthogonal_matrix(gips_perm("()", 1), basis = matrix(-1)),
               matrix(-1))
})

test_that("default fast path agrees with the identity-basis implementation", {
  perms <- list(
    gips_perm("()", 1),
    gips_perm("()", 5),
    gips_perm("(1,2)", 5),
    gips_perm("(1,2,3)(4,5)", 6),
    gips_perm("(1,2,3,4)", 4),
    gips_perm("(1,2,3,4,5,6,7)", 7),
    gips_perm("(1,2)(3,4,5)(6,7,8,9)", 9)
  )

  for (perm in perms) {
    expect_equal(
      prepare_orthogonal_matrix(perm),
      prepare_orthogonal_matrix(perm, basis = diag(attr(perm, "size")))
    )
  }
})
