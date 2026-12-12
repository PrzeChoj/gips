# examples already tested

# Setup the S matrix for every test
perm_size <- 6
mu <- numeric(perm_size)
# sigma_matrix is a matrix invariant under permutation (1,2,3,4,5,6)
sigma_matrix <- matrix(
  data = c(
    1.1, 0.8, 0.6, 0.4, 0.6, 0.8,
    0.8, 1.1, 0.8, 0.6, 0.4, 0.6,
    0.6, 0.8, 1.1, 0.8, 0.6, 0.4,
    0.4, 0.6, 0.8, 1.1, 0.8, 0.6,
    0.6, 0.4, 0.6, 0.8, 1.1, 0.8,
    0.8, 0.6, 0.4, 0.6, 0.8, 1.1
  ),
  nrow = perm_size, byrow = TRUE
)
number_of_observations <- 13
Z <- MASS::mvrnorm(number_of_observations, mu = mu, Sigma = sigma_matrix) # this place is random
S <- crossprod(Z) / number_of_observations # the theoretical mean is 0




test_that("Setting custom permutation in gips constructor works", {
  custom_perm1 <- gips_perm("(1,2)(3,4,5,6)", 6)
  g1 <- gips(
    S, number_of_observations,
    was_mean_estimated = FALSE, perm = custom_perm1
  )

  custom_perm2 <- permutations::permutation("(1,2)(3,4,5)(6)")
  g2 <- gips(
    S, number_of_observations,
    was_mean_estimated = FALSE, perm = custom_perm2
  )

  expect_identical(custom_perm1, g1[[1]])

  expect_identical(gips_perm(custom_perm2, ncol(S)), g2[[1]])

  # gips as the `perm` parameter
  g3 <- gips(
    S, number_of_observations,
    was_mean_estimated = FALSE, perm = g2
  )

  expect_equal(g2, g3)
})

test_that("gips() validates number_of_observations type and length clearly", {
  list_error <- rlang::catch_cnd(gips(S = diag(1.1, 4), number_of_observations = list(13)))
  expect_match(conditionMessage(list_error), "`number_of_observations` must be a single whole number", fixed = TRUE)
  expect_match(conditionMessage(list_error), "type `list`", fixed = TRUE)

  character_error <- rlang::catch_cnd(gips(S = diag(1.1, 4), number_of_observations = "13"))
  expect_match(conditionMessage(character_error), "`number_of_observations` must be a single whole number", fixed = TRUE)
  expect_match(conditionMessage(character_error), "type `character`", fixed = TRUE)

  length_error <- rlang::catch_cnd(gips(S = diag(1.1, 4), number_of_observations = c(13, 14)))
  expect_match(conditionMessage(length_error), "`number_of_observations` must be a single whole number", fixed = TRUE)
  expect_match(conditionMessage(length_error), "length 2", fixed = TRUE)
})

test_that("gips() requires enough observations after mean estimation", {
  expect_silent(gips(S = diag(1.1, 4), number_of_observations = 1, was_mean_estimated = FALSE))

  n_error <- rlang::catch_cnd(gips(
    S = diag(1.1, 4),
    number_of_observations = 1,
    was_mean_estimated = TRUE
  ))
  expect_match(conditionMessage(n_error), "`number_of_observations` must be at least 2", fixed = TRUE)
  expect_match(conditionMessage(n_error), "`was_mean_estimated == TRUE`", fixed = TRUE)

  expect_error(gips(diag(2), 1, was_mean_estimated = c(centered = TRUE)),
               "must be at least 2 when `was_mean_estimated` is `TRUE`", fixed = TRUE)
  expect_silent(gips(diag(2), 2, was_mean_estimated = c(centered = TRUE)))
  expect_silent(gips(diag(2), 1, was_mean_estimated = c(centered = FALSE)))
})

test_that("new_gips() works or throws an erron on wrong arguments", {
  expect_silent(new_gips(
    list(gips_perm("(1,2)(3,4,5,6)", 6)),
    S, number_of_observations, 3, diag(nrow = ncol(S)), FALSE, NULL
  ))

  expect_error(new_gips(
    gips_perm("(1,2)(3,4,5,6)", 6),
    S, number_of_observations, 3,
    diag(nrow = ncol(S)), FALSE, NULL
  ))
  expect_error(new_gips(
    list(gips_perm("(1,2)(3,4,5,6)", 6)),
    7, number_of_observations, 3,
    diag(nrow = ncol(S)), FALSE, NULL
  ))
  expect_error(new_gips(
    list(gips_perm("(1,2)(3,4,5,6)", 6)),
    S, number_of_observations + 0.1, 3,
    diag(nrow = ncol(S)), FALSE, NULL
  ))
  expect_error(new_gips(
    list(gips_perm("(1,2)(3,4,5,6)", 6)),
    S, "r", 3,
    diag(nrow = ncol(S)), FALSE, NULL
  ))
  expect_error(new_gips(
    list(gips_perm("(1,2)(3,4,5,6)", 6)),
    S, number_of_observations, "r",
    diag(nrow = ncol(S)), NULL
  ))
  expect_error(new_gips(
    list(gips_perm("(1,2)(3,4,5,6)", 6)),
    S, number_of_observations, 3,
    7, FALSE, NULL
  ))
  expect_error(new_gips(
    list(gips_perm("(1,2)(3,4,5,6)", 6)),
    S, number_of_observations, 3,
    "diag(nrow = ncol(S))", FALSE, NULL
  ))
  expect_error(new_gips(
    list(gips_perm("(1,2)(3,4,5,6)", 6)),
    S, number_of_observations, 3, diag(nrow = ncol(S)), "FALSE", NULL
  ))
  expect_error(new_gips(
    list(gips_perm("(1,2)(3,4,5,6)", 6)),
    S, number_of_observations, 3,
    diag(nrow = ncol(S)), FALSE, "NULL"
  ))
})


test_that("Properly validate the gips class with no optimization or after a single optimization", {
  custom_perm1 <- gips_perm("(1,2)(3,4,5,6)", 6)
  g1 <- gips(
    S, number_of_observations,
    was_mean_estimated = FALSE,
    perm = custom_perm1
  )

  g2 <- find_MAP(g1,
    max_iter = 3, show_progress_bar = FALSE,
    optimizer = "MH", return_probabilities = TRUE, save_all_perms = TRUE
  )
  while (attr(g2, "optimization_info")[["acceptance_rate"]] == 0) { # Around 4% of time, in the optimization all permutations were rejected. Is such a case, try again. We want g2 to have at least 1 accepted transposition.
    g2 <- find_MAP(g1,
      max_iter = 3, show_progress_bar = FALSE,
      optimizer = "MH", return_probabilities = TRUE, save_all_perms = TRUE
    )
  }
  # both warning and no warning are correct
  suppressWarnings(
    g3 <- find_MAP(g1,
                   max_iter = 3, show_progress_bar = FALSE,
                   optimizer = "HC", return_probabilities = FALSE
    )
  )

  g_BF <- find_MAP(
    gips(
      matrix(c(
        1, 0.5, 0.5,
        0.5, 1, 0.5,
        0.5, 0.5, 1
      ), nrow = 3),
      number_of_observations,
      was_mean_estimated = FALSE
    ),
    optimizer = "BF", show_progress_bar = FALSE
  )

  g_BF_prob <- find_MAP(
    gips(
      matrix(c(
        1, 0.5, 0.5,
        0.5, 1, 0.5,
        0.5, 0.5, 1
      ), nrow = 3),
      number_of_observations,
      was_mean_estimated = FALSE
    ),
    optimizer = "BF", show_progress_bar = FALSE,
    return_probabilities = TRUE, save_all_perms = TRUE
  )


  # tests:
  expect_silent(validate_gips(g1))
  expect_silent(validate_gips(g2))
  expect_silent(validate_gips(g3))
  expect_silent(validate_gips(g_BF))
  expect_silent(validate_gips(g_BF_prob))



  # NaNs or Infs in D_matrix
  expect_error(gips(
    S[1:4, 1:4], number_of_observations,
    was_mean_estimated = FALSE, D_matrix = diag(4) * 1e350
  ))
  expect_error(gips(
    S[1:4, 1:4], number_of_observations,
    was_mean_estimated = FALSE, D_matrix = diag(Inf, 4)
  ))
  
  # non-symmetric or non-positive-definite D_matrix
  expect_error(
    gips(
      S[1:4, 1:4], number_of_observations,
      was_mean_estimated = FALSE,
      D_matrix = matrix(c(
        1, 0, 0, 0,
        1, 1, 0, 0,
        0, 0, 1, 0,
        0, 0, 0, 1
      ), nrow = 4)
    ),
    "`D_matrix` must either be `NULL` or a symmetric matrix.",
    fixed = TRUE
  )
  expect_error(
    gips(
      S[1:4, 1:4], number_of_observations,
      was_mean_estimated = FALSE, D_matrix = diag(c(1, 1, 1, -1))
    ),
    "`D_matrix` must either be `NULL` or a positive-definite matrix.",
    fixed = TRUE
  )

  # Other tests
  g_err <- g2
  class(g_err[[1]]) <- "test"
  expect_error(
    validate_gips(g_err),
    "must be an object of class `gips_perm`."
  )

  g_err <- g2
  g_err[[2]] <- g_err[[1]]
  expect_error(
    validate_gips(g_err),
    "The `length\\(g\\)` must be `1`."
  )

  g_err <- "(1,2)(3,4,5)"
  attributes(g_err) <- attributes(g2)
  expect_error(
    validate_gips(g_err),
    "The `g` must be a list."
  )

  g_err <- list("(1,2)(3,4,5)")
  class(g_err[[1]]) <- "gips_perm"
  attributes(g_err) <- attributes(g2)
  expect_error(
    validate_gips(g_err),
    "You provided `g\\[\\[1\\]\\]` with class `gips_perm`, but it does not pass `validate_gips_perm\\(g\\[\\[1\\]\\]\\)`."
  )

  g_err <- g2
  attr(g_err, "optimization_info") <- "test"
  expect_error(
    validate_gips(g_err),
    "The `optimization_info` value must be either a `NULL`, or a list."
  )
})

test_that("Properly validate the gips class after multiple optimizations", {
  custom_perm1 <- gips_perm("(1,2)(3,4,5,6)", 6)
  g1 <- gips(S, number_of_observations,
    was_mean_estimated = FALSE, perm = custom_perm1
  )

  g2 <- find_MAP(g1, max_iter = 3, show_progress_bar = FALSE, optimizer = "MH", return_probabilities = TRUE, save_all_perms = TRUE)
  g2 <- find_MAP(g2, max_iter = 3, show_progress_bar = FALSE, optimizer = "MH", return_probabilities = TRUE, save_all_perms = TRUE)
  g2 <- find_MAP(g2, max_iter = 3, show_progress_bar = FALSE, optimizer = "MH", return_probabilities = TRUE, save_all_perms = TRUE)
  while (attr(g2, "optimization_info")[["acceptance_rate"]] == 0) { # Around 4% of time, in the optimization all permutations were rejected. Is such a case, try again.
    g2 <- find_MAP(g2, max_iter = 3, show_progress_bar = FALSE, optimizer = "MH", return_probabilities = TRUE, save_all_perms = TRUE)
    g2 <- find_MAP(g2, max_iter = 3, show_progress_bar = FALSE, optimizer = "MH", return_probabilities = TRUE, save_all_perms = TRUE)
    g2 <- find_MAP(g2, max_iter = 3, show_progress_bar = FALSE, optimizer = "MH", return_probabilities = TRUE, save_all_perms = TRUE)
  }
  # both warning and no warning are correct
  suppressWarnings({
    g3 <- find_MAP(g1, max_iter = 3, show_progress_bar = FALSE, optimizer = "HC", return_probabilities = FALSE)
    g3 <- find_MAP(g3, max_iter = 3, show_progress_bar = FALSE, optimizer = "HC", return_probabilities = FALSE)
    g3 <- find_MAP(g3, max_iter = 3, show_progress_bar = FALSE, optimizer = "HC", return_probabilities = FALSE)
  })

  expect_warning(expect_message(expect_message(
    g_MH_MH <- find_MAP(
      find_MAP(
        gips(
          matrix(c(1, 0.5, 0.5, 5), nrow = 2),
          number_of_observations,
          was_mean_estimated = FALSE
        ),
        optimizer = "MH", show_progress_bar = FALSE,
        return_probabilities = FALSE, max_iter = 3
      ),
      optimizer = "MH", show_progress_bar = FALSE,
      return_probabilities = TRUE, max_iter = 3,
      save_all_perms = TRUE
    )
  ))) # 2 messages and a warning




  # tests:
  expect_silent(validate_gips(g1))
  expect_silent(validate_gips(g2))
  expect_silent(validate_gips(g3))
  expect_silent(validate_gips(g_MH_MH))

  expect_true(length(attr(g2, "opt")[["visited_perms"]]) >= 9)
  expect_false(is.null(attr(g2, "optimization_info")[["post_probabilities"]]))
  expect_true(is.null(attr(g_MH_MH, "optimization_info")[["post_probabilities"]])) # first one was optimized without saving, so for the second one it was forgotten


  g_err <- g2
  class(g_err[[1]]) <- "test"
  expect_error(validate_gips(g_err))

  g_err <- g2
  g_err[[2]] <- g_err[[1]]
  expect_error(validate_gips(g_err))

  g_err <- "(1,2)(3,4,5)"
  attributes(g_err) <- attributes(g2)
  expect_error(validate_gips(g_err))

  g_err <- g2
  attr(g_err, "optimization_info") <- "test"
  expect_error(validate_gips(g_err))
})

test_that("Process proper parameters with check_find_MAP_arguments()", {
  expect_silent(check_find_MAP_arguments(matrix_invariant_by_example_perm,
    number_of_observations = number_of_observations, max_iter = 10,
    start_perm = example_perm, delta = 3, D_matrix = NULL,
    was_mean_estimated = FALSE, return_probabilities = FALSE,
    save_all_perms = FALSE, show_progress_bar = FALSE
  ))
  expect_silent(check_find_MAP_arguments(matrix_invariant_by_example_perm,
    number_of_observations = number_of_observations, max_iter = 10,
    start_perm = gips_perm(example_perm, 6), delta = 3, D_matrix = NULL,
    was_mean_estimated = FALSE, return_probabilities = FALSE,
    save_all_perms = FALSE, show_progress_bar = FALSE
  ))
})

test_that("check_find_MAP_arguments() properly validates arguments", {
  expect_silent(check_find_MAP_arguments(
    S, number_of_observations, 30,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    3, diag(nrow = ncol(S)), FALSE, FALSE, FALSE, FALSE
  ))

  expect_error(check_find_MAP_arguments(
    6, number_of_observations, 30,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    3, diag(nrow = ncol(S)), FALSE, FALSE, FALSE, FALSE
  ))
  expect_error(check_find_MAP_arguments(
    matrix(1:30, ncol = 5),
    number_of_observations, 30,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    3, diag(nrow = ncol(S)), FALSE, FALSE, FALSE, FALSE
  ))
  expect_error(check_find_MAP_arguments(
    matrix(c(LETTERS, LETTERS)[1:36], ncol = 6),
    number_of_observations, 30,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    3, diag(nrow = ncol(S)), FALSE, FALSE, FALSE, FALSE
  ))

  S_nonsymetric <- S
  S_nonsymetric[1, 2] <- S[1, 2] - 1
  expect_error(check_find_MAP_arguments(
    S_nonsymetric,
    number_of_observations, 30,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    3, diag(nrow = ncol(S)), FALSE, FALSE, FALSE, FALSE
  ))

  S_non_positive_semi_definite <- S - diag(ncol(S)) * eigen(S, symmetric = TRUE, only.values = TRUE)[["values"]][2]
  expect_error(check_find_MAP_arguments(
    S_non_positive_semi_definite,
    number_of_observations, 30,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    3, diag(nrow = ncol(S)), FALSE, FALSE, FALSE, FALSE
  ))
  expect_error(check_find_MAP_arguments(
    S, NULL, 30,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    3, diag(nrow = ncol(S)), FALSE, FALSE, FALSE, FALSE
  ))
  expect_error(check_find_MAP_arguments(
    S, 0, 30,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    3, diag(nrow = ncol(S)), FALSE, FALSE, FALSE, FALSE
  ))
  expect_error(check_find_MAP_arguments(
    S, 1, 30,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    3, diag(nrow = ncol(S)), TRUE, FALSE, FALSE, FALSE
  ), "`number_of_observations` must be at least 2")
  expect_error(check_find_MAP_arguments(
    S, number_of_observations + 0.1, 30,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    3, diag(nrow = ncol(S)), FALSE, FALSE, FALSE, FALSE
  ))
  list_error <- rlang::catch_cnd(check_find_MAP_arguments(
    S, list(13), 30,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    3, diag(nrow = ncol(S)), FALSE, FALSE, FALSE, FALSE
  ))
  expect_match(conditionMessage(list_error), "`number_of_observations` must be a single whole number", fixed = TRUE)
  expect_match(conditionMessage(list_error), "type `list`", fixed = TRUE)
  character_error <- rlang::catch_cnd(check_find_MAP_arguments(
    S, "13", 30,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    3, diag(nrow = ncol(S)), FALSE, FALSE, FALSE, FALSE
  ))
  expect_match(conditionMessage(character_error), "`number_of_observations` must be a single whole number", fixed = TRUE)
  expect_match(conditionMessage(character_error), "type `character`", fixed = TRUE)
  length_error <- rlang::catch_cnd(check_find_MAP_arguments(
    S, c(13, 14), 30,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    3, diag(nrow = ncol(S)), FALSE, FALSE, FALSE, FALSE
  ))
  expect_match(conditionMessage(length_error), "`number_of_observations` must be a single whole number", fixed = TRUE)
  expect_match(conditionMessage(length_error), "length 2", fixed = TRUE)
  expect_error(check_find_MAP_arguments(
    S, number_of_observations, 30.1,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    3, diag(nrow = ncol(S)), FALSE, FALSE, FALSE, FALSE
  ))
  expect_error(check_find_MAP_arguments(
    S, number_of_observations, 1,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    3, diag(nrow = ncol(S)), FALSE, FALSE, FALSE, FALSE
  ))
  expect_error(check_find_MAP_arguments(
    S, number_of_observations, 30,
    "(1,3)(2,4)(5,6)",
    3, diag(nrow = ncol(S)), FALSE, FALSE, FALSE, FALSE
  ))
  expect_error(check_find_MAP_arguments(
    S, number_of_observations, 30,
    gips_perm("(1,3)(2,4)(5,6)", 7),
    3, diag(nrow = ncol(S)), FALSE, FALSE, FALSE, FALSE
  ))
  expect_error(check_find_MAP_arguments(
    S, number_of_observations, 30,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    NULL, diag(nrow = ncol(S)), FALSE, FALSE, FALSE, FALSE
  ))
  expect_silent(check_find_MAP_arguments(
    S, number_of_observations, 30,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    1.1, diag(nrow = ncol(S)), FALSE, FALSE, FALSE, FALSE
  ))
  expect_error(check_find_MAP_arguments(
    S, number_of_observations, 30,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    0.9, diag(nrow = ncol(S)), FALSE, FALSE, FALSE, FALSE
  ))
  expect_error(check_find_MAP_arguments(
    S, number_of_observations, 30,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    1, diag(nrow = ncol(S)), FALSE, FALSE, FALSE, FALSE
  ))
  expect_error(check_find_MAP_arguments(
    S, number_of_observations, 30,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    3, diag(nrow = ncol(S) + 1), FALSE, FALSE, FALSE, FALSE
  ))
  expect_error(check_find_MAP_arguments(
    S, number_of_observations, 30,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    3, 7, FALSE, FALSE, FALSE, FALSE
  ))
  expect_error(check_find_MAP_arguments(
    S, number_of_observations, 30,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    3, matrix(1:30, nrow = ncol(S)), FALSE, FALSE, FALSE, FALSE
  ))
  expect_error(check_find_MAP_arguments(
    S, number_of_observations, 30,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    3, diag(nrow = ncol(S)), "FALSE", FALSE, FALSE, FALSE
  ))
  expect_error(check_find_MAP_arguments(
    S, number_of_observations, 30,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    3, diag(nrow = ncol(S)), FALSE, "FALSE", FALSE, FALSE
  ))
  expect_error(check_find_MAP_arguments(
    S, number_of_observations, 30,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    3, diag(nrow = ncol(S)), FALSE, FALSE, "FALSE", FALSE
  ))
  expect_error(check_find_MAP_arguments(
    S, number_of_observations, 30,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    3, diag(nrow = ncol(S)), FALSE, FALSE, FALSE, "FALSE"
  ))

  expect_error(check_find_MAP_arguments(
    S, number_of_observations, 30,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    3, diag(nrow = ncol(S)), FALSE, TRUE, FALSE, FALSE
  )) # return_probabilities can be TRUE only when save_all_perms is also TRUE
  expect_error(check_find_MAP_arguments(
    S, number_of_observations, 30,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    3, matrix(1:30, nrow = ncol(S)), NA, FALSE, FALSE, FALSE
  ))
  expect_error(check_find_MAP_arguments(
    S, number_of_observations, 30,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    3, matrix(1:30, nrow = ncol(S)), FALSE, NA, FALSE, FALSE
  ))
  expect_error(check_find_MAP_arguments(
    S, number_of_observations, 30,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    3, matrix(1:30, nrow = ncol(S)), FALSE, FALSE, NA, FALSE
  ))
  expect_error(check_find_MAP_arguments(
    S, number_of_observations, 30,
    permutations::permutation("(1,3)(2,4)(5,6)"),
    3, matrix(1:30, nrow = ncol(S)), FALSE, FALSE, FALSE, NA
  ))


  # A lot of problems at once
  expect_error(check_find_MAP_arguments(
    S, number_of_observations + 0.1, 1,
    "(1,3)(2,4)(5,6)",
    1, diag(nrow = ncol(S)), "FALSE", "FALSE", "FALSE", "FALSE"
  ), "8 problems identified with the provided arguments")

  # old tests:
  # A single problem at the same time:
  expect_error(check_find_MAP_arguments(
    S = NULL, number_of_observations, max_iter = 10,
    start_perm = example_perm, delta = 3, D_matrix = NULL,
    was_mean_estimated = FALSE, return_probabilities = FALSE,
    save_all_perms = FALSE, show_progress_bar = FALSE
  ))
  expect_error(check_find_MAP_arguments(
    S = matrix(c(1:30), nrow = 6),
    number_of_observations, max_iter = 10,
    start_perm = example_perm, delta = 3, D_matrix = NULL,
    was_mean_estimated = FALSE, return_probabilities = FALSE,
    save_all_perms = FALSE, show_progress_bar = FALSE
  ))
  expect_error(check_find_MAP_arguments(matrix_invariant_by_example_perm,
    number_of_observations = NULL, max_iter = 10,
    start_perm = example_perm, delta = 3, D_matrix = NULL,
    was_mean_estimated = FALSE, return_probabilities = FALSE,
    save_all_perms = FALSE, show_progress_bar = FALSE
  ))
  expect_error(check_find_MAP_arguments(matrix_invariant_by_example_perm,
    number_of_observations = 0, max_iter = 10,
    start_perm = example_perm, delta = 3, D_matrix = NULL,
    was_mean_estimated = FALSE, return_probabilities = FALSE,
    save_all_perms = FALSE, show_progress_bar = FALSE
  ))
  expect_error(check_find_MAP_arguments(matrix_invariant_by_example_perm,
    number_of_observations = 15.5, max_iter = 10,
    start_perm = example_perm, delta = 3, D_matrix = NULL,
    was_mean_estimated = FALSE, return_probabilities = FALSE,
    save_all_perms = FALSE, show_progress_bar = FALSE
  ))
  expect_error(check_find_MAP_arguments(matrix_invariant_by_example_perm, number_of_observations,
    max_iter = 10.5,
    start_perm = example_perm, delta = 3, D_matrix = NULL,
    was_mean_estimated = FALSE, return_probabilities = FALSE,
    save_all_perms = FALSE, show_progress_bar = FALSE
  ))
  expect_error(check_find_MAP_arguments(matrix_invariant_by_example_perm, number_of_observations,
    max_iter = 0,
    start_perm = example_perm, delta = 3, D_matrix = NULL,
    was_mean_estimated = FALSE, return_probabilities = FALSE,
    save_all_perms = FALSE, show_progress_bar = FALSE
  ))
  expect_error(check_find_MAP_arguments(matrix_invariant_by_example_perm, number_of_observations,
    max_iter = 1,
    start_perm = example_perm, delta = 3, D_matrix = NULL,
    was_mean_estimated = FALSE, return_probabilities = FALSE,
    save_all_perms = FALSE, show_progress_bar = FALSE
  ))
  expect_error(check_find_MAP_arguments(matrix_invariant_by_example_perm, number_of_observations,
    max_iter = 10,
    start_perm = NULL, delta = 3, D_matrix = NULL,
    was_mean_estimated = FALSE, return_probabilities = FALSE,
    save_all_perms = FALSE, show_progress_bar = FALSE
  ))
  expect_error(check_find_MAP_arguments(matrix_invariant_by_example_perm, number_of_observations,
    max_iter = 10,
    start_perm = example_perm, delta = NULL, D_matrix = NULL,
    was_mean_estimated = FALSE, return_probabilities = FALSE,
    save_all_perms = FALSE, show_progress_bar = FALSE
  ))
  expect_error(check_find_MAP_arguments(matrix_invariant_by_example_perm, number_of_observations,
    max_iter = 10,
    start_perm = example_perm, delta = 1, D_matrix = NULL,
    was_mean_estimated = FALSE, return_probabilities = FALSE,
    save_all_perms = FALSE, show_progress_bar = FALSE
  ))
  expect_error(check_find_MAP_arguments(matrix_invariant_by_example_perm, number_of_observations,
    max_iter = 10,
    start_perm = example_perm, delta = 3, D_matrix = 7,
    was_mean_estimated = FALSE, return_probabilities = FALSE,
    save_all_perms = FALSE, show_progress_bar = FALSE
  ))
  expect_error(check_find_MAP_arguments(matrix_invariant_by_example_perm, number_of_observations,
    max_iter = 10,
    start_perm = example_perm, delta = 3,
    D_matrix = matrix(c(1:30), nrow = 6),
    was_mean_estimated = FALSE, return_probabilities = FALSE,
    save_all_perms = FALSE, show_progress_bar = FALSE
  ))
  expect_error(check_find_MAP_arguments(matrix_invariant_by_example_perm, number_of_observations,
    max_iter = 10,
    start_perm = example_perm, delta = 3,
    D_matrix = NULL,
    was_mean_estimated = "FALSE", return_probabilities = FALSE,
    save_all_perms = FALSE, show_progress_bar = FALSE
  ))
  expect_error(check_find_MAP_arguments(matrix_invariant_by_example_perm, number_of_observations,
    max_iter = 10,
    start_perm = example_perm, delta = 3,
    D_matrix = NULL,
    was_mean_estimated = NA, return_probabilities = FALSE,
    save_all_perms = FALSE, show_progress_bar = FALSE
  ))
  expect_error(check_find_MAP_arguments(matrix_invariant_by_example_perm, number_of_observations,
    max_iter = 10,
    start_perm = example_perm, delta = 3, D_matrix = NULL,
    was_mean_estimated = FALSE, return_probabilities = 7,
    save_all_perms = FALSE, show_progress_bar = FALSE
  ))
  expect_error(check_find_MAP_arguments(matrix_invariant_by_example_perm, number_of_observations,
    max_iter = 10,
    start_perm = example_perm, delta = 3, D_matrix = NULL,
    was_mean_estimated = FALSE, return_probabilities = NULL,
    save_all_perms = FALSE, show_progress_bar = FALSE
  ))
  expect_error(check_find_MAP_arguments(matrix_invariant_by_example_perm, number_of_observations,
    max_iter = 10,
    start_perm = example_perm, delta = 3, D_matrix = NULL,
    was_mean_estimated = FALSE, return_probabilities = FALSE,
    save_all_perms = "FALSE", show_progress_bar = FALSE
  ))
  expect_error(check_find_MAP_arguments(matrix_invariant_by_example_perm, number_of_observations,
    max_iter = 10,
    start_perm = example_perm, delta = 3, D_matrix = NULL,
    was_mean_estimated = FALSE, return_probabilities = FALSE,
    save_all_perms = NA, show_progress_bar = FALSE
  ))
  expect_error(check_find_MAP_arguments(matrix_invariant_by_example_perm, number_of_observations,
    max_iter = 10,
    start_perm = example_perm, delta = 3, D_matrix = NULL,
    was_mean_estimated = FALSE, return_probabilities = FALSE,
    save_all_perms = FALSE, show_progress_bar = 7
  ))
  expect_error(check_find_MAP_arguments(matrix_invariant_by_example_perm, number_of_observations,
    max_iter = 10,
    start_perm = example_perm, delta = 3, D_matrix = NULL,
    was_mean_estimated = FALSE, return_probabilities = FALSE,
    save_all_perms = FALSE, show_progress_bar = NULL
  ))


  # A number of problems at the same time. Not all are printed:
  expect_error(check_find_MAP_arguments(matrix_invariant_by_example_perm,
    number_of_observations = -1, max_iter = 1,
    start_perm = example_perm, delta = 1, D_matrix = 7,
    was_mean_estimated = NA, return_probabilities = "FALSE",
    save_all_perms = 7, show_progress_bar = NULL
  ), "\\.\\.\\. and 3 more problems")
})


test_that("posterior ratios have a single exponent regardless of scipen", {
  for (penalty in c(-999, 0, 999)) {
    withr::with_options(list(scipen = penalty), {
      expect_identical(convert_log_diff_to_str(16.1, 3), "9820670.922")
      expect_identical(convert_log_diff_to_str(16.2, 3), "1.085e+7")
      expect_match(convert_log_diff_to_str(log(1e-300), Inf), "^[0-9.]+e-[0-9]+$")
      expect_identical(convert_log_diff_to_str(log(1.973) - 1e5 * log(10), 3), "1.973e-100000")
      expect_identical(convert_log_diff_to_str(log(1.973) + 1e5 * log(10), 3), "1.973e+100000")
    })
  }
})

test_that("posterior ratios keep a normalized mantissa after rounding", {
  expect_identical(convert_log_diff_to_str(log(9.9999e7), 3), "1e+8")
  expect_identical(convert_log_diff_to_str(log(9.9999e-5), 3), "1e-4")
  expect_identical(convert_log_diff_to_str(log(123456789), -2), "1.234568e+8")
  expect_identical(convert_log_diff_to_str(log(6.333e14), -2), "6.333e+14")
  expect_identical(convert_log_diff_to_str(log(0.002), -2), "2e-3")
})

test_that("all printed posterior ratios handle underflow", {
  g <- gips(diag(c(1, 2)), 3910000, perm = "(1,2)")
  expect_output(print(g), "1.973e-100000", fixed = TRUE)
  expect_output(print(summary(g)), "1.973e-100000", fixed = TRUE)
  expect_output(compare_posteriories_of_perms(g), "1.973e-100000", fixed = TRUE)
})

test_that("print.gips() works", {
  expect_identical(
    convert_log_diff_to_str(1009.5, 3),
    "2.632e+438"
  )
  expect_identical(
    convert_log_diff_to_str(16.1, 3),
    "9820670.922"
  )
  expect_identical(
    convert_log_diff_to_str(16.2, 3),
    "1.085e+7"
  )
  expect_identical(
    convert_log_diff_to_str(-7.677, 3),
    "4.634e-4"
  )
  expect_identical(
    convert_log_diff_to_str(Inf, 3),
    "Inf"
  )
  expect_identical(
    convert_log_diff_to_str(-Inf, 3),
    "-Inf"
  )
  expect_identical(
    convert_log_diff_to_str(0, 3),
    "1"
  )

  g <- gips(S, number_of_observations, was_mean_estimated = FALSE)
  g_map <- find_MAP(g, 10, show_progress_bar = FALSE, optimizer = "MH")
  posterior_calls <- attr(g_map, "optimization_info")$number_of_log_posteriori_calls

  expect_output(
    print(g),
    "The permutation \\(\\):\n - is 1 times more likely than the \\(\\) permutation"
  )
  expect_output(
    print(g, log_value = TRUE),
    "The permutation \\(\\):\n - is 1 times more likely than the \\(\\) permutation;\n - has log posterior"
  )
  expect_output(
    print(g_map),
    paste0("\n - was found in a search using ", posterior_calls, " posterior calculations;\n - is")
  )

  # oneline:
  expect_output(
    print(g, oneline = TRUE),
    "The permutation \\(\\): is 1 times more likely"
  )
  expect_output(
    print(g, oneline = TRUE, log_value = TRUE),
    "permutation; has log posterior "
  )
  expect_output(
    print(g_map, oneline = TRUE),
    paste0(": was found in a search using ", posterior_calls, " posterior calculations; is")
  )
})

test_that("print.gips() omits empty details when comparison is disabled", {
  g <- gips(diag(5), 13)

  expect_identical(
    capture.output(print(g, compare_to_original = FALSE)),
    "The permutation ()."
  )
  expect_identical(
    capture.output(print(g, compare_to_original = FALSE, oneline = TRUE)),
    "The permutation ()."
  )
})

test_that("plot.gips() works or abords for wrong arguments", {
  custom_perm1 <- gips_perm("(1,2)(3,4,5,6)", 6)
  g1 <- gips(S, number_of_observations,
    was_mean_estimated = FALSE, perm = custom_perm1
  )

  expect_error(plot.gips(custom_perm1))
  expect_error(plot(g1, type = "both"))
  expect_error(plot(g1, type = c("du", "pa")))
  expect_message(
    plot(g1),
    "`type` was automatically set to `type = 'heatmap'`"
  )
  expect_silent(my_ggplot1 <- plot(g1, type = "heatmap"))
  expect_silent(my_ggplot2 <- plot(g1, type = "MLE"))
  expect_true(all.equal(my_ggplot1, my_ggplot2)) # cannot use expect_equal(), because it checks for equal enviroments, but in R all enviroments are different even if have the same elements in itself

  g1_found <- find_MAP(g1, 3, show_progress_bar = FALSE, optimizer = "MH")
  expect_message(
    plot(g1_found),
    "`type` was automatically set to `type = 'both'`"
  )
  expect_silent(plot(g1_found, type = "both"))
  expect_silent(plot(g1_found, type = "all", logarithmic_y = FALSE))
  expect_silent(plot(g1_found, type = "best"))
  expect_silent(plot(g1_found,
    type = "best", logarithmic_x = TRUE,
    ylim = range(attr(g1_found, "optimization_info")["log_posteriori_values"]) + c(-10, 10)
  ))

  expect_error(
    plot.gips(g1_found, type = "non_existing"),
    "Did you misspell the 'type' argument?"
  )
  
  # n0 requires an optimization history, including BF histories.
  g1 <- gips(diag(5), 10)
  expect_error(
    plot(g1, type = "n0"),
    "For non-optimized `gips` objects only the `type = 'heatmap', 'MLE' or 'block_heatmap'` can be used."
  )
  g_MAP <- find_MAP(g1, optimizer = "BF", show_progress_bar = FALSE)
  expect_silent(plot(g_MAP, type = "n0"))
  
  g_MAP_MH <- find_MAP(g1, optimizer = "MH", max_iter = 2, show_progress_bar = FALSE)
  expect_silent(plot(g_MAP_MH, type = "n0"))
  g_MAP_MH_2 <- find_MAP(g_MAP_MH, optimizer = "MH", max_iter = 2, show_progress_bar = FALSE)
  expect_silent(plot(g_MAP_MH_2, type = "n0"))
})

test_that("plot.gips() works for books example", {
  Z <- DAAG::oddbooks[, c(1, 2, 3)]
  Z$height <- Z$height / sqrt(2)

  g <- gips(cov(Z), 7, D_matrix = 1 * diag(3))
  expect_silent(plot(g, type = "heatmap"))
})

test_that("get_diagonalized_matrix_for_heatmap() works", {
  custom_perm1 <- gips_perm("(1,2)(3,4,5)(6)", 6)
  g1 <- gips(S, number_of_observations,
    was_mean_estimated = FALSE, perm = custom_perm1
  )
  actual <- get_diagonalized_matrix_for_heatmap(g1)
  # block_ends: 3,5,6
  actual[1:3, 1:3] <- NA
  actual[4:5, 4:5] <- NA
  actual[6, 6] <- NA
  expect_true(all(is.na(actual)))
})

test_that("summary.gips() works", {
  p <- 6
  custom_perm1 <- gips_perm("(1,2)(3,4,5,6)", p)
  g1 <- gips(S, number_of_observations,
    was_mean_estimated = FALSE, perm = custom_perm1,
    D_matrix = diag(1, p)
  )

  start_permutation_log_posteriori <- log_posteriori_of_gips(g1)
  log_posteriori_id <- log_posteriori_of_perm(
    perm_proposal = "", S = S,
    number_of_observations = number_of_observations,
    delta = attr(g1, "delta"), D_matrix = attr(g1, "D_matrix")
  )
  
  likelihood_ratio_test_statistics <- 13*(determinant(project_matrix(S, custom_perm1))$modulus - determinant(S)$modulus)
  attributes(likelihood_ratio_test_statistics) <- NULL
  df_chisq <- p*(p+1)/2 - sum(get_structure_constants(custom_perm1)[["dim_omega"]])
  likelihood_ratio_test_p_value <- pchisq(likelihood_ratio_test_statistics, df_chisq, lower.tail = FALSE)

  my_sum <- structure(list(
    optimized = FALSE, start_permutation = structure(list(
      c(1, 2), c(3, 4, 5, 6)
    ), size = 6, class = "gips_perm"),
    start_permutation_log_posteriori = start_permutation_log_posteriori,
    times_more_likely_than_id = exp(start_permutation_log_posteriori - log_posteriori_id),
    log_times_more_likely_than_id = start_permutation_log_posteriori - log_posteriori_id,
    likelihood_ratio_test_statistics = likelihood_ratio_test_statistics,
    likelihood_ratio_test_p_value = likelihood_ratio_test_p_value,
    n0 = 2, S_matrix = S, number_of_observations = 13,
    was_mean_estimated = FALSE,
    delta = 3, D_matrix = diag(6),
    n_parameters = 7,
    AIC = AIC(g1),
    BIC = BIC(g1),
    MLE_available = TRUE
  ), class = "summary.gips")

  # The determinant-based reference may differ from Cholesky by rounding.
  expect_equal(summary(g1), my_sum)

  expect_output(
    print(summary(g1)),
    "The MLE estimator based on the found permutation does exist"
  )

  expect_output(
    print(summary(g1)), "free parameters"
  )

  expect_output(
    print(summary(g1)), "AIC"
  )

  expect_output(
    print(summary(g1)), "BIC"
  )

  g2 <- find_MAP(g1, max_iter = 10, optimizer = "MH", show_progress_bar = FALSE)

  expect_output(
    print(summary(g2)),
    "Optimization time:"
  )

  g3 <- find_MAP(g2,
    max_iter = 10, optimizer = "continue",
    show_progress_bar = FALSE
  )

  expect_output(
    print(summary(g3)),
    "Optimization algorithms:"
  )

  # Optimized with BF; those 3 are computed differently for optimized with BF:
  g4 <- find_MAP(gips(S[1:4, 1:4], number_of_observations), optimizer = "BF", show_progress_bar = FALSE)
  expect_true(is.null(summary(g4)[["when_was_best"]]))
  expect_true(is.null(summary(g4)[["log_posteriori_calls_after_best"]]))
  expect_s3_class(summary(g4)[["start_permutation"]], "gips_perm")

  # Reporting uses the saved first-best evaluation, including when different
  # generators of the same group have slightly different computed log weights.
  g_fake <- structure(list(structure(list(c(1, 2, 3)), size = 3L, class = "gips_perm")), S = structure(c(
    1, 0, 0, 0, 1, 0, 0, 0, 1
  ), dim = c(3L, 3L)), number_of_observations = 10, delta = 3, D_matrix = structure(c(
    1, 0, 0, 0, 1, 0, 0, 0, 1
  ), dim = c(3L, 3L)), was_mean_estimated = TRUE, optimization_info = list(
    original_perm = gips_perm("", 3),
    acceptance_rate = 0.333333333333333, log_posteriori_values = c(
      -16.01209771488621000000, -18.9125198086359,
      -16.01209771488621421085
    ), visited_perms = list(
      structure(list(c(1, 2, 3)), size = 3L, class = "gips_perm"),
      structure(list(1, c(2, 3)), size = 3L, class = "gips_perm"),
      structure(list(c(1, 3, 2)), size = 3L, class = "gips_perm")
    ),
    start_perm = structure(list(c(1, 2, 3)), size = 3L, class = "gips_perm"),
    last_perm = structure(list(c(1, 3, 2)), size = 3L, class = "gips_perm"),
    last_perm_log_posteriori = -16.0120977148862, iterations_performed = 2L,
    optimization_algorithm_used = "Metropolis_Hastings", post_probabilities = NULL,
    did_converge = NULL, best_perm_log_posteriori = -16.0120977148862,
    number_of_log_posteriori_calls = 3, log_posteriori_calls_at_best = 1,
    optimization_time = structure(0.00564193725585938, class = "difftime", units = "secs"),
    whole_optimization_time = structure(0.00564193725585938, class = "difftime", units = "secs"),
    all_n0 = c(2, 3, 2)
  ), class = "gips")

  expect_equal(
    summary(g_fake)[["log_posteriori_calls_after_best"]],
    2
  )
})

test_that("single and multi-sample reports use saved evaluation counters", {
  inputs <- list(
    gips(diag(3), 20, was_mean_estimated = FALSE),
    gips(list(diag(3), 2 * diag(3)), c(20, 25), was_mean_estimated = FALSE)
  )
  for (g in inputs) {
    fit <- withr::with_seed(1, suppressMessages(find_MAP(g,
      optimizer = "MH", max_iter = 2, show_progress_bar = FALSE
    )))
    # Isolate reporting: six history records must not override the counters.
    info <- attr(fit, "optimization_info")
    info$log_posteriori_values <- rep(info$log_posteriori_values, 3L)
    info$number_of_log_posteriori_calls <- 4
    info$log_posteriori_calls_at_best <- 2
    attr(fit, "optimization_info") <- info

    result <- summary(fit)
    expect_equal(result$number_of_log_posteriori_calls, 4)
    expect_equal(result$log_posteriori_calls_after_best, 2)
    expect_output(print(result), "Posterior calculations during optimization:\n 4", fixed = TRUE)
    expect_output(print(result), "Posterior calculations after first reaching the best value:\n 2", fixed = TRUE)
    expect_output(print(fit), "a search using 4 posterior calculations", fixed = TRUE)
    expect_output(print(fit, oneline = TRUE), "a search using 4 posterior calculations", fixed = TRUE)
    expect_identical(attr(fit, "optimization_info"), info)
  }
})

test_that("start_permutation_log_posteriori was calculated correctly", {
  g <- gips(S, number_of_observations, was_mean_estimated = TRUE)
  g_map <- find_MAP(g,
    max_iter = 10, show_progress_bar = FALSE,
    optimizer = "MH"
  )

  optimization_info <- attr(g_map, "optimization_info")
  expect_equal(
    optimization_info[["log_posteriori_values"]][1],
    log_posteriori_of_perm(
      "",
      attr(g_map, "S"),
      attr(g_map, "number_of_observations") - attr(g_map, "was_mean_estimated"),
      attr(g_map, "delta"),
      attr(g_map, "D_matrix")
    )
  )
})

test_that("summary.gips() reports MLE availability from the fitted projection", {
  S <- diag(c(1, 0))
  g_identity <- gips(S, 10, was_mean_estimated = FALSE)
  expect_silent(identity_result <- summary(g_identity))
  expect_false(identity_result$MLE_available)
  expect_equal(identity_result$AIC, Inf)
  expect_equal(identity_result$BIC, Inf)
  expect_output(print(identity_result), "cannot be computed numerically")

  swap_result <- summary(gips(S, 10, perm = "(1,2)", was_mean_estimated = FALSE))
  expect_true(swap_result$MLE_available)
  expect_true(is.finite(swap_result$AIC))
  expect_true(is.finite(swap_result$BIC))
  expect_output(print(swap_result), "The MLE estimator based on the found permutation does exist")
})

test_that("summary.gips() calculates the LRT from both covariance determinants", {
  g <- gips(diag(c(1, 3)), 10, perm = "(1,2)", was_mean_estimated = FALSE)
  result <- summary(g)
  # The projection is 2 * I: its determinant is 4, while det(S) = 3.
  expected_statistic <- 10 * log(4 / 3)
  expect_equal(result$likelihood_ratio_test_statistics, expected_statistic)
  expect_equal(result$likelihood_ratio_test_p_value, 1 - pchisq(expected_statistic, 1))

  identity_result <- summary(gips(diag(c(1, 3)), 10, was_mean_estimated = FALSE))
  expect_equal(identity_result$likelihood_ratio_test_statistics, 0)
  expect_null(identity_result$likelihood_ratio_test_p_value)
})

test_that("summary.gips() warns about an ill-conditioned S and retains the LRT results", {
  S <- diag(c(1, 3, 1e-12))
  g <- gips(S, 11, perm = "(1,2)")
  expect_warning(result <- summary(g), class = "gips_ill_conditioned_lrt")

  # The third variance cancels in the determinant ratio. The test has 2 df.
  expected_statistic <- 10 * log(4 / 3)
  expect_equal(result$likelihood_ratio_test_statistics, expected_statistic)
  expect_equal(result$likelihood_ratio_test_p_value, exp(-expected_statistic / 2))
  expect_true(result$MLE_available)
})

test_that("summary.gips() skips the conditioning warning when no LRT is performed", {
  S <- diag(c(1, 3, 1e-12))
  expect_silent(summary(gips(S, 11)))
  expect_silent(summary(gips(S, 3, perm = "(1,2)")))
  expect_silent(summary(gips(list(S, S), c(11, 11), perm = "(1,2)")))
})

test_that("summary.gips() preserves very small positive LRT p-values", {
  g <- gips(diag(c(1, 2, 3)), 300, perm = "(1,2,3)", was_mean_estimated = FALSE)
  result <- summary(g)
  # The projection is 2 * I, so the determinant ratio is 8 / 6 and df = 6 - 2 = 4.
  expected_statistic <- 300 * log(4 / 3)
  # The chi-squared distribution with 4 degrees of freedom has this exact upper tail.
  expected_p_value <- exp(-expected_statistic / 2) * (1 + expected_statistic / 2)

  expect_equal(result$likelihood_ratio_test_statistics, expected_statistic)
  expect_gt(result$likelihood_ratio_test_p_value, 0)
  expect_lt(result$likelihood_ratio_test_p_value, .Machine$double.eps)
  expect_equal(result$likelihood_ratio_test_p_value / expected_p_value, 1, tolerance = 1e-12)
})

test_that("summary.gips() requires enough observations for the full-model LRT", {
  for (was_mean_estimated in c(FALSE, TRUE)) {
    n_boundary <- 3 + as.integer(was_mean_estimated)
    g_below <- gips(
      diag(c(1, 2, 3)), n_boundary - 1, perm = "(1,2,3)",
      was_mean_estimated = was_mean_estimated
    )
    below <- summary(g_below)
    expect_null(below$likelihood_ratio_test_statistics)
    expect_null(below$likelihood_ratio_test_p_value)
    # The symmetry-constrained model can still be fitted below the full-model threshold.
    expect_true(is.finite(as.numeric(logLik(g_below))))

    boundary <- summary(gips(
      diag(c(1, 2, 3)), n_boundary, perm = "(1,2,3)",
      was_mean_estimated = was_mean_estimated
    ))
    expected_statistic <- 3 * log(8 / 6)
    expect_equal(boundary$likelihood_ratio_test_statistics, expected_statistic)
    expect_equal(boundary$likelihood_ratio_test_p_value, 1 - pchisq(expected_statistic, 4))
  }
})

test_that("summary.gips() applies the mean correction once at the identity boundary", {
  result <- summary(gips(diag(c(1, 2, 3)), 4, was_mean_estimated = TRUE))
  expect_equal(result$likelihood_ratio_test_statistics, 0)
  expect_null(result$likelihood_ratio_test_p_value)
})

test_that("proportional columns preclude the full MLE and LRT at either scale", {
  x <- c(-2, 0, 0, 0, 2)
  S <- cov(cbind(x, y = 2 * x))
  # chol(S) can succeed despite exact dependence, while chol(S / 2) fails.
  for (A in list(S, S / 2)) {
    g <- gips(A, 5)
    expect_warning(expect_equal(logLik(g), -Inf), class = "singular_matrix")
    result <- summary(g)
    expect_false(result$MLE_available)
    expect_equal(result$AIC, Inf)
    expect_equal(result$BIC, Inf)

    # The swap gives a full-rank projection, but the unrestricted fit is missing.
    swap <- summary(gips(A, 5, perm = "(12)"))
    expect_true(swap$MLE_available)
    expect_true(is.finite(swap$AIC))
    expect_null(swap$likelihood_ratio_test_statistics)
    expect_null(swap$likelihood_ratio_test_p_value)
    expect_error(gips(diag(2), 5, D_matrix = A), "positive-definite matrix")
  }
})

test_that("summary.gips() leaves the LRT unavailable when only the projection is PD", {
  g <- gips(diag(c(1, 0)), 10, perm = "(1,2)", was_mean_estimated = FALSE)
  result <- summary(g)
  expect_null(result$likelihood_ratio_test_statistics)
  expect_null(result$likelihood_ratio_test_p_value)
  expect_output(
    print(result),
    "Likelihood-Ratio test cannot be performed: insufficient observations or S or its projection is not numerically positive definite.",
    fixed = TRUE
  )
})

test_that("summary.gips() handles a numerically non-PD projection", {
  # Simulate numerical projection failure in a local copy, leaving the namespace intact.
  local_summary <- summary.gips
  environment(local_summary) <- list2env(
    list(project_matrix = function(...) diag(c(1, 0))),
    parent = environment(summary.gips)
  )
  g <- gips(diag(c(1, 3)), 10, perm = "(1,2)", was_mean_estimated = FALSE)
  expect_silent(result <- local_summary(g))
  expect_null(result$likelihood_ratio_test_statistics)
  expect_null(result$likelihood_ratio_test_p_value)
})

test_that("get_n0_from_perm counts cycles and corrects for an estimated mean", {
  perms <- list(
    singleton = gips_perm("()", 1),
    identity = gips_perm("()", 5),
    full_cycle = gips_perm("(1,2,3,4,5,6)", 6),
    mixed_with_fixed_points = gips_perm("(1,2,3)(4,5)", 7)
  )
  expected <- c(singleton = 1, identity = 5, full_cycle = 1,
                mixed_with_fixed_points = 4)

  for (name in names(perms)) {
    for (was_mean_estimated in c(FALSE, TRUE)) {
      expect_identical(
        get_n0_from_perm(perms[[name]], was_mean_estimated),
        unname(expected[name]) + as.integer(was_mean_estimated),
        info = name
      )
    }
  }
})

test_that("get_n0_from_perm agrees with the structure-constant formula", {
  perms <- list(
    gips_perm("(1,2,3,4,5)", 5),
    gips_perm("(1,2,3)(4,5,6)", 6),
    gips_perm("(1,2,3)(4,5,6,7,8,9)", 9),
    gips_perm("(1,2)(3,4,5)(6,7,8,9)", 10)
  )

  for (perm in perms) {
    constants <- get_structure_constants(perm)
    reference <- max(constants$r * constants$d / constants$k)
    for (was_mean_estimated in c(FALSE, TRUE)) {
      expect_identical(
        get_n0_from_perm(perm, was_mean_estimated),
        reference + as.integer(was_mean_estimated)
      )
    }
  }
})

test_that("summary.gips() returns proper n0 for estimated and unestimated mean", {
  g_no_em <- gips(S, number_of_observations, was_mean_estimated = FALSE)
  g_em <- gips(S, number_of_observations, was_mean_estimated = TRUE)

  expect_equal(summary.gips(g_no_em)[["n0"]], ncol(S)) # for known mean and perm id, one needs n >= p
  expect_equal(summary.gips(g_em)[["n0"]], ncol(S) + 1) # for estimated mean and perm id, one needs n >= (p + 1)
})

test_that("summary.gips() returns proper Times more likely than identity permutation", {
  g_no_em <- gips(S, number_of_observations, was_mean_estimated = FALSE)
  g_em <- gips(S, number_of_observations, was_mean_estimated = TRUE)

  expect_equal(
    summary.gips(g_no_em)[["times_more_likely_than_id"]],
    1 # for known mean
  )
  expect_equal(
    summary.gips(g_em)[["times_more_likely_than_id"]],
    1 # for estimated mean
  )
})

test_that("print.summary.gips() will properly print BIC and AIC when n < n0", {
  p <- 6
  number_of_observations <- 2
  Z <- MASS::mvrnorm(number_of_observations, mu = mu, Sigma = sigma_matrix) # this place is random
  S <- crossprod(Z) / number_of_observations # the theoretical mean is 0
  
  g <- gips(S, number_of_observations, perm = "()")
  expect_silent(my_sum <- summary.gips(g))
  expect_null(my_sum$AIC)
  expect_null(my_sum$BIC)
  expect_false(my_sum$MLE_available)
  expect_null(my_sum$likelihood_ratio_test_statistics)
  expect_null(my_sum$likelihood_ratio_test_p_value)
  
  expect_output(print(my_sum), "BIC:\n The sample-size requirement is not met for this permutation,\n so the covariance MLE is unavailable.")
  expect_output(print(my_sum), "AIC:\n The sample-size requirement is not met for this permutation,\n so the covariance MLE is unavailable.")
})


test_that("get_probabilities_from_gips() works", {
  g <- gips(matrix(c(1, 0.5, 0.5, 1.3), nrow = 2), 13, was_mean_estimated = FALSE)
  g_map <- find_MAP(g,
    optimizer = "BF", show_progress_bar = FALSE,
    return_probabilities = TRUE, save_all_perms = TRUE
  )

  expect_silent(probs <- get_probabilities_from_gips(g_map))
  expect_type(probs, "double")
  expect_named(probs)

  expect_error(
    get_probabilities_from_gips(g),
    "Did you forget to optimize `g`?"
  )

  g_map_no_prob <- find_MAP(g,
    optimizer = "BF", show_progress_bar = FALSE,
    return_probabilities = FALSE, save_all_perms = TRUE
  )
  expect_message(
    out <- get_probabilities_from_gips(g_map_no_prob),
    "on the `gips` object that does not have saved probabilities."
  )
  expect_null(out)

  g_map_no_prob_no_save <- find_MAP(g,
    optimizer = "BF", show_progress_bar = FALSE,
    return_probabilities = FALSE, save_all_perms = FALSE
  )
  expect_message(
    out <- get_probabilities_from_gips(g_map_no_prob_no_save),
    "on the `gips` object that does not have saved probabilities."
  )
  expect_null(out)

  # sorted
  probs <- get_probabilities_from_gips(g_map)
  expect_equal(order(probs, decreasing = TRUE), c(1, 2))
})

test_that("forget_perms() works properly", {
  g <- gips(S, number_of_observations, was_mean_estimated = FALSE)
  g_map <- find_MAP(g, 10,
    show_progress_bar = FALSE, optimizer = "MH",
    save_all_perms = TRUE
  )

  expect_silent(validate_gips(g_map))
  expect_message(
    forget_perms(g),
    "Provided \\`g\\` is a \\`gips\\` object, but it was not optimized yet\\."
  )
  expect_false(all(is.na(attr(g_map, "optimization_info")[["visited_perms"]])))
  expect_silent(g_map_no_perms <- forget_perms(g_map))
  expect_true(all(is.na(attr(g_map_no_perms, "optimization_info")[["visited_perms"]])))
  expect_silent(validate_gips(g_map_no_perms))

  expect_message(
    g_map_no_perms_again <- forget_perms(g_map_no_perms),
    "Provided \\`g\\` is an optimized \\`gips\\` object that already has forgotten all permutations\\."
  )
})

test_that("logLik.gips() works", {
  # logLik calculated by hand:
  Z <- matrix(c(
    -1, 2, -3, 4,
    1, -1, 1, 1,
    -1, 2, 2, 3,
    2, -3, 2, -3,
    3, -2, 2, -3
  ), nrow = 5, byrow = TRUE)

  p <- ncol(Z) # 4
  n <- nrow(Z) # 5


  # ==================
  # Mean is (0,0,0,0)
  U <- crossprod(Z)
  perm <- gips_perm("(12)(34)", 4)
  S <- project_matrix(U, perm) / n

  # logLik from definition:
  loglikelihoods <- mvtnorm::dmvnorm(
    Z, rep(0, 4), S, log = TRUE
  )
  logLik_definition <- sum(loglikelihoods)

  expect_equal(logLik_definition, -35.2883973048347)

  attr(logLik_definition, "df") <- 6 # (choose(p, 2) + p) - 4 parameters; choose(p, 2) + p is standard CoV; 4 is how much equalities is with (12)(34)
  attr(logLik_definition, "nobs") <- n
  class(logLik_definition) <- "logLik"

  # logLik.gips:
  expect_equal(
    logLik(gips(U / n, n, perm = perm, was_mean_estimated = FALSE)),
    logLik_definition
  )


  # ==================
  # mean was estimated
  U <- cov(Z) * (n - 1)
  perm <- gips_perm("(12)(34)", 4)
  S <- project_matrix(U, perm) / (n - 1)

  logLik_expected <- structure(-28.8015774226105, df = 6, nobs = 5L, class = "logLik")
  
  # logLik.gips:
  expect_equal(
    logLik(gips(U / (n - 1), n, perm = perm, was_mean_estimated = TRUE)),
    logLik_expected
  )


  # ==================
  # NUll:
  U <- crossprod(Z)
  expect_warning(
    expect_equal(
      logLik(gips(U / n, 2, perm = perm)), NULL
    ),
    class = "likelihood_does_not_exists"
  )

  # ==================
  # -Inf:
  g <- gips(diag(0, 4), n, D_matrix = diag(4))
  expect_warning(
    expect_equal(logLik(g), -Inf),
    class = "singular_matrix"
  )
})

test_that("logLik.gips() rejects indefinite projections with either determinant sign", {
  for (diagonal in list(c(1, -1e-8), c(1, -1e-8, -1e-8))) {
    # These matrices pass input PSD tolerance, but are not positive definite.
    g <- gips(diag(diagonal), 10, was_mean_estimated = FALSE)
    expect_warning(
      expect_equal(logLik(g), -Inf),
      "not numerically positive definite",
      class = "singular_matrix"
    )
  }
})

test_that("logLik.gips() checks the projection rather than the original S", {
  S <- diag(c(1, 0))
  g_identity <- gips(S, 10, was_mean_estimated = FALSE)
  expect_warning(
    expect_equal(logLik(g_identity), -Inf),
    class = "singular_matrix"
  )

  g_swap <- gips(S, 10, perm = "(1,2)", was_mean_estimated = FALSE)
  # The swap projects S onto 0.5 * I, which is positive definite.
  expected <- -10 * (log(2 * pi) + 1 + log(0.5))
  expect_equal(as.numeric(logLik(g_swap)), expected)
})

test_that("logLik.gips() accepts positive definite matrices with a small eigenvalue", {
  g <- gips(diag(c(1, 1e-12)), 10, was_mean_estimated = FALSE)
  expected <- -10 / 2 * (2 * (log(2 * pi) + 1) + log(1e-12))
  expect_equal(as.numeric(logLik(g)), expected)
})

test_that("logLik.gips() still enforces n0 for positive definite S", {
  for (was_mean_estimated in c(FALSE, TRUE)) {
    n0 <- 2 + as.integer(was_mean_estimated)
    g_below <- gips(diag(2), n0 - 1, was_mean_estimated = was_mean_estimated)
    expect_warning(
      expect_null(logLik(g_below)),
      class = "likelihood_does_not_exists"
    )

    g_boundary <- gips(diag(2), n0, was_mean_estimated = was_mean_estimated)
    # The mean correction is applied once; the effective sample size is 2.
    expect_equal(as.numeric(logLik(g_boundary)), -2 * (log(2 * pi) + 1))
  }
})

test_that("AIC.gips() works", {
  Z <- matrix(c(
    -1, 2, -3, 4,
    1, -1, 1, 1,
    -1, 2, 2, 3,
    2, -3, 2, -3,
    3, -2, 2, -3
  ), nrow = 5, byrow = TRUE)

  p <- ncol(Z) # 4
  n <- nrow(Z) # 5

  g <- gips(crossprod(Z) / n, n, perm = "(12)(34)", was_mean_estimated = FALSE)

  expect_equal(AIC(g), 82.5767946096694)
  expect_equal(BIC(g), 80.233422084274)

  # ==================
  # NUll
  S <- crossprod(Z) / n
  g <- gips(S, 2)
  expect_warning(
    expect_equal(
      AIC(g), NULL
    ),
    class = "likelihood_does_not_exists"
  )
  expect_warning(
    expect_equal(
      BIC(g), NULL
    ),
    class = "likelihood_does_not_exists"
  )

  # ==================
  # Inf
  g <- gips(diag(0, 4), n, D_matrix = diag(4))
  expect_warning(expect_equal(AIC(g), Inf), class = "singular_matrix")
  expect_warning(expect_equal(BIC(g), Inf), class = "singular_matrix")
})

test_that("as.character.gips() work", {
  A <- matrix(rnorm(4 * 4), nrow = 4)
  S <- crossprod(A)
  g <- gips(S, 14, perm = "(123)")
  expect_equal(as.character(g), "(1,2,3)")
})


test_that("print.gips() will show the original perm for BF", {
  g <- gips(S[1:4,1:4], number_of_observations, perm = "(123)")
  g_map <- find_MAP(g, optimizer = "BF", show_progress_bar = FALSE)
  
  expect_output(print(g_map), "than the \\(1,2,3\\)")
})

test_that("print.summary.gips() will not compare with original the unoptimized gips that is in id", {
  g <- gips(S[1:4,1:4], number_of_observations, perm = "(123)")
  expect_output(print(summary(g)), "Times more likely than identity permutation", fixed = TRUE)
  
  g <- gips(S[1:4,1:4], number_of_observations, perm = "()")
  g_map <- find_MAP(g, optimizer = "BF", show_progress_bar = FALSE)
  expect_output(print(summary(g_map)), "Times more likely than starting permutation", fixed = TRUE)
  
  pattern <- "Log_posteriori:\\s*(-?\\d+\\.\\d+)\\s\\sThe current permutation is id"
  expect_output(print(summary(g)), pattern) # The "Times more likely than starting permutation:" is skipped
})


test_that("summary() correctly identifies when model does not exist due to mean estimation", {
  g <- gips(diag(4), 3, perm = "(1,2,3)")
  s <- summary(g)
  output <- capture.output(print(s))
  
  # The model should exist
  expect_true(
    any(grepl("The MLE estimator based on the found permutation does exist", output)),
    info = "Model should exist as n >= n0"
  )
})
