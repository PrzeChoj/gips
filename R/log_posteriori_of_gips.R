#' Log of the A Posteriori of the permutation that the covariance matrix is invariant under
#'
#' More precisely, this is the logarithm of an unnormalized
#' posterior probability. It is the goal function for
#' optimization algorithms in the `find_MAP()` function.
#' The `perm_proposal` that maximizes this function is
#' the Maximum A Posteriori (MAP) Estimator.
#'
#' It is calculated using
#' [formulas (33) and (27) from references](https://arxiv.org/abs/2004.03503).
#'
#' If `Inf` or `NaN` is reached, it produces a warning.
#' A warning is also issued if `rcond(D + U) < sqrt(.Machine$double.eps)`
#' for any sample. Here `D` is `D_matrix` and `U` is `S` times the effective
#' sample size, reduced by one when the mean is estimated. The check rescales
#' `D + U` to avoid numerical issues at extreme scales. The result is still returned.
#'
#' @export
#'
#' @param g An object of a `gips` class.
#'
#' @references Piotr Graczyk, Hideyuki Ishi, Bartosz Kołodziejek, Hélène Massam.
#' "Model selection in the space of Gaussian models invariant by symmetry."
#' The Annals of Statistics, 50(3) 1747-1774 June 2022.
#' [arXiv link](https://arxiv.org/abs/2004.03503);
#' \doi{10.1214/22-AOS2174}
#'
#' @seealso
#' * [calculate_gamma_function()] - The function that calculates
#'     the value needed for `log_posteriori_of_gips()`.
#' * [get_structure_constants()] - The function that calculates
#'     the structure constants needed for `log_posteriori_of_gips()`.
#' * [find_MAP()] - The function that optimizes
#'     the `log_posteriori_of_gips` function.
#' * [compare_posteriories_of_perms()] - Uses `log_posteriori_of_gips()`
#'     to compare A Posteriori of two permutations.
#' * `vignette("Theory", package = "gips")` or its
#'     [pkgdown page](https://przechoj.github.io/gips/articles/Theory.html) -
#'     A place to learn more about the math behind the `gips` package.
#'
#' @section Multi-sample:
#' When `g` is a multi-sample `gips` object (created with a list of matrices,
#' e.g. `gips(list(S1, S2), c(n1, n2))`), each sample has its own covariance
#' matrix, while all samples share the same cyclic symmetry group.
#' Under the package's assumptions of conditional independence of the samples
#' and their precision-matrix priors given that group, and a uniform prior
#' over cyclic groups,
#'
#' \deqn{P(\Gamma \mid S_1, \ldots, S_G) \propto
#'   \exp\left\{\sum_{j=1}^{G} \ell_j(\Gamma)\right\}.}{
#'   P(Gamma | S_1, ..., S_G) is proportional to
#'   exp(ell_1(Gamma) + ... + ell_G(Gamma)).
#' }
#'
#' Here, \eqn{\ell_j(\Gamma)}{ell_j(Gamma)} is the single-sample unnormalized log-posterior
#' weight, computed using that sample's `number_of_observations`, `delta`,
#' and `D_matrix`. The function returns the sum of these log weights,
#' without normalizing over symmetry groups.
#'
#' @returns The logarithm of an unnormalized A Posteriori.
#'
#' @examples
#' # In the space with p = 2, there are only 2 permutations:
#' perm1 <- permutations::as.cycle("(1)(2)")
#' perm2 <- permutations::as.cycle("(1,2)")
#' S1 <- matrix(c(1, 0.5, 0.5, 2), nrow = 2, byrow = TRUE)
#' g1 <- gips(S1, 100, perm = perm1)
#' g2 <- gips(S1, 100, perm = perm2)
#' log_posteriori_of_gips(g1) # -134.1615, this is the MAP Estimator
#' log_posteriori_of_gips(g2) # -138.1695
#'
#' exp(log_posteriori_of_gips(g1) - log_posteriori_of_gips(g2)) # 55.0
#' # g1 is 55 times more likely than g2.
#' # This is the expected outcome because S[1,1] significantly differs from S[2,2].
#'
#' compare_posteriories_of_perms(g1, g2)
#' # The same result, but presented in a more pleasant way
#'
#' # ========================================================================
#'
#' S2 <- matrix(c(1, 0.5, 0.5, 1.1), nrow = 2, byrow = TRUE)
#' g1 <- gips(S2, 100, perm = perm1)
#' g2 <- gips(S2, 100, perm = perm2)
#' log_posteriori_of_gips(g1) # -98.40984
#' log_posteriori_of_gips(g2) # -95.92039, this is the MAP Estimator
#'
#' exp(log_posteriori_of_gips(g2) - log_posteriori_of_gips(g1)) # 12.05
#' # g2 is 12 times more likely than g1.
#' # This is the expected outcome because S[1,1] is very close to S[2,2].
#'
#' compare_posteriories_of_perms(g2, g1)
#' # The same result, but presented in a more pleasant way
log_posteriori_of_gips <- function(g) {
  log_posteriori_for_model(g, check_condition = TRUE)
}

# A reference permutation in print() or summary() shares the same D + U.
log_posteriori_for_model <- function(g, check_condition) {
  validate_gips(g)

  S <- attr(g, "S")
  D_matrix <- attr(g, "D_matrix")
  number_of_observations <- attr(g, "number_of_observations")
  was_mean_estimated <- attr(g, "was_mean_estimated")

  if (was_mean_estimated) {
    edited_number_of_observations <- number_of_observations - 1
  } else {
    edited_number_of_observations <- number_of_observations
  }

  value <- log_posteriori_of_perm(
    perm_proposal = g[[1]], S = S,
    number_of_observations = edited_number_of_observations,
    delta = attr(g, "delta"), D_matrix = D_matrix
  )
  if (check_condition) {
    warn_if_ill_conditioned_posterior(S, edited_number_of_observations, D_matrix)
  }
  value
}

warn_if_ill_conditioned_posterior <- function(S, n_eff, D_matrix) {
  if (!is.list(S)) {
    # Match log_posteriori_of_perm() for comparisons without a gips object.
    if (is.null(D_matrix)) {
      D_matrix <- diag(nrow(S))
    }
    S <- list(S)
    D_matrix <- list(D_matrix)
  }

  affected <- which(vapply(seq_along(S), function(i) {
    D_plus_U <- D_matrix[[i]] + as.double(n_eff[i]) * S[[i]]
    # The condition number is scale invariant, but rcond() can underflow or overflow.
    scale <- max(abs(D_plus_U), .Machine$double.xmin)
    is.finite(scale) && isTRUE(rcond(D_plus_U / scale) < sqrt(.Machine$double.eps))
  }, FALSE))

  if (length(affected) > 0L) {
    samples <- ""
    if (length(S) > 1L) {
      samples <- paste0(
        if (length(affected) == 1L) " for sample " else " for samples ",
        paste(affected, collapse = ", ")
      )
    }
    rlang::warn(c(
      paste0("The matrix `D + U` appears ill-conditioned", samples, "."),
      "i" = "Posterior probabilities and MAP selection may be numerically unreliable."
    ), class = "gips_ill_conditioned_posterior")
  }
  invisible(NULL)
}

# NOTE: when `S` is a list (multi-sample), `number_of_observations` is a vector
# and `D_matrix` is a list. The function dispatches to the multi-sample branch.

#' We recommend to use the `log_posteriori_of_gips()` function.
#' 
#' If you really want to use `log_posteriori_of_perm()`, remember
#'  to edit `number_of_observations` if the mean was estimated!
#' 
#' @noRd
log_posteriori_of_perm <- function(perm_proposal, S, number_of_observations,
                                   delta, D_matrix) {
  # Multi-sample: sum single-sample log-posteriors across groups.
  # delta and D_matrix are both vectors/lists of length G.
  if (is.list(S)) {
    log_values <- mapply(
      function(S_g, n_g, delta_g, D_g) {
        log_posteriori_of_perm(perm_proposal, S_g, n_g, delta_g, D_g)
      },
      S, number_of_observations, delta, D_matrix
    )
    return(sum(log_values))
  }

  # Use double arithmetic
  number_of_observations <- as.double(number_of_observations)
  U <- S * number_of_observations
  perm_size <- dim(S)[1]

  if (!inherits(perm_proposal, "gips_perm")) {
    perm_proposal <- gips_perm(perm_proposal, perm_size) # This cannot be `new_gips_perm()`, as the user can pass not `gips_perm`
  }

  if (is.null(D_matrix)) {
    D_matrix <- diag(nrow = perm_size) # identity matrix
  }

  # Avoid repeating input validation for every optimization candidate.
  structure_constants <- get_structure_constants_no_checks(perm_proposal)

  # Ac_part
  Ac <- sum(structure_constants[["r"]] * structure_constants[["k"]] * log(structure_constants[["k"]])) # (20)
  Ac_part <- (-number_of_observations / 2 * Ac)

  # G_part
  G_part <- calculate_G_part(structure_constants, delta, number_of_observations)

  # phi_part
  phi_part <- calculate_phi_part(
    perm_proposal, number_of_observations, U,
    delta, D_matrix, structure_constants
  )

  out <- Ac_part + G_part + phi_part

  if (is.infinite(out)) {
    rlang::warn("The infinite value of the posterior was produced.")
  }
  if (is.nan(out)) {
    rlang::warn("The NaN value of the posterior was produced.")
  }

  out
}

#' Uniformly random transposition of perm_size elements
#'
#' @param perm_size A size from which take transpositions.
#'
#' @noRd
runif_transposition <- function(perm_size) {
  sample(perm_size, 2, replace = FALSE)
}

#' Calculate log phi_part of log_posteriori_of_gips
#'
#' @param structure_constants An output of
#' `get_structure_constants(perm_proposal, perm_size)`.
#' Rest of params as in `log_posteriori_of_gips()`.
#'
#' @noRd
calculate_phi_part <- function(perm_proposal, number_of_observations, U,
                               delta, D_matrix, structure_constants) {
  # TODO: This depends only on D_matrix, so it could be precomputed once by the optimizer.
  is_D_matrix_scalar_identity_matrix <- is_scalar_identity_matrix(D_matrix)
  
  # projection of matrices on perm_proposal
  if (is_D_matrix_scalar_identity_matrix) {
    Dc <- D_matrix
    Uc <- project_matrix_cpp_(U, perm_proposal)
  } else {
    projected_matrices <- project_matrices_cpp_(list(D_matrix, U), perm_proposal)
    Dc <- projected_matrices[[1]]
    Uc <- projected_matrices[[2]]
  }
  
  # divide by 2 - refer to newest version of the paper
  Dc <- Dc / 2
  Uc <- Uc / 2

  # diagonalization
  diagonalising_matrix <- prepare_orthogonal_matrix_default_fast_(perm_proposal)
  Dc_diagonalised <- if (is_D_matrix_scalar_identity_matrix) {
    Dc
  } else {
    t(diagonalising_matrix) %*% Dc %*% diagonalising_matrix
  }
  DcUc_diagonalised <- t(diagonalising_matrix) %*% (Uc + Dc) %*% diagonalising_matrix

  # block part
  block_ends <- get_block_ends(structure_constants)
  Dc_block_log_dets <- if (is_D_matrix_scalar_identity_matrix) {
    c(block_ends[1], diff(block_ends)) * log(Dc[1, 1])
  } else {
    calculate_log_determinants_of_block_matrices(
      Dc_diagonalised,
      block_ends,
      matrix_name = "projected D / 2"
    )
  }
  DcUc_block_log_dets <- calculate_log_determinants_of_block_matrices(
    DcUc_diagonalised,
    block_ends,
    matrix_name = "projected (D + U) / 2"
  )
  Dc_exponent <- (delta - 2) / 2 + structure_constants[["dim_omega"]] /
    (structure_constants[["r"]] * structure_constants[["k"]])
  DcUc_exponent <- -(number_of_observations + delta - 2) / 2 - structure_constants[["dim_omega"]] /
    (structure_constants[["r"]] * structure_constants[["k"]])

  out <- sum(Dc_block_log_dets * Dc_exponent + DcUc_block_log_dets * DcUc_exponent)

  out
}

#' Calculate log of determinants of matrices from block decomposition
#'
#' Block decomposition 1 from paper
#'
#' @param diagonalized_matrix A middle matrix from decomposition 1.
#' @param block_ends The indices of last columns of block matrices.
#' Last element equals size of matrix.
#' @param matrix_name A label identifying the projected matrix in error messages.
#'
#' @returns A numeric vector.
#' @noRd
calculate_log_determinants_of_block_matrices <- function(diagonalised_matrix,
                                                         block_ends,
                                                         matrix_name = "the supplied matrix") {
  block_starts <- c(1, block_ends[-length(block_ends)] + 1)
  out <- numeric(length(block_starts))
  
  for (i in seq_along(block_starts)) {
    slice <- block_starts[i]:block_ends[i]
    block_matrix <- diagonalised_matrix[slice, slice, drop = FALSE]
    # Blocks are symmetric by construction; chol() uses the upper triangle.
    block_chol <- tryCatch(
      chol(block_matrix, pivot = FALSE),
      error = function(e) {
        rlang::abort(c(
          "Cannot calculate the posterior.",
          "x" = paste0(
            "Block ", i, " of ", matrix_name,
            " is not numerically positive definite."
          )
        ), class = "not_positive_definite_block")
      }
    )
    out[i] <- 2 * sum(log(diag(block_chol)))
  }
  
  out
}

#' Compare the posterior probabilities of 2 permutations
#'
#' Check which permutation is more likely and how much more likely.
#' As in [log_posteriori_of_gips()], an ill-conditioned `D + U` triggers
#' a warning because the posterior ratio may be inaccurate.
#'
#' @param perm1,perm2 Permutations to compare.
#'     How many times is `perm1` more likely than `perm2`?
#'     Those can be provided as the `gips` objects,
#'     the `gips_perm` objects, or anything that can be used as
#'     the `x` parameter in the [gips_perm()] function.
#'     They do not have to be of the same class.
#' @param S,number_of_observations,delta,D_matrix,was_mean_estimated
#'     The same parameters as in the [gips()] function.
#'     If at least one of `perm1` or `perm2` is a `gips` object,
#'     they are overwritten with those from the `gips` object.
#' @param print_output A boolean.
#'     When `TRUE` (default), the computed value will be printed with
#'     additional text and returned invisibly. When `FALSE`,
#'     the computed value will be returned visibly.
#' @param digits Integer. Only used when `print_output = TRUE`.
#'     The number of digits after the comma to print.
#'     It can be negative, can be `+Inf`. It is passed to `base::round()`.
#'
#' @returns The function `compare_posteriories_of_perms()` returns
#'     the value of how many times the `perm1` is more likely than `perm2`.
#'
#' @section Multi-sample:
#' When comparing permutations for a multi-sample `gips` object, or when
#' passing multi-sample arguments directly, the comparison uses the combined
#' unnormalized log-posterior (the sum of per-sample log weights). Two `gips` objects can
#' be compared only when they are both single-sample or both multi-sample with
#' the same data and hyperparameters.
#'
#' @seealso
#' * [print.gips()] - The function that prints the posterior of
#'     the optimized `gips` object compared to the starting permutation.
#' * [summary.gips()] - The function that calculates the posterior of
#'     the optimized `gips` object compared to the starting permutation.
#' * [find_MAP()] - The function that finds the permutation that
#'     maximizes `log_posteriori_of_gips()`.
#' * [log_posteriori_of_gips()] - The function this
#'     `compare_posteriories_of_perms()` calls underneath.
#'
#' @export
#'
#' @examples
#' require("MASS") # for mvrnorm()
#'
#' perm_size <- 6
#' mu <- runif(6, -10, 10) # Assume we don't know the mean
#' sigma_matrix <- matrix(
#'   data = c(
#'     1.05, 0.8, 0.6, 0.4, 0.6, 0.8,
#'     0.8, 1.05, 0.8, 0.6, 0.4, 0.6,
#'     0.6, 0.8, 1.05, 0.8, 0.6, 0.4,
#'     0.4, 0.6, 0.8, 1.05, 0.8, 0.6,
#'     0.6, 0.4, 0.6, 0.8, 1.05, 0.8,
#'     0.8, 0.6, 0.4, 0.6, 0.8, 1.05
#'   ),
#'   nrow = perm_size, byrow = TRUE
#' ) # sigma_matrix is a matrix invariant under permutation (1,2,3,4,5,6)
#' number_of_observations <- 13
#' Z <- MASS::mvrnorm(number_of_observations, mu = mu, Sigma = sigma_matrix)
#' S <- cov(Z) # Assume we have to estimate the mean
#'
#' g <- gips(S, number_of_observations)
#' g_map <- find_MAP(g, max_iter = 10, show_progress_bar = FALSE, optimizer = "Metropolis_Hastings")
#'
#' compare_posteriories_of_perms(g_map, g, print_output = TRUE)
#' exp(compare_log_posteriories_of_perms(g_map, g, print_output = FALSE))
compare_posteriories_of_perms <- function(perm1, perm2 = "()", S = NULL,
                                          number_of_observations = NULL,
                                          delta = 3, D_matrix = NULL,
                                          was_mean_estimated = TRUE,
                                          print_output = TRUE,
                                          digits = 3) {
  compare_log <- compare_log_posteriories_of_perms(
    perm1, perm2, # if they are objects of `gips` class, they will be validated here
    S = S,
    number_of_observations = number_of_observations,
    delta = delta, D_matrix = D_matrix,
    was_mean_estimated = was_mean_estimated,
    print_output = FALSE
  )

  out <- exp(compare_log)

  if (!print_output) {
    return(out)
  }

  perm1_is_gips <- inherits(perm1, "gips")
  perm2_is_gips <- inherits(perm2, "gips")

  if (perm1_is_gips) {
    S <- attr(perm1, "S")
    perm1 <- perm1[[1]]
  }
  if (perm2_is_gips) {
    S <- attr(perm2, "S")
    perm2 <- perm2[[1]]
  }

  perm_size <- if (is.list(S)) ncol(S[[1]]) else ncol(S)
  if (!inherits(perm1, "gips_perm")) {
    perm1 <- gips_perm(perm1, perm_size)
  }
  if (!inherits(perm2, "gips_perm")) {
    perm2 <- gips_perm(perm2, perm_size)
  }

  my_print_text <- paste0(
    "The permutation ", as.character.gips_perm(perm1), " is ", convert_log_diff_to_str(compare_log, digits),
    " times more likely than the ", as.character.gips_perm(perm2),
    " permutation."
  )
  if (out < 1) {
    my_print_text <- paste0(my_print_text, "\nThat means, the second permutation is more likely.")
  }
  cat(my_print_text)
  cat("\n")

  invisible(out)
}

check_compare_posteriories_arguments <- function(S, number_of_observations,
                                                 delta, D_matrix,
                                                 was_mean_estimated) {
  if (is.list(S) && !is.matrix(S)) {
    check_multi_S_list(S)
    G <- length(S)
    abort_text <- character(0)
    additional_info <- 0

    for (i in seq_len(G)) {
      S_name <- paste0("S[[", i, "]]")
      S_check <- check_S_matrix(S[[i]], name = S_name)
      if (length(S_check$abort_text) > 0) {
        S_check$abort_text[1] <- paste0("In `", S_name, "`: ", S_check$abort_text[1])
      }
      abort_text <- c(abort_text, S_check$abort_text)
      additional_info <- additional_info + S_check$additional_info
    }

    abort_text <- c(abort_text, check_multi_numbers_of_observations(
      number_of_observations, G, was_mean_estimated
    ))
    abort_text <- c(abort_text, check_multi_delta(delta, G))
    abort_text <- c(abort_text, check_multi_D_matrices(D_matrix, S))
    abort_text <- c(abort_text, check_logical_flag(was_mean_estimated, "was_mean_estimated"))

    abort_on_argument_problems(abort_text, additional_info)

    if (is.null(D_matrix)) {
      D_matrix <- lapply(S, function(y) diag(x = mean(diag(y)), nrow = ncol(y)))
      abort_on_argument_problems(check_multi_D_matrices(D_matrix, S))
    }

    return(invisible(list(
      delta = normalize_multi_delta(delta, G),
      D_matrix = D_matrix
    )))
  }

  if (!is.matrix(S)) {
    rlang::abort(c("There was a problem identified with provided S argument:",
      "i" = "`S` must be a matrix.",
      "x" = paste0(
        "You provided `S` with type ",
        typeof(S), "."
      )
    ))
  }

  abort_text <- character(0)
  S_check <- check_S_matrix(S)
  abort_text <- c(abort_text, S_check$abort_text)
  abort_text <- c(abort_text, check_number_of_observations(number_of_observations, was_mean_estimated))
  abort_text <- c(abort_text, check_delta(delta))
  abort_text <- c(abort_text, check_D_matrix(D_matrix, ncol(S)))
  abort_text <- c(abort_text, check_logical_flag(was_mean_estimated, "was_mean_estimated"))

  abort_on_argument_problems(abort_text, S_check$additional_info)

  invisible(list(delta = delta, D_matrix = D_matrix))
}

#' @describeIn compare_posteriories_of_perms More stable,
#'     logarithmic version of `compare_posteriories_of_perms()`.
#'     The natural logarithm is used.
#'
#' @returns The function `compare_log_posteriories_of_perms()` returns
#'     the logarithm of how many times the `perm1` is more likely than `perm2`.
#'
#' @export
compare_log_posteriories_of_perms <- function(perm1, perm2 = "()", S = NULL,
                                              number_of_observations = NULL,
                                              delta = 3, D_matrix = NULL,
                                              was_mean_estimated = TRUE,
                                              print_output = TRUE,
                                              digits = 3) {
  perm1_is_gips <- inherits(perm1, "gips")
  perm2_is_gips <- inherits(perm2, "gips")

  if (perm1_is_gips) {
    validate_gips(perm1)
  }
  if (perm2_is_gips) {
    validate_gips(perm2)
  }

  if (perm1_is_gips && perm2_is_gips) {
    # Check the same parameters
    S1 <- attr(perm1, "S")
    S2 <- attr(perm2, "S")
    p1 <- if (is.list(S1)) ncol(S1[[1]]) else ncol(S1)
    p2 <- if (is.list(S2)) ncol(S2[[1]]) else ncol(S2)

    if (p1 != p2) {
      rlang::abort(c("x" = "Give perm1 and perm2 are `gips` objects, but have different `S` matrix! They cannot be compared!"),
        class = "different_parameters"
      )
    }

    # For single-sample, check S equality; for multi-sample, check all elements
    if (is.list(S1) && is.list(S2)) {
      if (length(S1) != length(S2)) {
        rlang::abort(c("x" = "Give perm1 and perm2 are `gips` objects, but have different number of groups! They cannot be compared!"),
          class = "different_parameters"
        )
      }
      for (i in seq_along(S1)) {
        if (any(abs((S1[[i]] - S2[[i]])) > 0.00000001)) {
          rlang::abort(c("x" = "Give perm1 and perm2 are `gips` objects, but have different `S` matrix! They cannot be compared!"),
            class = "different_parameters"
          )
        }
      }
    } else if (!is.list(S1) && !is.list(S2)) {
      if (any(abs((S1 - S2)) > 0.00000001)) {
        rlang::abort(c("x" = "Give perm1 and perm2 are `gips` objects, but have different `S` matrix! They cannot be compared!"),
          class = "different_parameters"
        )
      }
    } else {
      rlang::abort(c("x" = "Give perm1 and perm2 are `gips` objects, but one is multi-sample and the other is not! They cannot be compared!"),
        class = "different_parameters"
      )
    }

    if (!isTRUE(all.equal(
      attr(perm1, "number_of_observations"),
      attr(perm2, "number_of_observations"),
      tolerance = 0
    ))) {
      rlang::abort(c("x" = "Give perm1 and perm2 are `gips` objects, but have different `number_of_observations`! They cannot be compared!"),
        class = "different_parameters"
      )
    }

    if (!isTRUE(all.equal(
      attr(perm1, "delta"),
      attr(perm2, "delta"),
      tolerance = 0
    ))) {
      rlang::abort(c("x" = "Give perm1 and perm2 are `gips` objects, but have different `delta`! They cannot be compared!"),
        class = "different_parameters"
      )
    }

    D1 <- attr(perm1, "D_matrix")
    D2 <- attr(perm2, "D_matrix")
    if (is.list(D1) && is.list(D2)) {
      if (length(D1) != length(D2)) {
        rlang::abort(c("x" = "Give perm1 and perm2 are `gips` objects, but have different `D_matrix`! They cannot be compared!"),
          class = "different_parameters"
        )
      }
      for (i in seq_along(D1)) {
        if (any(abs((D1[[i]] - D2[[i]])) > 0.00000001)) {
          rlang::abort(c("x" = "Give perm1 and perm2 are `gips` objects, but have different `D_matrix` matrix! They cannot be compared!"),
            class = "different_parameters"
          )
        }
      }
    } else if (!is.list(D1) && !is.list(D2)) {
      if (any(abs((D1 - D2)) > 0.00000001)) {
        rlang::abort(c("x" = "Give perm1 and perm2 are `gips` objects, but have different `D_matrix` matrix! They cannot be compared!"),
          class = "different_parameters"
        )
      }
    } else {
      rlang::abort(c("x" = "Give perm1 and perm2 are `gips` objects, but one has multi-sample `D_matrix` and the other does not! They cannot be compared!"),
        class = "different_parameters"
      )
    }

    if (attr(perm1, "was_mean_estimated") != attr(perm2, "was_mean_estimated")) {
      rlang::abort(c("x" = "Give perm1 and perm2 are `gips` objects, but have different `was_mean_estimated`! They cannot be compared!"),
        class = "different_parameters"
      )
    }
  }

  if (perm1_is_gips) {
    S <- attr(perm1, "S")
    number_of_observations <- attr(perm1, "number_of_observations")
    delta <- attr(perm1, "delta")
    D_matrix <- attr(perm1, "D_matrix")
    was_mean_estimated <- attr(perm1, "was_mean_estimated")

    perm1 <- perm1[[1]]
  } else if (perm2_is_gips) {
    S <- attr(perm2, "S")
    number_of_observations <- attr(perm2, "number_of_observations")
    delta <- attr(perm2, "delta")
    D_matrix <- attr(perm2, "D_matrix")
    was_mean_estimated <- attr(perm2, "was_mean_estimated")

    perm2 <- perm2[[1]]
  } else {
    checked_arguments <- check_compare_posteriories_arguments(
      S = S,
      number_of_observations = number_of_observations,
      delta = delta,
      D_matrix = D_matrix,
      was_mean_estimated = was_mean_estimated
    )
    delta <- checked_arguments[["delta"]]
    D_matrix <- checked_arguments[["D_matrix"]]
  }

  if (was_mean_estimated) {
    edited_number_of_observations <- number_of_observations - 1
  } else {
    edited_number_of_observations <- number_of_observations
  }

  perm_size <- if (is.list(S)) ncol(S[[1]]) else ncol(S)
  if (!inherits(perm1, "gips_perm")) {
    perm1 <- gips_perm(perm1, perm_size)
  }
  if (!inherits(perm2, "gips_perm")) {
    perm2 <- gips_perm(perm2, perm_size)
  }

  abort_text <- c(
    check_permutation_argument(perm1, if (is.list(S)) S[[1]] else S, "perm1"),
    check_permutation_argument(perm2, if (is.list(S)) S[[1]] else S, "perm2")
  )
  abort_on_argument_problems(abort_text)

  validate_gips_perm(perm1)
  validate_gips_perm(perm2)

  log_post1 <- log_posteriori_of_perm(
    perm1, S, edited_number_of_observations,
    delta, D_matrix
  )
  log_post2 <- log_posteriori_of_perm(
    perm2, S, edited_number_of_observations,
    delta, D_matrix
  )
  warn_if_ill_conditioned_posterior(S, edited_number_of_observations, D_matrix)

  out <- log_post1 - log_post2

  if (!print_output) {
    return(out)
  }

  my_print_text <- paste0(
    "The permutation ", as.character.gips_perm(perm1), " is exp(", round(out, digits),
    ") times more likely than the ", as.character.gips_perm(perm2),
    " permutation."
  )
  if (out < 0) {
    my_print_text <- paste0(my_print_text, "\nThat means, the second permutation is more likely.")
  }
  cat(my_print_text)
  cat("\n")

  invisible(out)
}
