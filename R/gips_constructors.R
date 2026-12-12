#' The constructor of a `gips` class.
#'
#' Create a `gips` object.
#' This object will contain initial data and all other information
#' needed to find the most likely invariant permutation.
#' It will not perform optimization; one must call
#' the [find_MAP()] function to do it. See the examples below.
#'
#' @param S A p by p empirical covariance matrix. This is the standard,
#'     single-sample use of `gips()`. For the optional multi-sample interface,
#'     `S` can also be a list of covariance matrices; see the
#'     **Multi-sample** section below.
#'     Row and column names are optional. If both are supplied, they should
#'     identify the same variables in the same order.
#'
#'     When `Z` is the observed data:
#' * if one does not know the theoretical mean and has to
#'     estimate it with the observed mean, use `S = cov(Z)`,
#'     and leave parameter `was_mean_estimated = TRUE` as default;
#' * if one knows the theoretical mean is 0, use
#'     `S = crossprod(Z) / number_of_observations`, and set
#'     parameter `was_mean_estimated = FALSE`.
#' @param number_of_observations A number of data points that `S` is based on.
#'     For multi-sample input, use one value per matrix in `S`; see the
#'     **Multi-sample** section below.
#' @param delta A number, hyper-parameter of a Bayesian model.
#'     It has to be strictly bigger than 1.
#'     For extremely large `delta`, numerical cancellation may make
#'     posterior comparisons and MAP selection unreliable.
#'     See the **Hyperparameters** section below.
#'     For multi-sample input, it can also be a numeric vector with one value
#'     per matrix in `S`; see the **Multi-sample** section below.
#' @param D_matrix Hyper-parameter of a Bayesian model. Either `NULL` (default),
#'     a symmetric, positive-definite matrix of the same size as `S` for
#'     single-sample input, or a list of such matrices (one per matrix in `S`)
#'     for multi-sample input. List elements cannot be `NULL`.
#'     Each matrix must pass the numerical positive-definiteness check
#'     described in [logLik.gips()].
#'     When `NULL`, defaults are derived from the data separately for each sample.
#'     For more details, see the **Hyperparameters** and **Multi-sample**
#'     sections below.
#' @param was_mean_estimated A boolean.
#' * Set `TRUE` (default) when your `S` parameter is a result of
#'     a [stats::cov()] function.
#' * Set `FALSE` when your `S` parameter is a result of
#'     a `crossprod(Z) / number_of_observations` calculation.
#' @param perm An optional permutation to be the base for the `gips` object.
#'     It can be of a `gips_perm` or a `permutation` class, or anything
#'     the function [permutations::permutation()] can handle.
#'     It can also be of a `gips` class, but
#'     it will be interpreted as the underlying `gips_perm`.
#'
#' @section Methods for a `gips` class:
#' * [summary.gips()]
#' * [plot.gips()]
#' * [print.gips()]
#' * [logLik.gips()]
#' * [AIC.gips()]
#' * [BIC.gips()]
#' * [as.character.gips()]
#'
#' @section Hyperparameters:
#' We encourage you to try `D_matrix = d * I`, where `I` is a `p` \eqn{\times}{by}
#'     `p` identity matrix and `d > 0` for some different `d`.
#' Smaller `d` favor models with more equality constraints and fewer
#'     free covariance parameters. This tendency depends on the data and `delta`.
#' For fixed dimension, sample size and `delta`, as `d` tends to infinity,
#'     the posterior distribution over symmetry groups converges to a
#'     distribution independent of `S`.
#'
#' Using `S` with `D_matrix = d * I` gives the same results
#' as using `S / d` with `D_matrix = I`,
#' with the other parameters unchanged.
#'
#' The default for `D_matrix` is `D_matrix = d * I`, where
#' `d = mean(diag(S))`. For group selection, this is equivalent to using
#' `S / d` with `D_matrix = I`, so that the mean diagonal entry of `S / d` is 1.
#'
#' The Bayesian model uses a
#' [Wishart-type prior](https://en.wikipedia.org/wiki/Wishart_distribution)
#' on the precision matrix (the inverse covariance matrix).
#'
#' The hyperparameters affect symmetry selection. For a fixed permutation,
#' [project_matrix()] does not use `delta` or `D_matrix`.
#'
#' For a brief introduction, see the **Bayesian model selection**
#' section in `vignette("Theory", package = "gips")` or in its
#' [pkgdown page](https://przechoj.github.io/gips/articles/Theory.html).
#'
#' For analysis of the Hyperparameters influence, see **Section 3.2.**
#' of "Learning Permutation Symmetry of a Gaussian Vector with gips in R"
#' by `gips` developers Adam Chojecki, Paweł Morgen, and Bartosz Kołodziejek,
#' Journal of Statistical Software; \doi{10.18637/jss.v112.i07}.
#'
#' @section Multi-sample:
#' The usual and recommended starting point is the single-sample call
#' `gips(S, number_of_observations)`.
#'
#' The optional multi-sample interface is for G independent groups that are
#' assumed to share the same permutation symmetry, while each group keeps its
#' own covariance matrix and sample size. Pass a list of G covariance matrices
#' as `S` and a numeric vector of length G as `number_of_observations`:
#'
#' ```r
#' S_by_group <- list(control = S1, treatment = S2, follow_up = S3)
#' g <- gips(S_by_group, c(n1, n2, n3))
#' ```
#'
#' All matrices in `S` must be square covariance matrices of the same size,
#' and their rows and columns must refer to the same variables in the same
#' order. `gips()` applies one shared permutation to matching matrix indices;
#' it does not match or reorder variables using matrix names.
#' Names of the list elements can identify groups, while matching row and
#' column names on the matrices can identify variables. These names are used
#' as labels in multi-sample heatmaps in `plot.gips()`.
#' `D_matrix` should then be a list of G positive-definite matrices
#' (defaulting to `diag(mean(diag(S_g)), p)` for each group).
#' `delta` can be a scalar (broadcast to all groups) or a vector of length G
#' (one value per group); it defaults to `rep(3, G)`.
#' `was_mean_estimated` is intentionally one boolean value applied to all groups,
#' not a per-group setting.
#'
#' @returns `gips()` returns an object of
#'     a `gips` class after the safety checks.
#'
#' @export
#' @seealso
#' * [stats::cov()] - The `S` parameter, as an empirical covariance matrix,
#'     is most of the time a result of the `cov()` function.
#'     For more information, see
#'     [Wikipedia - Estimation of covariance matrices](https://en.wikipedia.org/wiki/Estimation_of_covariance_matrices).
#' * [find_MAP()] - The function that finds
#'     the Maximum A Posteriori (MAP) Estimator
#'     for a given `gips` object.
#' * [gips_perm()] - The constructor of a `gips_perm` class.
#'     The `gips_perm` object is used as the base object for
#'     the `gips` object. To be more precise, the base object
#'     for `gips` is a one-element list of a `gips_perm` object.
#'
#' @examples
#' require("MASS") # for mvrnorm()
#'
#' perm_size <- 5
#' mu <- runif(5, -10, 10) # Assume we don't know the mean
#' sigma_matrix <- matrix(
#'   data = c(
#'     1.0, 0.8, 0.6, 0.6, 0.8,
#'     0.8, 1.0, 0.8, 0.6, 0.6,
#'     0.6, 0.8, 1.0, 0.8, 0.6,
#'     0.6, 0.6, 0.8, 1.0, 0.8,
#'     0.8, 0.6, 0.6, 0.8, 1.0
#'   ),
#'   nrow = perm_size, byrow = TRUE
#' ) # sigma_matrix is a matrix invariant under permutation (1,2,3,4,5)
#' number_of_observations <- 13
#' Z <- MASS::mvrnorm(number_of_observations, mu = mu, Sigma = sigma_matrix)
#' S <- cov(Z) # Assume we have to estimate the mean
#'
#' g <- gips(S, number_of_observations)
#'
#' g_map <- find_MAP(g, show_progress_bar = FALSE, optimizer = "brute_force")
#' g_map
#'
#' summary(g_map)
#' plot(g_map, type = "both", logarithmic_x = TRUE)
gips <- function(S, number_of_observations, delta = 3, D_matrix = NULL,
                 was_mean_estimated = TRUE, perm = "") {
  if (inherits(perm, "gips")) {
    validate_gips(perm)
    perm <- perm[[1]]
  }
  if (!inherits(perm, c("gips_perm", "permutation"))) {
    perm <- permutations::permutation(perm)
  }

  if (is.list(S) && !is.matrix(S)) {
    # Multi-sample path
    G <- length(S)
    
    # Warn if S is a list with a single element
    if (G == 1) {
      rlang::warn(
        c("x" = "You passed `S` as a list with a single element.",
          "i" = "Did you mean to pass the matrix directly (instead of a list)? ",
          "i" = "If you intended multi-sample inference with one group, you can ignore this warning.")
      )
    }
    
    checked_arguments <- check_gips_mult_arguments(
      Ss = S, numbers_of_observations = number_of_observations,
      delta = delta, D_matrices = D_matrix,
      was_mean_estimated = was_mean_estimated, perm = perm
    )
    for (i in seq_along(S)) {
      warn_if_S_names_differ(S[[i]], name = paste0("S[[", i, "]]"))
    }
    delta <- checked_arguments[["delta"]]
    p <- ncol(S[[1]])

    if (is.null(D_matrix)) {
      D_matrix <- lapply(S, function(y) diag(x = mean(diag(y)), nrow = ncol(y)))
    }

    gips_perm_object <- if (inherits(perm, "gips_perm")) perm else gips_perm(perm, p)

    return(validate_gips(new_gips(
      list(gips_perm_object), S, number_of_observations,
      delta = delta, D_matrix = D_matrix,
      was_mean_estimated = was_mean_estimated, optimization_info = NULL
    )))
  }

  check_gips_arguments(
    S = S, number_of_observations = number_of_observations,
    delta = delta, D_matrix = D_matrix, was_mean_estimated = was_mean_estimated,
    perm = perm
  )
  warn_if_S_names_differ(S)

  if (inherits(perm, "gips_perm")) {
    gips_perm_object <- perm # it is already a `gips_perm`
  } else {
    gips_perm_object <- gips_perm(perm, nrow(S)) # it is of a `cycle` class from permutations package (it was checked in `check_gips_arguments`). Make it 'gips_perm' class
  }


  if (is.null(D_matrix)) {
    D_matrix <- diag(x = mean(diag(S)), nrow = ncol(S))
  }

  validate_gips(new_gips(
    list(gips_perm_object), S, number_of_observations,
    delta = delta, D_matrix = D_matrix,
    was_mean_estimated = was_mean_estimated, optimization_info = NULL
  ))
}


warn_if_S_names_differ <- function(S, name = "S") {
  row_names <- rownames(S)
  column_names <- colnames(S)
  if (!is.null(row_names) && !is.null(column_names) &&
      !identical(row_names, column_names)) {
    rlang::warn(c(
      paste0("Row and column names differ in `", name, "`."),
      "i" = "For a covariance matrix, both axes should describe the same variables in the same order."
    ), class = "gips_mismatched_dimnames")
  }
  invisible(NULL)
}


#' @describeIn gips Constructor. It is only intended for low-level use.
#'
#' @param list_of_gips_perm A list with a single element of
#'     a `gips_perm` class. The base object for the `gips` object.
#' @param optimization_info For internal use only. `NULL` or the list with
#'     information about the optimization process.
#'
#' @returns `new_gips()` returns an object of
#'     a `gips` class without safety checks.
#'
#' @export
new_gips <- function(list_of_gips_perm, S, number_of_observations,
                     delta, D_matrix, was_mean_estimated, optimization_info) {
  valid_S <- is.matrix(S) || (is.list(S) && list_of_matrices_check(S))
  valid_n <- is.numeric(number_of_observations) && all(sapply(number_of_observations, is.wholenumber))
  valid_D <- is.matrix(D_matrix) || (is.list(D_matrix) && list_of_matrices_check(D_matrix))

  if (!is.list(list_of_gips_perm) ||
    !inherits(list_of_gips_perm[[1]], "gips_perm") ||
    !valid_S ||
    !valid_n ||
    !is.numeric(delta) ||
    !valid_D ||
    !is.logical(was_mean_estimated) ||
    !(is.null(optimization_info) || is.list(optimization_info))) {
    rlang::abort(c("x" = "`gips` object cannot be created from those arguments."))
  }


  structure(list_of_gips_perm,
    S = S, number_of_observations = number_of_observations,
    delta = delta, D_matrix = D_matrix, was_mean_estimated = was_mean_estimated,
    optimization_info = optimization_info,
    class = c("gips")
  )
}


#' @describeIn gips Validator. It is only intended for low-level use.
#'
#' @param g Object to be checked whether it is a proper object of a `gips` class.
#'
#' @returns `validate_gips()` returns its argument unchanged.
#'     If the argument is not a proper element of a `gips` class,
#'     it produces an error.
#'
#' @export
validate_gips <- function(g) {
  if (!(inherits(g, "gips"))) {
    rlang::abort(c("There was a problem identified with provided argument:",
      "i" = "`g` must be of a `gips` class.",
      "x" = paste0(
        "You provided `g` with `class(g) == (",
        paste(class(g), collapse = ", "), ")`."
      )
    ))
  }

  if (!(length(g) == 1)) {
    rlang::abort(c("There was a problem identified with provided argument:",
      "i" = "The `length(g)` must be `1`.",
      "x" = paste0(
        "You provided `g` with `length(g) == ",
        length(g), "`."
      )
    ))
  }
  if (!is.list(g)) {
    rlang::abort(c("There was a problem identified with provided argument:",
      "i" = "The `g` must be a list.",
      "x" = paste0(
        "You provided `g` with `typeof(g) == '",
        typeof(g), "'."
      )
    ))
  }

  perm <- g[[1]]
  S <- attr(g, "S")
  number_of_observations <- attr(g, "number_of_observations")
  delta <- attr(g, "delta")
  D_matrix <- attr(g, "D_matrix")
  was_mean_estimated <- attr(g, "was_mean_estimated")
  optimization_info <- attr(g, "optimization_info")

  if (!inherits(perm, "gips_perm")) {
    rlang::abort(c(
      "There was a problem identified with provided argument:",
      "i" = "The `g[[1]]` must be an object of class `gips_perm`.",
      "x" = paste0(
        "You provided `g[[1]]` with `class(g[[1]]) == (",
        paste(class(perm), collapse = ", "),
        ")`."
      )
    ))
  }
  
  tryCatch(
    {
      validate_gips_perm(perm)
    },
    error = function(cond) {
      rlang::abort(c(
        "There was a problem identified with provided argument:",
        "i" = "The `g[[1]]` must be a valid object of class `gips_perm`.",
        "x" = paste0(
          "You provided `g[[1]]` with class `gips_perm`, ",
          "but it does not pass `validate_gips_perm(g[[1]])`."
        )
      ))
    }
  )

  if (is.list(S) && !is.matrix(S)) {
    check_gips_mult_arguments(
      Ss = S, numbers_of_observations = number_of_observations,
      delta = delta, D_matrices = D_matrix,
      was_mean_estimated = was_mean_estimated, perm = perm
    )
  } else {
    check_gips_arguments(
      S = S, number_of_observations = number_of_observations,
      delta = delta, D_matrix = D_matrix, was_mean_estimated = was_mean_estimated,
      perm = perm
    )
  }

  if (!(is.null(optimization_info) || is.list(optimization_info))) {
    rlang::abort(c("There was a problem identified with provided argument:",
      "i" = "The `optimization_info` value must be either a `NULL`, or a list.",
      "x" = paste0(
        "You provided `attr(g, 'optimization_info')` with type ",
        typeof(optimization_info), "."
      )
    ))
  }

  g
}


check_logical_flag <- function(value, name) {
  if (!is.logical(value)) {
    return(c(
      "i" = paste0("`", name, "` must be a logic value (`TRUE` or `FALSE`)."),
      "x" = paste0(
        "You provided `", name, "` with type ",
        typeof(value), "."
      )
    ))
  }

  if (length(value) != 1) {
    return(c(
      "i" = paste0("`", name, "` must be a logic value (`TRUE` or `FALSE`)."),
      "x" = paste0("You provided `", name, "` with length ", length(value), ".")
    ))
  }

  if (is.na(value)) {
    return(c(
      "i" = paste0("`", name, "` must be a logic value (`TRUE` or `FALSE`)."),
      "x" = paste0("You provided `", name, "` as an `NA`.")
    ))
  }

  character(0)
}

check_number_of_observations <- function(number_of_observations,
                                         was_mean_estimated = FALSE) {
  if (is.null(number_of_observations)) {
    return(c(
      "i" = "`number_of_observations` must not be `NULL`.",
      "x" = "Your provided `number_of_observations` is `NULL`."
    ))
  }

  if (!is.numeric(number_of_observations)) {
    return(c(
      "i" = "`number_of_observations` must be a single whole number.",
      "x" = paste0(
        "You provided `number_of_observations` with type `",
        typeof(number_of_observations), "`."
      )
    ))
  }

  if (length(number_of_observations) != 1) {
    return(c(
      "i" = "`number_of_observations` must be a single whole number.",
      "x" = paste0(
        "You provided `number_of_observations` with length ",
        length(number_of_observations), "."
      )
    ))
  }

  if (is.na(number_of_observations)) {
    return(c(
      "i" = "`number_of_observations` must be a single whole number.",
      "x" = "You provided `number_of_observations == NA`."
    ))
  }

  if (is.infinite(number_of_observations)) {
    return(c(
      "i" = "`number_of_observations` must be a single whole number.",
      "x" = "You provided an infinite `number_of_observations`."
    ))
  }

  minimum_number_of_observations <- if (isTRUE(was_mean_estimated)) 2 else 1
  if (number_of_observations < minimum_number_of_observations) {
    if (isTRUE(was_mean_estimated)) {
      return(c(
        "i" = "`number_of_observations` must be at least 2 when `was_mean_estimated` is `TRUE`.",
        "x" = paste0(
          "You provided `number_of_observations == ",
          number_of_observations, "` and `was_mean_estimated == TRUE`."
        )
      ))
    }

    return(c(
      "i" = "`number_of_observations` must be at least 1.",
      "x" = paste0(
        "You provided `number_of_observations == ",
        number_of_observations, "`."
      )
    ))
  }

  if (!is.wholenumber(number_of_observations)) {
    return(c(
      "i" = "`number_of_observations` must be a whole number.",
      "x" = paste0(
        "You provided `number_of_observations == ",
        number_of_observations, "`."
      )
    ))
  }

  character(0)
}

check_S_matrix <- function(S, name = "S") {
  if (ncol(S) != nrow(S)) {
    return(list(
      abort_text = c(
        "i" = "`S` matrix must be a square matrix.",
        "x" = paste0(
          "You provided `S` as a matrix, but with different sizes: ",
          ncol(S), " and ", nrow(S), "."
        )
      ),
      additional_info = 0
    ))
  }

  if (is.list(S)) {
    abort_text <- c(
      "i" = "`S` matrix must be a numeric matrix.",
      "x" = "You supplied a matrix with storage type `list`."
    )
    can_unlist <- length(S) > 0 && all(vapply(S, function(x) {
      is.numeric(x) && !is.complex(x) && length(x) == 1 && is.finite(x)
    }, FALSE))
    if (can_unlist) {
      abort_text <- c(abort_text, "i" = paste0(
        "Each entry is a single number. Convert it with `", name,
        " <- matrix(unlist(", name, "), nrow = nrow(", name,
        "), dimnames = dimnames(", name, "))`."
      ))
    }
    return(list(abort_text = abort_text, additional_info = as.integer(can_unlist)))
  }

  if (!is.numeric(S)) {
    return(list(
      abort_text = c(
        "i" = "`S` matrix must be a numeric matrix.",
        "x" = paste0(
          "You provided `S` as a matrix, but with non-numeric values. Your provided type ",
          typeof(S), "."
        )
      ),
      additional_info = 0
    ))
  }

  if (nrow(S) < 2) {
    return(list(
      abort_text = c(
        "i" = "Models in `gips` require at least two variables (p >= 2).",
        "x" = paste0("You provided `S` with dimensions ", nrow(S), " x ", ncol(S), ".")
      ),
      additional_info = 0
    ))
  }

  if (any(!is.finite(S))) {
    return(list(
      abort_text = c(
        "i" = "`S` matrix must contain only finite values.",
        "x" = "You provided `S` with `NA`, `NaN` or infinite values."
      ),
      additional_info = 0
    ))
  }

  if (!all(S == t(S))) {
    show_symmetrization_hint <- max(abs(S - t(S))) <= 1e-2
    return(list(
      abort_text = c(
        "i" = "`S` matrix must be a symmetric matrix.",
        "x" = "You provided `S` as a matrix, but a non-symmetric one.",
        if (show_symmetrization_hint) c(
          "i" = paste0(
            "If the asymmetry is due to numerical rounding, try `",
            name, " <- (", name, " + t(", name, "))/2`."
          )
        )
      ),
      additional_info = as.integer(show_symmetrization_hint)
    ))
  }

  if (!is.positive.semi.definite.matrix(S)) {
    return(list(
      abort_text = c(
        "i" = "`S` matrix must be positive semi-definite matrix.",
        "x" = "You provided `S` as a symmetric matrix, but a non-positive-semi-definite one."
      ),
      additional_info = 0
    ))
  }

  list(abort_text = character(0), additional_info = 0)
}

check_delta <- function(delta) {
  if (is.null(delta)) {
    return(c(
      "i" = "`delta` must not be `NULL`.",
      "x" = "Your provided `delta` is a `NULL`."
    ))
  }

  if (!is.numeric(delta)) {
    return(c(
      "i" = "`delta` must be a number.",
      "x" = paste0("You provided `delta` with type ", typeof(delta), ".")
    ))
  }

  if (length(delta) != 1) {
    return(c(
      "i" = "`delta` must be a single number.",
      "x" = paste0("You provided `delta` with length ", length(delta), ".")
    ))
  }

  if (is.na(delta)) {
    return(c(
      "i" = "`delta` must not be `NA`.",
      "x" = "You provided `delta == NA`."
    ))
  }

  if (!is.finite(delta)) {
    return(c(
      "i" = "`delta` must be finite.",
      "x" = "You provided an infinite `delta`."
    ))
  }

  if (delta <= 1) {
    return(c(
      "i" = "`delta` must be strictly bigger than 1.",
      "x" = paste0("You provided `delta == ", delta, "`.")
    ))
  }

  character(0)
}

check_D_matrix <- function(D_matrix, p) {
  if (!(is.null(D_matrix) || is.matrix(D_matrix))) {
    return(c(
      "i" = "`D_matrix` must either be `NULL` or a matrix.",
      "x" = paste0(
        "You provided `D_matrix` with type ",
        typeof(D_matrix), "."
      )
    ))
  }

  if (!is.null(D_matrix) && !is.numeric(D_matrix)) {
    return(c(
      "i" = "`D_matrix` must be a numeric matrix.",
      "x" = paste0("You provided `D_matrix` with type ", typeof(D_matrix), ".")
    ))
  }

  if (!(is.null(D_matrix) || ncol(D_matrix) == nrow(D_matrix))) {
    return(c(
      "i" = "`D_matrix` must either be `NULL` or a square matrix.",
      "x" = paste0(
        "You provided `D_matrix` as a matrix, but with different sizes: ",
        ncol(D_matrix), " and ", nrow(D_matrix), "."
      )
    ))
  }

  if (!(is.null(D_matrix) || p == ncol(D_matrix))) {
    return(c(
      "i" = "`D_matrix` must either be `NULL` or have the same shape as `S`.",
      "x" = paste0(
        "You provided an `S` matrix with ",
        p, " columns and rows, but also `D_matrix` with shape ",
        ncol(D_matrix), " and ", nrow(D_matrix), "."
      )
    ))
  }

  if (any(is.nan(D_matrix))) {
    return(c(
      "i" = "`D_matrix` must not contain any `NaN`s.",
      "x" = "You provided `D_matrix` with `NaN`s!"
    ))
  }

  if (anyNA(D_matrix)) {
    return(c(
      "i" = "`D_matrix` must not contain any `NA`s.",
      "x" = "You provided `D_matrix` with `NA`s!"
    ))
  }

  if (any(is.infinite(D_matrix))) {
    return(c(
      "i" = "`D_matrix` must not contain any infinite values.",
      "x" = "You provided `D_matrix` with infinite values!"
    ))
  }
  
  if (!(is.null(D_matrix) || all(D_matrix == t(D_matrix)))) {
    show_symmetrization_hint <- max(abs(D_matrix - t(D_matrix))) <= 1e-2
    return(c(
      "i" = paste0(
        "`D_matrix` must either be `NULL` or a symmetric matrix.",
        if (show_symmetrization_hint) {
          " If the asymmetry is due to numerical rounding, try `D_matrix <- (D_matrix + t(D_matrix))/2`."
        } else ""
      ),
      "x" = "You provided `D_matrix` as a matrix, but a non-symmetric one."
    ))
  }
  
  if (!(is.null(D_matrix) || is.positive.definite.matrix(D_matrix))) {
    return(c(
      "i" = "`D_matrix` must either be `NULL` or a positive-definite matrix.",
      "x" = "The supplied `D_matrix` is not numerically positive definite."
    ))
  }

  character(0)
}

check_permutation_argument <- function(perm, S, name) {
  if (!(permutations::is.cycle(perm) || inherits(perm, "gips_perm"))) {
    return(c(
      "i" = paste0(
        "`", name, "` must be the output of `gips_perm()` function, ",
        "or of a `cycle` class from `permutations` package."
      ),
      "x" = paste0(
        "You provided `", name, "` with `class(", name, ") == (",
        paste(class(perm), collapse = ", "),
        ")`."
      )
    ))
  }

  if (!(permutations::is.cycle(perm) || attr(perm, "size") == ncol(S))) {
    return(c(
      "i" = paste0(
        "`", name, "` must have the `size` attribute equal to ",
        "the shape of a square matrix `S`"
      ),
      "x" = paste0(
        "You provided `", name, "` with `size == ",
        attr(perm, "size"),
        "`, but the `S` matrix You provided has ",
        ncol(S), " columns."
      )
    ))
  }

  character(0)
}

check_max_iter <- function(max_iter) {
  if (!is.numeric(max_iter) || length(max_iter) != 1 || is.na(max_iter) ||
      !(is.infinite(max_iter) || is.wholenumber(max_iter))) {
    return(c(
      "i" = "`max_iter` must be either infinite (for hill_climbing optimizer) or a whole number.",
      "x" = paste0("You provided `max_iter == ", paste(max_iter, collapse = ", "), "`.")
    ))
  }

  if (max_iter < 2) {
    return(c(
      "i" = "`max_iter` must be at least 2.",
      "x" = paste0("You provided `max_iter == ", max_iter, "`.")
    ))
  }

  character(0)
}

abort_on_argument_problems <- function(abort_text, additional_info = 0) {
  if (length(abort_text) == 0) {
    return(invisible(NULL))
  }

  abort_text <- c(
    paste0(
      "There were ", (length(abort_text) - additional_info) / 2,
      " problems identified with the provided arguments:"
    ),
    abort_text
  )

  if (length(abort_text) > 11) {
    abort_text <- c(
      abort_text[1:11],
      paste0("... and ", (length(abort_text) - 1) / 2 - 5, " more problems")
    )
  }

  abort_text <- c(
    abort_text,
    ">" = "If you think you've found a bug in a package, please open an ISSUE on https://github.com/PrzeChoj/gips/issues"
  )

  rlang::abort(abort_text)
}


#' Validate arguments for gips constructor and validator
#'
#' Internal function to validate arguments passed to gips() and validate_gips().
#'
#' @param S The empirical covariance matrix
#' @param number_of_observations Number of observations
#' @param delta Bayesian hyperparameter
#' @param D_matrix Bayesian hyperparameter matrix
#' @param was_mean_estimated Whether the mean was estimated
#' @param perm Starting or provided permutation
#'
#' @returns Invisibly. Throws an error if validation fails.
#'
#' @keywords internal
#' 
#' @noRd
check_gips_arguments <- function(S, number_of_observations, delta, D_matrix,
                                 was_mean_estimated, perm) {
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
  abort_text <- c(abort_text, check_permutation_argument(perm, S, "perm"))
  
  abort_on_argument_problems(abort_text, S_check$additional_info)
  
  invisible(NULL)
}


#' Validate arguments for find_MAP and optimization functions
#'
#' Internal function to validate arguments passed to optimization functions.
#'
#' @param S The empirical covariance matrix
#' @param number_of_observations Number of observations
#' @param delta Bayesian hyperparameter
#' @param D_matrix Bayesian hyperparameter matrix
#' @param was_mean_estimated Whether the mean was estimated
#' @param max_iter Maximum number of iterations
#' @param start_perm Starting permutation
#' @param return_probabilities Whether to return probabilities
#' @param save_all_perms Whether to save all permutations
#' @param show_progress_bar Whether to show a progress bar
#'
#' @returns Invisibly. Throws an error if validation fails.
#'
#' @keywords internal
#' 
#' @noRd
check_find_MAP_arguments <- function(S, number_of_observations, max_iter, start_perm,
                                     delta, D_matrix, was_mean_estimated,
                                     return_probabilities, save_all_perms, show_progress_bar) {
  if (!is.matrix(S) && !is.list(S)) {
    rlang::abort(c("There was a problem identified with provided S argument:",
      "i" = "`S` must be a matrix.",
      "x" = paste0(
        "You provided `S` with type ",
        typeof(S), "."
      )
    ))
  }

  # For multi-sample (list S), the detailed validation was done in gips().
  if (is.list(S) && !is.matrix(S)) {
    abort_text <- character(0)
    abort_text <- c(abort_text, check_max_iter(max_iter))
    abort_text <- c(abort_text, check_logical_flag(was_mean_estimated, "was_mean_estimated"))
    abort_text <- c(abort_text, check_logical_flag(return_probabilities, "return_probabilities"))
    abort_text <- c(abort_text, check_logical_flag(save_all_perms, "save_all_perms"))
    abort_text <- c(abort_text, check_logical_flag(show_progress_bar, "show_progress_bar"))
    if (length(abort_text) > 0) {
      rlang::abort(c("There were problems identified with the provided arguments:", abort_text))
    }
    if (return_probabilities && !save_all_perms) {
      rlang::abort(c("There was a problem identified with the provided arguments:",
        "i" = "For calculations of probabilities, all perms have to be available after the optimization process.",
        "x" = "You provided `return_probabilities == TRUE` and `save_all_perms == FALSE`!",
        "i" = "Did you want to set `save_all_perms = TRUE`?"
      ))
    }
    return(invisible(NULL))
  }

  abort_text <- character(0)
  S_check <- check_S_matrix(S)
  abort_text <- c(abort_text, S_check$abort_text)
  
  abort_text <- c(abort_text, check_number_of_observations(number_of_observations, was_mean_estimated))
  abort_text <- c(abort_text, check_max_iter(max_iter))
  abort_text <- c(abort_text, check_permutation_argument(start_perm, S, "start_perm"))
  abort_text <- c(abort_text, check_delta(delta))
  abort_text <- c(abort_text, check_D_matrix(D_matrix, ncol(S)))
  abort_text <- c(abort_text, check_logical_flag(was_mean_estimated, "was_mean_estimated"))
  abort_text <- c(abort_text, check_logical_flag(return_probabilities, "return_probabilities"))
  abort_text <- c(abort_text, check_logical_flag(save_all_perms, "save_all_perms"))
  abort_text <- c(abort_text, check_logical_flag(show_progress_bar, "show_progress_bar"))
  
  abort_on_argument_problems(abort_text, S_check$additional_info)

  if (return_probabilities && !save_all_perms) {
    rlang::abort(c("There was a problem identified with the provided arguments:",
      "i" = "For calculations of probabilities, all perms have to be available after the optimization process.",
      "x" = "You provided `return_probabilities == TRUE` and `save_all_perms == FALSE`!",
      "i" = "Did you want to set `save_all_perms = TRUE`?",
      "i" = "Did you want to set `return_probabilities = FALSE`?",
      "!" = "Remember that setting `return_probabilities == TRUE` can be computationally costly."
    ))
  }
  
  invisible(NULL)
}


# ---- Multi-sample helpers ---------------------------------------------------

#' Check whether x is a list of matrices
#'
#' @noRd
list_of_matrices_check <- function(x) {
  if (!is.list(x)) {
    return(FALSE)
  }
  if (length(x) == 0) {
    return(FALSE)
  }
  for (y in x) {
    if (!is.matrix(y)) {
      return(FALSE)
    }
  }
  return(TRUE)
}


check_multi_S_list <- function(Ss) {
  if (!list_of_matrices_check(Ss)) {
    rlang::abort(c(
      "There was a problem identified with the provided S argument:",
      "i" = "For multi-sample `gips`, `S` must be a non-empty list of matrices.",
      "x" = "Not all elements of `S` are valid matrices."
    ))
  }

  first_dim <- dim(Ss[[1]])
  same_dimensions <- all(vapply(Ss, function(S) identical(dim(S), first_dim), FALSE))
  if (!same_dimensions) {
    rlang::abort(c(
      "There was a problem identified with the provided S argument:",
      "i" = "All matrices in `S` must have the same dimensions.",
      "x" = "Not all matrices in `S` have the same number of rows and columns."
    ))
  }

  invisible(NULL)
}


check_multi_numbers_of_observations <- function(numbers_of_observations, G,
                                                was_mean_estimated = FALSE) {
  if (is.null(numbers_of_observations)) {
    return(c(
      "i" = "`number_of_observations` must not be `NULL`.",
      "x" = "Your provided `number_of_observations` is `NULL`."
    ))
  }

  if (!is.numeric(numbers_of_observations)) {
    return(c(
      "i" = "`number_of_observations` must be a numeric vector with one whole-number entry per matrix in `S`.",
      "x" = paste0(
        "You provided `number_of_observations` with type `",
        typeof(numbers_of_observations), "`."
      )
    ))
  }

  if (length(numbers_of_observations) != G) {
    return(c(
      "i" = "`number_of_observations` must have one whole-number entry per matrix in `S`.",
      "x" = paste0(
        "You provided `S` with ", G, " matrices but `number_of_observations` has length ",
        length(numbers_of_observations), "."
      )
    ))
  }

  unlist(
    lapply(numbers_of_observations, check_number_of_observations,
           was_mean_estimated = was_mean_estimated),
    use.names = TRUE
  )
}


check_multi_delta <- function(delta, G) {
  if (is.null(delta)) {
    return(c(
      "i" = "`delta` must not be `NULL`.",
      "x" = "Your provided `delta` is a `NULL`."
    ))
  }

  if (!is.numeric(delta)) {
    return(c(
      "i" = "`delta` must be a single number or a numeric vector with one entry per matrix in `S`.",
      "x" = paste0("You provided `delta` with type ", typeof(delta), ".")
    ))
  }

  if (!(length(delta) == 1 || length(delta) == G)) {
    return(c(
      "i" = "`delta` must be a single number or a numeric vector with one entry per matrix in `S`.",
      "x" = paste0(
        "You provided `S` with ", G, " matrices but `delta` has length ",
        length(delta), "."
      )
    ))
  }

  delta <- if (length(delta) == 1) rep(delta, G) else delta
  unlist(lapply(delta, check_delta), use.names = TRUE)
}


normalize_multi_delta <- function(delta, G) {
  if (length(delta) == 1) {
    rep(delta, G)
  } else {
    delta
  }
}


check_multi_D_matrices <- function(D_matrices, Ss) {
  G <- length(Ss)
  if (is.null(D_matrices)) {
    return(character(0))
  }

  if (!is.list(D_matrices)) {
    provided <- if (is.matrix(D_matrices)) {
      "a matrix"
    } else {
      paste0("type ", typeof(D_matrices))
    }
    return(c(
      "i" = "`D_matrix` must be `NULL` or a list with one matrix per matrix in `S`.",
      "x" = paste0("You provided `D_matrix` as ", provided, ".")
    ))
  }

  if (length(D_matrices) != G) {
    return(c(
      "i" = "`D_matrix` must have one matrix per matrix in `S`.",
      "x" = paste0(
        "You provided `S` with ", G, " matrices but `D_matrix` has length ",
        length(D_matrices), "."
      )
    ))
  }

  unlist(
    lapply(seq_len(G), function(i) {
      if (is.null(D_matrices[[i]])) {
        return(c(
          "i" = "Each element of `D_matrix` must be a matrix.",
          "x" = paste0("You provided `D_matrix[[", i, "]]` as `NULL`.")
        ))
      }
      problems <- check_D_matrix(D_matrices[[i]], ncol(Ss[[i]]))
      if (length(problems) > 0) {
        problems[1] <- paste0("In `D_matrix[[", i, "]]`: ", problems[1])
      }
      problems
    }),
    use.names = TRUE
  )
}


#' Validate arguments for the multi-sample gips constructor and validator
#'
#' @noRd
check_gips_mult_arguments <- function(Ss, numbers_of_observations, delta,
                                       D_matrices, was_mean_estimated, perm) {
  check_multi_S_list(Ss)
  G <- length(Ss)
  abort_text <- character(0)
  additional_info <- 0

  for (i in seq_len(G)) {
    S_name <- paste0("S[[", i, "]]")
    S_check <- check_S_matrix(Ss[[i]], name = S_name)
    if (length(S_check$abort_text) > 0) {
      S_check$abort_text[1] <- paste0("In `", S_name, "`: ", S_check$abort_text[1])
    }
    abort_text <- c(abort_text, S_check$abort_text)
    additional_info <- additional_info + S_check$additional_info
  }

  abort_text <- c(abort_text, check_multi_numbers_of_observations(
    numbers_of_observations, G, was_mean_estimated
  ))
  abort_text <- c(abort_text, check_multi_delta(delta, G))
  abort_text <- c(abort_text, check_multi_D_matrices(D_matrices, Ss))
  abort_text <- c(abort_text, check_logical_flag(was_mean_estimated, "was_mean_estimated"))
  abort_text <- c(abort_text, check_permutation_argument(perm, Ss[[1]], "perm"))

  abort_on_argument_problems(abort_text, additional_info)

  invisible(list(delta = normalize_multi_delta(delta, G)))
}
