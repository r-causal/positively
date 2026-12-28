# S7 methods defined here are wired up at load time by S7::methods_register().

#' The extrapolation diagnostic result class
#'
#' `extrapolation_result` is the S7 class returned by [check_extrapolation()]. It
#' extends [positivity_diagnostic] with the geometric variability radius and a
#' flag recording whether the convex-hull test ran. It is created internally and
#' is not constructed directly by users.
#'
#' @keywords internal
#' @noRd
extrapolation_result <- new_class(
  "extrapolation_result",
  parent = positivity_diagnostic,
  properties = list(
    geometric_variability = class_double,
    hull_run = class_logical
  ),
  validator = function(self) {
    if (length(self@geometric_variability) != 1) {
      "@geometric_variability must be a single value"
    } else if (length(self@hull_run) != 1) {
      "@hull_run must be a single value"
    }
  }
)

#' Diagnose extrapolation for binary exposures with Gower distances and the
#' convex hull
#'
#' `check_extrapolation()` implements the extrapolation diagnostics of King and
#' Zeng (2006) for binary point exposures. It measures, for every observation,
#' how well the opposite exposure group covers its position in covariate space,
#' using Gower distances that handle mixed numeric and categorical covariates,
#' and it optionally tests convex-hull membership against the opposite group.
#'
#' @details
#' Estimating a causal contrast requires comparing treated and untreated units
#' with similar covariates. A lack of nearby observations in the opposite
#' exposure group can make a causal contrast sensitive to outcome-model
#' assumptions, the concern framed by Petersen and colleagues (2012) and by King
#' and Zeng (2006).
#'
#' The Gower distance between two rows is the mean over covariates of a
#' per-covariate distance: for a numeric covariate, the absolute difference
#' divided by the pooled sample range; for a factor, character, or logical
#' covariate, one when the values differ and zero when they agree. Distances
#' therefore lie in `[0, 1]` and mixed covariate types combine on a common
#' scale. Because the denominator is the sample range, a single extreme
#' covariate value rescales every distance on that axis.
#'
#' Geometric variability is half the mean of all entries in the Gower distance
#' matrix, the quantity of Cuadras and Arenas (1990) that the WhatIf software
#' uses. Three per-unit statistics are reported: `gower_min` (distance to the
#' nearest opposite-group unit), `gower_mean` (mean distance to the opposite
#' group), and `frac_nearby` (the fraction of the opposite group within `nearby`
#' geometric variabilities). Large `gower_min` values and small `frac_nearby`
#' values indicate limited local support, and the extent of limited support can
#' differ between exposure groups.
#'
#' The `nearby` argument controls only the radius used to calculate
#' `frac_nearby`. The support flag uses a fixed radius of one geometric
#' variability. Specifically, `low_support` is `TRUE` when
#' `gower_min > geometric_variability`, and `prop_supported` is the proportion
#' of observations for which `low_support` is `FALSE`. The per-group
#' `prop_supported` reported by [summary()], the `prop_supported` statistic in
#' [glance()], and the print method all use this definition.
#'
#' If all covariates are constant, all Gower distances and the geometric
#' variability are zero. Every observation therefore meets the distance-based
#' support criterion, with `gower_min = 0` and `frac_nearby = 1`. Constant
#' numeric covariates likewise contribute zero distance on their own axis
#' without affecting the others.
#'
#' An observation is inside the opposite group's convex hull if its numeric
#' covariate values can be expressed as a weighted average of that group's
#' covariate values, using non-negative weights that sum to one. The function
#' solves this as a linear-programming feasibility problem. The test excludes
#' categorical covariates. In high dimensions, few observations may fall inside
#' the hull even when the groups overlap well (D'Amour and colleagues, 2021). By
#' default, the test runs when there are 1 to 10 numeric covariates and
#' \pkg{lpSolve} is installed. Otherwise, `in_hull` is `NA`.
#' Setting `hull = TRUE` forces the test to run and warns when the dimension is
#' high; `hull = FALSE` skips it.
#'
#' @param .data A data frame.
#' @param .exposure The binary exposure column, selected with data-masking.
#'   `check_extrapolation()` aborts unless the exposure has exactly two distinct
#'   values, whether that type is detected or declared through `exposure_type`.
#' @param .covariates The covariate columns, selected with tidyselect. Numeric
#'   and categorical covariates are both supported by the Gower distance.
#' @param nearby The reference radius as a multiple of the geometric variability.
#'   An observation counts an opposite-group unit as nearby when their Gower
#'   distance is at most `nearby` times the geometric variability. A single
#'   positive number, defaulting to `1`.
#' @param hull Whether to run the convex-hull membership test. `NULL` (the
#'   default) runs it automatically when there is at least one and at most ten
#'   numeric covariates and \pkg{lpSolve} is installed, and skips it otherwise.
#'   `TRUE` forces it to run, aborting when \pkg{lpSolve} is not installed and
#'   warning when there are no numeric covariates or the dimension is high.
#'   `FALSE` skips it.
#' @param exposure_type One of `"auto"` (detect from the data, the default) or
#'   `"binary"`. Both require exactly two distinct exposure values. The explicit
#'   setting is available for consistency with the other diagnostics.
#'
#' @return An `extrapolation_result` object, an S7 subclass of
#'   [positivity_diagnostic]. Its `@results` tibble has one row per observation
#'   with columns `.id` (the row index), `exposure` (the exposure value),
#'   `frac_nearby`, `gower_min`, `gower_mean`, `in_hull` (the hull membership
#'   flag, or `NA` when the hull test did not run), and `low_support` (`TRUE`
#'   when the nearest opposite-group unit lies farther away than one geometric
#'   variability). It also carries the scalar properties
#'   `@geometric_variability` and `@hull_run`.
#'
#'   [summary()] aggregates the results by exposure group, returning one row per
#'   exposure level with the columns `exposure`, `n`, `mean_gower_min`,
#'   `prop_supported` (the proportion of observations with an opposite-group
#'   unit within one geometric variability; see Details), and `prop_in_hull`
#'   (the fraction inside the opposite group's hull, `NA` when the hull test
#'   did not run).
#'
#'   [generics::glance()] returns a one-row tibble with `n` (the sample size),
#'   `nearby`, `geometric_variability`, `mean_frac_nearby`, `prop_supported`,
#'   `hull_run` (kept logical), and `prop_in_hull`, which is `NA` when the hull
#'   test did not run. `prop_supported` is the proportion of observations with
#'   an opposite-group unit within one geometric variability, and
#'   `prop_in_hull` is the proportion inside the opposite group's convex hull.
#'   The two measure support in different ways, so both are reported.
#'
#' @references
#' King G, Zeng L (2006). The Dangers of Extreme Counterfactuals.
#' *Political Analysis*, 14(2):131-159. \doi{10.1093/pan/mpj004}
#'
#' Petersen ML, Porter KE, Gruber S, Wang Y, van der Laan MJ (2012). Diagnosing
#' and responding to violations in the positivity assumption.
#' *Statistical Methods in Medical Research*, 21(1):31-54.
#' \doi{10.1177/0962280210386207}
#'
#' Cuadras CM, Arenas C (1990). A distance based regression model for
#' prediction with mixed data. *Communications in Statistics - Theory and
#' Methods*, 19(6):2261-2279. \doi{10.1080/03610929008830319}
#'
#' D'Amour A, Ding P, Feller A, Lei L, Sekhon J (2021). Overlap in Observational
#' Studies with High-Dimensional Covariates. *Journal of Econometrics*,
#' 221(2):644-654. \doi{10.1016/j.jeconom.2019.10.014}
#'
#' @examples
#' set.seed(1)
#' n <- 100
#' x1 <- rnorm(n)
#' x2 <- rnorm(n)
#' exposure <- rbinom(n, 1, plogis(0.5 * x1 - 0.5 * x2))
#' df <- data.frame(exposure = exposure, x1 = x1, x2 = x2)
#'
#' # hull = FALSE keeps the example free of the optional lpSolve dependency.
#' result <- check_extrapolation(df, exposure, c(x1, x2), hull = FALSE)
#' result
#'
#' @export
check_extrapolation <- function(
  .data,
  .exposure,
  .covariates,
  nearby = 1,
  hull = NULL,
  exposure_type = c("auto", "binary")
) {
  validate_data_frame(.data)
  validate_positive_number(nearby, arg_name = "nearby")
  if (!is.null(hull) && !rlang::is_bool(hull)) {
    abort(
      "{.arg hull} must be `NULL`, `TRUE`, or `FALSE`.",
      error_class = "positively_type_error"
    )
  }

  exposure_pos <- eval_select_column(
    rlang::enquo(.exposure),
    .data,
    ".exposure"
  )
  exposure_name <- names(exposure_pos)
  exposure_vec <- .data[[exposure_pos]]
  if (anyNA(exposure_vec)) {
    abort(
      "{.arg .exposure} must not contain missing values.",
      error_class = "positively_missing_error"
    )
  }

  n <- nrow(.data)
  if (n < 2) {
    abort(
      "{.arg .data} must have at least two observations, not {n}.",
      error_class = "positively_size_error"
    )
  }

  # exposure_type grants no new capability here: detect_exposure_type() reads any
  # two-valued column as binary, so declaring "binary" can never unlock a call
  # that "auto" rejects. It is accepted so that every diagnostic takes the same
  # argument. Resolving through resolve_exposure_type() is not inert, though: the
  # resolved type is checked against the column on both paths, and a one-level
  # factor, which detection also calls binary, would otherwise reach the Gower
  # step with an empty opposite group and report infinite distances rather than
  # abort.
  exposure_type <- resolve_exposure_type(
    exposure_type,
    exposure_vec,
    supported = diagnostic_supported_types()[["extrapolation"]],
    fn = "check_extrapolation"
  )

  covariate_pos <- eval_select_columns(
    rlang::enquo(.covariates),
    .data,
    ".covariates"
  )
  validate_column_selection(covariate_pos, ".covariates")
  covariate_names <- names(covariate_pos)
  missing_covariates <- covariate_names[vapply(
    covariate_names,
    function(column) anyNA(.data[[column]]),
    logical(1)
  )]
  if (length(missing_covariates) > 0) {
    abort(
      c(
        "{.arg .covariates} must not contain missing values.",
        x = "Missing values in {.val {missing_covariates}}."
      ),
      error_class = "positively_missing_error"
    )
  }
  unsupported_covariates <- covariate_names[vapply(
    covariate_names,
    function(column) {
      values <- .data[[column]]
      !(is.numeric(values) ||
        is.logical(values) ||
        is.factor(values) ||
        is.character(values))
    },
    logical(1)
  )]
  if (length(unsupported_covariates) > 0) {
    abort(
      c(
        "{.arg .covariates} must select numeric, logical, factor, or character columns.",
        x = "{.val {unsupported_covariates}} {?is/are} another type.",
        i = "Convert date or other ordered columns to numeric first."
      ),
      error_class = "positively_type_error"
    )
  }
  validate_finite_columns(.data, covariate_names, ".covariates")

  covariates <- .data[covariate_pos]
  gv <- geometric_variability(gower_total_distance(covariates), n)
  radius <- nearby * gv

  group <- match(exposure_vec, sort(unique(exposure_vec)))
  chunk_size <- gower_chunk_threshold()
  if (n > chunk_size) {
    alert_info(
      "Computing Gower distances for {n} observations in row chunks of {chunk_size}."
    )
  }
  stats <- gower_support_stats(covariates, group, radius, chunk_size)

  is_numeric_column <- vapply(covariates, is.numeric, logical(1))
  n_numeric <- sum(is_numeric_column)
  hull_run <- resolve_hull(hull, n_numeric)
  if (hull_run) {
    numeric_covariates <- as.matrix(covariates[is_numeric_column])
    in_hull <- hull_membership(numeric_covariates, group)
  } else {
    in_hull <- rep(NA, n)
  }

  results <- tibble::tibble(
    .id = seq_len(n),
    exposure = exposure_vec,
    frac_nearby = stats$frac_nearby,
    gower_min = stats$gower_min,
    gower_mean = stats$gower_mean,
    in_hull = in_hull,
    # The single definition of per-unit support: the per-group summary,
    # glance(), and the print method all derive prop_supported from the
    # complement of this column. It reads the Gower distance rather than the
    # hull so that it is always defined, since the hull test is skipped by
    # default above hull_max_p and a hull-derived column would then be missing
    # entirely.
    low_support = stats$gower_min > gv
  )

  extrapolation_result(
    results = results,
    exposure = exposure_name,
    exposure_type = exposure_type,
    n = as.integer(n),
    params = list(nearby = nearby, hull = hull, n_numeric = n_numeric),
    call = rlang::current_call(),
    geometric_variability = gv,
    hull_run = hull_run
  )
}

# The largest numeric-covariate dimension at which the convex-hull test runs
# automatically; above it the finite-sample hull is degenerate.
hull_max_p <- 10L

#' Decide whether the convex-hull test should run
#'
#' Resolves the `hull` argument against the numeric-covariate dimension and the
#' availability of \pkg{lpSolve}. `NULL` runs the test automatically for at most
#' `hull_max_p` numeric covariates when \pkg{lpSolve} is installed; `TRUE` forces
#' it, aborting without \pkg{lpSolve} and warning at high dimension; `FALSE`
#' skips it.
#'
#' @param hull The user-supplied `hull` argument: `NULL`, `TRUE`, or `FALSE`.
#' @param n_numeric The number of numeric covariates.
#'
#' @return A single logical value: whether to run the hull test.
#' @keywords internal
#' @noRd
resolve_hull <- function(hull, n_numeric, call = rlang::caller_env()) {
  if (isFALSE(hull)) {
    return(FALSE)
  }
  if (n_numeric < 1) {
    if (isTRUE(hull)) {
      warn(
        "The convex-hull test needs at least one numeric covariate; skipping it.",
        warning_class = "positively_hull_covariate_warning",
        call = call
      )
    }
    return(FALSE)
  }
  if (isTRUE(hull)) {
    if (!rlang::is_installed("lpSolve")) {
      abort(
        c(
          "The convex-hull test requires the {.pkg lpSolve} package.",
          i = "Install {.pkg lpSolve} or set {.code hull = FALSE}."
        ),
        error_class = "positively_missing_package_error",
        call = call
      )
    }
    if (n_numeric > hull_max_p) {
      warn(
        c(
          "The convex-hull test may be uninformative with more than {hull_max_p} numeric covariates.",
          i = "With {n_numeric} numeric covariates, few observations may fall inside the hull even when the groups overlap well."
        ),
        warning_class = "positively_hull_dimension_warning",
        call = call
      )
    }
    return(TRUE)
  }
  # hull is NULL: run automatically only when the test is defensible.
  if (n_numeric > hull_max_p) {
    alert_info(
      "Skipping the convex-hull test: it runs automatically only with up to {hull_max_p} numeric covariates, and {n_numeric} were supplied. Set {.code hull = TRUE} to run it anyway."
    )
    return(FALSE)
  }
  if (!rlang::is_installed("lpSolve")) {
    alert_info(
      "Skipping the convex-hull test: the {.pkg lpSolve} package is not installed."
    )
    return(FALSE)
  }
  TRUE
}

# ---- Methods --------------------------------------------------------------

method(summary, extrapolation_result) <- function(object, ...) {
  results <- object@results
  levels_exposure <- sort(unique(results$exposure))
  # frac_nearby has no per-group mean worth reporting: it is the fraction of the
  # opposite group within the radius, so the group-0 mean is the count of nearby
  # cross-group pairs over n0 * n1 and the group-1 mean is the same quantity
  # with its factors swapped. The two are equal by construction. The per-unit
  # column stays in @results, where it does distinguish units.
  rows <- lapply(levels_exposure, function(level) {
    in_group <- results$exposure == level
    tibble::tibble(
      exposure = level,
      n = sum(in_group),
      mean_gower_min = mean(results$gower_min[in_group]),
      prop_supported = mean(!results$low_support[in_group]),
      # The hull fraction is unknown rather than zero when the test did not run.
      prop_in_hull = if (object@hull_run) {
        mean(results$in_hull[in_group])
      } else {
        NA_real_
      }
    )
  })
  vctrs::vec_rbind(!!!rows)
}

method(glance, extrapolation_result) <- function(x, ...) {
  results <- x@results
  tibble::tibble(
    n = x@n,
    nearby = x@params$nearby,
    geometric_variability = x@geometric_variability,
    mean_frac_nearby = mean(results$frac_nearby),
    prop_supported = mean(!results$low_support),
    hull_run = x@hull_run,
    # The hull fraction is unknown rather than zero when the test did not run.
    prop_in_hull = if (x@hull_run) mean(results$in_hull) else NA_real_
  )
}

method(statistic_thresholds, extrapolation_result) <- function(x) {
  # prop_supported is the fraction of units whose nearest opposite unit lies
  # within one geometric variability, so its cut is that distance, stated in the
  # units of the per-unit quantity it cuts rather than as a proportion.
  #
  # mean_frac_nearby is unpaired because the radius decides which pairs are
  # counted at all rather than being a line a value crossed. It cuts a pairwise
  # distance two levels below the fraction, where the geometric variability cuts
  # the per-unit quantity prop_supported aggregates directly. prop_in_hull is
  # unpaired because a containment test has no numeric cut behind it.
  c(prop_supported = x@geometric_variability)
}

method(diagnostic_label, extrapolation_result) <- function(x) {
  "Extrapolation"
}

method(diagnostic_headline, extrapolation_result) <- function(x) {
  results <- x@results
  n_supported <- sum(!results$low_support)
  # The two readings disagree by however many units fall inside one geometric
  # variability of an opposite unit yet outside the opposite hull, so both are
  # stated and neither stands in for the other.
  hull <- if (x@hull_run) {
    cli::format_inline(
      "; {sum(results$in_hull)} of {x@n} fall in the opposite hull"
    )
  } else {
    ""
  }
  c(
    cli::format_inline(
      "Geometric variability {round(x@geometric_variability, 3)}"
    ),
    paste0(
      cli::format_inline(
        "{n_supported} of {x@n} have an opposite-exposure unit within one geometric variability"
      ),
      hull
    )
  )
}

method(print, extrapolation_result) <- function(x, ...) {
  results <- x@results
  gv <- x@geometric_variability
  n_supported <- sum(!results$low_support)
  cat_cli({
    cli::cli_h1("{diagnostic_label(x)}")
    cli::cli_text("Exposure: {.val {x@exposure}} ({x@exposure_type})")
    cli::cli_text("Observations: {x@n}")
    cli::cli_text("Geometric variability: {round(gv, 3)}")
    cli::cli_text(
      "Nearby radius ({x@params$nearby} x geometric variability): {round(x@params$nearby * gv, 3)}"
    )
    cli::cli_text(
      "Mean fraction nearby: {round(mean(results$frac_nearby), 3)}"
    )
    cli::cli_text(
      "Within one geometric variability of the opposite group: {n_supported} of {x@n}"
    )
    if (x@hull_run) {
      n_in_hull <- sum(results$in_hull)
      cli::cli_text("In opposite-group hull: {n_in_hull} of {x@n}")
    } else {
      cli::cli_text("Convex-hull test: not run")
    }
  })
  invisible(x)
}
