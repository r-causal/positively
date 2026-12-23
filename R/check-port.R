# S7 methods defined here are wired up at load time by S7::methods_register().

#' The PoRT subgroup diagnostic result class
#'
#' `port_result` is the S7 class returned by [check_port()] and
#' [check_port_seq()]. It extends [positivity_diagnostic] with the fitted
#' regression trees and the resolved low-support rule parameters. It is created
#' internally and is not constructed directly by users.
#'
#' @usage NULL
#' @keywords internal
#' @noRd
port_result <- new_class(
  "port_result",
  parent = positivity_diagnostic,
  properties = list(
    trees = class_list,
    alpha = class_double,
    beta = class_double,
    censoring_beta = class_double,
    gamma = class_double
  ),
  validator = function(self) {
    if (length(self@alpha) != 1) {
      "@alpha must be a single value"
    } else if (length(self@beta) < 1) {
      "@beta must hold at least one threshold"
    } else if (length(self@gamma) != 1) {
      "@gamma must be a single value"
    }
  }
)

#' Identify subgroups with limited exposure support using PoRT
#'
#' `check_port()` implements the positivity regression tree (PoRT) algorithm of
#' Danelian et al. (2023). It fits regression trees with the exposure as the
#' response and applies a subgroup size and prevalence rule to identify regions
#' where an exposure level is rare or absent.
#'
#' @details
#' PoRT searches for subgroups, defined by covariate splits, in which an
#' exposure level is rare or absent. For a binary
#' exposure the response is the indicator of the higher exposure level; for a
#' categorical exposure the algorithm runs once per level with a one-versus-rest
#' indicator; for a continuous exposure the exposure is first categorized into
#' `n_bins` quantile bins (or the bins implied by `breaks`) and each bin is
#' treated as a level. Covariates enter the trees unchanged: `rpart` splits
#' numeric covariates at data-driven thresholds and groups factor levels, so no
#' covariate categorization is performed here.
#'
#' The regression trees follow the control values quoted by Danelian et al.: a
#' minimum of 20 observations to attempt a split, at least six observations in a
#' leaf, a maximum depth of 30, and no cost-complexity pruning (`cp = 0`), so
#' that the largest number of divisions is retained. The minimum leaf size is
#' set to six to match Danelian et al. The default calculation in `rpart`,
#' `round(minsplit / 3)`, would give seven. The `alpha` argument separately
#' controls the minimum subgroup size for a low-support flag.
#'
#' PoRT first searches for candidate subgroups and then applies a low-support
#' rule. A subgroup qualifies if it contains at least a fraction `alpha` of the
#' sample and its exposure prevalence is at most `beta` or at least
#' `1 - beta`. Both thresholds are inclusive, as in the authors' reference
#' implementation, so at the default `beta = 0.05` a subgroup with 2 of 40
#' subjects exposed has low support. Once a node meets the low-support
#' criteria, its descendants are omitted from the report. This retains the
#' broadest qualifying subgroup along that branch. The classification rule is
#' deterministic for a given fitted tree.
#'
#' The parameter `gamma` limits the number of covariates considered together in
#' the search, as in Danelian et al. Step one fits one tree per single
#' covariate; covariates that produce a low-support subgroup are removed, and
#' step `k` fits one tree per `k`-covariate combination of the remaining
#' covariates, up to `gamma`. Increasing `gamma` can reveal joint patterns that
#' no single covariate isolates, at the cost of more trees.
#'
#' Setting `beta = "gruber"` uses the sample-size-dependent threshold
#' \eqn{5 / (\sqrt{n} \, \ln n)} from the sequential positivity regression tree
#' (sPoRT) algorithm (Chatton et al. 2025). The threshold decreases as the
#' sample size increases: it is below `0.05` for samples larger than roughly
#' 300 and above it for smaller samples. A smaller threshold requires a more
#' extreme exposure prevalence for a subgroup to qualify.
#'
#' @param .data A data frame.
#' @param .exposure The exposure column, selected with data-masking.
#' @param .covariates The covariate columns, selected with tidyselect. Numeric
#'   and factor covariates are both accepted; the trees split them directly.
#' @param alpha The minimum subgroup size for a low-support flag, a fraction of
#'   the sample size strictly between 0 and 1. Defaults to `0.05`.
#' @param beta The prevalence threshold for a low-support flag. A single number
#'   strictly between 0 and 0.5 (`0.05` by default), or the string `"gruber"`
#'   for the sample-size-adaptive bound \eqn{5 / (\sqrt{n} \, \ln n)}. The upper
#'   limit is 0.5 because the rule flags a prevalence at or below `beta` or at
#'   or above `1 - beta`.
#' @param gamma The maximum number of covariates that may jointly define a
#'   subgroup, a whole number of at least one. Defaults to `2`.
#' @param n_bins For a continuous exposure, the number of quantile bins into
#'   which the exposure is categorized. It must be a whole number of at least
#'   two and defaults to `3`. A single bin provides no exposure contrast. This
#'   argument is ignored for binary and categorical exposures.
#' @param breaks For a continuous exposure, at least three distinct numeric cut
#'   points that override `n_bins`. `NULL` (the default) uses quantile bins.
#'   The bins are closed on the right, with the lowest also closed on the left,
#'   and the outer cut points must span the exposure: an exposure value outside
#'   them would fall in no bin, so it is an error rather than a silently dropped
#'   observation. Use `-Inf` and `Inf` as the outer cut points to make open-ended
#'   end bins.
#' @param exposure_type One of `"auto"` (detect from the data, the default),
#'   `"binary"`, `"categorical"`, or `"continuous"`. Automatic detection uses
#'   the observed exposure values. An explicit type overrides detection. A
#'   continuous exposure must be numeric, and a binary exposure must have
#'   exactly two distinct values. PoRT requires at least two distinct exposure
#'   values for any type. Only continuous exposures are categorized, using
#'   `n_bins` or `breaks`.
#' @param ... Passed to [rpart::rpart.control()], for example `cp`.
#'
#' @return A `port_result` object, an S7 subclass of [positivity_diagnostic].
#'   Its `@results` tibble has one row per distinct rule: rows that share a
#'   `description` and an `exposure_level` are reported once, however many
#'   trees reach them. The columns are `subgroup`
#'   (the covariates defining the rule), `description` (the human-readable
#'   rule, which selects exactly the subgroup's rows), `exposure_level` (the
#'   exposure level examined), `n` (the subgroup size), `proportion` (its share
#'   of the sample), `prevalence` (the exposure prevalence in the subgroup), and
#'   `low_support` (whether the subgroup meets the low-support criteria). The
#'   properties `@trees`, `@alpha`, `@beta`, and `@gamma` store the fitted
#'   trees and rule parameters. The `subgroup` and `description` columns retain
#'   the original covariate names. Fitted trees use unique syntactic names from
#'   `make.names()`, which can differ across trees when original names
#'   conflict: `a b` fitted beside a covariate named `a.b` enters as `a.b.1`,
#'   and as `a.b` in a tree without it.
#'
#'   [generics::glance()] returns a one-row tibble with `n` (the sample size),
#'   `n_subgroups` (how many distinct rules were reported, the number of rows
#'   of `@results`), `n_low_support` (how many of those meet the low-support
#'   criteria), and the resolved rule parameters `alpha`, `beta`, and `gamma`,
#'   which are needed to interpret the counts.
#'
#' @references
#' Danelian G, Foucher Y, Léger M, Le Borgne F, Chatton A (2023). Identification
#' of in-sample positivity violations using regression trees: the PoRT
#' algorithm. *Journal of Causal Inference*, 11(1):20220032.
#' \doi{10.1515/jci-2022-0032}
#'
#' Chatton A, Schomaker M, Luque-Fernandez MA, Platt RW, Schnitzer ME (2025).
#' Is checking for sequential positivity violations getting you down? Try
#' sPoRT! *Epidemiology*, 36(6):751-759. \doi{10.1097/EDE.0000000000001902}
#'
#' @examples
#' set.seed(1)
#' n <- 400
#' x1 <- rnorm(n)
#' x2 <- factor(sample(c("a", "b"), n, replace = TRUE))
#' # No subject with x1 > 1 and x2 == "b" is ever treated.
#' ps <- ifelse(x1 > 1 & x2 == "b", 0, 0.5)
#' exposure <- rbinom(n, 1, ps)
#' df <- data.frame(exposure = exposure, x1 = x1, x2 = x2)
#'
#' result <- check_port(df, exposure, c(x1, x2))
#' result
#'
#' @export
check_port <- function(
  .data,
  .exposure,
  .covariates,
  alpha = 0.05,
  beta = 0.05,
  gamma = 2,
  n_bins = 3,
  breaks = NULL,
  exposure_type = c("auto", "binary", "categorical", "continuous"),
  ...
) {
  validate_data_frame(.data)
  validate_probability(alpha, "alpha")
  beta_spec <- validate_beta(beta)
  validate_count(gamma, "gamma")
  validate_count(n_bins, "n_bins", min = 2)
  validate_breaks(breaks)

  exposure_name <- select_single_exposure(rlang::enquo(.exposure), .data)
  exposure_vec <- .data[[exposure_name]]
  if (anyNA(exposure_vec)) {
    abort(
      "{.arg .exposure} must not contain missing values.",
      error_class = "positively_missing_error"
    )
  }
  validate_two_level_exposure(exposure_vec)

  resolved_type <- resolve_exposure_type(
    exposure_type,
    exposure_vec,
    supported = diagnostic_supported_types()[["port"]],
    fn = "check_port"
  )

  if (resolved_type == "continuous") {
    validate_breaks_span(breaks, exposure_vec)
  }

  covariate_pos <- eval_select_columns(
    rlang::enquo(.covariates),
    .data,
    ".covariates"
  )
  validate_column_selection(covariate_pos, ".covariates")
  covariate_names <- names(covariate_pos)
  validate_complete_columns(.data, covariate_names, ".covariates")

  n <- nrow(.data)
  beta_value <- resolve_beta_scalar(beta_spec, n)
  if (
    identical(beta_spec, "gruber") &&
      (!is.finite(beta_value) || beta_value >= 0.5)
  ) {
    abort(
      c(
        "The {.val gruber} prevalence threshold resolved to {.val {beta_value}} at n = {n}.",
        i = "The low-support rule needs a threshold below 0.5, but the sample-size-adaptive bound reaches 0.5 or more at small sample sizes.",
        i = "Supply a numeric {.arg beta} below 0.5 for a sample this small."
      ),
      error_class = "positively_range_error"
    )
  }

  level_pairs <- port_level_responses(
    exposure_vec,
    resolved_type,
    n_bins = n_bins,
    breaks = breaks
  )

  search <- run_port(
    covariate_data = .data[covariate_names],
    predictors = covariate_names,
    level_pairs = level_pairs,
    alpha = alpha,
    beta_value = beta_value,
    gamma = gamma,
    n_total = n,
    control = port_control(...)
  )

  results <- assemble_port_results(search$rows, sequential = FALSE)

  port_result(
    results = results,
    exposure = exposure_name,
    exposure_type = resolved_type,
    n = as.integer(n),
    params = list(
      alpha = alpha,
      beta = beta,
      gamma = gamma,
      n_bins = n_bins,
      breaks = breaks
    ),
    call = rlang::current_call(),
    trees = search$trees,
    alpha = as.double(alpha),
    beta = beta_value,
    gamma = as.double(gamma)
  )
}

# ---- Parameter resolution and validation ----------------------------------

#' Validate the `beta` argument of PoRT
#'
#' `beta` is either a single number strictly between 0 and 0.5 or the string
#' `"gruber"`, which selects the sample-size-adaptive bound. The upper limit is
#' 0.5 because the low-support rule flags a prevalence at or below `beta` or at
#' or above `1 - beta`; at `beta = 0.5` the two thresholds meet and every
#' subgroup is flagged.
#'
#' @param beta The supplied `beta`.
#' @param call The calling environment, used to build the error's call.
#'
#' @return The string `"gruber"` or the validated numeric `beta`.
#' @keywords internal
#' @noRd
validate_beta <- function(beta, call = rlang::caller_env()) {
  if (is.character(beta)) {
    if (length(beta) != 1 || !identical(beta, "gruber")) {
      abort(
        c(
          '{.arg beta} must be a number in (0, 0.5) or {.val gruber}.',
          x = "Received {.val {beta}}."
        ),
        error_class = "positively_beta_error",
        call = call
      )
    }
    return("gruber")
  }
  validate_probability(beta, "beta", call = call)
  if (beta >= 0.5) {
    abort(
      c(
        "{.arg beta} must be below {.val {0.5}}.",
        i = "The low-support rule flags prevalence at or below {.arg beta} or at or above {.code 1 - beta}, so a value of 0.5 or more flags every subgroup.",
        x = "Found {.val {beta}}."
      ),
      error_class = "positively_range_error",
      call = call
    )
  }
  as.double(beta)
}

#' Validate the `breaks` argument of PoRT
#'
#' @param breaks The supplied `breaks`, either `NULL` or numeric cut points.
#' @param call The calling environment, used to build the error's call.
#'
#' @return `breaks`, invisibly, when it is `NULL` or numeric.
#' @keywords internal
#' @noRd
validate_breaks <- function(breaks, call = rlang::caller_env()) {
  if (is.null(breaks)) {
    return(invisible(breaks))
  }
  if (!is.numeric(breaks)) {
    breaks_class <- class(breaks)[1]
    abort(
      "{.arg breaks} must be numeric or {.code NULL}, not a {.cls {breaks_class}}.",
      error_class = "positively_type_error",
      call = call
    )
  }
  if (anyNA(breaks)) {
    abort(
      "{.arg breaks} must not contain missing values.",
      error_class = "positively_missing_error",
      call = call
    )
  }
  n_distinct <- length(unique(breaks))
  if (n_distinct < 3) {
    abort(
      c(
        "{.arg breaks} must contain at least three distinct cut points.",
        i = "The cut points bound the exposure bins, so three points define the minimum of two bins; a single bin would place every observation at one exposure level and flag every subgroup.",
        x = "Found {n_distinct} distinct cut point{?s}."
      ),
      error_class = "positively_range_error",
      call = call
    )
  }
  invisible(breaks)
}

#' Validate that explicit `breaks` span a continuous exposure
#'
#' [cut()] places a value outside the outer cut points in no bin, so the
#' observation would silently drop out of every tree while the subgroup
#' proportions and the `alpha` size gate are still measured against the full
#' sample.
#'
#' @param breaks The supplied `breaks`, either `NULL` or validated cut points.
#' @param exposure The numeric exposure values the breaks must span.
#' @param arg The exposure argument name used in error messages.
#' @param call The calling environment, used to build the error's call.
#'
#' @return `breaks`, invisibly, when it is `NULL` or spans `exposure`.
#' @keywords internal
#' @noRd
validate_breaks_span <- function(
  breaks,
  exposure,
  arg = ".exposure",
  call = rlang::caller_env()
) {
  if (is.null(breaks)) {
    return(invisible(breaks))
  }
  bounds <- range(breaks)
  observed <- exposure[!is.na(exposure)]
  n_outside <- sum(observed < bounds[[1]] | observed > bounds[[2]])
  if (n_outside > 0) {
    span <- range(observed)
    abort(
      c(
        "{.arg breaks} must span every value of {.arg {arg}}.",
        x = "{.arg {arg}} has {n_outside} value{?s} outside the breaks, which run from {bounds[[1]]} to {bounds[[2]]}.",
        i = "{.arg {arg}} runs from {signif(span[[1]], 4)} to {signif(span[[2]], 4)}. Extend the outer breaks to cover it, for example with {.code -Inf} and {.code Inf}."
      ),
      error_class = "positively_binning_error",
      call = call
    )
  }
  invisible(breaks)
}

#' Validate that an exposure has at least two distinct values
#'
#' @param exposure The exposure vector.
#' @param arg The argument name used in error messages.
#' @param call The calling environment, used to build the error's call.
#'
#' @return `exposure`, invisibly, when it has at least two distinct values.
#' @keywords internal
#' @noRd
validate_two_level_exposure <- function(
  exposure,
  arg = ".exposure",
  call = rlang::caller_env()
) {
  n_levels <- length(unique(exposure[!is.na(exposure)]))
  if (n_levels < 2) {
    abort(
      c(
        "{.arg {arg}} must have at least two distinct values.",
        x = "Found {n_levels}."
      ),
      error_class = "positively_exposure_error",
      call = call
    )
  }
  invisible(exposure)
}

#' The Gruber sample-size-adaptive prevalence bound
#'
#' @param n A sample size.
#'
#' @return The bound \eqn{5 / (\sqrt{n} \, \ln n)}.
#' @keywords internal
#' @noRd
gruber_beta <- function(n) {
  5 / (sqrt(n) * log(n))
}

#' Resolve the `beta` specification to a numeric threshold
#'
#' @param beta_spec Either `"gruber"` or a numeric threshold.
#' @param n The sample size, used only for the Gruber bound.
#'
#' @return A single numeric threshold.
#' @keywords internal
#' @noRd
resolve_beta_scalar <- function(beta_spec, n) {
  if (identical(beta_spec, "gruber")) {
    gruber_beta(n)
  } else {
    as.double(beta_spec)
  }
}

#' Build the `rpart` control following the PoRT paper
#'
#' @param ... Overrides passed to [rpart::rpart.control()].
#' @param call The calling environment, used to build the error's call.
#'
#' @return An `rpart.control` list.
#' @keywords internal
#' @noRd
port_control <- function(..., call = rlang::caller_env()) {
  overrides <- list(...)
  known <- setdiff(names(formals(rpart::rpart.control)), "...")
  unknown <- setdiff(rlang::names2(overrides), c(known, ""))
  if (any(rlang::names2(overrides) == "") || length(unknown) > 0) {
    abort(
      c(
        "{.arg ...} must name {.fn rpart::rpart.control} options only.",
        x = if (length(unknown) > 0) "Unknown option{?s}: {.val {unknown}}.",
        i = "Valid options are {.val {known}}."
      ),
      error_class = "positively_args_error",
      call = call
    )
  }
  defaults <- list(
    minsplit = 20L,
    minbucket = 6L,
    maxdepth = 30L,
    cp = 0,
    xval = 0L
  )
  do.call(rpart::rpart.control, utils::modifyList(defaults, overrides))
}

# ---- Exposure-level responses ---------------------------------------------

#' Build the one-versus-rest response vectors PoRT examines
#'
#' A binary exposure yields a single response, the indicator of its higher
#' level. A categorical exposure yields one response per level. A continuous
#' exposure is first categorized into bins, then handled like a categorical
#' exposure with one response per bin.
#'
#' @param exposure The exposure vector.
#' @param exposure_type The resolved exposure type.
#' @param n_bins The number of quantile bins for a continuous exposure.
#' @param breaks Explicit cut points for a continuous exposure, or `NULL`.
#'
#' @return A list of `list(level, response)` pairs, where `level` is a label and
#'   `response` is an integer 0/1 indicator vector.
#' @keywords internal
#' @noRd
port_level_responses <- function(exposure, exposure_type, n_bins, breaks) {
  if (exposure_type == "binary") {
    present <- sort(unique(exposure[!is.na(exposure)]))
    positive <- present[length(present)]
    return(list(list(
      level = as.character(positive),
      response = as.integer(exposure == positive)
    )))
  }

  membership <- if (exposure_type == "categorical") {
    exposure
  } else {
    bin_continuous_exposure(exposure, n_bins = n_bins, breaks = breaks)
  }

  levels_present <- level_labels(membership)
  lapply(levels_present, function(level) {
    list(
      level = level,
      response = as.integer(as.character(membership) == level)
    )
  })
}

#' The distinct level labels of a membership vector, in a stable order
#'
#' @param membership A factor or vector of level memberships.
#'
#' @return A character vector of level labels.
#' @keywords internal
#' @noRd
level_labels <- function(membership) {
  if (is.factor(membership)) {
    present <- levels(membership)[tabulate(membership, nlevels(membership)) > 0]
    return(as.character(present))
  }
  as.character(sort(unique(membership[!is.na(membership)])))
}

#' Categorize a continuous exposure into bins
#'
#' @param exposure A numeric exposure vector.
#' @param n_bins The number of quantile bins.
#' @param breaks Explicit numeric cut points, or `NULL` for quantile bins.
#'
#' @return A factor of bin memberships.
#' @keywords internal
#' @noRd
bin_continuous_exposure <- function(exposure, n_bins, breaks) {
  cut_points <- if (!is.null(breaks)) {
    sort(unique(breaks))
  } else {
    probs <- seq(0, 1, length.out = n_bins + 1)
    unique(stats::quantile(exposure, probs = probs, na.rm = TRUE, type = 7))
  }
  if (length(cut_points) < 3) {
    abort(
      c(
        "The exposure quantiles define fewer than two bins.",
        i = "Ties in the exposure collapse the quantile cut points, so the requested bins reduce to one.",
        i = "Supply explicit {.arg breaks} that separate the tied values."
      ),
      error_class = "positively_binning_error",
      call = NULL
    )
  }
  cut(exposure, breaks = cut_points, include.lowest = TRUE)
}

# ---- Combination search ---------------------------------------------------

#' Run the PoRT combination search across every exposure level
#'
#' @param covariate_data A data frame of covariate columns.
#' @param predictors The covariate column names.
#' @param level_pairs The `list(level, response)` pairs from
#'   `port_level_responses()`.
#' @param alpha The minimum subgroup size of the low-support rule.
#' @param beta_value The resolved numeric prevalence threshold.
#' @param gamma The combination-search depth.
#' @param n_total The sample size the size gate is measured against.
#' @param control The `rpart` control list.
#'
#' @return A list with `rows` (a list of per-subgroup tibbles) and `trees` (a
#'   list of the fitted `rpart` objects).
#' @keywords internal
#' @noRd
run_port <- function(
  covariate_data,
  predictors,
  level_pairs,
  alpha,
  beta_value,
  gamma,
  n_total,
  control
) {
  rows <- list()
  trees <- list()
  for (pair in level_pairs) {
    search <- port_search(
      response = pair$response,
      covariate_data = covariate_data,
      predictors = predictors,
      alpha = alpha,
      beta_value = beta_value,
      gamma = gamma,
      n_total = n_total,
      control = control
    )
    for (subgroup_rows in search$rows) {
      if (nrow(subgroup_rows) > 0) {
        subgroup_rows$exposure_level <- pair$level
        rows[[length(rows) + 1]] <- subgroup_rows
      }
    }
    trees <- c(trees, search$trees)
  }
  list(rows = rows, trees = trees)
}

#' The PoRT combination search for one exposure-level response
#'
#' Grows single-covariate trees, removes covariates that produce a low-support
#' subgroup, then grows trees over `k`-covariate combinations of the survivors
#' up to `gamma`.
#'
#' @inheritParams run_port
#' @param response A single 0/1 indicator response vector.
#'
#' @return A list with `rows` (per-tree tibbles) and `trees` (fitted `rpart`
#'   objects).
#' @keywords internal
#' @noRd
port_search <- function(
  response,
  covariate_data,
  predictors,
  alpha,
  beta_value,
  gamma,
  n_total,
  control
) {
  remaining <- predictors
  rows <- list()
  trees <- list()

  for (k in seq_len(gamma)) {
    if (length(remaining) < k) {
      break
    }
    combos <- utils::combn(remaining, k, simplify = FALSE)
    low_support_predictors <- character(0)
    for (combo in combos) {
      tree <- fit_port_tree(response, covariate_data[combo], control)
      report <- read_port_tree(
        tree,
        n_total,
        alpha,
        beta_value,
        covariate_data[combo]
      )
      trees[[length(trees) + 1]] <- tree
      rows[[length(rows) + 1]] <- report$rows
      if (report$any_low_support) {
        low_support_predictors <- union(low_support_predictors, combo)
      }
    }
    remaining <- setdiff(remaining, low_support_predictors)
  }

  list(rows = rows, trees = trees)
}

#' Fit one PoRT regression tree
#'
#' @param response A 0/1 indicator response vector.
#' @param covariate_data A data frame of the covariates for this tree.
#' @param control The `rpart` control list.
#'
#' @return A fitted `rpart` object.
#' @keywords internal
#' @noRd
fit_port_tree <- function(response, covariate_data, control) {
  # The formula is built from text, so a covariate name that is not syntactic R
  # would be parsed rather than read: `body mass` fails to parse, and `log(x)`
  # is evaluated as the log of whatever `x` is in scope. The tree is fitted on
  # syntactic stand-ins instead, which port_tree_splits() maps back.
  fitted_names <- port_fitted_names(names(covariate_data))
  # The response column name must not collide with a covariate: rpart segfaults
  # on a formula whose response term also appears as a predictor.
  response_name <- make.unique(
    c(fitted_names, ".port_response")
  )[[length(fitted_names) + 1L]]
  tree_data <- covariate_data
  names(tree_data) <- fitted_names
  tree_data[[response_name]] <- response
  rpart::rpart(
    stats::reformulate(fitted_names, response = response_name),
    data = tree_data,
    method = "anova",
    control = control
  )
}

#' The syntactic names a PoRT tree is fitted on
#'
#' A syntactic, distinct set of names is returned unchanged, so the fitted trees
#' name the covariates as the data do whenever they can.
#'
#' @param covariate_names The covariate column names.
#'
#' @return A character vector of syntactic, distinct names, parallel to
#'   `covariate_names`.
#' @keywords internal
#' @noRd
port_fitted_names <- function(covariate_names) {
  make.names(covariate_names, unique = TRUE)
}

# ---- Reading the tree -----------------------------------------------------

#' Read the PoRT rule off one tree
#'
#' Walks the tree from the root and collects reported subgroups: a node that
#' meets the low-support rule is reported with `low_support` set to `TRUE` and
#' its descendants are suppressed; a leaf that does not meet it is reported with
#' `low_support` set to `FALSE`. The whole-sample root is never reported as a
#' subgroup unless the tree made no split, in which case the single root node is
#' returned.
#'
#' @param tree A fitted `rpart` object.
#' @param n_total The sample size the size gate is measured against.
#' @param alpha The minimum subgroup size of the low-support rule.
#' @param beta The numeric prevalence threshold.
#' @param covariate_data The covariates the tree was fitted on.
#'
#' @return A list with `rows` (a tibble of reported subgroups, without the
#'   `exposure_level` column) and `any_low_support` (a single logical).
#' @keywords internal
#' @noRd
read_port_tree <- function(tree, n_total, alpha, beta, covariate_data) {
  frame <- tree$frame
  node_ids <- as.integer(rownames(frame))
  is_leaf <- frame$var == "<leaf>"
  prevalence <- frame$yval
  size_n <- frame$n
  size_fraction <- size_n / n_total
  # The thresholds are inclusive, as in the reference PoRT implementation: at
  # the default beta of 0.05 a prevalence of exactly 1 in 20 is an ordinary
  # outcome and is read as low support. `1 - beta` can round to the double next
  # to the one a node mean of exactly 1 - beta rounds to, so the comparison
  # allows a few units in the last place, far below the 1 / n spacing of
  # attainable prevalences.
  tolerance <- 64 * .Machine$double.eps
  low_support <- (prevalence <= beta + tolerance |
    prevalence >= 1 - beta - tolerance) &
    (size_fraction >= alpha)

  # Returns the ids of the reported nodes in left-to-right order.
  visit <- function(node) {
    idx <- match(node, node_ids)
    node_is_root <- node == 1L
    if (node_is_root && is_leaf[idx]) {
      return(node)
    }
    if (!node_is_root && (low_support[idx] || is_leaf[idx])) {
      return(node)
    }
    left <- 2L * node
    right <- 2L * node + 1L
    c(
      if (left %in% node_ids) visit(left),
      if (right %in% node_ids) visit(right)
    )
  }
  collected <- as.integer(visit(1L))

  rows <- port_tree_rows(
    tree,
    collected,
    node_ids,
    size_n,
    size_fraction,
    prevalence,
    low_support,
    covariate_data
  )
  list(rows = rows, any_low_support = any(rows$low_support))
}

#' Build the subgroup rows for a set of collected nodes
#'
#' @param tree A fitted `rpart` object.
#' @param nodes The collected node numbers.
#' @param node_ids The node numbers of every frame row.
#' @param size_n The per-node observation counts.
#' @param size_fraction The per-node sample-size fractions.
#' @param prevalence The per-node exposure prevalences.
#' @param low_support The per-node low-support rule outcomes.
#' @param covariate_data The covariates the tree was fitted on, which the rule
#'   text is checked against.
#'
#' @return A tibble of subgroup rows.
#' @keywords internal
#' @noRd
port_tree_rows <- function(
  tree,
  nodes,
  node_ids,
  size_n,
  size_fraction,
  prevalence,
  low_support,
  covariate_data
) {
  if (length(nodes) == 0) {
    return(empty_port_tibble(sequential = FALSE))
  }
  splits <- port_tree_splits(tree, names(covariate_data))
  described <- lapply(nodes, function(node) {
    idx <- match(node, node_ids)
    conditions <- port_node_conditions(node, node_ids, splits)
    rule <- port_node_rule(conditions, covariate_data)
    tibble::tibble(
      subgroup = rule$subgroup,
      description = rule$description,
      n = as.integer(size_n[idx]),
      proportion = size_fraction[idx],
      prevalence = prevalence[idx],
      low_support = low_support[idx]
    )
  })
  vctrs::vec_rbind(!!!described)
}

#' The primary split of every internal node of a PoRT tree
#'
#' Reads each split from `tree$splits` and `tree$csplit` rather than from the
#' labels [rpart::path.rpart()] prints, which round a numeric split point to
#' four significant digits and so can describe a node by a rule that selects
#' other rows than the node holds.
#'
#' @param tree A fitted `rpart` object.
#' @param covariate_names The names of the covariates the tree was fitted on,
#'   as the data name them, which replace the syntactic stand-ins the fit used.
#'
#' @return A list parallel to the rows of `tree$frame`. A leaf's entry is
#'   `NULL`. An internal node's entry holds `variable` and `numeric`; a numeric
#'   split adds `cut`, the split point, and `left_below`, whether the left child
#'   holds the values below it, and a factor split adds `left_levels` and
#'   `right_levels`, the levels each child keeps.
#' @keywords internal
#' @noRd
port_tree_splits <- function(tree, covariate_names) {
  original_names <- rlang::set_names(
    covariate_names,
    port_fitted_names(covariate_names)
  )
  frame <- tree$frame
  is_leaf <- frame$var == "<leaf>"
  # tree$splits holds, node by node, each internal node's primary split followed
  # by its competing and surrogate splits, so the primary split of a node sits
  # one row past everything the nodes before it contributed.
  split_row <- cumsum(c(1, frame$ncompete + frame$nsurrogate + !is_leaf))
  xlevels <- attr(tree, "xlevels")
  lapply(seq_len(nrow(frame)), function(i) {
    if (is_leaf[[i]]) {
      return(NULL)
    }
    fitted_name <- as.character(frame$var[[i]])
    variable <- original_names[[fitted_name]]
    ncat <- tree$splits[split_row[[i]], "ncat"]
    index <- tree$splits[split_row[[i]], "index"]
    if (ncat < 2) {
      return(list(
        variable = variable,
        numeric = TRUE,
        cut = unname(index),
        left_below = ncat < 0
      ))
    }
    direction <- tree$csplit[index, ]
    levels <- xlevels[[fitted_name]]
    list(
      variable = variable,
      numeric = FALSE,
      left_levels = levels[direction == 1L],
      right_levels = levels[direction == 3L]
    )
  })
}

#' The conditions on the path from the root to a node
#'
#' @param node A node number.
#' @param node_ids The node numbers of every frame row.
#' @param splits The per-row splits from `port_tree_splits()`.
#'
#' @return A list of conditions in root-to-node order, each a list with
#'   `variable` and `operator` (`"<"`, `">="`, or `"="`), plus `cut` for a
#'   numeric condition or `levels` for a factor one.
#' @keywords internal
#' @noRd
port_node_conditions <- function(node, node_ids, splits) {
  conditions <- list()
  child <- node
  while (child > 1) {
    parent <- child %/% 2
    split <- splits[[match(parent, node_ids)]]
    goes_left <- child %% 2 == 0
    condition <- if (split$numeric) {
      list(
        variable = split$variable,
        operator = if (goes_left == split$left_below) "<" else ">=",
        cut = split$cut
      )
    } else {
      list(
        variable = split$variable,
        operator = "=",
        levels = if (goes_left) split$left_levels else split$right_levels
      )
    }
    conditions <- c(list(condition), conditions)
    child <- parent
  }
  conditions
}

#' Turn a node's path conditions into a subgroup label and a readable rule
#'
#' @param conditions The node's conditions from `port_node_conditions()`.
#' @param covariate_data The covariates the tree was fitted on.
#'
#' @return A list with `subgroup` (the covariates in the rule) and `description`
#'   (the rule joined by ` & `).
#' @keywords internal
#' @noRd
port_node_rule <- function(conditions, covariate_data) {
  if (length(conditions) == 0) {
    return(list(subgroup = "(overall)", description = "(overall)"))
  }
  path_variables <- vapply(conditions, `[[`, character(1), "variable")
  variables <- unique(path_variables)
  simplified <- unlist(lapply(variables, function(variable) {
    simplify_variable_conditions(
      conditions[path_variables == variable],
      covariate_data[[variable]]
    )
  }))
  list(
    subgroup = paste(variables, collapse = ", "),
    description = paste(simplified, collapse = " & ")
  )
}

#' Reduce repeated conditions on one variable to the binding constraints
#'
#' For a numeric variable this keeps the largest lower bound and the smallest
#' upper bound, the only conditions that bind. For a factor variable it
#' intersects the level sets, since each split narrows the retained levels.
#'
#' @param conditions The path conditions on a single variable.
#' @param values The variable's observed values.
#'
#' @return A character vector of at most two conditions.
#' @keywords internal
#' @noRd
simplify_variable_conditions <- function(conditions, values) {
  variable <- conditions[[1]]$variable
  operators <- vapply(conditions, `[[`, character(1), "operator")
  if (all(operators == "=")) {
    kept <- Reduce(intersect, lapply(conditions, `[[`, "levels"))
    return(paste0(variable, "=", paste(kept, collapse = ",")))
  }
  cuts <- vapply(conditions, `[[`, double(1), "cut")
  bounds <- character(0)
  if (any(operators == ">=")) {
    lower <- format_split_point(max(cuts[operators == ">="]), values)
    bounds <- c(bounds, paste0(variable, ">=", lower))
  }
  if (any(operators == "<")) {
    upper <- format_split_point(min(cuts[operators == "<"]), values)
    bounds <- c(bounds, paste0(variable, "<", upper))
  }
  bounds
}

#' Print a split point with as few digits as still separate the data
#'
#' Four significant digits keep a rule readable, but on a covariate with large
#' values, such as an income, four digits can move the printed split past an
#' observed value, so the rule would select other rows than the subgroup holds.
#' The digits grow until the printed split puts every observed value on the
#' same side as the exact one.
#'
#' @param cut The exact split point.
#' @param values The covariate's observed values.
#'
#' @return A single string.
#' @keywords internal
#' @noRd
format_split_point <- function(cut, values) {
  below <- values < cut
  for (digits in 4:16) {
    printed <- sprintf("%.*g", digits, cut)
    if (identical(values < as.numeric(printed), below)) {
      return(printed)
    }
  }
  sprintf("%.17g", cut)
}

# ---- Assembly -------------------------------------------------------------

#' An empty PoRT results tibble with the fixed columns and types
#'
#' @param sequential Whether to include the leading `time` column.
#'
#' @return A zero-row tibble.
#' @keywords internal
#' @noRd
empty_port_tibble <- function(sequential) {
  base <- tibble::tibble(
    subgroup = character(0),
    description = character(0),
    exposure_level = character(0),
    n = integer(0),
    proportion = double(0),
    prevalence = double(0),
    low_support = logical(0)
  )
  if (sequential) {
    return(vctrs::vec_cbind(tibble::tibble(time = integer(0)), base))
  }
  base
}

#' Assemble the per-subgroup rows into the fixed results tibble
#'
#' @param rows A list of subgroup tibbles.
#' @param sequential Whether the leading `time` column is present.
#'
#' @return A tibble with the fixed PoRT columns in order.
#' @keywords internal
#' @noRd
assemble_port_results <- function(rows, sequential) {
  base_cols <- c(
    "subgroup",
    "description",
    "exposure_level",
    "n",
    "proportion",
    "prevalence",
    "low_support"
  )
  cols <- if (sequential) c("time", base_cols) else base_cols
  populated <- rows[vapply(rows, nrow, integer(1)) > 0]
  if (length(populated) == 0) {
    return(empty_port_tibble(sequential))
  }
  combined <- vctrs::vec_rbind(!!!populated)
  distinct_port_rows(combined[cols])
}

#' Keep one row per distinct reported subgroup
#'
#' The combination search reaches the same subgroup from more than one tree: a
#' leaf of a two-covariate tree whose path splits on one covariate alone can
#' repeat a leaf of that covariate's own tree, and every tree that makes no
#' split reports the whole sample as `"(overall)"`. A description selects
#' exactly the rows its subgroup holds, so rows that share a description, an
#' exposure level, and the time point and row type where those apply are the
#' same subgroup, and only the first is kept.
#'
#' @param results A PoRT results tibble.
#'
#' @return `results` without repeated subgroups.
#' @keywords internal
#' @noRd
distinct_port_rows <- function(results) {
  key <- intersect(
    c("time", "type", "exposure_level", "description"),
    names(results)
  )
  results[!duplicated(results[key]), , drop = FALSE]
}

#' The one prevalence threshold behind a PoRT run, when there is one
#'
#' A sequential run calculates `beta` at each time point. With
#' `beta = "gruber"`, the threshold can vary when risk-set sizes differ, and
#' there is then no single threshold to report. Return the common threshold
#' when all resolved values agree.
#'
#' @param beta The resolved `@beta` vector.
#'
#' @return The common threshold, or `NA_real_` when the resolved thresholds
#'   differ or when none resolved.
#' @keywords internal
#' @noRd
common_beta <- function(beta) {
  resolved <- unique(beta[is.finite(beta)])
  if (length(resolved) == 1) resolved else NA_real_
}

# ---- Methods --------------------------------------------------------------

method(glance, port_result) <- function(x, ...) {
  results <- x@results
  has_censoring <- "type" %in% names(results)
  is_censoring <- if (has_censoring) {
    results$type == "censoring"
  } else {
    logical(nrow(results))
  }

  columns <- list(n = x@n)
  if ("time" %in% names(results)) {
    columns$n_times <- length(x@exposure)
  }
  columns$n_subgroups <- sum(!is_censoring)
  columns$n_low_support <- sum(results$low_support[!is_censoring])
  if (has_censoring) {
    columns$n_censoring_subgroups <- sum(is_censoring)
    columns$n_censoring_low_support <- sum(results$low_support[is_censoring])
  }
  columns$alpha <- x@alpha
  columns$beta <- common_beta(x@beta)
  columns$gamma <- x@gamma
  tibble::as_tibble(columns)
}

method(statistic_thresholds, port_result) <- function(x) {
  # alpha and gamma decide which subgroups are searched and reported at all
  # rather than cutting a reported value, so the subgroup counts have no
  # threshold. beta is the prevalence each reported subgroup is compared
  # against, and the censoring side resolves its own from the censoring risk
  # sets.
  c(
    n_low_support = common_beta(x@beta),
    n_censoring_low_support = common_beta(x@censoring_beta)
  )
}

# One class serves both entry points, so the label reads the results for the
# time column that only a sequential run carries.
method(diagnostic_label, port_result) <- function(x) {
  if ("time" %in% names(x@results)) "sPoRT subgroups" else "PoRT subgroups"
}

#' The PoRT low-support rule in prose
#'
#' States the rule a reported subgroup met rather than the parameters behind it:
#' the inclusive prevalence thresholds the rule cuts at and the share of the
#' sample `alpha` requires. `gamma` bounds how many covariates a searched
#' subgroup may combine rather than deciding whether a reported one has low
#' support, so it is not part of the rule a count was read off.
#'
#' @param thresholds The prevalence thresholds the rule cuts at, one per time
#'   point for a sequential run.
#' @param alpha The share of the sample a reported subgroup must cover.
#' @param quantity The prevalence the interval applies to. The exposure and
#'   censoring sides resolve their thresholds from different risk sets, so a rule
#'   names the prevalence it governs rather than standing for both.
#'
#' @return A single string.
#' @keywords internal
#' @noRd
port_reading_rule <- function(thresholds, alpha, quantity = "prevalence") {
  size <- signif(alpha * 100, 3)
  resolved <- thresholds[is.finite(thresholds)]
  single <- common_beta(thresholds)
  if (length(resolved) == 0) {
    cli::format_inline(
      "Rule: {quantity} at or below an unresolved threshold, or at or above one minus it, among subgroups of at least {size}% of the sample"
    )
  } else if (!is.na(single)) {
    bounds <- signif(c(single, 1 - single), 3)
    cli::format_inline(
      "Rule: {quantity} at or below {bounds[[1]]} or at or above {bounds[[2]]} among subgroups of at least {size}% of the sample"
    )
  } else {
    span <- signif(range(resolved), 3)
    cli::format_inline(
      "Rule: {quantity} at or below a per-time threshold, {span[[1]]} to {span[[2]]}, or at or above one minus it, among subgroups of at least {size}% of the sample"
    )
  }
}

method(diagnostic_headline, port_result) <- function(x) {
  results <- x@results
  has_censoring <- "type" %in% names(results)
  is_censoring <- if (has_censoring) {
    results$type == "censoring"
  } else {
    logical(nrow(results))
  }
  exposure_rows <- results[!is_censoring, , drop = FALSE]
  n_reported <- nrow(exposure_rows)
  n_low_support <- sum(exposure_rows$low_support)
  # The count of waves the run covered comes from the exposure columns rather
  # than from the reported rows, so a wave that reported no subgroup does not
  # shorten the run.
  n_times <- length(x@exposure)
  subject <- if (has_censoring) "exposure subgroup" else "subgroup"

  counts <- if ("time" %in% names(results)) {
    cli::format_inline(
      "{n_reported} {subject}{cli::qty(n_reported)}{?s} reported across {n_times} time point{?s}, {n_low_support} with low support"
    )
  } else {
    cli::format_inline(
      "{n_reported} {subject}{cli::qty(n_reported)}{?s} reported, {n_low_support} with low support"
    )
  }
  lines <- c(counts, port_reading_rule(x@beta, x@alpha))

  # Each rule follows the count it governs, because the censoring thresholds are
  # resolved from the uncensored-so-far risk sets and need not match the exposure
  # ones.
  if (has_censoring) {
    censoring_rows <- results[is_censoring, , drop = FALSE]
    lines <- c(
      lines,
      cli::format_inline(
        "{nrow(censoring_rows)} censoring subgroup{?s} reported, {sum(censoring_rows$low_support)} with low support"
      ),
      port_reading_rule(x@censoring_beta, x@alpha, "censoring prevalence")
    )
  }

  lines
}

method(print, port_result) <- function(x, ...) {
  low_support_count <- sum(x@results$low_support)
  cat_cli({
    cli::cli_h1("{diagnostic_label(x)}")
    cli::cli_text("Exposure: {.val {x@exposure}} ({x@exposure_type})")
    cli::cli_text("Observations: {x@n}")
    if ("time" %in% names(x@results)) {
      # The exposure columns, not the reported rows, so a wave that reported no
      # subgroup still counts toward what the run covered.
      cli::cli_text("Time points: {length(x@exposure)}")
    }
    cli::cli_text("Parameters: alpha = {x@alpha}, gamma = {x@gamma}")
    beta_finite <- x@beta[is.finite(x@beta)]
    if (length(unique(beta_finite)) <= 1) {
      value <- if (length(beta_finite) == 0) {
        "not resolved"
      } else {
        signif(beta_finite[[1]], 3)
      }
      cli::cli_text("Prevalence threshold beta: {value}")
    } else {
      cli::cli_text(
        "Prevalence threshold beta: {length(beta_finite)} per-time values ({signif(min(beta_finite), 3)} to {signif(max(beta_finite), 3)})"
      )
    }
    if ("type" %in% names(x@results)) {
      is_censoring <- x@results$type == "censoring"
      exposure_res <- x@results[!is_censoring, , drop = FALSE]
      censoring_res <- x@results[is_censoring, , drop = FALSE]
      cli::cli_text(
        "Exposure subgroups: {nrow(exposure_res)} reported, {sum(exposure_res$low_support)} with low support"
      )
      cli::cli_text(
        "Censoring subgroups: {nrow(censoring_res)} reported, {sum(censoring_res$low_support)} with low support"
      )
    } else {
      cli::cli_text(
        "Subgroups: {nrow(x@results)} reported, {low_support_count} with low support"
      )
    }
  })
  invisible(x)
}
