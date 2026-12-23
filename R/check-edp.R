# S7 methods defined here are wired up at load time by S7::methods_register().

#' The effective-data-points diagnostic result class
#'
#' `edp_result` is the S7 class returned by [check_edp()]. It extends
#' [positivity_diagnostic] with the variant that produced it and the resolved
#' kernel half-distances. It is created internally and is not constructed
#' directly by users.
#'
#' @keywords internal
#' @noRd
edp_result <- new_class(
  "edp_result",
  parent = positivity_diagnostic,
  properties = list(
    variant = class_character,
    bandwidths = class_list
  ),
  validator = function(self) {
    if (
      length(self@variant) != 1 || !self@variant %in% c("data", "estimator")
    ) {
      "@variant must be a single value: \"data\" or \"estimator\""
    }
  }
)

#' Diagnose positivity with effective data points
#'
#' `check_edp()` computes the effective-data-points (EDP) positivity diagnostic
#' of Ring and Schomaker (2026) for binary, categorical, and continuous
#' exposures. For each observation, it holds the covariates fixed and
#' substitutes a candidate exposure value. It then sums the similarities between
#' this hypothetical observation and all observed rows. The resulting effective
#' data points (EDP) measure local support for the intervention.
#'
#' @details
#' For each observation \eqn{i} the diagnostic forms the hypothetical
#' observation \eqn{o^*_i = (l_i, a^*)}, holding the covariates at their
#' observed values and setting the exposure to an intervention value
#' \eqn{a^*}. Its effective data points are
#' \deqn{\mathrm{EDP}_i(a^*) = \sum_{j=1}^{n} k(o_j, o^*_i),}
#' a sum over the whole sample of a product kernel that multiplies one factor per
#' dimension. Each factor lies in \eqn{[0, 1]}, so \eqn{0 \le \mathrm{EDP} \le
#' n}. Let \eqn{\delta} denote the difference between the observed and
#' hypothetical values in one continuous dimension, and let \eqn{h} denote its
#' half-distance. That dimension contributes
#' \eqn{0.5^{(\delta / h)^2}}, which equals `1` at \eqn{\delta = 0} and exactly
#' `0.5` at \eqn{|\delta| = h}; this is a reparameterized Gaussian kernel. A
#' categorical dimension contributes `1` on a match and `categorical_similarity`
#' otherwise. Continuous exposures are continuous dimensions, and so is every
#' numeric covariate except one with exactly two distinct values; a constant
#' numeric covariate matches every pair either way. Binary and categorical exposures
#' are categorical dimensions, as are factor, character, and logical covariates
#' and numeric covariates with exactly two distinct values. Following Ring and
#' Schomaker, who use the match kernel for binary variables, a 0/1 indicator is
#' therefore read as a binary variable rather than a continuous one, so its
#' numeric, logical, and factor codings give the same EDP. Covariates must be
#' numeric, logical, factor, or character columns; convert a date or another
#' ordered type to numeric first.
#'
#' For a continuous exposure, an intervention can be a function of the observed
#' dose. A function supplied through `values` is a rule \eqn{d} applied to the
#' observed exposure, so observation \eqn{i} is moved to \eqn{d(a_i)} and the
#' hypothetical observation is \eqn{o^*_i = (l_i, d(a_i))}. For example,
#' `function(.x) .x - 5` lowers each observation's dose by five units. The
#' diagnostic then evaluates support at each observation's new dose rather than
#' at one common target; the algorithm is otherwise unchanged. A run holds one
#' \eqn{n \times n} matrix of exposure similarities per function intervention,
#' even when the function returns a single value, which is recycled to one
#' target per observation. These matrices are held for the duration of the run
#' and can substantially increase memory use.
#'
#' By default, the half-distance is one sample standard deviation for each
#' continuous covariate and half a sample standard deviation for a continuous
#' exposure, the paper's rule of thumb for the data variant. The paper gives no
#' half-distances for the estimator variant, so the package applies the same
#' defaults there by its own choice. These marginal scales can obscure gaps
#' between modes, because a strongly multimodal exposure has an inflated
#' standard deviation. Use `bw_exposure` or `bw_covariates` to supply
#' alternative half-distances.
#'
#' As the half-distances increase, the continuous kernel factors approach one.
#' Categorical matches and mismatches still contribute their specified weights.
#' If all dimensions are continuous, EDP approaches the sample size. A
#' half-distance of zero counts only exact matches. Adding a dimension while
#' holding the other kernel settings fixed cannot increase EDP. Compare EDP
#' across observations, strata, or interventions with the same covariates and
#' kernel settings. There is no universal cutoff.
#'
#' The estimator variant reframes EDP around the two nuisance models of a causal
#' estimator. `edp_outcome` conditions on the exposure and the outcome-model
#' covariates \eqn{(A, L)}; `edp_treatment` conditions on the treatment-model
#' covariates \eqn{(L)} alone. Because the outcome measure carries the extra
#' exposure dimension, `edp_outcome <= edp_treatment` whenever the two covariate
#' sets are equal. The reported `ideal_weight` is `edp_treatment / edp_outcome`,
#' a construction of this package. The paper defines the ideal weight as the
#' inverse of the treatment density at the intervention and notes only that a
#' kernel can gauge it; the ratio here is proportional to the inverse of a
#' kernel estimate of the conditional treatment density only when both models
#' use the same covariates and half-distances. With different covariate sets,
#' interpret it as a comparison of the two support measures. The ratio is
#' infinite when `edp_outcome` is zero and `edp_treatment` is positive.
#'
#' @param .data A data frame.
#' @param .exposure The exposure column, selected with data-masking.
#' @param .covariates The covariate columns, selected with tidyselect.
#' @param .outcome_covariates The outcome-model covariate columns for the
#'   estimator variant, selected with tidyselect. Defaults to `.covariates`.
#' @param .treatment_covariates The treatment-model covariate columns for the
#'   estimator variant, selected with tidyselect. Defaults to `.covariates`.
#' @param values The interventions, one per element. `NULL` (the default) uses
#'   every observed level of a factor exposure, leaving out levels no
#'   observation takes, every observed value of any other binary or categorical
#'   exposure, and the deciles of the observed exposure for continuous
#'   exposures.
#'
#'   For a binary or categorical exposure, values are compared by value: when
#'   both the exposure and the value are numeric or logical they are compared as
#'   numbers, so `1`, `1L`, and `TRUE` name the same intervention on a 0/1 or
#'   logical exposure and `1e5` matches an exposure value of `100000L`;
#'   otherwise they are compared by their labels, as for a factor or character
#'   exposure. For factor exposures, you may supply any declared level,
#'   including an unused one. For binary exposures, use one of the two observed
#'   values. For character exposures, use an observed label. Numeric or logical
#'   exposures treated as categorical also accept unobserved numeric categories.
#'   With the default match kernel, an unobserved category has zero support.
#'   Any other value is an error.
#'
#'   A vector holds one intervention value \eqn{a^*} per element, the value every
#'   observation is moved to. A list holds the same single values and, for a
#'   continuous exposure, functions of the observed exposure:
#'   `list(3, 5, lower = function(.x) .x - 5)`. A function is called once on the
#'   whole exposure vector and returns one intervened exposure \eqn{d(a_i)} per
#'   observation, or a single value used for every observation. Functions need a
#'   continuous exposure; one supplied for a binary or categorical exposure is an
#'   error.
#'
#'   Every intervention carries a label, which names it in the results and along
#'   a plot's axis. Vector elements are labeled with `as.character()` of their
#'   values, regardless of their names, and interventions with the same label
#'   share a group in plots. In a list, named elements use their names, unnamed
#'   single values use their values, and functions must be named. List labels
#'   must be unique.
#' @param variant One of `"data"` (report a single `edp` per point, the default)
#'   or `"estimator"` (report `edp_outcome`, `edp_treatment`, and
#'   `ideal_weight`).
#' @param kernel The continuous-dimension kernel. Only `"gaussian"` is currently
#'   available; categorical dimensions always use the match kernel.
#' @param bw_exposure The continuous-exposure half-distance. `NULL` (the default)
#'   uses `0.5 * sd(exposure)`. A half-distance of `0` counts exact matches.
#' @param bw_covariates The continuous-covariate half-distance, applied to every
#'   numeric covariate except one with exactly two distinct values. `NULL` (the
#'   default) uses `1 * sd` per covariate.
#' @param categorical_similarity The kernel value in `[0, 1]` for non-matching
#'   categories, shared by categorical exposures and categorical covariates.
#'   Defaults to `0`, so mismatched categories contribute no weight. Positive
#'   values give mismatches some weight and can make gaps in categorical support
#'   less apparent.
#' @param exposure_type One of `"auto"` (detect from the data, the default),
#'   `"binary"`, `"categorical"`, or `"continuous"`. A supplied type is
#'   authoritative and detection is not consulted, so it is rejected only when
#'   the exposure column cannot carry it: `"continuous"` needs a numeric column
#'   and `"binary"` needs exactly two distinct values, while `"categorical"` asks
#'   nothing of the column.
#'
#' @return An `edp_result` object, an S7 subclass of [positivity_diagnostic].
#'   Its `@results` tibble has one row per observation and intervention. The data
#'   variant carries columns `.id` (the observation row index), `intervention`
#'   (the intervention label), `value` (the intervened exposure, the constant
#'   \eqn{a^*} for a single value and \eqn{d(a_i)} for a function), and `edp`.
#'   The estimator variant replaces `edp` with `edp_outcome`, `edp_treatment`,
#'   and `ideal_weight`. It also carries the `@variant` and `@bandwidths`
#'   properties.
#'
#'   [generics::glance()] returns a one-row tibble with `n` (the sample size),
#'   `variant`, `n_values` (the number of interventions), and the observed
#'   range of every measure the variant reports. That is `edp_min` and `edp_max`
#'   for the data variant, and `edp_outcome_min`, `edp_outcome_max`,
#'   `edp_treatment_min`, `edp_treatment_max`, `ideal_weight_min`, and
#'   `ideal_weight_max` for the estimator variant.
#'
#' @references
#' Ring K, Schomaker M (2026). A Diagnostic to Find and Help Combat Stochastic
#' Positivity Issues, with a Focus on Continuous Treatments. *Journal of Causal
#' Inference*, 14(1):20250007. \doi{10.1515/jci-2025-0007}
#'
#' @examples
#' set.seed(1)
#' n <- 100
#' x1 <- rnorm(n)
#' dose <- rnorm(n, mean = x1)
#' df <- data.frame(dose = dose, x1 = x1)
#'
#' result <- check_edp(df, dose, x1, values = c(0, 1), exposure_type = "continuous")
#' result
#'
#' # An intervention can also be a function of the observed exposure, read as a
#' # shift away from the dose each observation received
#' shifted <- check_edp(
#'   df,
#'   dose,
#'   x1,
#'   values = list(0, 1, lower = function(.x) .x - 1),
#'   exposure_type = "continuous"
#' )
#' tidy(shifted)
#'
#' @export
check_edp <- function(
  .data,
  .exposure,
  .covariates,
  .outcome_covariates = NULL,
  .treatment_covariates = NULL,
  values = NULL,
  variant = c("data", "estimator"),
  kernel = c("gaussian"),
  bw_exposure = NULL,
  bw_covariates = NULL,
  categorical_similarity = 0,
  exposure_type = c("auto", "binary", "categorical", "continuous")
) {
  validate_data_frame(.data)
  variant <- resolve_arg_match(rlang::arg_match(variant))
  kernel <- resolve_arg_match(rlang::arg_match(kernel))
  validate_unit_scalar(categorical_similarity, "categorical_similarity")
  if (!is.null(bw_exposure)) {
    validate_nonnegative_scalar(bw_exposure, "bw_exposure")
  }
  if (!is.null(bw_covariates)) {
    validate_nonnegative_scalar(bw_covariates, "bw_covariates")
  }

  exposure_pos <- eval_select_column(
    rlang::enquo(.exposure),
    .data,
    ".exposure"
  )
  exposure_name <- names(exposure_pos)
  exposure_vec <- .data[[exposure_pos]]

  covariate_pos <- eval_select_columns(
    rlang::enquo(.covariates),
    .data,
    ".covariates"
  )
  validate_column_selection(covariate_pos, ".covariates")
  covariate_names <- names(covariate_pos)

  outcome_covariates_quo <- rlang::enquo(.outcome_covariates)
  treatment_covariates_quo <- rlang::enquo(.treatment_covariates)
  outcome_names <- resolve_covariate_names(
    outcome_covariates_quo,
    .data,
    covariate_names,
    ".outcome_covariates"
  )
  treatment_names <- resolve_covariate_names(
    treatment_covariates_quo,
    .data,
    covariate_names,
    ".treatment_covariates"
  )
  if (variant == "data") {
    warn_unused_estimator_covariates(
      outcome_covariates_quo,
      treatment_covariates_quo
    )
  }

  validate_complete_columns(.data, exposure_name, ".exposure")
  validate_finite_columns(.data, exposure_name, ".exposure")
  validate_encodable_columns(.data, covariate_names, ".covariates")
  validate_complete_columns(.data, covariate_names, ".covariates")
  validate_finite_columns(.data, covariate_names, ".covariates")
  if (variant == "estimator") {
    validate_encodable_columns(.data, outcome_names, ".outcome_covariates")
    validate_encodable_columns(.data, treatment_names, ".treatment_covariates")
    validate_complete_columns(.data, outcome_names, ".outcome_covariates")
    validate_finite_columns(.data, outcome_names, ".outcome_covariates")
    validate_complete_columns(.data, treatment_names, ".treatment_covariates")
    validate_finite_columns(.data, treatment_names, ".treatment_covariates")
  }

  n <- nrow(.data)
  if (n < 2) {
    abort(
      "{.arg .data} must have at least two rows, not {n}.",
      error_class = "positively_size_error"
    )
  }

  exposure_type <- resolve_exposure_type(
    exposure_type,
    exposure_vec,
    supported = diagnostic_supported_types()[["edp"]],
    fn = "check_edp"
  )

  interventions <- resolve_interventions(values, exposure_vec, exposure_type)

  compute_names <- if (variant == "estimator") {
    unique(c(outcome_names, treatment_names))
  } else {
    covariate_names
  }
  warn_unused_bandwidths(
    bw_exposure,
    bw_covariates,
    exposure_type,
    .data,
    compute_names
  )

  bw_exposure_resolved <- if (exposure_type == "continuous") {
    bw_exposure %||% (0.5 * stats::sd(as.double(exposure_vec)))
  } else {
    NA_real_
  }

  exposure_kernels <- lapply(
    interventions,
    function(intervention) {
      exposure_kernel_target(
        exposure_vec,
        intervention$target,
        exposure_type,
        bw_exposure_resolved,
        categorical_similarity
      )
    }
  )

  labels <- vapply(interventions, function(x) x$label, character(1))
  ids <- rep(seq_len(n), times = length(interventions))
  intervention_column <- rep(labels, each = n)
  value_column <- unlist(
    lapply(interventions, function(x) rep_len(x$target, n)),
    use.names = FALSE
  )

  if (variant == "data") {
    cov_bw <- resolve_covariate_bandwidths(
      .data,
      covariate_names,
      bw_covariates
    )
    similarity <- covariate_similarity(
      .data,
      covariate_names,
      cov_bw,
      categorical_similarity
    )
    edp <- unlist(
      lapply(exposure_kernels, function(e) edp_kernel_sum(similarity, e)),
      use.names = FALSE
    )
    results <- tibble::tibble(
      .id = ids,
      intervention = intervention_column,
      value = value_column,
      edp = edp
    )
    bandwidths <- list(exposure = bw_exposure_resolved, covariates = cov_bw)
  } else {
    outcome_bw <- resolve_covariate_bandwidths(
      .data,
      outcome_names,
      bw_covariates
    )
    treatment_bw <- resolve_covariate_bandwidths(
      .data,
      treatment_names,
      bw_covariates
    )
    outcome_similarity <- covariate_similarity(
      .data,
      outcome_names,
      outcome_bw,
      categorical_similarity
    )
    treatment_similarity <- covariate_similarity(
      .data,
      treatment_names,
      treatment_bw,
      categorical_similarity
    )
    edp_outcome <- unlist(
      lapply(
        exposure_kernels,
        function(e) edp_kernel_sum(outcome_similarity, e)
      ),
      use.names = FALSE
    )
    edp_treatment <- rep(
      rowSums(treatment_similarity),
      times = length(interventions)
    )
    results <- tibble::tibble(
      .id = ids,
      intervention = intervention_column,
      value = value_column,
      edp_outcome = edp_outcome,
      edp_treatment = edp_treatment,
      ideal_weight = edp_treatment / edp_outcome
    )
    bandwidths <- list(
      exposure = bw_exposure_resolved,
      outcome_covariates = outcome_bw,
      treatment_covariates = treatment_bw
    )
  }

  edp_result(
    results = results,
    exposure = exposure_name,
    exposure_type = exposure_type,
    n = as.integer(n),
    params = list(
      variant = variant,
      kernel = kernel,
      values = stats::setNames(
        lapply(interventions, function(x) x$spec),
        labels
      ),
      categorical_similarity = categorical_similarity,
      bw_exposure = bw_exposure_resolved,
      bw_covariates = bw_covariates,
      covariates = covariate_names,
      outcome_covariates = outcome_names,
      treatment_covariates = treatment_names
    ),
    call = rlang::current_call(),
    variant = variant,
    bandwidths = bandwidths
  )
}

# ---- Argument helpers -----------------------------------------------------

#' Resolve an optional covariate selection, defaulting to the base covariates
#'
#' @param quo A quosure from an optional data-masking covariate argument.
#' @param .data The data frame.
#' @param default The base covariate names used when the argument is `NULL`.
#' @param arg_name The argument name used in error messages.
#' @param call The calling environment, used to build the error's call.
#'
#' @return A character vector of covariate column names.
#' @keywords internal
#' @noRd
resolve_covariate_names <- function(
  quo,
  .data,
  default,
  arg_name,
  call = rlang::caller_env()
) {
  if (rlang::quo_is_null(quo)) {
    return(default)
  }
  selection <- eval_select_columns(quo, .data, arg_name, call = call)
  validate_column_selection(selection, arg_name, call = call)
  names(selection)
}

#' Resolve every spelling of `values` into labeled intervention records
#'
#' Each record is a `list(label, spec, target)`: `label` names the intervention
#' in the results and on a plot, `spec` is the element as the user wrote it, and
#' `target` is the intervened exposure, either one value for the whole sample or
#' one value per observation.
#'
#' A vector, and the default grid, give one record per value labeled by the
#' value itself. A list may hold single values under the same rule and, for a
#' continuous exposure, functions of the observed exposure. Every label is
#' derived before any function runs, so a list that cannot be labeled fails
#' without evaluating user code.
#'
#' @param values The user-supplied values, or `NULL` for the default grid.
#' @param exposure_vec The observed exposure vector.
#' @param exposure_type The resolved exposure type.
#' @param arg_name The argument name used in error messages.
#' @param call The calling environment, used to build the error's call.
#'
#' @return A list of intervention records.
#' @keywords internal
#' @noRd
resolve_interventions <- function(
  values,
  exposure_vec,
  exposure_type,
  arg_name = "values",
  call = rlang::caller_env()
) {
  if (!is.null(values) && length(values) == 0) {
    abort(
      "{.arg {arg_name}} must contain at least one value.",
      error_class = "positively_empty_error",
      call = call
    )
  }
  if (!is.list(values)) {
    if (!is.null(values)) {
      validate_values(values, exposure_type, arg_name = arg_name, call = call)
      validate_discrete_values(
        values,
        exposure_vec,
        exposure_type,
        arg_name = arg_name,
        call = call
      )
    }
    grid <- resolve_values(values, exposure_vec, exposure_type)
    return(lapply(seq_along(grid), function(i) {
      value <- grid[[i]]
      list(label = as.character(value), spec = value, target = value)
    }))
  }

  supplied <- names(values) %||% rep("", length(values))
  supplied[is.na(supplied)] <- ""
  labels <- intervention_labels(values, supplied, arg_name, call)
  validate_distinct_labels(labels, supplied, arg_name, call)
  lapply(seq_along(values), function(i) {
    resolve_one_intervention(
      values[[i]],
      labels[[i]],
      exposure_vec,
      exposure_type,
      arg_name,
      call
    )
  })
}

#' Derive one label per element of a list of interventions
#'
#' A name is the label wherever the user wrote one. An unnamed single value is
#' labeled by the value itself, and an unnamed function has nothing to be
#' called by, so it is rejected here rather than reaching a plot without an
#' axis label.
#'
#' @param values A list of interventions.
#' @param supplied The names the user wrote, one per element and `""` where the
#'   element has none.
#' @param arg_name The argument name used in error messages.
#' @param call The calling environment, used to build the error's call.
#'
#' @return A character vector of labels, one per element.
#' @keywords internal
#' @noRd
intervention_labels <- function(values, supplied, arg_name, call) {
  vapply(
    seq_along(values),
    function(i) {
      spec <- values[[i]]
      if (!is.function(spec) && !(is.atomic(spec) && length(spec) == 1)) {
        spec_class <- class(spec)[1]
        abort(
          c(
            "{.arg {arg_name}} must contain single values or functions of the exposure.",
            x = "Element {i} is a {.cls {spec_class}} of length {length(spec)}."
          ),
          error_class = "positively_type_error",
          call = call
        )
      }
      if (nzchar(supplied[[i]])) {
        return(supplied[[i]])
      }
      if (is.function(spec)) {
        abort(
          c(
            "Every function in {.arg {arg_name}} must be named.",
            i = "The name labels the intervention in the results and on a plot.",
            x = "Element {i} is an unnamed function."
          ),
          error_class = "positively_unnamed_error",
          call = call
        )
      }
      as.character(spec)
    },
    character(1)
  )
}

#' Validate that no two interventions share a label
#'
#' @param labels The derived labels.
#' @param supplied The names the user wrote, one per element and `""` where the
#'   element has none.
#' @param arg_name The argument name used in error messages.
#' @param call The calling environment, used to build the error's call.
#'
#' @return `labels`, invisibly, when every label is distinct.
#' @keywords internal
#' @noRd
validate_distinct_labels <- function(labels, supplied, arg_name, call) {
  repeated <- unique(labels[duplicated(labels)])
  if (length(repeated) == 0) {
    return(invisible(labels))
  }
  bullets <- c(
    "{.arg {arg_name}} must label every intervention distinctly.",
    x = "Duplicated label{?s}: {.val {repeated}}."
  )
  if (!all(nzchar(supplied[labels %in% repeated]))) {
    bullets <- c(
      bullets,
      i = "An element without a name is labeled by its own value."
    )
  }
  abort(bullets, error_class = "positively_duplicate_error", call = call)
}

#' Resolve one element of a list of interventions into a record
#'
#' @param spec The element as the user supplied it.
#' @param label The intervention's label.
#' @param exposure_vec The observed exposure vector.
#' @param exposure_type The resolved exposure type.
#' @param arg_name The argument name used in error messages.
#' @param call The calling environment, used to build the error's call.
#'
#' @return An intervention record.
#' @keywords internal
#' @noRd
resolve_one_intervention <- function(
  spec,
  label,
  exposure_vec,
  exposure_type,
  arg_name,
  call
) {
  if (!is.function(spec)) {
    validate_values(spec, exposure_type, arg_name = arg_name, call = call)
    validate_discrete_values(
      spec,
      exposure_vec,
      exposure_type,
      arg_name = arg_name,
      call = call
    )
    return(list(label = label, spec = spec, target = spec))
  }
  if (exposure_type != "continuous") {
    abort(
      c(
        "A function in {.arg {arg_name}} needs a continuous exposure.",
        x = "The exposure is {exposure_type}.",
        i = "A function maps each observed exposure to its intervened value."
      ),
      error_class = "positively_type_error",
      call = call
    )
  }
  target <- spec(exposure_vec)
  list(
    label = label,
    spec = spec,
    target = validate_intervention_target(
      target,
      label,
      length(exposure_vec),
      arg_name,
      call
    )
  )
}

#' Validate what an intervention function returned
#'
#' The result stands in for the exposure, so it has to meet what the exposure
#' column itself must meet: numeric, complete, and finite. A single value is
#' recycled over the sample, the one output length that does not already say
#' which observation each target belongs to.
#'
#' @param target The value the function returned.
#' @param label The intervention's label.
#' @param n The number of observations.
#' @param arg_name The argument name used in error messages.
#' @param call The calling environment, used to build the error's call.
#'
#' @return A double vector of length `n`.
#' @keywords internal
#' @noRd
validate_intervention_target <- function(target, label, n, arg_name, call) {
  if (!is.numeric(target)) {
    target_class <- class(target)[1]
    abort(
      "The {.arg {arg_name}} function {.val {label}} must return a numeric vector, not a {.cls {target_class}}.",
      error_class = "positively_type_error",
      call = call
    )
  }
  if (!length(target) %in% c(1L, n)) {
    abort(
      c(
        "The {.arg {arg_name}} function {.val {label}} must return one value per observation or a single value.",
        x = "It returned {length(target)} value{?s} for {n} observation{?s}."
      ),
      error_class = "positively_size_error",
      call = call
    )
  }
  target <- rep_len(as.double(target), n)
  if (anyNA(target)) {
    abort(
      "The {.arg {arg_name}} function {.val {label}} must not return missing values.",
      error_class = "positively_missing_error",
      call = call
    )
  }
  if (!all(is.finite(target))) {
    abort(
      "The {.arg {arg_name}} function {.val {label}} must not return non-finite values.",
      error_class = "positively_range_error",
      call = call
    )
  }
  target
}

#' Resolve the intervention-value grid
#'
#' @param values The user-supplied values, or `NULL` for the default grid.
#' @param exposure_vec The observed exposure vector.
#' @param exposure_type The resolved exposure type.
#'
#' @return A vector of intervention values.
#' @keywords internal
#' @noRd
resolve_values <- function(values, exposure_vec, exposure_type) {
  if (!is.null(values)) {
    return(values)
  }
  if (exposure_type == "continuous") {
    unique(stats::quantile(
      as.double(exposure_vec),
      probs = seq(0.1, 0.9, by = 0.1),
      names = FALSE,
      type = 7
    ))
  } else if (is.factor(exposure_vec)) {
    # A declared level no observation takes has no support by construction, so
    # it would add an intervention whose EDP is zero for every observation.
    levels(droplevels(exposure_vec))
  } else {
    sort(unique(exposure_vec))
  }
}

#' Validate a user-supplied intervention-value grid
#'
#' @param values The user-supplied intervention values.
#' @param exposure_type The resolved exposure type.
#' @param arg_name The argument name used in error messages.
#' @param call The calling environment, used to build the error's call.
#'
#' @return `values`, invisibly, when it is a non-empty, complete grid that is
#'   numeric for a continuous exposure.
#' @keywords internal
#' @noRd
validate_values <- function(
  values,
  exposure_type,
  arg_name = "values",
  call = rlang::caller_env()
) {
  if (length(values) == 0) {
    abort(
      "{.arg {arg_name}} must contain at least one value.",
      error_class = "positively_empty_error",
      call = call
    )
  }
  if (anyNA(values)) {
    abort(
      "{.arg {arg_name}} must not contain missing values.",
      error_class = "positively_missing_error",
      call = call
    )
  }
  if (exposure_type == "continuous" && !is.numeric(values)) {
    values_class <- class(values)[1]
    abort(
      "{.arg {arg_name}} must be numeric for a continuous exposure, not a {.cls {values_class}}.",
      error_class = "positively_type_error",
      call = call
    )
  }
  invisible(values)
}

#' Validate that discrete intervention values are values the exposure can take
#'
#' A binary or categorical exposure is matched exactly, so a value outside the
#' exposure's coding, whether a misspelled level or a label the column never
#' carries, would match no observation and read as a total positivity violation.
#' Such a value is rejected instead. What the exposure can take depends on what
#' the column declares: a factor declares its levels, used or not, and a binary
#' exposure is by definition its two observed values. A character exposure
#' declares nothing beyond the labels it carries, so those are its values. A
#' numeric or logical categorical exposure is the one open coding: any number
#' names a category, and a number no observation takes is a category without
#' support, whose EDP of zero is the honest reading. Matching follows
#' `discrete_matches()`, the rule the exposure kernel itself applies.
#'
#' @param values The user-supplied intervention values.
#' @param exposure_vec The observed exposure vector.
#' @param exposure_type The resolved exposure type.
#' @param arg_name The argument name used in error messages.
#' @param call The calling environment, used to build the error's call.
#'
#' @return `values`, invisibly, when every value is one the exposure can take
#'   or the exposure is continuous.
#' @keywords internal
#' @noRd
validate_discrete_values <- function(
  values,
  exposure_vec,
  exposure_type,
  arg_name = "values",
  call = rlang::caller_env()
) {
  if (exposure_type == "continuous") {
    return(invisible(values))
  }
  domain <- if (is.factor(exposure_vec)) {
    levels(exposure_vec)
  } else {
    sort(unique(exposure_vec))
  }
  open_coding <- exposure_type == "categorical" &&
    is_number_like(exposure_vec)
  known <- vapply(
    seq_along(values),
    function(i) {
      value <- values[[i]]
      (open_coding && is_number_like(value)) ||
        any(discrete_matches(domain, value))
    },
    logical(1)
  )
  if (all(known)) {
    return(invisible(values))
  }
  unknown <- as.character(values[!known])
  domain_labels <- as.character(domain)
  domain_kind <- if (is.factor(exposure_vec)) "levels" else "values"
  abort(
    c(
      "{.arg {arg_name}} must hold values the exposure can take.",
      x = "{.val {unknown}} {?is/are} not among the exposure's {domain_kind} {.val {domain_labels}}."
    ),
    error_class = "positively_args_error",
    call = call
  )
}

#' Warn when a supplied bandwidth reaches no continuous dimension
#'
#' Raises a classed warning when `bw_exposure` is supplied but the exposure is
#' not continuous, or when `bw_covariates` is supplied but none of the covariates
#' that enter the computation is a continuous dimension. In either case the
#' half-distance would be silently discarded.
#'
#' @param bw_exposure The user-supplied exposure half-distance, or `NULL`.
#' @param bw_covariates The user-supplied covariate half-distance, or `NULL`.
#' @param exposure_type The resolved exposure type.
#' @param .data The data frame.
#' @param compute_names The covariate columns that enter the computation.
#' @param call The calling environment, used to build the warning's call.
#'
#' @return Invisibly `NULL`; raises warnings as a side effect.
#' @keywords internal
#' @noRd
warn_unused_bandwidths <- function(
  bw_exposure,
  bw_covariates,
  exposure_type,
  .data,
  compute_names,
  call = rlang::caller_env()
) {
  if (!is.null(bw_exposure) && exposure_type != "continuous") {
    warn(
      c(
        "{.arg bw_exposure} was supplied but the exposure is not continuous.",
        i = "The half-distance is ignored for a {exposure_type} exposure."
      ),
      warning_class = "positively_unused_arg_warning",
      call = call
    )
  }
  has_continuous <- any(vapply(
    compute_names,
    function(column) is_continuous_covariate(.data[[column]]),
    logical(1)
  ))
  if (!is.null(bw_covariates) && !has_continuous) {
    warn(
      c(
        "{.arg bw_covariates} was supplied but no covariate is continuous.",
        i = "The half-distance applies to every numeric covariate except one with exactly two distinct values."
      ),
      warning_class = "positively_unused_arg_warning",
      call = call
    )
  }
  invisible()
}

#' Warn when estimator covariates are supplied to the data variant
#'
#' The `.outcome_covariates` and `.treatment_covariates` selections shape the
#' estimator variant alone. Supplying either under the data variant has no
#' effect, so a classed warning flags the discarded selection.
#'
#' @param outcome_quo The captured `.outcome_covariates` selection.
#' @param treatment_quo The captured `.treatment_covariates` selection.
#' @param call The calling environment, used to build the warning's call.
#'
#' @return Invisibly `NULL`; raises a warning as a side effect.
#' @keywords internal
#' @noRd
warn_unused_estimator_covariates <- function(
  outcome_quo,
  treatment_quo,
  call = rlang::caller_env()
) {
  supplied <- character(0)
  if (!rlang::quo_is_null(outcome_quo)) {
    supplied <- c(supplied, ".outcome_covariates")
  }
  if (!rlang::quo_is_null(treatment_quo)) {
    supplied <- c(supplied, ".treatment_covariates")
  }
  if (length(supplied) > 0) {
    warn(
      c(
        "{.arg {supplied}} {?applies/apply} only to the estimator variant.",
        i = "The {cli::qty(supplied)}selection{?s} {?is/are} ignored when {.arg variant} is {.val {\"data\"}}."
      ),
      warning_class = "positively_unused_arg_warning",
      call = call
    )
  }
  invisible()
}

#' Validate a single number in the closed unit interval
#'
#' @param x A candidate value.
#' @param arg_name The argument name used in error messages.
#' @param call The calling environment, used to build the error's call.
#'
#' @return `x`, invisibly, when it is a single value in `[0, 1]`.
#' @keywords internal
#' @noRd
validate_unit_scalar <- function(x, arg_name, call = rlang::caller_env()) {
  if (!is.numeric(x) || length(x) != 1 || is.na(x) || !is.finite(x)) {
    abort(
      "{.arg {arg_name}} must be a single number.",
      error_class = "positively_type_error",
      call = call
    )
  }
  if (x < 0 || x > 1) {
    abort(
      c(
        "{.arg {arg_name}} must be between {.val {0}} and {.val {1}}.",
        x = "Found {.val {x}}."
      ),
      error_class = "positively_range_error",
      call = call
    )
  }
  invisible(x)
}

#' Validate a single non-negative number
#'
#' @param x A candidate value.
#' @param arg_name The argument name used in error messages.
#' @param call The calling environment, used to build the error's call.
#'
#' @return `x`, invisibly, when it is a single finite value of at least `0`.
#' @keywords internal
#' @noRd
validate_nonnegative_scalar <- function(
  x,
  arg_name,
  call = rlang::caller_env()
) {
  if (!is.numeric(x) || length(x) != 1 || is.na(x) || !is.finite(x)) {
    abort(
      "{.arg {arg_name}} must be a single finite number.",
      error_class = "positively_type_error",
      call = call
    )
  }
  if (x < 0) {
    abort(
      c(
        "{.arg {arg_name}} must not be negative.",
        x = "Found {.val {x}}."
      ),
      error_class = "positively_range_error",
      call = call
    )
  }
  invisible(x)
}

# ---- Kernel machinery -----------------------------------------------------

#' The exposure-dimension kernel for one intervention value
#'
#' @param exposure_vec The observed exposure vector.
#' @param a A single intervention value.
#' @param exposure_type The resolved exposure type.
#' @param bw The continuous-exposure half-distance (ignored when discrete).
#' @param categorical_similarity The non-matching kernel value for discrete
#'   exposures.
#'
#' @return A numeric vector, one kernel value per observation.
#' @keywords internal
#' @noRd
exposure_kernel <- function(
  exposure_vec,
  a,
  exposure_type,
  bw,
  categorical_similarity
) {
  if (exposure_type == "continuous") {
    continuous_kernel(as.double(exposure_vec) - a, bw)
  } else {
    match_kernel(exposure_vec, a, categorical_similarity)
  }
}

#' The exposure-dimension kernel for one intervention target
#'
#' A single target is one point every observation is moved to, so the kernel is
#' one value per observation. A target per observation makes the kernel an
#' `n` by `n` matrix instead, rows indexing the intervened-on point and columns
#' the observed sample.
#'
#' @param exposure_vec The observed exposure vector.
#' @param target A single intervention value, or one per observation.
#' @param exposure_type The resolved exposure type.
#' @param bw The continuous-exposure half-distance (ignored when discrete).
#' @param categorical_similarity The non-matching kernel value for discrete
#'   exposures.
#'
#' @return A numeric vector of length `n`, or an `n` by `n` numeric matrix.
#' @keywords internal
#' @noRd
exposure_kernel_target <- function(
  exposure_vec,
  target,
  exposure_type,
  bw,
  categorical_similarity
) {
  if (length(target) == 1) {
    return(exposure_kernel(
      exposure_vec,
      target,
      exposure_type,
      bw,
      categorical_similarity
    ))
  }
  continuous_kernel(outer(target, as.double(exposure_vec), "-"), bw)
}

#' Sum the product kernel over the sample for every observation
#'
#' @param similarity The `n` by `n` covariate similarity matrix.
#' @param kernel The exposure kernel: one value per observation for a single
#'   target, or an `n` by `n` matrix for one target per observation.
#'
#' @return A numeric vector of length `n`.
#' @keywords internal
#' @noRd
edp_kernel_sum <- function(similarity, kernel) {
  if (is.matrix(kernel)) {
    return(rowSums(similarity * kernel))
  }
  as.double(similarity %*% kernel)
}

#' The reparameterized Gaussian kernel over a difference vector
#'
#' Returns `0.5 ^ ((delta / bw) ^ 2)`, which equals `1` at `delta == 0` and
#' `0.5` at `abs(delta) == bw`. A half-distance of `0` counts exact matches.
#'
#' @param delta A numeric vector or matrix of differences.
#' @param bw The half-distance.
#'
#' @return A numeric object in `[0, 1]`, shaped like `delta`.
#' @keywords internal
#' @noRd
continuous_kernel <- function(delta, bw) {
  if (bw == 0) {
    matches <- delta == 0
    # Assigning the storage mode keeps a matrix a matrix, which as.double()
    # would flatten.
    storage.mode(matches) <- "double"
    return(matches)
  }
  0.5^((delta / bw)^2)
}

#' Blend match indicators with the non-matching kernel value
#'
#' Maps a logical match indicator to `1` on a match and `categorical_similarity`
#' otherwise. This is the single source of the categorical kernel formula, shared
#' by the one-value match kernel and the pairwise similarity matrix.
#'
#' @param matches A logical vector or matrix of match indicators.
#' @param categorical_similarity The kernel value for non-matching categories.
#'
#' @return A numeric object of the same shape as `matches`.
#' @keywords internal
#' @noRd
blend_match <- function(matches, categorical_similarity) {
  categorical_similarity + (1 - categorical_similarity) * matches
}

#' The match kernel comparing a vector against one value
#'
#' @param x A vector of observed categories.
#' @param value A single comparison value.
#' @param categorical_similarity The kernel value for non-matching categories.
#'
#' @return A numeric vector: `1` on a match, `categorical_similarity` otherwise.
#' @keywords internal
#' @noRd
match_kernel <- function(x, value, categorical_similarity) {
  blend_match(discrete_matches(x, value), categorical_similarity)
}

#' Match observed discrete values against one value
#'
#' Numbers and logicals are compared as numbers, so a logical exposure matches
#' `0` and `1`, a 0/1 exposure matches `FALSE` and `TRUE`, and `1e5` matches
#' `100000L`, none of which agree as text. Every other pairing, a factor or
#' character exposure among them, is compared by its labels.
#'
#' @param x A vector of observed values.
#' @param value A single comparison value.
#'
#' @return A logical vector the length of `x`.
#' @keywords internal
#' @noRd
discrete_matches <- function(x, value) {
  if (is_number_like(x) && is_number_like(value)) {
    return(as.double(x) == as.double(value))
  }
  as.character(x) == as.character(value)
}

#' Whether a covariate is a continuous kernel dimension
#'
#' A numeric covariate is continuous unless it takes exactly two distinct
#' values. Ring and Schomaker read binary variables with the match kernel, so a
#' 0/1 indicator gives the same EDP whether it is coded as numbers, logicals, or
#' a factor. A constant numeric covariate stays continuous: its half-distance is
#' zero and every pair matches, the same factor of `1` the match kernel gives.
#'
#' @param values A covariate column.
#'
#' @return A single logical.
#' @keywords internal
#' @noRd
is_continuous_covariate <- function(values) {
  is.numeric(values) && length(unique(values)) != 2
}

#' Whether a vector compares as numbers
#'
#' @param x A vector.
#'
#' @return `TRUE` for a numeric or logical vector, `FALSE` otherwise, a factor
#'   included.
#' @keywords internal
#' @noRd
is_number_like <- function(x) {
  is.numeric(x) || is.logical(x)
}

#' Resolve per-covariate half-distances for the continuous covariates
#'
#' @param .data The data frame.
#' @param columns The covariate column names.
#' @param bw_covariates The supplied half-distance, or `NULL` for `1 * sd`.
#'
#' @return A named numeric vector of half-distances for the continuous
#'   covariates.
#' @keywords internal
#' @noRd
resolve_covariate_bandwidths <- function(.data, columns, bw_covariates) {
  continuous_columns <- columns[vapply(
    columns,
    function(column) is_continuous_covariate(.data[[column]]),
    logical(1)
  )]
  vapply(
    continuous_columns,
    function(column) {
      if (is.null(bw_covariates)) {
        stats::sd(.data[[column]])
      } else {
        bw_covariates
      }
    },
    numeric(1)
  )
}

#' The pairwise covariate similarity matrix
#'
#' Multiplies one per-dimension kernel matrix per covariate: continuous
#' covariates use the reparameterized Gaussian kernel, and every other covariate,
#' a binary numeric one included, uses the match kernel. Entry `[i, j]` is the product-kernel similarity between the
#' covariates of observations `i` and `j`.
#'
#' @param .data The data frame.
#' @param columns The covariate column names.
#' @param cov_bw A named numeric vector of half-distances for continuous
#'   covariates.
#' @param categorical_similarity The non-matching kernel value.
#'
#' @return An `n` by `n` numeric matrix.
#' @keywords internal
#' @noRd
covariate_similarity <- function(
  .data,
  columns,
  cov_bw,
  categorical_similarity
) {
  n <- nrow(.data)
  similarity <- matrix(1, nrow = n, ncol = n)
  for (column in columns) {
    values <- .data[[column]]
    if (is_continuous_covariate(values)) {
      dimension <- continuous_kernel(
        outer(values, values, "-"),
        cov_bw[[column]]
      )
    } else {
      # Numbers are matched as numbers, so two values that differ only past the
      # fifteenth significant digit are not merged by their text.
      if (!is_number_like(values)) {
        values <- as.character(values)
      }
      dimension <- blend_match(
        outer(values, values, "=="),
        categorical_similarity
      )
    }
    similarity <- similarity * dimension
  }
  similarity
}

#' The measures an EDP variant reports
#'
#' @param variant Either `"data"` or `"estimator"`.
#'
#' @return A character vector of `@results` column names.
#' @keywords internal
#' @noRd
edp_measures <- function(variant) {
  if (variant == "estimator") {
    c("edp_outcome", "edp_treatment", "ideal_weight")
  } else {
    "edp"
  }
}

# ---- Methods --------------------------------------------------------------

method(glance, edp_result) <- function(x, ...) {
  ranges <- do.call(
    c,
    lapply(edp_measures(x@variant), function(measure) {
      values <- x@results[[measure]]
      bounds <- list(min(values), max(values))
      names(bounds) <- paste0(measure, c("_min", "_max"))
      bounds
    })
  )
  tibble::as_tibble(c(
    list(
      n = x@n,
      variant = x@variant,
      n_values = length(x@params$values)
    ),
    ranges
  ))
}

method(diagnostic_label, edp_result) <- function(x) {
  "Effective data points"
}

method(diagnostic_headline, edp_result) <- function(x) {
  measure <- edp_primary_column(x@results)
  values <- x@results[[measure]]
  variant <- if (x@variant == "data") "Data" else "Estimator"
  n_values <- length(x@params$values)
  cli::format_inline(
    "{variant} variant over {n_values} intervention value{?s}; {measure} {round(min(values), 3)} to {round(max(values), 3)}"
  )
}

method(print, edp_result) <- function(x, ...) {
  results <- x@results
  columns <- edp_measures(x@variant)
  cat_cli({
    cli::cli_h1("{diagnostic_label(x)}")
    cli::cli_text("Exposure: {.val {x@exposure}} ({x@exposure_type})")
    cli::cli_text("Observations: {x@n}")
    cli::cli_text("Variant: {x@variant}")
    cli::cli_text("Intervention values: {length(x@params$values)}")
    for (column in columns) {
      values <- results[[column]]
      cli::cli_text(
        "{column} range: {round(min(values), 3)} to {round(max(values), 3)}"
      )
    }
  })
  invisible(x)
}

#' The primary EDP measure column of a results tibble
#'
#' The data variant reports `edp`; the estimator variant reports `edp_outcome`.
#' This is the single source of that rule, shared by the print and plot methods.
#'
#' @param results An `edp_result` results tibble.
#'
#' @return The name of the primary EDP column.
#' @keywords internal
#' @noRd
edp_primary_column <- function(results) {
  if ("edp" %in% names(results)) "edp" else "edp_outcome"
}
