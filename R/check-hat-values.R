# S7 methods defined here are wired up at load time by S7::methods_register().

#' The hat-value diagnostic result class
#'
#' `hat_values_result` is the S7 class returned by [check_hat_values()]. It
#' extends [positivity_diagnostic] with the scalar summaries of the null
#' comparison. It is created internally and is not constructed directly by
#' users.
#'
#' @noRd
hat_values_result <- new_class(
  "hat_values_result",
  parent = positivity_diagnostic,
  properties = list(
    phi_hat = class_double,
    null_dist = class_double,
    null_quantile = class_double,
    exceeds_null = class_logical,
    p = class_integer
  ),
  validator = function(self) {
    if (length(self@phi_hat) != 1) {
      "@phi_hat must be a single value"
    } else if (length(self@null_quantile) != 1) {
      "@null_quantile must be a single value"
    } else if (length(self@exceeds_null) != 1) {
      "@exceeds_null must be a single value"
    } else if (length(self@p) != 1 || is.na(self@p)) {
      "@p must be a single integer"
    }
  }
)

#' Diagnose positivity for continuous exposures with hat values
#'
#' `check_hat_values()` computes the hat-value (leverage) positivity diagnostic
#' of Moodie and Schulz (2025) for continuous exposures. It measures how far a set
#' of candidate exposure-covariate combinations sits from the observed data by
#' the leverage those combinations would exert on a linear model, then compares
#' the observed leverage profile against a null in which the exposure is drawn
#' independently of the covariates.
#'
#' @details
#' The method (the paper's Box 1) constructs the linear design matrix
#' \eqn{M = [1, D, X]}, containing an intercept, the continuous exposure `D`,
#' and the encoded covariates `X`. With `q` encoded covariate columns, `M` has
#' \eqn{p = q + 2} columns. A numeric or logical covariate contributes one
#' column; a factor or character covariate contributes one fewer column than it
#' has levels, as treatment-contrast indicators when the factor is unordered and
#' as polynomial contrasts when it is ordered. The two encodings span the same
#' space, so `q` and the hat values are the same either way. For each requested
#' exposure quantile \eqn{d_j} and observed covariate vector \eqn{x_i}, it
#' constructs the candidate column vector \eqn{x_* = (1, d_j, x_i)^\top} and
#' calculates its leverage (hat value) \eqn{h_* = x_*^\top (M^\top M)^{-1} x_*}.
#' A candidate is flagged as high leverage when \eqn{h_* > \mathrm{threshold}
#' \times p / n}, with the default `threshold` of 2 reproducing the paper's
#' \eqn{2p/n} rule. The summary statistic \eqn{\hat{\phi}} is the proportion of
#' candidates that are high leverage.
#'
#' Because a high value of \eqn{\hat{\phi}} can arise from the shape of the
#' exposure distribution alone, the diagnostic calibrates it against a null in
#' which the exposure is drawn independently of the covariates. Each of
#' `null_reps` replicates redraws the exposure, rebuilds the design matrix, and
#' recomputes \eqn{\hat{\phi}} at the same candidate points. If a resampled
#' exposure produces a rank-deficient design matrix, as a bootstrap draw on a
#' few-valued exposure can, the inverse required by the leverage formula is
#' undefined. The function then draws the exposure again, and raises a
#' `positively_rank_error` if 100 draws in a row are rank deficient. The
#' observed \eqn{\hat{\phi}} is compared against the `conf_level` quantile of
#' this null distribution; when it exceeds that quantile, `exceeds_null` is
#' `TRUE`. Factor covariates enter the design over their observed levels, so a
#' declared level no observation takes adds no column.
#'
#' Three null-resampling schemes are available through `null_method`.
#' `"permutation"` (the default) randomly reorders the observed exposures,
#' preserving their empirical distribution exactly. `"bootstrap"` samples from
#' that empirical distribution with replacement, so the observed frequencies can
#' vary across replicates. `"gaussian"` draws from a normal distribution with
#' the observed mean and standard deviation. These choices allow the null
#' comparison to reflect features of the observed exposure distribution. A
#' uniform null is deliberately not offered, because it discards the shape of
#' that distribution: on a skewed exposure, it spreads the draws more evenly
#' than the data are spread.
#'
#' `high_leverage` identifies candidates above the specified leverage cutoff. It
#' is used to calculate \eqn{\hat{\phi}} and does not constitute a calibrated
#' test for an individual observation. Because \eqn{\hat{\phi}} depends
#' steeply on the percentile grid, interpret it relative to its null
#' distribution rather than by its absolute value.
#'
#' @param .data A data frame.
#' @param .exposure The continuous exposure column, selected with data-masking.
#'   Under the default `exposure_type = "auto"`, `check_hat_values()` aborts when
#'   the exposure is detected as binary or categorical; declaring
#'   `exposure_type = "continuous"` accepts any numeric column.
#' @param .covariates The covariate columns, selected with tidyselect. Numeric,
#'   logical, factor, and character columns are accepted; a factor or character
#'   column is expanded internally to one fewer column than it has levels, as
#'   treatment-contrast indicators when the factor is unordered and as
#'   polynomial contrasts when it is ordered. The two encodings span the same
#'   space, so the hat values are the same either way.
#' @param probs A numeric vector of probabilities in `[0, 1]` used to calculate
#'   candidate exposure quantiles. Defaults to `seq(0.05, 0.95, by = 0.05)`,
#'   which is this package's choice: the paper's Box 1 names no
#'   percentiles. Because \eqn{\hat{\phi}} depends steeply on the grid, read
#'   it against its null distribution rather than against values reported in
#'   the paper.
#' @param threshold The leverage cutoff multiplier. A candidate is flagged when
#'   its hat value exceeds `threshold * p / n`. Defaults to `2`.
#' @param null_reps The number of null replicates used to calibrate
#'   \eqn{\hat{\phi}}. Defaults to `500`.
#' @param null_method The null-resampling scheme, one of `"permutation"`
#'   (permute observed exposures, the default), `"bootstrap"` (resample observed
#'   exposures with replacement), or `"gaussian"` (draw from a matched normal).
#'   A uniform null is deliberately not offered; see Details.
#' @param conf_level The probability used to select the comparison quantile of
#'   the null distribution. Must be strictly between zero and one. The default,
#'   `0.95`, selects the 0.95 quantile.
#' @param exposure_type One of `"auto"` (detect from the data, the default) or
#'   `"continuous"`. Set `exposure_type = "continuous"` to analyze a numeric
#'   dose that automatic detection classifies as categorical, such as a dose
#'   recorded at a handful of milligram levels. This setting requires only a
#'   numeric column, so it also accepts numeric columns with only two distinct
#'   values. Use it only when a continuous-exposure analysis is appropriate.
#'
#' @return A `hat_values_result` object, an S7 subclass of
#'   [positivity_diagnostic]. Its `@results` tibble has one row per candidate
#'   point with columns `.id` (the covariate row index), `prob` (the exposure
#'   percentile), `value` (the candidate exposure value \eqn{d_j}), `hat_value`
#'   (the leverage), and `high_leverage` (the logical flag). It also stores the
#'   observed proportion `@phi_hat`, the vector of null replicates `@null_dist`,
#'   the null quantile `@null_quantile`, the logical comparison `@exceeds_null`,
#'   and the number of design columns `@p`, \eqn{p = q + 2} for `q` encoded
#'   covariate columns. The leverage cutoff is `threshold * p / n`, which
#'   defaults to \eqn{2p/n}.
#'
#'   [generics::glance()] returns a one-row tibble with `n` (the sample size),
#'   `phi_hat`, `null_quantile`, `exceeds_null` (kept logical), the counts
#'   `n_high_leverage` and `n_candidates` that `phi_hat` is the ratio of, and
#'   `p`.
#'
#' @references
#' Moodie EEM, Schulz J (2025). A Simple Diagnostic for the Positivity
#' Assumption for Continuous Exposures. *Statistics in Medicine*,
#' 44(15-17):e70194.
#' \doi{10.1002/sim.70194}
#'
#' @examples
#' set.seed(1)
#' n <- 200
#' x1 <- rnorm(n)
#' # The exposure depends on x1, so extreme doses are implausible for some
#' # covariate values.
#' dose <- rnorm(n, mean = x1)
#' df <- data.frame(dose = dose, x1 = x1)
#'
#' # null_reps is small here to keep the example fast.
#' result <- check_hat_values(df, dose, x1, null_reps = 50)
#' result
#'
#' @export
check_hat_values <- function(
  .data,
  .exposure,
  .covariates,
  probs = seq(0.05, 0.95, by = 0.05),
  threshold = 2,
  null_reps = 500,
  null_method = c("permutation", "bootstrap", "gaussian"),
  conf_level = 0.95,
  exposure_type = c("auto", "continuous")
) {
  validate_data_frame(.data)
  validate_prob(probs, arg_name = "probs")
  validate_probability(conf_level, arg_name = "conf_level")
  validate_positive_number(threshold, arg_name = "threshold")
  validate_count(null_reps, arg_name = "null_reps")
  null_method <- resolve_arg_match(rlang::arg_match(null_method))

  exposure_pos <- eval_select_column(
    rlang::enquo(.exposure),
    .data,
    ".exposure"
  )
  exposure_name <- names(exposure_pos)
  exposure_vec <- .data[[exposure_pos]]

  exposure_type <- resolve_exposure_type(
    exposure_type,
    exposure_vec,
    supported = diagnostic_supported_types()[["hat_values"]],
    fn = "check_hat_values"
  )

  covariate_pos <- eval_select_columns(
    rlang::enquo(.covariates),
    .data,
    ".covariates"
  )
  validate_column_selection(covariate_pos, ".covariates")

  covariate_names <- names(covariate_pos)
  validate_encodable_columns(.data, covariate_names, ".covariates")
  validate_complete_columns(.data, covariate_names, ".covariates")
  validate_finite_columns(.data, covariate_names, ".covariates")
  validate_numeric_columns(.data, exposure_name, ".exposure")
  validate_finite_columns(.data, exposure_name, ".exposure")

  dose <- as.double(exposure_vec)
  covariates <- encode_covariate_matrix(.data[covariate_pos])
  n <- nrow(.data)

  design <- cbind(1, dose, covariates)
  p <- ncol(design)
  design_qr <- qr(design)
  if (design_qr$rank < p) {
    abort(
      c(
        "The design matrix formed from {.arg .exposure} and {.arg .covariates} is not full rank.",
        i = "Check for constant or collinear columns in {.arg .covariates}."
      ),
      error_class = "positively_rank_error"
    )
  }
  gram_inverse <- gram_inverse_from_qr(design_qr, p)
  cutoff <- threshold * p / n

  candidate_values <- stats::quantile(
    dose,
    probs = probs,
    names = FALSE,
    type = 7
  )
  hat_values <- candidate_hat_values(gram_inverse, candidate_values, covariates)

  high_leverage <- hat_values > cutoff
  results <- tibble::tibble(
    .id = rep(seq_len(n), times = length(probs)),
    prob = rep(probs, each = n),
    value = rep(candidate_values, each = n),
    hat_value = hat_values,
    high_leverage = high_leverage
  )
  phi_hat <- mean(high_leverage)

  null_dist <- null_phi_distribution(
    dose = dose,
    covariates = covariates,
    candidate_values = candidate_values,
    cutoff = cutoff,
    null_reps = null_reps,
    null_method = null_method
  )
  null_quantile <- stats::quantile(
    null_dist,
    probs = conf_level,
    names = FALSE,
    type = 7
  )

  hat_values_result(
    results = results,
    exposure = exposure_name,
    exposure_type = exposure_type,
    n = as.integer(n),
    params = list(
      probs = probs,
      threshold = threshold,
      null_reps = null_reps,
      null_method = null_method,
      conf_level = conf_level
    ),
    call = rlang::current_call(),
    phi_hat = phi_hat,
    null_dist = null_dist,
    null_quantile = null_quantile,
    exceeds_null = phi_hat > null_quantile,
    p = as.integer(p)
  )
}

#' Expand covariate columns into the numeric block of the design matrix
#'
#' Numeric and logical columns each contribute one column; a factor or character
#' column expands to one fewer column than it has levels, as treatment-contrast
#' indicators when the factor is unordered and as polynomial contrasts when it is
#' ordered. The intercept `stats::model.matrix()` prepends is dropped, because
#' the design matrix carries its own.
#'
#' @param covariates A data frame of the selected covariate columns.
#' @param call The calling environment, used to build the error's call.
#'
#' @return A numeric matrix with one row per observation and one column per
#'   encoded term.
#' @noRd
encode_covariate_matrix <- function(covariates, call = rlang::caller_env()) {
  # Fixing character columns to factors once on the observed data pins their
  # levels, so the encoding does not depend on which rows a later step sees. A
  # declared level no observation takes would encode to an all-zero indicator
  # and make the design rank deficient, so only observed levels are kept.
  covariates[] <- lapply(covariates, function(column) {
    if (is.character(column)) {
      factor(column)
    } else if (is.factor(column)) {
      droplevels(column)
    } else {
      column
    }
  })

  # A factor with one observed level has no contrast to take, and
  # stats::model.matrix() reports that as a bare condition from
  # `contrasts<-`, so the shortfall is caught before it gets there.
  single_level <- names(covariates)[vapply(
    covariates,
    function(column) is.factor(column) && nlevels(column) < 2,
    logical(1)
  )]
  if (length(single_level) > 0) {
    abort(
      c(
        "The design matrix formed from {.arg .exposure} and {.arg .covariates} is not full rank.",
        x = "{.val {single_level}} {?has/have} fewer than two observed levels.",
        i = "A factor or character covariate needs at least two observed levels to enter the design."
      ),
      error_class = "positively_rank_error",
      call = call
    )
  }

  stats::model.matrix(~., data = covariates)[, -1, drop = FALSE]
}

#' Invert a design cross-product from its QR decomposition
#'
#' Forms \eqn{(M^\top M)^{-1}} from the QR decomposition of \eqn{M} as
#' \eqn{(R^\top R)^{-1}}, undoing the column pivoting so the result is in the
#' original column order. Working from \eqn{R} keeps the effective condition
#' number at that of \eqn{M} rather than its square.
#'
#' @param design_qr The QR decomposition of the design matrix.
#' @param p The number of design columns.
#'
#' @return The `p` by `p` inverse cross-product matrix.
#' @noRd
gram_inverse_from_qr <- function(design_qr, p) {
  pivoted_inverse <- chol2inv(qr.R(design_qr))
  gram_inverse <- matrix(0, p, p)
  gram_inverse[design_qr$pivot, design_qr$pivot] <- pivoted_inverse
  gram_inverse
}

#' Leverage of every candidate point against a fitted design
#'
#' Computes the hat value \eqn{x_*^\top A x_*} for every candidate point
#' \eqn{x_* = (1, d_j, x_i)^\top}, formed by crossing each candidate exposure
#' value with every observed covariate row, given a precomputed
#' \eqn{A = (M^\top M)^{-1}}.
#'
#' @param gram_inverse The inverse of the design cross-product, a `p` by `p`
#'   matrix.
#' @param candidate_values A numeric vector of candidate exposure values.
#' @param covariates The encoded covariate matrix, `n` by `q`.
#'
#' @return A numeric vector of length `length(candidate_values) * n`, ordered so
#'   that all `n` covariate rows for the first candidate value come first.
#' @noRd
candidate_hat_values <- function(gram_inverse, candidate_values, covariates) {
  n <- nrow(covariates)
  intercept <- rep(1, n)
  per_value <- lapply(candidate_values, function(value) {
    candidates <- cbind(intercept, rep(value, n), covariates)
    rowSums((candidates %*% gram_inverse) * candidates)
  })
  unlist(per_value, use.names = FALSE)
}

#' The null distribution of the leverage summary statistic
#'
#' Draws `null_reps` replicates in which the exposure is redrawn independently
#' of the covariates according to `null_method`, then recomputes
#' \eqn{\hat{\phi}} at the same candidate points. Every replicate is computed
#' on a full-rank design; see `draw_null_gram_inverse()`.
#'
#' @param dose The observed exposure vector.
#' @param covariates The encoded covariate matrix.
#' @param candidate_values The candidate exposure values, held fixed from the
#'   observed exposure.
#' @param cutoff The leverage cutoff `threshold * p / n`.
#' @param null_reps The number of replicates.
#' @param null_method One of `"permutation"`, `"bootstrap"`, or `"gaussian"`.
#'
#' @return A numeric vector of length `null_reps` of null \eqn{\hat{\phi}}
#'   values.
#' @noRd
null_phi_distribution <- function(
  dose,
  covariates,
  candidate_values,
  cutoff,
  null_reps,
  null_method
) {
  n <- length(dose)
  dose_mean <- mean(dose)
  dose_sd <- stats::sd(dose)
  draw_null_dose <- switch(
    null_method,
    permutation = function() sample(dose),
    bootstrap = function() sample(dose, size = n, replace = TRUE),
    gaussian = function() stats::rnorm(n, mean = dose_mean, sd = dose_sd)
  )
  vapply(
    seq_len(null_reps),
    function(rep) {
      null_gram_inverse <- draw_null_gram_inverse(
        draw_null_dose,
        covariates,
        null_method = null_method
      )
      null_hat_values <- candidate_hat_values(
        null_gram_inverse,
        candidate_values,
        covariates
      )
      mean(null_hat_values > cutoff)
    },
    numeric(1)
  )
}

#' Draw one null exposure whose design is full rank and invert its cross-product
#'
#' A redrawn exposure can leave the null design short of full rank: a bootstrap
#' draw that repeats one dose across a covariate pattern, or a few-valued dose
#' that lines up with a covariate. Such a design has no inverse cross-product,
#' and one whose pivot is merely tiny has an inverse with enormous entries that
#' would enter the null distribution as if they were leverage. The draw is
#' therefore repeated until the design is full rank, so every replicate is
#' computed on a design of the same rank as the observed one. The observed
#' design is full rank, so a null that cannot produce one in `max_draws`
#' consecutive draws is an error rather than a loop.
#'
#' @param draw_null_dose A function of no arguments returning one null exposure
#'   vector.
#' @param covariates The encoded covariate matrix.
#' @param null_method The null-resampling scheme, used to word the hint, or
#'   `NULL` when it is unknown.
#' @param max_draws The number of consecutive draws allowed per replicate.
#' @param call The calling environment, used to build the error's call.
#'
#' @return The inverse cross-product of a full-rank null design.
#' @noRd
draw_null_gram_inverse <- function(
  draw_null_dose,
  covariates,
  null_method = NULL,
  max_draws = 100L,
  call = rlang::caller_env()
) {
  p <- ncol(covariates) + 2L
  for (draw in seq_len(max_draws)) {
    null_qr <- qr(cbind(1, draw_null_dose(), covariates))
    if (null_qr$rank == p) {
      return(gram_inverse_from_qr(null_qr, p))
    }
  }
  # Gaussian draws are continuous, so they leave the design rank deficient with
  # probability zero; only the empirical schemes can repeat a dose pattern.
  hint <- if (identical(null_method, "gaussian")) {
    "Check the covariates for a pattern the exposure cannot vary within, or supply more observations."
  } else {
    "This happens when the exposure takes few distinct values relative to the covariate patterns; try {.code null_method = \"gaussian\"}, whose continuous draws avoid this, or use more observations."
  }
  abort(
    c(
      "The null distribution could not be drawn on a full-rank design.",
      x = "{max_draws} consecutive null draws of the exposure gave a design that is not full rank.",
      i = hint
    ),
    error_class = "positively_rank_error",
    call = call
  )
}

# ---- Methods --------------------------------------------------------------

method(glance, hat_values_result) <- function(x, ...) {
  high_leverage <- x@results$high_leverage
  tibble::tibble(
    n = x@n,
    phi_hat = x@phi_hat,
    null_quantile = x@null_quantile,
    exceeds_null = x@exceeds_null,
    n_high_leverage = sum(high_leverage),
    n_candidates = length(high_leverage),
    p = x@p
  )
}

method(statistic_thresholds, hat_values_result) <- function(x) {
  c(
    phi_hat = x@null_quantile,
    # A candidate is high leverage when its hat value exceeds threshold * p / n,
    # so the count's cut is stated in hat-value units rather than as the
    # multiplier.
    n_high_leverage = x@params$threshold * x@p / x@n
  )
}

method(diagnostic_label, hat_values_result) <- function(x) {
  "Hat values"
}

method(diagnostic_headline, hat_values_result) <- function(x) {
  high_leverage <- x@results$high_leverage
  n_candidates <- length(high_leverage)
  # Stating the comparison spares the reader from making it out of three
  # separate lines.
  comparison <- if (x@exceeds_null) "exceeds" else "does not exceed"
  c(
    cli::format_inline(
      "phi-hat {round(x@phi_hat, 3)} {comparison} the {x@params$conf_level} {x@params$null_method}-null quantile of {round(x@null_quantile, 3)}"
    ),
    cli::format_inline(
      "{sum(high_leverage)} of {n_candidates} candidate point{?s} above the {x@params$threshold}p/n cutoff ({x@params$null_reps} null replicate{?s})"
    )
  )
}

method(print, hat_values_result) <- function(x, ...) {
  n_high_leverage <- sum(x@results$high_leverage)
  n_candidates <- nrow(x@results)
  cat_cli({
    cli::cli_h1("{diagnostic_label(x)}")
    cli::cli_text("Exposure: {.val {x@exposure}} ({x@exposure_type})")
    cli::cli_text("Observations: {x@n}")
    cli::cli_text(
      "Null: {x@params$null_method} ({x@params$null_reps} replicates), cutoff {x@params$threshold}p/n"
    )
    cli::cli_text("phi-hat: {round(x@phi_hat, 3)}")
    cli::cli_text(
      "Null {x@params$conf_level} quantile: {round(x@null_quantile, 3)}"
    )
    cli::cli_text("Exceeds null: {x@exceeds_null}")
    cli::cli_text(
      "High-leverage candidates: {n_high_leverage} of {n_candidates}"
    )
  })
  invisible(x)
}
