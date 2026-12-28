# plot() calls autoplot() and prints, so both entry points draw the same views.

#' Plot an ETA.Bias diagnostic
#'
#' Draws one of two views of a [check_eta_bias()] result. `type = "bootstrap"`
#' shows the distribution of bootstrap estimates as a histogram, one facet per
#' estimand term and truncation level, each facet marking with a dashed line the
#' `truth` its term is aimed at. `type = "sweep"` plots ETA.Bias across the
#' truncation levels, one line per estimand term, with a band of two Monte Carlo
#' standard errors either side of each estimate. The band describes the
#' simulation error of the bias estimate, not the spread of the estimator;
#' `boot_sd` in [generics::tidy()] reports that spread. [pull_plot_data()]
#' returns the tibble either of these views draws.
#'
#' A result with one estimand term and one truncation level has a single facet.
#' For a discrete exposure, truncation bounds a fitted probability, so the sweep
#' is drawn against the truncation lower bound. For a continuous exposure,
#' truncation caps a stabilized weight and there is no probability bound, so
#' the sweep is drawn against the `truncation_grid` entries themselves: an
#' entry `g` caps the
#' weights at their `1 - g` quantile, and an entry of zero applies no cap.
#'
#' @section Arguments:
#' * `object`: An `eta_bias_result` from [check_eta_bias()].
#' * `type`: One of `"bootstrap"` or `"sweep"`. The sweep view needs a result
#'   with more than one truncation level.
#' * `...`: Not used.
#'
#' @return A [ggplot2::ggplot] object.
#'
#' @examples
#' set.seed(1)
#' n <- 300
#' x1 <- rnorm(n)
#' x2 <- rnorm(n)
#' a <- rbinom(n, 1, plogis(2 * (x1 + x2)))
#' y <- a + x1 + x2 + rnorm(n)
#' df <- data.frame(a = a, y = y, x1 = x1, x2 = x2)
#' # n_boot is small here to keep the example fast.
#' result <- check_eta_bias(df, a, y, c(x1, x2), n_boot = 25)
#' autoplot(result, type = "bootstrap")
#'
#' swept <- check_eta_bias(
#'   df,
#'   a,
#'   y,
#'   c(x1, x2),
#'   truncation_grid = c(0, 0.05, 0.1),
#'   n_boot = 25
#' )
#' autoplot(swept, type = "sweep")
#'
#' # A continuous exposure caps its weights at a quantile, so the sweep is drawn
#' # against the upper-tail probability above each cap rather than a probability
#' # bound.
#' df$a <- x1 + x2 + rnorm(n)
#' df$y <- df$a + x1 + x2 + rnorm(n)
#' continuous <- check_eta_bias(
#'   df,
#'   a,
#'   y,
#'   c(x1, x2),
#'   truncation_grid = c(0, 0.05, 0.1),
#'   n_boot = 25
#' )
#' autoplot(continuous, type = "sweep")
#'
#' @name autoplot.eta_bias_result
#' @aliases plot.eta_bias_result
NULL

method(autoplot, eta_bias_result) <- function(
  object,
  type = c("bootstrap", "sweep"),
  ...
) {
  type <- resolve_arg_match(rlang::arg_match(type))
  if (type == "bootstrap") {
    autoplot_eta_bias_bootstrap(object)
  } else {
    autoplot_eta_bias_sweep(object, call = rlang::current_call())
  }
}

#' Describe the truncation levels a result was read over
#'
#' The `values` are what a sweep is drawn against, the `labels` are what a facet
#' strip reads, and `axis` names the quantity on the sweep's x axis. A discrete
#' run reads all three off the truncation lower bound it applied. A continuous
#' run caps a stabilized weight rather than bounding a probability, so it reads
#' them off the grid entries its caps came from, each the upper-tail
#' probability above its cap.
#'
#' @param object An `eta_bias_result`.
#'
#' @return A list of `values`, `labels`, and `axis`.
#' @keywords internal
#' @noRd
eta_bias_levels <- function(object) {
  results <- object@results
  n_levels <- eta_bias_n_levels(results, length(object@truth))
  if (object@exposure_type == "continuous") {
    # The caps themselves are weight values read off the observed fit, and the
    # cap of an untruncated level is infinite, so the grid entries the caller
    # swept are what the sweep can be drawn against. An entry is the share of
    # the observed weights above its cap rather than the quantile the cap sits
    # at, and an entry of zero applies no cap at all.
    values <- object@params$truncation_grid %||% 0
    return(list(
      values = values,
      labels = ifelse(values == 0, "no cap", paste0("upper tail = ", values)),
      axis = "Upper-tail probability above the weight cap"
    ))
  }
  values <- results$truncation_lower[seq_len(n_levels)]
  list(
    values = values,
    labels = paste0("lower = ", values),
    axis = "Truncation lower bound"
  )
}

#' Index the truncation level each row of a results tibble was read at
#'
#' The rows run level fastest and term slowest, so each term's block of rows
#' walks the sweep once. The position is what identifies a level, because a
#' continuous run reports a missing bound at every one of them.
#'
#' @param n_levels,n_terms The truncation level and estimand term counts.
#'
#' @return An integer vector, one entry per row of the results tibble.
#' @keywords internal
#' @noRd
eta_bias_level_index <- function(n_levels, n_terms) {
  rep(seq_len(n_levels), times = n_terms)
}

#' The bootstrap-distribution view of an ETA.Bias diagnostic
#'
#' @param object An `eta_bias_result`.
#'
#' @return A [ggplot2::ggplot] object.
#' @keywords internal
#' @noRd
autoplot_eta_bias_bootstrap <- function(object) {
  boot_data <- pull_plot_data(object, type = "bootstrap")
  n_terms <- length(object@truth)

  # The truth rides with every draw, but a line per draw is a line drawn
  # thousands of times over, so the lines are drawn from one row per term. The
  # truth is a property of the term alone, so a term's facets carry the one line
  # the estimator in them was aimed at.
  truth_data <- tibble::tibble(
    term = factor(names(object@truth), levels = levels(boot_data$term)),
    truth = unname(object@truth)
  )

  ggplot2::ggplot(boot_data, ggplot2::aes(x = .data$estimate)) +
    ggplot2::geom_histogram(bins = 30) +
    ggplot2::geom_vline(
      ggplot2::aes(xintercept = .data$truth),
      data = truth_data,
      linetype = "dashed",
      inherit.aes = FALSE
    ) +
    eta_bias_bootstrap_facets(n_terms, nlevels(boot_data$label)) +
    ggplot2::labs(
      x = "Bootstrap estimate",
      y = "Bootstrap draws",
      title = paste0(
        "Bootstrap estimates for the ",
        object@estimator,
        " estimator"
      ),
      subtitle = "Dashed line: target truth"
    )
}

#' Cross the estimand terms with the truncation levels
#'
#' One term read at one level has no dimension to cross, so it keeps the single
#' facet naming the level it was read at. Anything wider crosses the two, which
#' keeps a level's terms in separate panels: pooling them would put the bootstrap
#' distributions of two different estimands in one histogram.
#'
#' The levels are faceted on the `label` the frame carries, in the order the
#' sweep ran, so the strips read a column a reader can see rather than a lookup
#' behind the figure.
#'
#' @param n_terms The number of estimand terms.
#' @param n_levels The number of truncation levels.
#'
#' @return A [ggplot2::ggplot] facet specification.
#' @keywords internal
#' @noRd
eta_bias_bootstrap_facets <- function(n_terms, n_levels) {
  if (n_terms == 1 && n_levels == 1) {
    return(ggplot2::facet_wrap(ggplot2::vars(.data$label)))
  }
  ggplot2::facet_grid(
    rows = ggplot2::vars(.data$term),
    cols = ggplot2::vars(.data$label)
  )
}

#' The truncation-sweep view of an ETA.Bias diagnostic
#'
#' @param object An `eta_bias_result`.
#' @param call The calling environment, used to build the error's call.
#'
#' @return A [ggplot2::ggplot] object.
#' @keywords internal
#' @noRd
autoplot_eta_bias_sweep <- function(object, call = rlang::caller_env()) {
  eta_bias_require_sweep(object, call = call)
  n_terms <- length(object@truth)
  sweep_levels <- eta_bias_levels(object)
  sweep_data <- pull_plot_data(object, type = "sweep")
  # One term needs no key to tell terms apart, so it keeps the neutral gray band
  # and the plain line. The color and fill labels belong to those mappings;
  # naming an aesthetic the plot never maps draws an unknown-label message.
  several_terms <- n_terms > 1
  by_term <- if (several_terms) ggplot2::aes(colour = .data$term) else NULL
  band <- if (several_terms) {
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = .data$lower, ymax = .data$upper, fill = .data$term),
      alpha = 0.5
    )
  } else {
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
      fill = "grey80",
      alpha = 0.5
    )
  }
  term_label <- if (several_terms) "Term"

  ggplot2::ggplot(
    sweep_data,
    ggplot2::aes(x = .data$truncation, y = .data$bias)
  ) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
    band +
    ggplot2::geom_line(by_term) +
    ggplot2::geom_point(by_term) +
    ggplot2::labs(
      x = sweep_levels$axis,
      y = "ETA.Bias",
      colour = term_label,
      fill = term_label,
      title = "ETA.Bias across the truncation sweep",
      subtitle = "Band: plus or minus two Monte Carlo standard errors"
    )
}

method(plot, eta_bias_result) <- function(x, y, ...) {
  print(autoplot(x, ...))
  invisible(x)
}
