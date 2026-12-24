# plot() calls autoplot() and prints, so both entry points draw the same views.

#' Plot a density-ratio diagnostic
#'
#' Draws one of two views of a [check_density_ratios()] result.
#' `type = "distribution"` draws a histogram for a point treatment or a boxplot
#' at each time point for longitudinal data. For results with cumulative
#' summaries, `type = "cumulative"` plots quantiles of the cumulative density
#' ratios over time. This view is available for matrix inputs and fitted
#' longitudinal models that provide per-time ratios. [pull_plot_data()] returns
#' the tibble either of these views draws.
#'
#' @section Arguments:
#' * `object`: A `density_ratios_result` from [check_density_ratios()].
#' * `type`: One of `"distribution"` or `"cumulative"`.
#' * `...`: Not used.
#'
#' @return A [ggplot2::ggplot] object.
#'
#' @examples
#' m <- matrix(c(1, 1, 2, 1, 3, 1, 4, 1), nrow = 2)
#' result <- check_density_ratios(m)
#'
#' autoplot(result, type = "distribution")
#' autoplot(result, type = "cumulative")
#'
#' @name autoplot.density_ratios_result
#' @aliases plot.density_ratios_result
NULL

method(autoplot, density_ratios_result) <- function(
  object,
  type = c("distribution", "cumulative"),
  ...
) {
  type <- resolve_arg_match(rlang::arg_match(type))
  if (type == "cumulative") {
    autoplot_density_ratios_cumulative(object, call = rlang::current_call())
  } else if (length(object@ratios) == 1) {
    autoplot_density_ratios_histogram(object)
  } else {
    autoplot_density_ratios_boxplot(object)
  }
}

#' The point-treatment histogram view
#'
#' @param object A `density_ratios_result`.
#'
#' @return A [ggplot2::ggplot] object.
#' @keywords internal
#' @noRd
autoplot_density_ratios_histogram <- function(object) {
  plot_data <- pull_plot_data(object, type = "distribution")
  ggplot2::ggplot(plot_data, ggplot2::aes(x = .data$ratio)) +
    ggplot2::geom_histogram(bins = 30) +
    ggplot2::labs(
      x = "Density ratio",
      y = "Observations",
      title = "Distribution of density ratios"
    )
}

#' The time-varying boxplot view
#'
#' @param object A `density_ratios_result`.
#'
#' @return A [ggplot2::ggplot] object.
#' @keywords internal
#' @noRd
autoplot_density_ratios_boxplot <- function(object) {
  plot_data <- pull_plot_data(object, type = "distribution")
  ggplot2::ggplot(
    plot_data,
    ggplot2::aes(x = factor(.data$time), y = .data$ratio)
  ) +
    ggplot2::geom_boxplot() +
    ggplot2::labs(
      x = "Time point",
      y = "Density ratio",
      title = "Density ratios across time points"
    )
}

#' The cumulative-product quantile view
#'
#' @param object A `density_ratios_result`.
#'
#' @return A [ggplot2::ggplot] object.
#' @keywords internal
#' @noRd
autoplot_density_ratios_cumulative <- function(
  object,
  call = rlang::caller_env()
) {
  density_ratios_require_cumulative(object, call = call)
  plot_data <- pull_plot_data(object, type = "cumulative")
  ggplot2::ggplot(
    plot_data,
    ggplot2::aes(x = .data$time, y = .data$value, color = .data$series)
  ) +
    ggplot2::geom_line() +
    ggplot2::geom_point() +
    ggplot2::labs(
      x = "Time point",
      y = "Cumulative density ratio",
      color = "Summary",
      title = "Cumulative-product quantiles across time points"
    )
}

#' Readable, ordered series labels for the cumulative statistics
#'
#' Maps each cumulative statistic name to a human-readable label, ordered by the
#' underlying quantile probability with the maximum last, so the plot legend
#' reads as text rather than raw statistic keys.
#'
#' @param statistic A character vector of `cumulative_quantile_*` and
#'   `cumulative_max` names.
#'
#' @return An ordered factor of readable labels.
#' @keywords internal
#' @noRd
cumulative_series <- function(statistic) {
  is_max <- statistic == "cumulative_max"
  pct <- rep(100, length(statistic))
  pct[!is_max] <- as.numeric(
    sub("^cumulative_quantile_", "", statistic[!is_max])
  )
  label <- ifelse(
    is_max,
    "Maximum",
    paste0(vapply(pct, percentile_label, character(1)), " percentile")
  )
  factor(label, levels = unique(label[order(pct)]))
}

method(plot, density_ratios_result) <- function(x, y, ...) {
  print(autoplot(x, ...))
  invisible(x)
}
