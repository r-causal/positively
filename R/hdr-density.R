# The pluggable conditional-density contract for the HDR diagnostic. A density
# estimator is an internal S7 object of class `hdr_density` carrying three
# function properties that check_hdr() calls in turn. S7 methods here are
# wired up at load time by S7::methods_register().

#' The conditional-density estimator class for HDR non-overlap
#'
#' `hdr_density` is the internal S7 class that supplies a pluggable conditional
#' density to [check_hdr()] and [check_hdr_seq()]. It is constructed through
#' [new_hdr_density()] or the default [hdr_density_normal()]; users do not build
#' it with `hdr_density()` directly.
#'
#' @usage NULL
#' @keywords internal
#' @noRd
hdr_density <- new_class(
  "hdr_density",
  properties = list(
    fit = class_function,
    density = class_function,
    hdr_threshold = NULL | class_function,
    label = class_character
  )
)

#' Construct a conditional-density estimator for the HDR diagnostic
#'
#' `new_hdr_density()` creates a conditional-density estimator for
#' [check_hdr()] and [check_hdr_seq()], which compute the highest-density
#' region (HDR) non-overlap ratio of Bao and Schomaker (2025). Supply functions
#' to fit the model and evaluate its conditional density. You may also supply a
#' function that calculates the HDR cutoff directly. Otherwise, the diagnostic
#' estimates the cutoff numerically.
#'
#' @details
#' For a covariate profile \eqn{l}, the HDR contains exposure values whose
#' conditional density \eqn{f(a \mid l)} is at least the cutoff
#' \eqn{f_\alpha(l)}, namely
#' \eqn{A_\alpha(l) = \{ a : f(a \mid l) \ge f_\alpha(l) \}}, where the
#' cutoff is chosen so that the region contains probability `mass`. An
#' estimator therefore has up to three pieces, which map to the three
#' arguments:
#'
#' - `fit(formula, data)` fits the conditional-density model and returns any
#'   fitted state as a list. `check_hdr()` builds `formula` as
#'   `exposure ~ covariates`, with every name backquoted so that a column name
#'   that is not syntactic R, such as `body mass`, is read as the column it
#'   names, and passes the analysis `data`.
#' - `density(state, a, newdata)` evaluates the fitted conditional density
#'   \eqn{\hat{f}(a \mid l)} at `a` for the covariate rows in `newdata`, using
#'   the state from `fit()`. Return one density per row, in the same order. A
#'   scalar `a` applies to every row. A vector of target values supplies the
#'   corresponding target for each row. The numerical cutoff calculation can
#'   call this function on subsets of the analysis data.
#' - `hdr_threshold(state, newdata, mass)` returns the density cutoff
#'   \eqn{f_\alpha(l_j)} whose HDR captures `mass`, one value per row of
#'   `newdata`. When it is `NULL`, [check_hdr()] instead evaluates `density`
#'   on a grid of exposure values and solves for each row's cutoff on that
#'   grid, so only `fit` and `density` are required.
#'
#' Membership of a target `a` in the HDR at row \eqn{j} is the test
#' \eqn{\hat{f}(a \mid l_j) \ge f_\alpha(l_j)}, and the non-overlap ratio
#' \eqn{\hat{\tau}(a)} is the fraction of rows whose HDR excludes `a`.
#'
#' `fit()` and `density()` receive the analysis data as a data frame holding the
#' exposure and the covariate columns as they were selected, so a factor or
#' character covariate arrives as a factor or character column. The estimator
#' is responsible for encoding those columns. [hdr_density_normal()] leaves it
#' to
#' [stats::lm()], which expands them into contrast terms from the formula; an
#' estimator that needs a numeric design matrix should build one with
#' [stats::model.matrix()].
#'
#' @param fit A function of `(formula, data)` returning fitted state as a list.
#' @param density A function of `(state, a, newdata)` returning the conditional
#'   density \eqn{\hat{f}(a \mid l)} for target `a` over the rows of `newdata`.
#' @param hdr_threshold An optional function of `(state, newdata, mass)`
#'   returning the per-row density cutoff. `NULL` (the default) requests the
#'   numeric approximation. When it is `NULL`, [check_hdr()] and
#'   [check_hdr_seq()] approximate the conditional density on an adaptive
#'   grid. The grid starts with 1,024 exposure values spanning the observed
#'   exposure range padded by its own width on each side, and `density` is
#'   called once per grid value with a single `a` and a block of at most 512
#'   rows of `newdata`. `density` is then evaluated at the midpoint of each
#'   grid interval, and the grid is refined until each interval's
#'   estimated contribution to the approximation error is below \eqn{10^{-5}}
#'   of every row's probability mass, or until the cap is reached. The
#'   tolerance applies to each interval separately and does not bound the
#'   coverage of the region; the coverage error is estimated, and a warning
#'   raised, only when the cap stops refinement. Each block of rows is refined
#'   on a grid of its own, capped at 16,384 points, and with more than one
#'   block the rows are grouped by where their density lies, so memory stays
#'   bounded while the number of calls grows with the number of blocks. The
#'   cutoff is calculated exactly for the piecewise-linear
#'   approximation to the density, not for the supplied density itself. Narrow
#'   peaks can be missed, particularly when they fall between the initial
#'   evaluation points: a peak narrower than about a twentieth of the initial
#'   grid step can appear nearly zero at every evaluated point. When the cap
#'   stops a block's refinement and a cutoff's estimated coverage error exceeds
#'   0.001, a warning of class `positively_hdr_resolution_warning` reports how
#'   many observations are affected. Supply an analytic `hdr_threshold` when
#'   possible.
#' @param label A single string naming the estimator, stored on the object and
#'   reported by the [check_hdr()] result. Defaults to `"custom"`.
#'
#' @return An `hdr_density` estimator object.
#'
#' @references
#' Bao H, Schomaker M (2025). Feasible Dose-Response Curves for Continuous
#' Treatments Under Positivity Violations. arXiv:2502.14566.
#' \doi{10.48550/arXiv.2502.14566}
#'
#' @examples
#' # A normal-equivalent estimator built through the public contract.
#' estimator <- new_hdr_density(
#'   fit = function(formula, data) {
#'     model <- lm(formula, data = data)
#'     list(model = model, sigma = sigma(model))
#'   },
#'   density = function(state, a, newdata) {
#'     mu <- predict(state$model, newdata = newdata)
#'     dnorm(a, mean = mu, sd = state$sigma)
#'   }
#' )
#' estimator
#'
#' @export
new_hdr_density <- function(
  fit,
  density,
  hdr_threshold = NULL,
  label = "custom"
) {
  if (!is.function(fit)) {
    abort(
      "{.arg fit} must be a function.",
      error_class = "positively_type_error"
    )
  }
  if (!is.function(density)) {
    abort(
      "{.arg density} must be a function.",
      error_class = "positively_type_error"
    )
  }
  if (!is.null(hdr_threshold) && !is.function(hdr_threshold)) {
    abort(
      "{.arg hdr_threshold} must be a function or {.code NULL}.",
      error_class = "positively_type_error"
    )
  }
  if (!is.character(label) || length(label) != 1 || is.na(label)) {
    abort(
      "{.arg label} must be a single string.",
      error_class = "positively_type_error"
    )
  }
  hdr_density(
    fit = fit,
    density = density,
    hdr_threshold = hdr_threshold,
    label = label
  )
}

#' The default normal conditional-density estimator for HDR non-overlap
#'
#' `hdr_density_normal()` constructs the default conditional-density estimator
#' for highest-density region (HDR) non-overlap in [check_hdr()] and
#' [check_hdr_seq()]. It fits a normal linear model of the exposure on the
#' covariates with a common residual standard deviation and supplies a
#' closed-form HDR threshold.
#'
#' @details
#' The estimator fits `lm(exposure ~ covariates)`, recovering fitted means
#' \eqn{\hat{\mu}(l)} and a homoskedastic residual standard deviation
#' \eqn{\hat{\sigma}}. The conditional density is
#' \eqn{\hat{f}(a \mid l) = \mathrm{dnorm}(a; \hat{\mu}(l), \hat{\sigma})}. Its
#' HDR at mass `mass` is a symmetric interval around \eqn{\hat{\mu}(l)}, so the
#' density cutoff is the closed form
#' \deqn{f_\alpha = \mathrm{dnorm}(z) / \hat{\sigma}, \qquad
#' z = \Phi^{-1}\!\left(\frac{1 + \mathrm{mass}}{2}\right).}
#' Membership of a target `a` in the HDR reduces to the interval test
#' \eqn{|a - \hat{\mu}(l)| \le z\,\hat{\sigma}}, and the non-overlap ratio at
#' `a` is the fraction of fitted means more than \eqn{z\,\hat{\sigma}} from `a`.
#'
#' Because the working model is a single Gaussian, this estimator can represent
#' changes in the conditional mean, but its HDR is a single interval, so it can
#' obscure gaps between modes of a multimodal conditional distribution.
#' Consider [new_hdr_density()] when such gaps are plausible.
#'
#' @return An `hdr_density` estimator object.
#'
#' @references
#' Bao H, Schomaker M (2025). Feasible Dose-Response Curves for Continuous
#' Treatments Under Positivity Violations. arXiv:2502.14566.
#' \doi{10.48550/arXiv.2502.14566}
#'
#' @examples
#' estimator <- hdr_density_normal()
#' estimator
#'
#' @export
hdr_density_normal <- function() {
  fit <- function(formula, data) {
    model <- stats::lm(formula, data = data)
    # stats::sigma() returns the same number as summary(model)$sigma without
    # assembling the coefficient table, and so without the "essentially perfect
    # fit" warning summary.lm() raises when the exposure is close to a
    # deterministic function of the covariates. That warning belongs to
    # inference this estimator never reads, and it is unclassed, so letting it
    # through would put a bare base R warning in front of the user.
    list(model = model, sigma = stats::sigma(model))
  }
  density <- function(state, a, newdata) {
    mu <- stats::predict(state$model, newdata = newdata)
    stats::dnorm(a, mean = mu, sd = state$sigma)
  }
  hdr_threshold <- function(state, newdata, mass) {
    z <- stats::qnorm((1 + mass) / 2)
    rep(stats::dnorm(z) / state$sigma, nrow(newdata))
  }
  new_hdr_density(
    fit = fit,
    density = density,
    hdr_threshold = hdr_threshold,
    label = "normal"
  )
}

# ---- Threshold resolution -------------------------------------------------

#' Resolve the per-row HDR density cutoff for an estimator
#'
#' Returns the density cutoff \eqn{f_\alpha(l_j)} for every row of `newdata`.
#' When the estimator supplies a closed-form `hdr_threshold`, that is used
#' directly; otherwise the cutoff is computed numerically on a fine grid of
#' exposure values (the `hdr_threshold = NULL` fallback of the pluggable
#' contract).
#'
#' @param estimator An `hdr_density` estimator.
#' @param state The fitted state from `estimator@fit()`.
#' @param newdata The covariate rows to evaluate at.
#' @param mass The HDR probability mass.
#' @param exposure The observed exposure vector, used to place the numeric grid.
#' @param call The calling environment, used to build the error's call.
#'
#' @return A numeric vector of cutoffs, one per row of `newdata`.
#' @keywords internal
#' @noRd
hdr_thresholds <- function(
  estimator,
  state,
  newdata,
  mass,
  exposure,
  call = rlang::caller_env()
) {
  if (!is.null(estimator@hdr_threshold)) {
    estimator@hdr_threshold(state, newdata, mass)
  } else {
    numeric_hdr_thresholds(
      estimator,
      state,
      newdata,
      mass,
      exposure,
      call = call
    )
  }
}

#' Numeric-grid HDR density cutoffs
#'
#' Evaluates the estimator's conditional density on a grid of exposure values,
#' then for each row finds the density cutoff whose region captures
#' probability mass `mass`. The first grid has 1,024 points spanning the
#' observed exposure range padded by its own width on each side, so that the
#' conditional density's tails are captured for rows whose mean sits near the
#' edge of the range. `refine_hdr_grid()` then adds points wherever that grid
#' does not resolve the density, and the cutoff is solved on the refined grid by
#' `hdr_cutoff_from_grid()`.
#'
#' The rows are taken in blocks of at most `hdr_grid_block_rows`, and each block
#' is refined on a grid of its own, so the grid's memory stays bounded however
#' many rows there are while every block keeps the full point cap. With more
#' than one block, the rows are first ordered by the center of their density on
#' the first grid, so that the rows of a block need points in the same places.
#' When every row's first-grid densities fit within `hdr_grid_kept_values`,
#' they are kept from that pass and reused by the blocks, so the first grid is
#' evaluated once rather than twice; beyond that bound each block evaluates the
#' first grid again, so memory stays bounded.
#'
#' @inheritParams hdr_thresholds
#'
#' @return A numeric vector of cutoffs, one per row of `newdata`.
#' @keywords internal
#' @noRd
numeric_hdr_thresholds <- function(
  estimator,
  state,
  newdata,
  mass,
  exposure,
  call = rlang::caller_env()
) {
  span <- diff(range(exposure))
  if (span == 0) {
    span <- 1
  }
  grid <- seq(
    min(exposure) - span,
    max(exposure) + span,
    length.out = hdr_grid_points
  )
  n_rows <- nrow(newdata)
  order_rows <- seq_len(n_rows)
  first_densities <- NULL
  if (n_rows > hdr_grid_block_rows) {
    # The pass that orders the rows evaluates every row on the first grid. When
    # those densities fit within `hdr_grid_kept_values`, they are kept for the
    # blocks rather than evaluated a second time.
    # Compared as a row count, so the bound holds where the number of values
    # would pass the integer range.
    keep_first <- n_rows <= hdr_grid_kept_values / hdr_grid_points
    if (keep_first) {
      first_densities <- matrix(0, n_rows, hdr_grid_points)
    }
    centers <- numeric(n_rows)
    n_undefined <- 0L
    for (rows in hdr_grid_blocks(order_rows)) {
      densities <- hdr_grid_densities(
        estimator,
        state,
        newdata,
        rows,
        grid,
        call = call
      )
      totals <- rowSums(densities)
      n_undefined <- n_undefined + sum(!is.finite(totals) | totals <= 0)
      centers[rows] <- as.double(densities %*% grid) / totals
      if (keep_first) {
        first_densities[rows, ] <- densities
      }
    }
    abort_undefined_hdr_grid(n_undefined, totals = TRUE, call = call)
    # Rows whose centers tie are taken in their original order, so the blocks,
    # and with them the cutoffs, do not depend on how the sort breaks ties.
    order_rows <- order(centers, order_rows)
  }

  cutoffs <- numeric(n_rows)
  approximate <- logical(n_rows)
  n_points <- 0L
  for (rows in hdr_grid_blocks(order_rows)) {
    evaluate <- function(values, totals = FALSE) {
      densities <- hdr_grid_densities(
        estimator,
        state,
        newdata,
        rows,
        values,
        call = call
      )
      bad <- if (totals) {
        row_totals <- rowSums(densities)
        !is.finite(row_totals) | row_totals <= 0
      } else {
        rowSums(!is.finite(densities)) > 0
      }
      abort_undefined_hdr_grid(sum(bad), totals = totals, call = call)
      densities
    }
    grid_densities <- if (is.null(first_densities)) {
      evaluate(grid, totals = TRUE)
    } else {
      first_densities[rows, , drop = FALSE]
    }
    refined <- refine_hdr_grid(evaluate, grid, grid_densities)
    block_cutoffs <- vapply(
      seq_along(rows),
      function(row) {
        hdr_cutoff_from_grid(refined$densities[row, ], mass, refined$grid)
      },
      numeric(1)
    )
    cutoffs[rows] <- block_cutoffs
    error <- hdr_grid_coverage_error(refined, block_cutoffs, mass)
    approximate[rows] <- abs(error) > hdr_grid_warn_error
    if (any(abs(error) > hdr_grid_warn_error)) {
      n_points <- max(n_points, length(refined$grid))
    }
  }

  n_approximate <- sum(approximate)
  if (n_approximate > 0) {
    warn(
      c(
        "The numeric-grid HDR cutoff is approximate for {n_approximate} observation{?s}.",
        x = "A grid of {n_points} points, the most the cap allows, does not resolve the conditional density of {cli::qty(n_approximate)}{?that observation/those observations}, so the coverage of {?its/their} region may be off by more than 0.001.",
        i = "Supply a closed-form `hdr_threshold` to `new_hdr_density()` to compute the cutoff exactly."
      ),
      warning_class = "positively_hdr_resolution_warning",
      call = call
    )
  }
  cutoffs
}

# The first grid's length; the share of a row's mass a grid interval may misread
# before it is split; the estimated coverage error above which a cutoff is
# reported as approximate; the cap on a refined grid's length; the most rows
# refined together on one grid, which bounds a grid's density values at about
# 8.4 million; the most first-grid density values kept from the pass that
# orders the rows, the same bound; and the width, relative to the first grid's
# span, below which an interval is not split further.
hdr_grid_points <- 1024L
hdr_grid_interval_error <- 1e-5
hdr_grid_warn_error <- 1e-3
hdr_grid_max_points <- 16384L
hdr_grid_block_rows <- 512L
hdr_grid_kept_values <- 2^23
hdr_grid_min_width <- 1e-12

#' Split row indices into consecutive blocks of at most `hdr_grid_block_rows`
#'
#' @param rows Row indices, in the order the blocks should take them.
#'
#' @return A list of integer vectors.
#' @keywords internal
#' @noRd
hdr_grid_blocks <- function(rows) {
  split(rows, (seq_along(rows) - 1L) %/% hdr_grid_block_rows)
}

#' Refine an exposure grid wherever it does not resolve the conditional density
#'
#' The cutoff is solved for the density read as straight lines between grid
#' values, so what matters is how far each interval's density departs from that
#' line, and that is judged locally rather than from a summary of the whole
#' density: a density can spread widely while being made of bumps narrower than
#' the grid step. Each round evaluates the density at the midpoint of every
#' candidate interval. The approximation error on an interval, as a share of a
#' row's mass, is estimated as the interval's width times the gap between the
#' midpoint density and the line, over the row's total mass. Every midpoint
#' joins the grid, and an interval whose estimate exceeds
#' `hdr_grid_interval_error` for any row has both of its halves examined in the
#' next round. Flat stretches and well-resolved bumps therefore stop at once,
#' and a narrow bump that some midpoint detects is split until it is resolved.
#' A bump that no evaluated point reaches can still be missed.
#'
#' The grid is capped at `hdr_grid_max_points` points. When the cap is reached,
#' the intervals with the largest estimates are split first (before any
#' midpoint is seen, the estimate comes from second differences on the first
#' grid), and the intervals left whole are returned with their signed
#' estimates, so the caller can judge how far they move each cutoff's coverage.
#'
#' @param evaluate A function of a vector of exposure values returning the
#'   densities there, one row per row being refined and one column per value.
#' @param grid The first grid, in increasing order.
#' @param grid_densities The densities on `grid`.
#'
#' @return A list with the refined `grid`, its `densities`, and `stopped`, a
#'   list of the `lefts` and `rights` of the intervals the cap left whole and
#'   their `misread`, a matrix holding for every row the signed share of its
#'   mass each such interval's straight line is estimated to misread at its
#'   midpoint, positive where the line falls below the density.
#' @keywords internal
#' @noRd
refine_hdr_grid <- function(evaluate, grid, grid_densities) {
  n_rows <- nrow(grid_densities)
  shortest <- hdr_grid_min_width * diff(range(grid))
  n_grid <- length(grid)
  lefts <- grid[-n_grid]
  rights <- grid[-1L]
  # The estimated misread share of every row on each candidate interval. Before
  # any midpoint is seen, it is read from the second differences at the
  # interval's ends: the straight line misses the midpoint by about an eighth of
  # the second difference, with the opposite sign. The first round examines
  # every interval that fits, and this estimate only decides which go first
  # when not all of them do.
  curvature <- grid_densities[, -c(1L, 2L), drop = FALSE] -
    2 * grid_densities[, -c(1L, n_grid), drop = FALSE] +
    grid_densities[, -c(n_grid - 1L, n_grid), drop = FALSE]
  curvature <- cbind(0, curvature, 0)
  pending <- -(curvature[, -n_grid, drop = FALSE] +
    curvature[, -1L, drop = FALSE]) *
    rep(rights - lefts, each = n_rows) /
    (16 * hdr_grid_totals(grid_densities, grid))
  stopped <- list(
    lefts = numeric(0),
    rights = numeric(0),
    misread = matrix(0, n_rows, 0L)
  )

  repeat {
    middles <- (lefts + rights) / 2
    splittable <- rights - lefts > shortest & lefts < middles & middles < rights
    lefts <- lefts[splittable]
    rights <- rights[splittable]
    middles <- middles[splittable]
    pending <- pending[, splittable, drop = FALSE]
    if (length(lefts) == 0) {
      break
    }
    room <- hdr_grid_max_points - length(grid)
    if (length(lefts) > room) {
      # Intervals with equal estimates are kept in grid order, so which of
      # them the cap leaves whole does not depend on how the sort breaks ties.
      worst <- order(-apply(abs(pending), 2L, max), seq_along(lefts))
      kept <- seq_along(lefts) %in% worst[seq_len(max(room, 0))]
      stopped$lefts <- c(stopped$lefts, lefts[!kept])
      stopped$rights <- c(stopped$rights, rights[!kept])
      stopped$misread <- cbind(stopped$misread, pending[, !kept, drop = FALSE])
      lefts <- lefts[kept]
      rights <- rights[kept]
      middles <- middles[kept]
      pending <- pending[, kept, drop = FALSE]
      if (length(lefts) == 0) {
        break
      }
    }

    middle_densities <- evaluate(middles)
    straight <- (grid_densities[, match(lefts, grid), drop = FALSE] +
      grid_densities[, match(rights, grid), drop = FALSE]) /
      2
    totals <- hdr_grid_totals(grid_densities, grid)
    misread <- (middle_densities - straight) *
      rep(rights - lefts, each = n_rows) /
      totals

    grid <- c(grid, middles)
    grid_densities <- cbind(grid_densities, middle_densities)
    ordering <- order(grid)
    grid <- grid[ordering]
    grid_densities <- grid_densities[, ordering, drop = FALSE]

    # Halving an interval cuts the misreading of each half to about a quarter,
    # which is what the halves carry forward until they are examined.
    split <- apply(abs(misread), 2L, max) > hdr_grid_interval_error
    carried <- misread[, split, drop = FALSE] / 4
    lefts <- c(lefts[split], middles[split])
    rights <- c(middles[split], rights[split])
    pending <- cbind(carried, carried)
  }

  list(grid = grid, densities = grid_densities, stopped = stopped)
}

#' Estimate coverage error from intervals left unrefined at the grid limit
#'
#' The region at a cutoff is computed on the straight-line density, so its true
#' coverage is its straight-line mass plus the integration error inside it, over
#' the total plus the integration error everywhere. Only the intervals left
#' unrefined at the grid limit are counted, since every other interval has an
#' estimated error below `hdr_grid_interval_error`. Estimate the integration
#' error in each unrefined interval from the difference between Simpson's rule
#' and the trapezoidal rule, two thirds of its width times its midpoint gap.
#' Approximate the fraction of the interval inside the HDR by the fraction of
#' its endpoints at or above the cutoff. Combine the signed errors to estimate
#' their effect on coverage, so that errors of opposite signs, such as the
#' concave top and convex flanks of a smooth density, offset one another as
#' they do in the coverage itself.
#'
#' @param refined The result of `refine_hdr_grid()`.
#' @param cutoffs The cutoffs solved on the refined grid, one per row.
#' @param mass The HDR probability mass.
#'
#' @return A numeric vector of estimated coverage errors, one per row.
#' @keywords internal
#' @noRd
hdr_grid_coverage_error <- function(refined, cutoffs, mass) {
  stopped <- refined$stopped
  if (length(stopped$lefts) == 0) {
    return(numeric(length(cutoffs)))
  }
  left_densities <- refined$densities[,
    match(stopped$lefts, refined$grid),
    drop = FALSE
  ]
  right_densities <- refined$densities[,
    match(stopped$rights, refined$grid),
    drop = FALSE
  ]
  inside <- ((left_densities >= cutoffs) + (right_densities >= cutoffs)) / 2
  misread <- 2 / 3 * stopped$misread
  misread_inside <- rowSums(inside * misread)
  misread_total <- rowSums(misread)
  (misread_inside - mass * misread_total) / (1 + misread_total)
}

#' Evaluate an estimator's conditional density on an exposure grid
#'
#' The density is called once per grid value with the requested rows of
#' `newdata`. A density that returns one value for every row of `newdata`
#' whatever it is given, as one reading its rows from its fitted state does, is
#' read at the requested rows.
#'
#' @inheritParams hdr_thresholds
#' @param rows The rows of `newdata` to evaluate at.
#' @param grid The exposure values to evaluate at.
#'
#' @return A matrix with one row per element of `rows` and one column per grid
#'   value.
#' @keywords internal
#' @noRd
hdr_grid_densities <- function(
  estimator,
  state,
  newdata,
  rows,
  grid,
  call = rlang::caller_env()
) {
  n_all <- nrow(newdata)
  n_rows <- length(rows)
  every_row <- identical(rows, seq_len(n_all))
  data <- if (every_row) newdata else newdata[rows, , drop = FALSE]
  # grid_densities[j, k] = f_hat(grid[k] | l_j); vapply fills one column per
  # grid value, so each matrix row is a single covariate profile.
  grid_densities <- vapply(
    grid,
    function(a) {
      values <- estimator@density(state, a, data)
      if (!every_row && length(values) == n_all) {
        values <- values[rows]
      }
      if (length(values) != n_rows) {
        abort_hdr_density_length(length(values), n_rows, call)
      }
      values
    },
    numeric(n_rows)
  )
  matrix(grid_densities, nrow = n_rows)
}

#' Abort when a density returns the wrong number of values for a block of rows
#'
#' @param n_values The number of values the density returned.
#' @param n_rows The number of rows it was asked for.
#' @param call The calling environment, used to build the error's call.
#'
#' @return Does not return.
#' @keywords internal
#' @noRd
abort_hdr_density_length <- function(n_values, n_rows, call) {
  abort(
    c(
      "The estimator's conditional density must return one value per row of {.arg newdata}.",
      x = "It returned {n_values} value{?s} for {n_rows} row{?s}.",
      i = "The numeric-grid cutoff calls the density on blocks of at most {hdr_grid_block_rows} rows of {.arg newdata}, so it must return one value for each row of the block it receives."
    ),
    error_class = "positively_size_error",
    call = call
  )
}

#' Abort when the numeric-grid cutoff is undefined for some rows
#'
#' @param n_bad The number of rows whose cutoff is undefined.
#' @param totals Whether the rows were tested on a first grid, where a density
#'   that is zero or non-finite at every value leaves the cutoff undefined,
#'   rather than on added values, where any non-finite value does.
#' @param call The calling environment, used to build the error's call.
#'
#' @return `NULL`, invisibly, when `n_bad` is zero.
#' @keywords internal
#' @noRd
abort_undefined_hdr_grid <- function(n_bad, totals, call) {
  if (n_bad == 0) {
    return(invisible(NULL))
  }
  abort(
    c(
      "The numeric-grid HDR cutoff is undefined for {n_bad} observation{?s}.",
      x = if (totals) {
        "The estimator's conditional density is zero or non-finite at every grid value for {cli::qty(n_bad)}{?that observation/those observations}."
      } else {
        "The estimator's conditional density is non-finite at some grid values for {cli::qty(n_bad)}{?that observation/those observations}."
      },
      i = "Supply a closed-form `hdr_threshold` to `new_hdr_density()`, or use a density whose mass falls inside the padded exposure range."
    ),
    error_class = "positively_range_error",
    call = call
  )
}

#' The total mass of each row's density on a grid, by the trapezoid rule
#'
#' @param grid_densities A matrix of densities, one row per covariate profile.
#' @param grid The grid values, one per column, in increasing order.
#'
#' @return A numeric vector of totals, one per row.
#' @keywords internal
#' @noRd
hdr_grid_totals <- function(grid_densities, grid) {
  n_grid <- length(grid)
  edges <- grid_densities[, -n_grid, drop = FALSE] +
    grid_densities[, -1L, drop = FALSE]
  as.double(edges %*% diff(grid)) / 2
}

#' The highest-density cutoff capturing a target mass on a density grid
#'
#' Reads the density between neighboring grid values as the straight line
#' joining them, and returns the cutoff \eqn{c} at which the region
#' \eqn{\{a : \hat{f}(a) \ge c\}} of that piecewise-linear density holds
#' fraction `mass` of its total. Between two consecutive distinct grid
#' densities, the grid intervals wholly inside the region and those it crosses
#' are fixed, and the mass of a crossed interval of width \eqn{w} with end
#' values `high` and `low` is \eqn{w (high^2 - c^2) / (2 (high - low))}, so the
#' captured mass is a decreasing quadratic in \eqn{c} and the cutoff is solved
#' exactly once the bracketing pair is found.
#'
#' @param densities A numeric vector of density evaluations on a grid.
#' @param mass The target probability mass.
#' @param grid The grid values, in increasing order. `NULL` (the default) reads
#'   the densities as equally spaced.
#'
#' @return A single density cutoff.
#' @keywords internal
#' @noRd
hdr_cutoff_from_grid <- function(densities, mass, grid = NULL) {
  n_grid <- length(densities)
  widths <- if (is.null(grid)) rep(1, n_grid - 1L) else diff(grid)
  left <- densities[-n_grid]
  right <- densities[-1L]
  high <- pmax(left, right)
  low <- pmin(left, right)
  rise <- high - low
  trapezoid <- widths * (left + right) / 2
  target <- mass * sum(trapezoid)
  levels <- sort(unique(densities), decreasing = TRUE)
  n_levels <- length(levels)

  # The captured mass at a cutoff equal to levels[j]. It grows with j, since a
  # larger j is a lower cutoff.
  captured <- function(j) {
    cutoff <- levels[[j]]
    full <- low >= cutoff
    partial <- !full & high > cutoff
    sum(trapezoid[full]) +
      sum(widths[partial] * (high[partial]^2 - cutoff^2) / (2 * rise[partial]))
  }
  short <- function(j) captured(j) < target

  if (n_levels == 1L || !short(1L)) {
    return(levels[[1L]])
  }

  # The cutoff that counts whole grid values is close to the answer, so the
  # bracket is searched outward from it, doubling the stride, and then halved.
  ordered <- order(densities, decreasing = TRUE)
  reach <- (c(widths, 0) + c(0, widths)) / 2
  share <- cumsum((densities * reach)[ordered]) / sum(densities * reach)
  first <- which(share >= mass)[1L]
  if (is.na(first)) {
    first <- n_grid
  }
  guess <- match(densities[[ordered[[first]]]], levels)
  guess <- min(max(guess, 1L), n_levels - 1L)
  stride <- 1L
  if (short(guess)) {
    below <- guess
    above <- min(guess + stride, n_levels)
    while (above < n_levels && short(above)) {
      below <- above
      stride <- stride * 2L
      above <- min(below + stride, n_levels)
    }
  } else {
    above <- guess
    below <- max(guess - stride, 1L)
    while (below > 1L && !short(below)) {
      above <- below
      stride <- stride * 2L
      below <- max(above - stride, 1L)
    }
  }
  while (above - below > 1L) {
    middle <- (below + above) %/% 2L
    if (short(middle)) {
      below <- middle
    } else {
      above <- middle
    }
  }

  # The cutoff lies in [levels[above], levels[below]): every interval whose low
  # end reaches levels[below] is wholly inside, and every interval spanning the
  # bracket is crossed.
  upper_level <- levels[[below]]
  lower_level <- levels[[above]]
  full <- low >= upper_level
  partial <- low <= lower_level & high >= upper_level
  if (!any(partial)) {
    return(lower_level)
  }
  inside <- sum(trapezoid[full]) +
    sum(widths[partial] * high[partial]^2 / (2 * rise[partial]))
  curvature <- sum(widths[partial] / (2 * rise[partial]))
  cutoff <- sqrt(max(inside - target, 0) / curvature)
  min(max(cutoff, lower_level), upper_level)
}
