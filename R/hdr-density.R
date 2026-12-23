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
#' `new_hdr_density()` is the developer constructor for the pluggable
#' conditional-density contract used by [check_hdr()] and [check_hdr_seq()]. It
#' packages three functions into an estimator object that the HDR non-overlap
#' ratio of Bao and Schomaker (2025) is computed against. Supply an
#' `hdr_threshold` to give a closed-form density cutoff, or leave it `NULL` to
#' request the numeric-grid fallback.
#'
#' @details
#' The highest-density region (HDR) at a covariate profile \eqn{l} is the
#' smallest set of exposure values that captures probability mass `mass` of the
#' conditional density \eqn{f(a \mid l)}, namely
#' \eqn{A_\alpha(l) = \{ a : f(a \mid l) \ge f_\alpha(l) \}}. An estimator
#' therefore needs three pieces, which map to the three arguments:
#'
#' - `fit(formula, data)` fits the conditional-density model and returns any
#'   fitted state as a list. `check_hdr()` builds `formula` as
#'   `exposure ~ covariates`, with every name backquoted so that a column name
#'   that is not syntactic R, such as `body mass`, is read as the column it
#'   names, and passes the analysis `data`.
#' - `density(state, a, newdata)` returns \eqn{\hat{f}(a \mid l)} for the
#'   scalar or vector target `a`, recycled against the rows of `newdata`. It
#'   receives the state from `fit()`.
#' - `hdr_threshold(state, newdata, mass)` returns the density cutoff
#'   \eqn{f_\alpha(l_j)} whose HDR captures `mass`, one value per row of
#'   `newdata`. When it is `NULL`, [check_hdr()] instead evaluates `density`
#'   on a grid of exposure values and solves for each row's cutoff on that
#'   grid, so the minimum contract is two functions.
#'
#' Membership of a target `a` in the HDR at row \eqn{j} is the test
#' \eqn{\hat{f}(a \mid l_j) \ge f_\alpha(l_j)}, and the non-overlap ratio
#' \eqn{\hat{\tau}(a)} is the fraction of rows whose HDR excludes `a`.
#'
#' `fit()` and `density()` receive the analysis data as a data frame holding the
#' exposure and the covariate columns as they were selected, so a factor or
#' character covariate arrives as a factor or character column. Encoding those
#' columns is the estimator's work. [hdr_density_normal()] leaves it to
#' [stats::lm()], which expands them into contrast terms from the formula; an
#' estimator that needs a numeric design matrix should build one with
#' [stats::model.matrix()].
#'
#' @param fit A function of `(formula, data)` returning fitted state as a list.
#' @param density A function of `(state, a, newdata)` returning the conditional
#'   density \eqn{\hat{f}(a \mid l)} for target `a` over the rows of `newdata`.
#' @param hdr_threshold An optional function of `(state, newdata, mass)`
#'   returning the per-row density cutoff. `NULL` (the default) requests the
#'   numeric-grid fallback. When it is `NULL`, [check_hdr()] evaluates `density`
#'   on a grid of 1,024 exposure values spanning the observed exposure range
#'   padded by its own width on each side, calling it once per grid value with
#'   a single `a` and every row of `newdata`. It then refines the grid wherever
#'   it does not resolve the density: it evaluates `density` at the midpoint of
#'   each grid interval, and splits again every interval whose midpoint density
#'   departs from the straight line between its ends by enough to misread a
#'   share of about \eqn{10^{-5}} of some row's mass. A narrow bump, including
#'   one that falls between two grid values, is split until it is resolved,
#'   while smooth stretches stop at once. Each cutoff is then solved exactly for
#'   the density read as straight lines between grid values, which holds the
#'   implied coverage to within a few ten-thousandths of `mass` for a resolved
#'   density. The refined grid is capped at 16,384 points and at about 8.4
#'   million density values in all; when the cap stops it short of splitting
#'   intervals that could misread more than 0.001 of a row's mass, the cutoff is
#'   only approximate and a warning of class `positively_hdr_resolution_warning`
#'   says so. A bump so narrow that the first grid reads it as zero everywhere
#'   goes unseen, so supply a closed-form `hdr_threshold` for such estimators.
#' @param label A single string naming the estimator, stored on the object and
#'   reported by the [check_hdr()] result. Defaults to `"custom"`.
#'
#' @return An `hdr_density` estimator object.
#'
#' @references
#' Bao Y, Schomaker M (2025). Feasible Dose-Response Curves for Continuous
#' Treatments Under Positivity Violations.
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
#' `hdr_density_normal()` builds the default conditional-density estimator used
#' by [check_hdr()] and [check_hdr_seq()]. It fits a linear model of the
#' exposure on the covariates, treats the conditional density as Gaussian with
#' the model's residual standard deviation, and supplies a closed-form HDR
#' threshold.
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
#' Because the working model is a single Gaussian, this estimator detects
#' mean-shift support gaps, where a stratum's supported dose moves away from a
#' target, but not multimodal gaps: a hole between two modes of the true
#' conditional density is filled by the fitted normal and reported as
#' supported. Supply a flexible estimator through [new_hdr_density()] when
#' multimodal structure is expected.
#'
#' @return An `hdr_density` estimator object.
#'
#' @references
#' Bao Y, Schomaker M (2025). Feasible Dose-Response Curves for Continuous
#' Treatments Under Positivity Violations.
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
  grid_densities <- hdr_grid_densities(estimator, state, newdata, grid, call)
  refined <- refine_hdr_grid(
    estimator,
    state,
    newdata,
    grid,
    grid_densities,
    call
  )

  unresolved <- refined$unresolved > hdr_grid_warn_error
  n_unresolved <- sum(unresolved)
  if (n_unresolved > 0) {
    n_points <- length(refined$grid)
    warn(
      c(
        "The numeric-grid HDR cutoff is approximate for {n_unresolved} observation{?s}.",
        x = "A grid of {n_points} points, the most the cap allows, does not resolve the conditional density of {cli::qty(n_unresolved)}{?that observation/those observations}.",
        i = "Supply a closed-form `hdr_threshold` to `new_hdr_density()` to compute the cutoff exactly."
      ),
      warning_class = "positively_hdr_resolution_warning",
      call = call
    )
  }
  vapply(
    seq_len(nrow(newdata)),
    function(row) {
      hdr_cutoff_from_grid(refined$densities[row, ], mass, refined$grid)
    },
    numeric(1)
  )
}

# The first grid's length; the share of a row's mass a grid interval may misread
# before it is split; the share of a row's mass left unresolved above which the
# cutoff is reported as approximate; the caps on the refined grid's length and on
# its total number of density values; and the relative width below which an
# interval is not split further.
hdr_grid_points <- 1024L
hdr_grid_interval_error <- 1e-5
hdr_grid_warn_error <- 1e-3
hdr_grid_max_points <- 16384L
hdr_grid_budget <- 2^23
hdr_grid_min_width <- 1e-12

#' Refine an exposure grid wherever it does not resolve the conditional density
#'
#' The cutoff is solved for the density read as straight lines between grid
#' values, so what matters is how far each interval's density departs from that
#' line, and that is judged locally rather than from a summary of the whole
#' density: a density can spread widely while being made of bumps narrower than
#' the grid step. Each round evaluates the density at the midpoint of every
#' candidate interval. The share of a row's mass the straight line misreads on
#' an interval is estimated as the interval's width times the gap between the
#' midpoint density and the line, over the row's total mass. Every midpoint
#' joins the grid, and an interval whose estimate exceeds
#' `hdr_grid_interval_error` for any row has both of its halves examined in the
#' next round. Flat stretches and well-resolved bumps therefore stop at once,
#' and a narrow bump, even one that falls between two grid values, is split
#' until it is resolved.
#'
#' The grid is capped at `hdr_grid_max_points` points and at `hdr_grid_budget`
#' density values in all, so its memory stays bounded. When the cap is reached,
#' the intervals with the largest estimates are split first (before any
#' midpoint is seen, the estimate comes from second differences on the first
#' grid), and each row's estimates on the intervals it could not split are
#' summed and returned, so the caller can report a cutoff whose captured mass
#' may be misread.
#'
#' @inheritParams hdr_thresholds
#' @param grid The first grid, in increasing order.
#' @param grid_densities The densities on `grid`, one row per row of `newdata`.
#'
#' @return A list with the refined `grid`, its `densities`, and `unresolved`,
#'   the estimated share of each row's mass the intervals left whole misread.
#' @keywords internal
#' @noRd
refine_hdr_grid <- function(
  estimator,
  state,
  newdata,
  grid,
  grid_densities,
  call
) {
  n_rows <- nrow(newdata)
  limit <- min(
    hdr_grid_max_points,
    max(hdr_grid_points, floor(hdr_grid_budget / n_rows))
  )
  scale <- max(abs(range(grid)), 1)
  n_grid <- length(grid)
  lefts <- grid[-n_grid]
  rights <- grid[-1L]
  # The estimated misread share of every row on each candidate interval. Before
  # any midpoint is seen, it is read from the second differences at the
  # interval's ends: the straight line misses the midpoint by about an eighth of
  # the second difference. The first round examines every interval that fits,
  # and this estimate only decides which go first when not all of them do.
  curvature <- abs(
    grid_densities[, -c(1L, 2L), drop = FALSE] -
      2 * grid_densities[, -c(1L, n_grid), drop = FALSE] +
      grid_densities[, -c(n_grid - 1L, n_grid), drop = FALSE]
  )
  curvature <- cbind(0, curvature, 0)
  pending <- pmax(
    curvature[, -n_grid, drop = FALSE],
    curvature[, -1L, drop = FALSE]
  ) *
    rep(rights - lefts, each = n_rows) /
    (8 * hdr_grid_totals(grid_densities, grid))
  unresolved <- numeric(n_rows)

  repeat {
    splittable <- rights - lefts > hdr_grid_min_width * scale
    lefts <- lefts[splittable]
    rights <- rights[splittable]
    pending <- pending[, splittable, drop = FALSE]
    if (length(lefts) == 0) {
      break
    }
    room <- limit - length(grid)
    if (length(lefts) > room) {
      worst <- order(apply(pending, 2L, max), decreasing = TRUE)
      kept <- seq_along(lefts) %in% worst[seq_len(max(room, 0))]
      unresolved <- unresolved + rowSums(pending[, !kept, drop = FALSE])
      lefts <- lefts[kept]
      rights <- rights[kept]
      pending <- pending[, kept, drop = FALSE]
      if (length(lefts) == 0) {
        break
      }
    }

    middles <- (lefts + rights) / 2
    middle_densities <- hdr_grid_densities(
      estimator,
      state,
      newdata,
      middles,
      call,
      check_totals = FALSE
    )
    straight <- (grid_densities[, match(lefts, grid), drop = FALSE] +
      grid_densities[, match(rights, grid), drop = FALSE]) /
      2
    totals <- hdr_grid_totals(grid_densities, grid)
    misread <- abs(middle_densities - straight) *
      rep(rights - lefts, each = n_rows) /
      totals

    grid <- c(grid, middles)
    grid_densities <- cbind(grid_densities, middle_densities)
    ordering <- order(grid)
    grid <- grid[ordering]
    grid_densities <- grid_densities[, ordering, drop = FALSE]

    # Halving an interval cuts the misreading of each half to about a quarter,
    # which is what the halves carry forward until they are examined.
    split <- apply(misread, 2L, max) > hdr_grid_interval_error
    carried <- misread[, split, drop = FALSE] / 4
    lefts <- c(lefts[split], middles[split])
    rights <- c(middles[split], rights[split])
    pending <- cbind(carried, carried)
  }

  list(grid = grid, densities = grid_densities, unresolved = unresolved)
}

#' Evaluate an estimator's conditional density on an exposure grid
#'
#' @inheritParams hdr_thresholds
#' @param grid The exposure values to evaluate at.
#' @param check_totals Whether to abort for a row whose density is zero or
#'   non-finite at every grid value, which leaves its cutoff undefined. A grid
#'   that only adds values to one already checked skips that test and checks
#'   only that every value is finite.
#'
#' @return A matrix with one row per row of `newdata` and one column per grid
#'   value.
#' @keywords internal
#' @noRd
hdr_grid_densities <- function(
  estimator,
  state,
  newdata,
  grid,
  call,
  check_totals = TRUE
) {
  # grid_densities[j, k] = f_hat(grid[k] | l_j); vapply fills one column per
  # grid value, so each matrix row is a single covariate profile.
  grid_densities <- vapply(
    grid,
    function(a) estimator@density(state, a, newdata),
    numeric(nrow(newdata))
  )
  grid_densities <- matrix(grid_densities, nrow = nrow(newdata))
  bad <- if (check_totals) {
    row_totals <- rowSums(grid_densities)
    !is.finite(row_totals) | row_totals <= 0
  } else {
    rowSums(!is.finite(grid_densities)) > 0
  }
  n_bad <- sum(bad)
  if (n_bad > 0) {
    abort(
      c(
        "The numeric-grid HDR cutoff is undefined for {n_bad} observation{?s}.",
        x = if (check_totals) {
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
  grid_densities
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
#' exactly once the bracketing pair is found. A bracket no wider than a few
#' units in the last place is returned at its lower end rather than solved,
#' since the quadratic's coefficients there carry the inverse of a difference
#' that rounding has all but erased.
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
  if (upper_level - lower_level <= 64 * .Machine$double.eps * upper_level) {
    return(lower_level)
  }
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
