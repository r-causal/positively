# The pluggable conditional-density contract. A density estimator is an
# internal S7 object of class `hdr_density` carrying three function
# properties:
#   fit(formula, data)             -> fitted state (a list)
#   density(state, a, newdata)     -> f_hat(a | l), a recycled against newdata
#   hdr_threshold(state, newdata, mass) -> f_alpha(l_j), the mass-capturing cutoff
# `hdr_density_normal()` supplies the default: lm(exposure ~ covariates) with a
# Gaussian conditional density of residual SD sigma, and the closed-form cutoff
# dnorm(z) / sigma where z = qnorm((1 + mass) / 2). `new_hdr_density()` is the
# developer constructor; hdr_threshold is optional (NULL requests the numeric
# grid fallback), so the user contract is two functions minimum.

# ---- new_hdr_density() construction and validation ------------------------

test_that("new_hdr_density() returns an hdr_density object with the three slots", {
  est <- make_normal_like()

  expect_identical(S7::S7_class(est)@name, "hdr_density")
  expect_type(est@fit, "closure")
  expect_type(est@density, "closure")
})

test_that("new_hdr_density() accepts a NULL hdr_threshold", {
  est <- new_hdr_density(
    fit = function(formula, data) list(),
    density = function(state, a, newdata) rep(1, nrow(newdata))
  )
  expect_null(est@hdr_threshold)
})

test_that("new_hdr_density() stores a supplied hdr_threshold", {
  est <- make_normal_like(with_threshold = TRUE)
  expect_type(est@hdr_threshold, "closure")
})

test_that("new_hdr_density() defaults the label to \"custom\"", {
  est <- make_normal_like()
  expect_identical(est@label, "custom")
})

test_that("new_hdr_density() stores a supplied label", {
  est <- new_hdr_density(
    fit = function(formula, data) list(),
    density = function(state, a, newdata) rep(1, nrow(newdata)),
    label = "spline"
  )
  expect_identical(est@label, "spline")
})

test_that("hdr_density_normal() carries the \"normal\" label", {
  expect_identical(hdr_density_normal()@label, "normal")
})

test_that("new_hdr_density() rejects a non-string label", {
  density <- function(state, a, newdata) rep(1, nrow(newdata))
  fit <- function(formula, data) list()

  expect_error(
    new_hdr_density(fit = fit, density = density, label = 1),
    class = "positively_error"
  )
  expect_error(
    new_hdr_density(fit = fit, density = density, label = c("a", "b")),
    class = "positively_error"
  )
  expect_error(
    new_hdr_density(fit = fit, density = density, label = NA_character_),
    class = "positively_error"
  )
})

test_that("new_hdr_density() rejects a non-function fit", {
  expect_error(
    new_hdr_density(
      fit = "not a function",
      density = function(state, a, newdata) rep(1, nrow(newdata))
    ),
    class = "positively_error"
  )
})

test_that("new_hdr_density() rejects a non-function density", {
  expect_error(
    new_hdr_density(
      fit = function(formula, data) list(),
      density = 1
    ),
    class = "positively_error"
  )
})

test_that("new_hdr_density() rejects a non-function, non-NULL hdr_threshold", {
  expect_error(
    new_hdr_density(
      fit = function(formula, data) list(),
      density = function(state, a, newdata) rep(1, nrow(newdata)),
      hdr_threshold = "not a function"
    ),
    class = "positively_error"
  )
})

# ---- hdr_density_normal() structure ---------------------------------------

test_that("hdr_density_normal() returns an hdr_density estimator", {
  est <- hdr_density_normal()

  expect_identical(S7::S7_class(est)@name, "hdr_density")
  expect_type(est@fit, "closure")
  expect_type(est@density, "closure")
  expect_type(est@hdr_threshold, "closure")
})

# ---- Threshold form and membership ----------------------------------------

test_that("the normal threshold equals dnorm(z) / sigma and is constant", {
  withr::local_seed(1)
  # A linear-Gaussian design matching the default estimator so the residual SD
  # is available independently.
  l <- stats::rnorm(400)
  data <- tibble::tibble(
    l = l,
    exposure = stats::rnorm(400, mean = 1.2 * l, sd = 0.8)
  )
  model <- stats::lm(exposure ~ l, data = data)
  sigma <- summary(model)$sigma

  est <- hdr_density_normal()
  state <- est@fit(exposure ~ l, data)

  for (mass in c(0.80, 0.90, 0.95, 0.99)) {
    z <- stats::qnorm((1 + mass) / 2)
    threshold <- est@hdr_threshold(state, data, mass)
    # The Gaussian cutoff is homoskedastic, so every observation shares it.
    expect_equal(length(unique(round(threshold, 12))), 1L)
    expect_equal(
      threshold[1],
      stats::dnorm(z) / sigma,
      tolerance = 1e-6
    )
  }
})

test_that("normal HDR membership reduces to abs(a - mu) <= z * sigma", {
  withr::local_seed(2)
  data <- tibble::tibble(l = stats::rnorm(300))
  data$exposure <- stats::rnorm(300, mean = data$l, sd = 1)
  model <- stats::lm(exposure ~ l, data = data)
  mu <- stats::predict(model, newdata = data)
  sigma <- summary(model)$sigma
  mass <- 0.95
  z <- stats::qnorm((1 + mass) / 2)

  est <- hdr_density_normal()
  state <- est@fit(exposure ~ l, data)
  threshold <- est@hdr_threshold(state, data, mass)

  # For several targets, the density-vs-threshold membership test must agree
  # with the interval test on the fitted mean. Targets are held off the exact
  # boundary so a residual-SD denominator choice cannot flip a borderline case.
  for (a in c(-2, -0.5, 0.5, 2)) {
    inside_density <- est@density(state, a, data) >= threshold
    inside_interval <- abs(a - mu) <= z * sigma
    expect_identical(inside_density, inside_interval)
  }
})

test_that("the normal density matches a plain Gaussian around fitted means", {
  withr::local_seed(3)
  data <- tibble::tibble(l = stats::rnorm(200))
  data$exposure <- stats::rnorm(200, mean = 0.7 * data$l, sd = 1.3)
  model <- stats::lm(exposure ~ l, data = data)
  mu <- stats::predict(model, newdata = data)
  sigma <- summary(model)$sigma

  est <- hdr_density_normal()
  state <- est@fit(exposure ~ l, data)

  expect_equal(
    est@density(state, 0.25, data),
    stats::dnorm(0.25, mean = mu, sd = sigma),
    tolerance = 1e-6
  )
})

# ---- Residual standard deviation ------------------------------------------

test_that("the normal estimator reads sigma without warning on a perfect fit", {
  # summary.lm() warns that an essentially perfect fit may be unreliable, which
  # belongs to the inference tables this estimator never reads. Reading the
  # residual standard deviation on its own is silent and returns the same
  # number, so the substitution must not move sigma anywhere.
  est <- hdr_density_normal()

  perfect <- withr::with_seed(1, {
    frame <- tibble::tibble(l = stats::rnorm(100))
    frame$exposure <- 2 * frame$l
    frame
  })
  state <- expect_no_warning(est@fit(exposure ~ l, perfect))
  expect_identical(
    state$sigma,
    suppressWarnings(summary(stats::lm(exposure ~ l, data = perfect))$sigma)
  )

  noisy <- withr::with_seed(2, {
    frame <- tibble::tibble(l = stats::rnorm(100))
    frame$exposure <- 2 * frame$l + stats::rnorm(100)
    frame
  })
  noisy_state <- expect_no_warning(est@fit(exposure ~ l, noisy))
  expect_identical(
    noisy_state$sigma,
    summary(stats::lm(exposure ~ l, data = noisy))$sigma
  )
})

# ---- Numeric-grid cutoff on a degenerate density --------------------------

test_that("check_hdr() aborts when the numeric-grid cutoff is undefined", {
  local_quiet()
  # A near-degenerate conditional density (sigma = 1e-8) with hdr_threshold left
  # NULL forces the numeric-grid fallback, whose mass-capturing cutoff is
  # undefined because the density spike falls between grid points.
  est <- new_hdr_density(
    fit = function(formula, data) {
      list(model = stats::lm(formula, data = data), sigma = 1e-8)
    },
    density = function(state, a, newdata) {
      stats::dnorm(
        a,
        mean = stats::predict(state$model, newdata = newdata),
        sd = state$sigma
      )
    }
  )

  df <- withr::with_seed(1, {
    frame <- data.frame(l = stats::rnorm(100))
    frame$exposure <- frame$l + stats::rnorm(100)
    frame
  })

  expect_error(
    check_hdr(df, exposure, l, values = c(0, 1), density_estimator = est),
    class = "positively_range_error"
  )

  seq_data <- dgp_longitudinal(n = 100, seed = 1)
  expect_error(
    check_hdr_seq(
      seq_data,
      c(a1, a2, a3),
      list(l0, l1, l2),
      values = 0,
      density_estimator = est
    ),
    class = "positively_range_error"
  )
})

# ---- Numeric-grid cutoff accuracy ------------------------------------------

# Eleven tight clusters of a covariate-driven dose: the covariate takes the
# values 0 to 10 and the dose sits on it with a conditional standard deviation
# of about two steps of the 1,024-point default grid, which spans the observed
# range padded by its own width on each side.
sim_hdr_tight_clusters <- function(n_per = 40, seed = 1) {
  withr::local_seed(seed)
  l <- rep(0:10, each = n_per)
  step <- 3 * 10 / 1023
  tibble::tibble(l = l, exposure = l + stats::rnorm(length(l), sd = 2 * step))
}

# The coverage a cutoff on a fitted normal density implies, so a numeric cutoff
# can be judged on the scale of `mass` itself.
implied_normal_coverage <- function(cutoff, sigma) {
  z <- sqrt(-2 * log(cutoff * sigma * sqrt(2 * pi)))
  2 * stats::pnorm(z) - 1
}

test_that("the numeric-grid cutoff keeps its coverage at two grid steps per sd", {
  skip_on_cran()
  data <- sim_hdr_tight_clusters()
  est <- make_normal_like(with_threshold = FALSE)
  state <- est@fit(exposure ~ l, data)
  step <- 3 * diff(range(data$exposure)) / 1023
  # The design is the hard case the default grid resolves worst.
  expect_lt(state$sigma / step, 2.5)

  for (mass in c(0.8, 0.95)) {
    cutoff <- hdr_thresholds(est, state, data, mass, data$exposure)
    coverage <- implied_normal_coverage(cutoff, state$sigma)
    expect_lt(max(abs(coverage - mass)), 0.002)
  }
})

test_that("a normal density through the numeric grid reproduces the closed form", {
  skip_on_cran()
  local_quiet()
  data <- sim_hdr_tight_clusters()
  model <- stats::lm(exposure ~ l, data = data)
  centers <- unique(round(stats::fitted(model), 10))
  z <- stats::qnorm(0.975)
  # Targets on either side of each cluster's HDR edge, 0.04 to 0.12 standard
  # deviations away from it, so the non-overlap moves by a whole cluster when a
  # cutoff is read a little too high or too low.
  offsets <- z + c(-0.12, -0.04, 0.04, 0.12)
  targets <- sort(c(
    outer(centers, stats::sigma(model) * offsets, "+"),
    outer(centers, -stats::sigma(model) * offsets, "+")
  ))
  targets <- targets[
    targets > min(data$exposure) & targets < max(data$exposure)
  ]

  closed <- check_hdr(
    data,
    exposure,
    l,
    values = targets,
    exposure_type = "continuous"
  )
  numeric <- check_hdr(
    data,
    exposure,
    l,
    values = targets,
    density_estimator = make_normal_like(with_threshold = FALSE),
    exposure_type = "continuous"
  )

  expect_lt(
    max(abs(numeric@results$nonoverlap - closed@results$nonoverlap)),
    0.005
  )
})

# A residual kernel density estimator: f(a | l) is the mean of normal bumps of
# width `bandwidth` centered at the fitted mean plus each residual. Its bumps
# can be far narrower than its overall spread, the case a single spread per row
# misjudges.
make_residual_kde <- function(bandwidth) {
  new_hdr_density(
    fit = function(formula, data) {
      model <- stats::lm(formula, data = data)
      list(model = model, residuals = stats::residuals(model))
    },
    density = function(state, a, newdata) {
      mu <- stats::predict(state$model, newdata = newdata)
      bumps <- stats::dnorm(
        outer(a - mu, state$residuals, "-"),
        sd = bandwidth
      )
      rowMeans(bumps)
    }
  )
}

# The coverage a cutoff implies for a density, integrated on a fine grid. The
# grid step is a small fraction of the narrowest bump, so the Riemann sum is far
# more accurate than the tolerance it is checked against.
fine_coverage <- function(f, from, to, cutoffs, n = 2e5) {
  x <- seq(from, to, length.out = n)
  y <- f(x)
  vapply(cutoffs, function(cutoff) sum(y[y >= cutoff]) / sum(y), numeric(1))
}

test_that("the numeric-grid cutoff keeps its coverage for narrow kernel bumps", {
  skip_on_cran()
  data <- withr::with_seed(1, {
    frame <- data.frame(l = stats::rnorm(60))
    frame$exposure <- frame$l + stats::rnorm(60)
    frame
  })
  step <- 3 * diff(range(data$exposure)) / 1023
  rows <- data[1:5, ]

  for (setting in list(c(0.5, 0.8), c(0.2, 0.95))) {
    bandwidth <- setting[[1]] * step
    mass <- setting[[2]]
    est <- make_residual_kde(bandwidth)
    state <- est@fit(exposure ~ l, data)
    cutoff <- hdr_thresholds(est, state, rows, mass, data$exposure)

    # The density is the same shape at every row, shifted by the fitted mean.
    profile <- function(x) {
      rowMeans(stats::dnorm(
        outer(x, state$residuals, "-"),
        sd = bandwidth
      ))
    }
    reach <- range(state$residuals) + c(-8, 8) * bandwidth
    coverage <- fine_coverage(profile, reach[[1]], reach[[2]], cutoff)
    expect_lt(max(abs(coverage - mass)), 0.005)
  }
})

test_that("the numeric-grid cutoff keeps its coverage for a mixture of narrow modes", {
  # Two equal, well-separated normal modes of sd 0.01, a third of a step of the
  # default grid. Each mode's HDR is its central interval, so the coverage a
  # cutoff implies has a closed form.
  sd_mode <- 0.01
  est <- new_hdr_density(
    fit = function(formula, data) list(),
    density = function(state, a, newdata) {
      rep(
        0.5 * stats::dnorm(a, 0, sd_mode) + 0.5 * stats::dnorm(a, 10, sd_mode),
        nrow(newdata)
      )
    }
  )
  exposure <- withr::with_seed(1, {
    c(stats::rnorm(100, 0, sd_mode), stats::rnorm(100, 10, sd_mode))
  })

  for (mass in c(0.8, 0.95)) {
    cutoff <- expect_no_warning(
      hdr_thresholds(est, list(), data.frame(l = 1:3), mass, exposure)
    )
    z <- sqrt(-2 * log(2 * cutoff * sd_mode * sqrt(2 * pi)))
    coverage <- 2 * stats::pnorm(z) - 1
    expect_lt(max(abs(coverage - mass)), 0.005)
  }
})

test_that("the numeric-grid cutoff resolves a mode narrower than the grid step", {
  # One normal mode a fifth of a default grid step wide, centered on a grid
  # value and between two of them. Its first reading spans one or two grid
  # values, too few to say how wide it is.
  grid <- seq(-10, 20, length.out = 1024)
  step <- grid[[2]] - grid[[1]]
  sd_mode <- 0.2 * step
  for (offset in c(0, 0.13, 0.37)) {
    center <- grid[[600]] + offset * step
    est <- new_hdr_density(
      fit = function(formula, data) list(),
      density = function(state, a, newdata) {
        rep(stats::dnorm(a, center, sd_mode), nrow(newdata))
      }
    )
    cutoff <- expect_no_warning(
      hdr_thresholds(est, list(), data.frame(l = 1:2), 0.95, c(0, 10))
    )
    z <- sqrt(-2 * log(cutoff * sd_mode * sqrt(2 * pi)))
    expect_lt(max(abs(2 * stats::pnorm(z) - 1 - 0.95)), 0.005)
  }
})

test_that("the numeric-grid cutoff keeps its coverage on a large sample", {
  skip_on_cran()
  # Six thousand rows, more than one block of the grid's memory budget holds.
  # The density reads each row's mean from `newdata`, so it can be evaluated
  # for any subset of the rows.
  n <- 6000
  data <- withr::with_seed(1, {
    frame <- data.frame(l = stats::rnorm(n))
    frame$exposure <- frame$l + stats::rnorm(n, sd = 0.01)
    frame
  })
  step <- 3 * diff(range(data$exposure)) / 1023
  data$mu <- stats::fitted(stats::lm(exposure ~ l, data = data))

  for (setting in list(c(3, 0), c(0.3, 1))) {
    sigma <- setting[[1]] * step
    shared <- setting[[2]] == 1
    est <- new_hdr_density(
      fit = function(formula, data) list(),
      density = function(state, a, newdata) {
        center <- if (shared) rep(0.0123, nrow(newdata)) else newdata$mu
        stats::dnorm(a, center, sigma)
      }
    )
    cutoff <- expect_no_warning(
      hdr_thresholds(est, list(), data, 0.95, data$exposure)
    )
    z <- sqrt(-2 * log(cutoff * sigma * sqrt(2 * pi)))
    expect_lt(max(abs(2 * stats::pnorm(z) - 1 - 0.95)), 0.001)
  }
})

test_that("a density that reads its rows from its state gives the same cutoffs", {
  skip_on_cran()
  # The contract evaluates a density over the rows of `newdata`. One that
  # returns a value for every analysis row whatever `newdata` holds is read for
  # the rows asked for.
  n <- 1200
  data <- withr::with_seed(2, {
    frame <- data.frame(l = stats::rnorm(n))
    frame$exposure <- frame$l + stats::rnorm(n, sd = 0.5)
    frame
  })
  data$mu <- stats::fitted(stats::lm(exposure ~ l, data = data))
  by_rows <- new_hdr_density(
    fit = function(formula, data) list(),
    density = function(state, a, newdata) stats::dnorm(a, newdata$mu, 0.5)
  )
  by_state <- new_hdr_density(
    fit = function(formula, data) list(mu = data$mu),
    density = function(state, a, newdata) stats::dnorm(a, state$mu, 0.5)
  )

  expect_equal(
    hdr_thresholds(
      by_state,
      by_state@fit(NULL, data),
      data,
      0.9,
      data$exposure
    ),
    hdr_thresholds(by_rows, list(), data, 0.9, data$exposure)
  )
})

test_that("the numeric grid refines as finely far from zero as near it", {
  # The narrowest interval the grid splits is set by the grid's own span, so an
  # exposure measured far from zero is refined as finely as the same exposure
  # measured from zero.
  exposure <- withr::with_seed(3, stats::runif(50, 0, 0.01))
  step <- 3 * diff(range(exposure)) / 1023
  sigma <- 0.1 * step
  for (offset in c(0, 1e6)) {
    est <- new_hdr_density(
      fit = function(formula, data) list(),
      density = function(state, a, newdata) {
        rep(stats::dnorm(a, offset + 0.005123, sigma), nrow(newdata))
      }
    )
    cutoff <- hdr_thresholds(
      est,
      list(),
      data.frame(l = 1:2),
      0.95,
      offset + exposure
    )
    z <- sqrt(-2 * log(cutoff * sigma * sqrt(2 * pi)))
    expect_lt(max(abs(2 * stats::pnorm(z) - 1 - 0.95)), 1e-4)
  }
})

test_that("a flat top that differs by one rounding unit keeps the cutoff exact", {
  # Two equal top values held one unit in the last place apart, as a symmetric
  # density evaluated on a symmetric grid can be. The interval between them
  # holds 2 / 7 of the mass, so a smaller mass has its cutoff at the top itself,
  # within the rounding unit, and a larger one must not be thrown off by the
  # near-zero difference.
  top <- 1 + .Machine$double.eps
  densities <- c(0, 0.25, 0.5, 1, top, 0.5, 0.25, 0)
  for (mass in c(0.05, 0.2)) {
    cutoff <- hdr_cutoff_from_grid(densities, mass)
    expect_gte(cutoff, 1)
    expect_lte(cutoff, top)
  }
  left <- densities[-length(densities)]
  right <- densities[-1]
  high <- pmax(left, right)
  low <- pmin(left, right)
  for (mass in c(0.6, 0.9)) {
    cutoff <- hdr_cutoff_from_grid(densities, mass)
    full <- low >= cutoff
    partial <- !full & high > cutoff
    captured <- sum(left[full] + right[full]) /
      2 +
      sum((high[partial]^2 - cutoff^2) / (2 * (high[partial] - low[partial])))
    expect_equal(captured / (sum(left + right) / 2), mass, tolerance = 1e-8)
  }
})

test_that("the numeric grid warns when it cannot resolve the conditional density", {
  skip_on_cran()
  local_quiet()
  # Two hundred observations, each with its own normal bump a fiftieth of
  # a default grid step wide. Resolving every bump takes more grid values than
  # the cap allows. The fitted means are carried on the state, so the density
  # costs one dnorm() call per grid value.
  est <- new_hdr_density(
    fit = function(formula, data) {
      model <- stats::lm(formula, data = data)
      list(mu = stats::fitted(model), sigma = 0.005)
    },
    density = function(state, a, newdata) {
      stats::dnorm(a, mean = state$mu, sd = state$sigma)
    }
  )
  data <- withr::with_seed(1, {
    frame <- data.frame(l = seq(0, 100, length.out = 200))
    frame$exposure <- frame$l + stats::rnorm(200, sd = 0.005)
    frame
  })

  expect_warning(
    check_hdr(
      data,
      exposure,
      l,
      values = 50,
      density_estimator = est,
      exposure_type = "continuous"
    ),
    class = "positively_hdr_resolution_warning"
  )
})

# A density that returns three values whatever it is given, neither one per
# requested row nor one per row of `newdata`.
make_three_value_density <- function() {
  new_hdr_density(
    fit = function(formula, data) list(),
    density = function(state, a, newdata) stats::dnorm(a, c(0, 1, 2))
  )
}

test_that("a density returning the wrong number of values is a classed error", {
  est <- make_three_value_density()
  expect_error(
    hdr_thresholds(est, list(), data.frame(l = 1:5), 0.9, c(0, 2)),
    class = "positively_size_error"
  )
  # A block of rows from a larger `newdata`.
  expect_error(
    hdr_thresholds(est, list(), data.frame(l = 1:600), 0.9, c(0, 2)),
    class = "positively_size_error"
  )
})

# ---- Pinned numeric-grid cutoffs ------------------------------------------

# Fixed inputs whose cutoffs are pinned, so that a change in how the grid is
# refined or how a cutoff is solved shows up as a changed number, not only as a
# looser coverage.

# A two-component normal mixture around a mean column of `newdata`, so the
# density can be evaluated on any subset of the rows.
make_mixture_by_rows <- function(sigma) {
  new_hdr_density(
    fit = function(formula, data) list(),
    density = function(state, a, newdata) {
      0.7 *
        stats::dnorm(a, newdata$mu - 0.3 * sigma, 0.6 * sigma) +
        0.3 * stats::dnorm(a, newdata$mu + 0.7 * sigma, 0.6 * sigma)
    }
  )
}

test_that("hdr_cutoff_from_grid() cutoffs are pinned on fixed grids", {
  x <- withr::with_seed(11, sort(c(0, stats::runif(298, 0, 10), 10)))
  even <- seq(0, 1, length.out = 41)
  grids <- list(
    list(
      grid = x,
      densities = 0.6 *
        stats::dnorm(x, 3, 0.8) +
        0.4 * stats::dnorm(x, 7, 0.5)
    ),
    # Rounded densities repeat, so many grid values share a level.
    list(grid = even, densities = round(stats::dbeta(even, 2, 5), 1)),
    list(grid = NULL, densities = c(0, 1, 3, 3, 2, 0.5, 2, 3, 1, 0))
  )
  cutoffs <- vapply(
    c(0.5, 0.8, 0.95),
    function(mass) {
      vapply(
        grids,
        function(g) hdr_cutoff_from_grid(g$densities, mass, g$grid),
        numeric(1)
      )
    },
    numeric(length(grids))
  )
  expect_snapshot_value(cutoffs, style = "deparse", tolerance = 1e-10)
})

test_that("numeric-grid cutoffs are pinned across blocks and tied centers", {
  skip_on_cran()
  # More rows than one block holds, with three distinct means, so rows whose
  # density centers tie fall on both sides of a block boundary.
  data <- withr::with_seed(5, {
    frame <- data.frame(l = sample(0:2, 700, replace = TRUE))
    frame$exposure <- frame$l + stats::rnorm(700, sd = 0.3)
    frame
  })
  data$mu <- 0.4 + 0.9 * data$l
  est <- make_mixture_by_rows(sigma = 0.3)
  cutoffs <- hdr_thresholds(est, list(), data, 0.9, data$exposure)
  expect_snapshot_value(cutoffs, style = "deparse", tolerance = 1e-10)
})

test_that("the first grid is evaluated once for rows in more than one block", {
  # Seven hundred rows make two blocks. The pass that orders the rows already
  # evaluates every row on the first grid, so the blocks reuse those values
  # rather than calling the density there again. The first grid's lowest value
  # is never a midpoint, so its calls count the first-grid evaluations.
  data <- withr::with_seed(7, data.frame(mu = stats::rnorm(700)))
  lowest <- min(data$mu) - diff(range(data$mu))
  counter <- new.env()
  counter$calls <- 0L
  est <- new_hdr_density(
    fit = function(formula, data) list(),
    density = function(state, a, newdata) {
      if (identical(a, lowest)) {
        counter$calls <- counter$calls + 1L
      }
      stats::dnorm(a, newdata$mu, 0.5)
    }
  )
  hdr_thresholds(est, list(), data, 0.9, data$mu)
  expect_identical(counter$calls, 2L)
})

test_that("a row count past the integer range of the kept bound still runs", {
  # 2,097,152 rows times the 1,024-point first grid is 2^31, one past the
  # largest integer, so the bound on kept values must not be computed in
  # integers. The density stops at its first call, which shows the rows reached
  # it.
  data <- data.frame(l = integer(2097152))
  est <- new_hdr_density(
    fit = function(formula, data) list(),
    density = function(state, a, newdata) {
      rlang::abort("Reached the density.", class = "test_density_reached")
    }
  )
  expect_error(
    hdr_thresholds(est, list(), data, 0.9, c(0, 1)),
    class = "test_density_reached"
  )
})

test_that("numeric-grid cutoffs are pinned for one block of distinct means", {
  skip_on_cran()
  data <- withr::with_seed(6, {
    frame <- data.frame(l = stats::rnorm(150))
    frame$exposure <- frame$l + stats::rnorm(150, sd = 0.05)
    frame
  })
  data$mu <- data$l
  est <- make_mixture_by_rows(sigma = 0.02)
  cutoffs <- hdr_thresholds(est, list(), data, 0.95, data$exposure)
  expect_snapshot_value(cutoffs, style = "deparse", tolerance = 1e-10)
})

test_that("numeric-grid cutoffs are pinned when the cap stops the grid", {
  skip_on_cran()
  # The design of the resolution-warning test: two hundred bumps a fiftieth of
  # a grid step wide, more than the capped grid resolves.
  data <- withr::with_seed(1, {
    frame <- data.frame(l = seq(0, 100, length.out = 200))
    frame$exposure <- frame$l + stats::rnorm(200, sd = 0.005)
    frame
  })
  mu <- stats::fitted(stats::lm(exposure ~ l, data = data))
  est <- new_hdr_density(
    fit = function(formula, data) list(),
    density = function(state, a, newdata) stats::dnorm(a, mu, 0.005)
  )
  cutoffs <- NULL
  expect_warning(
    cutoffs <- hdr_thresholds(est, list(), data, 0.95, data$exposure),
    class = "positively_hdr_resolution_warning"
  )
  expect_snapshot_value(cutoffs, style = "deparse", tolerance = 1e-10)
})

# ---- Snapshots ------------------------------------------------------------

test_that("the numeric-grid undefined-cutoff message is stable", {
  local_quiet()
  est <- new_hdr_density(
    fit = function(formula, data) {
      list(model = stats::lm(formula, data = data), sigma = 1e-8)
    },
    density = function(state, a, newdata) {
      stats::dnorm(
        a,
        mean = stats::predict(state$model, newdata = newdata),
        sd = state$sigma
      )
    }
  )

  df <- withr::with_seed(1, {
    frame <- data.frame(l = stats::rnorm(100))
    frame$exposure <- frame$l + stats::rnorm(100)
    frame
  })

  expect_snapshot_abort(check_hdr(
    df,
    exposure,
    l,
    values = c(0, 1),
    density_estimator = est
  ))
})

test_that("the wrong-length density message is stable", {
  expect_snapshot_abort(hdr_thresholds(
    make_three_value_density(),
    list(),
    data.frame(l = 1:5),
    0.9,
    c(0, 2)
  ))
})

test_that("new_hdr_density() validation messages are stable", {
  good_density <- function(state, a, newdata) rep(1, nrow(newdata))
  good_fit <- function(formula, data) list()

  expect_snapshot_abort(new_hdr_density(
    fit = "not a function",
    density = good_density
  ))
  expect_snapshot_abort(new_hdr_density(fit = good_fit, density = 1))
  expect_snapshot_abort(new_hdr_density(
    fit = good_fit,
    density = good_density,
    hdr_threshold = "not a function"
  ))
  expect_snapshot_abort(new_hdr_density(
    fit = good_fit,
    density = good_density,
    label = 1
  ))
})
