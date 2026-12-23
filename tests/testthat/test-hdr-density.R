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

test_that("the numeric grid warns when it cannot resolve the conditional density", {
  local_quiet()
  # The fitted means are carried on the state, so the density costs one dnorm()
  # call per grid value and the finest grid the budget allows stays cheap.
  est <- new_hdr_density(
    fit = function(formula, data) {
      model <- stats::lm(formula, data = data)
      list(mu = stats::fitted(model), sigma = 0.01)
    },
    density = function(state, a, newdata) {
      stats::dnorm(a, mean = state$mu, sd = state$sigma)
    }
  )
  data <- withr::with_seed(1, {
    frame <- data.frame(l = seq(0, 100, length.out = 50))
    frame$exposure <- frame$l + stats::rnorm(50, sd = 0.01)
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
