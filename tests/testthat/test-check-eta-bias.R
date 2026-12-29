# ETA.Bias is a parametric bootstrap: the exact numbers depend on R's glm fits
# and RNG, so every magnitude claim is written as a direction, ordering, or a
# multiple of the run's own Monte Carlo error rather than a hard-coded value.
# Each fixed-seed dataset yields one realization; thresholds sit well inside
# the across-sample spread so a single draw stays on the correct side of every
# inequality. The tolerances below are calibrated at n_boot = 200. Tests that
# read only a sign or an ordering drop to 100; a few raise it where a tighter
# Monte Carlo error is what the assertion rests on. The bootstrap treatment is
# drawn from the untruncated fitted propensity, so truncation changes only the
# estimator; the truncation sweep tests read that as increasing bias and
# shrinking bootstrap spread.

# ---- Local scenario generators --------------------------------------------
# The shared helpers in helper-dgp.R carry no outcome, and ETA.Bias needs a
# binary exposure, an outcome, and a tunable degree of positivity violation.
# These seeded generators supply all three. A linear outcome model with a
# constant treatment effect tau means the correctly specified G-computation
# estimate recovers tau, so `truth` lands near tau.

# Good overlap: the true propensity is bounded inside (0.2, 0.8), so no fitted
# score is extreme and every estimator's ETA.Bias sits near zero.
sim_eta_good <- function(n = 1000, tau = 0.5, seed = 1) {
  withr::local_seed(seed)
  x1 <- stats::rnorm(n)
  x2 <- stats::rnorm(n)
  ps <- 0.2 + 0.6 * stats::plogis(0.5 * x1 - 0.5 * x2)
  a <- stats::rbinom(n, 1L, ps)
  y <- tau * a + x1 + x2 + stats::rnorm(n)
  tibble::tibble(a = a, y = y, x1 = x1, x2 = x2)
}

# Freedman-Berk style practical violation: a steep propensity model pushes
# fitted scores toward 0 and 1. `steepness` dials the severity; the default of
# 2 is moderate, well short of the 3.5 the severity test reaches for, and the
# outcome model is linear with effect tau, so `truth` is near tau.
sim_eta_violation <- function(n = 1000, steepness = 2, tau = 1, seed = 1) {
  withr::local_seed(seed)
  x1 <- stats::rnorm(n)
  x2 <- stats::rnorm(n)
  ps <- stats::plogis(steepness * (x1 + x2))
  a <- stats::rbinom(n, 1L, ps)
  y <- tau * a + x1 + x2 + stats::rnorm(n)
  tibble::tibble(a = a, y = y, x1 = x1, x2 = x2)
}

# The same practical violation with a binary outcome, so all bias magnitudes
# shrink under the bounded scale while the estimator ordering is preserved.
sim_eta_binary_outcome <- function(n = 1000, seed = 1) {
  withr::local_seed(seed)
  x1 <- stats::rnorm(n)
  x2 <- stats::rnorm(n)
  ps <- stats::plogis(2 * (x1 + x2))
  a <- stats::rbinom(n, 1L, ps)
  py <- stats::plogis(-0.5 + 0.5 * a + x1 + x2)
  y <- stats::rbinom(n, 1L, py)
  tibble::tibble(a = a, y = y, x1 = x1, x2 = x2)
}

# pos_violations carries the factor covariate region, which defines that
# dataset's structural violation, but no outcome. A seeded linear outcome with a
# region effect gives check_eta_bias() a factor covariate to condition on while
# keeping truth near the treatment effect.
sim_eta_factor <- function(seed = 1) {
  withr::local_seed(seed)
  data <- pos_violations
  region_effect <- ifelse(data$region == "b", 0.5, -0.5)
  data$y <- data$exposure +
    data$x1 +
    data$x2 +
    region_effect +
    stats::rnorm(nrow(data))
  data
}

# A two-level covariate whose second level is held by only two of 200 rows.
# A bootstrap resample can miss both rows and leave region with a single level.
# The outcome carries a region effect so truth stays near the treatment effect.
# `character` returns region as a character vector rather than a factor.
sim_eta_rare_level <- function(seed = 2, n = 200, character = FALSE) {
  withr::local_seed(seed)
  x1 <- stats::rnorm(n)
  x2 <- stats::rnorm(n)
  region <- c(rep("a", n - 2), rep("b", 2))
  if (!character) {
    region <- factor(region, levels = c("a", "b"))
  }
  a <- stats::rbinom(n, 1L, stats::plogis(x1))
  y <- a + x1 + (region == "b") + stats::rnorm(n)
  tibble::tibble(a = a, y = y, x1 = x1, x2 = x2, region = region)
}

# A balanced two-level character covariate with no rare level, so every
# bootstrap resample holds both levels. The outcome carries a region effect.
sim_eta_character <- function(seed = 1, n = 400) {
  withr::local_seed(seed)
  x1 <- stats::rnorm(n)
  x2 <- stats::rnorm(n)
  region <- sample(c("a", "b"), n, replace = TRUE)
  a <- stats::rbinom(n, 1L, stats::plogis(0.5 * x1))
  y <- a + x1 + (region == "b") + stats::rnorm(n)
  tibble::tibble(a = a, y = y, x1 = x1, x2 = x2, region = region)
}

# A three-level exposure drawn from a multinomial logit, with the planted
# violation on the reference level: level "a" carries the flat linear predictor,
# so wherever x1 or x2 is large the other two levels take nearly all the mass
# and "a" becomes rare. That leaves both contrasts against "a" exposed to the
# same sparsity. `steepness` dials the severity; the default of 2 is moderate,
# well short of the 4 the statistical block reaches for. The outcome is linear
# with a per-level effect, so the two truths land near tau_b and tau_c.
sim_eta_categorical <- function(
  n = 600,
  steepness = 2,
  tau_b = 1,
  tau_c = 2,
  seed = 1
) {
  withr::local_seed(seed)
  x1 <- stats::rnorm(n)
  x2 <- stats::rnorm(n)
  odds <- exp(cbind(0, steepness * x1, steepness * x2))
  probs <- odds / rowSums(odds)
  # An inverse-CDF draw, one uniform per row, as the bootstrap exposure draw
  # makes past two levels.
  drawn <- rowSums(matrix(stats::runif(n), n, 3) > t(apply(probs, 1, cumsum)))
  a <- factor(c("a", "b", "c")[pmin(drawn, 2L) + 1L], levels = c("a", "b", "c"))
  y <- tau_b * (a == "b") + tau_c * (a == "c") + x1 + x2 + stats::rnorm(n)
  tibble::tibble(a = a, y = y, x1 = x1, x2 = x2)
}

# A continuous exposure whose treatment mechanism is linear in the two
# covariates with residual standard deviation `conditional_sd`. That is the one
# dial: the marginal exposure variance is `2 + conditional_sd^2`, so the
# stabilized density ratio f(A) / f(A | W) has finite variance only while
# `conditional_sd` exceeds sqrt(2). A wide setting leaves the ratio near one
# everywhere; a narrow one makes the mechanism near-deterministic and hands a
# few observations nearly all the weight, which is the continuous reading of a
# practical positivity violation. The default of 2 puts the marginal variance
# at one and a half times the conditional one, inside the region where the
# weights have a finite variance and a bootstrap mean settles, so a test that
# wants the heavy-tailed regime asks for it with a smaller `conditional_sd`.
# The outcome is linear with effect tau, so the counterfactual surface is
# exactly linear in the exposure and the default working model's truth is tau.
sim_eta_continuous <- function(
  n = 600,
  conditional_sd = 2,
  tau = 1,
  seed = 1
) {
  withr::local_seed(seed)
  x1 <- stats::rnorm(n)
  x2 <- stats::rnorm(n)
  a <- x1 + x2 + stats::rnorm(n, sd = conditional_sd)
  y <- tau * a + x1 + x2 + stats::rnorm(n)
  tibble::tibble(a = a, y = y, x1 = x1, x2 = x2)
}

# ---- Local accessors ------------------------------------------------------
# Each check_eta_bias() call is a single estimator, so a single-run result is a
# one-row tibble. A fixed seed makes the bootstrap draw reproducible.

fit_eta <- function(data, estimator, ..., seed = 2024) {
  withr::local_seed(seed)
  check_eta_bias(
    data,
    a,
    y,
    c(x1, x2),
    estimator = estimator,
    ...
  )
}

bias_of <- function(res) res@results$bias[[1]]
mc_se_of <- function(res) res@results$mc_se[[1]]

# The results schema a fitted run reports: one row per term per truncation
# level. Recycling gives a sweep of one term when `truncation_lower` is longer
# than one, and a multi-term level when `term` is.
eta_bias_stub_results <- function(term = "1 - 0", truncation_lower = 0) {
  tibble::tibble(
    term = term,
    truncation_lower = truncation_lower,
    truncation_upper = 1 - truncation_lower,
    bias = 0.1,
    mc_se = 0.02,
    boot_mean = 0.5,
    boot_sd = 0.2,
    bias_to_sd = 0.5
  )
}

# A directly constructed eta_bias_result, used to exercise the class validator
# on property shapes a fitted run does not produce. The defaults are a minimal
# well-formed result: one term read at one truncation level.
make_eta_bias_result <- function(
  results = eta_bias_stub_results(),
  estimator = "ipw",
  truth = c(`1 - 0` = 0.4),
  boot_estimates = list(c(0.3, 0.5))
) {
  eta_bias_result(
    results = results,
    exposure = "a",
    exposure_type = "binary",
    n = 100L,
    params = list(n_boot = 2),
    call = quote(check_eta_bias()),
    estimator = estimator,
    truth = truth,
    boot_estimates = boot_estimates
  )
}

# ---- Argument validation --------------------------------------------------

test_that("check_eta_bias() rejects non-data-frame input", {
  local_quiet()
  expect_error(
    check_eta_bias(1:10, a, y, c(x1, x2), n_boot = 10),
    class = "positively_error"
  )
})

test_that("check_eta_bias() rejects an empty covariate selection", {
  local_quiet()
  data <- sim_eta_good(n = 100, seed = 1)
  expect_error(
    check_eta_bias(
      data,
      a,
      y,
      tidyselect::starts_with("zzz"),
      n_boot = 10
    ),
    class = "positively_error"
  )
})

test_that("check_eta_bias() rejects covariates overlapping the exposure or outcome", {
  local_quiet()
  # A small design keeps a low n_boot; the abort must fire ahead of any
  # bootstrap work, so the resampling size never matters here.
  data <- sim_eta_good(n = 100, seed = 1)
  expect_error(
    check_eta_bias(data, a, y, c(a, x1, x2), n_boot = 5),
    class = "positively_selection_error"
  )
  expect_error(
    check_eta_bias(data, a, y, c(y, x1, x2), n_boot = 5),
    class = "positively_selection_error"
  )
  expect_error(
    check_eta_bias(data, a, y, tidyselect::everything(), n_boot = 5),
    class = "positively_selection_error"
  )
})

test_that("check_eta_bias() aborts on a missing outcome column", {
  local_quiet()
  data <- sim_eta_good(n = 100, seed = 1)
  expect_error(
    check_eta_bias(data, a, not_a_column, c(x1, x2), n_boot = 10),
    class = "positively_error"
  )
})

test_that("check_eta_bias() aborts on missing exposure, outcome, or covariate values", {
  local_quiet()
  data <- sim_eta_good(n = 100, seed = 1)

  na_exposure <- data
  na_exposure$a[1] <- NA
  expect_error(
    check_eta_bias(na_exposure, a, y, c(x1, x2), n_boot = 10),
    class = "positively_error"
  )

  na_outcome <- data
  na_outcome$y[1] <- NA
  expect_error(
    check_eta_bias(na_outcome, a, y, c(x1, x2), n_boot = 10),
    class = "positively_error"
  )

  # The bootstrap resamples complete covariate rows, so a missing covariate
  # value is refused before any draw is taken.
  na_covariate <- data
  na_covariate$x1[1] <- NA
  expect_error(
    check_eta_bias(na_covariate, a, y, c(x1, x2), n_boot = 10),
    class = "positively_missing_error"
  )
})

test_that("check_eta_bias() rejects non-finite exposure, outcome, or covariate values", {
  local_quiet()
  data <- sim_eta_continuous(n = 100, seed = 1)

  inf_exposure <- data
  inf_exposure$a[1] <- Inf
  expect_error(
    check_eta_bias(inf_exposure, a, y, c(x1, x2), n_boot = 10),
    class = "positively_range_error"
  )

  inf_outcome <- data
  inf_outcome$y[1] <- -Inf
  expect_error(
    check_eta_bias(inf_outcome, a, y, c(x1, x2), n_boot = 10),
    class = "positively_range_error"
  )

  inf_covariate <- data
  inf_covariate$x1[1] <- Inf
  expect_error(
    check_eta_bias(inf_covariate, a, y, c(x1, x2), n_boot = 10),
    class = "positively_range_error"
  )
})

test_that("check_eta_bias() validates the estimator against a fixed set", {
  local_quiet()
  data <- sim_eta_good(n = 80, seed = 1)
  expect_error(
    check_eta_bias(data, a, y, c(x1, x2), estimator = "banana", n_boot = 10),
    class = "positively_args_error"
  )
})

test_that("check_eta_bias() validates outcome_type against a fixed set", {
  local_quiet()
  data <- sim_eta_good(n = 80, seed = 1)
  expect_error(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      outcome_type = "count",
      n_boot = 10
    ),
    class = "positively_args_error"
  )
})

test_that("check_eta_bias() validates error_dist against a fixed set", {
  local_quiet()
  data <- sim_eta_good(n = 80, seed = 1)
  expect_error(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      error_dist = "poisson",
      n_boot = 10
    ),
    class = "positively_args_error"
  )
})

test_that("check_eta_bias() rejects a malformed truncation bound", {
  local_quiet()
  data <- sim_eta_good(n = 80, seed = 1)

  # Not length two.
  expect_error(
    check_eta_bias(data, a, y, c(x1, x2), truncation = 0.05, n_boot = 10),
    class = "positively_error"
  )
  expect_error(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      truncation = c(0.05, 0.5, 0.95),
      n_boot = 10
    ),
    class = "positively_error"
  )
  # Outside the unit interval.
  expect_error(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      truncation = c(-0.1, 0.95),
      n_boot = 10
    ),
    class = "positively_error"
  )
  # Lower not below upper.
  expect_error(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      truncation = c(0.6, 0.4),
      n_boot = 10
    ),
    class = "positively_error"
  )
})

test_that("check_eta_bias() rejects a malformed truncation_grid", {
  local_quiet()
  data <- sim_eta_good(n = 80, seed = 1)

  expect_error(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      truncation_grid = c("a", "b"),
      n_boot = 10
    ),
    class = "positively_error"
  )
  # Lower bounds must sit in (0, 0.5) so upper = 1 - lower stays above lower.
  expect_error(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      truncation_grid = c(0.1, 0.6),
      n_boot = 10
    ),
    class = "positively_error"
  )
  expect_error(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      truncation_grid = c(0.1, NA),
      n_boot = 10
    ),
    class = "positively_error"
  )
})

test_that("check_eta_bias() rejects a non-whole or non-positive n_boot", {
  local_quiet()
  data <- sim_eta_good(n = 80, seed = 1)
  expect_error(
    check_eta_bias(data, a, y, c(x1, x2), n_boot = 0),
    class = "positively_error"
  )
  expect_error(
    check_eta_bias(data, a, y, c(x1, x2), n_boot = 2.5),
    class = "positively_error"
  )
  expect_error(
    check_eta_bias(data, a, y, c(x1, x2), n_boot = -10),
    class = "positively_error"
  )
})

test_that("check_eta_bias() requires at least two bootstrap draws", {
  local_quiet()
  data <- sim_eta_good(n = 80, seed = 1)
  # A single bootstrap draw leaves the Monte Carlo standard error undefined, so
  # n_boot must be at least two.
  expect_error(
    check_eta_bias(data, a, y, x1, n_boot = 1),
    class = "positively_range_error"
  )
})

test_that("the n_boot floor message is stable", {
  local_quiet()
  data <- sim_eta_good(n = 80, seed = 1)
  expect_snapshot_abort(check_eta_bias(data, a, y, x1, n_boot = 1))
})

test_that("check_eta_bias() accepts explicit model formula overrides", {
  skip_on_cran()
  local_quiet()
  data <- sim_eta_violation(n = 400, seed = 1)
  res <- fit_eta(
    data,
    "gcomp",
    exposure_formula = a ~ x1 + x2,
    outcome_formula = y ~ a + x1 + x2,
    n_boot = 100
  )
  expect_identical(S7::S7_class(res)@name, "eta_bias_result")
})

test_that("check_eta_bias() accepts a two-level factor exposure", {
  skip_on_cran()
  local_quiet()
  data <- sim_eta_good(n = 300, seed = 1)
  factor_data <- data
  factor_data$a <- factor(
    ifelse(data$a == 1, "treated", "control"),
    levels = c("control", "treated")
  )

  numeric_result <- fit_eta(data, "gcomp", n_boot = 50)
  factor_result <- fit_eta(factor_data, "gcomp", n_boot = 50)

  expect_identical(factor_result@exposure_type, "binary")
  # "control" maps to 0 and "treated" to 1, so the factor and numeric fits
  # face the same 0/1 coding and agree.
  expect_equal(bias_of(factor_result), bias_of(numeric_result))
})

test_that("check_eta_bias() rejects an unsupported covariate type", {
  local_quiet()
  data <- sim_eta_good(n = 60, seed = 1)
  data$bad <- as.list(seq_len(nrow(data)))
  expect_snapshot_abort(check_eta_bias(data, a, y, c(x1, bad), n_boot = 10))
})

test_that("check_eta_bias() handles a non-syntactic covariate name", {
  local_quiet()
  data <- withr::with_seed(1, {
    d <- data.frame(
      a = stats::rbinom(200, 1L, 0.5),
      y = stats::rnorm(200),
      x = stats::rnorm(200)
    )
    names(d)[3] <- "my var"
    d
  })
  res <- withr::with_seed(
    2024,
    check_eta_bias(data, a, y, `my var`, n_boot = 10)
  )
  expect_identical(S7::S7_class(res)@name, "eta_bias_result")
  expect_true(all(is.finite(res@results$bias)))
  expect_true(all(is.finite(res@results$mc_se)))
  expect_true(is.finite(res@truth))
})

test_that("check_eta_bias() handles non-syntactic exposure and outcome names", {
  local_quiet()
  data <- withr::with_seed(1, {
    d <- data.frame(
      a = stats::rbinom(200, 1L, 0.5),
      y = stats::rnorm(200),
      x = stats::rnorm(200)
    )
    names(d) <- c("my a", "my y", "x")
    d
  })
  res <- withr::with_seed(
    2024,
    check_eta_bias(data, `my a`, `my y`, x, n_boot = 10)
  )
  expect_identical(S7::S7_class(res)@name, "eta_bias_result")
  expect_true(all(is.finite(res@results$bias)))
  expect_true(all(is.finite(res@results$mc_se)))
  expect_true(is.finite(res@truth))
})

test_that("covariate names holding a backtick reach the model formulas intact", {
  skip_on_cran()
  local_quiet()
  withr::local_seed(1)
  n <- 200
  data <- data.frame(
    a = stats::rbinom(n, 1L, 0.5),
    y = stats::rnorm(n),
    `x\`1` = stats::rnorm(n),
    `g\`2` = factor(sample(c("p", "q"), n, replace = TRUE)),
    check.names = FALSE
  )
  # The factor covariate takes the formula path, where the default formulas are
  # built from the column names as text.
  res <- check_eta_bias(
    data,
    a,
    y,
    c(`x\`1`, `g\`2`),
    estimator = "gcomp",
    n_boot = 5
  )
  expect_true(is.finite(res@results$bias))

  # The default working model is built from the exposure's name as text too.
  data$`a\`0` <- stats::rnorm(n)
  continuous <- check_eta_bias(
    data,
    `a\`0`,
    y,
    c(`x\`1`, `g\`2`),
    estimator = "gcomp",
    exposure_type = "continuous",
    n_boot = 5
  )
  expect_true(is.finite(continuous@results$bias))
})

test_that("check_eta_bias() aborts on a non-0/1 binary outcome", {
  local_quiet()
  data <- sim_eta_good(n = 100, seed = 1)
  expect_error(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      outcome_type = "binary",
      n_boot = 10
    ),
    class = "positively_error"
  )
})

test_that("check_eta_bias() runs with a constant covariate", {
  skip_on_cran()
  local_quiet()
  data <- sim_eta_violation(n = 300, seed = 1)
  data$x3 <- 1

  matrix_path <- withr::with_seed(
    2024,
    check_eta_bias(data, a, y, c(x1, x2, x3), estimator = "aipw", n_boot = 50)
  )
  formula_path <- withr::with_seed(
    2024,
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2, x3),
      estimator = "aipw",
      exposure_formula = a ~ x1 + x2 + x3,
      outcome_formula = y ~ a + x1 + x2 + x3,
      n_boot = 50
    )
  )

  expect_identical(S7::S7_class(matrix_path)@name, "eta_bias_result")
  # An aliased constant covariate contributes nothing, so the default matrix
  # path and the explicit formula path agree. The tolerance absorbs the tiny
  # numerical differences between glm.fit and glm accumulated over the refits.
  expect_equal(bias_of(matrix_path), bias_of(formula_path), tolerance = 1e-2)
})

test_that("the matrix and formula paths agree tightly on an aliased design", {
  skip_on_cran()
  local_quiet()
  data <- sim_eta_violation(n = 300, seed = 1)
  data$x3 <- 1

  matrix_path <- withr::with_seed(
    2024,
    check_eta_bias(data, a, y, c(x1, x2, x3), estimator = "aipw", n_boot = 50)
  )
  formula_path <- withr::with_seed(
    2024,
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2, x3),
      estimator = "aipw",
      exposure_formula = a ~ x1 + x2 + x3,
      outcome_formula = y ~ a + x1 + x2 + x3,
      n_boot = 50
    )
  )

  # The constant covariate x3 is aliased against the intercept. The observed
  # G-computation estimate does not depend on how the aliased column is handled,
  # so truth already matches to machine precision. The bias does depend on it:
  # it inherits the residual standard deviation, which divides the residual sum
  # of squares by the residual degrees of freedom. The formula path uses
  # n - rank; the matrix path must match it rather than counting the aliased
  # column, or the two sigmas and therefore the two biases disagree.
  expect_equal(matrix_path@truth, formula_path@truth, tolerance = 1e-8)
  expect_equal(bias_of(matrix_path), bias_of(formula_path), tolerance = 1e-8)
})

test_that("check_eta_bias() accepts a factor covariate and returns finite estimates", {
  skip_on_cran()
  local_quiet()
  data <- sim_eta_factor(seed = 1)
  for (estimator in c("ipw", "gcomp", "aipw")) {
    res <- withr::with_seed(
      2024,
      check_eta_bias(
        data,
        exposure,
        y,
        c(x1, x2, region),
        estimator = estimator,
        n_boot = 50
      )
    )
    expect_identical(S7::S7_class(res)@name, "eta_bias_result")
    expect_true(is.finite(res@results$bias[[1]]))
    expect_true(is.finite(res@results$mc_se[[1]]))
    expect_true(is.finite(res@truth))
  }
})

test_that("the truncation sweep runs with a factor covariate present", {
  skip_on_cran()
  local_quiet()
  data <- sim_eta_factor(seed = 1)
  grid <- c(0, 0.05, 0.1)
  res <- withr::with_seed(
    2024,
    check_eta_bias(
      data,
      exposure,
      y,
      c(x1, x2, region),
      estimator = "ipw",
      truncation_grid = grid,
      n_boot = 50
    )
  )
  expect_identical(nrow(res@results), length(grid))
  expect_setequal(res@results$truncation_lower, grid)
  expect_true(all(is.finite(res@results$bias)))
  expect_length(res@boot_estimates, length(grid))
})

test_that("a rare factor level survives the bootstrap for every estimator", {
  local_quiet()
  data <- sim_eta_rare_level(seed = 2)
  for (estimator in c("gcomp", "ipw", "aipw")) {
    res <- withr::with_seed(
      9,
      check_eta_bias(
        data,
        a,
        y,
        c(x1, x2, region),
        estimator = estimator,
        n_boot = 50
      )
    )
    expect_true(is.finite(res@results$bias[[1]]))
    expect_true(is.finite(res@results$mc_se[[1]]))
    expect_true(is.finite(res@truth))
  }
})

test_that("the rare-level gcomp bootstrap pins a reference bias, mc_se, and truth", {
  local_quiet()
  # A numerical pin on the aliased-design refit path: the rare second level can
  # drop out of a resample, leaving a rank-deficient design whose aliased column
  # is zeroed. The reference values come from a live run under this exact seed
  # and must reproduce to machine precision.
  data <- sim_eta_rare_level(seed = 2)
  res <- withr::with_seed(
    9,
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2, region),
      estimator = "gcomp",
      n_boot = 50
    )
  )
  expect_equal(res@results$bias[[1]], 0.014950150587088373, tolerance = 1e-12)
  expect_equal(res@results$mc_se[[1]], 0.026229325116211968, tolerance = 1e-12)
  expect_equal(unname(res@truth), 0.91311162635432241, tolerance = 1e-12)
})

test_that("a rare character level survives the bootstrap for every estimator", {
  skip_on_cran()
  local_quiet()
  data <- sim_eta_rare_level(seed = 2, character = TRUE)
  for (estimator in c("gcomp", "ipw", "aipw")) {
    res <- withr::with_seed(
      9,
      check_eta_bias(
        data,
        a,
        y,
        c(x1, x2, region),
        estimator = estimator,
        n_boot = 50
      )
    )
    expect_true(is.finite(res@results$bias[[1]]))
    expect_true(is.finite(res@results$mc_se[[1]]))
    expect_true(is.finite(res@truth))
  }
})

test_that("a rare level survives the bootstrap under formula overrides", {
  skip_on_cran()
  local_quiet()
  data <- sim_eta_rare_level(seed = 2)
  for (estimator in c("gcomp", "ipw", "aipw")) {
    res <- withr::with_seed(
      9,
      check_eta_bias(
        data,
        a,
        y,
        c(x1, x2, region),
        estimator = estimator,
        exposure_formula = a ~ x1 + x2 + region,
        outcome_formula = y ~ a + x1 + x2 + region,
        n_boot = 50
      )
    )
    expect_true(is.finite(res@results$bias[[1]]))
    expect_true(is.finite(res@results$mc_se[[1]]))
    expect_true(is.finite(res@truth))
  }
})

test_that("a balanced character covariate returns finite estimates", {
  skip_on_cran()
  local_quiet()
  data <- sim_eta_character(seed = 1)
  for (estimator in c("gcomp", "ipw", "aipw")) {
    res <- withr::with_seed(
      2024,
      check_eta_bias(
        data,
        a,
        y,
        c(x1, x2, region),
        estimator = estimator,
        n_boot = 50
      )
    )
    expect_true(is.finite(res@results$bias[[1]]))
    expect_true(is.finite(res@results$mc_se[[1]]))
    expect_true(is.finite(res@truth))
  }
})

test_that("the numeric matrix path is unchanged under a fixed seed (regression)", {
  local_quiet()
  data <- sim_eta_violation(n = 400, seed = 1)
  res <- withr::with_seed(
    2024,
    check_eta_bias(data, a, y, c(x1, x2), estimator = "ipw", n_boot = 100)
  )
  # Baseline captured from the implementation before factor covariates were
  # supported. Numeric covariates still take the matrix path untouched, so it
  # reproduces these values exactly.
  expect_equal(bias_of(res), 0.17472955288621894)
  expect_equal(mc_se_of(res), 0.05203235693919487)
  expect_equal(unname(res@truth), 1.0636370442788932)
  expect_equal(res@results$boot_mean[[1]], 1.2383665971651121)
})

# ---- Detected outcome type -------------------------------------------------

test_that("resolve_outcome_type() reads a 0/1 outcome as binary", {
  expect_identical(resolve_outcome_type("auto", c(0, 1, 0)), "binary")
  # Two values are not enough on their own: the pair has to be 0 and 1, since
  # the bootstrap outcome draw past detection is a Bernoulli one.
  expect_identical(resolve_outcome_type("auto", c(1, 2)), "continuous")
  expect_identical(resolve_outcome_type("auto", c(0, 1, 0.5)), "continuous")
  # A constant 0/1 column holds one distinct value rather than two, so it falls
  # to the continuous branch and its outcome model is the linear one.
  expect_identical(resolve_outcome_type("auto", c(0, 0)), "continuous")
})

test_that("a detected binary outcome reproduces the declared path exactly", {
  local_quiet()
  data <- sim_eta_binary_outcome(n = 300, seed = 1)
  auto <- fit_eta(data, "ipw", n_boot = 50)
  declared <- fit_eta(data, "ipw", outcome_type = "binary", n_boot = 50)

  # Both calls run under the same seed. The bootstrap outcome is a Bernoulli
  # draw on the binary path and normal error on the continuous one, so the two
  # runs agree draw for draw only if detection sent the default call down the
  # binary branch.
  expect_identical(declared@results, auto@results)
  expect_identical(declared@boot_estimates, auto@boot_estimates)
})

# ---- Declared exposure type ------------------------------------------------

test_that("a declared binary type reproduces the auto path exactly", {
  local_quiet()
  data <- sim_eta_good(n = 300, seed = 1)
  auto <- fit_eta(data, "ipw", n_boot = 50)
  declared <- fit_eta(data, "ipw", exposure_type = "binary", n_boot = 50)

  # Both calls run under the same seed, and on a genuinely binary exposure the
  # declaration can only agree with detection, so the bootstrap draws and every
  # summary built from them must match, not merely the fact that both returned.
  expect_identical(declared@exposure_type, auto@exposure_type)
  expect_identical(declared@results, auto@results)
  expect_identical(declared@truth, auto@truth)
  expect_identical(declared@boot_estimates, auto@boot_estimates)
})

test_that("check_eta_bias() announces the detected type and no declared one", {
  withr::local_options(positively.quiet = FALSE)
  data <- sim_eta_good(n = 300, seed = 1)

  # Two supported types make the reading worth reporting: the announcement names
  # which of the two branches detection sent the call down. A declared type is
  # the caller's own statement read back, so it is not announced.
  expect_message(fit_eta(data, "gcomp", n_boot = 10), "as binary")
  expect_no_message(
    fit_eta(data, "gcomp", exposure_type = "binary", n_boot = 10)
  )
  expect_no_message(
    fit_eta(data, "gcomp", exposure_type = "categorical", n_boot = 10)
  )
})

test_that("a declared binary type aborts on a three-level exposure", {
  local_quiet()
  data <- sim_eta_good(n = 120, seed = 1)
  data$a <- factor(rep(c("a", "b", "c"), length.out = nrow(data)))

  err <- expect_error(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      exposure_type = "binary",
      n_boot = 10
    ),
    class = "positively_exposure_type_error"
  )
  expect_match(conditionMessage(err), "two distinct values", fixed = TRUE)
})

test_that("a constant exposure aborts on both the auto and declared paths", {
  local_quiet()
  data <- sim_eta_good(n = 120, seed = 1)
  data$a <- factor(rep("a", nrow(data)))

  # A one-level factor is not two distinct values, yet detection reads it as
  # binary, so detection alone can never reject it. The factor coding in
  # eta_spec() maps the single level to 0, leaving a treatment mechanism with no
  # treated arm and estimates that are degenerate rather than informative. Only
  # the structural requirement of the resolved type rules this out, and it rules
  # it out whether the type was declared or inferred. A categorical exposure
  # requires nothing structurally, so it is the level count that rejects it
  # there.
  expect_identical(detect_exposure_type(data$a), "binary")

  expect_error(
    check_eta_bias(data, a, y, c(x1, x2), n_boot = 10),
    class = "positively_exposure_type_error"
  )
  expect_error(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      exposure_type = "binary",
      n_boot = 10
    ),
    class = "positively_exposure_type_error"
  )
  expect_error(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      exposure_type = "categorical",
      n_boot = 10
    ),
    class = "positively_exposure_type_error"
  )
})

test_that("check_eta_bias() rejects a type outside its supported menu", {
  local_quiet()
  data <- sim_eta_good(n = 80, seed = 1)
  err <- expect_error(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      exposure_type = "ordinal",
      n_boot = 10
    ),
    class = "positively_args_error"
  )
  expect_match(
    conditionMessage(err),
    '`exposure_type` must be one of "auto", "binary", "categorical", or "continuous", not "ordinal".',
    fixed = TRUE
  )
})

# ---- Degenerate bootstrap draws -------------------------------------------

test_that("non-finite bootstrap draws are dropped with a classed warning", {
  local_quiet()
  # A severe practical violation at small n drives some inverse-probability
  # refits to a zero weight sum, so a handful of bootstrap draws are non-finite.
  data <- withr::with_seed(4, {
    n <- 25
    x1 <- stats::rnorm(n)
    a <- stats::rbinom(n, 1L, stats::plogis(2 + 2 * x1))
    y <- a + x1 + stats::rnorm(n)
    tibble::tibble(a = a, y = y, x1 = x1)
  })

  expect_warning(
    res <- withr::with_seed(
      1,
      check_eta_bias(data, a, y, x1, estimator = "ipw", n_boot = 50)
    ),
    class = "positively_degenerate_boot_warning"
  )

  # The summaries recover to finite values once the non-finite draws are dropped.
  expect_true(is.finite(res@results$bias[[1]]))
  expect_true(is.finite(res@results$mc_se[[1]]))
  expect_true(is.finite(res@results$boot_mean[[1]]))
  # Two of the fifty draws are non-finite, so forty-eight are retained.
  expect_length(res@boot_estimates[[1]], 48L)
})

test_that("the degenerate bootstrap warning wording is stable", {
  local_quiet()
  # The same severe practical violation the class-only test above uses. This
  # snapshot pins the exact warning wording so that the count of dropped draws
  # is reported in terms that stay meaningful across truncation levels, rather
  # than as the single per-level maximum.
  data <- withr::with_seed(4, {
    n <- 25
    x1 <- stats::rnorm(n)
    a <- stats::rbinom(n, 1L, stats::plogis(2 + 2 * x1))
    y <- a + x1 + stats::rnorm(n)
    tibble::tibble(a = a, y = y, x1 = x1)
  })
  withr::local_options(warn = 0)
  expect_snapshot(
    res <- withr::with_seed(
      1,
      check_eta_bias(data, a, y, x1, estimator = "ipw", n_boot = 50)
    )
  )
})

test_that("a healthy run keeps every bootstrap draw and warns for none", {
  local_quiet()
  data <- sim_eta_good(n = 300, seed = 1)
  res <- expect_no_condition(
    fit_eta(data, "ipw", n_boot = 50),
    class = "positively_degenerate_boot_warning"
  )
  expect_length(res@boot_estimates[[1]], 50L)
  expect_true(is.finite(bias_of(res)))
})

# ---- Result class and properties ------------------------------------------

test_that("check_eta_bias() returns an eta_bias_result diagnostic", {
  local_quiet()
  data <- sim_eta_good(n = 300, seed = 1)
  res <- fit_eta(data, "ipw", n_boot = 50)

  expect_true(S7::S7_inherits(res, positivity_diagnostic))
  expect_identical(S7::S7_class(res)@name, "eta_bias_result")
  expect_identical(res@exposure_type, "binary")
  expect_identical(res@n, 300L)
})

test_that("eta_bias_result carries the estimator, truth, and boot properties", {
  local_quiet()
  data <- sim_eta_good(n = 300, seed = 1)
  res <- fit_eta(data, "aipw", n_boot = 50)

  expect_identical(res@estimator, "aipw")
  expect_type(res@truth, "double")
  expect_length(res@truth, 1)
  expect_type(res@boot_estimates, "list")
  # A single run holds one truncation level, so one bootstrap-estimate vector.
  expect_length(res@boot_estimates, 1)
  expect_length(res@boot_estimates[[1]], 50)
  expect_type(res@boot_estimates[[1]], "double")
})

test_that("eta_bias_result has the fixed results columns", {
  local_quiet()
  data <- sim_eta_good(n = 300, seed = 1)
  res <- fit_eta(data, "ipw", n_boot = 50)

  expect_s3_class(res@results, "tbl_df")
  # The order is pinned, not the set: the dimension column leads whatever the
  # exposure type, so a binary run reads the same way a categorical one does.
  expect_identical(
    names(res@results),
    c(
      "term",
      "truncation_lower",
      "truncation_upper",
      "bias",
      "mc_se",
      "boot_mean",
      "boot_sd",
      "bias_to_sd"
    )
  )
  expect_false("low_support" %in% names(res@results))
})

test_that("each row reads its bias against the bootstrap standard deviation", {
  local_quiet()
  data <- sim_eta_violation(n = 300, seed = 1)
  res <- fit_eta(data, "ipw", truncation_grid = c(0, 0.05, 0.1), n_boot = 50)
  results <- res@results

  # The bootstrap standard deviation is the spread of the estimator under the
  # fitted mechanism, the standard error Petersen et al. read the bias against,
  # and unlike the Monte Carlo error it does not shrink as n_boot grows.
  spread <- vapply(res@boot_estimates, stats::sd, numeric(1))
  expect_equal(results$boot_sd, spread)
  expect_equal(results$bias_to_sd, results$bias / spread)
  expect_equal(
    results$mc_se,
    results$boot_sd / sqrt(lengths(res@boot_estimates))
  )
})

test_that("the estimand term names the contrast and keys the truth", {
  local_quiet()
  data <- sim_eta_good(n = 300, seed = 1)
  res <- fit_eta(data, "ipw", n_boot = 50)

  # A binary exposure has one contrast, so the term names both levels and the
  # truth carries that one name.
  expect_identical(res@results$term, "1 - 0")
  expect_identical(names(res@truth), "1 - 0")
  expect_length(res@truth, 1L)
})

# ---- Class validator ------------------------------------------------------

test_that("eta_bias_result accepts a minimal well-formed result", {
  res <- make_eta_bias_result()

  expect_identical(res@estimator, "ipw")
  expect_identical(nrow(res@results), 1L)
  expect_length(res@boot_estimates, 1L)
})

test_that("eta_bias_result rejects a non-scalar estimator", {
  expect_error(
    make_eta_bias_result(estimator = c("ipw", "gcomp")),
    regexp = "@estimator"
  )
})

test_that("eta_bias_result rejects results with no term column", {
  no_term <- eta_bias_stub_results()
  no_term$term <- NULL

  # The term count is read off that column, so a schema missing it reports the
  # column rather than a truth length that disagrees with a count of zero.
  expect_error(
    make_eta_bias_result(results = no_term),
    regexp = "@results must carry a term column"
  )
})

test_that("eta_bias_result rejects a truth that misses a term", {
  two_terms <- eta_bias_stub_results(term = c("b - a", "c - a"))

  expect_error(
    make_eta_bias_result(results = two_terms),
    regexp = "@truth"
  )
})

test_that("eta_bias_result rejects boot_estimates that miss a row", {
  # A two-level sweep of one term is two rows, so a single bootstrap-estimate
  # vector leaves one of them with none.
  sweep <- eta_bias_stub_results(truncation_lower = c(0, 0.05))

  expect_error(
    make_eta_bias_result(results = sweep),
    regexp = "@boot_estimates"
  )
})

# ---- Results shape (single run versus truncation grid) --------------------

test_that("a single run yields one row spanning the full weight range", {
  local_quiet()
  data <- sim_eta_good(n = 300, seed = 1)
  res <- fit_eta(data, "ipw", n_boot = 50)

  expect_identical(nrow(res@results), 1L)
  # No truncation means the retained range is the whole unit interval, and the
  # bounds obey the sweep relation upper = 1 - lower.
  expect_equal(res@results$truncation_lower, 0)
  expect_equal(res@results$truncation_upper, 1)
})

test_that("an explicit truncation bound is reported verbatim in one row", {
  local_quiet()
  data <- sim_eta_violation(n = 400, seed = 1)
  res <- fit_eta(data, "ipw", truncation = c(0.05, 0.95), n_boot = 50)

  expect_identical(nrow(res@results), 1L)
  expect_equal(res@results$truncation_lower, 0.05)
  expect_equal(res@results$truncation_upper, 0.95)
})

test_that("a truncation grid yields one row per lower bound with upper = 1 - lower", {
  local_quiet()
  data <- sim_eta_violation(n = 500, seed = 1)
  grid <- c(0, 0.025, 0.05, 0.1)
  res <- fit_eta(data, "ipw", truncation_grid = grid, n_boot = 100)

  expect_identical(nrow(res@results), length(grid))
  expect_setequal(res@results$truncation_lower, grid)
  expect_equal(
    res@results$truncation_upper,
    1 - res@results$truncation_lower
  )
  # One bootstrap-estimate vector per swept level.
  expect_length(res@boot_estimates, length(grid))
  expect_true(all(lengths(res@boot_estimates) == 100))
})

# ---- Probability truncation -----------------------------------------------

test_that("truncation past two levels clamps below and renormalizes", {
  gmat <- rbind(
    c(0.05, 0.15, 0.80),
    c(0.02, 0.03, 0.95)
  )
  # A missing upper bound is what a run past two levels supplies, so a finite
  # result is itself the proof that the upper bound goes unused.
  bounded <- truncate_probabilities(gmat, 0.1, NA_real_)

  first <- c(0.1, 0.15, 0.80)
  second <- c(0.1, 0.1, 0.95)
  expect_equal(
    bounded,
    rbind(first / sum(first), second / sum(second))
  )
  expect_type(bounded, "double")
  expect_equal(rowSums(bounded), c(1, 1))
})

test_that("a row already above the bound survives truncation unchanged", {
  gmat <- rbind(
    c(0.2, 0.3, 0.5),
    c(0.1, 0.4, 0.5)
  )
  # Every entry is at or above the bound, so the clamp is inert and the row
  # already sums to one, leaving the renormalization inert too.
  expect_equal(truncate_probabilities(gmat, 0.1, NA_real_), gmat)
})

test_that("the truncation grid ceiling is 1 over the level count", {
  # Two levels give the familiar `[0, 0.5)`; three give `[0, 1/3)`. The
  # acceptance set is exact at the ceiling, so a bound a hair below it is
  # admitted while the ceiling itself is not.
  expect_error(
    validate_truncation_grid(0.5, k = 2),
    class = "positively_range_error"
  )
  expect_identical(validate_truncation_grid(c(0, 0.4999), k = 2), c(0, 0.4999))

  expect_error(
    validate_truncation_grid(1 / 3, k = 3),
    class = "positively_range_error"
  )
  expect_identical(validate_truncation_grid(c(0, 0.333), k = 3), c(0, 0.333))
})

test_that("the continuous truncation grid ceiling is one", {
  # A continuous exposure has no simplex and no levels, so a grid point is the
  # upper-tail probability above the cap on the stabilized weight and the
  # ceiling is one rather than 1/k. A level of 0.999 clears every discrete
  # ceiling, so admitting it holds the ceiling to the exposure type rather than
  # to `k`. The acceptance set is exact at the ceiling, so the ceiling itself is
  # refused: a level of one would cap every weight at the smallest one
  # observed.
  expect_identical(
    validate_truncation_grid(0.999, exposure_type = "continuous"),
    0.999
  )
  expect_error(
    validate_truncation_grid(1, exposure_type = "continuous"),
    class = "positively_range_error"
  )
  expect_error(
    validate_truncation_grid(1.5, exposure_type = "continuous"),
    class = "positively_range_error"
  )
  # The floor is shared with the discrete branch, since a negative number names
  # no quantile.
  expect_error(
    validate_truncation_grid(-0.1, exposure_type = "continuous"),
    class = "positively_range_error"
  )
})

test_that("the continuous truncation grid messages are stable", {
  local_quiet()
  data <- sim_eta_continuous(n = 100, seed = 1)

  # Both messages call a grid point an upper-tail probability, where the
  # discrete wording calls it a lower bound, so a message that drifts onto the
  # other branch's phrasing shows up here.
  expect_snapshot_abort(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      truncation_grid = c(0.1, 1.5),
      n_boot = 10
    ),
    class = "positively_range_error"
  )
  expect_snapshot_abort(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      truncation_grid = numeric(0),
      n_boot = 10
    ),
    class = "positively_empty_error"
  )
})

# ---- Oracles against propensity -------------------------------------------
# The bootstrap loop cannot afford a call into propensity per draw, so it
# spells the truncation rule and the weight formula out itself. These blocks
# hold both spellings to the package they mirror.

test_that("simplex truncation matches propensity::ps_trunc()", {
  skip_if_not_installed("propensity")
  gmat <- rbind(
    c(0.02, 0.18, 0.80),
    c(0.30, 0.35, 0.35),
    c(0.05, 0.05, 0.90)
  )
  colnames(gmat) <- c("a", "b", "c")
  exposure <- factor(colnames(gmat), levels = colnames(gmat))

  oracle <- propensity::ps_trunc(
    gmat,
    .exposure = exposure,
    method = "ps",
    lower = 0.1
  )
  # ps_trunc() records no upper bound for a matrix, which is the property the
  # categorical results carry through as a missing `truncation_upper`.
  expect_identical(attr(oracle, "ps_trunc_meta")$upper_bound, NA_real_)

  expected <- matrix(
    as.numeric(oracle),
    nrow = nrow(gmat),
    ncol = ncol(gmat),
    dimnames = dimnames(gmat)
  )
  expect_equal(truncate_probabilities(gmat, 0.1, NA_real_), expected)
})

test_that("the categorical estimator weights match propensity::wt_ate()", {
  skip_if_not_installed("propensity")
  withr::local_seed(7)
  n <- 40
  level_labels <- c("a", "b", "c")
  gmat <- matrix(stats::runif(n * 3), n, 3)
  gmat <- gmat / rowSums(gmat)
  colnames(gmat) <- level_labels
  exposure <- factor(
    sample(level_labels, n, replace = TRUE),
    levels = level_labels
  )
  y <- stats::rnorm(n)
  # G-computation plays no part in the Hajek estimate, so the outcome
  # predictions are free to be anything.
  qmat <- matrix(0, n, 3)

  weights <- as.numeric(propensity::wt_ate(
    gmat,
    exposure,
    exposure_type = "categorical"
  ))
  spec <- eta_spec(exposure, "categorical")

  # The per-level weight is 1{A = k} / g_k, which is the ATE weight on the rows
  # holding level k and zero elsewhere.
  for (level in seq_along(level_labels)) {
    internal <- (spec$a == spec$grid[[level]]) / gmat[, level]
    expect_equal(
      internal,
      ifelse(exposure == level_labels[[level]], weights, 0)
    )
  }

  # The contrast the estimator forms from those weights is the same difference
  # of weighted means built from wt_ate() directly.
  hajek <- vapply(
    level_labels,
    function(label) {
      keep <- exposure == label
      sum(weights[keep] * y[keep]) / sum(weights[keep])
    },
    numeric(1)
  )
  expect_equal(
    eta_estimate("ipw", spec$a, y, gmat, qmat, spec),
    c(
      "b - a" = hajek[["b"]] - hajek[["a"]],
      "c - a" = hajek[["c"]] - hajek[["a"]]
    )
  )
})

# ---- Statistical behavior -------------------------------------------------

test_that("good overlap leaves every estimator near zero", {
  skip_on_cran()
  local_quiet()
  data <- sim_eta_good(n = 1000, seed = 1)
  for (estimator in c("ipw", "gcomp", "aipw")) {
    res <- fit_eta(data, estimator, n_boot = 200)
    expect_lt(abs(bias_of(res)), 0.05)
  }
})

test_that("under violation gcomp stays near zero and ipw is large", {
  local_quiet()
  data <- sim_eta_violation(n = 1000, seed = 1)
  ipw <- fit_eta(data, "ipw", n_boot = 500)
  gcomp <- fit_eta(data, "gcomp", n_boot = 200)
  aipw <- fit_eta(data, "aipw", n_boot = 200)

  # gcomp is the most robust invariant, since truth is its own point estimate;
  # its residual bias is Monte Carlo noise.
  expect_lt(abs(bias_of(gcomp)), 3 * mc_se_of(gcomp))
  expect_lt(abs(bias_of(gcomp)), 0.03)

  # ipw carries substantial, clearly non-null bias. The multiple is 3 rather
  # than 5, and this fit uses n_boot = 500: for this DGP the expected
  # bias-to-mc_se ratio at n_boot = 200 is about 4, so a 5-multiple holds only
  # for lucky seeds. At n_boot = 500 the expected ratio is about 6.3 with an
  # across-seed spread near 1, leaving a wide margin for RNG and refactor
  # changes.
  expect_gt(bias_of(ipw), 0.05)
  expect_gt(bias_of(ipw), 3 * mc_se_of(ipw))

  # ipw dominates both consistent estimators by a wide margin.
  expect_gt(abs(bias_of(ipw)), 3 * abs(bias_of(aipw)))
  expect_gt(abs(bias_of(ipw)), 3 * abs(bias_of(gcomp)))

  # The doubly robust estimator stays near zero, though looser than gcomp
  # because of its larger across-sample spread.
  expect_lt(abs(bias_of(aipw)), 0.05)
})

test_that("truncation tightens ipw bias upward and its spread downward", {
  skip_on_cran()
  local_quiet()
  data <- sim_eta_violation(n = 1000, seed = 1)
  grid <- c(0, 0.025, 0.05, 0.1)
  res <- fit_eta(data, "ipw", truncation_grid = grid, n_boot = 200)

  ord <- order(res@results$truncation_lower)
  bias <- res@results$bias[ord]
  boot_sd <- vapply(res@boot_estimates[ord], stats::sd, numeric(1))

  expect_true(all(diff(abs(bias)) > 0))
  expect_true(all(diff(boot_sd) < 0))

  # mc_se is boot_sd / sqrt(n_boot); the two recoveries of boot_sd must agree.
  expect_equal(res@results$mc_se[ord] * sqrt(200), boot_sd)
})

test_that("gcomp bias is flat across the truncation grid (internal consistency)", {
  skip_on_cran()
  local_quiet()
  data <- sim_eta_violation(n = 1000, seed = 1)
  grid <- c(0, 0.025, 0.05, 0.1)
  res <- fit_eta(data, "gcomp", truncation_grid = grid, n_boot = 100)

  # G-computation uses no propensity, so truncating weights cannot move it.
  expect_equal(diff(res@results$bias), rep(0, length(grid) - 1))
})

test_that("ipw bias grows with violation severity", {
  skip_on_cran()
  local_quiet()
  bias_null <- bias_of(fit_eta(
    sim_eta_good(n = 1000, seed = 1),
    "ipw",
    n_boot = 100
  ))
  bias_moderate <- bias_of(fit_eta(
    sim_eta_violation(n = 1000, steepness = 2, seed = 1),
    "ipw",
    n_boot = 100
  ))
  bias_severe <- bias_of(fit_eta(
    sim_eta_violation(n = 1000, steepness = 3.5, seed = 1),
    "ipw",
    n_boot = 100
  ))

  expect_true(bias_null < bias_moderate)
  expect_true(bias_moderate < bias_severe)
})

test_that("Monte Carlo error scales as one over root n_boot", {
  skip_on_cran()
  local_quiet()
  data <- sim_eta_violation(n = 1000, seed = 1)
  mc_100 <- mc_se_of(fit_eta(data, "ipw", n_boot = 100))
  mc_400 <- mc_se_of(fit_eta(data, "ipw", n_boot = 400))

  expect_lt(mc_400, mc_100)
  ratio <- mc_400 / mc_100
  # Expected ratio is sqrt(100 / 400) = 0.5, allowed a 25 percent band.
  expect_gt(ratio, 0.375)
  expect_lt(ratio, 0.625)
})

test_that("binary outcomes run and preserve the estimator ordering", {
  skip_on_cran()
  local_quiet()
  data <- sim_eta_binary_outcome(n = 1000, seed = 1)
  ipw <- fit_eta(data, "ipw", outcome_type = "binary", n_boot = 200)
  gcomp <- fit_eta(data, "gcomp", outcome_type = "binary", n_boot = 200)
  aipw <- fit_eta(data, "aipw", outcome_type = "binary", n_boot = 200)

  expect_gt(abs(bias_of(ipw)), abs(bias_of(aipw)))
  expect_gt(abs(bias_of(aipw)), abs(bias_of(gcomp)))
  expect_lt(abs(bias_of(gcomp)), 0.02)
})

test_that("truth is a scalar equal to the gcomp estimate near tau", {
  skip_on_cran()
  local_quiet()
  data <- sim_eta_violation(n = 1000, tau = 1, seed = 1)
  ipw <- fit_eta(data, "ipw", n_boot = 100)
  gcomp <- fit_eta(data, "gcomp", n_boot = 100)

  # truth depends on the outcome model only, so it is identical across
  # estimators and constant across truncation levels of one run.
  expect_equal(ipw@truth, gcomp@truth)

  swept <- fit_eta(
    data,
    "ipw",
    truncation_grid = c(0, 0.1),
    n_boot = 100
  )
  expect_length(swept@truth, 1)

  # A correctly specified linear outcome model with effect tau = 1 recovers it.
  expect_equal(unname(gcomp@truth), 1, tolerance = 0.15)
})

test_that("normal and empirical error_dist models agree under violation", {
  skip_on_cran()
  local_quiet()
  data <- sim_eta_violation(n = 1000, seed = 1)
  normal <- fit_eta(data, "ipw", error_dist = "normal", n_boot = 200)
  empirical <- fit_eta(data, "ipw", error_dist = "empirical", n_boot = 200)

  expect_gt(bias_of(normal), 0.05)
  expect_gt(bias_of(empirical), 0.05)
  expect_lt(abs(bias_of(normal) - bias_of(empirical)), 0.15)
})

# ---- tidy() and glance() --------------------------------------------------

test_that("tidy() returns the results tibble", {
  local_quiet()
  data <- sim_eta_good(n = 300, seed = 1)
  res <- fit_eta(data, "ipw", n_boot = 50)

  expect_identical(generics::tidy(res), res@results)
})

test_that("glance() reports the bias and its Monte Carlo error at one level", {
  local_quiet()
  data <- sim_eta_good(n = 300, seed = 1)
  res <- fit_eta(data, "ipw", n_boot = 50)
  glanced <- generics::glance(res)

  expect_s3_class(glanced, "tbl_df")
  expect_identical(nrow(glanced), 1L)
  expect_setequal(
    names(glanced),
    c(
      "n",
      "estimator",
      "n_boot",
      "truth",
      "bias",
      "mc_se",
      "boot_sd",
      "bias_to_sd"
    )
  )

  expect_identical(glanced$n, 300L)
  expect_identical(glanced$estimator, "ipw")
  expect_identical(glanced$n_boot, 50L)
  expect_identical(glanced$truth, unname(res@truth))

  # ETA.Bias is the mean bootstrap estimate less the truth and its Monte Carlo
  # error is the standard error of those same draws, so both follow from the
  # retained draws on @boot_estimates without going through @results.
  draws <- res@boot_estimates[[1]]
  expect_equal(glanced$bias, mean(draws) - unname(res@truth))
  expect_equal(glanced$mc_se, stats::sd(draws) / sqrt(length(draws)))
  expect_equal(glanced$boot_sd, stats::sd(draws))
  expect_equal(
    glanced$bias_to_sd,
    (mean(draws) - unname(res@truth)) / stats::sd(draws)
  )
})

test_that("glance() reports the bias range across a truncation sweep", {
  local_quiet()
  data <- sim_eta_good(n = 300, seed = 1)
  res <- fit_eta(data, "ipw", truncation_grid = c(0, 0.05, 0.1), n_boot = 50)
  glanced <- generics::glance(res)

  expect_identical(nrow(glanced), 1L)
  expect_setequal(
    names(glanced),
    c("n", "estimator", "n_boot", "truth", "n_levels", "bias_min", "bias_max")
  )

  # A sweep has one bias per truncation level, so there is no single bias to
  # report and no single Monte Carlo error, spread, or ratio beside it.
  expect_false("bias" %in% names(glanced))
  expect_false("mc_se" %in% names(glanced))
  expect_false("boot_sd" %in% names(glanced))
  expect_false("bias_to_sd" %in% names(glanced))

  expect_identical(glanced$n_levels, 3L)
  expect_identical(glanced$truth, unname(res@truth))

  per_level <- vapply(res@boot_estimates, mean, numeric(1)) - res@truth
  expect_equal(glanced$bias_min, min(per_level))
  expect_equal(glanced$bias_max, max(per_level))
})

test_that("summary() reports the bias and its Monte Carlo error", {
  local_quiet()
  data <- sim_eta_good(n = 300, seed = 1)
  res <- fit_eta(data, "ipw", n_boot = 50)
  summarized <- summary(res)

  # The estimator name is a character statistic and the bootstrap draw count is
  # a setting, so neither takes a row. The truth is a quantity the run computed
  # rather than a setting the caller chose, so it does, and so do the bootstrap
  # standard deviation and the bias read against it.
  expect_identical(
    summarized$statistic,
    c("truth", "bias", "mc_se", "boot_sd", "bias_to_sd")
  )
  expect_type(summarized$value, "double")
  expect_identical(
    summarized$value,
    c(
      unname(res@truth),
      bias_of(res),
      mc_se_of(res),
      res@results$boot_sd,
      res@results$bias_to_sd
    )
  )

  # ETA.Bias is read against no cut. Its own reference point, the truth, is a
  # row of its own rather than a threshold beside the bias, because the bias is
  # already the signed distance between the two. The ratio to the bootstrap
  # standard deviation is a reading Petersen et al. leave to judgment rather
  # than compare against a fixed number, so it has no cut either.
  expect_true(all(is.na(summarized$threshold)))
})

test_that("summary() follows the sweep's glance() shape", {
  local_quiet()
  data <- sim_eta_good(n = 300, seed = 1)
  res <- fit_eta(data, "ipw", truncation_grid = c(0, 0.05, 0.1), n_boot = 50)
  summarized <- summary(res)

  # A sweep reports a range in place of a single bias, so summary() states
  # whatever this run's glance() computed rather than a fixed statistic set.
  expect_identical(
    summarized$statistic,
    c("truth", "n_levels", "bias_min", "bias_max")
  )
  expect_identical(
    summarized$value,
    c(unname(res@truth), 3, min(res@results$bias), max(res@results$bias))
  )
  expect_true(all(is.na(summarized$threshold)))
})

# ---- Autoplot contract ----------------------------------------------------

test_that("autoplot() returns a ggplot for each type", {
  skip_on_cran()
  local_quiet()
  data <- sim_eta_violation(n = 500, seed = 1)
  single <- fit_eta(data, "ipw", n_boot = 100)
  swept <- fit_eta(
    data,
    "ipw",
    truncation_grid = c(0, 0.025, 0.05, 0.1),
    n_boot = 100
  )

  expect_s3_class(ggplot2::autoplot(single, type = "bootstrap"), "ggplot")
  expect_s3_class(ggplot2::autoplot(swept, type = "sweep"), "ggplot")
})

test_that("autoplot() rejects an unknown type as a classed error", {
  local_quiet()
  data <- sim_eta_violation(n = 500, seed = 1)
  res <- fit_eta(data, "ipw", n_boot = 10)

  # A view name is chosen from a fixed menu like any other argument, and the
  # call rendering a figure does not make its failure a lesser one.
  expect_error(
    ggplot2::autoplot(res, type = "bogus"),
    class = "positively_args_error"
  )
})

test_that("the bootstrap view draws in the stock geom_histogram appearance", {
  # The bars stand for counts and nothing else, so they carry the fill and the
  # outline ggplot2 gives a histogram rather than a pair of their own.
  res <- make_eta_bias_result()

  bars <- histogram_bars(ggplot2::autoplot(res, type = "bootstrap"))
  stock <- stock_histogram_aes()
  expect_identical(unique(bars$fill), stock$fill)
  expect_identical(unique(bars$colour), stock$colour)
})

test_that("the bootstrap view marks its truth with a dashed line", {
  # The line is a reference rather than a reading, and the dash is what tells a
  # reader so.
  res <- make_eta_bias_result()

  plot <- ggplot2::autoplot(res, type = "bootstrap")
  expect_identical(unique(built_layer(plot, "xintercept")$linetype), "dashed")
})

test_that("a one-term sweep keeps its gray band and its dashed zero line", {
  # One term needs no key to tell terms apart, so the band is neutral rather
  # than a fill a legend would have to name, and the line at zero is a reference
  # rather than a reading.
  res <- make_eta_bias_result(
    results = eta_bias_stub_results(truncation_lower = c(0, 0.05, 0.1)),
    boot_estimates = rep(list(c(0.3, 0.5)), 3)
  )

  plot <- ggplot2::autoplot(res, type = "sweep")
  expect_identical(unique(built_layer(plot, "ymax")$fill), "grey80")
  expect_identical(unique(built_layer(plot, "yintercept")$linetype), "dashed")
})

test_that("ETA bias autoplot views render as expected", {
  local_quiet()
  announce_doppelganger(
    "ETA bias bootstrap distribution",
    "ETA bias truncation sweep"
  )
  skip_on_cran()
  data <- sim_eta_violation(n = 500, seed = 1)
  single <- fit_eta(data, "ipw", n_boot = 100)
  swept <- fit_eta(
    data,
    "ipw",
    truncation_grid = c(0, 0.025, 0.05, 0.1),
    n_boot = 100
  )

  expect_doppelganger(
    "ETA bias bootstrap distribution",
    ggplot2::autoplot(single, type = "bootstrap")
  )
  expect_doppelganger(
    "ETA bias truncation sweep",
    ggplot2::autoplot(swept, type = "sweep")
  )
})

test_that("plot() draws the view and returns the result invisibly", {
  skip_on_cran()
  local_quiet()
  local_null_device()
  data <- sim_eta_violation(n = 500, seed = 1)
  swept <- fit_eta(
    data,
    "ipw",
    truncation_grid = c(0, 0.025, 0.05, 0.1),
    n_boot = 100
  )
  # The type argument reaches the plot method through the dots.
  expect_identical(plot(swept, type = "sweep"), swept)
})

test_that("the sweep view aborts on a single-run result", {
  local_quiet()
  data <- sim_eta_violation(n = 500, seed = 1)
  single <- fit_eta(data, "ipw", n_boot = 50)
  expect_snapshot_abort(
    ggplot2::autoplot(single, type = "sweep"),
    class = "positively_sweep_absent_error"
  )
})

# ---- Print method ---------------------------------------------------------

# The span a sweep reports: each end of the bias range beside the ratio read at
# the same row.
eta_span_text <- function(rows) {
  low <- which.min(rows$bias)
  high <- which.max(rows$bias)
  paste0(
    round(rows$bias[[low]], 3),
    " (",
    round(rows$bias_to_sd[[low]], 2),
    " bootstrap SDs) to ",
    round(rows$bias[[high]], 3),
    " (",
    round(rows$bias_to_sd[[high]], 2),
    " bootstrap SDs)"
  )
}

test_that("print() reads the bias against the bootstrap standard deviation", {
  skip_on_cran()
  local_quiet()
  data <- sim_eta_violation(n = 400, seed = 1)
  single <- fit_eta(data, "ipw", n_boot = 50)
  swept <- fit_eta(data, "ipw", truncation_grid = c(0, 0.05, 0.1), n_boot = 50)

  # The Monte Carlo error says how well the bias was measured and the ratio says
  # how large it is beside the estimator's own spread, so a single reading
  # states both and a sweep states each end of its bias span with the ratio of
  # the level that end was read at.
  ratio <- round(single@results$bias_to_sd, 2)
  expect_match(
    printed_text(single),
    paste0(ratio, " bootstrap SDs"),
    fixed = TRUE
  )
  expect_match(printed_text(swept), eta_span_text(swept@results), fixed = TRUE)
  headline <- rendered_text(diagnostic_headline(single))
  expect_match(headline, paste0(ratio, " bootstrap SDs"), fixed = TRUE)
})

test_that("a sweep pairs each end of its bias span with that level's ratio", {
  skip_on_cran()
  local_quiet()
  data <- sim_eta_violation(n = 400, seed = 1)
  swept <- fit_eta(data, "ipw", truncation_grid = c(0, 0.05, 0.1), n_boot = 50)

  # A level with a larger bias can carry a smaller ratio when its spread is
  # wider, so the ratio range need not come from the rows the bias range does.
  # The ratios here are set so that neither end of the bias span holds an end of
  # the ratio range.
  results <- swept@results
  results$bias <- c(0.1, 0.2, 0.3)
  results$bias_to_sd <- c(0.5, 2, 1)
  swept@results <- results
  expected <- "0.1 (0.5 bootstrap SDs) to 0.3 (1 bootstrap SDs)"
  expect_match(printed_text(swept), expected, fixed = TRUE)
  expect_match(
    rendered_text(diagnostic_headline(swept)),
    expected,
    fixed = TRUE
  )
  expect_no_match(printed_text(swept), "0.5 to 2", fixed = TRUE)
})

test_that("the single-run print method is stable", {
  local_quiet()
  data <- sim_eta_good(n = 300, seed = 1)
  res <- fit_eta(data, "ipw", n_boot = 50)
  expect_snapshot(print(res))
})

test_that("the truncation-sweep print method is stable", {
  local_quiet()
  data <- sim_eta_violation(n = 400, seed = 1)
  res <- fit_eta(data, "ipw", truncation_grid = c(0, 0.05, 0.1), n_boot = 50)
  expect_snapshot(print(res))
})

# ---- Classed error messages -----------------------------------------------

test_that("the input and exposure validation messages are stable", {
  local_quiet()
  good <- sim_eta_good(n = 100, seed = 1)

  # Every exposure type the diagnostic can detect is one it runs, so the
  # exposure-shaped abort left to pin is the one level that no type can make an
  # estimand out of.
  one_level <- good
  one_level$a <- factor(rep("a", nrow(one_level)))

  na_exposure <- good
  na_exposure$a[1] <- NA

  na_covariate <- good
  na_covariate$x1[1] <- NA

  expect_snapshot_abort(check_eta_bias(1:10, a, y, c(x1, x2), n_boot = 10))
  expect_snapshot_abort(check_eta_bias(
    one_level,
    a,
    y,
    c(x1, x2),
    exposure_type = "categorical",
    n_boot = 10
  ))
  expect_snapshot_abort(check_eta_bias(
    good,
    a,
    y,
    tidyselect::starts_with("zzz"),
    n_boot = 10
  ))
  expect_snapshot_abort(check_eta_bias(
    good,
    a,
    not_a_column,
    c(x1, x2),
    n_boot = 10
  ))
  expect_snapshot_abort(check_eta_bias(
    na_exposure,
    a,
    y,
    c(x1, x2),
    n_boot = 10
  ))
  expect_snapshot_abort(check_eta_bias(
    na_covariate,
    a,
    y,
    c(x1, x2),
    n_boot = 10
  ))
  expect_snapshot_abort(check_eta_bias(
    good,
    a,
    y,
    c(x1, x2),
    outcome_type = "binary",
    n_boot = 10
  ))
  expect_snapshot_abort(check_eta_bias(good, a, y, c(a, x1, x2), n_boot = 10))
})

test_that("the truncation and n_boot validation messages are stable", {
  local_quiet()
  data <- sim_eta_good(n = 80, seed = 1)

  expect_snapshot_abort(check_eta_bias(
    data,
    a,
    y,
    c(x1, x2),
    truncation = 0.05,
    n_boot = 10
  ))
  expect_snapshot_abort(check_eta_bias(
    data,
    a,
    y,
    c(x1, x2),
    truncation = c(-0.1, 0.95),
    n_boot = 10
  ))
  expect_snapshot_abort(check_eta_bias(
    data,
    a,
    y,
    c(x1, x2),
    truncation = c(0.6, 0.4),
    n_boot = 10
  ))
  expect_snapshot_abort(check_eta_bias(
    data,
    a,
    y,
    c(x1, x2),
    truncation_grid = c(0.1, 0.6),
    n_boot = 10
  ))
  expect_snapshot_abort(check_eta_bias(
    data,
    a,
    y,
    c(x1, x2),
    truncation_grid = c(0.1, NA),
    n_boot = 10
  ))
  expect_snapshot_abort(check_eta_bias(data, a, y, c(x1, x2), n_boot = 2.5))
})

# ---- Display methods -------------------------------------------------------

# A single IPW run rather than a truncation sweep, so the reading is one bias
# with its Monte Carlo error rather than a range over levels.
eta_bias_display_result <- function() {
  fit_eta(sim_eta_good(n = 300, seed = 1), "ipw", n_boot = 50)
}

test_that("diagnostic_label() names the ETA bias check, not its class", {
  local_quiet()
  res <- eta_bias_display_result()
  label <- expect_readable_label(res)

  printed <- printed_text(res)
  expect_no_match(printed, S7::S7_class(res)@name, fixed = TRUE)
  expect_match(printed, label, fixed = TRUE)
})

test_that("diagnostic_headline() names the estimator the bias belongs to", {
  local_quiet()
  res <- eta_bias_display_result()
  headline <- expect_readable_headline(res)
  text <- rendered_text(headline)

  # ETA bias is a property of an estimator under a truncation rule, not of the
  # data alone, so a reading that omitted the estimator would not identify what
  # was measured.
  expect_match(text, "ipw", fixed = TRUE)
})

test_that("diagnostic_headline() states the term count at one truncation level", {
  skip_on_cran()
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_categorical(n = 300, seed = 1)
  res <- fit_eta(data, "ipw", exposure_type = "categorical", n_boot = 50)
  headline <- expect_readable_headline(res)
  text <- rendered_text(headline)

  # Two terms at one truncation level is two rows, so a reading keyed on the row
  # count alone would name a sweep that never ran. The span is across terms and
  # the one level it was read at goes unnamed.
  expect_match(text, "across 2 estimand terms", fixed = TRUE)
  expect_no_match(text, "truncation level", fixed = TRUE)
})

test_that("diagnostic_headline() states both counts across a truncation grid", {
  skip_on_cran()
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_categorical(n = 300, seed = 1)
  res <- fit_eta(
    data,
    "ipw",
    exposure_type = "categorical",
    truncation_grid = c(0, 0.05, 0.1),
    n_boot = 50
  )
  headline <- expect_readable_headline(res)
  text <- rendered_text(headline)

  # A sweep of more than one term spans both dimensions, so the reading states
  # how many of each the span was taken over.
  expect_match(text, "across 2 estimand terms", fixed = TRUE)
  expect_match(text, "over 3 truncation levels", fixed = TRUE)
})

test_that("the ETA bias label and headline are stable", {
  local_quiet()
  res <- eta_bias_display_result()
  expect_snapshot({
    diagnostic_label(res)
    writeLines(diagnostic_headline(res))
  })
})

test_that("a fitted ETA bias run has nothing to report", {
  local_quiet()
  # The bias is a magnitude rather than a reading against a cut the caller set,
  # so the class declares no findings and a fitted run reports none.
  data <- sim_eta_violation(n = 400, seed = 1)
  res <- fit_eta(data, "ipw", truncation_grid = c(0, 0.05, 0.1), n_boot = 50)

  expect_gt(max(abs(res@results$bias)), 0)
  expect_identical(nrow(sniff_violations(res)), 0L)
})

# ---- Categorical exposures -------------------------------------------------
# An exposure of more than two levels reports one contrast per non-reference
# level, so a run holds k - 1 terms at every truncation level. Two levels is the
# reduction case: the machinery reads the level count rather than the declared
# label, so declaring "categorical" on a two-level exposure returns the binary
# run unchanged, down to the bootstrap draws.

test_that("a declared categorical type runs a three-level exposure", {
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_categorical(n = 300, seed = 1)
  res <- fit_eta(data, "gcomp", exposure_type = "categorical", n_boot = 30)

  expect_identical(S7::S7_class(res)@name, "eta_bias_result")
  expect_identical(res@exposure_type, "categorical")
  expect_identical(res@n, 300L)
})

test_that("a three-level exposure is detected and announced as categorical", {
  withr::local_options(positively.quiet = FALSE)
  skip_if_not_installed("nnet")
  data <- sim_eta_categorical(n = 300, seed = 1)

  # Two supported types make the reading worth reporting, since the
  # announcement now names which of the two branches the call took.
  expect_message(
    res <- fit_eta(data, "gcomp", n_boot = 30),
    "categorical"
  )
  expect_identical(res@exposure_type, "categorical")
})

test_that("a three-level exposure without nnet aborts", {
  local_quiet()
  data <- sim_eta_categorical(n = 200, seed = 1)

  # Mocked rather than skipped, so the reader without nnet sees a refusal this
  # suite has read, rather than one that fires only on machines it never runs on.
  testthat::local_mocked_bindings(
    is_installed = function(...) FALSE,
    .package = "rlang"
  )
  expect_snapshot_abort(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      exposure_type = "categorical",
      n_boot = 10
    ),
    class = "positively_missing_package_error"
  )
})

test_that("a two-level exposure declared categorical reduces to the binary path", {
  local_quiet()
  data <- sim_eta_good(n = 300, seed = 1)
  binary <- fit_eta(data, "ipw", exposure_type = "binary", n_boot = 50)
  categorical <- fit_eta(
    data,
    "ipw",
    exposure_type = "categorical",
    n_boot = 50
  )

  # The declared label is recorded, and nothing else follows from it: both runs
  # face two levels, so both take the two-level treatment model and the two-level
  # exposure draw, leaving the bootstrap stream and every summary built from it
  # identical rather than merely close.
  expect_identical(categorical@exposure_type, "categorical")
  expect_identical(categorical@results, binary@results)
  expect_identical(categorical@truth, binary@truth)
  expect_identical(categorical@boot_estimates, binary@boot_estimates)
})

test_that("a two-level categorical run keeps the two-sided truncation bound", {
  local_quiet()
  data <- sim_eta_violation(n = 400, seed = 1)
  binary <- fit_eta(
    data,
    "ipw",
    exposure_type = "binary",
    truncation = c(0.05, 0.95),
    n_boot = 50
  )
  categorical <- fit_eta(
    data,
    "ipw",
    exposure_type = "categorical",
    truncation = c(0.05, 0.95),
    n_boot = 50
  )

  # The two-sided bound is a statement about a one-dimensional simplex, so it is
  # the level count that decides whether it means anything. At two levels it
  # does, whichever label the caller declared.
  expect_identical(categorical@results, binary@results)
  expect_equal(categorical@results$truncation_upper, 0.95)
})

test_that("a categorical run yields k - 1 terms per truncation level", {
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_categorical(n = 300, seed = 1)
  grid <- c(0, 0.05, 0.1)
  res <- fit_eta(
    data,
    "ipw",
    exposure_type = "categorical",
    truncation_grid = grid,
    n_boot = 30
  )

  expect_identical(nrow(res@results), 6L)
  # Terms are contrasts against the reference level, which defaults to the first.
  expect_identical(unique(res@results$term), c("b - a", "c - a"))
  expect_setequal(res@results$truncation_lower, grid)

  # One truth per term, keyed by term, and one bootstrap-estimate vector per
  # term and truncation level.
  expect_length(res@truth, 2L)
  expect_identical(names(res@truth), c("b - a", "c - a"))
  expect_length(res@boot_estimates, nrow(res@results))
  expect_true(all(lengths(res@boot_estimates) == 30))
})

test_that("term leads the categorical results columns", {
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_categorical(n = 300, seed = 1)
  res <- fit_eta(data, "ipw", exposure_type = "categorical", n_boot = 30)

  # The dimension column leads, so the order is pinned rather than the set.
  expect_identical(
    names(res@results),
    c(
      "term",
      "truncation_lower",
      "truncation_upper",
      "bias",
      "mc_se",
      "boot_mean",
      "boot_sd",
      "bias_to_sd"
    )
  )
})

test_that("every estimator returns finite categorical estimates", {
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_categorical(n = 300, seed = 1)
  for (estimator in c("gcomp", "ipw", "aipw")) {
    res <- fit_eta(data, estimator, exposure_type = "categorical", n_boot = 30)
    expect_identical(nrow(res@results), 2L)
    expect_true(all(is.finite(res@results$bias)))
    expect_true(all(is.finite(res@results$mc_se)))
    expect_true(all(is.finite(res@truth)))
  }
})

test_that("the formula path serves a categorical exposure", {
  skip_on_cran()
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_categorical(n = 300, seed = 1)
  matrix_path <- fit_eta(
    data,
    "ipw",
    exposure_type = "categorical",
    n_boot = 30
  )
  formula_path <- fit_eta(
    data,
    "ipw",
    exposure_type = "categorical",
    exposure_formula = a ~ x1 + x2,
    outcome_formula = y ~ a + x1 + x2,
    n_boot = 30
  )

  # Both paths hand the multinomial treatment model the same level indicators
  # and the outcome model the same saturated coding of the exposure, so they fit
  # the same two models on the same designs and agree exactly rather than
  # closely.
  expect_identical(formula_path@results, matrix_path@results)
  expect_identical(formula_path@truth, matrix_path@truth)

  # A factor covariate takes the formula path with no override to send it there.
  data$region <- factor(rep(c("north", "south"), length.out = nrow(data)))
  with_factor <- withr::with_seed(
    2024,
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2, region),
      estimator = "aipw",
      exposure_type = "categorical",
      n_boot = 30
    )
  )
  expect_identical(unique(with_factor@results$term), c("b - a", "c - a"))
  expect_true(all(is.finite(with_factor@results$bias)))
})

test_that("reference_level defaults to the first level and can be reset", {
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_categorical(n = 300, seed = 1)
  default <- fit_eta(data, "gcomp", exposure_type = "categorical", n_boot = 30)
  reset <- fit_eta(
    data,
    "gcomp",
    exposure_type = "categorical",
    reference_level = "b",
    n_boot = 30
  )

  expect_identical(unique(default@results$term), c("b - a", "c - a"))
  expect_identical(names(default@truth), c("b - a", "c - a"))
  expect_identical(unique(reset@results$term), c("a - b", "c - b"))
  expect_identical(names(reset@truth), c("a - b", "c - b"))

  # The saturated model is the same fit either way, so the two contrast sets
  # describe the same three counterfactual means and compose exactly:
  # (c - b) - (a - b) is c - a.
  expect_equal(
    unname(reset@truth[["c - b"]] - reset@truth[["a - b"]]),
    unname(default@truth[["c - a"]])
  )
})

test_that("reference_level rejects an unknown or non-scalar level", {
  local_quiet()
  data <- sim_eta_categorical(n = 200, seed = 1)

  expect_snapshot_abort(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      exposure_type = "categorical",
      reference_level = "zzz",
      n_boot = 10
    ),
    class = "positively_args_error"
  )
  expect_snapshot_abort(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      exposure_type = "categorical",
      reference_level = c("a", "b"),
      n_boot = 10
    ),
    class = "positively_args_error"
  )
})

test_that("a categorical run records no upper truncation bound", {
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_categorical(n = 300, seed = 1)

  single <- fit_eta(data, "ipw", exposure_type = "categorical", n_boot = 20)
  swept <- fit_eta(
    data,
    "ipw",
    exposure_type = "categorical",
    truncation_grid = c(0, 0.05, 0.1),
    n_boot = 20
  )

  # A lower pin on every level already bounds every weight denominator, so past
  # two levels there is no upper bound to apply and none to report.
  expect_identical(single@results$truncation_upper, rep(NA_real_, 2L))
  expect_identical(single@results$truncation_lower, rep(0, 2L))
  expect_identical(swept@results$truncation_upper, rep(NA_real_, 6L))
})

test_that("the two-sided truncation bound is rejected past two levels", {
  local_quiet()
  # The nnet guard resolves ahead of the truncation bounds, so this abort is
  # reachable only where the categorical path could have run.
  skip_if_not_installed("nnet")
  data <- sim_eta_categorical(n = 200, seed = 1)

  # `truncation` names a lower and an upper probability bound, which describes
  # the binary simplex and nothing else. Silently ignoring it would change the
  # number reported without saying so. The abort has to name the argument it
  # refuses, since the exposure type is not the argument at fault.
  err <- expect_error(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      exposure_type = "categorical",
      truncation = c(0.05, 0.95),
      n_boot = 10
    ),
    class = "positively_args_error"
  )
  expect_match(conditionMessage(err), "truncation", fixed = TRUE)

  expect_snapshot_abort(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      truncation = c(0.05, 0.95),
      n_boot = 10
    ),
    class = "positively_args_error"
  )
})

test_that("the categorical truncation grid stops at 1 over the level count", {
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_categorical(n = 300, seed = 1)

  err <- expect_error(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      exposure_type = "categorical",
      truncation_grid = c(0.1, 0.4),
      n_boot = 10
    ),
    class = "positively_range_error"
  )
  expect_match(conditionMessage(err), "0.333", fixed = TRUE)
  expect_match(conditionMessage(err), "1/k", fixed = TRUE)
  expect_match(conditionMessage(err), "3 levels", fixed = TRUE)

  # A bound below the ceiling leaves room on the simplex and is accepted.
  res <- fit_eta(
    data,
    "ipw",
    exposure_type = "categorical",
    truncation_grid = c(0, 0.3),
    n_boot = 20
  )
  expect_identical(nrow(res@results), 4L)
})

test_that("a categorical violation leaves gcomp flat and inflates ipw", {
  skip_on_cran()
  local_quiet()
  skip_if_not_installed("nnet")
  # The reference level is rare wherever either covariate is large, so both
  # contrasts against it lean on a sparse arm.
  data <- sim_eta_categorical(n = 600, steepness = 4, seed = 1)
  grid <- c(0, 0.05, 0.1, 0.2)
  gcomp <- fit_eta(
    data,
    "gcomp",
    exposure_type = "categorical",
    truncation_grid = grid,
    n_boot = 100
  )
  ipw <- fit_eta(
    data,
    "ipw",
    exposure_type = "categorical",
    truncation_grid = grid,
    n_boot = 100
  )

  for (term in c("b - a", "c - a")) {
    gcomp_term <- gcomp@results[gcomp@results$term == term, ]
    ipw_term <- ipw@results[ipw@results$term == term, ]
    gcomp_term <- gcomp_term[order(gcomp_term$truncation_lower), ]
    ipw_term <- ipw_term[order(ipw_term$truncation_lower), ]

    # G-computation reads no fitted probability, so truncation cannot move it
    # and its residual bias is Monte Carlo noise.
    expect_lt(max(abs(gcomp_term$bias)), 0.05)
    expect_equal(diff(gcomp_term$bias), rep(0, length(grid) - 1))

    # The untruncated weights already carry clear bias, and clamping every level
    # from below trades more of it for a tighter bootstrap spread.
    expect_gt(ipw_term$bias[[1]], 0.15)
    expect_gt(ipw_term$bias[[1]], 3 * ipw_term$mc_se[[1]])
    expect_true(all(diff(abs(ipw_term$bias)) > 0))
  }
})

test_that("a multi-term run prints one reading per term", {
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_categorical(n = 300, seed = 1)
  res <- fit_eta(data, "ipw", exposure_type = "categorical", n_boot = 50)
  printed <- printed_text(res)

  # One truncation level and two terms is two rows, so a reading keyed on the
  # row count alone would report a range over levels there is only one of. Each
  # term states its own bias and Monte Carlo error instead.
  expect_match(printed, "b - a", fixed = TRUE)
  expect_match(printed, "c - a", fixed = TRUE)
  expect_match(printed, "MC SE", fixed = TRUE)
  expect_no_match(printed, "Truncation levels", fixed = TRUE)

  expect_snapshot(print(res))
})

test_that("glance() reports the term count in place of a single truth", {
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_categorical(n = 300, seed = 1)
  res <- fit_eta(data, "ipw", exposure_type = "categorical", n_boot = 50)
  glanced <- generics::glance(res)

  expect_identical(nrow(glanced), 1L)
  # An estimand of more than one term has one truth per term, so no single truth
  # describes the run.
  expect_false("truth" %in% names(glanced))
  expect_setequal(
    names(glanced),
    c(
      "n",
      "estimator",
      "n_boot",
      "n_terms",
      "n_levels",
      "bias_min",
      "bias_max"
    )
  )

  expect_identical(glanced$n_terms, 2L)
  expect_identical(glanced$n_levels, 1L)
  expect_equal(glanced$bias_min, min(res@results$bias))
  expect_equal(glanced$bias_max, max(res@results$bias))
})

test_that("summary() follows the multi-term glance() shape", {
  skip_on_cran()
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_categorical(n = 300, seed = 1)
  res <- fit_eta(data, "ipw", exposure_type = "categorical", n_boot = 50)
  summarized <- summary(res)

  expect_identical(
    summarized$statistic,
    c("n_terms", "n_levels", "bias_min", "bias_max")
  )
  expect_identical(
    summarized$value,
    c(2, 1, min(res@results$bias), max(res@results$bias))
  )
  expect_true(all(is.na(summarized$threshold)))
})

# ---- Continuous exposures ---------------------------------------------------
# A continuous exposure has no levels to contrast, so the estimand is the
# coefficient set of a marginal structural model, the projection of the
# counterfactual mean curve onto the working model under the normal marginal of
# the exposure: one term by default, since the default working model is linear
# in the exposure. The treatment mechanism is a linear model and the estimator's weight
# is the stabilized density ratio f(A) / f(A | W), so truncation caps a weight
# rather than bounding a probability, and the arguments that name a probability
# bound or a reference level have nothing to act on.

test_that("check_eta_bias() lists continuous among its supported types", {
  expect_identical(
    diagnostic_supported_types()[["eta_bias"]],
    c("binary", "categorical", "continuous")
  )
})

test_that("a declared continuous type runs a numeric exposure", {
  local_quiet()
  data <- sim_eta_continuous(n = 300, seed = 1)
  res <- fit_eta(data, "gcomp", exposure_type = "continuous", n_boot = 30)

  expect_identical(S7::S7_class(res)@name, "eta_bias_result")
  expect_identical(res@exposure_type, "continuous")
  expect_identical(res@n, 300L)
})

test_that("a numeric exposure is detected and announced as continuous", {
  withr::local_options(positively.quiet = FALSE)
  data <- sim_eta_continuous(n = 300, seed = 1)

  # Three supported types leave three branches the call could have taken, so the
  # announcement is what names the one it did.
  expect_message(
    res <- fit_eta(data, "gcomp", n_boot = 30),
    "continuous"
  )
  expect_identical(res@exposure_type, "continuous")
})

test_that("the stabilized weights are the ratio of two normal densities", {
  data <- sim_eta_continuous(n = 200, seed = 1)
  a <- data$a
  design <- cbind(1, data$x1, data$x2)
  fitted <- stats::glm.fit(design, a, family = stats::gaussian())$fitted.values
  sigma <- sqrt(mean((a - fitted)^2))

  internal <- eta_stabilized_weights(a, fitted, sigma)

  # Both densities carry the maximum-likelihood variance rather than the n - 1
  # estimate, on the numerator's marginal fit as much as the denominator's
  # conditional one.
  center <- mean(a)
  expect_equal(
    internal,
    stats::dnorm(a, center, sqrt(mean((a - center)^2))) /
      stats::dnorm(a, fitted, sigma)
  )
})

test_that("the stabilized weights match propensity::wt_ate()", {
  # propensity 0.1.0 standardizes the stabilized ratio to Z-scores, dropping
  # the 1/sigma constant from both densities, and agreement starts where they
  # become normal densities in the exposure's own units. The constant cancels
  # in every estimate the diagnostic reports, since the Hajek and weighted
  # least squares forms are invariant to scaling the weights, so only this
  # comparison needs propensity 0.2.0, the first release whose densities are in
  # those units.
  skip_if_not_installed("propensity", "0.2.0")
  data <- sim_eta_continuous(n = 200, conditional_sd = 1, seed = 1)
  a <- data$a
  design <- cbind(1, data$x1, data$x2)
  fitted <- stats::glm.fit(design, a, family = stats::gaussian())$fitted.values
  # The pooled maximum-likelihood residual standard deviation, which is what
  # propensity derives for itself when it is handed no sigma.
  sigma <- sqrt(mean((a - fitted)^2))

  internal <- eta_stabilized_weights(a, fitted, sigma)

  # This design has marginal variance above twice the conditional variance, so
  # propensity informs that the stabilized weights have no finite variance. The
  # comparison here is of the weights themselves, so only that notice is
  # silenced.
  external <- suppressMessages(
    propensity::wt_ate(
      fitted,
      a,
      exposure_type = "continuous",
      stabilize = TRUE
    ),
    classes = "propensity_density_variance_message"
  )
  # propensity forms the reciprocal of the conditional density and then
  # multiplies by the marginal one, where the single quotient is the natural
  # spelling, so the two agree to floating-point tolerance rather than bit for
  # bit.
  expect_equal(internal, as.numeric(external))
})

test_that("the default working model is linear in the exposure", {
  local_quiet()
  data <- sim_eta_continuous(n = 300, seed = 1)
  res <- fit_eta(data, "gcomp", exposure_type = "continuous", n_boot = 30)

  # One coefficient past the intercept, so one term and one truth.
  expect_identical(nrow(res@results), 1L)
  expect_identical(res@results$term, "a")
  expect_identical(names(res@truth), "a")

  # A term is a working-model coefficient name, so it follows the exposure
  # column rather than a fixed label.
  names(data)[names(data) == "a"] <- "dose"
  renamed <- withr::with_seed(
    2024,
    check_eta_bias(
      data,
      dose,
      y,
      c(x1, x2),
      estimator = "gcomp",
      exposure_type = "continuous",
      n_boot = 30
    )
  )
  expect_identical(renamed@results$term, "dose")
  expect_identical(names(renamed@truth), "dose")
})

test_that("truth is the working model's projection under the normal marginal", {
  local_quiet()
  # A quadratic outcome model curves the counterfactual surface, so projecting
  # it onto a linear working model depends on the weight the projection puts on
  # each exposure value. Under a linear outcome model every weighting returns
  # the same slope and this would pin nothing.
  data <- sim_eta_continuous(n = 400, conditional_sd = 1.5, seed = 3)
  data$y <- data$y + 0.8 * data$a^2
  res <- fit_eta(
    data,
    "gcomp",
    exposure_type = "continuous",
    outcome_formula = y ~ a + I(a^2) + x1 + x2,
    n_boot = 20
  )

  # The stabilized weight reweights the bootstrap world to the normal marginal
  # whose mean and variance are those of the drawn exposure. Under the fitted
  # linear treatment model those are the mean and maximum-likelihood variance of
  # the observed exposure. The counterfactual mean curve is c0 + c1 a + c2 a^2,
  # and the least-squares slope of a quadratic under a normal law with mean mu
  # is c1 + 2 c2 mu, however wide that law is.
  fit <- stats::glm(y ~ a + I(a^2) + x1 + x2, data = data)
  coefficients <- stats::coef(fit)
  expected <- coefficients[["a"]] + 2 * coefficients[["I(a^2)"]] * mean(data$a)

  expect_equal(unname(res@truth), expected)
})

test_that("truth matches the projection computed by numerical integration", {
  local_quiet()
  # A logistic outcome model has a counterfactual mean curve with no closed-form
  # projection, so the truth is checked against the normal equations integrated
  # numerically under the normal marginal of the exposure.
  withr::local_seed(42)
  n <- 500
  w <- stats::rnorm(n)
  a <- 0.5 * w + stats::rnorm(n)
  y <- stats::rbinom(n, 1L, stats::plogis(-1 + 1.5 * a + 0.5 * w))
  data <- data.frame(a = a, y = y, w = w)
  res <- withr::with_seed(
    1,
    check_eta_bias(
      data,
      a,
      y,
      w,
      estimator = "gcomp",
      exposure_type = "continuous",
      n_boot = 2
    )
  )

  fit <- stats::glm(y ~ a + w, family = stats::binomial(), data = data)
  beta <- stats::coef(fit)
  curve <- function(values) {
    vapply(
      values,
      function(value) {
        mean(stats::plogis(beta[[1]] + beta[[2]] * value + beta[[3]] * w))
      },
      numeric(1)
    )
  }
  center <- mean(a)
  spread <- sqrt(mean((a - center)^2))
  integral <- function(f) {
    stats::integrate(
      function(value) f(value) * stats::dnorm(value, center, spread),
      -Inf,
      Inf,
      rel.tol = 1e-10
    )$value
  }
  gram <- matrix(
    c(1, center, center, integral(function(value) value^2)),
    nrow = 2
  )
  moments <- c(integral(curve), integral(function(value) value * curve(value)))
  expected <- solve(gram, moments)[[2]]

  expect_equal(unname(res@truth), expected, tolerance = 1e-6)
})

test_that("ipw is unbiased for the continuous truth when positivity holds", {
  skip_on_cran()
  local_quiet()
  # The exposure is independent of the covariate, so there is no positivity
  # problem at all, and the logistic outcome model makes the counterfactual mean
  # curve nonlinear in the exposure. The truth has to be the projection the
  # stabilized-weight estimator targets, or the gap between two definitions of
  # the estimand is reported as bias.
  withr::local_seed(42)
  n <- 2000
  w <- stats::rnorm(n)
  a <- stats::rnorm(n)
  y <- stats::rbinom(n, 1L, stats::plogis(-1 + 1.5 * a + 0.5 * w))
  data <- data.frame(a = a, y = y, w = w)
  fit <- function(estimator) {
    withr::with_seed(
      1,
      check_eta_bias(
        data,
        a,
        y,
        w,
        estimator = estimator,
        exposure_type = "continuous",
        n_boot = 200
      )
    )
  }
  ipw <- fit("ipw")
  gcomp <- fit("gcomp")

  expect_identical(ipw@truth, gcomp@truth)
  expect_lt(abs(bias_of(ipw)), 3 * mc_se_of(ipw))
  expect_lt(abs(bias_of(gcomp)), 3 * mc_se_of(gcomp))
})

test_that("msm_formula replaces the working model and its terms", {
  local_quiet()
  data <- sim_eta_continuous(n = 400, conditional_sd = 1.5, seed = 3)
  data$y <- data$y + 0.8 * data$a^2
  res <- fit_eta(
    data,
    "gcomp",
    exposure_type = "continuous",
    outcome_formula = y ~ a + I(a^2) + x1 + x2,
    msm_formula = ~ a + I(a^2),
    n_boot = 20
  )

  expect_identical(nrow(res@results), 2L)
  expect_identical(res@results$term, c("a", "I(a^2)"))
  expect_identical(names(res@truth), c("a", "I(a^2)"))

  # The counterfactual surface is exactly quadratic in the exposure here, so a
  # quadratic working model reproduces it rather than approximating it and the
  # projection returns the outcome model's own exposure coefficients.
  fit <- stats::glm(y ~ a + I(a^2) + x1 + x2, data = data)
  expect_equal(
    unname(res@truth),
    unname(stats::coef(fit)[c("a", "I(a^2)")])
  )
})

test_that("a quadratic working model takes the multi-term glance shape", {
  local_quiet()
  data <- sim_eta_continuous(n = 300, seed = 1)
  res <- fit_eta(
    data,
    "ipw",
    exposure_type = "continuous",
    msm_formula = ~ a + I(a^2),
    n_boot = 30
  )
  glanced <- generics::glance(res)

  expect_identical(nrow(glanced), 1L)
  # An estimand of more than one term has one truth per term, so no single truth
  # describes the run.
  expect_false("truth" %in% names(glanced))
  expect_setequal(
    names(glanced),
    c(
      "n",
      "estimator",
      "n_boot",
      "n_terms",
      "n_levels",
      "bias_min",
      "bias_max"
    )
  )
  expect_identical(glanced$n_terms, 2L)
  expect_identical(glanced$n_levels, 1L)
})

test_that("a single-term continuous run keeps the scalar-truth glance shape", {
  local_quiet()
  data <- sim_eta_continuous(n = 300, seed = 1)
  res <- fit_eta(data, "ipw", exposure_type = "continuous", n_boot = 30)
  glanced <- generics::glance(res)

  expect_setequal(
    names(glanced),
    c(
      "n",
      "estimator",
      "n_boot",
      "truth",
      "bias",
      "mc_se",
      "boot_sd",
      "bias_to_sd"
    )
  )
  expect_equal(glanced$truth, unname(res@truth))
  expect_equal(glanced$bias, res@results$bias)
})

test_that("the continuous print method is stable", {
  local_quiet()
  data <- sim_eta_continuous(n = 300, seed = 1)
  res <- fit_eta(data, "ipw", exposure_type = "continuous", n_boot = 30)
  printed <- printed_text(res)

  expect_match(printed, "continuous", fixed = TRUE)
  # One term at one truncation level is one row, which reads as a single bias
  # beside its Monte Carlo error rather than a range over levels.
  expect_match(printed, "MC SE", fixed = TRUE)
  expect_no_match(printed, "Truncation levels", fixed = TRUE)

  expect_snapshot(print(res))
})

test_that("a continuous run caps the weight instead of bounding a probability", {
  local_quiet()
  data <- sim_eta_continuous(n = 400, seed = 1)
  grid <- c(0, 0.05, 0.1)
  single <- fit_eta(data, "ipw", exposure_type = "continuous", n_boot = 20)
  swept <- fit_eta(
    data,
    "ipw",
    exposure_type = "continuous",
    truncation_grid = grid,
    n_boot = 20
  )

  # There is no lower cap to place on a density ratio, so the lower column is
  # missing at every level and the upper column carries the cap that was
  # applied. An untruncated run is capped at infinity, which is the widest
  # admissible cap rather than an absent one.
  expect_identical(single@results$truncation_lower, NA_real_)
  expect_identical(single@results$truncation_upper, Inf)
  expect_identical(swept@results$truncation_lower, rep(NA_real_, 3L))

  # The cap is the (1 - g) quantile of the stabilized weights under the observed
  # fit, resolved once and held fixed across bootstrap draws. A grid point of
  # zero leaves the weights alone rather than capping them at their own maximum,
  # which would still clip the heavier weights a bootstrap refit produces.
  ps <- stats::lm(a ~ x1 + x2, data = data)
  weights <- eta_stabilized_weights(
    data$a,
    stats::fitted(ps),
    sqrt(mean(stats::residuals(ps)^2))
  )
  expect_equal(
    swept@results$truncation_upper,
    c(
      Inf,
      unname(stats::quantile(weights, 0.95, type = 7)),
      unname(stats::quantile(weights, 0.90, type = 7))
    )
  )

  # A larger grid point reads a lower quantile, so the caps fall across the
  # sweep, and the sweep reports the number of levels it swept even though the
  # lower bound is missing at every one of them.
  expect_true(all(diff(swept@results$truncation_upper) < 0))
  expect_identical(generics::glance(swept)$n_levels, 3L)
})

# The three arguments a continuous exposure leaves nothing for are refused
# rather than ignored, since each of them shapes the number that would be
# reported. Each guard is stated against a detected type, which is the call a
# user with a numeric exposure makes, and each abort has to name the argument it
# refuses rather than the exposure type, which is not the thing at fault.

test_that("the two-sided truncation bound is rejected for a continuous exposure", {
  local_quiet()
  data <- sim_eta_continuous(n = 200, seed = 1)

  # `truncation` names a lower and an upper probability bound, and a continuous
  # exposure has no fitted probability to bound.
  err <- expect_error(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      truncation = c(0.05, 0.95),
      n_boot = 10
    ),
    class = "positively_args_error"
  )
  expect_match(conditionMessage(err), "truncation", fixed = TRUE)
})

test_that("the augmented estimator is rejected for a continuous exposure", {
  local_quiet()
  data <- sim_eta_continuous(n = 200, seed = 1)

  # The augmentation term integrates the outcome residual over the exposure
  # grid, which is not computed on this path.
  err <- expect_error(
    check_eta_bias(data, a, y, c(x1, x2), estimator = "aipw", n_boot = 10),
    class = "positively_args_error"
  )
  expect_match(conditionMessage(err), "aipw", fixed = TRUE)

  # The refusal comes before the bootstrap, so a caller learns of it without
  # paying for a run that cannot finish.
  testthat::local_mocked_bindings(
    eta_bias_bootstrap = function(...) stop("The bootstrap must not run.")
  )
  expect_error(
    check_eta_bias(data, a, y, c(x1, x2), estimator = "aipw", n_boot = 10),
    class = "positively_args_error"
  )
})

test_that("reference_level is rejected for a continuous exposure", {
  local_quiet()
  data <- sim_eta_continuous(n = 200, seed = 1)

  # `reference_level` names the level every contrast is taken against, which is
  # a statement about a discrete exposure. A continuous estimand is a set of
  # working-model coefficients, so there is no level to hold the others against
  # and honouring the argument would report a number it did not shape.
  err <- expect_error(
    check_eta_bias(data, a, y, c(x1, x2), reference_level = 0, n_boot = 10),
    class = "positively_args_error"
  )
  expect_match(conditionMessage(err), "reference_level", fixed = TRUE)
})

test_that("msm_formula is rejected for a discrete exposure", {
  local_quiet()
  data <- sim_eta_good(n = 200, seed = 1)

  # The mirror of the `reference_level` guard. A discrete estimand contrasts the
  # levels against the reference and imposes no working model, so a working model
  # supplied there would shape nothing and is refused rather than ignored.
  err <- expect_error(
    check_eta_bias(data, a, y, c(x1, x2), msm_formula = ~a, n_boot = 10),
    class = "positively_args_error"
  )
  expect_match(conditionMessage(err), "msm_formula", fixed = TRUE)
})

test_that("the continuous guard messages are stable", {
  local_quiet()
  data <- sim_eta_continuous(n = 200, seed = 1)

  expect_snapshot_abort(
    check_eta_bias(data, a, y, c(x1, x2), estimator = "aipw", n_boot = 10),
    class = "positively_args_error"
  )
  expect_snapshot_abort(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      truncation = c(0.05, 0.95),
      n_boot = 10
    ),
    class = "positively_args_error"
  )
  expect_snapshot_abort(
    check_eta_bias(data, a, y, c(x1, x2), reference_level = 0, n_boot = 10),
    class = "positively_args_error"
  )
})

# A jump in the counterfactual mean curve or in the working-model basis has a
# closed-form projection under a normal law: for A ~ N(mu, tau^2) and a cut
# point t, Cov(A, 1{A > t}) = tau phi((t - mu) / tau). The truth is checked
# against that rather than against another quadrature rule.
test_that("the continuous truth is exact for a curve that jumps", {
  skip_on_cran()
  local_quiet()
  withr::local_seed(42)
  n <- 2000
  w <- stats::rnorm(n)
  a <- stats::rnorm(n)
  y <- 1 * (a > 0.7) + 0.5 * w + stats::rnorm(n)
  data <- data.frame(a = a, y = y, w = w)
  formula <- y ~ I(a > 0.7) + w
  fit <- function(estimator) {
    withr::with_seed(
      1,
      check_eta_bias(
        data,
        a,
        y,
        w,
        estimator = estimator,
        exposure_type = "continuous",
        outcome_formula = formula,
        n_boot = 200
      )
    )
  }
  ipw <- fit("ipw")
  gcomp <- fit("gcomp")

  # The curve is c + beta 1{a > 0.7}, so its least-squares slope under the
  # normal marginal is beta phi(z) / tau at z = (0.7 - mu) / tau.
  beta <- stats::coef(stats::lm(formula, data = data))[["I(a > 0.7)TRUE"]]
  center <- mean(a)
  spread <- sqrt(mean((a - center)^2))
  expected <- beta * stats::dnorm((0.7 - center) / spread) / spread

  expect_equal(unname(ipw@truth), expected, tolerance = 1e-6)
  expect_lt(abs(bias_of(ipw)), 3 * mc_se_of(ipw))
  expect_lt(abs(bias_of(gcomp)), 3 * mc_se_of(gcomp))
})

test_that("the continuous truth is exact for a working-model basis that jumps", {
  local_quiet()
  withr::local_seed(42)
  n <- 1000
  w <- stats::rnorm(n)
  a <- stats::rnorm(n)
  y <- a + 0.5 * w + stats::rnorm(n)
  data <- data.frame(a = a, y = y, w = w)
  res <- withr::with_seed(
    1,
    check_eta_bias(
      data,
      a,
      y,
      w,
      estimator = "gcomp",
      exposure_type = "continuous",
      msm_formula = ~ I(a > 0.7),
      n_boot = 2
    )
  )

  # The curve is c + beta a, so the coefficient on the indicator is
  # beta Cov(A, 1{A > 0.7}) / Var(1{A > 0.7}) under the normal marginal.
  beta <- stats::coef(stats::lm(y ~ a + w, data = data))[["a"]]
  center <- mean(a)
  spread <- sqrt(mean((a - center)^2))
  z <- (0.7 - center) / spread
  above <- stats::pnorm(z, lower.tail = FALSE)
  expected <- beta * spread * stats::dnorm(z) / (above * (1 - above))

  expect_equal(unname(res@truth), expected, tolerance = 1e-6)
})

test_that("a term defined only on positive exposures gives a finite truth", {
  local_quiet()
  withr::local_seed(7)
  n <- 500
  w <- stats::rnorm(n)
  a <- 5 + 0.3 * w + stats::rnorm(n, sd = 0.8)
  y <- 2 * log(a) + w + stats::rnorm(n)
  data <- data.frame(a = a, y = y, w = w)
  fit <- function(estimator, ...) {
    withr::with_seed(
      1,
      check_eta_bias(
        data,
        a,
        y,
        w,
        estimator = estimator,
        exposure_type = "continuous",
        n_boot = 20,
        ...
      )
    )
  }

  # The normal marginal puts mass below zero, where log() is undefined, but so
  # little of it that no bootstrap draw lands there. The truth is the
  # projection over the region the drawn exposure occupies, checked here
  # against numerical integration over the positive half-line.
  center <- mean(a)
  spread <- sqrt(mean((a - center)^2))
  integral <- function(f) {
    stats::integrate(
      function(value) f(value) * stats::dnorm(value, center, spread),
      0,
      Inf,
      rel.tol = 1e-10
    )$value
  }
  project <- function(basis, curve) {
    gram <- matrix(0, 2, 2)
    moments <- numeric(2)
    for (j in 1:2) {
      moments[[j]] <- integral(function(v) basis(v)[, j] * curve(v))
      for (k in 1:2) {
        gram[j, k] <- integral(function(v) basis(v)[, j] * basis(v)[, k])
      }
    }
    solve(gram, moments)[[2]]
  }

  outcome_fit <- stats::coef(stats::lm(y ~ log(a) + w, data = data))
  outcome_curve <- function(v) outcome_fit[[2]] * log(v)
  expect_no_warning(
    ipw <- fit("ipw", outcome_formula = y ~ log(a) + w)
  )
  expect_no_warning(
    gcomp <- fit("gcomp", outcome_formula = y ~ log(a) + w)
  )
  expected <- project(function(v) cbind(1, v), outcome_curve)
  expect_equal(unname(ipw@truth), expected, tolerance = 1e-6)
  expect_identical(lengths(gcomp@boot_estimates), 20L)
  expect_true(all(is.finite(c(ipw@results$bias, gcomp@results$bias))))

  default_fit <- stats::coef(stats::lm(y ~ a + w, data = data))
  expect_no_warning(msm <- fit("ipw", msm_formula = ~ log(a)))
  expected <- project(
    function(v) cbind(1, log(v)),
    function(v) default_fit[[2]] * v
  )
  expect_equal(unname(msm@truth), expected, tolerance = 1e-6)
  expect_true(is.finite(msm@results$bias))
})

test_that("the truth is restricted to exposures where every term is defined", {
  local_quiet()
  withr::local_seed(11)
  n <- 400
  w <- stats::rnorm(n)
  # The normal marginal reaches below zero within five standard deviations of
  # its mean, where log() is undefined, though no draw is likely to land there.
  a <- 2 + 0.2 * w + stats::rnorm(n, sd = 0.4)
  y <- log(a) + w + stats::rnorm(n)
  data <- data.frame(a = a, y = y, w = w)
  center <- mean(a)
  spread <- sqrt(mean((a - center)^2))
  expect_lt(center - 5 * spread, 0)
  res <- withr::with_seed(
    1,
    check_eta_bias(
      data,
      a,
      y,
      w,
      estimator = "gcomp",
      exposure_type = "continuous",
      outcome_formula = y ~ log(a) + w,
      n_boot = 2
    )
  )

  # The projection under the normal law restricted to the positive half-line,
  # by numerical integration.
  integral <- function(f) {
    stats::integrate(
      function(value) f(value) * stats::dnorm(value, center, spread),
      0,
      Inf,
      rel.tol = 1e-10
    )$value
  }
  slope <- stats::coef(stats::lm(y ~ log(a) + w, data = data))[["log(a)"]]
  gram <- matrix(
    c(
      integral(function(v) rep(1, length(v))),
      integral(identity),
      integral(identity),
      integral(function(v) v^2)
    ),
    nrow = 2
  )
  moments <- c(
    integral(function(v) slope * log(v)),
    integral(function(v) v * slope * log(v))
  )
  expect_equal(unname(res@truth), solve(gram, moments)[[2]], tolerance = 1e-6)
})

test_that("a term undefined at observed exposures is a classed error", {
  local_quiet()
  data <- sim_eta_continuous(n = 200, seed = 1)
  # The exposure is centered near zero, so log() has no value at many observed
  # exposures and the working model has no projection to report.
  expect_error(
    fit_eta(
      data,
      "ipw",
      exposure_type = "continuous",
      msm_formula = ~ log(a),
      n_boot = 5
    ),
    class = "positively_domain_error"
  )
})

test_that("the undefined-term message is stable", {
  local_quiet()
  data <- sim_eta_continuous(n = 200, seed = 1)
  expect_snapshot_abort(
    fit_eta(
      data,
      "ipw",
      exposure_type = "continuous",
      msm_formula = ~ log(a),
      n_boot = 5
    ),
    class = "positively_domain_error"
  )
})

# Run an expression, keeping every warning it raises rather than letting it
# propagate.
collect_warnings <- function(expr) {
  caught <- new.env(parent = emptyenv())
  caught$warnings <- list()
  value <- withCallingHandlers(
    expr,
    warning = function(w) {
      caught$warnings <- c(caught$warnings, list(w))
      invokeRestart("muffleWarning")
    }
  )
  list(value = value, warnings = caught$warnings)
}

test_that("factor and character working-model terms keep their observed levels", {
  local_quiet()
  withr::local_seed(42)
  n <- 1000
  w <- stats::rnorm(n)
  a <- stats::rnorm(n)
  y <- a + 0.5 * w + stats::rnorm(n)
  data <- data.frame(a = a, y = y, w = w)
  truth_of <- function(formula) {
    res <- withr::with_seed(
      1,
      check_eta_bias(
        data,
        a,
        y,
        w,
        estimator = "gcomp",
        exposure_type = "continuous",
        msm_formula = formula,
        n_boot = 2
      )
    )
    unname(res@truth)
  }

  # The coefficient on the indicator is beta Cov(A, 1{A > 0.7}) /
  # Var(1{A > 0.7}) under the normal marginal.
  beta <- stats::coef(stats::lm(y ~ a + w, data = data))[["a"]]
  center <- mean(a)
  spread <- sqrt(mean((a - center)^2))
  z <- (0.7 - center) / spread
  above <- stats::pnorm(z, lower.tail = FALSE)
  expected <- beta * spread * stats::dnorm(z) / (above * (1 - above))

  expect_equal(truth_of(~ factor(a > 0.7)), expected, tolerance = 1e-6)
  # "hi" sorts first, so the coefficient is the low level against the high.
  expect_equal(
    truth_of(~ ifelse(a > 0.7, "hi", "lo")),
    -expected,
    tolerance = 1e-6
  )
  expect_equal(
    truth_of(~ factor(findInterval(a, c(-0.5, 0.7)))),
    truth_of(~ cut(a, c(-Inf, -0.5, 0.7, Inf))),
    tolerance = 1e-6
  )
})

test_that("each G-computation draw integrates over the truth's own rule", {
  withr::local_seed(9)
  n <- 2000
  w <- stats::rnorm(n)
  a <- 0.3 * w + stats::rnorm(n)
  breaks <- round(stats::quantile(a, seq(0.1, 0.9, 0.1)), 2)
  formula <- stats::as.formula(paste0(
    "~ cut(a, c(-Inf, ",
    paste(breaks, collapse = ", "),
    ", Inf))"
  ))
  spec <- eta_spec(a, "continuous", msm_formula = formula, exposure_name = "a")
  fitted <- 0.3 * w
  observed <- list(
    curve = function(idx, values) 0.8 * values,
    ps_fitted = fitted,
    ps_sigma = 1
  )
  projection <- eta_continuous_truth(observed, spec, n)
  marginal <- eta_mechanism_marginal(fitted, 1)

  # The working model is saturated in the ten cells, so each coefficient is a
  # cell mean of the curve less the first cell's, within the six standard
  # deviations the rule spans.
  edges <- c(-Inf, breaks, Inf)
  lower_end <- marginal$mean - 6 * marginal$sd
  upper_end <- marginal$mean + 6 * marginal$sd
  cell_mean <- vapply(
    1:10,
    function(cell) {
      from <- max(edges[[cell]], lower_end)
      to <- min(edges[[cell + 1]], upper_end)
      mass <- stats::pnorm(to, marginal$mean, marginal$sd) -
        stats::pnorm(from, marginal$mean, marginal$sd)
      stats::integrate(
        function(v) 0.8 * v * stats::dnorm(v, marginal$mean, marginal$sd),
        from,
        to,
        rel.tol = 1e-12
      )$value /
        mass
    },
    numeric(1)
  )
  expected <- cell_mean[-1] - cell_mean[[1]]
  expect_equal(unname(projection$truth), expected, tolerance = 1e-5)

  # A draw that recovered the observed curve and marginal exactly would
  # report the truth itself, so the rule's own error cancels from the bias.
  expect_identical(
    eta_gcomp_continuous(
      observed$curve,
      seq_len(n),
      marginal,
      projection$rule,
      spec
    ),
    projection$truth
  )
})

# Exposures drawn below zero, where log() is undefined, from a mechanism that
# puts a few percent of its mass there.
sim_eta_lognormal <- function(n = 2000, seed = 3) {
  withr::local_seed(seed)
  w <- stats::rnorm(n)
  a <- exp(0.15 * w + stats::rnorm(n, sd = 0.45))
  y <- 1 + log(a) + 0.5 * w + stats::rnorm(n)
  yb <- stats::rbinom(n, 1, stats::plogis(log(a) + 0.5 * w))
  data.frame(a = a, y = y, yb = yb, w = w)
}

test_that("drawn exposures where a term is undefined are left out and reported once", {
  skip_on_cran()
  local_quiet()
  data <- sim_eta_lognormal()
  center <- mean(data$a)
  spread <- sqrt(mean((data$a - center)^2))
  expect_gt(stats::pnorm(0, center, spread), 0.01)
  run <- function(estimator, outcome, ...) {
    collect_warnings(withr::with_seed(
      1,
      check_eta_bias(
        data,
        a,
        {{ outcome }},
        w,
        estimator = estimator,
        exposure_type = "continuous",
        n_boot = 100,
        ...
      )
    ))
  }
  expect_reported_once <- function(run) {
    expect_length(run$warnings, 1L)
    expect_s3_class(run$warnings[[1]], "positively_domain_warning")
    expect_identical(lengths(run$value@boot_estimates), 100L)
    expect_true(all(is.finite(run$value@results$bias)))
  }

  # The truth is the projection of the linear outcome curve onto the logged
  # exposure over the positive exposures within six standard deviations.
  integral <- function(f) {
    stats::integrate(
      function(v) f(v) * stats::dnorm(v, center, spread),
      0,
      center + 6 * spread,
      rel.tol = 1e-12
    )$value
  }
  slope <- stats::coef(stats::lm(y ~ a + w, data = data))[["a"]]
  gram <- matrix(
    c(
      integral(function(v) rep(1, length(v))),
      integral(log),
      integral(log),
      integral(function(v) log(v)^2)
    ),
    nrow = 2
  )
  moments <- c(
    integral(function(v) slope * v),
    integral(function(v) slope * v * log(v))
  )
  expected <- solve(gram, moments)[[2]]

  msm <- run("ipw", y, msm_formula = ~ log(a))
  expect_reported_once(msm)
  expect_equal(unname(msm$value@truth), expected, tolerance = 1e-6)
  expect_lt(
    abs(msm$value@results$bias),
    3 * msm$value@results$mc_se
  )

  expect_reported_once(run("ipw", y, outcome_formula = y ~ log(a) + w))
  expect_reported_once(run("gcomp", y, outcome_formula = y ~ log(a) + w))
  expect_reported_once(run("ipw", yb, outcome_formula = yb ~ log(a) + w))
})

test_that("the undefined draw warning is stable", {
  local_quiet()
  data <- sim_eta_lognormal(n = 500)
  expect_snapshot(
    res <- withr::with_seed(
      1,
      check_eta_bias(
        data,
        a,
        y,
        w,
        estimator = "ipw",
        exposure_type = "continuous",
        msm_formula = ~ log(a),
        n_boot = 20
      )
    )
  )
})

test_that("warnings from evaluating terms on the draws are reported once", {
  local_quiet()
  withr::local_seed(7)
  n <- 500
  w <- stats::rnorm(n)
  a <- 5 + 0.3 * w + stats::rnorm(n, sd = 0.8)
  y <- 2 * log(a) + w + stats::rnorm(n)
  data <- data.frame(a = a, y = y, w = w)
  run <- function(estimator) {
    collect_warnings(withr::with_seed(
      1,
      check_eta_bias(
        data,
        a,
        y,
        w,
        estimator = estimator,
        exposure_type = "continuous",
        outcome_formula = y ~ splines::bs(a, 4) + w,
        n_boot = 10
      )
    ))
  }
  # A spline basis evaluated beyond its boundary knots warns, and both
  # estimators evaluate the outcome model there on most draws.
  for (estimator in c("ipw", "gcomp")) {
    result <- run(estimator)
    expect_length(result$warnings, 1L)
    expect_s3_class(result$warnings[[1]], "positively_draw_warning")
    expect_match(conditionMessage(result$warnings[[1]]), "boundary knots")
    expect_identical(lengths(result$value@boot_estimates), 10L)
  }
})

test_that("a warning a working-model term raises on the observed exposure is kept", {
  local_quiet()
  data <- sim_eta_continuous(n = 200, seed = 1)
  noisy <- function(x) {
    warning("the term noticed something")
    x
  }
  result <- collect_warnings(fit_eta(
    data,
    "gcomp",
    exposure_type = "continuous",
    msm_formula = ~ noisy(a),
    n_boot = 3
  ))
  own <- Filter(
    function(w) !inherits(w, "positively_warning"),
    result$warnings
  )
  expect_gt(length(own), 0L)
  expect_match(conditionMessage(own[[1]]), "the term noticed something")
})

# The projection of a linear curve onto an indicator under the standard normal
# law restricted to the six standard deviations the rule spans, in closed form.
indicator_projection <- function(threshold, slope) {
  mass <- stats::pnorm(6) - stats::pnorm(-6)
  above <- stats::pnorm(6) - stats::pnorm(threshold)
  gram <- matrix(c(mass, above, above, above), nrow = 2)
  moments <- c(0, slope * (stats::dnorm(threshold) - stats::dnorm(6)))
  solve(gram, moments)[[2]]
}

# An observed fit whose treatment mechanism draws the exposure from the
# standard normal law and whose counterfactual mean curve is linear.
standard_observed <- function(n = 50, slope = 0.8) {
  list(
    curve = function(idx, values) slope * values,
    ps_fitted = rep(0, n),
    ps_sigma = 1
  )
}

test_that("a jump just inside a panel edge is located", {
  skip_on_cran()
  observed <- standard_observed()
  truth_at <- function(threshold) {
    formula <- stats::as.formula(sprintf("~ I(a > %.17g)", threshold))
    spec <- eta_spec(
      seq(-4, 4, length.out = 50),
      "continuous",
      msm_formula = formula,
      exposure_name = "a"
    )
    unname(eta_continuous_truth(observed, spec, 50)$truth)
  }
  withr::local_seed(1)
  # The rule's first panels end at 0, 1.5, and 3 standard deviations from the
  # mean, and their outermost nodes sit a few thousandths of a standard
  # deviation inside each end.
  thresholds <- c(
    1.5 + c(0.001, 0.003, 0.005, 0.006),
    -1.5 - 0.005,
    0.004,
    3.01,
    stats::runif(20, -2.5, 2.5)
  )
  truths <- vapply(thresholds, truth_at, numeric(1))
  expected <- vapply(thresholds, indicator_projection, numeric(1), slope = 0.8)
  expect_lt(max(abs(truths / expected - 1)), 1e-9)
})

test_that("a curve that jumps just inside a panel edge is located", {
  spec <- eta_spec(
    seq(-4, 4, length.out = 50),
    "continuous",
    exposure_name = "a"
  )
  # The curve is 1{a > t}, so its slope under the normal law is
  # Cov(A, 1{A > t}) / Var(A) over the six standard deviations the rule spans.
  slope_of <- function(threshold) {
    observed <- list(
      curve = function(idx, values) as.double(values > threshold),
      ps_fitted = rep(0, 50),
      ps_sigma = 1
    )
    unname(eta_continuous_truth(observed, spec, 50)$truth)
  }
  expected_slope <- function(threshold) {
    mass <- stats::pnorm(6) - stats::pnorm(-6)
    second <- mass - 12 * stats::dnorm(6)
    above <- stats::pnorm(6) - stats::pnorm(threshold)
    moment <- stats::dnorm(threshold) - stats::dnorm(6)
    gram <- matrix(c(mass, 0, 0, second), nrow = 2)
    solve(gram, c(above, moment))[[2]]
  }
  thresholds <- c(1.505, 3.006, -0.004)
  expect_equal(
    vapply(thresholds, slope_of, numeric(1)),
    vapply(thresholds, expected_slope, numeric(1)),
    tolerance = 1e-9
  )
})

test_that("located jumps keep the rule small", {
  observed <- standard_observed()
  spec <- eta_spec(
    seq(-4, 4, length.out = 50),
    "continuous",
    msm_formula = ~ I(a > 0.7),
    exposure_name = "a"
  )
  rule <- eta_continuous_truth(observed, spec, 50)$rule
  # Each panel carries 15 nodes. A jump placed at a panel edge leaves every
  # panel smooth, so a handful of panels meets the tolerance.
  expect_lte(length(rule$nodes), 15 * 12)
})

test_that("a working model of many cells meets the tolerance", {
  skip_on_cran()
  withr::local_seed(9)
  n <- 2000
  a <- stats::rnorm(n)
  breaks <- stats::quantile(a, seq(1 / 30, 1 - 1 / 30, length.out = 29))
  formula <- stats::as.formula(paste0(
    "~ cut(a, c(-Inf, ",
    paste(sprintf("%.17g", breaks), collapse = ", "),
    ", Inf))"
  ))
  spec <- eta_spec(a, "continuous", msm_formula = formula, exposure_name = "a")
  observed <- standard_observed(n)
  expect_no_warning(projection <- eta_continuous_truth(observed, spec, n))

  # The working model is saturated in the cells, so each coefficient is a cell
  # mean of the curve less the first cell's.
  edges <- c(-6, breaks, 6)
  cell_mean <- vapply(
    seq_len(length(edges) - 1L),
    function(cell) {
      from <- edges[[cell]]
      to <- edges[[cell + 1L]]
      0.8 *
        (stats::dnorm(from) - stats::dnorm(to)) /
        (stats::pnorm(to) - stats::pnorm(from))
    },
    numeric(1)
  )
  expected <- cell_mean[-1] - cell_mean[[1]]
  expect_equal(unname(projection$truth), expected, tolerance = 1e-8)
})

test_that("a rule that reaches its panel cap says so once", {
  withr::local_seed(9)
  a <- stats::rnorm(500)
  breaks <- stats::quantile(a, seq(0.1, 0.9, 0.1))
  formula <- stats::as.formula(paste0(
    "~ cut(a, c(-Inf, ",
    paste(sprintf("%.17g", breaks), collapse = ", "),
    ", Inf))"
  ))
  spec <- eta_spec(a, "continuous", msm_formula = formula, exposure_name = "a")
  result <- collect_warnings(eta_projection_rule(
    function(values) 0.8 * values,
    list(mean = 0, sd = 1),
    spec,
    rel_tol = 1e-8,
    max_panels = 6L
  ))
  expect_length(result$warnings, 1L)
  expect_s3_class(result$warnings[[1]], "positively_quadrature_warning")
  expect_snapshot(
    rule <- eta_projection_rule(
      function(values) 0.8 * values,
      list(mean = 0, sd = 1),
      spec,
      rel_tol = 1e-8,
      max_panels = 6L
    )
  )
})

test_that("the domain warning counts drawn values in full", {
  local_quiet()
  data <- sim_eta_lognormal(n = 2000)
  result <- collect_warnings(withr::with_seed(
    1,
    check_eta_bias(
      data,
      a,
      y,
      w,
      estimator = "ipw",
      exposure_type = "continuous",
      msm_formula = ~ log(a),
      n_boot = 50
    )
  ))
  expect_length(result$warnings, 1L)
  message <- conditionMessage(result$warnings[[1]])
  expect_match(message, " of 100000 drawn exposure values", fixed = TRUE)
  expect_no_match(message, "e+", fixed = TRUE)
})

test_that("a term that raises a warning with no message is reported", {
  local_quiet()
  data <- sim_eta_continuous(n = 200, seed = 1)
  silent <- function(x) {
    warning("")
    x
  }
  result <- collect_warnings(fit_eta(
    data,
    "gcomp",
    exposure_type = "continuous",
    msm_formula = ~ silent(a),
    n_boot = 3
  ))
  classes <- vapply(
    result$warnings,
    function(w) class(w)[[1]],
    character(1)
  )
  expect_true("positively_draw_warning" %in% classes)
  expect_identical(lengths(result$value@boot_estimates), 3L)
})

test_that("the G-computation domain warning names where the restriction comes from", {
  skip_on_cran()
  local_quiet()
  data <- sim_eta_lognormal(n = 500)
  run <- function(...) {
    withr::with_seed(
      1,
      check_eta_bias(
        data,
        a,
        y,
        w,
        estimator = "gcomp",
        exposure_type = "continuous",
        n_boot = 20,
        ...
      )
    )
  }
  expect_snapshot({
    res <- run(msm_formula = ~ log(a))
    res <- run(outcome_formula = y ~ log(a) + w)
  })
})

test_that("a working model that cannot be evaluated on the observed exposure is a classed error", {
  local_quiet()
  data <- sim_eta_continuous(n = 200, seed = 1)
  # A factor of one level has no contrasts to code, and a variable that is not
  # the exposure has no value to read.
  expect_snapshot_abort(
    fit_eta(
      data,
      "ipw",
      exposure_type = "continuous",
      msm_formula = ~ factor(a > 100),
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
  expect_snapshot_abort(
    fit_eta(
      data,
      "ipw",
      exposure_type = "continuous",
      msm_formula = ~ a + no_such_variable_anywhere,
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
})

test_that("a working-model level the observed exposure never took is undefined", {
  withr::local_seed(4)
  n <- 500
  a <- stats::rnorm(n)
  spec <- eta_spec(
    a,
    "continuous",
    msm_formula = ~ factor(round(a)),
    exposure_name = "a"
  )
  seen <- sort(unique(round(a)))
  # Values beyond the observed levels have no column of their own, so their
  # rows are missing rather than coded against a level.
  beyond <- max(seen) + 1
  design <- spec$design(c(0, beyond))
  expect_true(all(is.finite(design[1, ])))
  expect_false(all(is.finite(design[2, ])))

  # The working model is saturated in the observed cells, so each coefficient
  # is a cell mean of the curve less the first cell's, and the cells no
  # observed exposure reaches are left out of the projection.
  projection <- eta_continuous_truth(standard_observed(n), spec, n)
  from <- seen - 0.5
  to <- seen + 0.5
  cell_mean <- 0.8 *
    (stats::dnorm(from) - stats::dnorm(to)) /
    (stats::pnorm(to) - stats::pnorm(from))
  expected <- cell_mean[-1] - cell_mean[[1]]
  expect_equal(unname(projection$truth), expected, tolerance = 1e-8)
})

test_that("a run can raise the domain and the draw warnings together", {
  local_quiet()
  data <- sim_eta_lognormal(n = 500)
  result <- collect_warnings(withr::with_seed(
    1,
    check_eta_bias(
      data,
      a,
      y,
      w,
      estimator = "ipw",
      exposure_type = "continuous",
      msm_formula = ~ log(a),
      outcome_formula = y ~ splines::bs(a, 4) + w,
      n_boot = 20
    )
  ))
  classes <- vapply(
    result$warnings,
    function(w) class(w)[[1]],
    character(1)
  )
  expect_setequal(
    classes,
    c("positively_domain_warning", "positively_draw_warning")
  )
  expect_length(classes, 2L)
})

test_that("a global na.action leaves the continuous run unchanged", {
  skip_on_cran()
  local_quiet()
  data <- sim_eta_lognormal(n = 500)
  run <- function() {
    suppressWarnings(withr::with_seed(
      1,
      check_eta_bias(
        data,
        a,
        y,
        w,
        estimator = "ipw",
        exposure_type = "continuous",
        msm_formula = ~ log(a),
        outcome_formula = y ~ log(a) + w,
        n_boot = 10
      )
    ))
  }
  default <- run()
  withr::local_options(na.action = "na.fail")
  expect_identical(run()@results, default@results)
  expect_identical(run()@truth, default@truth)
})

# A three-level exposure coded 1, 2, and 3 whose third level is held by three
# of 200 rows, so a bootstrap exposure drawn from the fitted mechanism often
# misses it.
sim_eta_rare_exposure_level <- function(n = 200, seed = 3) {
  withr::local_seed(seed)
  x <- stats::rnorm(n)
  a3 <- c(rep(1, 99), rep(2, 98), rep(3, 3))[sample.int(n)]
  y <- a3 + x + stats::rnorm(n)
  data.frame(a3 = a3, x = x, y = y)
}

test_that("a user outcome formula reads a level a draw never took as undefined", {
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_rare_exposure_level()
  result <- collect_warnings(withr::with_seed(
    1,
    check_eta_bias(
      data,
      a3,
      y,
      x,
      estimator = "gcomp",
      outcome_formula = y ~ factor(a3) + x,
      n_boot = 50
    )
  ))
  classes <- vapply(
    result$warnings,
    function(w) class(w)[[1]],
    character(1)
  )
  expect_identical(classes, "positively_degenerate_boot_warning")
  retained <- lengths(result$value@boot_estimates)
  # Only the contrast against the missing level loses those draws.
  expect_identical(retained[[1]], 50L)
  expect_lt(retained[[2]], 50L)
  expect_true(all(is.finite(result$value@results$bias)))
})

test_that("an outcome factor level the observed exposure never took is undefined", {
  skip_on_cran()
  local_quiet()
  withr::local_seed(4)
  n <- 400
  w <- stats::rnorm(n)
  a <- 0.3 * w + stats::rnorm(n)
  y <- round(a) + w + stats::rnorm(n)
  data <- data.frame(a = a, y = y, w = w)
  run <- function(estimator) {
    collect_warnings(withr::with_seed(
      1,
      check_eta_bias(
        data,
        a,
        y,
        w,
        estimator = estimator,
        exposure_type = "continuous",
        outcome_formula = y ~ factor(round(a)) + w,
        n_boot = 20
      )
    ))
  }
  for (estimator in c("ipw", "gcomp")) {
    result <- run(estimator)
    expect_true(is.finite(result$value@truth))
    expect_true(all(is.finite(result$value@results$bias)))
    classes <- vapply(
      result$warnings,
      function(w) class(w)[[1]],
      character(1)
    )
    expect_true("positively_domain_warning" %in% classes)
  }
})

test_that("an exposure formula undefined at observed rows is a classed error", {
  local_quiet()
  data <- sim_eta_continuous(n = 200, seed = 1)
  expect_snapshot_abort(
    fit_eta(
      data,
      "ipw",
      exposure_type = "continuous",
      exposure_formula = a ~ log(x1) + x2,
      n_boot = 2
    ),
    class = "positively_domain_error"
  )
  binary <- sim_eta_good(n = 200)
  expect_error(
    fit_eta(binary, "ipw", exposure_formula = a ~ log(x1) + x2, n_boot = 2),
    class = "positively_domain_error"
  )
  skip_if_not_installed("nnet")
  categorical <- sim_eta_categorical(n = 200)
  expect_error(
    fit_eta(
      categorical,
      "ipw",
      exposure_formula = a ~ log(x1) + x2,
      n_boot = 2
    ),
    class = "positively_domain_error"
  )
})

test_that("an exposure formula must model the bare exposure", {
  local_quiet()
  data <- sim_eta_continuous(n = 200, seed = 1)
  expect_snapshot_abort(
    fit_eta(
      data,
      "ipw",
      exposure_type = "continuous",
      exposure_formula = log(a + 10) ~ x1 + x2,
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
  expect_snapshot_abort(
    fit_eta(
      data,
      "ipw",
      exposure_type = "continuous",
      exposure_formula = ~ x1 + x2,
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
  binary <- sim_eta_good(n = 200)
  expect_error(
    fit_eta(binary, "ipw", exposure_formula = I(1 - a) ~ x1, n_boot = 2),
    class = "positively_formula_error"
  )
})

test_that("a working model whose levels follow the values it is given is a classed error", {
  local_quiet()
  data <- sim_eta_continuous(n = 200, seed = 1)
  # Each term is defined on the observed exposure, which reaches both levels,
  # but not on a set of exposure values that reaches only one.
  expect_snapshot_abort(
    fit_eta(
      data,
      "ipw",
      exposure_type = "continuous",
      msm_formula = ~ relevel(factor(a > 0.7), "TRUE"),
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
  expect_error(
    fit_eta(
      data,
      "gcomp",
      exposure_type = "continuous",
      msm_formula = ~ C(factor(a > 0.7), contr.sum),
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
  expect_snapshot_abort(
    fit_eta(
      data,
      "gcomp",
      exposure_type = "continuous",
      outcome_formula = y ~ relevel(factor(a > 0.7), "TRUE") + x1 + x2,
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
})

test_that("an outcome formula infinite at an observed exposure is a classed error", {
  local_quiet()
  data <- sim_eta_continuous(n = 200, seed = 1)
  data$a <- abs(data$a)
  data$a[[1]] <- 0
  expect_error(
    fit_eta(
      data,
      "gcomp",
      exposure_type = "continuous",
      outcome_formula = y ~ log(a) + x1 + x2,
      n_boot = 2
    ),
    class = "positively_domain_error"
  )
})

test_that("a discrete draw that leaves a level empty is dropped by every estimator", {
  skip_on_cran()
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_rare_exposure_level()
  run <- function(estimator) {
    collect_warnings(withr::with_seed(
      1,
      check_eta_bias(data, a3, y, x, estimator = estimator, n_boot = 50)
    ))
  }
  ipw <- run("ipw")
  gcomp <- run("gcomp")
  aipw <- run("aipw")

  # Every estimator reads the same draws, and a draw with no exposure at a level
  # has nothing to say about the contrast against it, so each drops the same
  # draws from that contrast and keeps them for the other.
  retained <- lengths(ipw$value@boot_estimates)
  expect_identical(retained[[1]], 50L)
  expect_lt(retained[[2]], 50L)
  expect_identical(lengths(gcomp$value@boot_estimates), retained)
  expect_identical(lengths(aipw$value@boot_estimates), retained)
  for (run in list(gcomp, aipw)) {
    classes <- vapply(run$warnings, function(w) class(w)[[1]], character(1))
    expect_identical(classes, "positively_degenerate_boot_warning")
  }
  # The aliased coefficient a missing level leaves behind is zeroed, so a
  # G-computation contrast of exactly zero is the mark of a draw kept in error.
  expect_false(any(gcomp$value@boot_estimates[[2]] == 0))
})

# A covariate that is positive but for a few zeros, so log() of it is infinite
# rather than missing at those rows. The logit inverse link maps an infinite
# linear predictor to a probability a hair from zero, so a fitted probability
# alone does not reveal that the rows were left out of the fit.
sim_eta_zero_covariate <- function(n = 300, seed = 1) {
  withr::local_seed(seed)
  x1 <- abs(stats::rnorm(n))
  x1[c(3, 40)] <- 0
  x2 <- stats::rnorm(n)
  a <- stats::rbinom(n, 1L, stats::plogis(0.5 * x1 - 0.5 * x2))
  a3 <- c("p", "q", "r")[1L + a + stats::rbinom(n, 1L, 0.3)]
  y <- a + x1 + x2 + stats::rnorm(n)
  yb <- stats::rbinom(n, 1L, stats::plogis(y - 1))
  tibble::tibble(a = a, a3 = a3, y = y, yb = yb, x1 = x1, x2 = x2)
}

test_that("a treatment model infinite at an observed row is a classed error", {
  local_quiet()
  data <- sim_eta_zero_covariate()
  expect_snapshot_abort(
    fit_eta(data, "ipw", exposure_formula = a ~ log(x1) + x2, n_boot = 2),
    class = "positively_domain_error"
  )
  skip_if_not_installed("nnet")
  expect_error(
    withr::with_seed(
      1,
      check_eta_bias(
        data,
        a3,
        y,
        c(x1, x2),
        estimator = "ipw",
        exposure_formula = a3 ~ log(x1) + x2,
        n_boot = 2
      )
    ),
    class = "positively_domain_error"
  )
})

test_that("a binary outcome model infinite at an observed row is a classed error", {
  local_quiet()
  data <- sim_eta_zero_covariate()
  for (estimator in c("gcomp", "aipw")) {
    expect_error(
      withr::with_seed(
        1,
        check_eta_bias(
          data,
          a,
          yb,
          c(x1, x2),
          estimator = estimator,
          outcome_formula = yb ~ a + log(x1) + x2,
          n_boot = 2
        )
      ),
      class = "positively_domain_error"
    )
  }

  # A continuous exposure observed at zero leaves log() of it infinite at that
  # row, which a binary outcome model maps to a probability near zero.
  continuous <- sim_eta_continuous(n = 200, seed = 1)
  continuous$a <- abs(continuous$a)
  continuous$a[[1]] <- 0
  continuous$yb <- as.integer(continuous$y > 0)
  expect_error(
    withr::with_seed(
      1,
      check_eta_bias(
        continuous,
        a,
        yb,
        c(x1, x2),
        estimator = "gcomp",
        exposure_type = "continuous",
        outcome_formula = yb ~ log(a) + x2,
        n_boot = 2
      )
    ),
    class = "positively_domain_error"
  )
})

test_that("a custom estimator drops the draws that leave a level empty", {
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_rare_exposure_level()
  # The estimator counts the draws it is handed that hold no exposure at the
  # rare level, each of which has nothing to say about the contrast against it.
  seen <- new.env(parent = emptyenv())
  seen$empty <- 0L
  slope <- function(data) {
    if (!3 %in% data$a3) {
      seen$empty <- seen$empty + 1L
    }
    s <- unname(stats::coef(stats::lm(y ~ as.numeric(a3) + x, data = data))[2])
    c(s, 2 * s)
  }
  result <- collect_warnings(withr::with_seed(
    21,
    check_eta_bias(data, a3, y, x, estimator = list(lin = slope), n_boot = 80)
  ))
  expect_gt(seen$empty, 0L)
  retained <- lengths(result$value@boot_estimates)
  expect_identical(retained[[1]], 80L)
  expect_identical(retained[[2]], 80L - seen$empty)
  classes <- vapply(result$warnings, function(w) class(w)[[1]], character(1))
  expect_identical(classes, "positively_degenerate_boot_warning")
})

test_that("a sweep prints a term that kept no draw", {
  local_quiet()
  withr::local_seed(31)
  n <- 120
  x <- stats::rnorm(n)
  a3 <- c(rep("u", 60), rep("v", 59), "w")[sample.int(n)]
  data <- data.frame(a3 = a3, x = x, y = stats::rnorm(n) + x)
  res <- suppressWarnings(withr::with_seed(
    1,
    check_eta_bias(
      data,
      a3,
      y,
      x,
      estimator = "ipw",
      n_boot = 2,
      truncation_grid = c(0, 0.05)
    )
  ))
  expect_true(all(is.nan(res@results$bias[res@results$term == "w - u"])))
  expect_snapshot(print(res))
  expect_no_error(diagnostic_headline(res))
})

test_that("an outcome formula undefined at every node is a classed error", {
  local_quiet()
  withr::local_seed(5)
  n <- 200
  data <- data.frame(x = stats::rnorm(n))
  data$a <- data$x + stats::rnorm(n)
  data$yy <- data$a + data$x + stats::rnorm(n)
  # relevel() of a factor built from the exposure takes its levels from
  # whatever values it is given, so it fails wherever those values reach only
  # one of them.
  expect_snapshot_abort(
    withr::with_seed(
      1,
      check_eta_bias(
        data,
        a,
        yy,
        x,
        estimator = "gcomp",
        exposure_type = "continuous",
        outcome_formula = yy ~ relevel(factor(a > 0), "TRUE") + x,
        n_boot = 2
      )
    ),
    class = "positively_formula_error"
  )
})

test_that("a rule stopped at its panel cap says so when it leaves no projection", {
  withr::local_seed(9)
  n <- 2000
  a <- stats::rnorm(n)
  breaks <- stats::quantile(a, seq(1 / 30, 1 - 1 / 30, length.out = 29))
  formula <- stats::as.formula(paste0(
    "~ cut(a, c(-Inf, ",
    paste(sprintf("%.17g", breaks), collapse = ", "),
    ", Inf))"
  ))
  spec <- eta_spec(a, "continuous", msm_formula = formula, exposure_name = "a")
  observed <- standard_observed(n)
  # Four panels are the ones the rule starts from, so no jump can be split at
  # and some of the narrow cells hold no node at all.
  expect_snapshot(
    error = TRUE,
    eta_continuous_truth(observed, spec, n, max_panels = 4L)
  )
})

test_that("a model formula supplied as a string is read as a formula", {
  local_quiet()
  data <- sim_eta_good(n = 200)
  as_formula <- fit_eta(
    data,
    "aipw",
    exposure_formula = a ~ x1 + x2,
    outcome_formula = y ~ a + x1 + x2,
    n_boot = 5
  )
  as_string <- fit_eta(
    data,
    "aipw",
    exposure_formula = "a ~ x1 + x2",
    outcome_formula = "y ~ a + x1 + x2",
    n_boot = 5
  )
  expect_identical(as_string@results, as_formula@results)
  expect_identical(as_string@truth, as_formula@truth)
})

test_that("the treatment model never reads the outcome", {
  local_quiet()
  data <- sim_eta_good(n = 200)
  # The dot stands for every other column of the data the model is fitted on,
  # which for the treatment model is the covariates alone.
  dotted <- fit_eta(data, "ipw", exposure_formula = a ~ ., n_boot = 5)
  named <- fit_eta(data, "ipw", exposure_formula = a ~ x1 + x2, n_boot = 5)
  expect_identical(dotted@results, named@results)
  expect_snapshot_abort(
    fit_eta(data, "ipw", exposure_formula = a ~ y + x1, n_boot = 5),
    class = "positively_formula_error"
  )
})

test_that("an exposure formula with a dot reads the covariates past two levels", {
  skip_on_cran()
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_categorical(n = 300)
  data$g <- factor(rep_len(c("p", "q", "r"), nrow(data)))
  for (estimator in c("ipw", "gcomp", "aipw")) {
    fit <- function(formula) {
      withr::with_seed(
        1,
        check_eta_bias(
          data,
          a,
          y,
          c(x1, x2, g),
          estimator = estimator,
          exposure_formula = formula,
          n_boot = 5
        )
      )
    }
    dotted <- fit(a ~ .)
    named <- fit(a ~ x1 + x2 + g)
    expect_identical(dotted@results, named@results)
    expect_identical(dotted@truth, named@truth)
  }
})

test_that("a formula that reads a row-aligned vector from its environment is a classed error", {
  local_quiet()
  data <- sim_eta_good(n = 200)
  # A vector outside the data is not resampled with the rows, so every refit
  # would pair resampled covariates with it in its original order.
  z <- data$x1
  expect_snapshot_abort(
    fit_eta(data, "ipw", exposure_formula = a ~ z + x2, n_boot = 2),
    class = "positively_formula_error"
  )
  expect_error(
    fit_eta(data, "gcomp", outcome_formula = y ~ a + z + x2, n_boot = 2),
    class = "positively_formula_error"
  )
  continuous <- sim_eta_continuous(n = 200, seed = 1)
  w <- continuous$x1
  expect_snapshot_abort(
    fit_eta(
      continuous,
      "ipw",
      exposure_type = "continuous",
      msm_formula = ~ a + w,
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
  skip_if_not_installed("nnet")
  categorical <- sim_eta_categorical(n = 200)
  zpos <- abs(categorical$x1)
  zpos[[3]] <- 0
  expect_error(
    fit_eta(
      categorical,
      "ipw",
      exposure_formula = a ~ log(zpos) + x2,
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
})

test_that("a formula may read constants from its environment", {
  local_quiet()
  data <- sim_eta_good(n = 200)
  scale_by <- 2
  constant <- fit_eta(
    data,
    "gcomp",
    outcome_formula = y ~ a + I(scale_by * x1) + x2,
    n_boot = 5
  )
  inline <- fit_eta(
    data,
    "gcomp",
    outcome_formula = y ~ a + I(2 * x1) + x2,
    n_boot = 5
  )
  expect_identical(constant@results, inline@results)

  # The breaks of a cut() are a constant of the working model, however many
  # there are.
  continuous <- sim_eta_continuous(n = 200, seed = 1)
  breaks <- c(-Inf, -1, 0, 1, Inf)
  from_environment <- fit_eta(
    continuous,
    "gcomp",
    exposure_type = "continuous",
    msm_formula = ~ cut(a, breaks),
    n_boot = 5
  )
  written_out <- fit_eta(
    continuous,
    "gcomp",
    exposure_type = "continuous",
    msm_formula = ~ cut(a, c(-Inf, -1, 0, 1, Inf)),
    n_boot = 5
  )
  # The term names spell the call as written, so only the readings are
  # compared.
  expect_identical(
    from_environment@results[-1],
    written_out@results[-1]
  )
})

test_that("a working model supplied as a string is read as a formula", {
  local_quiet()
  data <- sim_eta_continuous(n = 200, seed = 1)
  as_formula <- fit_eta(
    data,
    "gcomp",
    exposure_type = "continuous",
    msm_formula = ~ a + I(a^2),
    n_boot = 5
  )
  as_string <- fit_eta(
    data,
    "gcomp",
    exposure_type = "continuous",
    msm_formula = "~ a + I(a^2)",
    n_boot = 5
  )
  expect_identical(as_string@results, as_formula@results)
  expect_identical(as_string@truth, as_formula@truth)
})

test_that("an outcome formula must be a two-sided formula", {
  local_quiet()
  data <- sim_eta_good(n = 200)
  expect_snapshot_abort(
    fit_eta(data, "gcomp", outcome_formula = NA_character_, n_boot = 2),
    class = "positively_formula_error"
  )
  expect_snapshot_abort(
    fit_eta(
      data,
      "gcomp",
      outcome_formula = c("y ~ a + x1", "y ~ a"),
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
  expect_error(
    fit_eta(data, "gcomp", outcome_formula = 5, n_boot = 2),
    class = "positively_formula_error"
  )
  expect_error(
    fit_eta(data, "gcomp", outcome_formula = ~ a + x1, n_boot = 2),
    class = "positively_formula_error"
  )
})

test_that("a term with no draws leaves the glance span to the terms with some", {
  local_quiet()
  withr::local_seed(31)
  n <- 120
  x <- stats::rnorm(n)
  a3 <- c(rep("u", 60), rep("v", 59), "w")[sample.int(n)]
  data <- data.frame(a3 = a3, x = x, y = stats::rnorm(n) + x)
  res <- suppressWarnings(withr::with_seed(
    1,
    check_eta_bias(
      data,
      a3,
      y,
      x,
      estimator = "ipw",
      n_boot = 2,
      truncation_grid = c(0, 0.05)
    )
  ))
  glanced <- generics::glance(res)
  estimated <- res@results$bias[is.finite(res@results$bias)]
  expect_identical(glanced$bias_min, min(estimated))
  expect_identical(glanced$bias_max, max(estimated))
})

test_that("a span says how many levels have no estimate", {
  local_quiet()
  data <- sim_eta_violation(n = 400, seed = 1)
  swept <- fit_eta(data, "ipw", truncation_grid = c(0, 0.05, 0.1), n_boot = 20)
  results <- swept@results
  results$bias[[3]] <- NaN
  results$bias_to_sd[[3]] <- NaN
  swept@results <- results
  expect_match(
    printed_text(swept),
    "no estimate at 1 of 3 truncation levels",
    fixed = TRUE
  )
  # The headline counts the levels once and refers back to them.
  expect_match(
    rendered_text(diagnostic_headline(swept)),
    "over 3 truncation levels; no estimate at 1 of them",
    fixed = TRUE
  )
})

test_that("a sweep across terms counts its combinations with no estimate", {
  skip_on_cran()
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_categorical(n = 300, seed = 1)
  swept <- fit_eta(
    data,
    "ipw",
    exposure_type = "categorical",
    truncation_grid = c(0, 0.05, 0.1),
    n_boot = 10
  )
  results <- swept@results
  results$bias[c(2, 4)] <- NaN
  results$bias_to_sd[c(2, 4)] <- NaN
  swept@results <- results
  headline <- rendered_text(diagnostic_headline(swept))
  expect_match(
    headline,
    "no estimate at 2 of 6 term and truncation-level combinations",
    fixed = TRUE
  )
  expect_no_match(headline, "reading", fixed = TRUE)
})

test_that("a character outcome is a type error that names the outcome", {
  local_quiet()
  withr::local_options(cli.width = 200)
  data <- sim_eta_violation(n = 100, seed = 1)
  data$y <- as.character(round(data$y))
  err <- expect_error(
    fit_eta(data, "gcomp", n_boot = 2),
    class = "positively_type_error"
  )
  expect_match(
    conditionMessage(err),
    "`.outcome` must be numeric.",
    fixed = TRUE
  )
  expect_no_match(conditionMessage(err), "covariate", fixed = TRUE)
})

test_that("a model that cannot be fitted names check_eta_bias() as the fitter", {
  local_quiet()
  withr::local_options(cli.width = 200)
  data <- sim_eta_violation(n = 100, seed = 1)
  data$neg <- -abs(data$x1) - 1
  # log() of a negative column is not finite on any row, so no row is left to
  # fit the outcome model to.
  err <- expect_error(
    withr::with_seed(
      1,
      check_eta_bias(
        data,
        a,
        y,
        c(x1, neg),
        estimator = "gcomp",
        n_boot = 2,
        outcome_formula = y ~ a + log(neg)
      )
    ),
    class = "positively_formula_error"
  )
  expect_match(
    conditionMessage(err),
    "`check_eta_bias()` could not fit one of its models.",
    fixed = TRUE
  )
})

test_that("a dotted formula expands the way a model would expand it", {
  skip_on_cran()
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_categorical(n = 300)
  fit <- function(estimator, ...) {
    withr::with_seed(
      1,
      check_eta_bias(
        data,
        a,
        y,
        c(x1, x2),
        estimator = estimator,
        n_boot = 5,
        ...
      )
    )
  }
  same <- function(first, second) {
    expect_identical(first@results, second@results)
    expect_identical(first@truth, second@truth)
  }
  same(
    fit("ipw", exposure_formula = a ~ .^2),
    fit("ipw", exposure_formula = a ~ x1 * x2)
  )
  same(
    fit("ipw", exposure_formula = a ~ . - x2),
    fit("ipw", exposure_formula = a ~ x1)
  )
  # Past two levels a user outcome formula reads the exposure as supplied, so
  # its dot stands for the factor exposure and the covariates.
  same(
    fit("gcomp", outcome_formula = y ~ .),
    fit("gcomp", outcome_formula = y ~ x1 + x2 + a)
  )
})

test_that("a working model with a dot reads the exposure", {
  local_quiet()
  data <- sim_eta_continuous(n = 200, seed = 1)
  dotted <- fit_eta(
    data,
    "gcomp",
    exposure_type = "continuous",
    msm_formula = ~.,
    n_boot = 5
  )
  named <- fit_eta(
    data,
    "gcomp",
    exposure_type = "continuous",
    msm_formula = ~a,
    n_boot = 5
  )
  expect_identical(dotted@results, named@results)
})

test_that("a formula may read elements, functions, and constants from its environment", {
  local_quiet()
  data <- sim_eta_good(n = 200)
  cfg <- list(degree = 2, cutpoint = 0.2)
  breaks <- sort(data$x1)
  runs <- list(
    function() {
      fit_eta(
        data,
        "ipw",
        exposure_formula = a ~ poly(x1, cfg$degree) + x2,
        n_boot = 2
      )
    },
    function() {
      fit_eta(
        data,
        "gcomp",
        outcome_formula = y ~ a + I(x1 > cfg$cutpoint) + x2,
        n_boot = 2
      )
    },
    function() {
      fit_eta(
        data,
        "ipw",
        exposure_formula = a ~ sapply(x1, function(v) v^2) + x2,
        n_boot = 2
      )
    },
    function() {
      fit_eta(
        data,
        "gcomp",
        outcome_formula = y ~ a +
          vapply(x1, function(v) max(v, 0), numeric(1)) +
          x2,
        n_boot = 2
      )
    },
    # As many breaks as rows is still a constant of the model, not a column.
    function() {
      fit_eta(
        data,
        "gcomp",
        outcome_formula = y ~ a + findInterval(x1, breaks) + x2,
        n_boot = 2
      )
    }
  )
  for (run in runs) {
    expect_identical(S7::S7_class(run())@name, "eta_bias_result")
  }
  continuous <- sim_eta_continuous(n = 200, seed = 1)
  working <- fit_eta(
    continuous,
    "gcomp",
    exposure_type = "continuous",
    msm_formula = ~ poly(a, cfg$degree),
    n_boot = 2
  )
  expect_identical(S7::S7_class(working)@name, "eta_bias_result")
})

test_that("a formula that reads values from outside the data is a classed error however it reads them", {
  local_quiet()
  data <- sim_eta_good(n = 200)
  zl <- c(data$x1, data$x1)
  z <- data$x1
  half <- data$x2[1:100]
  read_z <- function(v) v + z
  formulas <- list(
    a ~ zl[1:200] + x2,
    a ~ head(zl, 200) + x2,
    a ~ get("z") + x2,
    a ~ read_z(x1) + x2,
    a ~ I(x1 * half) + x2
  )
  for (formula in formulas) {
    expect_error(
      fit_eta(data, "ipw", exposure_formula = formula, n_boot = 2),
      class = "positively_formula_error"
    )
  }
  expect_snapshot_abort(
    fit_eta(data, "ipw", exposure_formula = a ~ head(zl, 200) + x2, n_boot = 2),
    class = "positively_formula_error"
  )
})

test_that("a formula that cannot be evaluated on the data is a classed error", {
  local_quiet()
  data <- sim_eta_good(n = 200)
  short <- data$x1[1:50]
  expect_snapshot_abort(
    fit_eta(data, "ipw", exposure_formula = a ~ short + x2, n_boot = 2),
    class = "positively_formula_error"
  )
  expect_error(
    fit_eta(
      data,
      "ipw",
      exposure_formula = a ~ not_a_column_anywhere + x2,
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
  expect_error(
    fit_eta(
      data,
      "gcomp",
      outcome_formula = y ~ a + not_a_column_anywhere,
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
})

test_that("an error quotes a dotted formula as it was written", {
  local_quiet()
  data <- sim_eta_good(n = 200)
  expect_error(
    fit_eta(data, "ipw", exposure_formula = a ~ . + log(x1), n_boot = 2),
    "a ~ . + log(x1)",
    fixed = TRUE,
    class = "positively_domain_error"
  )
})

test_that("a working model must be a one-sided formula", {
  local_quiet()
  data <- sim_eta_continuous(n = 200, seed = 1)
  expect_snapshot_abort(
    fit_eta(
      data,
      "gcomp",
      exposure_type = "continuous",
      msm_formula = c("~ a", "~ a"),
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
  expect_error(
    fit_eta(
      data,
      "gcomp",
      exposure_type = "continuous",
      msm_formula = y ~ a,
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
})

test_that("a sweep headline counts its levels with no estimate once", {
  local_quiet()
  data <- sim_eta_violation(n = 400, seed = 1)
  swept <- fit_eta(data, "ipw", truncation_grid = c(0, 0.05, 0.1), n_boot = 20)
  results <- swept@results
  results$bias[2:3] <- NaN
  results$bias_to_sd[2:3] <- NaN
  swept@results <- results
  headline <- rendered_text(diagnostic_headline(swept))
  expect_match(headline, "over 3 truncation levels", fixed = TRUE)
  expect_no_match(headline, "of 3 truncation levels over", fixed = TRUE)
  expect_match(headline, "no estimate at 2 of them", fixed = TRUE)
})

# A binary exposure and a three-level one, each held as character, beside a
# character covariate, so that a formula is checked on the coding the fits read.
sim_eta_character_columns <- function(n = 300, seed = 1) {
  withr::local_seed(seed)
  x1 <- stats::rnorm(n)
  x2 <- stats::rnorm(n)
  a <- stats::rbinom(n, 1L, 0.2 + 0.6 * stats::plogis(0.5 * x1 - 0.5 * x2))
  odds <- exp(cbind(0, x1, x2))
  cumulative <- t(apply(odds / rowSums(odds), 1, cumsum))
  drawn <- rowSums(matrix(stats::runif(n), n, 3) > cumulative)
  data.frame(
    a = c("ctl", "trt")[a + 1L],
    a3 = c("p", "q", "r")[drawn + 1L],
    y = 0.5 * a + x1 + x2 + stats::rnorm(n),
    x1 = x1,
    x2 = x2,
    fc = sample(c("u", "v", "w"), n, replace = TRUE),
    stringsAsFactors = FALSE
  )
}

test_that("a formula reads a character exposure or covariate as a factor", {
  skip_on_cran()
  local_quiet()
  data <- sim_eta_character_columns()
  factored <- data
  factored[c("a", "a3", "fc")] <- lapply(factored[c("a", "a3", "fc")], factor)
  binary <- function(data, ...) {
    withr::with_seed(
      1,
      check_eta_bias(data, a, y, c(x1, x2, fc), n_boot = 3, ...)
    )
  }
  three <- function(data, ...) {
    withr::with_seed(
      1,
      check_eta_bias(data, a3, y, c(x1, x2, fc), n_boot = 3, ...)
    )
  }
  expect_same_run <- function(run, ...) {
    expect_identical(run(data, ...)@results, run(factored, ...)@results)
  }
  expect_same_run(
    binary,
    estimator = "gcomp",
    outcome_formula = y ~ relevel(a, "trt") + x1
  )
  expect_same_run(
    binary,
    estimator = "gcomp",
    outcome_formula = y ~ a + relevel(fc, "v") + x1
  )
  expect_same_run(
    binary,
    estimator = "gcomp",
    outcome_formula = y ~ a + droplevels(fc) + x1
  )
  expect_same_run(
    binary,
    estimator = "ipw",
    exposure_formula = a ~ relevel(fc, "v") + x1
  )
  skip_if_not_installed("nnet")
  expect_same_run(
    three,
    estimator = "gcomp",
    outcome_formula = y ~ relevel(a3, "q") + x1 + x2
  )
  expect_same_run(
    three,
    estimator = "ipw",
    exposure_formula = a3 ~ x1 + relevel(fc, "v")
  )
})

test_that("a centered or scaled term follows the rows on any scale", {
  local_quiet()
  data <- sim_eta_good(n = 200)
  data$big <- 1e6 + data$x1
  formulas <- list(
    a ~ I(x1 - mean(x1)) + x2,
    a ~ scale(x1) + x2,
    a ~ I(big - mean(big)) + x2,
    a ~ scale(big) + x2
  )
  for (formula in formulas) {
    res <- withr::with_seed(
      1,
      check_eta_bias(
        data,
        a,
        y,
        c(x1, x2, big),
        estimator = "ipw",
        exposure_formula = formula,
        n_boot = 2
      )
    )
    expect_identical(S7::S7_class(res)@name, "eta_bias_result")
  }
})

test_that("an order-dependent term or a near-constant outside vector is a classed error", {
  local_quiet()
  data <- sim_eta_good(n = 200)
  expect_error(
    fit_eta(data, "ipw", exposure_formula = a ~ cumsum(x1) + x2, n_boot = 2),
    class = "positively_formula_error"
  )
  # Values a few units apart on a scale of billions agree to a small relative
  # tolerance, but they are not values of the rows.
  stamp <- 1.7e9 + stats::runif(nrow(data)) * 5
  expect_error(
    fit_eta(data, "ipw", exposure_formula = a ~ stamp + x2, n_boot = 2),
    class = "positively_formula_error"
  )
  counter <- 1.7e9 + seq_len(nrow(data))
  expect_error(
    fit_eta(data, "ipw", exposure_formula = a ~ counter + x2, n_boot = 2),
    class = "positively_formula_error"
  )
})

test_that("a matrix term compares each of its columns on its own scale", {
  withr::local_seed(2)
  n <- 300
  data <- list(
    a = stats::rbinom(n, 1, 0.5),
    x1 = stats::rnorm(n),
    x2 = stats::rnorm(n),
    stamp = 1.7e9 + stats::runif(n) * 86400 * 30
  )
  z <- stats::rnorm(n)
  ts <- 1.7e9 + stats::runif(n) * 5
  outside <- cbind(ts, z)
  checked <- function(formula) {
    eta_check_formula_rows(formula, "exposure_formula", data, deparse1(formula))
  }
  for (formula in list(
    a ~ x1 + cbind(stamp, z),
    a ~ x1 + cbind(1e9 * x2, z),
    a ~ x1 + cbind(1, ts),
    a ~ x1 + outside
  )) {
    expect_error(checked(formula), class = "positively_formula_error")
  }
  for (formula in list(
    a ~ x1 + cbind(stamp, x2),
    a ~ x1 + poly(stamp, 2),
    a ~ x1 + splines::ns(stamp, 3),
    a ~ poly(x1, x2, degree = 2),
    a ~ cbind(stamp - mean(stamp), x2 - mean(x2)),
    a ~ scale(cbind(stamp, x2)),
    a ~ cbind(1, x1, stamp)
  )) {
    expect_no_error(checked(formula))
  }
})

test_that("a variable of many values on a large scale is compared on its spread", {
  local_quiet()
  data <- sim_eta_good(n = 200)
  offset_counts <- 1e15 + sample.int(4, nrow(data), replace = TRUE)
  expect_error(
    fit_eta(data, "ipw", exposure_formula = a ~ offset_counts + x2, n_boot = 2),
    class = "positively_formula_error"
  )
})

test_that("a formula that fails with a constant from its environment is not told to move it", {
  local_quiet()
  data <- sim_eta_good(n = 200)
  degree <- 400
  error <- expect_error(
    fit_eta(
      data,
      "ipw",
      exposure_formula = a ~ poly(x1, degree) + x2,
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
  expect_no_match(conditionMessage(error), ".covariates", fixed = TRUE)
})

test_that("a summary of the exposure taken inside a formula is a classed error", {
  local_quiet()
  binary <- sim_eta_good(n = 300)
  expect_snapshot_abort(
    fit_eta(
      binary,
      "gcomp",
      outcome_formula = y ~ I(a - mean(a)) + x1 + x2,
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
  continuous <- sim_eta_continuous(n = 200, seed = 1)
  expect_error(
    fit_eta(
      continuous,
      "gcomp",
      exposure_type = "continuous",
      outcome_formula = y ~ I(a - mean(a)) + x1 + x2,
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
  expect_snapshot_abort(
    fit_eta(
      continuous,
      "gcomp",
      exposure_type = "continuous",
      msm_formula = ~ a + I(a > median(a)),
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
  expect_error(
    fit_eta(
      continuous,
      "gcomp",
      exposure_type = "continuous",
      msm_formula = ~ cut(a, c(-Inf, stats::quantile(a, 1:2 / 3), Inf)),
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
  # cut() into a count of cells takes its breaks from the range of the values
  # it is given.
  expect_error(
    fit_eta(
      continuous,
      "gcomp",
      exposure_type = "continuous",
      outcome_formula = y ~ cut(a, 6) + x1 + x2,
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
})

test_that("a summary held fixed by the fit or taken as a constant is evaluated as written", {
  local_quiet()
  binary <- sim_eta_good(n = 300)
  plain <- fit_eta(
    binary,
    "gcomp",
    outcome_formula = y ~ a + x1 + x2,
    n_boot = 2
  )
  scaled <- fit_eta(
    binary,
    "gcomp",
    outcome_formula = y ~ scale(a) + x1 + x2,
    n_boot = 2
  )
  expect_equal(scaled@truth, plain@truth)
  centered <- fit_eta(
    binary,
    "gcomp",
    outcome_formula = y ~ a + I(x1 - mean(x1)) + x2,
    n_boot = 2
  )
  expect_equal(centered@truth, plain@truth)

  continuous <- sim_eta_continuous(n = 200, seed = 1)
  center <- mean(continuous$a)
  breaks <- stats::quantile(continuous$a, 1:2 / 3)
  formulas <- list(
    list(outcome_formula = y ~ I(a - center) + x1 + x2),
    list(msm_formula = ~ I(a - center)),
    list(msm_formula = ~ scale(a)),
    list(msm_formula = ~ poly(a, 2)),
    list(msm_formula = ~ splines::ns(a, 3)),
    list(msm_formula = ~ cut(a, c(-Inf, breaks, Inf)))
  )
  for (formula in formulas) {
    res <- rlang::inject(fit_eta(
      continuous,
      "gcomp",
      exposure_type = "continuous",
      !!!formula,
      n_boot = 2
    ))
    expect_identical(S7::S7_class(res)@name, "eta_bias_result")
  }

  skip_if_not_installed("nnet")
  categorical <- sim_eta_categorical(n = 300)
  res <- fit_eta(
    categorical,
    "gcomp",
    outcome_formula = y ~ relevel(a, "b") + x1 + x2,
    n_boot = 2
  )
  expect_identical(S7::S7_class(res)@name, "eta_bias_result")
})

test_that("a cut at quantiles of the exposure is a classed error however it is labeled", {
  local_quiet()
  continuous <- sim_eta_continuous(n = 200, seed = 1)
  run <- function(...) {
    fit_eta(continuous, "gcomp", exposure_type = "continuous", n_boot = 2, ...)
  }
  msm_formulas <- list(
    ~ cut(
      a,
      stats::quantile(a, 0:4 / 4),
      include.lowest = TRUE,
      labels = FALSE
    ),
    ~ cut(
      a,
      stats::quantile(a, 0:10 / 10),
      include.lowest = TRUE,
      labels = FALSE
    ),
    ~ cut(
      a,
      stats::quantile(a, 0:3 / 3),
      include.lowest = TRUE,
      labels = c("lo", "mid", "hi")
    ),
    ~ as.integer(cut(a, stats::quantile(a, 0:4 / 4), include.lowest = TRUE))
  )
  for (formula in msm_formulas) {
    expect_error(run(msm_formula = formula), class = "positively_formula_error")
  }
  outcome_formulas <- list(
    y ~ cut(
      a,
      stats::quantile(a, 0:4 / 4),
      include.lowest = TRUE,
      labels = FALSE
    ) +
      I(a * x1) +
      x1 +
      x2,
    y ~ cut(
      a,
      stats::quantile(a, 0:10 / 10),
      include.lowest = TRUE,
      labels = FALSE
    ) +
      x1 +
      x2,
    y ~ cut(
      a,
      stats::quantile(a, 0:3 / 3),
      include.lowest = TRUE,
      labels = c("lo", "mid", "hi")
    ) +
      x1 +
      x2,
    y ~ as.integer(cut(a, stats::quantile(a, 0:4 / 4), include.lowest = TRUE)) +
      x1 +
      x2
  )
  for (formula in outcome_formulas) {
    expect_error(
      run(outcome_formula = formula),
      class = "positively_formula_error"
    )
  }
  # With its default labels the same cut was read as a domain error of the
  # projection, after the truth had been sought.
  expect_error(
    run(
      msm_formula = ~ cut(a, stats::quantile(a, 0:3 / 3), include.lowest = TRUE)
    ),
    "must evaluate each row on the values of that row",
    class = "positively_formula_error"
  )
})

test_that("a formula that fails at every other set of exposure values is a classed error", {
  local_quiet()
  continuous <- sim_eta_continuous(n = 200, seed = 1)
  observed_exposure <- continuous$a
  only_observed <- function(values) {
    if (!setequal(values, observed_exposure)) {
      stop("these are not the observed exposure values")
    }
    values
  }
  expect_snapshot_abort(
    fit_eta(
      continuous,
      "gcomp",
      exposure_type = "continuous",
      msm_formula = ~ only_observed(a),
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
})

test_that("a counterfactual level where the outcome formula fails is a classed error", {
  skip_if_not_installed("nnet")
  local_quiet()
  data <- sim_eta_good(n = 300)
  data$a <- withr::with_seed(
    3,
    sample(c(10, 20, 30), nrow(data), replace = TRUE)
  )
  expect_snapshot_abort(
    fit_eta(
      data,
      "gcomp",
      outcome_formula = y ~ relevel(factor(a > 10), "TRUE") + x1 + x2,
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
  nine <- sim_eta_good(n = 300)
  nine$a <- withr::with_seed(3, sample(1:9, nrow(nine), replace = TRUE))
  expect_error(
    fit_eta(
      nine,
      "gcomp",
      exposure_type = "categorical",
      outcome_formula = y ~
        cut(
          a,
          stats::quantile(a, 0:3 / 3),
          include.lowest = TRUE,
          labels = FALSE
        ) +
        x1 +
        x2,
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
})

test_that("a summary of a covariate is a classed error where the outcome model is read on other rows", {
  local_quiet()
  continuous <- sim_eta_continuous(n = 200, seed = 1)
  run <- function(formula) {
    fit_eta(
      continuous,
      "gcomp",
      exposure_type = "continuous",
      outcome_formula = formula,
      n_boot = 2
    )
  }
  expect_snapshot_abort(
    run(y ~ a * I(x1 - mean(x1)) + x2),
    class = "positively_formula_error"
  )
  expect_error(
    run(y ~ a * I(x1 > median(x1)) + x2),
    class = "positively_formula_error"
  )
  expect_error(run(y ~ a + cut(x1, 4) + x2), class = "positively_formula_error")
  center <- mean(continuous$x1)
  breaks <- c(-Inf, stats::quantile(continuous$x1, 1:3 / 4), Inf)
  for (formula in list(
    y ~ a * I(x1 - center) + x2,
    y ~ a * scale(x1) + x2,
    y ~ a * cut(x1, breaks) + x2
  )) {
    expect_identical(S7::S7_class(run(formula))@name, "eta_bias_result")
  }
})

test_that("a summary of the exposure's count in a working model is a classed error", {
  # The working model is evaluated at the nodes of the projection rule, which
  # are not as many values as the observed rows, so a term that divides by the
  # count of the values it is given describes a different model there.
  local_quiet()
  continuous <- sim_eta_continuous(n = 200, seed = 1)
  run <- function(formula) {
    fit_eta(
      continuous,
      "gcomp",
      exposure_type = "continuous",
      msm_formula = formula,
      n_boot = 2
    )
  }
  expect_snapshot_abort(
    run(~ I(a / length(a))),
    class = "positively_formula_error"
  )
  expect_error(
    run(~ I(a / sum(is.finite(a)))),
    "must evaluate each row on the values of that row",
    class = "positively_formula_error"
  )
  # The same scale written as a constant reads each value alone.
  scaled <- run(~ I(a / 200))
  plain <- run(~a)
  expect_equal(
    unname(scaled@truth),
    200 * unname(plain@truth),
    tolerance = 1e-6
  )
})

test_that("a formula that cannot be evaluated on part of the rows is a classed error", {
  local_quiet()
  continuous <- sim_eta_continuous(n = 200, seed = 1)
  every_row <- function(x) {
    if (length(x) != 200L) {
      stop("needs every one of the 200 rows")
    }
    x
  }
  expect_snapshot_abort(
    fit_eta(
      continuous,
      "gcomp",
      exposure_type = "continuous",
      outcome_formula = y ~ a + every_row(x1) + x2,
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
  expect_error(
    fit_eta(
      continuous,
      "gcomp",
      exposure_type = "continuous",
      outcome_formula = y ~ a + every_row(x1) + x2,
      n_boot = 2
    ),
    "could not be evaluated on either half",
    class = "positively_formula_error"
  )
  expect_error(
    fit_eta(
      continuous,
      "gcomp",
      exposure_type = "continuous",
      msm_formula = ~ every_row(a),
      n_boot = 2
    ),
    "could not be evaluated on either half",
    class = "positively_formula_error"
  )
})

test_that("an outcome model without the exposure has no effect on a continuous exposure, as on a discrete one", {
  skip_on_cran()
  local_quiet()
  binary <- sim_eta_good(n = 300)
  continuous <- sim_eta_continuous(n = 200, seed = 1)
  for (formula in list(y ~ 1, y ~ 0)) {
    discrete <- fit_eta(binary, "gcomp", outcome_formula = formula, n_boot = 5)
    expect_equal(unname(discrete@truth), 0)
    for (estimator in c("gcomp", "ipw")) {
      res <- fit_eta(
        continuous,
        estimator,
        exposure_type = "continuous",
        outcome_formula = formula,
        n_boot = 5
      )
      expect_identical(names(res@truth), "a")
      expect_equal(unname(res@truth), 0)
      expect_true(all(is.finite(res@results$bias)))
    }
  }
  # A curve that does not vary with the exposure projects onto the intercept
  # alone, so the truth and every g-computation estimate are exactly zero, and
  # the bias and spread are too, as on the discrete path. A bias of zero over a
  # spread of zero is NaN in `bias_to_sd` there as well.
  for (formula in list(y ~ 1, y ~ 0, y ~ x1 + x2)) {
    discrete <- fit_eta(binary, "gcomp", outcome_formula = formula, n_boot = 5)
    for (msm_formula in list(~a, ~ a + I(a^2))) {
      res <- fit_eta(
        continuous,
        "gcomp",
        exposure_type = "continuous",
        outcome_formula = formula,
        msm_formula = msm_formula,
        n_boot = 5
      )
      expect_identical(unname(res@truth), rep(0, length(res@truth)))
      expect_identical(res@results$bias, rep(0, nrow(res@results)))
      expect_identical(res@results$boot_sd, rep(0, nrow(res@results)))
      expect_identical(
        is.nan(res@results$bias_to_sd),
        is.nan(rep(discrete@results$bias_to_sd, nrow(res@results)))
      )
    }
  }
})

test_that("an outcome model without the exposure still needs an identified working model", {
  # A working model can be full rank on the observed exposure and still have no
  # unique projection over the range the truth is integrated over, here an
  # indicator whose threshold lies beyond every node of the rule. A curve that
  # does not vary with the exposure is no exception, so both estimators report
  # the working model rather than a truth of zero or a run with every draw
  # dropped.
  local_quiet()
  withr::local_seed(11)
  n <- 300
  x1 <- stats::rnorm(n)
  x2 <- stats::rnorm(n)
  a <- exp(0.5 * x1 + stats::rnorm(n, sd = 1.1))
  data <- tibble::tibble(a = a, y = x1 + x2 + stats::rnorm(n), x1 = x1, x2 = x2)
  top <- sort(a, decreasing = TRUE)[1:2]
  cut_at <- mean(top)
  expect_gt(cut_at, mean(a) + 6 * stats::sd(a))
  for (estimator in c("gcomp", "ipw")) {
    for (formula in list(y ~ x1 + x2, y ~ a + x1 + x2)) {
      expect_error(
        fit_eta(
          data,
          estimator,
          exposure_type = "continuous",
          outcome_formula = formula,
          msm_formula = ~ a + I(a > cut_at),
          n_boot = 5,
          seed = 3
        ),
        class = "positively_domain_error"
      )
    }
  }
})

test_that("a formula that fails on one half of the rows is examined on the other", {
  local_quiet()
  continuous <- sim_eta_continuous(n = 200, seed = 1)
  first_x1 <- continuous$x1[[1]]
  on_first_half <- function(x) {
    length(x) == 100L && identical(x[[1]], first_x1)
  }
  not_first_half <- function(x) {
    if (on_first_half(x)) {
      stop("fails on the first half of the rows")
    }
    x
  }
  res <- fit_eta(
    continuous,
    "gcomp",
    exposure_type = "continuous",
    outcome_formula = y ~ a + not_first_half(x1) + x2,
    n_boot = 2
  )
  expect_identical(S7::S7_class(res)@name, "eta_bias_result")
  # The half that builds is still read, so a summary of a covariate taken over
  # it is caught although the other half fails.
  centered_off_first_half <- function(x) {
    if (on_first_half(x)) {
      stop("fails on the first half of the rows")
    }
    x - mean(x)
  }
  expect_error(
    fit_eta(
      continuous,
      "gcomp",
      exposure_type = "continuous",
      outcome_formula = y ~ a + centered_off_first_half(x1) + x2,
      n_boot = 2
    ),
    "must evaluate each row on the values of that row",
    class = "positively_formula_error"
  )
})

test_that("an outcome model with no residual degrees of freedom is a classed error", {
  local_quiet()
  withr::local_seed(1)
  n <- 200
  data <- data.frame(x1 = stats::rnorm(n), x2 = stats::rnorm(n))
  data$a <- stats::rbinom(n, 1, stats::plogis(data$x1))
  data$y <- data$a + data$x1 + stats::rnorm(n)
  breaks <- c(-Inf, sort(data$x1[-1]), Inf)
  expect_snapshot_abort(
    fit_eta(
      data,
      "gcomp",
      outcome_formula = y ~ a + cut(x1, breaks) + x2,
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
  # A saturated fit reproduces every observed outcome, so resampling its
  # residuals draws outcomes with no noise, and a saturated logistic fit
  # separates the outcomes at fitted probabilities of zero and one. Neither
  # leaves a bootstrap outcome to draw.
  expect_error(
    fit_eta(
      data,
      "gcomp",
      outcome_formula = y ~ a + cut(x1, breaks) + x2,
      error_dist = "empirical",
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
  binary_outcome <- data
  binary_outcome$y <- stats::rbinom(n, 1, stats::plogis(data$a + data$x1))
  expect_error(
    fit_eta(
      binary_outcome,
      "gcomp",
      outcome_formula = y ~ a + cut(x1, breaks) + x2,
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
  continuous <- data
  continuous$a <- data$x1 + stats::rnorm(n)
  expect_error(
    fit_eta(
      continuous,
      "gcomp",
      exposure_type = "continuous",
      outcome_formula = y ~ a + cut(x1, breaks) + x2,
      error_dist = "empirical",
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
  # One or two residual degrees of freedom leave outcome variation to draw, so
  # those fits run under resampled residuals and with a binary outcome alike.
  for (drop in 3:4) {
    fewer <- c(-Inf, sort(data$x1[-seq_len(drop)]), Inf)
    formula <- y ~ a + cut(x1, fewer) + x2
    expect_identical(
      stats::lm(formula, data = data)$df.residual,
      as.integer(drop - 2L)
    )
    empirical <- fit_eta(
      data,
      "gcomp",
      outcome_formula = formula,
      error_dist = "empirical",
      n_boot = 2
    )
    expect_true(all(is.finite(empirical@results$bias)))
    binary <- fit_eta(
      binary_outcome,
      "gcomp",
      outcome_formula = formula,
      n_boot = 2
    )
    expect_true(all(is.finite(binary@results$bias)))
  }
})

test_that("a working model of an exposure far from zero is fitted as one near zero", {
  local_quiet()
  continuous <- sim_eta_continuous(n = 200, seed = 1)
  near <- fit_eta(continuous, "gcomp", exposure_type = "continuous", n_boot = 2)
  for (offset in c(1e5, 2000)) {
    far <- continuous
    far$a <- far$a + offset
    shifted <- fit_eta(far, "gcomp", exposure_type = "continuous", n_boot = 2)
    expect_equal(shifted@truth[["a"]], near@truth[["a"]], tolerance = 1e-6)
  }
  narrow <- continuous
  narrow$a <- 2000 + narrow$a / 100
  expect_no_error(
    fit_eta(narrow, "gcomp", exposure_type = "continuous", n_boot = 2)
  )
})

test_that("a constant read from a list is not told to move to the covariates", {
  local_quiet()
  data <- sim_eta_good(n = 200)
  settings <- list(degree = 400)
  error <- expect_error(
    fit_eta(
      data,
      "ipw",
      exposure_formula = a ~ poly(x1, settings$degree) + x2,
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
  expect_no_match(conditionMessage(error), ".covariates", fixed = TRUE)
})

test_that("a formula that fails on the columns keeps its own error", {
  local_quiet()
  data <- sim_eta_good(n = 200)
  expect_snapshot_abort(
    fit_eta(
      data,
      "ipw",
      exposure_formula = a ~ poly(x1, 400) + x2,
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
  continuous <- sim_eta_continuous(n = 200, seed = 1)
  expect_snapshot_abort(
    fit_eta(
      continuous,
      "gcomp",
      exposure_type = "continuous",
      msm_formula = ~ relevel(factor(a > 0), "nope"),
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
})

test_that("a formula that fails only on reordered rows is named as a whole", {
  local_quiet()
  data <- sim_eta_good(n = 200)
  observed_x1 <- data$x1
  in_order <- function(x) {
    if (!identical(x, observed_x1)) {
      stop("the rows are out of order")
    }
    x
  }
  expect_snapshot_abort(
    fit_eta(
      data,
      "ipw",
      exposure_formula = a ~ in_order(x1) + x2,
      n_boot = 2
    ),
    class = "positively_formula_error"
  )
})

test_that("a sweep headline with no estimate at any level says so once", {
  local_quiet()
  data <- sim_eta_violation(n = 400, seed = 1)
  swept <- fit_eta(data, "ipw", truncation_grid = c(0, 0.05), n_boot = 20)
  results <- swept@results
  results$bias <- NaN
  results$bias_to_sd <- NaN
  swept@results <- results
  headline <- rendered_text(diagnostic_headline(swept))
  expect_match(headline, "every bootstrap draw was dropped", fixed = TRUE)
  expect_match(headline, "2 truncation levels", fixed = TRUE)
  expect_length(gregexpr("no estimate", headline, fixed = TRUE)[[1]], 1)
})

test_that("an outcome formula undefined at observed exposures is a classed error", {
  local_quiet()
  data <- sim_eta_continuous(n = 200, seed = 1)
  expect_snapshot_abort(
    fit_eta(
      data,
      "ipw",
      exposure_type = "continuous",
      outcome_formula = y ~ log(a) + x1 + x2,
      n_boot = 5
    ),
    class = "positively_domain_error"
  )
})

test_that("a working-model term constant over the observed exposure is a classed error", {
  local_quiet()
  data <- sim_eta_continuous(n = 200, seed = 1)
  expect_snapshot_abort(
    fit_eta(
      data,
      "gcomp",
      exposure_type = "continuous",
      msm_formula = ~ I(a > 100),
      n_boot = 5
    ),
    class = "positively_formula_error"
  )
})

test_that("a working model with no projection over the drawn range is a classed error", {
  local_quiet()
  withr::local_seed(5)
  n <- 2000
  w <- stats::rnorm(n)
  # One exposure far in the tail separates the indicator on the observed data,
  # but the normal law the exposure is drawn from never reaches it, so the
  # indicator is zero wherever the projection is taken.
  a <- c(stats::rnorm(n - 1), 50)
  y <- a + w + stats::rnorm(n)
  data <- data.frame(a = a, y = y, w = w)
  expect_lt(mean(a) + 6 * sqrt(mean((a - mean(a))^2)), 10)
  expect_snapshot_abort(
    withr::with_seed(
      1,
      check_eta_bias(
        data,
        a,
        y,
        w,
        estimator = "gcomp",
        exposure_type = "continuous",
        msm_formula = ~ I(a > 10),
        n_boot = 5
      )
    ),
    class = "positively_domain_error"
  )
})

test_that("an uncapped ipw run notes weights with no finite variance", {
  withr::local_options(positively.quiet = FALSE)
  # A conditional standard deviation of 1 against a marginal variance near 3
  # puts the marginal variance past twice the conditional one, where the
  # stabilized normal density ratio has no finite second moment.
  sharp <- sim_eta_continuous(n = 200, conditional_sd = 1, seed = 1)
  expect_message(
    fit_eta(sharp, "ipw", exposure_type = "continuous", n_boot = 5),
    "no finite variance"
  )

  # G-computation reads no weight, and a cap at every level bounds the weight,
  # so neither has a heavy-tailed weight to report.
  expect_no_message(
    fit_eta(sharp, "gcomp", exposure_type = "continuous", n_boot = 5)
  )
  expect_no_message(
    fit_eta(
      sharp,
      "ipw",
      exposure_type = "continuous",
      truncation_grid = 0.05,
      n_boot = 5
    )
  )

  # A conditional standard deviation of 3 leaves the marginal variance near 11,
  # well under twice the conditional variance of 9.
  wide <- sim_eta_continuous(n = 200, conditional_sd = 3, seed = 1)
  expect_no_message(
    fit_eta(wide, "ipw", exposure_type = "continuous", n_boot = 5)
  )
})

test_that("the infinite weight variance note is stable", {
  withr::local_options(positively.quiet = FALSE)
  data <- sim_eta_continuous(n = 200, conditional_sd = 1, seed = 1)
  expect_snapshot(
    res <- fit_eta(data, "ipw", exposure_type = "continuous", n_boot = 5)
  )
})

test_that("the default continuous fixture has weights of finite variance", {
  skip_on_cran()
  withr::local_options(positively.quiet = FALSE)
  data <- sim_eta_continuous(n = 600, seed = 1)
  ps <- stats::lm(a ~ x1 + x2, data = data)
  marginal_variance <- mean((data$a - mean(data$a))^2)
  conditional_variance <- mean(stats::residuals(ps)^2)
  expect_lt(marginal_variance, 2 * conditional_variance)

  # Inside that region the uncapped weighting estimator carries no note, and its
  # bias is the small finite-sample bias of a weighting estimator rather than
  # the large one a heavy-tailed weight leaves at a few hundred draws.
  expect_no_message(
    ipw <- fit_eta(data, "ipw", exposure_type = "continuous", n_boot = 200),
    message = "no finite variance"
  )
  expect_lt(abs(bias_of(ipw)), 0.05)
})

test_that("a wide treatment mechanism leaves continuous ETA.Bias near zero", {
  local_quiet()
  # A conditional standard deviation of 3 against a marginal one near 3.3 leaves
  # the density ratio close to one everywhere, which is the continuous reading
  # of good overlap.
  data <- sim_eta_continuous(n = 600, conditional_sd = 3, seed = 1)
  ipw <- fit_eta(data, "ipw", exposure_type = "continuous", n_boot = 100)
  gcomp <- fit_eta(data, "gcomp", exposure_type = "continuous", n_boot = 100)

  expect_lt(abs(bias_of(ipw)), 0.05)
  expect_lt(abs(bias_of(gcomp)), 0.02)
})

test_that("a sharp treatment mechanism inflates ipw and leaves gcomp flat", {
  local_quiet()
  # A conditional standard deviation of 0.6 puts the density ratio below the
  # sqrt(2) threshold where its variance stops being finite, so a handful of
  # draws carry most of the weight.
  data <- sim_eta_continuous(n = 600, conditional_sd = 0.6, seed = 1)
  grid <- c(0, 0.05)
  ipw <- fit_eta(
    data,
    "ipw",
    exposure_type = "continuous",
    truncation_grid = grid,
    n_boot = 100
  )
  gcomp <- fit_eta(
    data,
    "gcomp",
    exposure_type = "continuous",
    truncation_grid = grid,
    n_boot = 100
  )

  uncapped <- ipw@results$truncation_upper == Inf
  bias_uncapped <- ipw@results$bias[uncapped]
  bias_capped <- ipw@results$bias[!uncapped]

  expect_gt(bias_uncapped, 0.15)
  expect_gt(bias_uncapped, 3 * ipw@results$mc_se[uncapped])

  # G-computation reads no weight, so the cap cannot move it and its residual
  # bias is Monte Carlo noise.
  expect_lt(max(abs(gcomp@results$bias)), 0.05)
  expect_equal(diff(gcomp@results$bias), 0)
  expect_gt(abs(bias_uncapped), 10 * max(abs(gcomp@results$bias)))

  # Capping the weight trades more bias for a tighter bootstrap spread, the same
  # trade the binary truncation sweep reports.
  expect_gt(abs(bias_capped - bias_uncapped), 0.05)
})

# ---- Multi-term and continuous views ---------------------------------------
# Two things about a multi-term or continuous run reach the figures. The
# estimand gains a term dimension, so the views have to keep the terms apart
# rather than overlay them, and a continuous run reports no probability bound,
# so a truncation level is identified by the grid point that produced it rather
# than by a lower bound that is missing at every level. The blocks below read
# the built plot rather than the recorded image, so what they pin is the
# structure the figures are drawn from.

# The facet keys a built plot carries. ggplot2 spells its own layout bookkeeping
# columns in upper case, so dropping those leaves the variables the faceting was
# built on, whatever they are named.
facet_keys <- function(built) {
  layout <- built$layout$layout
  layout[!grepl("^[A-Z_]+$", names(layout))]
}

# Built layers are read by what draws them rather than by the order they were
# added in: points carry a shape, reference lines carry an intercept, and a
# histogram carries a count.
point_layer <- function(built) {
  Filter(function(layer) "shape" %in% names(layer), built$data)[[1]]
}

xintercept_layer <- function(built) {
  Filter(function(layer) "xintercept" %in% names(layer), built$data)[[1]]
}

histogram_layer <- function(built) {
  Filter(function(layer) "count" %in% names(layer), built$data)[[1]]
}

# The bootstrap draws each panel of a built plot holds.
draws_per_panel <- function(built) {
  counts <- histogram_layer(built)
  unname(vapply(split(counts$count, counts$PANEL), sum, numeric(1)))
}

# Every strip label a plot will draw, with the labeller already applied. The
# labeller is applied to the built layout by hand rather than through
# ggplot2::get_strip_labels(), which the declared ggplot2 floor of 3.5.0
# predates. A grid renders its columns and then its rows, a wrap its one
# dimension, which is the order and the content get_strip_labels() reports.
strip_labels <- function(plot) {
  built <- ggplot2::ggplot_build(plot)
  params <- built$layout$facet_params
  keys <- facet_keys(built)
  dimensions <- if (inherits(built$layout$facet, "FacetGrid")) {
    list(cols = names(params$cols), rows = names(params$rows))
  } else {
    list(cols = names(params$facets))
  }
  labeller <- match.fun(params$labeller)
  rendered <- lapply(names(dimensions), function(type) {
    vars <- intersect(names(keys), dimensions[[type]])
    if (length(vars) == 0) {
      return(NULL)
    }
    # A labeller built with .rows or .cols reads the margin it is handed off
    # this attribute, so a dimension is tagged before it is rendered.
    margin <- unique(keys[vars])
    attr(margin, "type") <- type
    labeller(margin)
  })
  as.character(unlist(rendered))
}

test_that("the categorical bootstrap view holds one facet per term and level", {
  skip_on_cran()
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_categorical(n = 200, seed = 1)
  res <- fit_eta(
    data,
    "ipw",
    exposure_type = "categorical",
    truncation_grid = c(0, 0.05, 0.1),
    n_boot = 20
  )

  built <- ggplot2::ggplot_build(ggplot2::autoplot(res, type = "bootstrap"))
  keys <- facet_keys(built)

  # Two terms across three levels is six cells, and each cell is a panel of its
  # own: pooling a level's terms into one panel puts the bootstrap
  # distributions of two different estimands in one histogram.
  expect_identical(nrow(keys), 6L)
  expect_identical(nrow(unique(keys)), 6L)
  expect_true("term" %in% names(keys))
  expect_setequal(as.character(keys$term), c("b - a", "c - a"))

  # Every panel holds one cell's draws, so no panel counts a draw twice.
  expect_identical(draws_per_panel(built), rep(20, 6L))
})

test_that("each categorical bootstrap facet marks its own term's truth", {
  skip_on_cran()
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_categorical(n = 200, seed = 1)
  res <- fit_eta(
    data,
    "ipw",
    exposure_type = "categorical",
    truncation_grid = c(0, 0.05, 0.1),
    n_boot = 20
  )

  built <- ggplot2::ggplot_build(ggplot2::autoplot(res, type = "bootstrap"))
  layout <- built$layout$layout
  truths <- xintercept_layer(built)

  # The truth is per term, so one line per panel. A truth drawn from the whole
  # named vector puts every term's line in every panel, which reads as a second
  # target the panel's estimator was never aimed at.
  expect_identical(nrow(truths), nrow(layout))
  expect_true("term" %in% names(layout))

  terms <- as.character(layout[["term"]])
  for (panel in seq_along(terms)) {
    drawn <- truths$xintercept[truths$PANEL == layout$PANEL[[panel]]]
    expect_equal(drawn, res@truth[[terms[[panel]]]])
  }
})

test_that("the categorical sweep view draws one line per term", {
  skip_on_cran()
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_categorical(n = 200, seed = 1)
  res <- fit_eta(
    data,
    "ipw",
    exposure_type = "categorical",
    truncation_grid = c(0, 0.05, 0.1),
    n_boot = 20
  )

  plot <- ggplot2::autoplot(res, type = "sweep")
  built <- ggplot2::ggplot_build(plot)
  points <- point_layer(built)

  # A categorical run sweeps a probability bound, so the axis is the one the
  # binary sweep reads.
  expect_identical(built$plot$labels$x, "Truncation lower bound")

  # Terms are told apart by color, with a key that names them, rather than
  # joined into one line that walks the grid once per term.
  guide <- ggplot2::get_guide_data(plot, "colour")
  expect_setequal(as.character(guide$.label), c("b - a", "c - a"))
  expect_length(unique(points$colour), 2L)
  expect_length(unique(points$group), 2L)

  # Each term's line carries that term's bias across the grid.
  for (term in unique(res@results$term)) {
    rows <- res@results[res@results$term == term, ]
    rows <- rows[order(rows$truncation_lower), ]
    drawn <- points[points$colour %in% guide$colour[guide$.label == term], ]
    drawn <- drawn[order(drawn$x), ]
    expect_equal(drawn$x, rows$truncation_lower)
    expect_equal(drawn$y, rows$bias)
  }
})

test_that("a one-term binary sweep keeps its axis and draws no key", {
  local_quiet()
  data <- sim_eta_good(n = 200, seed = 1)
  res <- fit_eta(
    data,
    "ipw",
    truncation_grid = c(0, 0.05, 0.1),
    n_boot = 20
  )

  plot <- ggplot2::autoplot(res, type = "sweep")
  built <- ggplot2::ggplot_build(plot)

  # A binary run sweeps a probability bound and holds one term, which needs no
  # key to tell terms apart, so the term dimension leaves this figure as it is.
  expect_identical(built$plot$labels$x, "Truncation lower bound")
  expect_null(ggplot2::get_guide_data(plot, "colour"))
  expect_equal(point_layer(built)$x, c(0, 0.05, 0.1))
})

test_that("the continuous sweep reads its axis from the truncation grid", {
  local_quiet()
  data <- sim_eta_continuous(n = 200, seed = 1)
  grid <- c(0, 0.05, 0.1)
  res <- fit_eta(
    data,
    "ipw",
    exposure_type = "continuous",
    truncation_grid = grid,
    n_boot = 20
  )

  plot <- ggplot2::autoplot(res, type = "sweep")
  built <- ggplot2::ggplot_build(plot)
  points <- point_layer(built)

  # A continuous run caps a weight rather than bounding a probability, so the
  # lower bound is missing at every level and the sweep is drawn against the
  # grid points the caller swept. Reading the missing column leaves the panel
  # empty.
  expect_identical(res@params$truncation_grid, grid)
  expect_false(anyNA(points$x))
  expect_equal(points$x, grid)
  expect_equal(points$y, res@results$bias)

  # The axis names what it carries, the upper-tail probability above the cap on
  # the weights rather than a probability bound or the quantile the cap sits
  # at.
  expect_no_match(built$plot$labels$x, "Truncation lower bound", fixed = TRUE)
  expect_identical(
    built$plot$labels$x,
    "Upper-tail probability above the weight cap"
  )
})

test_that("the continuous bootstrap view holds one facet per level", {
  skip_on_cran()
  local_quiet()
  data <- sim_eta_continuous(n = 200, seed = 1)
  res <- fit_eta(
    data,
    "ipw",
    exposure_type = "continuous",
    truncation_grid = c(0, 0.05, 0.1),
    n_boot = 20
  )

  plot <- ggplot2::autoplot(res, type = "bootstrap")
  built <- ggplot2::ggplot_build(plot)

  # Three levels are three panels. Keying the facet on a bound a continuous run
  # never reports collapses the three bootstrap distributions into one panel
  # labeled for a missing value, which hides that the levels differ at all.
  expect_identical(nrow(built$layout$layout), 3L)
  expect_false(anyNA(unlist(facet_keys(built))))
  expect_false(any(grepl("NA", strip_labels(plot), fixed = TRUE)))
  expect_identical(draws_per_panel(built), rep(20, 3L))

  # Each strip names the upper-tail probability above its cap, and an entry of
  # zero applies no cap at all rather than a cap at the largest weight.
  labels <- c("no cap", "upper tail = 0.05", "upper tail = 0.1")
  expect_identical(setdiff(strip_labels(plot), "a"), labels)
  frame <- pull_plot_data(res, type = "bootstrap")
  expect_identical(levels(frame$label), labels)
  expect_identical(as.character(unique(frame$label)), labels)
})

test_that("the sweep view refuses a single-level multi-term or continuous run", {
  skip_on_cran()
  local_quiet()
  skip_if_not_installed("nnet")
  categorical <- fit_eta(
    sim_eta_categorical(n = 200, seed = 1),
    "ipw",
    exposure_type = "categorical",
    n_boot = 20
  )
  continuous <- fit_eta(
    sim_eta_continuous(n = 200, seed = 1),
    "ipw",
    exposure_type = "continuous",
    n_boot = 20
  )

  # A multi-term run at one truncation level has one row per term and still no
  # sweep to draw, so the refusal reads the level count rather than the row
  # count, and it says what the binary refusal says.
  expect_error(
    ggplot2::autoplot(categorical, type = "sweep"),
    "more than one level",
    class = "positively_sweep_absent_error"
  )
  expect_error(
    ggplot2::autoplot(continuous, type = "sweep"),
    "more than one level",
    class = "positively_sweep_absent_error"
  )
  # A continuous grid entry is the upper-tail probability above its cap, so
  # the refusal asks for several of those rather than for quantile levels.
  refusal <- function(res) {
    cnd <- expect_error(
      ggplot2::autoplot(res, type = "sweep"),
      class = "positively_sweep_absent_error"
    )
    gsub("\\s+", " ", conditionMessage(cnd))
  }
  expect_match(refusal(continuous), "multiple upper-tail probabilities")
  expect_match(refusal(categorical), "multiple lower bounds")
})

test_that("plot() draws the multi-term and continuous views", {
  skip_on_cran()
  local_quiet()
  local_null_device()
  skip_if_not_installed("nnet")
  categorical <- fit_eta(
    sim_eta_categorical(n = 200, seed = 1),
    "ipw",
    exposure_type = "categorical",
    truncation_grid = c(0, 0.05, 0.1),
    n_boot = 20
  )
  continuous <- fit_eta(
    sim_eta_continuous(n = 200, seed = 1),
    "ipw",
    exposure_type = "continuous",
    truncation_grid = c(0, 0.05, 0.1),
    n_boot = 20
  )

  # Both entry points draw the same views, so the type argument reaches the
  # multi-term and continuous shapes through the dots as it does the binary one.
  expect_identical(plot(categorical, type = "bootstrap"), categorical)
  expect_identical(plot(categorical, type = "sweep"), categorical)
  expect_identical(plot(continuous, type = "bootstrap"), continuous)
  expect_identical(plot(continuous, type = "sweep"), continuous)
})

test_that("the categorical ETA bias views render as expected", {
  local_quiet()
  announce_doppelganger(
    "ETA bias categorical bootstrap grid",
    "ETA bias categorical truncation sweep"
  )
  skip_if_not_installed("nnet")
  res <- fit_eta(
    sim_eta_categorical(n = 200, seed = 1),
    "ipw",
    exposure_type = "categorical",
    truncation_grid = c(0, 0.05, 0.1),
    n_boot = 20
  )

  expect_doppelganger(
    "ETA bias categorical bootstrap grid",
    ggplot2::autoplot(res, type = "bootstrap")
  )
  expect_doppelganger(
    "ETA bias categorical truncation sweep",
    ggplot2::autoplot(res, type = "sweep")
  )
})

test_that("the continuous ETA bias sweep renders as expected", {
  local_quiet()
  res <- fit_eta(
    sim_eta_continuous(n = 200, seed = 1),
    "ipw",
    exposure_type = "continuous",
    truncation_grid = c(0, 0.05, 0.1),
    n_boot = 20
  )

  expect_doppelganger(
    "ETA bias continuous truncation sweep",
    ggplot2::autoplot(res, type = "sweep")
  )
})

# ---- User formulas --------------------------------------------------------
# A user formula is evaluated the way stats::lm() evaluates it. A term that
# computes a basis from the data, such as ns(), poly(), or scale(), keeps the
# basis the observed fit built when it predicts at other rows, as predict()
# does, and a discrete exposure enters a user outcome formula as supplied rather
# than as the codes the treatment model is fitted on.

test_that("predictions at resampled rows keep the observed fit's basis", {
  withr::local_seed(3)
  n <- 150
  w <- stats::rexp(n)
  a <- 0.5 * w + stats::rnorm(n)
  y <- a * w^2 + stats::rnorm(n)
  data <- data.frame(a = a, y = y, w = w)
  spec <- eta_spec(data$a, "continuous", exposure_name = "a")
  idx <- sample.int(n, n, replace = TRUE)
  values <- stats::rnorm(n)
  newdata <- data.frame(a = values, w = data$w[idx])

  # Rebuilding any of these bases on the resampled rows would move the knots,
  # the orthogonalization, or the centering, and apply the observed coefficients
  # to a different basis.
  forms <- list(
    y ~ a * splines::ns(w, 3),
    y ~ a + stats::poly(w, 2),
    y ~ a * scale(w)
  )
  for (form in forms) {
    formulas <- resolve_eta_formulas(NULL, form, "a", "y", "w")
    fitters <- eta_fitters_formula(
      data["w"],
      "a",
      "y",
      stats::gaussian(),
      formulas,
      spec
    )
    observed <- fitters$observed(data$a, data$y)
    expected <- stats::predict(stats::lm(form, data = data), newdata = newdata)
    expect_equal(observed$predict_at(idx, values), unname(expected))
  }
})

test_that("a data-dependent basis of a continuous exposure is supported", {
  skip_on_cran()
  local_quiet()
  data <- sim_eta_continuous(n = 300, conditional_sd = 1.5, seed = 3)
  data$y <- data$y + 0.5 * data$a^2
  fit <- function(formula) {
    fit_eta(
      data,
      "gcomp",
      exposure_type = "continuous",
      outcome_formula = formula,
      n_boot = 10
    )
  }
  raw <- fit(y ~ a + I(a^2) + x1 + x2)
  orthogonal <- fit(y ~ stats::poly(a, 2) + x1 + x2)

  # The two outcome models span the same columns, so once each prediction
  # reuses the basis its own fit built they make the same predictions, and the
  # truth and every bootstrap estimate agree.
  expect_equal(orthogonal@truth, raw@truth)
  expect_equal(orthogonal@boot_estimates, raw@boot_estimates)
})

test_that("a data-dependent working-model basis is fixed at the observed exposure", {
  local_quiet()
  data <- sim_eta_continuous(n = 300, conditional_sd = 1.5, seed = 3)
  fit <- function(msm_formula) {
    fit_eta(
      data,
      "ipw",
      exposure_type = "continuous",
      msm_formula = msm_formula,
      n_boot = 10
    )
  }
  linear <- fit(~a)
  scaled <- fit(~ scale(a))

  # scale() centers and scales by the observed exposure. Holding that fixed
  # across the quadrature nodes and every bootstrap draw makes the scaled slope
  # the linear one times the standard deviation of the observed exposure,
  # in the truth and in every draw alike.
  spread <- stats::sd(data$a)
  expect_equal(unname(scaled@truth), unname(linear@truth) * spread)
  expect_equal(
    scaled@boot_estimates[[1]],
    linear@boot_estimates[[1]] * spread
  )
})

test_that("a user outcome formula reads a discrete exposure as supplied", {
  local_quiet()
  data <- sim_eta_good(n = 300, seed = 1)
  data$a <- data$a + 1
  formula <- y ~ I(a == 2) + x1 + x2
  res <- fit_eta(data, "gcomp", outcome_formula = formula, n_boot = 10)

  # The exposure is coded 1 and 2, so a term written in that coding picks out
  # the second level exactly as lm() reads it.
  expected <- stats::coef(stats::lm(formula, data = data))[["I(a == 2)TRUE"]]
  expect_equal(unname(res@truth), expected)

  # A character exposure is read by its labels.
  data$a <- ifelse(data$a == 2, "treated", "control")
  labeled <- fit_eta(
    data,
    "gcomp",
    outcome_formula = y ~ I(a == "treated") + x1 + x2,
    n_boot = 10
  )
  expect_equal(unname(labeled@truth), expected)
  expect_identical(labeled@results$term, "treated - control")
})

test_that("a user outcome formula reads a numeric exposure of three levels linearly", {
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_categorical(n = 300, seed = 1)
  data$a <- as.integer(data$a) - 1
  formula <- y ~ a + x1 + x2
  res <- fit_eta(
    data,
    "gcomp",
    exposure_type = "categorical",
    outcome_formula = formula,
    n_boot = 10
  )

  # A numeric exposure in a user formula is the number lm() sees, so the
  # outcome model is linear in it and the contrast of level 2 against level 0 is
  # twice that of level 1.
  slope <- stats::coef(stats::lm(formula, data = data))[["a"]]
  expect_equal(unname(res@truth), c(slope, 2 * slope))
})

# ---- Function-valued estimators ---------------------------------------------
# `estimator` also takes an estimator of the caller's own: a bare function, or a
# named length-one list whose name labels it. The function is handed one
# bootstrap dataset per draw, in the terms the caller supplied the data in, and
# returns one number per estimand term. Nothing else about the run changes: the
# truth is still G-computation under the observed fit, and the draws are
# generated before any estimate is formed, so a function that spells a built-in
# estimator out sees the same datasets that built-in sees and has to reproduce
# it.

# The three replicas below are those spellings. Each mirrors the arithmetic of
# one built-in path in terms of the data frame the function receives, so a
# disagreement with the built-in is a disagreement about the datasets, the
# truth, or the summaries rather than about the estimator.

# The stabilized-weight working-model slope, which is continuous `ipw`: a normal
# treatment mechanism with the pooled maximum-likelihood residual spread, the
# density ratio f(A) / f(A | W) under it, and the weighted least-squares fit of
# the outcome on the working model linear in the exposure.
replica_continuous_ipw <- function(.data) {
  ps <- stats::lm(a ~ x1 + x2, data = .data)
  fitted <- stats::fitted(ps)
  sigma <- sqrt(mean(stats::residuals(ps)^2))
  center <- mean(.data$a)
  weights <- stats::dnorm(.data$a, center, sqrt(mean((.data$a - center)^2))) /
    stats::dnorm(.data$a, fitted, sigma)
  design <- cbind(1, .data$a)
  stats::lm.wfit(design, .data$y, weights)$coefficients[[2]]
}

# The per-level Hajek contrasts against the reference level, which is
# categorical `ipw`, over a multinomial-logit treatment mechanism. The return is
# unnamed, so it is read in term order.
replica_categorical_ipw <- function(.data) {
  fit <- nnet::multinom(a ~ x1 + x2, data = .data, trace = FALSE)
  probabilities <- stats::fitted(fit)
  mean_at <- function(label) {
    weights <- (.data$a == label) / probabilities[, label]
    sum(weights * .data$y) / sum(weights)
  }
  reference <- mean_at("a")
  c(mean_at("b") - reference, mean_at("c") - reference)
}

# The G-computation contrast at two levels: an outcome regression, counterfactual
# predictions with the exposure set to each level in turn, and the mean
# difference. Reading the levels off the delivered column is what makes this a
# statement about the exposure arriving as its own levels.
replica_binary_gcomp <- function(.data) {
  fit <- stats::lm(y ~ a + x1 + x2, data = .data)
  labels <- levels(.data$a)
  mean_at <- function(label) {
    frame <- .data
    frame$a <- factor(label, levels = labels)
    mean(stats::predict(fit, newdata = frame))
  }
  mean_at(labels[[2]]) - mean_at(labels[[1]])
}

test_that("a bare function is accepted and labeled custom", {
  local_quiet()
  data <- sim_eta_good(n = 200, seed = 1)
  # A constant estimator fixes every bootstrap estimate, so the summaries are
  # determined and each one pins the arithmetic it is formed by rather than a
  # realization of it.
  res <- fit_eta(data, function(.data) 0.25, n_boot = 10)

  expect_identical(res@estimator, "custom")
  expect_identical(res@params$estimator, "custom")
  expect_identical(generics::glance(res)$estimator, "custom")

  expect_equal(res@boot_estimates[[1]], rep(0.25, 10))
  expect_equal(res@results$boot_mean, 0.25)
  expect_equal(res@results$mc_se, 0)
  expect_equal(res@results$bias, 0.25 - unname(res@truth))

  # The truth is G-computation under the observed fit, which no estimator has a
  # say in, so it is the same number the built-in run reports.
  expect_identical(res@truth, fit_eta(data, "gcomp", n_boot = 10)@truth)
})

test_that("a named list labels the estimator by its list name", {
  local_quiet()
  data <- sim_eta_good(n = 200, seed = 1)
  res <- fit_eta(data, list(cbps = function(.data) 0.25), n_boot = 10)

  expect_identical(res@estimator, "cbps")
  expect_identical(res@params$estimator, "cbps")
  expect_identical(generics::glance(res)$estimator, "cbps")
  expect_match(printed_text(res), "Estimator: cbps", fixed = TRUE)

  # The label is what the result carries. Holding the function would keep the
  # caller's whole calling environment alive inside a result they saved for its
  # numbers.
  expect_false(any(vapply(res@params, is.function, logical(1))))
})

test_that("the estimator argument rejects every other shape", {
  local_quiet()
  data <- sim_eta_good(n = 80, seed = 1)
  estimate <- function(.data) 0.25
  # Every refusal below shares its condition class with the refusal the argument
  # gives today for naming a function at all, so the message is what separates
  # them. An argument that takes a function may not say it takes a character
  # vector, and each refusal has to describe the form it was looking for.
  refusal <- function(estimator) {
    err <- expect_error(
      check_eta_bias(
        data,
        a,
        y,
        c(x1, x2),
        estimator = estimator,
        n_boot = 10
      ),
      class = "positively_args_error"
    )
    message <- conditionMessage(err)
    expect_no_match(message, "character vector", fixed = TRUE)
    expect_match(message, "function", fixed = TRUE)
    message
  }

  # A list carries the label, so a list without one names nothing. The message
  # is bound before it is matched, because `expect_match()` evaluates its first
  # argument twice and a second refusal would double every expectation above.
  unnamed <- refusal(list(estimate))
  expect_match(unnamed, "name", fixed = TRUE)
  # One run diagnoses one estimator, so a list of two describes two runs.
  refusal(list(cbps = estimate, tmle = estimate))
  # A named list is a labeled function and not a labeled anything else.
  refusal(list(cbps = "ipw"))
  refusal(1)
})

test_that("the estimator function is called once per bootstrap draw", {
  local_quiet()
  data <- sim_eta_good(n = 200, seed = 1)
  state <- new.env(parent = emptyenv())
  state$calls <- 0L
  state$seen <- NULL
  capture <- function(.data) {
    state$calls <- state$calls + 1L
    if (is.null(state$seen)) {
      state$seen <- .data
    }
    0.25
  }
  fit_eta(data, capture, n_boot = 12)

  expect_identical(state$calls, 12L)
  expect_true(is.data.frame(state$seen))
  expect_identical(nrow(state$seen), 200L)
  # The covariates, the exposure, and the outcome, under the names the caller
  # supplied them under and with nothing else alongside them.
  expect_setequal(names(state$seen), c("a", "y", "x1", "x2"))

  # The covariate rows are a resample of the observed ones, and the exposure and
  # outcome are drawn from the fitted mechanisms rather than carried over.
  expect_true(all(state$seen$x1 %in% data$x1))
  expect_true(all(state$seen$x2 %in% data$x2))
  expect_false(identical(as.character(state$seen$a), as.character(data$a)))
  expect_false(identical(state$seen$y, data$y))

  # A two-level exposure arrives as its own levels, which is a factor of the two
  # observed values rather than the codes the treatment mechanism is fitted on.
  expect_s3_class(state$seen$a, "factor")
  expect_identical(levels(state$seen$a), c("0", "1"))
})

test_that("a categorical exposure reaches the function as its original levels", {
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_categorical(n = 200, seed = 1)
  state <- new.env(parent = emptyenv())
  state$seen <- NULL
  capture <- function(.data) {
    if (is.null(state$seen)) {
      state$seen <- .data
    }
    c(0.25, 0.5)
  }
  fit_eta(data, capture, exposure_type = "categorical", n_boot = 5)

  # The labels, not the 0-based codes the multinomial mechanism is fitted on,
  # and every level the observed exposure holds even where a draw missed one.
  expect_s3_class(state$seen$a, "factor")
  expect_identical(levels(state$seen$a), c("a", "b", "c"))
  expect_true(all(as.character(state$seen$a) %in% c("a", "b", "c")))
})

test_that("a continuous exposure reaches the function as the drawn values", {
  local_quiet()
  data <- sim_eta_continuous(n = 200, seed = 1)
  state <- new.env(parent = emptyenv())
  state$seen <- NULL
  capture <- function(.data) {
    if (is.null(state$seen)) {
      state$seen <- .data
    }
    0.25
  }
  fit_eta(data, capture, exposure_type = "continuous", n_boot = 5)

  expect_type(state$seen$a, "double")
  expect_length(state$seen$a, 200L)
  # A continuous draw lands wherever the normal mechanism puts it, so it is
  # neither the observed column nor a resample of its values.
  expect_false(identical(state$seen$a, data$a))
  expect_false(all(state$seen$a %in% data$a))
})

test_that("the estimator function's return value is checked on the first draw", {
  local_quiet()
  data <- sim_eta_good(n = 150, seed = 1)
  # A binary run has one estimand term, so one number is what the estimator owes
  # it. A return that cannot be read is a fault in the estimator rather than a
  # property of the data, so it is refused at the first draw rather than after
  # the whole bootstrap has run on it.
  refusal <- function(estimate) {
    state <- new.env(parent = emptyenv())
    state$calls <- 0L
    counted <- function(.data) {
      state$calls <- state$calls + 1L
      estimate
    }
    expect_error(
      fit_eta(data, counted, n_boot = 10),
      class = "positively_estimator_error"
    )
    expect_identical(state$calls, 1L)
  }

  # Too many values, too few, names that are not the terms, and a return that is
  # not numeric at all.
  refusal(c(0.25, 0.5))
  refusal(numeric(0))
  refusal(c(zzz = 0.25))
  refusal("0.25")
})

test_that("a named return is read by name and an unnamed one in term order", {
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_categorical(n = 200, seed = 1)

  named <- fit_eta(
    data,
    function(.data) c("b - a" = 0.25, "c - a" = 0.5),
    exposure_type = "categorical",
    n_boot = 5
  )
  positional <- fit_eta(
    data,
    function(.data) c(0.25, 0.5),
    exposure_type = "categorical",
    n_boot = 5
  )

  expect_identical(named@results$term, c("b - a", "c - a"))
  expect_equal(named@results$boot_mean, c(0.25, 0.5))
  expect_equal(positional@results$boot_mean, c(0.25, 0.5))
  expect_equal(named@results$bias, positional@results$bias)
})

test_that("a named return is read by name whatever order it arrives in", {
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_categorical(n = 200, seed = 1)
  # Reading by name is what spares the caller the term order, so a return that
  # states the terms in the other order has to report the same two numbers
  # against the same two terms.
  permuted <- fit_eta(
    data,
    function(.data) c("c - a" = 0.5, "b - a" = 0.25),
    exposure_type = "categorical",
    n_boot = 5
  )

  expect_identical(permuted@results$term, c("b - a", "c - a"))
  expect_equal(permuted@results$boot_mean, c(0.25, 0.5))
})

# The three blocks below state that the reading is per draw. Each pins a named
# return against a control run returning the same numbers unnamed in term order
# under the same seed, so a reading that carried an order across draws would
# report the two terms' numbers swapped rather than merely differ in summary.

# An estimator that fails its first draw and returns `values` on every draw
# after it.
fails_first_draw <- function(values) {
  state <- new.env(parent = emptyenv())
  state$calls <- 0L
  function(.data) {
    state$calls <- state$calls + 1L
    if (state$calls == 1L) {
      stop("no estimate on this draw")
    }
    values
  }
}

test_that("a failed first draw leaves later names read by name", {
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_categorical(n = 200, seed = 1)

  expect_warning(
    permuted <- fit_eta(
      data,
      fails_first_draw(c("c - a" = 0.5, "b - a" = 0.25)),
      exposure_type = "categorical",
      n_boot = 6
    ),
    class = "positively_degenerate_boot_warning"
  )
  expect_warning(
    control <- fit_eta(
      data,
      fails_first_draw(c(0.25, 0.5)),
      exposure_type = "categorical",
      n_boot = 6
    ),
    class = "positively_degenerate_boot_warning"
  )

  expect_identical(permuted@results$term, c("b - a", "c - a"))
  expect_equal(permuted@results$boot_mean, c(0.25, 0.5))
  expect_equal(permuted@results, control@results)
  expect_equal(permuted@boot_estimates, control@boot_estimates)
})

test_that("names that are not the terms are refused on whatever draw carries them", {
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_categorical(n = 200, seed = 1)
  # The names are the estimator's own claim about which term each value belongs
  # to, so a claim on a term the estimand does not hold is refused rather than
  # read positionally, whether it arrives on the first draw or a later one.
  state <- new.env(parent = emptyenv())
  state$calls <- 0L
  drifting <- function(.data) {
    state$calls <- state$calls + 1L
    if (state$calls < 3L) {
      c("b - a" = 0.25, "c - a" = 0.5)
    } else {
      c(zzz = 0.25, "c - a" = 0.5)
    }
  }
  expect_error(
    fit_eta(data, drifting, exposure_type = "categorical", n_boot = 6),
    class = "positively_estimator_error"
  )

  # Refused where it appeared, so the draws behind it were never offered.
  expect_identical(state$calls, 3L)
})

test_that("named and unnamed returns may alternate across draws", {
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_categorical(n = 200, seed = 1)
  # Neither form settles anything for the draws behind it, so an estimator that
  # states the terms on some draws and leaves them to term order on the rest is
  # read correctly throughout.
  state <- new.env(parent = emptyenv())
  state$calls <- 0L
  alternating <- function(.data) {
    state$calls <- state$calls + 1L
    if (state$calls %% 2L == 0L) {
      c("c - a" = 0.5, "b - a" = 0.25)
    } else {
      c(0.25, 0.5)
    }
  }
  mixed <- fit_eta(
    data,
    alternating,
    exposure_type = "categorical",
    n_boot = 6
  )
  control <- fit_eta(
    data,
    function(.data) c(0.25, 0.5),
    exposure_type = "categorical",
    n_boot = 6
  )

  expect_identical(state$calls, 6L)
  expect_equal(mixed@results, control@results)
  expect_equal(mixed@boot_estimates, control@boot_estimates)
})

test_that("truncation and truncation_grid are refused with a function estimator", {
  local_quiet()
  data <- sim_eta_good(n = 150, seed = 1)
  estimate <- function(.data) 0.25
  # Both arguments bound an internal nuisance the estimator never receives, so
  # honouring them would leave the caller a sweep whose every level reports the
  # same untruncated number, and a flat sweep is itself a finding.
  bounded <- expect_error(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      estimator = estimate,
      truncation = c(0.05, 0.95),
      n_boot = 10
    ),
    class = "positively_args_error"
  )
  expect_match(conditionMessage(bounded), "truncation", fixed = TRUE)
  expect_no_match(conditionMessage(bounded), "character vector", fixed = TRUE)

  swept <- expect_error(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      estimator = estimate,
      truncation_grid = c(0, 0.05),
      n_boot = 10
    ),
    class = "positively_args_error"
  )
  expect_match(conditionMessage(swept), "truncation_grid", fixed = TRUE)
  expect_no_match(conditionMessage(swept), "character vector", fixed = TRUE)
})

test_that("a function estimator reproduces the built-in continuous ipw run", {
  local_quiet()
  data <- sim_eta_continuous(n = 300, seed = 1)
  builtin <- fit_eta(data, "ipw", exposure_type = "continuous", n_boot = 20)
  # The augmented estimator is refused for a continuous exposure because the
  # built-in augmentation term is not defined over the grid. That is a statement
  # about the built-in and not about what a caller's own estimator may compute
  # here, so a function runs.
  custom <- fit_eta(
    data,
    list(wls = replica_continuous_ipw),
    exposure_type = "continuous",
    n_boot = 20
  )

  # Not identical: the internal path fits the treatment mechanism with
  # `glm.fit()` and the replica with `lm()`, which agree to the last few bits
  # rather than to all of them.
  expect_equal(custom@boot_estimates, builtin@boot_estimates)
  expect_equal(custom@results, builtin@results)
  expect_identical(custom@truth, builtin@truth)
  expect_identical(custom@estimator, "wls")
})

test_that("a function estimator reproduces the built-in categorical ipw run", {
  local_quiet()
  skip_if_not_installed("nnet")
  data <- sim_eta_categorical(n = 300, seed = 1)
  builtin <- fit_eta(data, "ipw", exposure_type = "categorical", n_boot = 20)
  custom <- fit_eta(
    data,
    list(hajek = replica_categorical_ipw),
    exposure_type = "categorical",
    n_boot = 20
  )

  expect_equal(custom@boot_estimates, builtin@boot_estimates)
  expect_equal(custom@results, builtin@results)
  expect_identical(custom@truth, builtin@truth)
})

test_that("a function estimator reproduces the built-in binary gcomp run", {
  local_quiet()
  data <- sim_eta_good(n = 300, seed = 1)
  builtin <- fit_eta(data, "gcomp", n_boot = 20)
  custom <- fit_eta(data, list(gformula = replica_binary_gcomp), n_boot = 20)

  expect_equal(custom@boot_estimates, builtin@boot_estimates)
  expect_equal(custom@results, builtin@results)
  expect_identical(custom@truth, builtin@truth)
})

test_that("a draw the estimator function fails on is dropped", {
  local_quiet()
  data <- sim_eta_good(n = 150, seed = 1)
  state <- new.env(parent = emptyenv())
  state$calls <- 0L
  flaky <- function(.data) {
    state$calls <- state$calls + 1L
    if (state$calls %% 5L == 0L) {
      stop("no estimate on this draw")
    }
    0.25
  }
  # A draw the estimator failed on carries no more information than a draw whose
  # built-in estimate came back non-finite, so it is dropped the same way and
  # reported by the same warning.
  expect_warning(
    res <- fit_eta(data, flaky, n_boot = 20),
    class = "positively_degenerate_boot_warning"
  )

  # Every draw is still offered to the estimator; a failure on one says nothing
  # about the next.
  expect_identical(state$calls, 20L)
  expect_length(res@boot_estimates[[1]], 16L)
  expect_equal(res@results$boot_mean, 0.25)
  expect_identical(generics::glance(res)[["n_boot_used"]], 16L)
  expect_match(printed_text(res), "(4 dropped)", fixed = TRUE)
})

test_that("the dropped-draw warning names the estimator function only for a function estimator", {
  local_quiet()
  severe <- withr::with_seed(4, {
    n <- 25
    x1 <- stats::rnorm(n)
    a <- stats::rbinom(n, 1L, stats::plogis(2 + 2 * x1))
    y <- a + x1 + stats::rnorm(n)
    tibble::tibble(a = a, y = y, x1 = x1)
  })
  builtin <- expect_warning(
    withr::with_seed(
      1,
      check_eta_bias(severe, a, y, x1, estimator = "ipw", n_boot = 50)
    ),
    class = "positively_degenerate_boot_warning"
  )
  # A built-in estimator is not a function the caller wrote, so the warning
  # does not suggest one raised an error.
  expect_no_match(conditionMessage(builtin), "estimator function", fixed = TRUE)
  expect_match(conditionMessage(builtin), "exposure level empty", fixed = TRUE)

  state <- new.env(parent = emptyenv())
  state$calls <- 0L
  flaky <- function(.data) {
    state$calls <- state$calls + 1L
    if (state$calls %% 5L == 0L) {
      stop("no estimate on this draw")
    }
    0.25
  }
  custom <- expect_warning(
    fit_eta(sim_eta_good(n = 150, seed = 1), flaky, n_boot = 20),
    class = "positively_degenerate_boot_warning"
  )
  expect_match(conditionMessage(custom), "estimator function", fixed = TRUE)
})

test_that("the dropped-draw warning for a continuous exposure lists no empty level", {
  local_quiet()
  state <- new.env(parent = emptyenv())
  state$calls <- 0L
  flaky <- function(.data) {
    state$calls <- state$calls + 1L
    if (state$calls %% 5L == 0L) {
      stop("no estimate on this draw")
    }
    0.25
  }
  # A continuous exposure has no levels to leave empty, so that reason is not
  # offered.
  warned <- expect_warning(
    fit_eta(
      sim_eta_continuous(n = 150, seed = 1),
      flaky,
      exposure_type = "continuous",
      n_boot = 20
    ),
    class = "positively_degenerate_boot_warning"
  )
  expect_no_match(conditionMessage(warned), "exposure level", fixed = TRUE)
  expect_match(conditionMessage(warned), "estimator function", fixed = TRUE)
})

test_that("the non-finite estimate explanation names only causes that apply", {
  local_quiet()
  state <- new.env(parent = emptyenv())
  flaky <- function(.data) {
    state$calls <- state$calls + 1L
    if (state$calls %% 5L == 0L) {
      stop("no estimate on this draw")
    }
    0.25
  }
  # An estimator function's non-finite value is its own return, so neither a
  # fitted probability nor a weight can be the cause, for either exposure type.
  state$calls <- 0L
  binary <- expect_warning(
    fit_eta(sim_eta_good(n = 150, seed = 1), flaky, n_boot = 20),
    class = "positively_degenerate_boot_warning"
  )
  state$calls <- 0L
  continuous <- expect_warning(
    fit_eta(
      sim_eta_continuous(n = 150, seed = 1),
      flaky,
      exposure_type = "continuous",
      n_boot = 20
    ),
    class = "positively_degenerate_boot_warning"
  )
  for (warned in list(binary, continuous)) {
    expect_no_match(
      conditionMessage(warned),
      "fitted probability",
      fixed = TRUE
    )
    expect_no_match(conditionMessage(warned), "weight", fixed = TRUE)
    expect_match(
      conditionMessage(warned),
      "estimator function returned",
      fixed = TRUE
    )
  }
})

test_that("the non-finite estimate explanation follows the estimator and exposure type", {
  cause <- eta_nonfinite_cause
  expect_match(cause(FALSE, FALSE, "ipw"), "fitted probability", fixed = TRUE)
  expect_match(cause(FALSE, FALSE, "aipw"), "fitted probability", fixed = TRUE)
  expect_match(
    cause(FALSE, FALSE, "gcomp"),
    "refit outcome model",
    fixed = TRUE
  )
  expect_match(cause(TRUE, FALSE, "ipw"), "stabilized weight", fixed = TRUE)
  expect_match(cause(TRUE, FALSE, "ipw"), "working-model fit", fixed = TRUE)
  expect_no_match(cause(TRUE, FALSE, "ipw"), "fitted probability", fixed = TRUE)
  expect_match(cause(TRUE, FALSE, "gcomp"), "outcome model", fixed = TRUE)
  expect_no_match(cause(TRUE, FALSE, "gcomp"), "weight", fixed = TRUE)
  expect_match(cause(TRUE, TRUE, "ipw"), "estimator function", fixed = TRUE)
})

test_that("the dropped-draw warning reports a sweep's count as the largest per cell", {
  local_quiet()
  severe <- withr::with_seed(4, {
    n <- 25
    x1 <- stats::rnorm(n)
    a <- stats::rbinom(n, 1L, stats::plogis(2 + 2 * x1))
    y <- a + x1 + stats::rnorm(n)
    tibble::tibble(a = a, y = y, x1 = x1)
  })
  single <- expect_warning(
    withr::with_seed(
      1,
      check_eta_bias(severe, a, y, x1, estimator = "ipw", n_boot = 50)
    ),
    class = "positively_degenerate_boot_warning"
  )
  expect_match(conditionMessage(single), "Dropped 2 of 50", fixed = TRUE)
  expect_no_match(conditionMessage(single), "up to", fixed = TRUE)

  swept <- expect_warning(
    withr::with_seed(
      1,
      check_eta_bias(
        severe,
        a,
        y,
        x1,
        estimator = "ipw",
        truncation_grid = c(0, 0.05, 0.1),
        n_boot = 50
      )
    ),
    class = "positively_degenerate_boot_warning"
  )
  # Each truncation level drops its own draws, so one count across the sweep
  # can only be the largest of them.
  expect_match(conditionMessage(swept), "Dropped up to", fixed = TRUE)
  expect_match(
    conditionMessage(swept),
    "any one term and truncation level",
    fixed = TRUE
  )
})

test_that("a run whose every draw fails aborts", {
  local_quiet()
  data <- sim_eta_good(n = 150, seed = 1)
  err <- expect_error(
    fit_eta(data, function(.data) stop("no estimate here"), n_boot = 5),
    class = "positively_error"
  )
  # There is no bias to report and no draw to report it from, so the run has to
  # say so rather than return a summary of nothing.
  expect_no_match(conditionMessage(err), "character vector", fixed = TRUE)
  expect_match(conditionMessage(err), "draw", fixed = TRUE)
})

test_that("the all-draws-dropped error names only causes that apply", {
  local_quiet()
  # An estimator function's non-finite value is its own return, so neither a
  # fitted probability nor a weight can be the cause, for either exposure type.
  always_missing <- function(.data) NA_real_
  binary <- expect_error(
    fit_eta(sim_eta_good(n = 150, seed = 1), always_missing, n_boot = 5),
    class = "positively_degenerate_boot_error"
  )
  continuous <- expect_error(
    fit_eta(
      sim_eta_continuous(n = 150, seed = 1),
      always_missing,
      exposure_type = "continuous",
      n_boot = 5
    ),
    class = "positively_degenerate_boot_error"
  )
  for (err in list(binary, continuous)) {
    expect_no_match(conditionMessage(err), "fitted probability", fixed = TRUE)
    expect_no_match(conditionMessage(err), "weight", fixed = TRUE)
    expect_match(
      conditionMessage(err),
      "estimator function returned",
      fixed = TRUE
    )
  }
})

test_that("the all-draws-dropped error lists the reasons the warning lists", {
  local_quiet()
  always_missing <- function(.data) NA_real_
  binary <- expect_error(
    fit_eta(sim_eta_good(n = 150, seed = 1), always_missing, n_boot = 5),
    class = "positively_degenerate_boot_error"
  )
  continuous <- expect_error(
    fit_eta(
      sim_eta_continuous(n = 150, seed = 1),
      always_missing,
      exposure_type = "continuous",
      n_boot = 5
    ),
    class = "positively_degenerate_boot_error"
  )
  # A discrete exposure can leave a level empty and an estimator function can
  # raise an error, so both are named.
  expect_match(
    conditionMessage(binary),
    "left an exposure level empty, gave a non-finite estimate, or made the estimator function raise an error",
    fixed = TRUE
  )
  # A continuous exposure has no level to leave empty.
  expect_no_match(conditionMessage(continuous), "exposure level", fixed = TRUE)
  expect_match(
    conditionMessage(continuous),
    "gave a non-finite estimate or made the estimator function raise an error",
    fixed = TRUE
  )
})

# Dropped draws are reported the same way whatever dropped them, so the two
# blocks below state the reporting on a built-in run, where a severe practical
# violation is what leaves an estimate non-finite.

test_that("dropped draws are reported by print and glance", {
  local_quiet()
  data <- withr::with_seed(4, {
    n <- 25
    x1 <- stats::rnorm(n)
    a <- stats::rbinom(n, 1L, stats::plogis(2 + 2 * x1))
    y <- a + x1 + stats::rnorm(n)
    tibble::tibble(a = a, y = y, x1 = x1)
  })
  expect_warning(
    res <- withr::with_seed(
      1,
      check_eta_bias(data, a, y, x1, estimator = "ipw", n_boot = 50)
    ),
    class = "positively_degenerate_boot_warning"
  )
  printed <- printed_text(res)

  # The draw count asked for is still what the line reports, since the count
  # retained is a reading about the run rather than an argument to it.
  expect_match(printed, "Bootstrap draws: 50", fixed = TRUE)
  expect_match(printed, "(2 dropped)", fixed = TRUE)

  glanced <- generics::glance(res)
  expect_true("n_boot_used" %in% names(glanced))
  expect_identical(glanced[["n_boot_used"]], 48L)
  # The minimum across the cells, so that no cell is described by a count of
  # draws it did not have.
  expect_identical(glanced[["n_boot_used"]], min(lengths(res@boot_estimates)))

  expect_warning(
    swept <- withr::with_seed(
      1,
      check_eta_bias(
        data,
        a,
        y,
        x1,
        estimator = "ipw",
        truncation_grid = c(0, 0.05, 0.1),
        n_boot = 50
      )
    ),
    class = "positively_degenerate_boot_warning"
  )
  retained <- min(lengths(swept@boot_estimates))
  expect_identical(generics::glance(swept)[["n_boot_used"]], retained)
  expect_match(
    printed_text(swept),
    paste0("(", 50L - retained, " dropped)"),
    fixed = TRUE
  )
})

test_that("a run that dropped nothing reports no count", {
  local_quiet()
  data <- sim_eta_good(n = 300, seed = 1)
  res <- fit_eta(data, "ipw", n_boot = 50)

  # The reading is conditional on there being something to report, so the shapes
  # every other run takes are the shapes they already took.
  expect_length(res@boot_estimates[[1]], 50L)
  expect_no_match(printed_text(res), "dropped", fixed = TRUE)
  expect_false("n_boot_used" %in% names(generics::glance(res)))
})

test_that("the function-estimator argument messages are stable", {
  local_quiet()
  data <- sim_eta_good(n = 80, seed = 1)
  estimate <- function(.data) 0.25

  expect_snapshot_abort(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      estimator = list(estimate),
      n_boot = 10
    ),
    class = "positively_args_error"
  )
  expect_snapshot_abort(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      estimator = estimate,
      truncation = c(0.05, 0.95),
      n_boot = 10
    ),
    class = "positively_args_error"
  )
  expect_snapshot_abort(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      estimator = estimate,
      truncation_grid = c(0, 0.05),
      n_boot = 10
    ),
    class = "positively_args_error"
  )
})

test_that("the estimator return messages are stable", {
  local_quiet()
  data <- sim_eta_good(n = 80, seed = 1)

  expect_snapshot_abort(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      estimator = function(.data) c(0.25, 0.5),
      n_boot = 10
    ),
    class = "positively_estimator_error"
  )
  expect_snapshot_abort(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      estimator = function(.data) c(zzz = 0.25),
      n_boot = 10
    ),
    class = "positively_estimator_error"
  )
  expect_snapshot_abort(
    check_eta_bias(
      data,
      a,
      y,
      c(x1, x2),
      estimator = function(.data) stop("no estimate here"),
      n_boot = 5
    ),
    class = "positively_degenerate_boot_error"
  )
})

test_that("the custom estimator print method is stable", {
  local_quiet()
  data <- sim_eta_good(n = 120, seed = 1)
  res <- fit_eta(data, list(cbps = function(.data) 0.25), n_boot = 10)

  expect_match(printed_text(res), "cbps", fixed = TRUE)
  expect_snapshot(print(res))
})
