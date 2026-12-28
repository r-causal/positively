# The validate_* helpers share one contract, mirroring halfmoon's validation
# catalogue: a classed positively_error on failure, the input returned
# invisibly on success.

test_that("validate_data_frame() accepts a data frame", {
  data <- tibble::tibble(a = 1:3)
  expect_identical(validate_data_frame(data), data)
})

test_that("validate_data_frame() rejects non-data-frame input", {
  expect_error(
    validate_data_frame(1:10),
    class = "positively_error"
  )
})

test_that("validate_column_selection() returns a non-empty selection", {
  selection <- c(x1 = 1L, x2 = 2L)
  expect_identical(validate_column_selection(selection), selection)
})

test_that("validate_column_selection() rejects an empty selection", {
  expect_error(
    validate_column_selection(integer(0)),
    class = "positively_error"
  )
})

test_that("validate_prob() accepts values in the unit interval", {
  expect_identical(validate_prob(0.05), 0.05)
  expect_identical(validate_prob(c(0, 0.5, 1)), c(0, 0.5, 1))
})

test_that("validate_prob() rejects values outside [0, 1]", {
  expect_error(validate_prob(1.5), class = "positively_error")
  expect_error(validate_prob(-0.1), class = "positively_error")
})

test_that("validate_prob() rejects non-numeric input", {
  expect_error(validate_prob("a"), class = "positively_error")
})

test_that("validate_flag() accepts a single logical flag", {
  expect_identical(validate_flag(TRUE, "low_support_only"), TRUE)
  expect_identical(validate_flag(FALSE, "low_support_only"), FALSE)
})

test_that("validate_flag() rejects anything but a single non-missing logical", {
  expect_error(
    validate_flag(NA, "low_support_only"),
    class = "positively_error"
  )
  expect_error(
    validate_flag("yes", "low_support_only"),
    class = "positively_error"
  )
  expect_error(
    validate_flag(c(TRUE, FALSE), "low_support_only"),
    class = "positively_error"
  )
  expect_error(
    validate_flag(logical(0), "low_support_only"),
    class = "positively_error"
  )
})

test_that("validate_* failures produce stable messages", {
  expect_snapshot_abort(validate_data_frame(1:10))
  expect_snapshot_abort(validate_column_selection(integer(0)))
  expect_snapshot_abort(validate_prob(1.5))
  expect_snapshot_abort(validate_prob("a"))
  expect_snapshot_abort(validate_flag("yes", "low_support_only"))
})

test_that("a selection error names the calling check in its message", {
  local_quiet()
  df <- dgp_good_positivity(n = 80, seed = 1)
  # The classed selection error carries the caller's call, so the rendered
  # message attributes the failure to check_port() rather than to the internal
  # selection helper.
  expect_snapshot_abort(check_port(df, nope, x1))
})

# A misspelled column must surface as a classed positively_selection_error from
# every selecting argument, so the package speaks with one voice instead of
# leaking a raw vctrs subscript condition. check_eta_bias() already classes its
# failures and stands as the reference case.

test_that("an unknown column raises a classed selection error from every point-treatment check", {
  local_quiet()
  df <- dgp_good_positivity(n = 80, seed = 1)
  continuous <- dgp_continuous_support_gap(n = 80, seed = 1)

  selections <- list(
    edp_exposure = function() check_edp(df, nope, x1),
    edp_covariate = function() check_edp(df, exposure, nope),
    port_exposure = function() check_port(df, nope, x1),
    port_covariate = function() check_port(df, exposure, nope),
    hat_values_exposure = function() check_hat_values(continuous, nope, x1),
    hat_values_covariate = function() {
      check_hat_values(continuous, exposure, nope)
    },
    hdr_exposure = function() check_hdr(continuous, nope, x1),
    hdr_covariate = function() check_hdr(continuous, exposure, nope),
    extrapolation_exposure = function() check_extrapolation(df, nope, x1),
    extrapolation_covariate = function() {
      check_extrapolation(df, exposure, nope)
    },
    positivity_exposure = function() check_positivity(df, nope, x1),
    positivity_covariate = function() check_positivity(df, exposure, nope),
    # The reference case: check_eta_bias() already classes its selection failure.
    eta_bias_exposure = function() {
      check_eta_bias(df, nope, ps, c(x1, x2), n_boot = 5)
    }
  )

  for (nm in names(selections)) {
    expect_error(
      selections[[nm]](),
      class = "positively_selection_error",
      info = nm
    )
  }
})

test_that("an unknown column raises a classed selection error from every sequential selecting argument", {
  local_quiet()
  binary <- dgp_longitudinal_binary(n = 200, seed = 6)
  continuous <- dgp_longitudinal(n = 100, seed = 5)
  censoring <- dgp_longitudinal_binary_censoring(n = 200, seed = 7)

  selections <- list(
    port_seq_exposure = function() {
      check_port_seq(binary, c(nope, a2, a3), list(l0, l1, l2))
    },
    port_seq_covariate = function() {
      check_port_seq(binary, c(a1, a2, a3), list(nope, l1, l2))
    },
    port_seq_baseline = function() {
      check_port_seq(binary, c(a1, a2, a3), list(l0, l1, l2), .baseline = nope)
    },
    port_seq_censoring = function() {
      check_port_seq(
        censoring,
        c(a1, a2, a3),
        list(l0, l1, l2),
        .censoring = c(c1, nope, c3)
      )
    },
    hdr_seq_exposure = function() {
      check_hdr_seq(continuous, c(nope, a2), list(l0, l1), values = 0)
    },
    hdr_seq_covariate = function() {
      check_hdr_seq(continuous, c(a1, a2), list(nope, l1), values = 0)
    }
  )

  for (nm in names(selections)) {
    expect_error(
      selections[[nm]](),
      class = "positively_selection_error",
      info = nm
    )
  }
})

test_that("a non-numeric column error names the argument and not covariates", {
  # Wide enough that the bullets the expectations below match do not wrap.
  withr::local_options(cli.width = 200)
  data <- data.frame(y = c("a", "b"), z = c("c", "d"))

  one <- expect_error(
    validate_numeric_columns(data, "y", ".outcome"),
    class = "positively_type_error"
  )
  expect_match(
    conditionMessage(one),
    "`.outcome` must be numeric.",
    fixed = TRUE
  )
  expect_match(conditionMessage(one), "\"y\" is not numeric.", fixed = TRUE)
  expect_no_match(conditionMessage(one), "covariate", fixed = TRUE)

  several <- expect_error(
    validate_numeric_columns(data, c("y", "z"), ".exposures"),
    class = "positively_type_error"
  )
  expect_match(
    conditionMessage(several),
    "`.exposures` must be numeric.",
    fixed = TRUE
  )
  expect_match(
    conditionMessage(several),
    "\"y\" and \"z\" are not numeric.",
    fixed = TRUE
  )
  expect_no_match(conditionMessage(several), "covariate", fixed = TRUE)
})
