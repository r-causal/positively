#' Binary-exposure data with known positivity violations
#'
#' The simulated data contain a structural positivity violation and a practical
#' positivity problem, so examples and tests can compare a diagnostic against a
#' known data-generating mechanism. The structural violation occurs in a
#' subgroup where exposure is impossible. The practical problem arises because
#' exposure probability changes sharply with `x1`, leaving few observations at
#' one exposure level in each tail. Use the dataset with [check_positivity()]
#' and with the diagnostics that apply to a binary exposure: [check_port()],
#' [check_edp()], and [check_extrapolation()].
#'
#' @format A tibble with 1000 rows and 4 columns:
#' \describe{
#'   \item{exposure}{Integer treatment indicator, 0 or 1.}
#'   \item{x1}{Numeric covariate, standard normal. Its steep effect on the
#'     probability of exposure drives the practical positivity problem.}
#'   \item{x2}{Numeric covariate, standard normal. It defines the structural
#'     subgroup together with `region`.}
#'   \item{region}{Factor covariate with levels `"a"` and `"b"`.}
#' }
#'
#' @details
#' The simulation sets the probability of exposure to zero for subjects with
#' `region == "b"` and `x2 > 1`, so no subject in that subgroup is exposed.
#' Outside this subgroup, both exposure levels are possible under the
#' data-generating mechanism.
#'
#' The practical problem comes from the strong dependence of exposure on `x1`.
#' For example,
#' `glm(exposure ~ x1 + x2 + region, data = pos_violations, family = binomial())`
#' gives fitted probabilities below 0.01 for 52 subjects, none of them exposed,
#' and above 0.99 for 35 subjects, one of them unexposed. Across the lowest
#' tenth of `x1`, 1 of 100 subjects is exposed, and across the highest tenth, 9
#' of 100 are unexposed. Treatment is nearly deterministic in the tails without
#' being structurally impossible.
#'
#' @source Simulated by `data-raw/make-datasets.R` in the package source
#'   repository, <https://github.com/r-causal/positively>.
"pos_violations"

#' Longitudinal continuous-exposure data with a time-2 support gap
#'
#' This simulated wide-format longitudinal dataset contains one row per subject
#' and three continuous exposure measurements, with a known gap in the support
#' of the time-2 exposure. Use the dataset to examine how [check_hdr()],
#' [check_hdr_seq()], and [check_port_seq()] respond to that gap.
#'
#' @format A tibble with 500 rows and 7 columns:
#' \describe{
#'   \item{id}{Integer subject identifier, 1 to 500.}
#'   \item{l0}{Numeric baseline covariate.}
#'   \item{a1}{Numeric time-1 exposure.}
#'   \item{l1}{Numeric time-1 covariate.}
#'   \item{a2}{Numeric time-2 exposure, with the support gap.}
#'   \item{l2}{Numeric time-2 covariate.}
#'   \item{a3}{Numeric time-3 exposure.}
#' }
#'
#' @details
#' The exposures `a1`, `a2`, and `a3` are continuous, each taking hundreds of
#' distinct values. At time 2, `a2` is drawn from `[0, 2]` or `[4, 6]`, leaving
#' no observations in the open interval `(2, 4)`. The exposures at times 1 and 3
#' include values in this interval, which makes the gap specific to time 2
#' rather than a feature of the exposure distribution as a whole. Apart from
#' `a2`, which is drawn independently of the history, each variable depends on
#' the one before it.
#'
#' @source Simulated by `data-raw/make-datasets.R` in the package source
#'   repository, <https://github.com/r-causal/positively>.
"pos_violations_long"
