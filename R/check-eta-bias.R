# S7 methods defined here are wired up at load time by S7::methods_register().

#' The ETA.Bias diagnostic result class
#'
#' `eta_bias_result` is the S7 class returned by [check_eta_bias()]. It extends
#' [positivity_diagnostic] with the estimator label, the `truth` against which
#' the bootstrap estimates are compared (one value per estimand term, named by
#' term), and the list of bootstrap-estimate vectors (one per row of `@results`,
#' that is per term and truncation level). It is created internally and is not
#' constructed directly by users.
#'
#' @keywords internal
#' @noRd
eta_bias_result <- new_class(
  "eta_bias_result",
  parent = positivity_diagnostic,
  properties = list(
    estimator = class_character,
    truth = class_double,
    boot_estimates = class_list
  ),
  validator = function(self) {
    # The term column is checked before the term count is read from it, so that
    # a results tibble without one reports the column it is missing rather than
    # a truth length that disagrees with a count of zero.
    if (length(self@estimator) != 1) {
      "@estimator must be a single value"
    } else if (!"term" %in% names(self@results)) {
      "@results must carry a term column"
    } else if (length(self@truth) != length(unique(self@results$term))) {
      "@truth must have one value per term in @results"
    } else if (length(self@boot_estimates) != nrow(self@results)) {
      "@boot_estimates must have one vector per row of @results"
    }
  }
)

#' Diagnose positivity bias with the parametric bootstrap (ETA.Bias)
#'
#' `check_eta_bias()` implements the ETA.Bias parametric-bootstrap diagnostic of
#' Petersen et al. (2012) for binary, categorical, and continuous point
#' exposures. It estimates the bias of a chosen causal estimator under the
#' treatment and outcome models fitted to the data, which shows how sensitive
#' that estimator is to limited support, weight truncation, and finite sample
#' size.
#'
#' @details
#' Positivity is also called the experimental treatment assignment (ETA)
#' assumption, which gives the diagnostic its name. The diagnostic treats the
#' fitted data-generating mechanism as a known truth and asks how a candidate
#' estimator behaves under it. It has three steps: fit the treatment and
#' outcome models and compute the target they imply, draw bootstrap datasets
#' from the fitted models, then apply the estimator to each dataset and compare
#' its mean estimate with the target. The exposure type changes what each step
#' does, but not their order.
#'
#' First, it fits the treatment mechanism \eqn{g_n} and the outcome regression
#' \eqn{\bar{Q}_n(A, W)}. By default the outcome regression is a main-effects
#' linear or logistic model of the outcome on the exposure and the covariates,
#' and the treatment mechanism is a main-effects model of the exposure on the
#' covariates in the form its type calls for: logistic regression
#' \eqn{g_n(1 \mid W)} for a binary exposure; multinomial logistic regression
#' \eqn{g_n(a \mid W)} for a categorical exposure with more than two levels,
#' which requires the \pkg{nnet} package; and for a continuous exposure the
#' normal linear model \eqn{A \mid W \sim \mathcal{N}(m_n(W), \sigma_n^2)},
#' whose spread is the pooled maximum-likelihood residual standard deviation
#' \eqn{\sigma_n = \sqrt{n^{-1} \sum_i (A_i - m_n(W_i))^2}}. `exposure_formula`
#' and `outcome_formula` replace the main-effects terms. Factor and character
#' covariates enter both models as indicator terms, as [stats::glm()] expands
#' them.
#'
#' `truth` is the value of the estimand under the fitted data-generating
#' mechanism, which is known exactly because the bootstrap draws from that
#' mechanism. It depends on the fitted models alone, not on the estimator or the
#' truncation, so it is the same for every estimator and every truncation level.
#' For a discrete exposure, the truth depends only on the outcome model. For a
#' continuous exposure, it also depends on the marginal distribution of the
#' exposure that the treatment mechanism implies.
#'
#' For a discrete exposure, the estimand is the set of contrasts against the
#' reference level \eqn{a_0}. They are the coefficients of the saturated factor
#' model, which are the g-computation contrasts
#' \eqn{\psi_a = \frac{1}{n}\sum_i [\bar{Q}_n(a, W_i) - \bar{Q}_n(a_0, W_i)]},
#' one per non-reference level \eqn{a}. Because a saturated model places no
#' restrictions on the counterfactual means, these contrasts do not depend on a
#' working model. For an exposure coded 0/1 with the default reference level,
#' 0, the single contrast is \eqn{\psi_1}.
#'
#' For a continuous exposure, the estimand is the coefficients, other than the
#' intercept, of the marginal structural working model that `msm_formula`
#' specifies. The counterfactual mean curve
#' \eqn{\mu_n(a) = \frac{1}{n}\sum_i \bar{Q}_n(a, W_i)} is projected onto the
#' working model by least squares, weighting each exposure value by the normal
#' density \eqn{f_n(a)} whose mean and variance match those of the bootstrap
#' exposure: the mean of \eqn{m_n(W_i)} and the variance of \eqn{m_n(W_i)}
#' plus \eqn{\sigma_n^2}, both over the observed rows. For the default
#' treatment model those are the mean and maximum-likelihood variance of the
#' observed exposure. The truth is the coefficients of that projection, the
#' \eqn{\beta} that minimizes
#' \eqn{\int f_n(a) \{\mu_n(a) - h(a)^\top \beta\}^2 \, da} for the
#' working-model basis \eqn{h(a)}.
#' With uncapped weights, it is the target the stabilized-weight estimator
#' converges to under the fitted mechanism. That estimator's numerator is the
#' normal density fitted to the exposure, so the weights reweight each draw
#' toward a pseudo-population in which the exposure follows \eqn{f_n}
#' independently of the covariates, and its weighted least-squares fit
#' converges to the projection under \eqn{f_n}. Projecting under any other
#' distribution would make the gap between two definitions of the estimand part
#' of the reported bias whenever \eqn{\mu_n(a)} is not exactly in the working
#' model, as it is not for a binary outcome.
#'
#' The integral is taken over six standard deviations either side of the mean
#' of \eqn{f_n}, which holds all but about `2e-9` of its mass, by adaptive
#' Gauss-Kronrod quadrature. The rule searches for jumps in the curve or the
#' basis, such as one from an indicator or [cut()], and places a panel edge at
#' each jump it finds, then refines the panels until the estimated relative
#' error of each integral is below `1e-6`. That error is an estimate rather than
#' a bound, and a small jump beside a strong smooth change can escape the
#' search. A working model of a few hundred cells can need more panels than the
#' rule allows, and a rule stopped short of its tolerance says so in a
#' `positively_quadrature_warning`. A term of the
#' working model or of `outcome_formula` that is undefined at some exposure
#' values, as `log(a)` is below zero, restricts the integral to the values where
#' every term is defined. That is what the weighted fit targets as well, since
#' a draw where a term is undefined cannot enter it. A working model or an
#' `outcome_formula` undefined at some observed exposure has no fit to the data,
#' and a working model whose terms are not linearly independent over the
#' observed exposure has no coefficients to estimate; both are errors.
#'
#' The model terms are evaluated at every drawn exposure, and each
#' g-computation refit is evaluated across the range the truth is integrated
#' over. The
#' number of drawn exposure values that fell where a term is undefined is
#' reported once, in a `positively_domain_warning`, rather than as a warning
#' from every draw. Any other warning those evaluations raise, such as a spline
#' basis evaluated beyond its boundary knots, is reported once in a
#' `positively_draw_warning` with the number of draws that raised it.
#'
#' Second, it draws `n_boot` bootstrap datasets. Each resamples the covariate
#' rows with replacement, draws a bootstrap exposure \eqn{A^*} from the
#' untruncated fitted treatment mechanism at the resampled covariates, and draws
#' a bootstrap outcome from \eqn{\bar{Q}_n(A^*, W^*)}: for continuous outcomes
#' by adding normal or empirical-residual error, and for binary outcomes by a
#' Bernoulli draw. The exposure draw is
#' \eqn{A^* \sim \mathrm{Bernoulli}(g_n(1 \mid W^*))} for a binary exposure, a
#' categorical draw over the fitted probabilities \eqn{g_n(a \mid W^*)} for a
#' categorical one, and \eqn{A^* \sim \mathcal{N}(m_n(W^*), \sigma_n^2)} for a
#' continuous one. Truncation is a property of the estimator, not of the
#' data-generating mechanism, so the bootstrap exposure is always drawn from the
#' untruncated mechanism. An outcome model with as many free coefficients as
#' rows reproduces every observed outcome and leaves no outcome variation to
#' draw from, so it is an error.
#'
#' Third, it applies the candidate estimator to each bootstrap dataset. A
#' built-in estimator refits both nuisance models on that dataset and applies
#' the requested truncation where it uses them: probability bounds for a
#' discrete exposure, and a weight cap for inverse probability weighting of a
#' continuous one. An estimator of your own is passed the bootstrap dataset and
#' fits whatever it needs. For a continuous exposure both built-in estimators
#' read the normal marginal off the drawn exposure, its mean and
#' maximum-likelihood variance: inverse probability weighting as the numerator
#' of its stabilized weight, and g-computation as the distribution its
#' projection of the refit counterfactual mean curve is taken under.
#' `ETA.Bias` is the mean of the retained bootstrap estimates minus `truth`,
#' and its Monte Carlo standard error is the standard deviation of the
#' bootstrap estimates divided by the square root of the number of retained
#' draws. A bootstrap draw whose estimate is non-finite carries no information,
#' and is dropped with a warning before the summaries are formed. For a
#' discrete exposure, a draw that leaves an exposure level empty is also
#' dropped from every contrast involving that level, whichever estimator is
#' diagnosed.
#'
#' The two spreads answer different questions. The Monte Carlo standard error
#' is the simulation error of the bias estimate itself: it says how precisely
#' `n_boot` draws measured the bias under the fitted mechanism, and it shrinks
#' toward zero as `n_boot` grows, so a bias many Monte Carlo standard errors
#' from zero is distinguishable from simulation noise but not necessarily
#' large. The bootstrap standard deviation, `boot_sd`, is the spread of the
#' estimator under the fitted mechanism at this sample size, and it does not
#' shrink with `n_boot`. Petersen et al. (2012) flag an ETA.Bias as large as or
#' larger than the estimator's estimated standard error; `boot_sd` estimates
#' that standard error under the fitted mechanism. For an interval formed as
#' the estimate plus or minus a multiple of a standard error close to
#' `boot_sd`, a bias that is small beside `boot_sd` barely moves the coverage,
#' while one of comparable size lowers it markedly; other interval
#' constructions can respond differently. `bias_to_sd` reports
#' `bias / boot_sd` beside the bias.
#'
#' What a `truncation_grid` entry \eqn{g} truncates also follows the exposure
#' type. For a binary exposure it bounds the fitted propensity into
#' \eqn{[g, 1 - g]}: the simplex is one-dimensional there, so a lower bound on
#' one level is an upper bound on the other and the rule is two-sided. For a
#' categorical exposure with more than two levels it raises every fitted
#' probability below \eqn{g} up to \eqn{g} and renormalizes each row to sum to
#' one, which is the matrix method of [propensity::ps_trunc()] under
#' `method = "ps"`. The renormalization lowers the raised entries again, so they
#' end below \eqn{g}, but with \eqn{k} levels every entry stays at or above
#' \eqn{g / (1 + (k - 1) g)}, a bound approached only as \eqn{k - 1} fitted
#' probabilities approach zero. For \eqn{g = 0.3} and three levels that bound is
#' about 0.19. It keeps every weight denominator away from zero, so no upper
#' bound is applied and none is reported. A continuous exposure divides by a
#' density rather than by a probability. A positive entry \eqn{g} caps the
#' stabilized weight \eqn{f_n(A) / f_n(A \mid W)} at the \eqn{1 - g} quantile
#' of the weights under the observed fit, held fixed across the bootstrap
#' draws, and an entry of zero applies no cap.
#'
#' A stabilized normal density ratio has a finite second moment only while the
#' marginal variance of the exposure stays below twice its conditional
#' variance, that is while the treatment model explains less than half of the
#' exposure's variance. Under the fitted mechanism both variances are known, so
#' whether the condition holds is known exactly. When it fails,
#' `check_eta_bias()` prints a note for an inverse probability weighting run
#' that includes an uncapped truncation level. The uncapped weights then have
#' an infinite second moment, so the bootstrap estimates can be heavy-tailed,
#' and their mean, standard deviation, and Monte Carlo error can settle slowly
#' as `n_boot` grows. Compare runs across seeds or at a larger `n_boot`, or
#' look at the results for a truncation level that caps the weights.
#'
#' The estimators respond differently to limited support. G-computation does
#' not use the fitted treatment mechanism, so truncation leaves its estimates
#' unchanged across a grid, and its ETA.Bias reflects the finite-sample
#' behavior of the refit outcome model, together with, for a continuous
#' exposure, the marginal it reads off the drawn exposure. Inverse probability
#' weighting divides by the fitted mechanism, so extreme probabilities and
#' heavy density ratios can inflate its ETA.Bias and its spread. The augmented
#' estimator combines the outcome model with the weights, and it is defined
#' for a discrete exposure alone.
#'
#' When `truncation_grid` is supplied, every grid point reuses one shared set of
#' bootstrap draws and nuisance refits, so differences across the grid reflect
#' the truncation alone. Compare `bias` and `boot_sd` across the grid to see the
#' direction and size of the tradeoff in a given analysis.
#'
#' A continuous estimand is defined by the working model and the distribution it
#' is projected under rather than approximated by them, so changing
#' `msm_formula` can change both the target and the estimated bias. That is a
#' property of the estimand and not an inconsistency: the bias reported is the
#' bias of estimating the working model the analysis actually uses, so report
#' the formula beside it.
#'
#' ETA.Bias is the bias of the estimator under the fitted data-generating
#' mechanism. It does not measure bias from a gap between that mechanism and the
#' true one, and it does not correct the original estimate.
#'
#' @param .data A data frame.
#' @param .exposure The exposure column, selected with data-masking. A binary
#'   exposure has exactly two distinct values; a categorical exposure has as
#'   many levels as it has distinct values, and every non-reference level is
#'   contrasted against the reference; a continuous exposure is summarized by
#'   the working model `msm_formula` specifies.
#' @param .outcome The outcome column, selected with data-masking.
#' @param .covariates The covariate columns, selected with tidyselect. Numeric,
#'   logical, factor, and character covariates are all supported. The fitted
#'   treatment and outcome models expand factor and character covariates into
#'   indicator terms, and the bootstrap resamples covariate rows, so factor
#'   levels are preserved throughout.
#' @param estimator The causal estimator to diagnose, either one of the built-in
#'   estimators or one of your own.
#'
#'   The built-in estimators are named by a string: `"ipw"` for inverse
#'   probability weighting, matching [propensity::ipw()]; `"gcomp"` for
#'   g-computation; and `"aipw"` for augmented inverse probability weighting, a
#'   doubly robust estimator. The augmented estimator's correction is a sum over
#'   the exposure levels, so `"aipw"` is available only for a discrete exposure.
#'
#'   An estimator of your own is a function, or a length-one list whose name
#'   labels that function. A bare function is labeled `"custom"`. The label is
#'   what `@estimator`, `@params`, and [generics::glance()] report; the function
#'   itself is not kept on the result.
#'
#'   The function is called once per bootstrap draw and receives one argument,
#'   the data frame of that draw: the resampled covariate rows, the exposure
#'   drawn from the fitted treatment mechanism, and the outcome drawn from the
#'   fitted outcome regression, under the column names they were selected by. A
#'   discrete exposure arrives as a factor over the levels the observed exposure
#'   holds, and a continuous one as the drawn numeric vector. Return one number
#'   per estimand term. Named results must use the term names exactly, and
#'   unnamed results must follow the term order. Each draw's result is checked
#'   on its own, so the two forms may be mixed from one draw to the next, and
#'   names other than the estimand terms are an error wherever they appear.
#'
#'   The function has to aim at the estimand the run's terms define, which is
#'   the set of contrasts against `reference_level` for a discrete exposure and
#'   the coefficients of `msm_formula` for a continuous one. The truth is the
#'   same g-computation target whichever estimator is diagnosed, so an
#'   estimator aimed at anything else reports an estimand mismatch as part of
#'   its bias.
#'
#'   `truncation` and `truncation_grid` bound a fitted nuisance model the
#'   function never receives, so supplying either with an estimator of your
#'   own is an error. If
#'   the function raises an error on a draw, that draw is dropped, as a draw
#'   with a non-finite estimate is. A draw of a discrete exposure that leaves a
#'   level empty is dropped from every contrast that level enters. The call
#'   fails if every draw was dropped. The function is handed the resampled rows
#'   of the data alone, so a vector of one value per row that it reads from its
#'   own environment stays in its original order while the rows are resampled,
#'   and the two no longer line up; such a vector belongs among the columns of
#'   `.data`.
#' @param exposure_formula An optional model formula for the treatment
#'   mechanism. `NULL` (the default) fits a main-effects model of the exposure
#'   on the covariates: logistic for a binary exposure, multinomial logistic for
#'   a categorical one, and normal linear for a continuous one. A supplied
#'   formula may use the exposure as its response and the selected covariates as
#'   predictors, and `a ~ .` stands for all of the covariates. Values that vary
#'   by row must come from those columns, while functions and constants may come
#'   from the formula's environment. A string is read as a formula, as
#'   [stats::as.formula()] reads it.
#'
#'   Write the response as the bare exposure column: the treatment model reads
#'   it in the coding it is fitted on, 0 for the first level and 1 for the
#'   second for a binary exposure, the level indicators for a categorical one,
#'   and the exposure itself when continuous. A formula with any other response,
#'   or none, is an error, as is one with a term undefined at some observed row,
#'   such as `log()` of a covariate that is not positive, since those rows would
#'   have no mechanism to draw from. The outcome is not among the variables the
#'   treatment model reads, so a formula that names the outcome is an error. A
#'   term that reads values from anywhere other than the exposure and
#'   `.covariates`, such as a vector of one value per row in the formula's
#'   environment, by name or through any call, is an error, since the bootstrap
#'   resamples the rows of the data and could not resample those values with
#'   them. That is checked by building the model frame on the rows shifted by
#'   one and requiring every variable to shift with them, so a function, an
#'   element of a list, or a constant such as a scalar or the breaks of [cut()]
#'   may come from the environment, while a term that depends on the order of
#'   the rows, such as [cumsum()], or that is drawn at random, such as
#'   [jitter()] or [stats::rnorm()], is an error too. The comparison allows for
#'   rounding error on the scale over which each variable varies, so a term that
#'   centers a column far from zero relative to its spread, such as
#'   `I(x - mean(x))` of values near a billion that vary by a few units, or one
#'   that divides such a column by its sum, such as `I(x / sum(x))`, can be
#'   rejected although it reads only the rows; center such a column before
#'   passing it. The treatment model is evaluated only at the observed rows, so
#'   a summary of a column, such as `I(x - mean(x))`, is taken over those rows
#'   and may appear here.
#' @param outcome_formula An optional model formula for the outcome regression.
#'   `NULL` (the default) fits a main-effects model of the outcome on the
#'   exposure and covariates, in which a discrete exposure enters as a
#'   saturated factor. A formula you supply is evaluated as [stats::lm()] would
#'   evaluate it on the data as supplied: a numeric discrete exposure stays
#'   numeric, so `y ~ a + x` is linear in an exposure coded 0, 1, and 2 and
#'   `I(a == 2)` picks out the level coded 2; a factor or character exposure is
#'   a factor over its observed levels; and a logical one stays logical. A
#'   character covariate is a factor over its observed values, so a term such
#'   as `relevel(x, "b")` reads it as one, in both formulas. Terms
#'   that compute a data-dependent basis, such as `splines::ns()`, `poly()`, or
#'   `scale()` of a covariate or of a continuous exposure, keep the basis the
#'   fit built from its own rows whenever that fit predicts at other rows or
#'   exposure values, as [stats::predict()] does, so the counterfactual
#'   predictions and the bootstrap outcome draws apply each fit's coefficients
#'   to the basis they were estimated on. A factor level a fit never saw, such
#'   as a level of `factor(a)` that a bootstrap draw missed, has no coefficient,
#'   so a prediction there is missing: a discrete draw that needs one is
#'   dropped, and an exposure value that reaches one is treated as a value where
#'   the model is undefined. A term whose levels follow the values it is given,
#'   such as [stats::relevel()] of a factor built from the exposure, fails on a
#'   set of exposure values that reaches only one level, which is an error;
#'   give such a term fixed levels. A term that summarizes the exposure over
#'   the rows it is evaluated at, such as `I(a - mean(a))` or
#'   `I(a > median(a))`, is an error, which [stats::predict()] would not raise:
#'   the counterfactual predictions set every row to one exposure value, where
#'   the summary would be taken over that value rather than over the observed
#'   exposure. Compute the summary once, as in `center <- mean(a)` with
#'   `I(a - center)`, or use a term that holds it fixed, such as `scale(a)`.
#'   The same holds for [cut()] at quantiles computed inside the formula. For a
#'   continuous exposure the model is also evaluated on rows other than those
#'   it was fitted on, the distinct rows of each resample, so a term that
#'   summarizes a covariate over the rows, such as `I(x - mean(x))`, is an
#'   error there too; on a discrete exposure it is evaluated on its own rows
#'   and such a term is read as written. A formula without the exposure, such
#'   as `y ~ 1`, implies no effect. For a discrete exposure its truth is zero.
#'   For a continuous exposure its truth is zero when the working model has an
#'   intercept; without one, the projection of a constant curve onto the
#'   exposure terms is generally not zero. As with `exposure_formula`, the
#'   formula reads its variables from the exposure, `.covariates`, and the
#'   outcome, and a dot stands for the exposure and the covariates. A string is
#'   read as a formula, as [stats::as.formula()] reads it.
#' @param outcome_type One of `"auto"` (detect from the outcome, the default),
#'   `"continuous"`, or `"binary"`.
#' @param truncation An optional length-two numeric vector `c(lower, upper)`
#'   bounding the fitted propensity for a single run. `NULL` (the default)
#'   applies no truncation. A pair of bounds describes the one-dimensional
#'   simplex of a binary exposure, so it applies to binary exposures only and
#'   is an error for a categorical or continuous exposure.
#' @param truncation_grid An optional numeric vector of truncation levels, each
#'   entry in `[0, 1/k)` for an exposure with `k` levels, which is `[0, 0.5)`
#'   for a binary exposure, and in `[0, 1)` for a continuous one. All truncation
#'   levels share one set of bootstrap draws, and the grid overrides
#'   `truncation`. What an entry means depends on the exposure type. For a
#'   binary exposure it is a lower bound and becomes the truncation level
#'   `c(lower, 1 - lower)`. For a categorical exposure it raises every fitted
#'   probability below it and renormalizes each row, leaving no upper bound to
#'   apply or report. For a continuous exposure it is an upper-tail probability:
#'   `0.05` caps the stabilized weight at the 0.95 quantile of the weights
#'   under the observed fit, held fixed across the bootstrap draws, and `0`
#'   leaves the weight uncapped. The results report the cap itself in
#'   `truncation_upper`, not the entry.
#' @param n_boot The number of bootstrap datasets. Defaults to `500`. Must be at
#'   least 2, since the Monte Carlo standard error needs two draws.
#' @param error_dist The bootstrap error model for continuous outcomes, one of
#'   `"normal"` (add Gaussian noise matched to the residual standard deviation,
#'   the default) or `"empirical"` (resample residuals). Ignored for binary
#'   outcomes.
#' @param exposure_type One of `"auto"` (detect from the data, the default),
#'   `"binary"`, `"categorical"`, or `"continuous"`. A type you supply is used
#'   as given rather than detected, and it is rejected only when the exposure
#'   column cannot hold it: `"binary"` needs exactly two distinct values,
#'   `"continuous"` needs a numeric column, and `"categorical"` needs at least
#'   two levels. For a discrete exposure, the analysis depends only on the
#'   number of levels, so declaring `"categorical"` on a two-level column gives
#'   the same result as `"binary"`.
#' @param reference_level The exposure level every contrast is taken against.
#'   `NULL` (the default) takes the first level, which is the lower of the two
#'   values for a binary exposure and the first factor level otherwise.
#'   Supplying `reference_level` for a continuous exposure is an error.
#' @param msm_formula An optional one-sided formula for the marginal structural
#'   working model of a continuous exposure, for example `~ a + I(a^2)`.
#'   `NULL` (the default) fits a model linear in the exposure and reports its
#'   slope, named after the exposure column. The intercept is not part of the
#'   reported estimand. A data-dependent basis such
#'   as `poly()` or `scale()` of the exposure is computed once from the observed
#'   exposure and held fixed wherever the working model is evaluated. The
#'   working model reads the exposure alone, and a dot stands for it; a term
#'   that reads values from anywhere else is an error, checked as it is for
#'   `exposure_formula`. The working model is evaluated at exposure values the
#'   data never held, and the projection rule evaluates it at a number of values
#'   that differs from the number of observed rows, so a term that summarizes
#'   the exposure over the values it is given, such as
#'   `I(a > median(a))`, `rank(a)`, `I(a / length(a))`, or [cut()] at quantiles
#'   computed inside the formula, is an error, as it is for `outcome_formula`;
#'   compute the summary once and pass it as a constant. A formula with a
#'   response is an error too, since the
#'   response is the counterfactual mean outcome the diagnostic supplies. A
#'   string is read as a formula, as [stats::as.formula()] reads it. A discrete
#'   estimand is a set of contrasts and imposes no working model, so supplying
#'   `msm_formula` for a discrete exposure is an error.
#'
#' @return An `eta_bias_result` object, an S7 subclass of
#'   [positivity_diagnostic]. Its `@results` tibble has one row per estimand term
#'   and truncation level, with the columns `term`, `truncation_lower`,
#'   `truncation_upper`, `bias` (ETA.Bias), `mc_se` (the Monte Carlo standard
#'   error of the bias), `boot_mean` (the mean bootstrap estimate), `boot_sd`
#'   (the standard deviation of the bootstrap estimates), and `bias_to_sd` (the
#'   bias divided by `boot_sd`), in that order. An estimator whose bootstrap
#'   estimates do not vary has a `boot_sd` of zero, so its `bias_to_sd` is
#'   `Inf` or `-Inf` with the sign of the bias, and `NaN` when the bias is
#'   zero too. `term` names the estimand
#'   contrast as `<level> - <reference level>`, so an exposure coded 0/1 has the
#'   single term `"1 - 0"`; for a continuous exposure it names a working-model
#'   coefficient instead. A continuous run has no lower cap to
#'   place on a density ratio, so `truncation_lower` is `NA_real_` and
#'   `truncation_upper` holds the weight cap, which is `Inf` where no cap was
#'   applied. The object also carries the properties `@estimator`, `@truth` (a
#'   named numeric vector holding one truth per term), and `@boot_estimates` (a
#'   list of bootstrap-estimate vectors, one per row of `@results`).
#'
#'   [generics::glance()] returns a one-row tibble with `n` (the sample size),
#'   `estimator`, and `n_boot`. A run that dropped a bootstrap draw adds
#'   `n_boot_used`, the number of draws retained, counted as the smallest number
#'   any reported row was formed from; a run that dropped none omits the column.
#'   A single-term estimand adds `truth`; an estimand of more than one term has
#'   no single truth, so it reports `n_terms` in its place. A result of one row
#'   then adds `bias`, `mc_se`, `boot_sd`, and `bias_to_sd`, while a result of
#'   more rows replaces those four with `n_levels`, `bias_min`, and `bias_max`,
#'   the last two taken over the rows that kept a draw and missing when none
#'   did. The number of rows, not the argument used, decides which columns
#'   appear, so a length-one `truncation_grid` gives the one-row form only when
#'   the estimand also has a single term.
#'
#' @references
#' Petersen ML, Porter KE, Gruber S, Wang Y, van der Laan MJ (2012). Diagnosing
#' and responding to violations in the positivity assumption. *Statistical
#' Methods in Medical Research*, 21(1):31-54. \doi{10.1177/0962280210386207}
#'
#' @examples
#' set.seed(1)
#' n <- 300
#' x1 <- rnorm(n)
#' x2 <- rnorm(n)
#' a <- rbinom(n, 1, plogis(x1 + x2))
#' y <- a + x1 + x2 + rnorm(n)
#' df <- data.frame(a = a, y = y, x1 = x1, x2 = x2)
#'
#' # n_boot is small here to keep the example fast.
#' check_eta_bias(df, a, y, c(x1, x2), estimator = "ipw", n_boot = 25)
#'
#' # An estimator of your own reads one bootstrap dataset per draw. The exposure
#' # arrives as a factor of its own levels, so the fitted coefficient is named
#' # for the level it contrasts.
#' by_hand <- function(.data) {
#'   coef(lm(y ~ a + x1 + x2, data = .data))[["a1"]]
#' }
#' check_eta_bias(
#'   df,
#'   a,
#'   y,
#'   c(x1, x2),
#'   estimator = list(gformula = by_hand),
#'   n_boot = 25
#' )
#'
#' @export
check_eta_bias <- function(
  .data,
  .exposure,
  .outcome,
  .covariates,
  estimator = c("ipw", "gcomp", "aipw"),
  exposure_formula = NULL,
  outcome_formula = NULL,
  outcome_type = c("auto", "continuous", "binary"),
  truncation = NULL,
  truncation_grid = NULL,
  n_boot = 500,
  error_dist = c("normal", "empirical"),
  exposure_type = c("auto", "binary", "categorical", "continuous"),
  reference_level = NULL,
  msm_formula = NULL
) {
  validate_data_frame(.data)
  custom <- resolve_custom_estimator(estimator)
  if (is.null(custom)) {
    estimator <- resolve_arg_match(rlang::arg_match(estimator))
  } else {
    estimator <- custom$label
    validate_custom_estimator_args(truncation, truncation_grid, estimator)
  }
  outcome_type <- resolve_arg_match(rlang::arg_match(outcome_type))
  error_dist <- resolve_arg_match(rlang::arg_match(error_dist))
  validate_count(n_boot, arg_name = "n_boot", min = 2)

  exposure_pos <- eval_select_column(
    rlang::enquo(.exposure),
    .data,
    ".exposure"
  )
  outcome_pos <- eval_select_column(rlang::enquo(.outcome), .data, ".outcome")
  covariate_pos <- eval_select_columns(
    rlang::enquo(.covariates),
    .data,
    ".covariates"
  )
  validate_column_selection(covariate_pos, ".covariates")

  exposure_name <- names(exposure_pos)
  outcome_name <- names(outcome_pos)
  covariate_names <- names(covariate_pos)

  # The treatment model would separate perfectly on the exposure and the outcome
  # model would absorb the whole treatment effect, so neither may appear among
  # the covariates.
  overlap <- intersect(covariate_pos, c(exposure_pos, outcome_pos))
  if (length(overlap) > 0) {
    overlapping <- names(.data)[overlap]
    abort(
      c(
        "{.arg .covariates} must not include the exposure or outcome column.",
        x = "{.val {overlapping}} {?is/are} also selected by {.arg .exposure} or {.arg .outcome}."
      ),
      error_class = "positively_selection_error"
    )
  }

  validate_eta_covariates(.data, covariate_names)
  validate_finite_columns(.data, covariate_names, ".covariates")
  validate_numeric_columns(.data, outcome_name, ".outcome")
  validate_finite_columns(.data, outcome_name, ".outcome")

  # The exposure is not required to be numeric: a factor, character, or logical
  # column is a valid discrete exposure, matching check_extrapolation(). Only
  # missingness and the resolved type are enforced here.
  exposure_vec <- .data[[exposure_pos]]
  if (anyNA(exposure_vec)) {
    abort(
      "{.arg .exposure} must not contain missing values.",
      error_class = "positively_missing_error"
    )
  }
  validate_finite_columns(.data, exposure_name, ".exposure")

  # A formula written as a string is read in the caller's environment, as a
  # modeling function reads one.
  exposure_formula <- eta_read_formula(
    exposure_formula,
    "exposure_formula",
    rlang::caller_env()
  )
  outcome_formula <- eta_read_formula(
    outcome_formula,
    "outcome_formula",
    rlang::caller_env()
  )
  msm_formula <- eta_read_formula(
    msm_formula,
    "msm_formula",
    rlang::caller_env()
  )

  # The resolved type is checked against the column on both paths, which is what
  # rules out a one-level factor: detection reads it as binary, and eta_spec()
  # would otherwise code its single level to 0, leaving a treatment mechanism
  # with no second arm and a finite, unwarned, meaningless bias.
  exposure_type <- resolve_exposure_type(
    exposure_type,
    exposure_vec,
    supported = diagnostic_supported_types()[["eta_bias"]],
    fn = "check_eta_bias"
  )

  validate_eta_estimand_args(
    exposure_type,
    estimator = estimator,
    builtin = is.null(custom),
    reference_level = reference_level,
    msm_formula = msm_formula
  )

  spec <- eta_spec(
    exposure_vec,
    exposure_type,
    reference_level = reference_level,
    msm_formula = msm_formula,
    exposure_name = exposure_name
  )

  # The multinomial treatment mechanism is the only part of the run that needs
  # nnet, and it is refit once per bootstrap draw, so availability is settled
  # here rather than inside the loop. Two levels take a logistic fit and never
  # reach it, and a continuous exposure has no level to model.
  needs_multinom <- spec$type != "continuous" && spec$k > 2
  if (needs_multinom && !rlang::is_installed("nnet")) {
    abort(
      c(
        "A categorical exposure of more than two levels requires the {.pkg nnet} package.",
        i = "Install {.pkg nnet} to run {.fn check_eta_bias} on this exposure."
      ),
      error_class = "positively_missing_package_error"
    )
  }

  # The truncation bounds are resolved after the exposure type, because what a
  # grid point bounds, and how large it may be, both depend on the type.
  levels <- resolve_truncation_levels(
    truncation,
    truncation_grid,
    spec,
    call = rlang::current_env()
  )

  a <- spec$a
  y <- as.double(.data[[outcome_pos]])
  covariates <- .data[covariate_pos]

  outcome_type <- resolve_outcome_type(outcome_type, y)
  if (outcome_type == "binary" && !all(y %in% c(0, 1))) {
    bad <- utils::head(unique(y[!y %in% c(0, 1)]), 5)
    abort(
      c(
        "{.arg .outcome} must contain only {.val {0}} and {.val {1}} when {.arg outcome_type} is {.val {\"binary\"}}.",
        x = "Found other values, including {.val {bad}}."
      ),
      error_class = "positively_range_error"
    )
  }

  formulas <- resolve_eta_formulas(
    exposure_formula,
    outcome_formula,
    exposure_name,
    outcome_name,
    covariate_names,
    data = eta_formula_columns(
      covariates,
      a,
      y,
      exposure_name,
      outcome_name,
      spec
    ),
    outcome_other_rows = spec$type == "continuous"
  )

  run <- eta_bias_bootstrap(
    a = a,
    y = y,
    covariates = covariates,
    exposure_name = exposure_name,
    outcome_name = outcome_name,
    estimator = estimator,
    estimator_fn = custom$fn,
    outcome_type = outcome_type,
    error_dist = error_dist,
    levels = levels,
    n_boot = n_boot,
    formulas = formulas,
    spec = spec,
    call = rlang::current_env()
  )

  # A continuous run resolves its weight cap from the observed fit, so the
  # bounds the results report come back from the bootstrap rather than from the
  # arguments alone.
  levels <- run$levels
  results <- tibble::tibble(
    term = run$term,
    truncation_lower = levels$lower[run$level],
    truncation_upper = levels$upper[run$level],
    bias = run$boot_mean - unname(run$truth[run$term]),
    mc_se = run$boot_sd / sqrt(run$n_valid),
    boot_mean = run$boot_mean,
    boot_sd = run$boot_sd
  )
  results$bias_to_sd <- results$bias / results$boot_sd

  eta_bias_result(
    results = results,
    exposure = exposure_name,
    exposure_type = exposure_type,
    n = nrow(.data),
    params = list(
      estimator = estimator,
      outcome_type = outcome_type,
      error_dist = error_dist,
      n_boot = n_boot,
      truncation = truncation,
      truncation_grid = truncation_grid,
      reference_level = reference_level,
      msm_formula = msm_formula
    ),
    call = rlang::current_call(),
    estimator = estimator,
    truth = run$truth,
    boot_estimates = run$boot_estimates
  )
}

# ---- Argument resolution --------------------------------------------------

#' Resolve an estimator supplied as a function
#'
#' `estimator` names one of the built-in estimators or supplies one, so the
#' string form is left to [rlang::arg_match()] and the two function forms are
#' read here. A bare function has no name of its own that survives being passed
#' as an argument, so it takes the label `"custom"`; a length-one list labels the
#' function it holds by its name.
#'
#' @param estimator The `estimator` argument as supplied.
#' @param call The calling environment, used to build the error's call.
#'
#' @return `NULL` when `estimator` is a string, leaving it to be matched against
#'   the built-in menu, and otherwise a list of the `label` and the function
#'   `fn`.
#' @keywords internal
#' @noRd
resolve_custom_estimator <- function(estimator, call = rlang::caller_env()) {
  if (is.character(estimator)) {
    return(NULL)
  }
  if (is.function(estimator)) {
    return(list(label = "custom", fn = estimator))
  }
  if (is.list(estimator) && length(estimator) == 1) {
    label <- names(estimator)
    labeled <- !is.null(label) && !is.na(label) && nzchar(label)
    if (labeled && is.function(estimator[[1]])) {
      return(list(label = label, fn = estimator[[1]]))
    }
  }
  abort(
    c(
      "{.arg estimator} must be the name of a built-in estimator, a function, or
       a length-one list whose name labels the function it holds.",
      i = "The built-in estimators are {.val ipw}, {.val gcomp}, and
           {.val aipw}.",
      i = "A bare function is labeled {.val custom}.",
      x = "Found a {.cls {class(estimator)[[1]]}}."
    ),
    error_class = "positively_args_error",
    call = call
  )
}

#' Reject the truncation arguments an estimator of the caller's own cannot use
#'
#' Both arguments bound a fitted nuisance model inside the estimator, and an
#' estimator supplied as a function receives the bootstrap dataset rather than
#' any nuisance fit of ours. Honoring either would leave the caller a sweep
#' whose every level reported the same untruncated number, and a flat sweep is
#' itself a finding.
#'
#' @param truncation The supplied probability bounds, or `NULL`.
#' @param truncation_grid The supplied grid, or `NULL`.
#' @param label The estimator's label, used to name what the arguments were
#'   supplied alongside.
#' @param call The calling environment, used to build the error's call.
#'
#' @return `NULL`, invisibly, when neither argument was supplied.
#' @keywords internal
#' @noRd
validate_custom_estimator_args <- function(
  truncation,
  truncation_grid,
  label,
  call = rlang::caller_env()
) {
  supplied <- c(
    if (!is.null(truncation)) "truncation",
    if (!is.null(truncation_grid)) "truncation_grid"
  )
  if (length(supplied) == 0) {
    return(invisible(NULL))
  }
  abort(
    c(
      "{.arg {supplied}} {?bounds/bound} a fitted nuisance model, which an
       estimator of your own never receives.",
      x = "{.arg estimator} is the function labeled {.val {label}}.",
      i = "Truncate inside the function, or diagnose a built-in estimator to
           sweep the bound."
    ),
    error_class = "positively_args_error",
    call = call
  )
}

#' Reject the estimand arguments the resolved exposure type leaves nothing for
#'
#' A discrete estimand is a set of contrasts against a reference level; a
#' continuous one is the coefficient set of a working model. Each type therefore
#' has one argument that shapes the estimand and one that says nothing on it, and
#' the augmented estimator is defined for the discrete estimand alone. Each
#' unusable argument is refused rather than ignored, because silently dropping any
#' of them would report a number the caller did not ask for.
#'
#' @param exposure_type The resolved exposure type.
#' @param estimator The estimator's label.
#' @param builtin Whether `estimator` names one of the built-in estimators. The
#'   augmented estimator's restriction describes what the built-in path computes,
#'   so it says nothing about an estimator the caller supplied, whatever that one
#'   is labeled.
#' @param reference_level The supplied reference level, or `NULL`.
#' @param msm_formula The supplied working-model formula, or `NULL`.
#' @param call The calling environment, used to build the error's call.
#'
#' @return `NULL`, invisibly, when every supplied argument applies.
#' @keywords internal
#' @noRd
validate_eta_estimand_args <- function(
  exposure_type,
  estimator,
  builtin,
  reference_level,
  msm_formula,
  call = rlang::caller_env()
) {
  if (exposure_type != "continuous") {
    if (!is.null(msm_formula)) {
      abort(
        c(
          "{.arg msm_formula} sets the working model a continuous exposure is
           summarized by.",
          x = "{.arg .exposure} is {exposure_type}.",
          i = "A discrete estimand contrasts each level against
               {.arg reference_level}, which imposes no working model."
        ),
        error_class = "positively_args_error",
        call = call
      )
    }
    return(invisible(NULL))
  }

  if (builtin && estimator == "aipw") {
    abort(
      c(
        "{.arg estimator} {.val aipw} is not available for a continuous
         exposure.",
        i = "The augmented estimator's correction is a sum over exposure
             levels, so it is available only for a binary or categorical
             exposure.",
        i = "Use {.val ipw} or {.val gcomp}."
      ),
      error_class = "positively_args_error",
      call = call
    )
  }
  if (!is.null(reference_level)) {
    abort(
      c(
        "{.arg reference_level} names the level every contrast is taken against,
         which a continuous exposure does not have.",
        i = "A continuous estimand is the coefficient set of the working model
             set by {.arg msm_formula}."
      ),
      error_class = "positively_args_error",
      call = call
    )
  }
  invisible(NULL)
}

#' Resolve the truncation levels for a run or a sweep
#'
#' Returns the per-level lower and upper probability bounds. A `truncation_grid`
#' takes precedence, a single `truncation` bound is used as supplied, and when
#' both are `NULL` the run applies no truncation.
#'
#' The upper bound belongs to two levels alone. There the simplex is
#' one-dimensional, so a lower bound on one level is an upper bound on the other
#' and a grid point expands to `c(lower, 1 - lower)`. Past two levels truncation
#' raises every level from below and renormalizes, which leaves no upper bound to
#' apply and none to report, so the upper bound is `NA_real_` at every level.
#'
#' A continuous exposure bounds a stabilized density ratio rather than a
#' probability, so a grid point is the upper-tail probability above the cap on
#' that weight and the pair of probability bounds has nothing to bound. The cap
#' itself depends on the observed fit, so it is filled in by the bootstrap; only
#' the upper-tail probabilities are settled here.
#'
#' @param truncation A length-two bound or `NULL`.
#' @param truncation_grid A vector of lower bounds, or of upper-tail
#'   probabilities for a continuous exposure, or `NULL`.
#' @param spec The exposure specification from `eta_spec()`, whose type and level
#'   count decide what a grid point bounds and how large it may be.
#'
#' @return A list with numeric vectors `lower` and `upper`, one entry per level,
#'   and for a continuous exposure the `quantile` levels the caps come from.
#' @keywords internal
#' @noRd
resolve_truncation_levels <- function(
  truncation,
  truncation_grid,
  spec,
  call = rlang::caller_env()
) {
  if (spec$type == "continuous") {
    return(resolve_weight_truncation_levels(
      truncation,
      truncation_grid,
      call = call
    ))
  }
  k <- spec$k
  two_sided <- k == 2
  if (!is.null(truncation_grid)) {
    validate_truncation_grid(truncation_grid, k = k, call = call)
    upper <- if (two_sided) {
      1 - truncation_grid
    } else {
      rep(NA_real_, length(truncation_grid))
    }
    list(lower = truncation_grid, upper = upper)
  } else if (!is.null(truncation)) {
    if (!two_sided) {
      abort(
        c(
          "{.arg truncation} bounds a fitted probability from both sides, which
           describes a two-level exposure only.",
          x = "{.arg .exposure} has {k} levels.",
          i = "Use {.arg truncation_grid} to raise every level from below."
        ),
        error_class = "positively_args_error",
        call = call
      )
    }
    validate_truncation(truncation, call = call)
    list(lower = truncation[[1]], upper = truncation[[2]])
  } else {
    list(lower = 0, upper = if (two_sided) 1 else NA_real_)
  }
}

#' Resolve the upper-tail probabilities a continuous run caps its weights at
#'
#' The estimator's weight is the stabilized density ratio, so there is no lower
#' cap to place on it and the reported lower bound is missing at every level. The
#' upper bound is the cap, which the bootstrap resolves from the observed fit and
#' writes back over the placeholder left here.
#'
#' @inheritParams resolve_truncation_levels
#'
#' @return A list of `lower`, `upper`, and `quantile`, one entry per level.
#' @keywords internal
#' @noRd
resolve_weight_truncation_levels <- function(
  truncation,
  truncation_grid,
  call = rlang::caller_env()
) {
  if (!is.null(truncation)) {
    abort(
      c(
        "{.arg truncation} is a pair of probability bounds, but the weights for
         a continuous exposure are density ratios, not probabilities.",
        i = "Use {.arg truncation_grid} to cap the stabilized weight at a
             quantile of its own distribution."
      ),
      error_class = "positively_args_error",
      call = call
    )
  }
  quantile_levels <- if (is.null(truncation_grid)) {
    0
  } else {
    validate_truncation_grid(
      truncation_grid,
      exposure_type = "continuous",
      call = call
    )
  }
  n_levels <- length(quantile_levels)
  list(
    lower = rep(NA_real_, n_levels),
    upper = rep(NA_real_, n_levels),
    quantile = quantile_levels
  )
}

#' Validate the covariate columns for the ETA.Bias bootstrap
#'
#' The treatment and outcome models accept any covariate type that
#' [stats::glm()] can expand into model terms: numeric, logical, factor, and
#' character. Other column types, such as list or date columns, are rejected.
#' Missing values are rejected regardless of type, since the bootstrap resamples
#' complete covariate rows.
#'
#' @param .data The data frame.
#' @param columns A character vector of covariate column names.
#' @param call The calling environment, used to build the error's call.
#'
#' @return `.data`, invisibly, when every covariate is a supported type and free
#'   of missing values.
#' @keywords internal
#' @noRd
validate_eta_covariates <- function(
  .data,
  columns,
  call = rlang::caller_env()
) {
  is_supported <- function(column) {
    value <- .data[[column]]
    is.numeric(value) ||
      is.logical(value) ||
      is.factor(value) ||
      is.character(value)
  }
  unsupported <- columns[!vapply(columns, is_supported, logical(1))]
  if (length(unsupported) > 0) {
    abort(
      c(
        "{.arg .covariates} must select numeric, logical, factor, or character columns.",
        x = "{.val {unsupported}} {?is/are} of an unsupported type."
      ),
      error_class = "positively_type_error",
      call = call
    )
  }
  missing_columns <- columns[vapply(
    columns,
    function(column) anyNA(.data[[column]]),
    logical(1)
  )]
  if (length(missing_columns) > 0) {
    abort(
      c(
        "{.arg .covariates} must not contain missing values.",
        x = "Missing values in {.val {missing_columns}}."
      ),
      error_class = "positively_missing_error",
      call = call
    )
  }
  invisible(.data)
}

#' Resolve the outcome type, detecting it when requested
#'
#' @param outcome_type One of `"auto"`, `"continuous"`, or `"binary"`.
#' @param y The outcome vector.
#'
#' @return `"continuous"` or `"binary"`.
#' @keywords internal
#' @noRd
resolve_outcome_type <- function(outcome_type, y) {
  if (outcome_type != "auto") {
    return(outcome_type)
  }
  values <- unique(y)
  if (length(values) == 2 && all(values %in% c(0, 1))) {
    "binary"
  } else {
    "continuous"
  }
}

#' Resolve the treatment and outcome model formulas
#'
#' Builds the default main-effects formulas when the user supplies none, and
#' records whether both formulas are the defaults so the bootstrap can take its
#' fast matrix path.
#'
#' @param exposure_formula A user formula for the treatment model or `NULL`.
#' @param outcome_formula A user formula for the outcome model or `NULL`.
#' @param exposure_name The exposure column name.
#' @param outcome_name The outcome column name.
#' @param covariate_names The covariate column names.
#'
#' @param call The calling environment, used to build the error's call.
#'
#' @param data The columns from `eta_formula_columns()`, on which a user
#'   formula is checked to read only the columns its model is fitted on, or
#'   `NULL` to skip that check.
#' @param outcome_other_rows Whether the outcome model is evaluated on rows
#'   other than those it was fitted on, as it is for a continuous exposure.
#'
#' @return A list with the resolved `exposure` and `outcome` formulas, the
#'   formulas as written in `exposure_shown` and `outcome_shown`, for errors to
#'   quote, a logical `default` flag that is `TRUE` when neither was supplied,
#'   and a logical `outcome_supplied` flag, which decides how a discrete
#'   exposure is coded for the outcome model.
#' @keywords internal
#' @noRd
resolve_eta_formulas <- function(
  exposure_formula,
  outcome_formula,
  exposure_name,
  outcome_name,
  covariate_names,
  data = NULL,
  outcome_other_rows = FALSE,
  call = rlang::caller_env()
) {
  if (!is.null(exposure_formula)) {
    validate_eta_exposure_formula(
      exposure_formula,
      exposure_name,
      outcome_name,
      call = call
    )
  }
  if (!is.null(outcome_formula)) {
    validate_eta_outcome_formula(outcome_formula, call = call)
  }
  default <- is.null(exposure_formula) && is.null(outcome_formula)
  # A dot stands for the columns each model is fitted on, and is expanded here
  # against their names rather than against the frame a fit is handed, which
  # past two levels holds the exposure as a matrix of level indicators whose
  # columns a dot would otherwise pick up as variables of their own.
  # The errors quote a formula as it was written, before its dot is expanded.
  exposure_columns <- c(covariate_names, exposure_name)
  outcome_columns <- c(covariate_names, exposure_name, outcome_name)
  exposure_shown <- if (!is.null(exposure_formula)) deparse1(exposure_formula)
  outcome_shown <- if (!is.null(outcome_formula)) deparse1(outcome_formula)
  if (!is.null(exposure_formula)) {
    exposure_formula <- eta_expand_dot(exposure_formula, exposure_columns)
    if (!is.null(data)) {
      eta_check_formula_rows(
        exposure_formula,
        "exposure_formula",
        data$exposure,
        exposure_shown,
        call = call
      )
    }
  }
  if (!is.null(outcome_formula)) {
    outcome_formula <- eta_expand_dot(outcome_formula, outcome_columns)
    if (!is.null(data)) {
      eta_check_formula_rows(
        outcome_formula,
        "outcome_formula",
        data$outcome,
        outcome_shown,
        exposure_name = exposure_name,
        other_rows = outcome_other_rows,
        call = call
      )
    }
  }
  # Backquoting keeps non-syntactic names intact through parsing, and escapes a
  # backtick inside a name so it cannot end the quoted name early.
  covariate_terms <- paste(backquote_names(covariate_names), collapse = " + ")
  outcome_supplied <- !is.null(outcome_formula)
  exposure_formula <- exposure_formula %||%
    stats::as.formula(paste(
      backquote_names(exposure_name),
      "~",
      covariate_terms
    ))
  outcome_formula <- outcome_formula %||%
    stats::as.formula(paste(
      backquote_names(outcome_name),
      "~",
      backquote_names(exposure_name),
      "+",
      covariate_terms
    ))
  list(
    exposure = exposure_formula,
    outcome = outcome_formula,
    exposure_shown = exposure_shown %||% deparse1(exposure_formula),
    outcome_shown = outcome_shown %||% deparse1(outcome_formula),
    default = default,
    outcome_supplied = outcome_supplied
  )
}

#' Expand the dot of a model formula against the columns it is fitted on
#'
#' @param formula A model formula.
#' @param columns The names of the columns the model is fitted on.
#'
#' @return `formula` with any `.` replaced by the columns its response does not
#'   use, in the environment it was written in.
#' @keywords internal
#' @noRd
eta_expand_dot <- function(formula, columns) {
  if (!"." %in% all.vars(formula)) {
    return(formula)
  }
  template <- structure(
    rep(list(numeric(0)), length(columns)),
    names = columns,
    class = "data.frame",
    row.names = integer(0)
  )
  stats::formula(stats::terms(formula, data = template))
}

#' Require a model formula to read its values from the data
#'
#' Every model the diagnostic fits is refit on each bootstrap draw, which
#' resamples the rows of the exposure, the covariates, and the outcome
#' together. A vector a formula reads from its environment instead, by name or
#' through any call, is not resampled with them, so each refit would pair the
#' resampled rows with that vector in its original order and report a bias
#' that belongs to the mismatch.
#'
#' What the formula reads is found from what it does rather than from the names
#' it holds. The model frame is built on the columns, then built again with the
#' terms of the first, whose predvars hold every data-dependent basis fixed, on
#' the same columns with their rows shifted by one. Every variable of a frame
#' that reads only those columns comes back shifted by one row too. A variable
#' that reads values from anywhere else does not, unless those values are all
#' equal, in which case reading them is harmless. An element of a list, a
#' function, or a constant such as a scalar or the breaks of [cut()] follows
#' the rows whatever its length, so each may come from the environment. A term
#' that depends on the order of the rows, such as [cumsum()], fails the check
#' as well, and has no meaning under a resample of the rows either, as does a
#' term drawn at random, such as [jitter()], which takes other values on every
#' evaluation. A frame that cannot be built on the columns at all, as when a
#' variable is found nowhere or a basis asks for more than the rows hold, is
#' an error of its own that carries the error the frame raised.
#'
#' The columns are those the fits read, coded as the fits code them, so that a
#' term is checked on the values it will be evaluated on.
#'
#' @param formula A model formula with any dot already expanded.
#' @param arg The name of the formula argument, used in the error.
#' @param data A named list of the columns the model is fitted on, coded as
#'   the fit reads them.
#' @param formula_shown The formula as written, for the error to quote.
#' @param hint The advice the error ends with when the formula reads values
#'   from outside the columns.
#' @param failed The message of the error raised when the frame cannot be
#'   built on the columns at all.
#' @param exposure_name The exposure column name, for a formula the model
#'   evaluates at exposure values the data never held, which is checked to
#'   evaluate each row on that row's exposure alone, or `NULL` for one it
#'   evaluates only at the observed rows.
#' @param other_rows Whether the model is also evaluated on rows other than
#'   those it was fitted on, so that a summary of a covariate is an error too,
#'   or, for the working model, at a number of projection nodes other than the
#'   number of observed rows, so that a summary of their count is.
#' @param call The calling environment, used to build the error's call.
#'
#' @return `formula`, invisibly, when every variable follows the rows.
#' @keywords internal
#' @noRd
eta_check_formula_rows <- function(
  formula,
  arg,
  data,
  formula_shown,
  hint = paste(
    "Add the vector to {.arg .data} as a column, select it in",
    "{.arg .covariates}, and refer to it by its column name."
  ),
  failed = c(
    "{.arg {arg}} could not be evaluated on the columns the model is fitted on.",
    x = "Evaluating {.code {formula_shown}} on them raised the error below."
  ),
  exposure_name = NULL,
  other_rows = FALSE,
  call = rlang::caller_env()
) {
  n <- NROW(data[[1L]])
  rows_of <- function(rows) {
    lapply(data, function(column) {
      if (is.matrix(column)) column[rows, , drop = FALSE] else column[rows]
    })
  }
  frame_on <- function(object, rows) {
    suppressWarnings(stats::model.frame(
      object,
      data = rows_of(rows),
      na.action = stats::na.pass
    ))
  }
  # A frame that cannot be built on the rows in order fails for a reason of
  # its own, which the parent error states. The hint on where a variable
  # should come from belongs only to a formula that reads one from outside
  # the columns that is found nowhere or is not one value per row.
  full <- rlang::try_fetch(
    frame_on(formula, seq_len(n)),
    error = function(cnd) {
      misplaced <- eta_misplaced_variables(formula, names(data), n)
      abort(
        c(failed, i = if (length(misplaced) > 0) hint),
        error_class = "positively_formula_error",
        call = call,
        parent = cnd
      )
    }
  )
  if (n < 2L) {
    return(invisible(formula))
  }
  shift <- c(seq.int(2L, n), 1L)
  shifted <- rlang::try_fetch(
    frame_on(attr(full, "terms"), shift),
    error = function(cnd) {
      abort(
        c(
          "{.arg {arg}} must read its variables from the columns the model is fitted on.",
          x = paste(
            "{.code {formula_shown}} could be evaluated on the rows of the",
            "data in order but not on the same rows reordered, so it reads",
            "values from outside those columns or from the order of the rows."
          ),
          i = paste(
            "Each bootstrap draw resamples the rows of the data, and values",
            "from outside them would not be resampled with them."
          ),
          i = hint
        ),
        error_class = "positively_formula_error",
        call = call,
        parent = cnd
      )
    }
  )
  follows <- vapply(
    seq_along(full),
    function(j) eta_column_follows(full[[j]], shifted[[j]], shift),
    logical(1)
  )
  if (all(follows)) {
    if (!is.null(exposure_name)) {
      eta_check_formula_points(
        full,
        data,
        exposure_name,
        arg,
        formula_shown,
        other_rows = other_rows,
        call = call
      )
    }
    return(invisible(formula))
  }
  read <- names(full)[!follows]
  abort(
    c(
      "{.arg {arg}} must read its variables from the columns the model is fitted on.",
      x = paste(
        "In {.code {formula_shown}}, {.code {read}} {?does/do} not line up with",
        "the rows of the data: {?it comes/they come} from outside those",
        "columns, {?depends/depend} on the order of the rows, or {?is/are}",
        "random."
      ),
      i = paste(
        "Each bootstrap draw resamples the rows of the data, and values from",
        "outside them would not be resampled with them."
      ),
      i = hint
    ),
    error_class = "positively_formula_error",
    call = call
  )
}

#' Name the variables a formula reads from outside its columns that cannot be
#' one value per row
#'
#' @param formula A model formula.
#' @param columns The names of the columns the model is fitted on.
#' @param n The number of rows.
#'
#' @return The names of the variables outside `columns` that are found
#'   nowhere, or that the formula reads as they stand although they do not
#'   hold one value per row. A constant such as a degree or a set of breaks
#'   passed to a function is not among them.
#' @keywords internal
#' @noRd
eta_misplaced_variables <- function(formula, columns, n) {
  outside <- setdiff(eta_formula_names(formula), columns)
  if (length(outside) == 0L) {
    return(character(0))
  }
  env <- environment(formula) %||% globalenv()
  bare <- tryCatch(
    vapply(
      as.list(attr(stats::terms(formula), "variables"))[-1L],
      deparse1,
      character(1)
    ),
    error = function(cnd) character(0)
  )
  misplaced <- vapply(
    outside,
    function(name) {
      if (!exists(name, envir = env)) {
        return(TRUE)
      }
      name %in% bare && NROW(get(name, envir = env)) != n
    },
    logical(1)
  )
  outside[misplaced]
}

#' Name the variables an expression reads
#'
#' Like [all.vars()], except that the name after `$` or `@` is an element or
#' slot of the object before it, not a variable of its own.
#'
#' @param expr An expression or formula.
#'
#' @return A character vector of the distinct names `expr` reads.
#' @keywords internal
#' @noRd
eta_formula_names <- function(expr) {
  if (is.name(expr)) {
    return(as.character(expr))
  }
  if (!is.call(expr)) {
    return(character(0))
  }
  parts <- as.list(expr)
  if (
    identical(parts[[1L]], as.name("$")) || identical(parts[[1L]], as.name("@"))
  ) {
    return(eta_formula_names(parts[[2L]]))
  }
  unique(unlist(lapply(parts[-1L], eta_formula_names), use.names = FALSE))
}

#' Require a formula to evaluate each row on that row's values alone
#'
#' The outcome model and the working model are evaluated at exposure values
#' the data never held: the outcome model at each level or value the
#' counterfactual sets every row to, and the working model at the nodes of the
#' projection rule and at every drawn exposure. A term that summarizes the
#' exposure over the rows it is given, such as `I(a - mean(a))`,
#' `I(a > median(a))`, or [cut()] at quantiles of the exposure, would take that
#' summary over those values rather than over the observed exposure, and so
#' describe a model other than the one that was fitted. A term whose summary
#' the fit holds fixed through its predvars, such as [scale()], [poly()], or
#' [splines::ns()], keeps the observed one.
#'
#' The frame is rebuilt with the terms of the observed one, the covariates as
#' observed, and the exposure changed at some rows and kept at others: every
#' row set to one observed value; the first half of the rows kept with the rest
#' set to the least or the greatest exposure; and the lower half of the
#' exposure, by value, kept with the upper half replaced by copies of it, and
#' the reverse. The last two keep the values distinct, so a summary that fails
#' on repeated values, as quantile breaks do once they coincide, is still
#' examined. A row whose own values are unchanged must come back unchanged.
#'
#' A rebuild that fails is passed over, as a term whose levels follow the
#' values it is given, such as [relevel()] of a factor built from the exposure,
#' can fail on a set of values that reaches only one level, which is an error
#' of its own where the model is evaluated. A formula that fails on every
#' rebuild cannot be evaluated anywhere but at the observed exposure, which is
#' an error here.
#'
#' Where the model is also evaluated on rows other than those it was fitted on,
#' as the outcome model of a continuous exposure is, on the distinct rows of
#' each resample, the frame is rebuilt on the first and on the second half of
#' the rows as well, and a term that summarizes a covariate over its rows, such
#' as `I(x - mean(x))`, is an error too. The working model is rebuilt on the
#' halves as well, since the projection rule evaluates it at a number of nodes
#' other than the number of observed rows, and a term that reads only the
#' count of the values it is given, such as `I(a / length(a))`, passes every
#' rebuild above, which keeps that count. A half that fails is
#' passed over as a failed rebuild above is, and a formula that fails on both
#' is an error.
#'
#' @param full The model frame built on the observed rows.
#' @param data The named list of columns `full` was built on.
#' @param exposure_name The exposure column name.
#' @param arg The name of the formula argument, used in the error.
#' @param formula_shown The formula as written, for the error to quote.
#' @param other_rows Whether the model is also evaluated on rows other than
#'   those it was fitted on, or, for the working model, at a number of
#'   projection nodes other than the number of observed rows.
#' @param call The calling environment, used to build the error's call.
#'
#' @return `NULL`, invisibly, when every row depends on its own values alone.
#' @keywords internal
#' @noRd
eta_check_formula_points <- function(
  full,
  data,
  exposure_name,
  arg,
  formula_shown,
  other_rows = FALSE,
  call = rlang::caller_env()
) {
  exposure <- data[[exposure_name]]
  n <- NROW(exposure)
  ordered <- order(exposure)
  # One row per observed value of a discrete exposure, and rows across the
  # range of a continuous one, so that a summary such as the median is passed
  # on both sides.
  distinct <- which(!duplicated(exposure))
  picks <- if (length(distinct) <= 5L) {
    distinct
  } else {
    ordered[unique(round(seq(1, n, length.out = 5L)))]
  }
  kept <- seq_len(n %/% 2L)
  lower <- ordered[seq_len(n %/% 2L)]
  upper <- setdiff(ordered, lower)
  copied <- function(keep, replace) {
    values <- exposure
    values[replace] <- exposure[rep_len(keep, length(replace))]
    list(values = values, rows = keep)
  }
  contexts <- c(
    lapply(picks, function(row) {
      list(
        values = exposure[rep(row, n)],
        rows = which(exposure == exposure[row])
      )
    }),
    lapply(ordered[c(1L, n)], function(row) {
      list(
        values = exposure[c(kept, rep(row, n - length(kept)))],
        rows = kept
      )
    }),
    list(copied(lower, upper), copied(upper, lower))
  )
  terms <- attr(full, "terms")
  frame_on <- function(columns) {
    suppressWarnings(stats::model.frame(
      terms,
      data = columns,
      na.action = stats::na.pass
    ))
  }
  agree_at <- function(frame, rows, at) {
    vapply(
      seq_along(full),
      function(j) {
        eta_values_agree(
          eta_rows(full[[j]], rows),
          eta_rows(frame[[j]], at),
          reference = full[[j]]
        )
      },
      logical(1)
    )
  }
  changed <- rep(FALSE, length(full))
  failure <- NULL
  built <- 0L
  for (context in contexts) {
    moved <- data
    moved[[exposure_name]] <- context$values
    frame <- tryCatch(frame_on(moved), error = identity)
    if (inherits(frame, "error")) {
      failure <- frame
      next
    }
    built <- built + 1L
    changed <- changed | !agree_at(frame, context$rows, context$rows)
  }
  if (built == 0L) {
    abort(
      c(
        "{.arg {arg}} must be a model that can be evaluated at any exposure value.",
        x = paste(
          "{.code {formula_shown}} could not be evaluated on any set of",
          "exposure values other than the observed ones."
        ),
        i = paste(
          "A term computed from the exposure values it is given, such as",
          "{.fn cut} at quantiles of the exposure, fails where those values",
          "are fewer or repeated; compute such breaks once on the observed",
          "exposure and pass them as constants."
        )
      ),
      error_class = "positively_formula_error",
      call = call,
      parent = failure
    )
  }
  if (any(changed)) {
    read <- names(full)[changed]
    abort(
      c(
        "{.arg {arg}} must evaluate each row on the values of that row.",
        x = paste(
          "In {.code {formula_shown}}, {.code {read}} {?changes/change} at a",
          "row when only the exposure at other rows changes, so {?it",
          "summarizes/they summarize} the exposure over the rows the model is",
          "evaluated at."
        ),
        i = paste(
          "The model is evaluated at exposure values the data never held,",
          "where a summary such as {.fn mean} or {.fn median} of the exposure",
          "would be taken over those values rather than over the observed",
          "exposure."
        ),
        i = paste(
          "Compute the summary once and use it as a constant, as in",
          "{.code center <- mean(a)} with {.code I(a - center)}, or use a term",
          "that holds it fixed, such as {.fn scale}, {.fn poly}, or",
          "{.fn splines::ns}."
        )
      ),
      error_class = "positively_formula_error",
      call = call
    )
  }
  if (!other_rows || n < 2L) {
    return(invisible(NULL))
  }
  # The working model reads the exposure alone, so its rows are exposure
  # values, as many as the projection rule or a draw asks for. A draw holds as
  # many exposures as the observed rows, and the nodes of the rule do not.
  working_model <- identical(names(data), exposure_name)
  if (working_model) {
    where <- paste(
      "The working model is evaluated at a different number of exposure",
      "values than there are observed rows."
    )
    moves <- paste(
      "In {.code {formula_shown}}, {.code {read}} {?changes/change} at a",
      "value when only the number of values changes, so {?it",
      "summarizes/they summarize} the exposure over the values the model is",
      "evaluated at."
    )
    summary <- paste(
      "A summary such as {.fn length} or {.fn sum} of the exposure would be",
      "taken over those values rather than over the observed exposure."
    )
    constant <- paste(
      "Compute the summary once and use it as a constant, as in",
      "{.code n_obs <- length(a)} with {.code I(a / n_obs)}."
    )
  } else {
    where <- paste(
      "The outcome model of a continuous exposure is evaluated on the",
      "distinct rows of each resample, rows other than those it was fitted on."
    )
    moves <- paste(
      "In {.code {formula_shown}}, {.code {read}} {?changes/change} at a row",
      "when only other rows change, so {?it summarizes/they summarize} a",
      "column over the rows the model is evaluated at."
    )
    summary <- paste(
      "A summary such as {.fn mean} or {.fn median} of a covariate would be",
      "taken over those rows rather than over the rows the model was fitted",
      "on."
    )
    constant <- paste(
      "Compute the summary once and use it as a constant, as in",
      "{.code center <- mean(x)} with {.code I(x - center)}, or use a term",
      "that holds it fixed, such as {.fn scale}, {.fn poly}, or",
      "{.fn splines::ns}."
    )
  }
  failure <- NULL
  built <- 0L
  for (rows in list(kept, setdiff(seq_len(n), kept))) {
    frame <- tryCatch(frame_on(lapply(data, eta_rows, rows)), error = identity)
    if (inherits(frame, "error")) {
      failure <- frame
      next
    }
    built <- built + 1L
    changed <- changed | !agree_at(frame, rows, seq_along(rows))
  }
  if (built == 0L) {
    abort(
      c(
        "{.arg {arg}} must be a model that can be evaluated on part of the rows.",
        x = paste(
          "{.code {formula_shown}} could not be evaluated on either half of",
          "the rows."
        ),
        i = where
      ),
      error_class = "positively_formula_error",
      call = call,
      parent = failure
    )
  }
  if (!any(changed)) {
    return(invisible(NULL))
  }
  read <- names(full)[changed]
  abort(
    c(
      "{.arg {arg}} must evaluate each row on the values of that row.",
      x = moves,
      i = paste(where, summary),
      i = constant
    ),
    error_class = "positively_formula_error",
    call = call
  )
}

#' Take rows of a model-frame variable
#'
#' @param x A vector or matrix.
#' @param rows The rows to take.
#'
#' @return The rows of `x`.
#' @keywords internal
#' @noRd
eta_rows <- function(x, rows) {
  if (is.matrix(x)) x[rows, , drop = FALSE] else x[rows]
}

#' Compare a model-frame variable with the same variable on shifted rows
#'
#' @param full The variable built on the rows in order.
#' @param shifted The variable built on the rows taken in the order `shift`.
#' @param shift The row order of `shifted`.
#'
#' @return `TRUE` when `shifted` is `full` taken in the order `shift`.
#' @keywords internal
#' @noRd
eta_column_follows <- function(full, shifted, shift) {
  eta_values_agree(eta_rows(full, shift), shifted, reference = full)
}

#' Compare two builds of a model-frame variable
#'
#' A numeric variable is compared to rounding error, since a term such as
#' `I(x - mean(x))` sums its column in another order. That error is measured
#' against the spread of the variable's values, the scale on which its rows
#' differ from one another, and not against their size, since values that
#' differ by a few units on a scale of billions agree to any small relative
#' tolerance without being the values of the rows. A variable whose values are
#' all equal has no spread, and only then is it compared to rounding error of
#' its size. Each column of a matrix variable, such as a basis or a
#' [cbind()] of columns, is compared on its own spread, since one column on a
#' large scale would otherwise set a tolerance that a column beside it on a
#' small scale could pass unexamined.
#'
#' The spread is that of the rows in order, so a term that centers a column
#' far from zero, such as `I(x - mean(x))` of values near a billion that vary
#' by a few units, can differ by more than its rounding error allows and be
#' rejected although it reads only the rows.
#'
#' @param expected The variable as it should be.
#' @param actual The variable as it was built.
#' @param reference The variable on all of the rows in order, whose spread sets
#'   the tolerance.
#'
#' @return `TRUE` when `actual` is `expected`, to rounding error for a numeric
#'   variable.
#' @keywords internal
#' @noRd
eta_values_agree <- function(expected, actual, reference = expected) {
  if (
    !identical(NROW(expected), NROW(actual)) ||
      !identical(NCOL(expected), NCOL(actual))
  ) {
    return(FALSE)
  }
  if (is.matrix(expected) && NCOL(expected) > 1L) {
    return(all(vapply(
      seq_len(NCOL(expected)),
      function(k) {
        eta_values_agree(
          expected[, k],
          eta_column(actual, k),
          reference = eta_column(reference, k)
        )
      },
      logical(1)
    )))
  }
  if (!is.numeric(expected) || !is.numeric(actual)) {
    return(identical(as.character(expected), as.character(actual)))
  }
  expected <- as.numeric(expected)
  actual <- as.numeric(actual)
  if (identical(expected, actual)) {
    return(TRUE)
  }
  # Missing and infinite values carry no rounding error, so they must sit at
  # the same rows and agree exactly.
  finite <- is.finite(expected)
  if (
    !identical(finite, is.finite(actual)) ||
      !identical(expected[!finite], actual[!finite])
  ) {
    return(FALSE)
  }
  expected <- expected[finite]
  actual <- actual[finite]
  if (length(expected) == 0L) {
    return(TRUE)
  }
  reference <- as.numeric(reference)
  reference <- reference[is.finite(reference)]
  spread <- diff(range(reference, expected))
  tolerance <- if (spread > 0) {
    1e-8 * spread
  } else {
    1e-12 * max(abs(expected))
  }
  max(abs(expected - actual)) <= tolerance
}

#' Take one column of a variable that may be a matrix
#'
#' @param x A vector or matrix.
#' @param k The column to take.
#'
#' @return Column `k` of a matrix, or `x` itself otherwise.
#' @keywords internal
#' @noRd
eta_column <- function(x, k) {
  if (is.matrix(x)) x[, k] else x
}

#' Require an outcome-model formula with a response
#'
#' @param outcome_formula The supplied outcome-model formula.
#' @param call The calling environment, used to build the error's call.
#'
#' @return `outcome_formula`, invisibly, when it is a two-sided formula.
#' @keywords internal
#' @noRd
validate_eta_outcome_formula <- function(
  outcome_formula,
  call = rlang::caller_env()
) {
  if (inherits(outcome_formula, "formula") && length(outcome_formula) == 3L) {
    return(invisible(outcome_formula))
  }
  found <- if (inherits(outcome_formula, "formula")) {
    "{.code {deparse1(outcome_formula)}} has no response."
  } else {
    eta_formula_found(outcome_formula)
  }
  abort(
    c(
      "{.arg outcome_formula} must be a two-sided formula, or a string that reads as one.",
      x = found
    ),
    error_class = "positively_formula_error",
    call = call
  )
}

#' Require a one-sided working-model formula
#'
#' @param msm_formula The supplied working-model formula.
#' @param call The calling environment, used to build the error's call.
#'
#' @return `msm_formula`, invisibly, when it is a one-sided formula.
#' @keywords internal
#' @noRd
validate_eta_msm_formula <- function(msm_formula, call = rlang::caller_env()) {
  if (inherits(msm_formula, "formula") && length(msm_formula) == 2L) {
    return(invisible(msm_formula))
  }
  found <- if (inherits(msm_formula, "formula")) {
    "{.code {deparse1(msm_formula)}} has a response."
  } else {
    eta_formula_found(msm_formula)
  }
  abort(
    c(
      "{.arg msm_formula} must be a one-sided formula, or a string that reads as one.",
      x = found,
      i = paste(
        "The working model's response is the counterfactual mean outcome,",
        "which the diagnostic supplies, so it is written as {.code ~ terms}."
      )
    ),
    error_class = "positively_formula_error",
    call = call
  )
}

#' Describe a value supplied where a formula belongs
#'
#' @param x The supplied value.
#'
#' @return A string for the `x` bullet of an error, to be interpolated by cli
#'   in the caller's frame.
#' @keywords internal
#' @noRd
eta_formula_found <- function(x) {
  if (is.character(x) && length(x) == 1L && is.na(x)) {
    "Found a missing string."
  } else if (is.character(x)) {
    cli::format_inline("Found a character vector of length {length(x)}.")
  } else {
    cli::format_inline("Found {.cls {class(x)[[1]]}}.")
  }
}

#' Read a model formula supplied as a string
#'
#' A modeling function such as [stats::lm()] accepts its formula as a string,
#' so a string here is read as one too, in the environment of the call that
#' supplied it. Anything else is returned as it is, for the checks downstream.
#'
#' @param formula The supplied formula, a string, or `NULL`.
#' @param arg The name of the argument, used in the error.
#' @param env The environment the formula is read in.
#' @param call The calling environment, used to build the error's call.
#'
#' @return The formula, or `formula` unchanged when it is not a string.
#' @keywords internal
#' @noRd
eta_read_formula <- function(formula, arg, env, call = rlang::caller_env()) {
  if (!is.character(formula) || length(formula) != 1L || is.na(formula)) {
    return(formula)
  }
  rlang::try_fetch(
    stats::as.formula(formula, env = env),
    error = function(cnd) {
      abort(
        "{.arg {arg}} must be a formula or a string that reads as one.",
        error_class = "positively_formula_error",
        call = call,
        parent = cnd
      )
    }
  )
}

#' Require a treatment-model formula whose response is the bare exposure
#'
#' The treatment model is fitted to the exposure in the coding the bootstrap
#' draws it in, and its fitted values are read as the mechanism the exposure is
#' drawn from. A response that transforms the exposure, or a formula with no
#' response, would fit a model of some other variable while the draws and the
#' weights treat it as a model of the exposure, so either is an error rather
#' than a silently different mechanism. The outcome has no place among the
#' predictors either: the bootstrap draws the exposure from the treatment model
#' before it draws the outcome, so a model that reads the outcome has nothing to
#' be read at.
#'
#' @param exposure_formula The supplied treatment-model formula.
#' @param exposure_name The exposure column name.
#' @param outcome_name The outcome column name.
#' @param call The calling environment, used to build the error's call.
#'
#' @return `exposure_formula`, invisibly, when its response is the exposure
#'   and its predictors leave out the outcome.
#' @keywords internal
#' @noRd
validate_eta_exposure_formula <- function(
  exposure_formula,
  exposure_name,
  outcome_name,
  call = rlang::caller_env()
) {
  two_sided <- inherits(exposure_formula, "formula") &&
    length(exposure_formula) == 3L
  if (two_sided && identical(exposure_formula[[2L]], as.name(exposure_name))) {
    if (outcome_name %in% all.vars(exposure_formula[[3L]])) {
      formula_shown <- deparse1(exposure_formula)
      abort(
        c(
          "{.arg exposure_formula} must not read the outcome.",
          x = "{.code {formula_shown}} reads {.code {outcome_name}}.",
          i = paste(
            "The bootstrap draws the exposure from the treatment model before",
            "it draws the outcome, so the model is written in the covariates."
          )
        ),
        error_class = "positively_formula_error",
        call = call
      )
    }
    return(invisible(exposure_formula))
  }
  found <- if (!inherits(exposure_formula, "formula")) {
    eta_formula_found(exposure_formula)
  } else if (!two_sided) {
    "{.code {deparse1(exposure_formula)}} has no response."
  } else {
    "Its response is {.code {deparse1(exposure_formula[[2L]])}}."
  }
  abort(
    c(
      "{.arg exposure_formula} must have the exposure column itself as its response.",
      x = found,
      i = paste(
        "The treatment model is read as the mechanism the exposure is drawn",
        "from, so its response is {.code {exposure_name}}, unchanged."
      )
    ),
    error_class = "positively_formula_error",
    call = call
  )
}

# ---- Exposure specification -----------------------------------------------

#' Describe the exposure grid, coding, and estimand for one run
#'
#' The three exposure types differ only in the grid of exposure values at which
#' the outcome regression is evaluated and in the marginal structural model that
#' summarizes the resulting counterfactual means. Collecting both in one object
#' keeps the bootstrap engine and the estimators free of exposure-type branches.
#'
#' For a discrete exposure the marginal structural model is the saturated factor
#' model, so summarizing its counterfactual means is a contrast against the
#' reference level and imposes nothing. A binary exposure is the two-level case.
#' A continuous exposure has no levels to saturate, so the working model is a
#' genuine restriction, and the counterfactual mean curve is read at the nodes
#' of a quadrature rule over a normal marginal rather than at a fixed grid.
#'
#' @param exposure_vec The exposure column, before coding.
#' @param exposure_type `"binary"`, `"categorical"`, or `"continuous"`.
#' @param reference_level The level contrasts are taken against, or `NULL` for
#'   the first level.
#' @param msm_formula The one-sided working-model formula for a continuous
#'   exposure, or `NULL` for a model linear in the exposure.
#' @param exposure_name The exposure column name, which names the variable the
#'   working model is written in.
#' @param call The calling environment, used to build the error's call.
#'
#' @return A list with the coded exposure `a` and the coefficient `terms`. A
#'   discrete specification adds the `grid` of exposure codes, the supplied
#'   exposure `values` they stand for, the level `labels`, their count `k`, and
#'   the `reference` index; a continuous one adds
#'   the working-model `design()` closure and the `estimand` columns of that
#'   design.
#' @keywords internal
#' @noRd
eta_spec <- function(
  exposure_vec,
  exposure_type,
  reference_level = NULL,
  msm_formula = NULL,
  exposure_name = NULL,
  call = rlang::caller_env()
) {
  if (exposure_type == "continuous") {
    return(eta_spec_continuous(
      exposure_vec,
      msm_formula,
      exposure_name,
      call = call
    ))
  }
  exposure_factor <- factor(exposure_vec)
  labels <- levels(exposure_factor)
  # A declared categorical type imposes no structure of its own, so a one-level
  # column reaches here whenever it was declared rather than detected. There is
  # no contrast to take against the only level there is.
  if (length(labels) < 2) {
    abort(
      c(
        "{.arg .exposure} must have at least two levels.",
        x = "It has {length(labels)} level{?s}."
      ),
      error_class = "positively_exposure_type_error",
      call = call
    )
  }
  reference <- resolve_reference_level(reference_level, labels, call = call)

  # The exposure as supplied, one value per level in level order, which is what
  # a caller's outcome formula is evaluated on. A factor or character exposure
  # becomes a factor over the observed levels, so a resample or a
  # counterfactual column that holds one level keeps them all; numeric and
  # logical values keep their type.
  values <- exposure_vec[match(labels, as.character(exposure_factor))]
  if (is.factor(values) || is.character(values)) {
    values <- factor(as.character(values), levels = labels)
  }

  # Codes run 0 to K-1 in level order, so a binary exposure keeps the 0/1 coding
  # the logistic treatment model expects and the two-level case reduces exactly.
  list(
    type = exposure_type,
    a = as.double(as.integer(exposure_factor) - 1L),
    grid = as.double(seq_along(labels) - 1L),
    values = values,
    k = length(labels),
    labels = labels,
    reference = reference,
    terms = paste0(labels[-reference], " - ", labels[[reference]])
  )
}

#' Describe the working model of a continuous exposure
#'
#' The estimand is the working model's coefficients other than the intercept,
#' fitted by least squares to the counterfactual mean curve under the normal
#' marginal of the exposure that the stabilized weight reweights to. That
#' projection is an integral against the normal law, evaluated by the rule
#' `eta_projection_rule()` builds once the observed fit fixes the curve and the
#' law. `k`, `labels`, and `reference` are the vocabulary of levels, which a
#' continuous exposure has none of, so `k` is missing rather than one and any
#' branch that reads it without checking the type fails loudly.
#'
#' A working model with a term undefined at some observed exposure, such as
#' `log()` of a value that is not positive, describes exposures the data hold
#' but cannot be fitted to them, and one whose terms are not linearly
#' independent over the observed exposure, such as an indicator no observed
#' value reaches, has no coefficients to estimate. Both are errors.
#'
#' @inheritParams eta_spec
#'
#' @return The continuous exposure specification.
#' @keywords internal
#' @noRd
eta_spec_continuous <- function(
  exposure_vec,
  msm_formula,
  exposure_name,
  call = rlang::caller_env()
) {
  # The design closure below reports its failures against the caller, so the
  # caller is fixed now rather than looked up from wherever the closure runs.
  force(call)
  a <- as.double(exposure_vec)
  if (!is.null(msm_formula)) {
    validate_eta_msm_formula(msm_formula, call = call)
  }
  msm_formula <- msm_formula %||%
    stats::as.formula(paste("~", backquote_names(exposure_name)))
  formula_shown <- deparse1(msm_formula)
  # A dot stands for the one column the working model is written in.
  msm_formula <- eta_expand_dot(msm_formula, exposure_name)
  eta_check_formula_rows(
    msm_formula,
    "msm_formula",
    stats::setNames(list(a), exposure_name),
    formula_shown,
    hint = paste(
      "The working model is a function of the exposure alone, so it reads",
      "no other column."
    ),
    failed = c(
      "{.arg msm_formula} must be a working model of the observed exposure.",
      x = "{.code {formula_shown}} could not be evaluated on it."
    ),
    exposure_name = exposure_name,
    other_rows = TRUE,
    call = call
  )

  # The working model's terms are read once off the observed exposure, so a
  # data-dependent basis such as scale() or poly() is fixed by the observed
  # exposure and is the same basis at the quadrature nodes and at every drawn
  # exposure, rather than rebuilt on each. The levels of a factor or character
  # term and their contrasts are fixed the same way, so a set of exposure
  # values that reaches only some levels is still coded against all of them.
  # An exposure value where a term is undefined keeps its row, so the design
  # stays aligned with the values it was asked for and the row can be
  # recognized and set aside.
  observed <- eta_capture_warnings(tryCatch(
    {
      frame <- stats::model.frame(
        msm_formula,
        data = stats::setNames(list(a), exposure_name),
        na.action = stats::na.pass
      )
      list(
        frame = frame,
        design = stats::model.matrix(attr(frame, "terms"), frame)
      )
    },
    error = function(condition) {
      abort(
        c(
          "{.arg msm_formula} must be a working model of the observed exposure.",
          x = "{.code {formula_shown}} could not be evaluated on it."
        ),
        error_class = "positively_formula_error",
        call = call,
        parent = condition
      )
    }
  ))
  msm_terms <- attr(observed$value$frame, "terms")
  levels_seen <- stats::.getXlevels(msm_terms, observed$value$frame)
  contrasts <- attr(observed$value$design, "contrasts")
  # The working model is evaluated at exposure values the data never held, at
  # the nodes of the projection rule and at every drawn exposure. A term whose
  # levels follow the values it is given, such as relevel() or C() of a factor
  # built from the exposure, can fail on a set of values that reaches only one
  # of its levels, and that failure is reported as a fault of the formula.
  design <- function(values) {
    tryCatch(
      {
        frame <- stats::model.frame(
          msm_terms,
          data = stats::setNames(list(values), exposure_name),
          na.action = stats::na.pass
        )
        # A level the observed exposure never took is coded as missing, which
        # leaves the value undefined rather than inventing a column for it.
        for (name in names(levels_seen)) {
          frame[[name]] <- factor(
            as.character(frame[[name]]),
            levels = levels_seen[[name]]
          )
        }
        stats::model.matrix(msm_terms, frame, contrasts.arg = contrasts)
      },
      error = function(condition) {
        eta_abort_away(
          "msm_formula",
          formula_shown,
          exposure_name,
          condition,
          call
        )
      }
    )
  }
  observed_design <- observed$value$design

  # A term undefined at an observed exposure warns as the frame is built, and
  # the error reports the same values with their count, so those warnings are
  # dropped there and passed on otherwise.
  undefined <- sum(!eta_finite_rows(observed_design))
  if (undefined > 0) {
    abort(
      c(
        "{.arg msm_formula} must be defined at every observed exposure.",
        x = paste(
          "{.code {formula_shown}} has no finite value at {undefined}",
          "observed exposure value{?s}."
        )
      ),
      error_class = "positively_domain_error",
      call = call
    )
  }
  eta_resignal_warnings(observed$warnings)
  n_columns <- ncol(observed_design)
  rank <- qr(observed_design)$rank
  if (rank < n_columns) {
    abort(
      c(
        paste(
          "{.arg msm_formula} must have linearly independent terms over the",
          "observed exposure."
        ),
        x = paste(
          "{.code {formula_shown}} has {n_columns} column{?s} but rank",
          "{rank} there."
        )
      ),
      error_class = "positively_formula_error",
      call = call
    )
  }
  columns <- colnames(observed_design)
  # A working model written without an intercept contributes every column to the
  # estimand, so the columns are chosen by name rather than by dropping the first.
  estimand <- which(columns != "(Intercept)")

  list(
    type = "continuous",
    a = a,
    k = NA_integer_,
    labels = NULL,
    reference = NA_integer_,
    terms = columns[estimand],
    design = design,
    estimand = estimand
  )
}

#' Report a model formula that fails away from the observed data
#'
#' The working model and the outcome model are evaluated at exposure values the
#' data never held. A term whose levels follow the values it is given, such as
#' `relevel()` or `C()` of a factor built from the exposure, is defined on the
#' observed exposure, which reaches every level, and fails on a set of values
#' that reaches only one.
#'
#' @param arg The name of the formula argument.
#' @param formula_shown The formula, deparsed.
#' @param exposure_name The exposure column name, used in the example.
#' @param condition The error the evaluation raised.
#' @param call The calling environment, used to build the error's call.
#'
#' @return Does not return.
#' @keywords internal
#' @noRd
eta_abort_away <- function(arg, formula_shown, exposure_name, condition, call) {
  example <- paste0(
    "factor(",
    exposure_name,
    " > 0, levels = c(FALSE, TRUE))"
  )
  abort(
    c(
      "{.arg {arg}} must be a model that can be evaluated at any exposure value.",
      x = paste(
        "{.code {formula_shown}} could not be evaluated at exposure values",
        "away from the observed data."
      ),
      i = paste(
        "A term whose levels follow the values it is given fails where those",
        "values reach only one of them; give it fixed levels, as in",
        "{.code {example}}."
      )
    ),
    error_class = "positively_formula_error",
    call = call,
    parent = condition
  )
}

#' Evaluate an expression, holding back the warnings it raises
#'
#' @param expr The expression.
#'
#' @return A list of the expression's `value` and the `warnings` it raised, as
#'   condition objects in the order they were raised.
#' @keywords internal
#' @noRd
eta_capture_warnings <- function(expr) {
  held <- new.env(parent = emptyenv())
  held$warnings <- list()
  value <- withCallingHandlers(
    expr,
    warning = function(condition) {
      held$warnings <- c(held$warnings, list(condition))
      invokeRestart("muffleWarning")
    }
  )
  list(value = value, warnings = held$warnings)
}

#' Raise warnings that were held back
#'
#' @param warnings A list of warning conditions from `eta_capture_warnings()`.
#'
#' @return `NULL`, invisibly.
#' @keywords internal
#' @noRd
eta_resignal_warnings <- function(warnings) {
  for (condition in warnings) {
    warning(condition)
  }
  invisible(NULL)
}

#' Which rows of a matrix hold only finite values
#'
#' @param x A numeric matrix.
#'
#' @return A logical vector, one entry per row.
#' @keywords internal
#' @noRd
eta_finite_rows <- function(x) {
  rowSums(!is.finite(x)) == 0
}

#' Build the quadrature rule a continuous projection is integrated over
#'
#' The projection of the counterfactual mean curve \eqn{\mu(a)} onto the
#' working-model basis \eqn{h(a)} needs the integrals of \eqn{h_j h_k f} and
#' \eqn{h_j \mu f} against the normal density \eqn{f} of `marginal`. The rule
#' integrates them over \eqn{\mu \pm 6\sigma} of that law, which leaves out a
#' mass of about `2e-9`. A bootstrap draw falls that far from the mean so
#' rarely that the omitted range does not matter in practice. Within that range
#' the rule is adaptive Gauss-Kronrod quadrature. Each panel carries the 15-point
#' Kronrod rule and its embedded 7-point Gauss rule, whose difference estimates
#' the panel's error, and the panel with the largest error relative to the
#' tolerance is bisected until the summed error of every integral is below
#' `rel_tol` times the integral of its absolute value, or `max_panels` is
#' reached. A rule that stops at `max_panels` with the tolerance unmet says so
#' in a `positively_quadrature_warning`, with the relative error it estimates
#' it was left with.
#'
#' A jump in the curve or the basis, as from an indicator or [cut()], is found
#' and made a panel edge before any panel is bisected, so that every panel holds
#' a smooth piece and a few panels meet the tolerance rather than many shrinking
#' around the jump. `eta_locate_jumps()` does the finding. A jump it misses,
#' because a larger smooth change dominates the panel, is still refined around,
#' and so is one that lies between an end of a panel and the panel's outermost
#' node, where neither rule has a node to see it: the integrand at each end is
#' compared with the polynomial through the nodes extended to that end, and
#' their difference over the gap between the end and the node is added to the
#' panel's error. The error estimate remains an estimate rather than a bound: a
#' small jump beside a strong smooth change can escape the search and be
#' under-read by the estimate, so the rule can stop with an error well above its
#' tolerance. The tests compare the rule against closed forms for jumps placed
#' beside panel edges and for working models of many cells.
#'
#' An exposure value where a term of the basis or the curve is undefined, such
#' as a value below zero for `log()`, contributes nothing: those values are
#' dropped from the rule and the integrals are taken over the rest. That is the
#' law an estimator fitted to drawn exposures targets, since a draw with an
#' undefined term cannot enter the fit, and it lets the range reach past the
#' domain of a term that the bootstrap exposure never leaves in practice. The
#' edge of the region where every term is defined is found as a jump is. The
#' undefined values are found by evaluating the terms at the probe points the
#' rule tries, so the warnings that evaluation raises, such as `NaNs produced`
#' or a spline basis noting values beyond its boundary knots, are about points
#' the rule chose rather than the data and are not passed on. Evaluating a
#' bootstrap refit at the nodes the rule keeps can raise the same warnings,
#' since the nodes reach past the drawn exposures, and those are summarized
#' with the other warnings the draws raise.
#'
#' @param curve A function of exposure values returning the counterfactual mean
#'   curve at each.
#' @param marginal A list of the `mean` and `sd` of the normal law.
#' @param spec The continuous exposure specification from `eta_spec()`.
#' @param rel_tol The relative tolerance on each integral.
#' @param max_panels The most panels the rule may use.
#' @param call The calling environment, used to build the warning's call.
#'
#' @return A list of the `nodes` where every term is defined, in increasing
#'   order, their Kronrod `weights` against Lebesgue measure, the working-model
#'   `design` at the nodes, and the `curve` values there; whether the rule
#'   `met` its tolerance; and `curve_undefined`, whether the curve is undefined
#'   at every node where the working model is defined.
#' @keywords internal
#' @noRd
eta_projection_rule <- function(
  curve,
  marginal,
  spec,
  rel_tol,
  max_panels,
  call = rlang::caller_env()
) {
  kronrod <- eta_kronrod_constants()
  n_nodes <- length(kronrod$nodes)
  # A panel is evaluated at its two ends as well as at its nodes, so its points
  # run from the lower end through the nodes to the upper end.
  n_points <- n_nodes + 2L
  node_rows <- seq_len(n_nodes) + 1L
  # The share of a panel's half-width that lies between an end and the node
  # nearest it.
  gap <- 1 - max(kronrod$nodes)

  # The terms are evaluated at the probe points and every value is kept, so an
  # undefined term reads as a missing or non-finite value rather than a dropped
  # row. The curve is the last column.
  evaluate <- function(values) {
    suppressWarnings(cbind(spec$design(values), curve(values)))
  }
  integrand <- function(terms, values) {
    basis <- terms[, -ncol(terms), drop = FALSE]
    pairs <- which(upper.tri(diag(ncol(basis)), diag = TRUE), arr.ind = TRUE)
    density <- stats::dnorm(values, marginal$mean, marginal$sd)
    products <- cbind(
      basis[, pairs[, 1L], drop = FALSE] * basis[, pairs[, 2L], drop = FALSE],
      basis * terms[, ncol(terms)]
    ) *
      density
    products[!eta_finite_rows(products), ] <- 0
    products
  }
  # The weighted sum over the nodes of each panel and column of an array laid
  # out as points by panels by columns.
  node_sum <- function(weights, x) {
    sums <- crossprod(weights, matrix(x[node_rows, , , drop = FALSE], n_nodes))
    matrix(sums, nrow = dim(x)[[2L]], ncol = dim(x)[[3L]])
  }

  # The Kronrod estimate of each integral over each panel, the error the
  # embedded Gauss rule and the panel's ends leave in it, the integral of the
  # absolute value that scales the tolerance, and the terms at every point,
  # which the search for a jump reads. A panel's ends are probed at
  # `probe_lower` and `probe_upper`, which are its ends unless a jump was found
  # there, in which case they sit just on the panel's own side of the jump.
  integrate_panels <- function(panels) {
    half <- (panels$upper - panels$lower) / 2
    center <- (panels$upper + panels$lower) / 2
    points <- rbind(
      panels$probe_lower,
      outer(kronrod$nodes, half) + rep(center, each = n_nodes),
      panels$probe_upper
    )
    values <- as.vector(points)
    terms <- evaluate(values)
    products <- integrand(terms, values)
    n_panels <- length(half)
    products <- array(products, c(n_points, n_panels, ncol(products)))
    kronrod_sum <- node_sum(kronrod$kronrod, products) * half
    gauss_sum <- node_sum(kronrod$gauss, products) * half
    # A jump between an end of the panel and its outermost node is invisible to
    # both rules. Where the integrand is smooth, its value at an end agrees
    # closely with the polynomial through the nodes extended to that end; across
    # such a jump the two differ by the jump, and the region the nodes miss is
    # the gap between the end and the node.
    at_lower <- matrix(products[1L, , ], nrow = n_panels)
    at_upper <- matrix(products[n_points, , ], nrow = n_panels)
    beside <- (abs(at_lower - node_sum(kronrod$to_lower, products)) +
      abs(at_upper - node_sum(kronrod$to_upper, products))) *
      gap *
      half
    list(
      error = abs(kronrod_sum - gauss_sum) + beside,
      magnitude = node_sum(kronrod$kronrod, abs(products)) * half,
      points = points,
      terms = array(terms, c(n_points, n_panels, ncol(terms)))
    )
  }
  panel_fields <- c(
    "lower",
    "upper",
    "probe_lower",
    "probe_upper",
    "error",
    "magnitude"
  )
  take <- function(panels, keep) {
    lapply(panels[panel_fields], function(field) {
      if (is.matrix(field)) field[keep, , drop = FALSE] else field[keep]
    })
  }
  join <- function(first, second) {
    if (is.null(first)) {
      return(second)
    }
    fields <- lapply(panel_fields, function(name) {
      if (is.matrix(first[[name]])) {
        rbind(first[[name]], second[[name]])
      } else {
        c(first[[name]], second[[name]])
      }
    })
    stats::setNames(fields, panel_fields)
  }
  resolution <- 8 *
    .Machine$double.eps *
    (abs(marginal$mean) + 6 * marginal$sd)

  # Evaluate a set of panels, split each that holds a jump at the jump, and
  # evaluate the pieces in turn, until no piece holds one that can be found or
  # the panels run out.
  settle <- function(panels) {
    settled <- NULL
    repeat {
      evaluated <- integrate_panels(panels)
      panels[c("error", "magnitude")] <- evaluated[c("error", "magnitude")]
      jumps <- eta_locate_jumps(
        evaluated$points,
        evaluated$terms,
        evaluate,
        resolution
      )
      found <- !is.na(jumps$at)
      room <- max_panels - length(settled$lower) - length(panels$lower)
      found[cumsum(found) > room] <- FALSE
      settled <- join(settled, take(panels, !found))
      if (!any(found)) {
        return(settled)
      }
      panels <- list(
        lower = c(panels$lower[found], jumps$at[found]),
        upper = c(jumps$at[found], panels$upper[found]),
        probe_lower = c(panels$probe_lower[found], jumps$right[found]),
        probe_upper = c(jumps$left[found], panels$probe_upper[found])
      )
    }
  }

  edges <- marginal$mean + marginal$sd * seq(-6, 6, length.out = 5L)
  panels <- settle(list(
    lower = edges[-5L],
    upper = edges[-1L],
    probe_lower = edges[-5L],
    probe_upper = edges[-1L]
  ))
  repeat {
    tolerance <- rel_tol *
      pmax(colSums(panels$magnitude), .Machine$double.xmin)
    scaled <- sweep(panels$error, 2L, tolerance, "/")
    met <- all(colSums(scaled) <= 1)
    if (met || length(panels$lower) >= max_panels) {
      break
    }
    worst <- which.max(apply(scaled, 1L, max))
    middle <- (panels$lower[[worst]] + panels$upper[[worst]]) / 2
    halves <- list(
      lower = c(panels$lower[[worst]], middle),
      upper = c(middle, panels$upper[[worst]]),
      probe_lower = c(panels$probe_lower[[worst]], middle),
      probe_upper = c(middle, panels$probe_upper[[worst]])
    )
    halves[c("error", "magnitude")] <- integrate_panels(halves)[c(
      "error",
      "magnitude"
    )]
    panels <- join(take(panels, -worst), halves)
  }
  if (!met) {
    achieved <- signif(
      max(colSums(panels$error) / pmax(colSums(panels$magnitude), 1e-300)),
      2
    )
    warn(
      c(
        paste(
          "The quadrature rule for the continuous truth reached its limit of",
          "{max_panels} panels before meeting its tolerance."
        ),
        i = paste(
          "Its integrals carry an estimated relative error of up to",
          "{achieved}, against a tolerance of {rel_tol}."
        ),
        i = paste(
          "A working model or outcome model with many jumps in the exposure,",
          "such as {.fn cut} into many cells, needs more panels than the rule",
          "allows."
        )
      ),
      warning_class = "positively_quadrature_warning",
      call = call
    )
  }

  ordered <- order(panels$lower)
  lower <- panels$lower[ordered]
  upper <- panels$upper[ordered]
  half <- (upper - lower) / 2
  nodes <- as.vector(
    outer(kronrod$nodes, half) + rep((upper + lower) / 2, each = n_nodes)
  )
  weights <- as.vector(outer(kronrod$kronrod, half))
  terms <- evaluate(nodes)
  defined <- eta_finite_rows(terms)
  list(
    nodes = nodes[defined],
    weights = weights[defined],
    design = terms[defined, -ncol(terms), drop = FALSE],
    curve = terms[defined, ncol(terms)],
    met = met,
    curve_undefined = !any(is.finite(terms[, ncol(terms)])) &&
      any(eta_finite_rows(terms[, -ncol(terms), drop = FALSE]))
  )
}

#' Find a jump in the terms of each panel
#'
#' The terms at a panel's points are compared one point with the next, each
#' column on the scale of its range over the panel, and the pair with the
#' largest step brackets the search. The bracket is cut into sixteen and the
#' piece with the largest step kept, which shrinks the step of a smooth term
#' sixteenfold each time but leaves a jump's step at the jump. A bracket whose
#' step has shrunk to a sixteenth of where it began after two cuts is smooth;
#' one that keeps its step down to the resolution of the exposure values holds
#' a jump. A point where some term is undefined beside one where every term is
#' defined is a jump of its own, so the edge of a term's domain is found the
#' same way.
#'
#' A term that varies by less than a millionth of its range over the panel, or
#' by rounding error alone, is read as smooth, so the search never chases
#' noise, and a step that persists at an end of the panel is a singularity
#' there rather than a jump to split at.
#'
#' @param points A matrix of the points each panel was evaluated at, one column
#'   per panel, in increasing order down each column.
#' @param terms An array of the terms at those points, laid out as points by
#'   panels by columns.
#' @param evaluate A function of exposure values returning the terms there, one
#'   row per value.
#' @param resolution The bracket width at which the search stops.
#' @param threshold The smallest step, on the scale of a term's range, that can
#'   be a jump.
#'
#' @return A list of three vectors, one entry per panel: `at`, the point to
#'   split the panel at, missing where no jump was found; and `left` and
#'   `right`, the ends of the final bracket, on either side of the jump.
#' @keywords internal
#' @noRd
eta_locate_jumps <- function(
  points,
  terms,
  evaluate,
  resolution,
  threshold = 1e-6
) {
  n_panels <- ncol(points)
  n_columns <- dim(terms)[[3L]]
  definedness <- function(x) {
    matrix(
      eta_finite_rows(matrix(x, ncol = dim(x)[[3L]])),
      nrow = dim(x)[[1L]]
    )
  }
  defined <- definedness(terms)

  # Each column's range over the defined points of each panel. A floor of a
  # millionth of the column's size keeps rounding noise in a constant column
  # from reading as a step, and a column that does not vary cannot jump.
  masked <- terms
  masked[!rep(defined, n_columns)] <- NA
  top <- suppressWarnings(apply(masked, c(2L, 3L), max, na.rm = TRUE))
  bottom <- suppressWarnings(apply(masked, c(2L, 3L), min, na.rm = TRUE))
  scale <- pmax(top - bottom, 1e-6 * pmax(abs(top), abs(bottom)))
  scale[!is.finite(scale) | scale == 0] <- Inf

  # The largest scaled step of any column between consecutive points.
  steps <- function(x, ok, scale) {
    m <- dim(x)[[1L]]
    step <- abs(x[-1L, , , drop = FALSE] - x[-m, , , drop = FALSE]) /
      rep(scale, each = m - 1L)
    step[is.na(step)] <- 0
    largest <- matrix(apply(step, c(1L, 2L), max), nrow = m - 1L)
    both <- ok[-1L, , drop = FALSE] & ok[-m, , drop = FALSE]
    largest[!both] <- 0
    largest[xor(ok[-1L, , drop = FALSE], ok[-m, , drop = FALSE])] <- Inf
    largest
  }
  # The values and terms at the ends of the chosen piece of each bracket.
  ends <- function(x, piece) {
    panel <- seq_along(piece)
    columns <- rep(seq_len(dim(x)[[3L]]), each = length(piece))
    list(
      lower = matrix(
        x[cbind(rep(piece, dim(x)[[3L]]), rep(panel, dim(x)[[3L]]), columns)],
        nrow = length(piece)
      ),
      upper = matrix(
        x[cbind(
          rep(piece + 1L, dim(x)[[3L]]),
          rep(panel, dim(x)[[3L]]),
          columns
        )],
        nrow = length(piece)
      )
    )
  }

  first <- steps(terms, defined, scale)
  piece <- max.col(t(first), ties.method = "first")
  start <- first[cbind(piece, seq_len(n_panels))]
  left <- points[cbind(piece, seq_len(n_panels))]
  right <- points[cbind(piece + 1L, seq_len(n_panels))]
  bracket <- ends(terms, piece)
  left_terms <- bracket$lower
  right_terms <- bracket$upper
  at <- rep(NA_real_, n_panels)

  fractions <- seq_len(15L) / 16
  active <- which(start > threshold)
  cuts <- 0L
  while (length(active) > 0L) {
    cuts <- cuts + 1L
    n_active <- length(active)
    inner <- outer(fractions, right[active] - left[active]) +
      rep(left[active], each = 15L)
    inner_terms <- evaluate(as.vector(inner))
    x <- array(NA_real_, c(17L, n_active, n_columns))
    x[1L, , ] <- left_terms[active, ]
    x[2:16, , ] <- array(inner_terms, c(15L, n_active, n_columns))
    x[17L, , ] <- right_terms[active, ]
    at_points <- rbind(left[active], inner, right[active])
    step <- steps(x, definedness(x), scale[active, , drop = FALSE])
    piece <- max.col(t(step), ties.method = "first")
    now <- step[cbind(piece, seq_len(n_active))]
    bracket <- ends(x, piece)
    left[active] <- at_points[cbind(piece, seq_len(n_active))]
    right[active] <- at_points[cbind(piece + 1L, seq_len(n_active))]
    left_terms[active, ] <- bracket$lower
    right_terms[active, ] <- bracket$upper

    smooth <- now <= threshold | (cuts >= 2L & now < start[active] / 16)
    narrow <- !smooth & right[active] - left[active] <= resolution
    at[active[narrow]] <- (left[active[narrow]] + right[active[narrow]]) / 2
    # A bracket that has been cut down to the precision of a double and still
    # steps is a jump, whatever its width in absolute terms.
    stuck <- !smooth & !narrow & cuts >= 64L
    at[active[stuck]] <- (left[active[stuck]] + right[active[stuck]]) / 2
    active <- active[!(smooth | narrow | stuck)]
  }
  # A step that persists down to the resolution right at an end of the panel is
  # a singularity there, such as log() at the edge of its domain, which looks
  # the same at every scale. Splitting at it would leave a sliver of a panel,
  # and a jump that close to an end moves no integral, so the end stays as it is.
  sliver <- pmin(at - points[1L, ], points[nrow(points), ] - at) <=
    2 * resolution
  at[!is.na(sliver) & sliver] <- NA_real_
  list(at = at, left = left, right = right)
}

#' The 15-point Gauss-Kronrod rule on the interval from -1 to 1
#'
#' The Kronrod nodes and weights, with the weights of the 7-point Gauss rule
#' whose nodes are every second Kronrod node and zero elsewhere, as tabulated in
#' QUADPACK (Piessens and others, 1983). `to_lower` and `to_upper` are the
#' Lagrange basis polynomials of the nodes evaluated at -1 and 1, which extend
#' the interpolating polynomial through the nodes to the ends of the interval.
#'
#' @return A list of `nodes`, `kronrod` weights, `gauss` weights, and the
#'   `to_lower` and `to_upper` interpolation weights.
#' @keywords internal
#' @noRd
eta_kronrod_constants <- function() {
  nodes <- c(
    0.991455371120812639,
    0.949107912342758525,
    0.864864423359769073,
    0.741531185599394440,
    0.586087235467691130,
    0.405845151377397167,
    0.207784955007898468
  )
  kronrod <- c(
    0.022935322010529225,
    0.063092092629978553,
    0.104790010322250184,
    0.140653259715525919,
    0.169004726639267903,
    0.190350578064785410,
    0.204432940075298892
  )
  gauss <- c(
    0,
    0.129484966168869693,
    0,
    0.279705391489276668,
    0,
    0.381830050505118945,
    0
  )
  nodes <- c(-nodes, 0, rev(nodes))
  lagrange_at <- function(value) {
    vapply(
      seq_along(nodes),
      function(k) prod((value - nodes[-k]) / (nodes[[k]] - nodes[-k])),
      numeric(1)
    )
  }
  list(
    nodes = nodes,
    kronrod = c(kronrod, 0.209482141084727828, rev(kronrod)),
    gauss = c(gauss, 0.417959183673469388, rev(gauss)),
    to_lower = lagrange_at(-1),
    to_upper = lagrange_at(1)
  )
}

#' The normal marginal a set of exposure values is summarized by
#'
#' The mean and the maximum-likelihood standard deviation, which is the normal
#' law the numerator of the stabilized weight fits to the exposure. Both
#' continuous estimators read it off the drawn exposure, so g-computation and
#' inverse probability weighting aim at the same projection in every draw.
#'
#' @param a The exposure vector.
#'
#' @return A list of `mean` and `sd`.
#' @keywords internal
#' @noRd
eta_exposure_marginal <- function(a) {
  center <- mean(a)
  list(mean = center, sd = sqrt(mean((a - center)^2)))
}

#' The normal distribution matching the moments of the bootstrap exposure
#'
#' The bootstrap draws the exposure as `m_n(W*) + sigma_n Z` over resampled
#' covariate rows, a mixture of normals rather than a normal, so the drawn
#' exposure has mean `mean(m_n(W))` and variance `var(m_n(W)) + sigma_n^2`,
#' both taken over the observed rows with divisor `n`. The normal with those
#' moments is the density the projection weights by. Those moments are the
#' limits of the moments `eta_exposure_marginal()` reads off each draw, which
#' makes the normal law with them the marginal the stabilized
#' weight reweights the bootstrap world to, and so the one the truth is
#' projected under. A linear treatment model with an intercept fitted by least
#' squares makes them the mean and maximum-likelihood variance of the observed
#' exposure, since the fitted values and the residuals are orthogonal.
#'
#' @param fitted The fitted conditional mean of the exposure.
#' @param sigma The pooled residual standard deviation of the treatment model.
#'
#' @return A list of `mean` and `sd`.
#' @keywords internal
#' @noRd
eta_mechanism_marginal <- function(fitted, sigma) {
  center <- mean(fitted)
  list(mean = center, sd = sqrt(mean((fitted - center)^2) + sigma^2))
}

#' Resolve which level contrasts are taken against
#'
#' @param reference_level The requested level, or `NULL` for the first.
#' @param labels The exposure level labels, in order.
#' @param call The calling environment, used to build the error's call.
#'
#' @return The index of the reference level.
#' @keywords internal
#' @noRd
resolve_reference_level <- function(
  reference_level,
  labels,
  call = rlang::caller_env()
) {
  if (is.null(reference_level)) {
    return(1L)
  }
  if (length(reference_level) != 1) {
    abort(
      "{.arg reference_level} must be a single value.",
      error_class = "positively_args_error",
      call = call
    )
  }
  index <- match(as.character(reference_level), labels)
  if (is.na(index)) {
    abort(
      c(
        "{.arg reference_level} must be one of the exposure's levels.",
        x = "{.val {as.character(reference_level)}} is not among {.val {labels}}."
      ),
      error_class = "positively_args_error",
      call = call
    )
  }
  index
}

#' Code an exposure as level indicators
#'
#' The `n` by `K` matrix of indicators for the levels of `spec$grid`, in that
#' order. The treatment mechanism takes the whole matrix as its multinomial
#' response, and `eta_exposure_design()` takes every column but the first as the
#' saturated coding of the exposure in the outcome regression.
#'
#' Which column the design drops is a choice of parameterization and not of
#' estimand: any full-rank coding of a saturated factor gives the same fit and
#' the same counterfactual predictions, so `reference_level` bears on the
#' contrasts alone.
#'
#' @param a The exposure codes.
#' @param spec The exposure specification from `eta_spec()`.
#'
#' @return An `n` by `K` numeric matrix of zeros and ones.
#' @keywords internal
#' @noRd
eta_exposure_indicator <- function(a, spec) {
  indicators <- vapply(
    spec$grid,
    function(value) as.double(a == value),
    numeric(length(a))
  )
  matrix(indicators, nrow = length(a), ncol = spec$k)
}

#' Code an exposure for the outcome regression's design matrix
#'
#' Drops the first level's indicator, leaving the `K - 1` columns a saturated
#' factor contributes to a design that already carries an intercept. A two-level
#' exposure is coded 0 and 1, so its one remaining indicator is the exposure
#' itself and the design is the one the binary path has always built. A
#' continuous exposure enters the outcome regression as itself, one column.
#'
#' @inheritParams eta_exposure_indicator
#'
#' @return An `n` by `K - 1` numeric matrix, or an `n` by one matrix for a
#'   continuous exposure.
#' @keywords internal
#' @noRd
eta_exposure_design <- function(a, spec) {
  if (spec$type == "continuous") {
    return(matrix(a, ncol = 1L))
  }
  eta_exposure_indicator(a, spec)[, -1L, drop = FALSE]
}

#' The stabilized density ratio a continuous exposure weights by
#'
#' `f(A) / f(A | W)` under normal treatment mechanisms, mirroring
#' `propensity:::ate_continuous()` in propensity 0.2.0 and later:
#' both densities carry the maximum-likelihood variance rather than the `n - 1`
#' estimate, the numerator's marginal fit as much as the denominator's
#' conditional one. propensity 0.1.0 standardizes both densities to Z-scores
#' instead, which scales every weight by the same constant and leaves every
#' estimate built from them unchanged.
#'
#' @param a The exposure vector.
#' @param fitted The fitted conditional mean of the exposure.
#' @param sigma The pooled residual standard deviation of the treatment model.
#'
#' @return A numeric vector of stabilized weights.
#' @keywords internal
#' @noRd
eta_stabilized_weights <- function(a, fitted, sigma) {
  marginal <- eta_exposure_marginal(a)
  stats::dnorm(a, marginal$mean, marginal$sd) / stats::dnorm(a, fitted, sigma)
}

#' Resolve the weight caps a continuous truncation sweep applies
#'
#' An upper-tail probability `g` caps the stabilized weight at its `1 - g`
#' quantile. The cap is read once from the observed fit and then held fixed
#' across bootstrap draws, which is what leaves one number per level to report
#' and what keeps a sweep isolating the bound rather than mixing per-draw
#' quantile noise into it.
#' The binary path's probability bounds are fixed across draws for the same
#' reason.
#'
#' A level of zero is no truncation, so its cap is infinite rather than the
#' observed maximum: the observed maximum is a no-op on the observed weights but
#' would still clip a bootstrap refit, whose heaviest weights run an order of
#' magnitude above it.
#'
#' @param weights The stabilized weights under the observed fit.
#' @param quantile_levels The upper-tail probabilities swept over, each the
#'   share of the observed weights above its cap.
#'
#' @return A numeric vector of caps, one per level.
#' @keywords internal
#' @noRd
eta_resolve_weight_caps <- function(weights, quantile_levels) {
  vapply(
    quantile_levels,
    function(level) {
      if (level == 0) {
        Inf
      } else {
        unname(stats::quantile(weights, 1 - level, type = 7))
      }
    },
    numeric(1)
  )
}

#' Bound a probability matrix away from zero
#'
#' With more than two levels this mirrors the matrix method of
#' [propensity::ps_trunc()] under `method = "ps"`: every entry below `lower` is
#' raised to `lower`, each row is renormalized to sum to one, and no upper bound
#' is applied or recorded. The renormalization leaves the pinned entries at or
#' above `lower / (1 + (K - 1) * lower)` rather than at `lower`, a floor that
#' still bounds every weight denominator away from zero, which is the failure
#' mode truncation exists for.
#'
#' Two levels differ because the simplex is one-dimensional there and the binary
#' convention bounds both sides. Pinning the second column into `[lower, upper]`
#' and taking the first as its complement leaves the row summing to one, so there
#' is nothing to renormalize, and renormalizing would distort an asymmetric bound.
#'
#' @param gmat An `n` by `K` matrix of fitted probabilities.
#' @param lower The lower bound, applied at every number of levels.
#' @param upper The upper bound. Used only when `K` is two, and ignored
#'   otherwise, since a run over more levels carries no upper bound.
#'
#' @return The bounded matrix, whose rows sum to one.
#' @keywords internal
#' @noRd
truncate_probabilities <- function(gmat, lower, upper) {
  if (ncol(gmat) == 2) {
    bounded <- pmin(pmax(gmat[, 2], lower), upper)
    return(cbind(1 - bounded, bounded))
  }
  bounded <- pmax(gmat, lower)
  bounded / rowSums(bounded)
}

# ---- Bootstrap engine -----------------------------------------------------

#' Run the ETA.Bias parametric bootstrap
#'
#' Fits the nuisance models once on the observed data to define the target
#' `truth` and the data-generating mechanism, then draws `n_boot` bootstrap
#' datasets and refits both models on each. Every truncation level reuses the
#' one shared set of draws and refits, so a sweep isolates the truncation bound.
#'
#' @param a The coded exposure vector, taking values from `spec$grid`.
#' @param y The outcome vector.
#' @param covariates A data frame of covariates.
#' @param exposure_name,outcome_name The exposure and outcome column names.
#' @param estimator One of `"ipw"`, `"gcomp"`, or `"aipw"`, or the label of an
#'   estimator supplied as a function.
#' @param estimator_fn The estimator the caller supplied, or `NULL` for a
#'   built-in one. A supplied estimator reads the bootstrap dataset itself, so
#'   the draw is assembled into a data frame for it and neither nuisance model is
#'   refit.
#' @param outcome_type `"continuous"` or `"binary"`.
#' @param error_dist `"normal"` or `"empirical"`; used for continuous outcomes.
#' @param levels A list of `lower` and `upper` truncation vectors.
#' @param n_boot The number of bootstrap datasets.
#' @param formulas The resolved model formulas and default flag.
#' @param spec The exposure specification from `eta_spec()`.
#'
#' @return A list describing one cell per truncation level and estimand term.
#'   `truth` is a numeric vector named by term, one entry per term. `term` and
#'   `level` label the cells, with the level varying fastest and the term
#'   slowest. `boot_estimates` holds one estimate vector per cell, with the
#'   non-finite draws removed, and `boot_mean`, `boot_sd`, and `n_valid` hold
#'   that vector's mean, standard deviation, and length, one entry per cell.
#'   `levels` is the truncation specification the run applied, which for a
#'   continuous exposure carries the weight caps read off the observed fit.
#' @keywords internal
#' @noRd
eta_bias_bootstrap <- function(
  a,
  y,
  covariates,
  exposure_name,
  outcome_name,
  estimator,
  estimator_fn,
  outcome_type,
  error_dist,
  levels,
  n_boot,
  formulas,
  spec,
  call = rlang::caller_env()
) {
  q_family <- if (outcome_type == "binary") {
    stats::binomial()
  } else {
    stats::gaussian()
  }
  fitters <- eta_fitters(
    covariates = covariates,
    exposure_name = exposure_name,
    outcome_name = outcome_name,
    q_family = q_family,
    formulas = formulas,
    spec = spec,
    call = call
  )
  continuous <- spec$type == "continuous"
  observed <- eta_observed_fit(fitters, a, y, formulas, call = call)
  n <- length(a)
  # An outcome model with no residual degrees of freedom reproduces every
  # observed outcome, which leaves the bootstrap no outcome variation to draw
  # from: the residual standard deviation a normal draw needs is undefined, the
  # residuals an empirical draw resamples are all zero, and a logistic fit
  # separates the outcomes at fitted probabilities of zero and one. The
  # residuals of an observed fit are finite, so the residual standard
  # deviation is not finite exactly when no degrees of freedom are left.
  if (!is.finite(observed$sigma)) {
    formula_shown <- formulas$outcome_shown
    abort(
      c(
        "The outcome model must leave residual degrees of freedom.",
        x = paste(
          "{.code {formula_shown}} has as many free coefficients as the {n}",
          "observed rows, so it reproduces every observed outcome and leaves",
          "no outcome variation for the bootstrap outcomes to be drawn with."
        ),
        i = "Fit an outcome model with fewer coefficients than rows."
      ),
      error_class = "positively_formula_error",
      call = call
    )
  }
  # The truth is g-computation under the observed fit, which is exact because
  # that fit is the truth of the bootstrap data-generating mechanism. A
  # continuous truth is projected under the marginal law the bootstrap draws the
  # exposure from, which is the law the stabilized weight reweights to.
  if (continuous) {
    projection <- eta_continuous_truth(
      observed,
      spec,
      n,
      outcome_shown = formulas$outcome_shown,
      exposure_name = exposure_name,
      call = call
    )
    truth <- projection$truth
  } else {
    truth <-
      eta_estimate(
        estimator = "gcomp",
        a = a,
        y = y,
        gmat = observed$gmat,
        qmat = observed$qmat,
        spec = spec
      )
  }
  # The cap is read from the observed fit's weights once, so every draw is
  # truncated by the same rule and the sweep isolates the bound.
  if (continuous) {
    levels$upper <- eta_resolve_weight_caps(
      eta_stabilized_weights(a, observed$ps_fitted, observed$ps_sigma),
      levels$quantile
    )
    if (estimator == "ipw" && is.null(estimator_fn)) {
      eta_note_weight_variance(observed, levels$upper)
    }
  }

  n_levels <- length(levels$lower)
  n_terms <- length(spec$terms)
  # An estimator of the caller's own reads the bootstrap dataset rather than a
  # nuisance fit, so it is handed the draw itself and no truncation level is
  # swept beside it.
  custom <- !is.null(estimator_fn)
  if (custom) {
    assemble_draw <- eta_draw_frame(
      covariates,
      exposure_name,
      outcome_name,
      spec
    )
    estimate_draw <- eta_custom_estimate(estimator_fn, spec$terms, call = call)
  }
  # One row per bootstrap draw, then one slice per truncation level and term.
  estimates <- array(NA_real_, dim = c(n_boot, n_levels, n_terms))
  # All covariate-row resamples are drawn together, one column per draw.
  index_matrix <- matrix(
    sample.int(n, n * n_boot, replace = TRUE),
    nrow = n,
    ncol = n_boot
  )
  # The model terms are evaluated at every drawn exposure, and a term undefined
  # or extrapolated there warns on each draw. Those warnings are held back and
  # summarized once the draws are done.
  draw_warnings <- eta_draw_warnings(
    gcomp = continuous && is.null(estimator_fn) && estimator == "gcomp"
  )
  hold <- draw_warnings$hold

  for (b in seq_len(n_boot)) {
    idx <- index_matrix[, b]
    # A discrete counterfactual mean is a lookup on the grid the outcome model
    # was already evaluated over. A continuous draw lands between grid points, so
    # its mean is evaluated at the drawn value itself.
    if (continuous) {
      a_star <- stats::rnorm(n, observed$ps_fitted[idx], observed$ps_sigma)
      mu <- hold(observed$predict_at(idx, a_star))
      design_star <- hold(spec$design(a_star))
      draw_warnings$count_undefined(
        design = !eta_finite_rows(design_star),
        outcome = !is.finite(mu)
      )
    } else {
      a_star <- draw_bootstrap_exposure(
        observed$gmat[idx, , drop = FALSE],
        spec
      )
      mu <- observed$qmat[cbind(idx, match(a_star, spec$grid))]
    }
    # A draw that holds no exposure at some level has nothing to say about a
    # contrast against that level, whichever estimator reads it. Inverse
    # probability weighting divides by an empty sum there and drops the draw on
    # its own, but the outcome refit zeroes the aliased coefficient of the
    # missing level, which would hand g-computation and the augmented estimator
    # a contrast of exactly zero, and an estimator of the caller's own may read
    # such a draw any way at all. The contrasts the empty level enters are
    # dropped for every estimator alike.
    lost <- if (!continuous) eta_empty_contrasts(a_star, spec)
    y_star <- draw_bootstrap_outcome(
      mu = mu,
      outcome_type = outcome_type,
      error_dist = error_dist,
      residuals = observed$residuals,
      sigma = observed$sigma
    )
    if (custom) {
      draw_warnings$end_draw()
      estimates[b, 1L, ] <- estimate_draw(assemble_draw(idx, a_star, y_star))
      estimates[b, , lost] <- NA_real_
      next
    }
    refit <- hold(fitters$refit(idx, a_star, y_star))
    if (continuous && estimator == "gcomp") {
      # G-computation reads no weight, so every truncation level holds the same
      # estimate and it is formed once per draw.
      estimate <- hold(eta_gcomp_continuous(
        refit$curve,
        idx,
        eta_exposure_marginal(a_star),
        projection$rule,
        spec
      ))
      draw_warnings$end_draw()
      estimates[b, , ] <- rep(estimate, each = n_levels)
      next
    }
    draw_warnings$end_draw()
    if (continuous) {
      weights <- eta_stabilized_weights(
        a_star,
        refit$ps_fitted,
        refit$ps_sigma
      )
    }
    for (level in seq_len(n_levels)) {
      estimates[b, level, ] <- if (continuous) {
        eta_ipw_continuous(
          y = y_star,
          design = design_star,
          weights = pmin(weights, levels$upper[[level]]),
          spec = spec
        )
      } else {
        eta_estimate(
          estimator = estimator,
          a = a_star,
          y = y_star,
          gmat = truncate_probabilities(
            refit$gmat,
            levels$lower[[level]],
            levels$upper[[level]]
          ),
          qmat = refit$qmat,
          spec = spec
        )
      }
    }
    estimates[b, , lost] <- NA_real_
  }

  # A refit can leave an estimator with no finite estimate to report; such draws
  # carry no information and are dropped per truncation level before
  # summarizing.
  # Terms vary slowest so a sweep reads as one block of levels per term.
  cells <- expand.grid(level = seq_len(n_levels), term = seq_len(n_terms))
  boot_estimates <- lapply(seq_len(nrow(cells)), function(cell) {
    column <- estimates[, cells$level[[cell]], cells$term[[cell]]]
    column[is.finite(column)]
  })
  n_valid <- lengths(boot_estimates)
  draw_warnings$report(n, n_boot, call = call)
  # A mean of nothing is not a bias, so a run left with no estimate to compare
  # against the truth says so rather than reporting the summary of an empty
  # vector.
  if (all(n_valid == 0)) {
    abort(
      c(
        "Every bootstrap draw was dropped, leaving no estimate to compare against the truth.",
        i = "Each draw was dropped because it {.or {eta_drop_reasons(continuous, custom)}}.",
        i = eta_nonfinite_cause(continuous, custom, estimator)
      ),
      error_class = "positively_degenerate_boot_error",
      call = call
    )
  }
  # Draws are dropped per term and truncation level, so when there are several
  # of them the count reported is the largest, a bound on every one.
  n_dropped <- max(n_boot - n_valid)
  if (n_dropped > 0) {
    reasons <- eta_drop_reasons(continuous, custom)
    several_cells <- length(n_valid) > 1
    headline <- if (several_cells) {
      "Dropped up to {n_dropped} of {n_boot} bootstrap draws that {.or {reasons}}."
    } else {
      "Dropped {n_dropped} of {n_boot} bootstrap draws that {.or {reasons}}."
    }
    warn(
      c(
        headline,
        i = if (several_cells) {
          "The count is the largest for any one term and truncation level, since a draw can be dropped from one and kept for another."
        },
        i = eta_nonfinite_cause(continuous, custom, estimator)
      ),
      warning_class = "positively_degenerate_boot_warning",
      call = call
    )
  }
  list(
    truth = truth,
    term = spec$terms[cells$term],
    level = cells$level,
    levels = levels,
    boot_mean = vapply(boot_estimates, mean, numeric(1)),
    boot_sd = vapply(boot_estimates, stats::sd, numeric(1)),
    boot_estimates = boot_estimates,
    n_valid = n_valid
  )
}

#' List the reasons a bootstrap draw can be dropped for the run at hand
#'
#' Only the reasons that can apply are listed: a continuous exposure has no
#' level to leave empty, and only an estimator supplied as a function can raise
#' an error that drops a draw.
#'
#' @param continuous Whether the exposure is continuous.
#' @param custom Whether the estimator is a function the caller supplied.
#'
#' @return A character vector of reasons, each completing "a draw that ...".
#' @keywords internal
#' @noRd
eta_drop_reasons <- function(continuous, custom) {
  c(
    if (!continuous) "left an exposure level empty",
    "gave a non-finite estimate",
    if (custom) "made the estimator function raise an error"
  )
}

#' Explain what makes an estimate non-finite for the run at hand
#'
#' Each estimator reads different inputs, so only the cause that can apply is
#' named: the value an estimator function returns is its own, a weighting
#' estimator divides by a fitted probability or reads a stabilized weight, and
#' g-computation reads the outcome model alone.
#'
#' @param continuous Whether the exposure is continuous.
#' @param custom Whether the estimator is a function the caller supplied.
#' @param estimator One of `"ipw"`, `"gcomp"`, or `"aipw"`.
#'
#' @return A single string.
#' @keywords internal
#' @noRd
eta_nonfinite_cause <- function(continuous, custom, estimator) {
  if (custom) {
    return("A non-finite estimate here is one the estimator function returned.")
  }
  cause <- if (estimator == "gcomp" && continuous) {
    "the outcome model is undefined at some exposure value or its projection onto the working model is not unique"
  } else if (estimator == "gcomp") {
    "the refit outcome model predicts a non-finite value"
  } else if (continuous) {
    "a stabilized weight is degenerate or the weighted working-model fit is not unique"
  } else {
    "a fitted probability is exactly 0 or 1 or a weight is degenerate"
  }
  paste0("A non-finite estimate arises when ", cause, ".")
}

#' Identify the contrasts with an exposure level a draw does not hold
#'
#' @param a_star The drawn exposure codes.
#' @param spec The discrete exposure specification from `eta_spec()`.
#'
#' @return A logical vector, one entry per estimand term, `TRUE` where the
#'   draw holds no exposure at the term's level or at the reference level.
#' @keywords internal
#' @noRd
eta_empty_contrasts <- function(a_star, spec) {
  empty <- !spec$grid %in% a_star
  empty[-spec$reference] | empty[[spec$reference]]
}

#' Fit the observed models, requiring both models at every observed row
#'
#' A user outcome formula with a term undefined at some observed row, such as
#' `log(a)` where the exposure is not positive, leaves those rows without a
#' prediction or a residual, so the bootstrap outcome cannot be drawn there and
#' the residual spread it is drawn with is not finite. A treatment formula with
#' a covariate term undefined at some observed row leaves those rows without a
#' fitted mechanism to draw the exposure from. Both are errors. The warnings
#' raised while computing the term there say the same thing and are dropped
#' with it; otherwise they are passed on.
#'
#' @param fitters The fitters from `eta_fitters()`.
#' @param a The coded exposure.
#' @param y The outcome.
#' @param formulas The resolved formulas from `resolve_eta_formulas()`.
#' @param call The calling environment, used to build the error's call.
#'
#' @return The observed fit.
#' @keywords internal
#' @noRd
eta_observed_fit <- function(fitters, a, y, formulas, call) {
  observed <- eta_capture_warnings(fitters$observed(a, y))
  mechanism <- observed$value$gmat %||% observed$value$ps_fitted
  undefined <- sum(!eta_finite_rows(as.matrix(mechanism)))
  if (undefined > 0) {
    formula_shown <- formulas$exposure_shown
    abort(
      c(
        "{.arg exposure_formula} must be defined at every observed row.",
        x = paste(
          "{.code {formula_shown}} has no finite fitted value at {undefined}",
          "observed row{?s}."
        )
      ),
      error_class = "positively_domain_error",
      call = call
    )
  }
  undefined <- sum(!is.finite(observed$value$residuals))
  if (undefined > 0) {
    formula_shown <- formulas$outcome_shown
    abort(
      c(
        "{.arg outcome_formula} must be defined at every observed row.",
        x = paste(
          "{.code {formula_shown}} has no finite prediction at {undefined}",
          "observed row{?s}."
        )
      ),
      error_class = "positively_domain_error",
      call = call
    )
  }
  eta_resignal_warnings(observed$warnings)
  observed$value
}

#' Hold back the warnings the bootstrap draws raise and summarize them
#'
#' Each draw evaluates the model terms at its own drawn exposures, and the
#' continuous g-computation estimator evaluates its refit at the nodes of the
#' projection rule, which reach past the drawn exposures. A term that is
#' undefined or extrapolated there warns on every draw, which repeats one fact
#' many times, so the warnings are held back while the draws run and reported
#' once afterwards.
#'
#' Drawn exposure values where a term of the working model or of the outcome
#' model is undefined are counted, and the count is reported in a
#' `positively_domain_warning` that names the model the undefined terms belong
#' to. What those values do to an estimate depends on the estimator. A value
#' where the outcome model is undefined has no outcome and is left out of every
#' refit. A value where only the working model is undefined is left out of the
#' weighted fit, but g-computation fits no working model to the draws: it
#' refits the outcome model on every value and projects the refit over the
#' nodes of the rule, which hold only exposures where every term is defined.
#' Either way the estimators target the projection over those exposures. The
#' `NaNs produced` and `NAs produced` warnings base R raises in a draw that has
#' such values are that same fact and are dropped. Every other warning is
#' reported in one `positively_draw_warning` that lists each distinct message
#' with the number of draws that raised it.
#'
#' @param gcomp Whether the draws feed the built-in continuous g-computation
#'   estimator, which decides how the domain warning describes the values it
#'   counts.
#'
#' @return A list of closures: `hold(expr)` evaluates an expression and holds
#'   its warnings, `count_undefined(design, outcome)` records which drawn values
#'   in the current draw leave a working-model or an outcome-model term
#'   undefined, `end_draw()` closes the current draw, and
#'   `report(n, n_boot, call)` raises the summary warnings.
#' @keywords internal
#' @noRd
eta_draw_warnings <- function(gcomp = FALSE) {
  domain_messages <- c(
    gettext("NaNs produced", domain = "R"),
    gettext("NAs produced", domain = "R")
  )
  state <- new.env(parent = emptyenv())
  # Messages are kept beside their counts rather than as the names of a
  # vector, since a warning may carry an empty message and an empty name
  # cannot be indexed.
  state$messages <- character()
  state$counts <- integer()
  state$held <- character()
  state$undefined_in_draw <- 0
  state$undefined_total <- 0
  state$design_undefined <- FALSE
  state$outcome_undefined <- FALSE

  hold <- function(expr) {
    withCallingHandlers(
      expr,
      warning = function(condition) {
        state$held <- c(state$held, conditionMessage(condition))
        invokeRestart("muffleWarning")
      }
    )
  }
  count_undefined <- function(design, outcome) {
    k <- sum(design | outcome)
    state$undefined_in_draw <- k
    state$undefined_total <- state$undefined_total + k
    state$design_undefined <- state$design_undefined || any(design)
    state$outcome_undefined <- state$outcome_undefined || any(outcome)
  }
  end_draw <- function() {
    messages <- unique(state$held)
    if (state$undefined_in_draw > 0) {
      messages <- setdiff(messages, domain_messages)
    }
    for (message in messages) {
      seen <- match(message, state$messages)
      if (is.na(seen)) {
        state$messages <- c(state$messages, message)
        state$counts <- c(state$counts, 1L)
      } else {
        state$counts[[seen]] <- state$counts[[seen]] + 1L
      }
    }
    state$held <- character()
    state$undefined_in_draw <- 0
  }
  report <- function(n, n_boot, call) {
    if (state$undefined_total > 0) {
      # Counts this large print in scientific notation by default, which reads
      # as an approximation of a count that is exact.
      undefined_total <- format(state$undefined_total, scientific = FALSE)
      n_drawn <- format(n * n_boot, scientific = FALSE)
      model <- if (state$design_undefined && state$outcome_undefined) {
        "the working model or the outcome model"
      } else if (state$design_undefined) {
        "the working model"
      } else {
        "the outcome model"
      }
      consequence <- if (!gcomp) {
        paste(
          "Those values are left out of the fits, so each estimator targets",
          "the projection over the exposures where every term is defined,",
          "which is the truth reported."
        )
      } else if (state$outcome_undefined) {
        paste(
          "Those values are left out of the outcome model refits, and",
          "g-computation projects each refit over the quadrature nodes where",
          "every term is defined, which is the truth reported."
        )
      } else {
        paste(
          "The outcome model is defined at those values, so they stay in its",
          "refits, and g-computation projects each refit over the quadrature",
          "nodes where every term is defined, which is the truth reported."
        )
      }
      warn(
        c(
          paste(
            "{undefined_total} of {n_drawn} drawn exposure values fell where",
            "a term of {model} is undefined."
          ),
          i = consequence
        ),
        warning_class = "positively_domain_warning",
        call = call
      )
    }
    if (length(state$messages) > 0) {
      messages <- state$messages
      messages[!nzchar(messages)] <- "A warning with no message"
      counts <- state$counts
      bullets <- vapply(
        seq_along(messages),
        function(i) {
          paste0(
            "{messages[[",
            i,
            "]]} (in {counts[[",
            i,
            "]]} of {n_boot} draw{?s})"
          )
        },
        character(1)
      )
      names(bullets) <- rep("*", length(bullets))
      n_messages <- length(messages)
      warn(
        c(
          paste(
            "Evaluating the model terms on the bootstrap draws raised",
            "{n_messages} distinct warning{?s}."
          ),
          bullets
        ),
        warning_class = "positively_draw_warning",
        call = call
      )
    }
    invisible(NULL)
  }

  list(
    hold = hold,
    count_undefined = count_undefined,
    end_draw = end_draw,
    report = report
  )
}

#' Draw a bootstrap exposure from the fitted treatment mechanism
#'
#' A two-level exposure keeps the Bernoulli draw, so a binary run consumes the
#' random stream exactly as it did before the grid was generalized. More levels
#' take an inverse-CDF draw from each row of the fitted probability matrix.
#'
#' @param gmat_rows The fitted probabilities at the resampled rows, `n` by `K`.
#' @param spec The exposure specification from `eta_spec()`.
#'
#' @return A numeric vector of exposure codes drawn from `spec$grid`.
#' @keywords internal
#' @noRd
draw_bootstrap_exposure <- function(gmat_rows, spec) {
  n <- nrow(gmat_rows)
  if (spec$k == 2) {
    return(as.double(stats::rbinom(n, 1L, gmat_rows[, 2])))
  }
  # Accumulating column by column performs the same additions in the same
  # left-to-right order as a per-row cumsum, avoiding n R-level cumsum calls and
  # a transpose. cumsum() accumulates in long double, so the two agree bit for
  # bit where long double is double and differ by at most a rounding step
  # elsewhere, which is indistinguishable in the draws.
  cumulative <- gmat_rows
  for (j in seq_len(spec$k)[-1L]) {
    cumulative[, j] <- cumulative[, j - 1L] + gmat_rows[, j]
  }
  draws <- rowSums(matrix(stats::runif(n), n, spec$k) > cumulative)
  # Rounding can leave the last cumulative probability a hair below one, which
  # would otherwise index one past the final level.
  spec$grid[pmin(draws, spec$k - 1L) + 1L]
}

#' Draw a bootstrap outcome from the fitted outcome mechanism
#'
#' @param mu The fitted outcome mean at the bootstrap exposure and covariates.
#' @param outcome_type `"continuous"` or `"binary"`.
#' @param error_dist `"normal"` or `"empirical"`.
#' @param residuals The observed-model residuals, resampled under `"empirical"`.
#' @param sigma The residual standard deviation, used under `"normal"`.
#'
#' @return A numeric vector of bootstrap outcomes, missing where `mu` is.
#' @keywords internal
#' @noRd
draw_bootstrap_outcome <- function(
  mu,
  outcome_type,
  error_dist,
  residuals,
  sigma
) {
  n <- length(mu)
  if (outcome_type == "binary") {
    # An exposure where the outcome model is undefined has no outcome to draw.
    # rbinom() draws nothing for a missing probability, so skipping those rows
    # leaves the random stream as it would otherwise be.
    outcome <- rep(NA_real_, n)
    defined <- is.finite(mu)
    outcome[defined] <- stats::rbinom(sum(defined), 1L, mu[defined])
    return(outcome)
  }
  error <- if (error_dist == "empirical") {
    sample(residuals, size = n, replace = TRUE)
  } else {
    stats::rnorm(n, mean = 0, sd = sigma)
  }
  mu + error
}

#' Assemble one bootstrap dataset for an estimator of the caller's own
#'
#' The dataset is the draw as the caller would have collected it: the resampled
#' covariate rows, the drawn exposure, and the drawn outcome, under the column
#' names they were selected by. The exposure is delivered in the terms it was
#' given in rather than in the codes the treatment mechanism is fitted on, so a
#' discrete draw is mapped back through the level labels and a continuous one is
#' the drawn numeric vector. Every level the observed exposure holds stays a
#' level of the factor, so a draw that missed one keeps its coding rather than
#' silently narrowing the estimand.
#'
#' @inheritParams eta_bias_bootstrap
#'
#' @return A function of `(idx, a_star, y_star)` returning a data frame of the
#'   draw.
#' @keywords internal
#' @noRd
eta_draw_frame <- function(covariates, exposure_name, outcome_name, spec) {
  covariates <- as.data.frame(covariates)
  continuous <- spec$type == "continuous"
  function(idx, a_star, y_star) {
    frame <- covariates[idx, , drop = FALSE]
    frame[[exposure_name]] <- if (continuous) {
      a_star
    } else {
      factor(spec$labels[match(a_star, spec$grid)], levels = spec$labels)
    }
    frame[[outcome_name]] <- y_star
    # Resampling with replacement leaves repeated row names behind, which are an
    # artifact of the resample rather than anything the draw holds.
    rownames(frame) <- NULL
    frame
  }
}

#' Call an estimator of the caller's own and read what it returns
#'
#' The estimator owes one number per estimand term. A named return is read by
#' name so the caller need not know the term order, and an unnamed one is read in
#' term order. Each draw's return is read on its own, so names that are not the
#' estimand terms are an error wherever they appear and the two forms may be
#' mixed across draws. Reading every draw rather than settling the order once
#' costs a `match()` on a short character vector, which is nothing beside the
#' estimate formed in the same iteration, and it leaves no draw read under an
#' order some earlier draw established.
#'
#' A draw the estimator raises an error on is reported as missing rather than
#' propagated. Such a draw carries no more information than one whose built-in
#' estimate came back non-finite, so it flows into the same drop.
#'
#' @param estimator_fn The estimator the caller supplied.
#' @param terms The estimand terms, in the order the results report them.
#' @param call The calling environment, used to build the error's call.
#'
#' @return A function of `(frame)` returning one double per term.
#' @keywords internal
#' @noRd
eta_custom_estimate <- function(
  estimator_fn,
  terms,
  call = rlang::caller_env()
) {
  n_terms <- length(terms)
  function(frame) {
    # Wrapping the value in a list separates a failed call from a call that
    # returned NULL, which is a return the estimator is answerable for.
    value <- rlang::try_fetch(
      list(estimator_fn(frame)),
      error = function(cnd) NULL
    )
    if (is.null(value)) {
      return(rep(NA_real_, n_terms))
    }
    value <- value[[1]]
    if (!is.numeric(value) || length(value) != n_terms) {
      abort(
        c(
          "The {.arg estimator} function must return {n_terms} numeric value{?s}, one per estimand term.",
          x = "It returned {length(value)} value{?s} of type {.cls {class(value)[[1]]}}.",
          i = "The estimand {cli::qty(terms)}term{?s} {?is/are} {.val {terms}}."
        ),
        error_class = "positively_estimator_error",
        call = call
      )
    }
    term_order <- eta_estimate_order(value, terms, call = call)
    if (!is.null(term_order)) {
      value <- value[term_order]
    }
    as.double(value)
  }
}

#' Read a named return against the estimand terms
#'
#' @param value The estimator's return value, already known to hold one value per
#'   term.
#' @param terms The estimand terms, in the order the results report them.
#' @param call The calling environment, used to build the error's call.
#'
#' @return `NULL` for an unnamed return, which is read in term order, and
#'   otherwise the index vector that puts a named return into term order.
#' @keywords internal
#' @noRd
eta_estimate_order <- function(value, terms, call = rlang::caller_env()) {
  labels <- names(value)
  if (is.null(labels)) {
    return(NULL)
  }
  if (!identical(sort(labels), sort(terms))) {
    abort(
      c(
        "The {.arg estimator} function's return must be named by the {cli::qty(terms)}estimand term{?s} or not named at all.",
        x = "It returned {.val {labels}}.",
        i = "The estimand {cli::qty(terms)}term{?s} {?is/are} {.val {terms}}.",
        i = "An unnamed return is read in term order."
      ),
      error_class = "positively_estimator_error",
      call = call
    )
  }
  match(terms, labels)
}

#' Build the observed-fit and bootstrap-refit closures
#'
#' Selects the fast matrix path when both formulas are the main-effects defaults
#' and every covariate is numeric, and the general formula path otherwise. A
#' factor, character, or logical covariate, or a user-supplied formula, takes the
#' formula path, where [stats::glm()] expands non-numeric covariates into model
#' terms. For a discrete exposure both closures return `gmat`, the `n` by `K`
#' matrix of fitted exposure probabilities, and `qmat`, the `n` by `K` matrix of
#' outcome predictions over `spec$grid`, which are the only quantities the
#' estimators consume. For a continuous exposure they return the normal
#' mechanism's `ps_fitted` and `ps_sigma` and, in place of `qmat`, a `curve(idx,
#' values)` closure giving the mean outcome prediction over the covariate rows
#' `idx` at each exposure value. `observed()` adds the residuals and the residual
#' standard deviation, which the bootstrap outcome draw needs, and for a
#' continuous exposure the `predict_at(idx, values)` closure that draw reads.
#'
#' @inheritParams eta_bias_bootstrap
#'
#' @return A list of two functions: `observed(a, y)` and
#'   `refit(idx, a_star, y_star)`.
#' @keywords internal
#' @noRd
eta_fitters <- function(
  covariates,
  exposure_name,
  outcome_name,
  q_family,
  formulas,
  spec,
  call = rlang::caller_env()
) {
  numeric_covariates <- all(vapply(covariates, is.numeric, logical(1)))
  if (formulas$default && numeric_covariates) {
    eta_fitters_matrix(as.matrix(covariates), q_family, spec)
  } else {
    eta_fitters_formula(
      covariates = covariates,
      exposure_name = exposure_name,
      outcome_name = outcome_name,
      q_family = q_family,
      formulas = formulas,
      spec = spec,
      call = call
    )
  }
}

#' Fit a multinomial logit treatment mechanism
#'
#' The treatment mechanism past two levels, wrapped so that it returns the same
#' `n` by `K` matrix of fitted probabilities the two-level path returns, in
#' `spec$grid` order. [nnet::multinom()] writes an iteration trace to the console
#' unless `trace` is off, and this runs once per bootstrap draw.
#'
#' The response is an indicator matrix rather than a factor because
#' [nnet::multinom()] drops a level no row holds, which a bootstrap resample of a
#' sparse arm can produce, and returns one column too few for the caller to read.
#' An indicator response keeps every column, and a level no row holds takes a
#' fitted probability near zero, which is the reading that draw has earned.
#'
#' @param formula The treatment-model formula, whose response is the indicator
#'   matrix of exposure levels.
#' @param frame A list or data frame holding the response and the predictors.
#' @param n The number of rows.
#' @param k The number of exposure levels.
#'
#' @return An `n` by `k` matrix of fitted probabilities.
#' @keywords internal
#' @noRd
eta_multinom_probs <- function(formula, frame, n, k) {
  # A row where a covariate term is undefined, missing or infinite, is left out
  # of the fit and padded back as missing, so the fitted matrix keeps one row
  # per observation and the caller can name the fault. nnet::multinom() would
  # pass an infinite value on to its optimizer, which fails with no word of
  # which term is at fault.
  model_frame <- stats::model.frame(
    formula,
    data = frame,
    na.action = stats::na.pass
  )
  usable <- Reduce(
    `&`,
    lapply(model_frame, function(column) {
      column <- as.matrix(column)
      if (is.numeric(column)) {
        eta_finite_rows(column)
      } else {
        rowSums(is.na(column)) == 0
      }
    }),
    rep(TRUE, n)
  )
  if (!all(usable)) {
    frame <- lapply(frame, function(column) {
      if (is.matrix(column)) column[usable, , drop = FALSE] else column[usable]
    })
  }
  fit <- nnet::multinom(
    formula,
    data = frame,
    trace = FALSE,
    na.action = stats::na.exclude
  )
  fitted <- stats::fitted(fit)
  # Reshaping to the expected dimensions would recycle silently if a future
  # nnet returned a different shape, and a recycled probability matrix is a
  # plausible-looking wrong answer rather than a failure.
  if (!is.matrix(fitted) || nrow(fitted) != sum(usable) || ncol(fitted) != k) {
    shape <- paste(dim(as.matrix(fitted)), collapse = " by ")
    n_usable <- sum(usable)
    abort(
      c(
        "The fitted multinomial probabilities must be {n_usable} by {k}.",
        x = "{.fn nnet::multinom} returned {shape}."
      ),
      error_class = "positively_size_error"
    )
  }
  probabilities <- matrix(NA_real_, nrow = n, ncol = k)
  probabilities[usable, ] <- fitted
  probabilities
}

#' Fast matrix fitters for the default main-effects models
#'
#' Fits the treatment model and the outcome model on prebuilt design matrices,
#' avoiding the per-draw cost of building a data frame and parsing a formula.
#' This is the path a default run with numeric covariates takes. The outcome
#' model is a [stats::glm.fit()] throughout; the treatment model is a two-level
#' [stats::glm.fit()], the multinomial logit of `eta_multinom_probs()`, or a
#' linear model with a pooled residual standard deviation.
#'
#' @param x_cov The observed covariate matrix, `n` by `q`.
#' @param q_family The outcome-model family.
#' @param spec The exposure specification from `eta_spec()`, whose `grid` fixes
#'   the exposure values the outcome predictions are made at.
#'
#' @return A list of `observed(a, y)` and `refit(idx, a_star, y_star)`.
#' @keywords internal
#' @noRd
eta_fitters_matrix <- function(x_cov, q_family, spec) {
  n <- nrow(x_cov)
  intercept <- rep.int(1, n)
  binomial_family <- stats::binomial()
  gaussian_family <- stats::gaussian()
  continuous <- spec$type == "continuous"

  # glm.fit warns on separation and near-degenerate fits, which are expected
  # under positivity violations, the very condition the diagnostic measures.
  # glm.fit returns NA coefficients for aliased (constant or collinear) columns.
  # Zeroing them reproduces the aliased-column predictions that stats::glm()
  # makes on the formula path, so the two paths agree on rank-deficient designs.
  fit_ps <- if (spec$type == "continuous") {
    function(design, exposure) {
      coef <- suppressWarnings(
        stats::glm.fit(design, exposure, family = gaussian_family)$coefficients
      )
      coef[is.na(coef)] <- 0
      fitted <- drop(design %*% coef)
      eta_normal_mechanism(exposure, fitted)
    }
  } else if (spec$k == 2) {
    function(design, exposure) {
      coef <- suppressWarnings(
        stats::glm.fit(design, exposure, family = binomial_family)$coefficients
      )
      coef[is.na(coef)] <- 0
      positive <- binomial_family$linkinv(drop(design %*% coef))
      list(gmat = cbind(1 - positive, positive))
    }
  } else {
    function(design, exposure) {
      # The response and the covariates enter as whole matrices, so the model
      # frame holds two variables and no covariate name can collide with them.
      frame <- list(.a = eta_exposure_indicator(exposure, spec), .x = design)
      list(
        gmat = eta_multinom_probs(.a ~ .x - 1, frame, nrow(design), spec$k)
      )
    }
  }
  fit_q <- function(x_cov_rows, exposure, response) {
    design <- cbind(intercept, eta_exposure_design(exposure, spec), x_cov_rows)
    fit <- suppressWarnings(
      stats::glm.fit(design, response, family = q_family)
    )
    coef <- fit$coefficients
    coef[is.na(coef)] <- 0
    # A continuous exposure has no fixed grid to evaluate over; its estimators
    # read the counterfactual mean curve through the closures below instead.
    counterfactual <- if (!continuous) {
      vapply(
        spec$grid,
        function(value) {
          at_value <- cbind(
            intercept,
            eta_exposure_design(rep_len(value, n), spec),
            x_cov_rows
          )
          q_family$linkinv(drop(at_value %*% coef))
        },
        numeric(nrow(x_cov_rows))
      )
    }
    list(coef = coef, rank = fit$rank, qmat = counterfactual)
  }

  # A continuous exposure enters the default outcome design as its own single
  # column, second after the intercept, so the linear predictor at an exposure
  # value is a per-row base plus the exposure coefficient times that value, and
  # the whole curve is one outer sum rather than a design per value.
  predict_with <- function(coef) {
    force(coef)
    function(idx, values) {
      at_values <- cbind(1, values, x_cov[idx, , drop = FALSE])
      q_family$linkinv(drop(at_values %*% coef))
    }
  }
  curve_with <- function(coef) {
    force(coef)
    function(idx, values) {
      rows <- eta_row_counts(idx)
      base <- drop(cbind(1, x_cov[rows$idx, , drop = FALSE]) %*% coef[-2L])
      linear <- outer(base, coef[[2L]] * values, "+")
      predictions <- matrix(
        q_family$linkinv(linear),
        nrow = length(rows$idx),
        ncol = length(values)
      )
      eta_row_means(predictions, rows)
    }
  }

  observed <- function(a, y) {
    fit <- fit_ps(cbind(intercept, x_cov), a)
    q <- fit_q(x_cov, a, y)
    design <- cbind(intercept, eta_exposure_design(a, spec), x_cov)
    fitted_y <- q_family$linkinv(drop(design %*% q$coef))
    residuals <- y - fitted_y
    # Residual degrees of freedom count estimated parameters only. An aliased
    # column contributes no estimated parameter, so it does not deflate sigma,
    # matching the residual standard deviation on the formula path.
    df_residual <- n - q$rank
    fit$qmat <- q$qmat
    fit$residuals <- residuals
    fit$sigma <- sqrt(sum(residuals^2) / df_residual)
    if (continuous) {
      fit$predict_at <- predict_with(q$coef)
      fit$curve <- curve_with(q$coef)
    }
    fit
  }

  refit <- function(idx, a_star, y_star) {
    x_rows <- x_cov[idx, , drop = FALSE]
    fit <- fit_ps(cbind(intercept, x_rows), a_star)
    q <- fit_q(x_rows, a_star, y_star)
    if (continuous) {
      fit$curve <- curve_with(q$coef)
    } else {
      fit$qmat <- q$qmat
    }
    fit
  }

  list(observed = observed, refit = refit)
}

#' Code character covariates as factors
#'
#' A bootstrap resample can drop every row that holds a rare character level,
#' re-factoring the covariate to a single level and aborting the contrasts.
#' Fixing character covariates to factors once on the observed data keeps their
#' levels constant across resamples, so the design columns never change.
#'
#' @param covariates A data frame or list of the covariate columns.
#'
#' @return `covariates`, with each character column a factor over its observed
#'   values.
#' @keywords internal
#' @noRd
eta_factor_covariates <- function(covariates) {
  covariates[] <- lapply(covariates, function(column) {
    if (is.character(column)) factor(column) else column
  })
  covariates
}

#' Code the exposure as the outcome model reads it
#'
#' A formula the caller wrote is read in the exposure's own coding, as lm()
#' would read it, so a term such as `I(a == 2)` on an exposure coded 1 and 2
#' picks out the second level rather than evaluating against the codes. The
#' default outcome formula is the package's own, and it saturates the
#' exposure: past two levels that takes level indicators, which
#' [stats::model.matrix()] builds for a factor and not for the numeric codes,
#' while two levels keep the numeric coding, whose one indicator is the code
#' itself. A continuous exposure enters as itself either way.
#'
#' @param values The exposure codes, or the exposure values when continuous.
#' @param spec The exposure specification from `eta_spec()`.
#' @param outcome_supplied Whether the outcome formula is the caller's.
#'
#' @return The exposure column of the outcome model's frame.
#' @keywords internal
#' @noRd
eta_outcome_exposure <- function(values, spec, outcome_supplied) {
  if (spec$type == "continuous") {
    values
  } else if (outcome_supplied) {
    spec$values[match(values, spec$grid)]
  } else if (spec$k == 2) {
    values
  } else {
    factor(values, levels = spec$grid)
  }
}

#' Code the exposure as the treatment model's response
#'
#' The treatment model's response is the exposure coded as the model needs it:
#' 0 and 1 for the logistic fit at two levels, the level indicators for the
#' multinomial one past two, and the exposure itself when continuous.
#'
#' @inheritParams eta_outcome_exposure
#' @param exposure The exposure codes, or the exposure values when continuous.
#'
#' @return The exposure column of the treatment model's frame.
#' @keywords internal
#' @noRd
eta_treatment_response <- function(exposure, spec) {
  if (spec$type != "continuous" && spec$k > 2) {
    eta_exposure_indicator(exposure, spec)
  } else {
    exposure
  }
}

#' Gather the columns each model formula is checked on
#'
#' Each formula is checked on the columns its fit reads, in the coding the fit
#' reads them in, so that a term such as `relevel()` of a character covariate
#' or exposure, which the fits read as a factor, is checked on that factor.
#' The outcome model is checked only when its formula is the caller's, so its
#' exposure takes the coding of a supplied formula.
#'
#' @inheritParams eta_outcome_exposure
#' @param covariates A data frame of the covariate columns.
#' @param a The exposure codes, or the exposure values when continuous.
#' @param y The outcome.
#' @param exposure_name The exposure column name.
#' @param outcome_name The outcome column name.
#'
#' @return A list of two named lists of columns, `exposure` for the treatment
#'   model and `outcome` for the outcome model.
#' @keywords internal
#' @noRd
eta_formula_columns <- function(
  covariates,
  a,
  y,
  exposure_name,
  outcome_name,
  spec
) {
  covariates <- as.list(eta_factor_covariates(covariates))
  exposure <- covariates
  exposure[[exposure_name]] <- eta_treatment_response(a, spec)
  outcome <- covariates
  outcome[[exposure_name]] <- eta_outcome_exposure(a, spec, TRUE)
  outcome[[outcome_name]] <- y
  list(exposure = exposure, outcome = outcome)
}

#' General formula fitters for user-supplied models
#'
#' Fits the treatment and outcome models from arbitrary formulas by building the
#' design matrix with [stats::glm.fit()], rebuilding the model frame on each
#' bootstrap dataset. Fitting the design directly, rather than through
#' [stats::glm()], avoids dropping unused factor levels, so a resample missing a
#' rare level keeps its design column instead of aborting. [nnet::multinom()],
#' which the treatment model takes past two levels, leaves them undropped
#' already. Used only when the user overrides a model formula or supplies a
#' non-numeric covariate.
#'
#' @inheritParams eta_bias_bootstrap
#'
#' @return A list of `observed(a, y)` and `refit(idx, a_star, y_star)`.
#' @keywords internal
#' @noRd
eta_fitters_formula <- function(
  covariates,
  exposure_name,
  outcome_name,
  q_family,
  formulas,
  spec,
  call = rlang::caller_env()
) {
  binomial_family <- stats::binomial()
  gaussian_family <- stats::gaussian()
  covariates <- eta_factor_covariates(covariates)
  exposure_column <- function(values) {
    eta_outcome_exposure(values, spec, formulas$outcome_supplied)
  }

  assemble <- function(exposure, response) {
    frame <- covariates
    frame[[exposure_name]] <- exposure_column(exposure)
    frame[[outcome_name]] <- response
    frame
  }

  # stats::glm() forces drop.unused.levels = TRUE in its model.frame call, so a
  # resample missing a factor level collapses that factor to one level and
  # `contrasts<-` aborts. Building the model frame directly leaves
  # drop.unused.levels at its FALSE default, retaining an absent level as an
  # all-zero design column whose aliased coefficient is zeroed, matching the
  # matrix path on rank-deficient designs.
  #
  # The fit keeps the terms of its own model frame, whose predvars record every
  # data-dependent basis (the knots of ns(), the orthogonalization of poly(),
  # the center and scale of scale()) as the fitted rows defined it, along with
  # the factor levels and contrasts the design was built with. Predictions
  # rebuild their frame from those terms, as stats::predict.lm() does, so a
  # basis is never recomputed on the rows being predicted at.
  # A row where a term of the formula is undefined, as at a drawn exposure
  # outside the domain of log(), is left out of the fit, which is what makes
  # each refit target the projection over the exposures where every term is
  # defined. The fit records which rows it kept, since a row left out of an
  # observed fit is an error rather than a restriction.
  fit_glm <- function(formula, frame, family) {
    n_rows <- nrow(frame)
    frame <- stats::model.frame(
      formula,
      data = frame,
      na.action = stats::na.omit
    )
    kept <- rep(TRUE, n_rows)
    omitted <- attr(frame, "na.action")
    if (!is.null(omitted)) {
      kept[omitted] <- FALSE
    }
    terms <- attr(frame, "terms")
    design <- stats::model.matrix(terms, frame)
    response <- stats::model.response(frame)
    offset <- stats::model.offset(frame)
    # A term that is infinite rather than missing, as log() is at zero, passes
    # the missing-value screen of the model frame but has no fit, so its rows
    # are left out as well.
    usable <- eta_finite_rows(cbind(design, response, offset))
    kept[kept] <- usable
    if (!all(usable)) {
      design <- design[usable, , drop = FALSE]
      response <- if (is.matrix(response)) {
        response[usable, , drop = FALSE]
      } else {
        response[usable]
      }
      offset <- offset[usable]
    }
    fit <- tryCatch(
      suppressWarnings(stats::glm.fit(
        design,
        response,
        family = family,
        offset = offset
      )),
      error = function(condition) {
        formula_shown <- deparse1(formula)
        abort(
          c(
            "{.fn check_eta_bias} could not fit one of its models.",
            x = "{.code {formula_shown}} could not be fitted to {nrow(design)} row{?s}."
          ),
          error_class = "positively_formula_error",
          call = call,
          parent = condition
        )
      }
    )
    coef <- fit$coefficients
    coef[is.na(coef)] <- 0
    list(
      terms = stats::delete.response(terms),
      xlevels = stats::.getXlevels(terms, frame),
      contrasts = attr(design, "contrasts"),
      family = family,
      coef = coef,
      df_residual = fit$df.residual,
      kept = kept
    )
  }
  predict_fit <- function(fit, frame) {
    predict_frame(
      fit,
      stats::model.frame(fit$terms, data = frame, na.action = stats::na.pass)
    )
  }
  # A factor level the fit never saw has no coefficient, so a row at one is
  # undefined, as a working-model term at a level the observed exposure never
  # took is, rather than an error that ends the run. Recoding to the fit's
  # levels keeps a level the rows do not hold as a column of its own.
  predict_frame <- function(fit, frame) {
    for (name in names(fit$xlevels)) {
      frame[[name]] <- factor(
        as.character(frame[[name]]),
        levels = fit$xlevels[[name]]
      )
    }
    design <- stats::model.matrix(
      fit$terms,
      frame,
      contrasts.arg = fit$contrasts
    )
    # The design's row names are generated only when something reads them, and
    # carrying them into the product would build one string per row of a
    # counterfactual curve stacked over many exposure values.
    rownames(design) <- NULL
    eta <- drop(design %*% fit$coef)
    offset <- stats::model.offset(frame)
    if (!is.null(offset)) {
      eta <- eta + offset
    }
    as.double(fit$family$linkinv(eta))
  }

  # The treatment model's response is the exposure itself, coded as the model
  # needs it: 0 and 1 for the logistic fit at two levels and the level
  # indicators for the multinomial one. Both read it from a frame of their own
  # rather than the shared one, whose exposure column is coded for the outcome
  # model. The outcome is left out of that frame, so a formula such as
  # `a ~ .` reads the covariates alone.
  #
  # A row the fit leaves out because a term is undefined there has no
  # mechanism, and its fitted value is marked missing rather than read off a
  # linear predictor the inverse link would map to a probability near zero, so
  # that the observed fit can name the fault.
  fit_ps <- if (spec$type == "continuous") {
    function(frame, exposure) {
      frame[[outcome_name]] <- NULL
      ps_fit <- fit_glm(formulas$exposure, frame, gaussian_family)
      fitted <- predict_fit(ps_fit, frame)
      fitted[!ps_fit$kept] <- NA_real_
      eta_normal_mechanism(exposure, fitted)
    }
  } else if (spec$k == 2) {
    function(frame, exposure) {
      frame[[outcome_name]] <- NULL
      frame[[exposure_name]] <- eta_treatment_response(exposure, spec)
      ps_fit <- fit_glm(formulas$exposure, frame, binomial_family)
      positive <- predict_fit(ps_fit, frame)
      positive[!ps_fit$kept] <- NA_real_
      list(gmat = cbind(1 - positive, positive))
    }
  } else {
    function(frame, exposure) {
      ps_frame <- as.list(frame)
      ps_frame[[outcome_name]] <- NULL
      ps_frame[[exposure_name]] <- eta_treatment_response(exposure, spec)
      list(
        gmat = eta_multinom_probs(
          formulas$exposure,
          ps_frame,
          nrow(frame),
          spec$k
        )
      )
    }
  }

  # Predictions at given covariate rows and exposure values, under one outcome
  # fit. The rows are gathered column by column into a list, which a model
  # frame accepts, because indexing a data frame by repeated rows deduplicates
  # their row names, and that is most of the cost of a stacked curve.
  predict_with <- function(q_fit) {
    force(q_fit)
    function(idx, values) {
      at_values <- lapply(covariates, function(column) column[idx])
      at_values[[exposure_name]] <- exposure_column(values)
      away_from_data(predict_fit(q_fit, eta_list_frame(at_values, length(idx))))
    }
  }
  outcome_shown <- formulas$outcome_shown
  away_from_data <- function(expr) {
    tryCatch(expr, error = function(condition) {
      eta_abort_away(
        "outcome_formula",
        outcome_shown,
        exposure_name,
        condition,
        call
      )
    })
  }
  # Predictions at every pair of covariate row and exposure value, stacked with
  # the rows varying fastest. A variable of the model that reads the exposure
  # alone, such as a spline basis of it, is evaluated once per exposure value,
  # and one that reads the covariates alone once per row, then each is spread
  # over the stack, which is what evaluating it on the stacked rows would give.
  # A variable that reads both is evaluated on the stack itself.
  data_names <- c(names(covariates), exposure_name)
  predict_grid <- function(q_fit, idx, values) {
    n_rows <- length(idx)
    n_values <- length(values)
    predvars <- as.list(attr(q_fit$terms, "predvars"))[-1L]
    reads <- lapply(predvars, function(variable) {
      intersect(all.vars(variable), data_names)
    })
    by_value <- vapply(
      reads,
      function(names) identical(names, exposure_name),
      logical(1)
    )
    by_row <- vapply(
      reads,
      function(names) !exposure_name %in% names,
      logical(1)
    )
    frame_at <- function(rows, exposure) {
      at <- lapply(covariates, function(column) column[rows])
      at[[exposure_name]] <- exposure_column(exposure)
      stats::model.frame(
        q_fit$terms,
        data = eta_list_frame(at, length(rows)),
        na.action = stats::na.pass
      )
    }
    if (!all(by_value | by_row)) {
      return(predict_frame(
        q_fit,
        frame_at(rep(idx, n_values), rep(values, each = n_rows))
      ))
    }
    row_frame <- frame_at(idx, rep_len(values[[1L]], n_rows))
    value_frame <- frame_at(rep_len(idx[[1L]], n_values), values)
    spread <- function(column, index) {
      if (is.matrix(column)) column[index, , drop = FALSE] else column[index]
    }
    row_index <- rep(seq_len(n_rows), n_values)
    value_index <- rep(seq_len(n_values), each = n_rows)
    frame <- lapply(seq_along(predvars), function(j) {
      if (by_value[[j]]) {
        spread(value_frame[[j]], value_index)
      } else {
        spread(row_frame[[j]], row_index)
      }
    })
    frame <- structure(
      frame,
      names = names(row_frame),
      class = "data.frame",
      row.names = c(NA_integer_, -as.integer(n_rows * n_values)),
      terms = attr(row_frame, "terms")
    )
    predict_frame(q_fit, frame)
  }
  # The counterfactual mean curve stacks one copy of the covariate rows per
  # exposure value, so the whole curve takes one design rather than one per
  # value. Stacking is safe because every basis is read from the fit's
  # predvars rather than recomputed on the stacked rows. A row a resample holds
  # more than once is predicted once and counted as often as it is held, and
  # the exposure values are taken in chunks, so that a long curve over many
  # rows never builds one design of every row at every value.
  curve_with <- function(q_fit) {
    force(q_fit)
    function(idx, values) {
      rows <- eta_row_counts(idx)
      n_rows <- length(rows$idx)
      per_chunk <- max(1L, eta_curve_chunk_rows %/% n_rows)
      chunks <- split(
        seq_along(values),
        (seq_along(values) - 1L) %/% per_chunk
      )
      means <- lapply(chunks, function(chunk) {
        predictions <- away_from_data(
          predict_grid(q_fit, rows$idx, values[chunk])
        )
        eta_row_means(
          matrix(predictions, nrow = n_rows, ncol = length(chunk)),
          rows
        )
      })
      unlist(means, use.names = FALSE)
    }
  }

  fit_pair <- function(frame, exposure) {
    fit <- fit_ps(frame, exposure)
    q_fit <- fit_glm(formulas$outcome, frame, q_family)
    # A continuous exposure has no fixed grid to evaluate over; its estimators
    # read the counterfactual mean curve through a closure instead.
    if (spec$type != "continuous") {
      fit$qmat <- vapply(
        spec$grid,
        function(value) {
          counterfactual_frame <- frame
          counterfactual_frame[[exposure_name]] <- exposure_column(
            rep_len(value, nrow(frame))
          )
          away_from_data(predict_fit(q_fit, counterfactual_frame))
        },
        numeric(nrow(frame))
      )
    }
    fit$q_fit <- q_fit
    fit
  }

  observed <- function(a, y) {
    frame <- assemble(a, y)
    fit <- fit_pair(frame, a)
    # Bound outside `fit` so the prediction closures keep the outcome fit after
    # it is dropped from the returned list.
    q_fit <- fit$q_fit
    fit$q_fit <- NULL
    residuals <- y - predict_fit(q_fit, frame)
    # A row the outcome fit left out has no residual, whatever prediction the
    # inverse link makes there.
    residuals[!q_fit$kept] <- NA_real_
    fit$residuals <- residuals
    fit$sigma <- sqrt(sum(residuals^2) / q_fit$df_residual)
    if (spec$type == "continuous") {
      fit$predict_at <- predict_with(q_fit)
      fit$curve <- curve_with(q_fit)
    }
    fit
  }

  refit <- function(idx, a_star, y_star) {
    frame <- assemble(a_star, y_star)
    frame[seq_along(covariates)] <- covariates[idx, , drop = FALSE]
    fit <- fit_pair(frame, a_star)
    if (spec$type == "continuous") {
      fit$curve <- curve_with(fit$q_fit)
    }
    fit$q_fit <- NULL
    fit
  }

  list(observed = observed, refit = refit)
}

#' Mark a list of columns as a data frame of a given number of rows
#'
#' A model frame built from a plain list takes its row count from the
#' variables it reads, so an outcome model that reads none, such as `y ~ 1`,
#' would be predicted at no rows at all. Marking the list as a data frame of
#' `n` rows gives the frame that count whatever the model reads. The row names
#' are the compact automatic form, so no string is built per row.
#'
#' @param columns A named list of columns, each of `n` rows.
#' @param n The number of rows.
#'
#' @return `columns` as a data frame of `n` rows.
#' @keywords internal
#' @noRd
eta_list_frame <- function(columns, n) {
  structure(
    columns,
    class = "data.frame",
    row.names = c(NA_integer_, -as.integer(n))
  )
}

#' Summarize a normal treatment mechanism for a continuous exposure
#'
#' The mechanism is the fitted conditional mean paired with the pooled
#' maximum-likelihood residual standard deviation, which is the spread
#' `propensity` derives for itself when it is handed no sigma.
#'
#' @param exposure The exposure vector.
#' @param fitted The fitted conditional mean.
#'
#' @return A list of `ps_fitted` and `ps_sigma`.
#' @keywords internal
#' @noRd
eta_normal_mechanism <- function(exposure, fitted) {
  list(ps_fitted = fitted, ps_sigma = sqrt(mean((exposure - fitted)^2)))
}

#' The most rows a stacked counterfactual curve evaluates in one model frame
#'
#' @keywords internal
#' @noRd
eta_curve_chunk_rows <- 2^18

#' The distinct rows of a resample and how often each is held
#'
#' A counterfactual mean curve averages the predictions over the covariate
#' rows of a resample, and a resample with replacement holds about a third of
#' its rows more than once. Predicting each distinct row once and weighting it
#' by its count gives the same mean for less work.
#'
#' @param idx The row indices the curve averages over.
#'
#' @return A list of the distinct rows `idx`, in increasing order, and their
#'   `counts`, or of `idx` unchanged and `NULL` counts when no row repeats, so
#'   that a curve over distinct rows averages exactly as it always has.
#' @keywords internal
#' @noRd
eta_row_counts <- function(idx) {
  if (anyDuplicated(idx) == 0L) {
    return(list(idx = idx, counts = NULL))
  }
  counts <- tabulate(idx, nbins = max(idx))
  held <- which(counts > 0L)
  list(idx = held, counts = counts[held])
}

#' Average predictions over the rows of a resample
#'
#' @param predictions A matrix of predictions, one row per distinct row and one
#'   column per exposure value.
#' @param rows The rows and counts from `eta_row_counts()`.
#'
#' @return The mean prediction at each exposure value.
#' @keywords internal
#' @noRd
eta_row_means <- function(predictions, rows) {
  if (is.null(rows$counts)) {
    return(colMeans(predictions))
  }
  drop(crossprod(rows$counts, predictions)) / sum(rows$counts)
}

#' Apply a causal estimator to a bootstrap dataset
#'
#' Returns one estimate per coefficient of the marginal structural model, which
#' for a discrete exposure is the saturated factor model and so yields one
#' contrast per non-reference level. G-computation ignores the fitted
#' probabilities; inverse probability weighting is the Hajek difference in
#' weighted means, matching [propensity::ipw()]; the augmented estimator adds the
#' doubly robust correction. A binary exposure is the two-level case of each.
#'
#' @param estimator One of `"ipw"`, `"gcomp"`, or `"aipw"`.
#' @param a The bootstrap exposure, coded as in `spec$grid`.
#' @param y The bootstrap outcome.
#' @param gmat The truncated fitted probabilities, `n` by `K`.
#' @param qmat The outcome predictions at each grid value, `n` by `K`.
#' @param spec The exposure specification from `eta_spec()`.
#'
#' @return A named numeric vector, one entry per coefficient.
#' @keywords internal
#' @noRd
eta_estimate <- function(estimator, a, y, gmat, qmat, spec) {
  reference <- spec$reference
  others <- seq_len(spec$k)[-reference]

  if (estimator == "ipw") {
    hajek <- function(level) {
      weight <- (a == spec$grid[[level]]) / gmat[, level]
      sum(weight * y) / sum(weight)
    }
    mean_reference <- hajek(reference)
    estimates <- vapply(
      others,
      function(level) hajek(level) - mean_reference,
      numeric(1)
    )
  } else if (estimator == "gcomp") {
    estimates <- vapply(
      others,
      function(level) mean(qmat[, level] - qmat[, reference]),
      numeric(1)
    )
  } else {
    residual <- function(level) {
      (a == spec$grid[[level]]) / gmat[, level] * (y - qmat[, level])
    }
    residual_reference <- residual(reference)
    estimates <- vapply(
      others,
      function(level) {
        mean(
          qmat[, level] -
            qmat[, reference] +
            residual(level) -
            residual_reference
        )
      },
      numeric(1)
    )
  }

  names(estimates) <- spec$terms
  estimates
}

#' The truth of a continuous exposure and the rule its draws reuse
#'
#' The projection of the observed fit's counterfactual mean curve under the
#' normal law the bootstrap draws the exposure from, integrated by a rule built
#' to an estimated relative error of `1e-6` on each integral with at most 256
#' panels. Every g-computation draw integrates over the same nodes and weights,
#' so a draw that recovered the observed curve and marginal exactly would report
#' the truth exactly, and whatever error the rule leaves cancels from the bias
#' that estimator reports rather than accumulating in it. The weighting
#' estimator fits the drawn exposures directly and sees the error only through
#' the truth. The tolerance is the cost of every g-computation draw, since each
#' evaluates its refit at every node, so it is set where the error stays well
#' below the Monte Carlo error of a run of a few thousand draws rather than as
#' tight as the rule could go. In the cases tested against closed forms, and
#' against a far tighter run of the same rule where there is none, the
#' coefficients of smooth and piecewise-constant working models come out within
#' about `1e-7` of their exact values, and those with a jump at the edge of a
#' term's domain, such as `log()` near zero, within a few times that. The rule's
#' error is an estimate rather than a bound, though: a small jump beside a
#' strong trend in the curve can escape both the search for jumps and the
#' error estimate, and leave an error near `1e-5` in the coefficient of the
#' indicator that carries it. A rule that reaches its panel
#' limit first, as a working model of a few hundred cells can, says so in a
#' `positively_quadrature_warning`.
#'
#' A truth that is not finite means the projection has nothing to be fitted
#' to: the working-model terms are undefined over too much of the range the
#' exposure is drawn from, or do not vary enough there for their coefficients
#' to be told apart. That is an error rather than a bias computed from a
#' missing value. An outcome model defined at the observed exposure and at no
#' node of the rule is one whose terms follow the values they are given, and
#' the error names it rather than the working model. A rule stopped at its
#' panel limit can leave a narrow cell of the working model with no node, and
#' the error says so.
#'
#' @param observed The observed fit, carrying `curve`, `ps_fitted`, and
#'   `ps_sigma`.
#' @param spec The continuous exposure specification from `eta_spec()`.
#' @param n The number of observed rows.
#' @param outcome_shown The outcome-model formula as written, or `NULL` when
#'   the curve comes from no formula.
#' @param exposure_name The exposure column name, used in the error.
#' @param max_panels The most panels the rule may use.
#' @param call The calling environment, used to build the error's call.
#'
#' @return A list of the `truth` and the `rule` the draws reuse.
#' @keywords internal
#' @noRd
eta_continuous_truth <- function(
  observed,
  spec,
  n,
  outcome_shown = NULL,
  exposure_name = NULL,
  max_panels = 256L,
  call = rlang::caller_env()
) {
  marginal <- eta_mechanism_marginal(observed$ps_fitted, observed$ps_sigma)
  rule <- eta_projection_rule(
    function(values) observed$curve(seq_len(n), values),
    marginal,
    spec,
    rel_tol = 1e-6,
    max_panels = max_panels,
    call = call
  )
  truth <- eta_project(rule$curve, rule, marginal, spec)
  if (!all(is.finite(truth))) {
    if (rule$curve_undefined && !is.null(outcome_shown)) {
      eta_abort_away(
        "outcome_formula",
        outcome_shown,
        exposure_name,
        condition = NULL,
        call = call
      )
    }
    capped <- if (!rule$met) {
      c(
        i = paste(
          "The quadrature rule stopped at its limit of {max_panels} panels,",
          "which can leave a narrow cell of the working model with no node",
          "to fit it."
        )
      )
    }
    abort(
      c(
        "The working model has no projection over the range the exposure is drawn from.",
        x = paste(
          "Its terms are undefined over too much of that range, or do not",
          "vary enough there, for their coefficients to be told apart."
        ),
        capped
      ),
      error_class = "positively_domain_error",
      call = call
    )
  }
  list(truth = truth, rule = rule)
}

#' G-computation for a continuous exposure
#'
#' A continuous estimand is the working model's coefficients rather than a set of
#' contrasts, so g-computation is a least-squares projection of the
#' counterfactual mean curve, the mean outcome prediction at each exposure value,
#' onto that model. The projection weights each exposure value by a normal
#' marginal density, which is the law the stabilized weight reweights to, read
#' here off the drawn exposure, and the integral is evaluated at the nodes of the
#' rule the truth set. A curve undefined at some node gives no estimate, and the
#' draw is dropped with the others that fail.
#'
#' @param curve A function of `(idx, values)` returning the mean outcome
#'   prediction over the covariate rows `idx` at each of `values`.
#' @param idx The covariate rows the curve averages over.
#' @param marginal A list of the `mean` and `sd` of the normal marginal.
#' @param rule The quadrature rule from `eta_projection_rule()`.
#' @param spec The exposure specification from `eta_spec()`.
#'
#' @return A named numeric vector, one entry per coefficient.
#' @keywords internal
#' @noRd
eta_gcomp_continuous <- function(curve, idx, marginal, rule, spec) {
  eta_project(curve(idx, rule$nodes), rule, marginal, spec)
}

#' Project a curve onto the working model at the nodes of a rule
#'
#' @param values The curve at the rule's nodes.
#' @param rule The quadrature rule from `eta_projection_rule()`.
#' @param marginal A list of the `mean` and `sd` of the normal law the
#'   projection is taken under.
#' @param spec The exposure specification from `eta_spec()`.
#'
#' @return A named numeric vector, one entry per coefficient, missing throughout
#'   when the curve is undefined at some node or the projection is not unique.
#' @keywords internal
#' @noRd
eta_project <- function(values, rule, marginal, spec) {
  intercept <- colnames(rule$design) == "(Intercept)"
  estimates <- if (!all(is.finite(values))) {
    rep(NA_real_, length(spec$estimand))
  } else {
    weights <- rule$weights *
      stats::dnorm(rule$nodes, marginal$mean, marginal$sd)
    coefficients <- eta_msm_coefficients(rule$design, values, weights)
    # A curve that does not vary with the exposure, as an outcome model that
    # reads no exposure term gives, lies in the span of the intercept. When the
    # projection is unique, it is the intercept alone, so every other
    # coefficient is set to exactly zero rather than the rounding error of
    # solving for it. A projection that is not unique stays missing.
    if (
      any(intercept) &&
        all(values == values[[1L]]) &&
        all(is.finite(coefficients))
    ) {
      coefficients[] <- 0
      coefficients[intercept] <- values[[1L]]
    }
    coefficients[spec$estimand]
  }
  names(estimates) <- spec$terms
  estimates
}

#' Inverse probability weighting for a continuous exposure
#'
#' The weighted least-squares fit of the working model to the outcomes at the
#' exposure values actually drawn, weighted by the truncated stabilized density
#' ratio. An uncapped stabilized weight reweights the draw to the normal
#' marginal its numerator fits, independent of the covariates, so the fit
#' targets the same projection g-computation computes. A capped weight no
#' longer reweights to that marginal exactly, and the difference is part of the
#' bias a capped level reports. A draw where a working-model term or the
#' outcome is undefined is left out of the fit, as a model fitted with missing
#' values omitted would leave it, which is why the projection is taken over the
#' exposure values where every term is defined.
#'
#' @param y The bootstrap outcome.
#' @param design The working-model design at the drawn exposure.
#' @param weights The truncated stabilized weights.
#' @param spec The exposure specification from `eta_spec()`.
#'
#' @return A named numeric vector, one entry per coefficient.
#' @keywords internal
#' @noRd
eta_ipw_continuous <- function(y, design, weights, spec) {
  defined <- eta_finite_rows(cbind(design, y))
  estimates <- eta_msm_coefficients(
    design[defined, , drop = FALSE],
    y[defined],
    weights[defined]
  )[spec$estimand]
  names(estimates) <- spec$terms
  estimates
}

#' Note a stabilized weight with no finite variance under the fitted mechanism
#'
#' The stabilized normal density ratio `f(A) / f(A | W)` has a finite second
#' moment only while the marginal variance of the exposure stays below twice the
#' conditional variance. The bootstrap world is the fitted mechanism, so whether
#' its weights cross that line is known exactly rather than estimated: the
#' marginal variance is that of the law the exposure is drawn from and the
#' conditional variance is the fitted one. Past the line the uncapped weights
#' have an infinite second moment, so the inverse probability weighting
#' estimates can be heavy-tailed, and their mean, spread, and Monte Carlo
#' error can settle slowly as draws are added. A capped
#' level bounds the weight and is unaffected, so the note is made only when
#' some level is uncapped.
#'
#' @param observed The observed fit, carrying `ps_fitted` and `ps_sigma`.
#' @param caps The weight cap at each truncation level.
#'
#' @return `NULL`, invisibly.
#' @keywords internal
#' @noRd
eta_note_weight_variance <- function(observed, caps) {
  marginal <- eta_mechanism_marginal(observed$ps_fitted, observed$ps_sigma)
  marginal_variance <- marginal$sd^2
  conditional_variance <- observed$ps_sigma^2
  if (all(is.finite(caps)) || marginal_variance < 2 * conditional_variance) {
    return(invisible(NULL))
  }
  marginal_shown <- signif(marginal_variance, 3)
  conditional_shown <- signif(conditional_variance, 3)
  # cli keeps the line breaks of a multi-line string in an alert, so the text
  # is joined from single-line pieces.
  alert_info(paste(
    "The stabilized weights have no finite variance under the fitted",
    "treatment mechanism: the marginal variance of the exposure,",
    "{marginal_shown}, is at least twice the conditional variance,",
    "{conditional_shown}. Uncapped inverse probability weighting estimates",
    "can be heavy-tailed, so their bias and spread can settle slowly as",
    "{.arg n_boot} grows. Add a positive {.arg truncation_grid} level to cap",
    "the weights."
  ))
  invisible(NULL)
}

#' Fit a working model by weighted least squares
#'
#' @param design The working-model design matrix.
#' @param response The values the model is fitted to.
#' @param weights The observation weights. Defaults to equal weights.
#'
#' @return The coefficient vector, including the intercept where the design
#'   carries one, missing throughout when the fit is not unique.
#' @keywords internal
#' @noRd
eta_msm_coefficients <- function(design, response, weights = 1) {
  weighted <- design * weights
  gram <- crossprod(design, weighted)
  # The normal equations square the condition of the design, so an exposure
  # far from zero relative to its spread, beside an intercept, can leave them
  # numerically singular although the design itself is well conditioned.
  # Those are solved from a QR decomposition of the weighted design instead,
  # and the normal equations are kept where they are well conditioned.
  conditioned <- tryCatch(
    rcond(gram) > 1e-10,
    error = function(condition) FALSE
  )
  if (isTRUE(conditioned)) {
    return(drop(solve(gram, crossprod(weighted, response))))
  }
  # A design whose columns are not linearly independent under the weights has
  # no unique fit, which is reported as missing coefficients for the caller to
  # drop or reject.
  root <- sqrt(rep_len(weights, nrow(design)))
  decomposition <- tryCatch(
    qr(design * root),
    error = function(condition) NULL
  )
  if (is.null(decomposition) || decomposition$rank < ncol(design)) {
    return(rep(NA_real_, ncol(design)))
  }
  drop(qr.coef(decomposition, response * root))
}

# ---- Methods --------------------------------------------------------------

#' Count the truncation levels a result was read over
#'
#' The results tibble holds one row per term and truncation level, so the level
#' count is the row count divided by the term count. Counting the distinct lower
#' bounds instead would read one level for a continuous run, whose lower bound is
#' missing at every level because there is no lower cap on a density ratio.
#'
#' @param results The results tibble.
#' @param n_terms The number of estimand terms.
#'
#' @return A single integer.
#' @keywords internal
#' @noRd
eta_bias_n_levels <- function(results, n_terms) {
  nrow(results) %/% n_terms
}

#' Count the bootstrap draws every reported reading was formed from
#'
#' A draw is dropped per reported row, so the rows of one result can rest on
#' different numbers of draws. The smallest of those numbers is what describes
#' the run, since a larger one would state a count some row did not have.
#'
#' @param x An `eta_bias_result`.
#'
#' @return A single integer.
#' @keywords internal
#' @noRd
eta_bias_n_retained <- function(x) {
  min(lengths(x@boot_estimates))
}

# The reading of a term whose every bootstrap draw was dropped.
eta_no_draw_text <- "no estimate, as every bootstrap draw was dropped"

#' State the span of the bias over several readings
#'
#' A span pairs each end of the bias range with the ratio to the bootstrap
#' standard deviation read at that same row. The two ranges taken on their own
#' need not come from the same rows, since a level with a larger bias can carry
#' a smaller ratio when its spread is wider, so pairing them by row is what
#' keeps each ratio a statement about the bias beside it.
#'
#' @param rows The results rows the span is taken over.
#' @param unit What a row of `rows` is, used to count the rows with no
#'   estimate.
#'
#' @return A single string.
#' @keywords internal
#' @noRd
eta_bias_span <- function(rows, unit = "truncation level", note = TRUE) {
  # which.min() and which.max() pass over a reading with no draw, so the span
  # is taken over the readings that have one, says how many have none, and a
  # term with none at all says so.
  estimated <- is.finite(rows$bias)
  if (!any(estimated)) {
    return(eta_no_draw_text)
  }
  low <- which.min(rows$bias)
  high <- which.max(rows$bias)
  bias <- round(rows$bias[c(low, high)], 3)
  ratio <- round(rows$bias_to_sd[c(low, high)], 2)
  span <- cli::format_inline(
    "{bias[[1]]} ({ratio[[1]]} bootstrap SDs) to {bias[[2]]} ({ratio[[2]]} bootstrap SDs)"
  )
  if (note) {
    span <- paste0(span, eta_missing_note(rows, unit))
  }
  span
}

#' Count the readings of a span that have no estimate
#'
#' @param rows The results rows the span is taken over.
#' @param unit What a row of `rows` is, or `NULL` when the sentence has already
#'   counted the rows and the note refers back to them.
#'
#' @return A clause to append to the span, empty when every reading has an
#'   estimate.
#' @keywords internal
#' @noRd
eta_missing_note <- function(rows, unit = NULL) {
  missing <- sum(!is.finite(rows$bias))
  if (missing == 0) {
    return("")
  }
  if (is.null(unit)) {
    return(cli::format_inline("; no estimate at {missing} of them"))
  }
  total <- nrow(rows)
  cli::format_inline(
    "; no estimate at {missing} of {total} {unit}{cli::qty(total)}{?s}"
  )
}

method(glance, eta_bias_result) <- function(x, ...) {
  results <- x@results
  n_terms <- length(x@truth)
  # @params holds n_boot as supplied, which is a double.
  n_boot <- as.integer(x@params$n_boot)
  columns <- list(
    n = x@n,
    estimator = x@estimator,
    n_boot = n_boot
  )
  # The count retained is a reading about the run rather than an argument to it,
  # so it is reported only where it differs from the count asked for.
  retained <- eta_bias_n_retained(x)
  if (retained < n_boot) {
    columns$n_boot_used <- retained
  }
  # An estimand of more than one term has one truth per term, so no single truth
  # describes the run and the term count stands in its place.
  if (n_terms == 1) {
    columns$truth <- unname(x@truth)
  } else {
    columns$n_terms <- n_terms
  }
  if (nrow(results) == 1) {
    columns$bias <- results$bias
    columns$mc_se <- results$mc_se
    columns$boot_sd <- results$boot_sd
    columns$bias_to_sd <- results$bias_to_sd
  } else {
    # A sweep has one bias per truncation level, so no single bias, and no
    # single Monte Carlo error, spread, or ratio beside it, describe the run.
    columns$n_levels <- eta_bias_n_levels(results, n_terms)
    # A reading with no draw has no bias, so the span is over the readings
    # that have one, and missing when none does.
    estimated <- results$bias[is.finite(results$bias)]
    columns$bias_min <- if (length(estimated) > 0) min(estimated) else NA_real_
    columns$bias_max <- if (length(estimated) > 0) max(estimated) else NA_real_
  }
  tibble::as_tibble(columns)
}

# The heading names the diagnostic in prose; the literature's `ETA.Bias` spelling
# stays on the line that reports the statistic itself.
method(diagnostic_label, eta_bias_result) <- function(x) {
  "ETA bias"
}

method(diagnostic_headline, eta_bias_result) <- function(x) {
  results <- x@results
  n_terms <- length(x@truth)
  n_levels <- eta_bias_n_levels(results, n_terms)
  estimand <- if (n_terms == 1) {
    cli::format_inline("against a truth of {round(unname(x@truth), 3)}")
  } else {
    cli::format_inline("across {n_terms} estimand term{?s}")
  }
  # The rows the headline spans are terms over one level, and readings of
  # terms at levels over several. A sweep of one term counts its levels in the
  # sentence already, so its note on the levels with no estimate refers back
  # to that count.
  span <- eta_bias_span(results, unit = "term", note = n_levels == 1)
  note <- if (n_levels > 1 && n_terms == 1) {
    eta_missing_note(results)
  } else if (n_levels > 1) {
    eta_missing_note(results, "term and truncation-level combination")
  } else {
    ""
  }
  # The bias belongs to an estimator under a truncation rule rather than to the
  # data, so the estimator is named alongside it.
  if (nrow(results) == 1) {
    cli::format_inline(
      "{x@estimator} estimator {estimand}; ETA.Bias {round(results$bias, 3)} (MC SE {round(results$mc_se, 3)}; {round(results$bias_to_sd, 2)} bootstrap SDs) from {x@params$n_boot} bootstrap draw{?s}"
    )
  } else if (n_levels == 1) {
    # More than one row over one truncation level is a range across terms, and
    # naming the one level it was read at would report a sweep that never ran.
    cli::format_inline(
      "{x@estimator} estimator {estimand}; ETA.Bias {span}"
    )
  } else if (!any(is.finite(results$bias))) {
    # A sweep with no estimate at any level has no span to state, and says so
    # once, over the levels it counts.
    cli::format_inline(
      "{x@estimator} estimator {estimand}; ETA.Bias no estimate at any of {n_levels} truncation level{?s}, as every bootstrap draw was dropped"
    )
  } else {
    cli::format_inline(
      "{x@estimator} estimator {estimand}; ETA.Bias {span} over {n_levels} truncation level{?s}{note}"
    )
  }
}

method(print, eta_bias_result) <- function(x, ...) {
  results <- x@results
  n_terms <- length(x@truth)
  n_levels <- eta_bias_n_levels(results, n_terms)

  # A sweep reports the span of the bias over its levels; a single level reports
  # the one bias it read, beside the Monte Carlo error of that reading. Either
  # way the bias is also stated in bootstrap standard deviations, the scale on
  # which its size is judged, since the Monte Carlo error says only how well it
  # was measured. Each end of a span carries the ratio of its own level.
  reading <- function(rows) {
    if (!any(is.finite(rows$bias))) {
      eta_no_draw_text
    } else if (n_levels == 1) {
      cli::format_inline(
        "{round(rows$bias, 3)} (MC SE {round(rows$mc_se, 3)}; {round(rows$bias_to_sd, 2)} bootstrap SDs)"
      )
    } else {
      eta_bias_span(rows)
    }
  }

  # The count asked for stays what the line reports, and a run that lost draws
  # states how many beside it.
  dropped <- x@params$n_boot - eta_bias_n_retained(x)
  dropped_note <- if (dropped > 0) {
    cli::format_inline(" ({dropped} dropped)")
  } else {
    ""
  }

  cat_cli({
    cli::cli_h1("{diagnostic_label(x)}")
    cli::cli_text("Exposure: {.val {x@exposure}} ({x@exposure_type})")
    cli::cli_text("Observations: {x@n}")
    cli::cli_text("Estimator: {x@estimator}")
    cli::cli_text("Bootstrap draws: {x@params$n_boot}{dropped_note}")
    if (n_terms == 1) {
      cli::cli_text("Truth: {round(unname(x@truth), 3)}")
    } else {
      cli::cli_text("Estimand terms: {n_terms}")
    }
    if (n_levels > 1) {
      cli::cli_text("Truncation levels: {n_levels}")
    }
    # Each term is its own estimand with its own truth, so a run of several
    # states each one rather than a span over quantities that are not comparable.
    if (n_terms == 1) {
      cli::cli_text("ETA.Bias: {reading(results)}")
    } else {
      for (term in unique(results$term)) {
        term_reading <- reading(results[results$term == term, ])
        cli::cli_text("ETA.Bias ({term}): {term_reading}")
      }
    }
  })
  invisible(x)
}
