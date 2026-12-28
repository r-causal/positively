# the n_boot floor message is stable

    Code
      check_eta_bias(data, a, y, x1, n_boot = 1)
    Condition
      Error in `check_eta_bias()`:
      ! `n_boot` must be a single whole number of at least 2.
      x Found 1.

# check_eta_bias() rejects an unsupported covariate type

    Code
      check_eta_bias(data, a, y, c(x1, bad), n_boot = 10)
    Condition
      Error in `check_eta_bias()`:
      ! `.covariates` must select numeric, logical, factor, or character columns.
      x "bad" is of an unsupported type.

# the degenerate bootstrap warning wording is stable

    Code
      res <- withr::with_seed(1, check_eta_bias(data, a, y, x1, estimator = "ipw",
        n_boot = 50))
    Condition
      Warning in `check_eta_bias()`:
      Dropped 2 of 50 bootstrap draws that left an exposure level empty, gave a non-finite estimate, or made the estimator function raise an error.
      i A non-finite estimate arises when a fitted probability is exactly 0 or 1 or when a weight is degenerate.

# the continuous truncation grid messages are stable

    Code
      check_eta_bias(data, a, y, c(x1, x2), truncation_grid = c(0.1, 1.5), n_boot = 10)
    Condition
      Error in `check_eta_bias()`:
      ! `truncation_grid` upper-tail probabilities must lie in `[0, 1)`.
      i An upper-tail probability of 1 would cap every stabilized weight at the smallest one observed.
      x Found 1.5.

---

    Code
      check_eta_bias(data, a, y, c(x1, x2), truncation_grid = numeric(0), n_boot = 10)
    Condition
      Error in `check_eta_bias()`:
      ! `truncation_grid` must contain at least one upper-tail probability.

# the sweep view aborts on a single-run result

    Code
      ggplot2::autoplot(single, type = "sweep")
    Condition
      Error in `autoplot.positively::eta_bias_result`:
      ! The sweep view needs a truncation sweep of more than one level.
      i Rerun `check_eta_bias()` with a `truncation_grid` of multiple lower bounds.

# the single-run print method is stable

    Code
      print(res)
    Output
      
      -- ETA bias --------------------------------------------------------------------
      Exposure: "a" (binary)
      Observations: 300
      Estimator: ipw
      Bootstrap draws: 50
      Truth: 0.623
      ETA.Bias: -0.003 (MC SE 0.022; -0.02 bootstrap SDs)

# the truncation-sweep print method is stable

    Code
      print(res)
    Output
      
      -- ETA bias --------------------------------------------------------------------
      Exposure: "a" (binary)
      Observations: 400
      Estimator: ipw
      Bootstrap draws: 50
      Truth: 1.064
      Truncation levels: 3
      ETA.Bias: 0.239 (0.72 bootstrap SDs) to 0.748 (4.04 bootstrap SDs)

# the input and exposure validation messages are stable

    Code
      check_eta_bias(1:10, a, y, c(x1, x2), n_boot = 10)
    Condition
      Error in `check_eta_bias()`:
      ! `.data` must be a data frame, not a <integer>.

---

    Code
      check_eta_bias(one_level, a, y, c(x1, x2), exposure_type = "categorical",
      n_boot = 10)
    Condition
      Error in `check_eta_bias()`:
      ! `.exposure` must have at least two levels.
      x It has 1 level.

---

    Code
      check_eta_bias(good, a, y, tidyselect::starts_with("zzz"), n_boot = 10)
    Condition
      Error in `check_eta_bias()`:
      ! `.covariates` must select at least one column.

---

    Code
      check_eta_bias(good, a, not_a_column, c(x1, x2), n_boot = 10)
    Condition
      Error in `check_eta_bias()`:
      ! `.outcome` must select a column that exists in `.data`.
      Caused by error in `eval_select_column()`:
      ! Can't select columns that don't exist.
      x Column `not_a_column` doesn't exist.

---

    Code
      check_eta_bias(na_exposure, a, y, c(x1, x2), n_boot = 10)
    Condition
      Error in `check_eta_bias()`:
      ! `.exposure` must not contain missing values.

---

    Code
      check_eta_bias(na_covariate, a, y, c(x1, x2), n_boot = 10)
    Condition
      Error in `check_eta_bias()`:
      ! `.covariates` must not contain missing values.
      x Missing values in "x1".

---

    Code
      check_eta_bias(good, a, y, c(x1, x2), outcome_type = "binary", n_boot = 10)
    Condition
      Error in `check_eta_bias()`:
      ! `.outcome` must contain only 0 and 1 when `outcome_type` is "binary".
      x Found other values, including -0.610598594863679, 1.13292680079015, -1.8162050739754, 1.50564523292254, and 0.370473934516183.

---

    Code
      check_eta_bias(good, a, y, c(a, x1, x2), n_boot = 10)
    Condition
      Error in `check_eta_bias()`:
      ! `.covariates` must not include the exposure or outcome column.
      x "a" is also selected by `.exposure` or `.outcome`.

# the truncation and n_boot validation messages are stable

    Code
      check_eta_bias(data, a, y, c(x1, x2), truncation = 0.05, n_boot = 10)
    Condition
      Error in `check_eta_bias()`:
      ! `truncation` must be a length-two numeric vector `c(lower, upper)`.

---

    Code
      check_eta_bias(data, a, y, c(x1, x2), truncation = c(-0.1, 0.95), n_boot = 10)
    Condition
      Error in `check_eta_bias()`:
      ! `truncation` must lie between 0 and 1.
      x Found -0.1 and 0.95.

---

    Code
      check_eta_bias(data, a, y, c(x1, x2), truncation = c(0.6, 0.4), n_boot = 10)
    Condition
      Error in `check_eta_bias()`:
      ! `truncation` must have its lower bound below its upper bound.
      x Found lower 0.6 and upper 0.4.

---

    Code
      check_eta_bias(data, a, y, c(x1, x2), truncation_grid = c(0.1, 0.6), n_boot = 10)
    Condition
      Error in `check_eta_bias()`:
      ! `truncation_grid` lower bounds must lie in `[0, 0.5)`.
      i The ceiling is `1/k` for an exposure with 2 levels.
      x Found 0.6.

---

    Code
      check_eta_bias(data, a, y, c(x1, x2), truncation_grid = c(0.1, NA), n_boot = 10)
    Condition
      Error in `check_eta_bias()`:
      ! `truncation_grid` must not contain missing values.

---

    Code
      check_eta_bias(data, a, y, c(x1, x2), n_boot = 2.5)
    Condition
      Error in `check_eta_bias()`:
      ! `n_boot` must be a single whole number of at least 2.
      x Found 2.5.

# the ETA bias label and headline are stable

    Code
      diagnostic_label(res)
    Output
      [1] "ETA bias"
    Code
      writeLines(diagnostic_headline(res))
    Output
      ipw estimator against a truth of 0.623; ETA.Bias -0.003 (MC SE 0.022; -0.02 bootstrap SDs) from 50 bootstrap draws

# a three-level exposure without nnet aborts

    Code
      check_eta_bias(data, a, y, c(x1, x2), exposure_type = "categorical", n_boot = 10)
    Condition
      Error in `check_eta_bias()`:
      ! A categorical exposure of more than two levels requires the nnet package.
      i Install nnet to run `check_eta_bias()` on this exposure.

# reference_level rejects an unknown or non-scalar level

    Code
      check_eta_bias(data, a, y, c(x1, x2), exposure_type = "categorical",
      reference_level = "zzz", n_boot = 10)
    Condition
      Error in `check_eta_bias()`:
      ! `reference_level` must be one of the exposure's levels.
      x "zzz" is not among "a", "b", and "c".

---

    Code
      check_eta_bias(data, a, y, c(x1, x2), exposure_type = "categorical",
      reference_level = c("a", "b"), n_boot = 10)
    Condition
      Error in `check_eta_bias()`:
      ! `reference_level` must be a single value.

# the two-sided truncation bound is rejected past two levels

    Code
      check_eta_bias(data, a, y, c(x1, x2), truncation = c(0.05, 0.95), n_boot = 10)
    Condition
      Error in `check_eta_bias()`:
      ! `truncation` bounds a fitted probability from both sides, which describes a two-level exposure only.
      x `.exposure` has 3 levels.
      i Use `truncation_grid` to raise every level from below.

# a multi-term run prints one reading per term

    Code
      print(res)
    Output
      
      -- ETA bias --------------------------------------------------------------------
      Exposure: "a" (categorical)
      Observations: 300
      Estimator: ipw
      Bootstrap draws: 50
      Estimand terms: 2
      ETA.Bias (b - a): 0.093 (MC SE 0.066; 0.2 bootstrap SDs)
      ETA.Bias (c - a): 0.142 (MC SE 0.065; 0.31 bootstrap SDs)

# the continuous print method is stable

    Code
      print(res)
    Output
      
      -- ETA bias --------------------------------------------------------------------
      Exposure: "a" (continuous)
      Observations: 300
      Estimator: ipw
      Bootstrap draws: 30
      Truth: 0.973
      ETA.Bias: 0.037 (MC SE 0.014; 0.49 bootstrap SDs)

# the continuous guard messages are stable

    Code
      check_eta_bias(data, a, y, c(x1, x2), estimator = "aipw", n_boot = 10)
    Condition
      Error in `check_eta_bias()`:
      ! `estimator` "aipw" is not available for a continuous exposure.
      i The augmented estimator's correction is a sum over exposure levels, so it is available only for a binary or categorical exposure.
      i Use "ipw" or "gcomp".

---

    Code
      check_eta_bias(data, a, y, c(x1, x2), truncation = c(0.05, 0.95), n_boot = 10)
    Condition
      Error in `check_eta_bias()`:
      ! `truncation` is a pair of probability bounds, but the weights for a continuous exposure are density ratios, not probabilities.
      i Use `truncation_grid` to cap the stabilized weight at a quantile of its own distribution.

---

    Code
      check_eta_bias(data, a, y, c(x1, x2), reference_level = 0, n_boot = 10)
    Condition
      Error in `check_eta_bias()`:
      ! `reference_level` names the level every contrast is taken against, which a continuous exposure does not have.
      i A continuous estimand is the coefficient set of the working model set by `msm_formula`.

# the undefined-term message is stable

    Code
      fit_eta(data, "ipw", exposure_type = "continuous", msm_formula = ~ log(a),
      n_boot = 5)
    Condition
      Error in `check_eta_bias()`:
      ! `msm_formula` must be defined at every observed exposure.
      x `~log(a)` has no finite value at 100 observed exposure values.

# the undefined draw warning is stable

    Code
      res <- withr::with_seed(1, check_eta_bias(data, a, y, w, estimator = "ipw",
        exposure_type = "continuous", msm_formula = ~ log(a), n_boot = 20))
    Condition
      Warning in `check_eta_bias()`:
      151 of 10000 drawn exposure values fell where a term of the working model is undefined.
      i Those values are left out of the fits, so each estimator targets the projection over the exposures where every term is defined, which is the truth reported.

# a rule that reaches its panel cap says so once

    Code
      rule <- eta_projection_rule(function(values) 0.8 * values, list(mean = 0, sd = 1),
      spec, rel_tol = 1e-08, max_panels = 6L)
    Condition
      Warning:
      The quadrature rule for the continuous truth reached its limit of 6 panels before meeting its tolerance.
      i Its integrals carry an estimated relative error of up to 1, against a tolerance of 1e-08.
      i A working model or outcome model with many jumps in the exposure, such as `cut()` into many cells, needs more panels than the rule allows.

# the G-computation domain warning names where the restriction comes from

    Code
      res <- run(msm_formula = ~ log(a))
    Condition
      Warning in `check_eta_bias()`:
      151 of 10000 drawn exposure values fell where a term of the working model is undefined.
      i The outcome model is defined at those values, so they stay in its refits, and g-computation projects each refit over the quadrature nodes where every term is defined, which is the truth reported.
    Code
      res <- run(outcome_formula = y ~ log(a) + w)
    Condition
      Warning in `check_eta_bias()`:
      151 of 10000 drawn exposure values fell where a term of the outcome model is undefined.
      i Those values are left out of the outcome model refits, and g-computation projects each refit over the quadrature nodes where every term is defined, which is the truth reported.

# a working model that cannot be evaluated on the observed exposure is a classed error

    Code
      fit_eta(data, "ipw", exposure_type = "continuous", msm_formula = ~ factor(a >
        100), n_boot = 2)
    Condition
      Error in `check_eta_bias()`:
      ! `msm_formula` must be a working model of the observed exposure.
      x `~factor(a > 100)` could not be evaluated on it.
      Caused by error in `contrasts<-`:
      ! contrasts can be applied only to factors with 2 or more levels

---

    Code
      fit_eta(data, "ipw", exposure_type = "continuous", msm_formula = ~ a +
        no_such_variable_anywhere, n_boot = 2)
    Condition
      Error in `check_eta_bias()`:
      ! `msm_formula` must be a working model of the observed exposure.
      x `~a + no_such_variable_anywhere` could not be evaluated on it.
      i The working model is a function of the exposure alone, so it reads no other column.
      Caused by error:
      ! object 'no_such_variable_anywhere' not found

# an exposure formula undefined at observed rows is a classed error

    Code
      fit_eta(data, "ipw", exposure_type = "continuous", exposure_formula = a ~ log(
        x1) + x2, n_boot = 2)
    Condition
      Error in `check_eta_bias()`:
      ! `exposure_formula` must be defined at every observed row.
      x `a ~ log(x1) + x2` has no finite fitted value at 106 observed rows.

# an exposure formula must model the bare exposure

    Code
      fit_eta(data, "ipw", exposure_type = "continuous", exposure_formula = log(a +
      10) ~ x1 + x2, n_boot = 2)
    Condition
      Error in `check_eta_bias()`:
      ! `exposure_formula` must have the exposure column itself as its response.
      x Its response is `log(a + 10)`.
      i The treatment model is read as the mechanism the exposure is drawn from, so its response is `a`, unchanged.

---

    Code
      fit_eta(data, "ipw", exposure_type = "continuous", exposure_formula = ~ x1 + x2,
      n_boot = 2)
    Condition
      Error in `check_eta_bias()`:
      ! `exposure_formula` must have the exposure column itself as its response.
      x `~x1 + x2` has no response.
      i The treatment model is read as the mechanism the exposure is drawn from, so its response is `a`, unchanged.

# a working model whose levels follow the values it is given is a classed error

    Code
      fit_eta(data, "ipw", exposure_type = "continuous", msm_formula = ~ relevel(
        factor(a > 0.7), "TRUE"), n_boot = 2)
    Condition
      Error in `check_eta_bias()`:
      ! `msm_formula` must be a model that can be evaluated at any exposure value.
      x `~relevel(factor(a > 0.7), "TRUE")` could not be evaluated at exposure values away from the observed data.
      i A term whose levels follow the values it is given fails where those values reach only one of them; give it fixed levels, as in `factor(a > 0, levels = c(FALSE, TRUE))`.
      Caused by error in `relevel.factor()`:
      ! 'ref' must be an existing level

---

    Code
      fit_eta(data, "gcomp", exposure_type = "continuous", outcome_formula = y ~
        relevel(factor(a > 0.7), "TRUE") + x1 + x2, n_boot = 2)
    Condition
      Error in `check_eta_bias()`:
      ! `outcome_formula` must be a model that can be evaluated at any exposure value.
      x `y ~ relevel(factor(a > 0.7), "TRUE") + x1 + x2` could not be evaluated at exposure values away from the observed data.
      i A term whose levels follow the values it is given fails where those values reach only one of them; give it fixed levels, as in `factor(a > 0, levels = c(FALSE, TRUE))`.
      Caused by error in `relevel.factor()`:
      ! 'ref' must be an existing level

# a treatment model infinite at an observed row is a classed error

    Code
      fit_eta(data, "ipw", exposure_formula = a ~ log(x1) + x2, n_boot = 2)
    Condition
      Error in `check_eta_bias()`:
      ! `exposure_formula` must be defined at every observed row.
      x `a ~ log(x1) + x2` has no finite fitted value at 2 observed rows.

# a sweep prints a term that kept no draw

    Code
      print(res)
    Output
      
      -- ETA bias --------------------------------------------------------------------
      Exposure: "a3" (categorical)
      Observations: 120
      Estimator: ipw
      Bootstrap draws: 2 (2 dropped)
      Estimand terms: 2
      Truncation levels: 2
      ETA.Bias (v - u): -0.082 (-1.53 bootstrap SDs) to -0.082 (-1.53 bootstrap SDs)
      ETA.Bias (w - u): no estimate, as every bootstrap draw was dropped

# an outcome formula undefined at every node is a classed error

    Code
      withr::with_seed(1, check_eta_bias(data, a, yy, x, estimator = "gcomp",
        exposure_type = "continuous", outcome_formula = yy ~ relevel(factor(a > 0),
        "TRUE") + x, n_boot = 2))
    Condition
      Error in `check_eta_bias()`:
      ! `outcome_formula` must be a model that can be evaluated at any exposure value.
      x `yy ~ relevel(factor(a > 0), "TRUE") + x` could not be evaluated at exposure values away from the observed data.
      i A term whose levels follow the values it is given fails where those values reach only one of them; give it fixed levels, as in `factor(a > 0, levels = c(FALSE, TRUE))`.
      Caused by error in `relevel.factor()`:
      ! 'ref' must be an existing level

# a rule stopped at its panel cap says so when it leaves no projection

    Code
      eta_continuous_truth(observed, spec, n, max_panels = 4L)
    Condition
      Warning:
      The quadrature rule for the continuous truth reached its limit of 4 panels before meeting its tolerance.
      i Its integrals carry an estimated relative error of up to 1.5, against a tolerance of 1e-06.
      i A working model or outcome model with many jumps in the exposure, such as `cut()` into many cells, needs more panels than the rule allows.
      Error:
      ! The working model has no projection over the range the exposure is drawn from.
      x Its terms are undefined over too much of that range, or do not vary enough there, for their coefficients to be told apart.
      i The quadrature rule stopped at its limit of 4 panels, which can leave a narrow cell of the working model with no node to fit it.

# the treatment model never reads the outcome

    Code
      fit_eta(data, "ipw", exposure_formula = a ~ y + x1, n_boot = 5)
    Condition
      Error in `check_eta_bias()`:
      ! `exposure_formula` must not read the outcome.
      x `a ~ y + x1` reads `y`.
      i The bootstrap draws the exposure from the treatment model before it draws the outcome, so the model is written in the covariates.

# a formula that reads a row-aligned vector from its environment is a classed error

    Code
      fit_eta(data, "ipw", exposure_formula = a ~ z + x2, n_boot = 2)
    Condition
      Error in `check_eta_bias()`:
      ! `exposure_formula` must read its variables from the columns the model is fitted on.
      x In `a ~ z + x2`, `z` does not line up with the rows of the data: it comes from outside those columns, depends on the order of the rows, or is random.
      i Each bootstrap draw resamples the rows of the data, and values from outside them would not be resampled with them.
      i Add the vector to `.data` as a column, select it in `.covariates`, and refer to it by its column name.

---

    Code
      fit_eta(continuous, "ipw", exposure_type = "continuous", msm_formula = ~ a + w,
      n_boot = 2)
    Condition
      Error in `check_eta_bias()`:
      ! `msm_formula` must read its variables from the columns the model is fitted on.
      x In `~a + w`, `w` does not line up with the rows of the data: it comes from outside those columns, depends on the order of the rows, or is random.
      i Each bootstrap draw resamples the rows of the data, and values from outside them would not be resampled with them.
      i The working model is a function of the exposure alone, so it reads no other column.

# an outcome formula must be a two-sided formula

    Code
      fit_eta(data, "gcomp", outcome_formula = NA_character_, n_boot = 2)
    Condition
      Error in `check_eta_bias()`:
      ! `outcome_formula` must be a two-sided formula, or a string that reads as one.
      x Found a missing string.

---

    Code
      fit_eta(data, "gcomp", outcome_formula = c("y ~ a + x1", "y ~ a"), n_boot = 2)
    Condition
      Error in `check_eta_bias()`:
      ! `outcome_formula` must be a two-sided formula, or a string that reads as one.
      x Found a character vector of length 2.

# a formula that reads values from outside the data is a classed error however it reads them

    Code
      fit_eta(data, "ipw", exposure_formula = a ~ head(zl, 200) + x2, n_boot = 2)
    Condition
      Error in `check_eta_bias()`:
      ! `exposure_formula` must read its variables from the columns the model is fitted on.
      x In `a ~ head(zl, 200) + x2`, `head(zl, 200)` does not line up with the rows of the data: it comes from outside those columns, depends on the order of the rows, or is random.
      i Each bootstrap draw resamples the rows of the data, and values from outside them would not be resampled with them.
      i Add the vector to `.data` as a column, select it in `.covariates`, and refer to it by its column name.

# a formula that cannot be evaluated on the data is a classed error

    Code
      fit_eta(data, "ipw", exposure_formula = a ~ short + x2, n_boot = 2)
    Condition
      Error in `check_eta_bias()`:
      ! `exposure_formula` could not be evaluated on the columns the model is fitted on.
      x Evaluating `a ~ short + x2` on them raised the error below.
      i Add the vector to `.data` as a column, select it in `.covariates`, and refer to it by its column name.
      Caused by error in `model.frame.default()`:
      ! variable lengths differ (found for 'short')

# a working model must be a one-sided formula

    Code
      fit_eta(data, "gcomp", exposure_type = "continuous", msm_formula = c("~ a",
        "~ a"), n_boot = 2)
    Condition
      Error in `check_eta_bias()`:
      ! `msm_formula` must be a one-sided formula, or a string that reads as one.
      x Found a character vector of length 2.
      i The working model's response is the counterfactual mean outcome, which the diagnostic supplies, so it is written as `~ terms`.

# a summary of the exposure taken inside a formula is a classed error

    Code
      fit_eta(binary, "gcomp", outcome_formula = y ~ I(a - mean(a)) + x1 + x2,
      n_boot = 2)
    Condition
      Error in `check_eta_bias()`:
      ! `outcome_formula` must evaluate each row on the values of that row.
      x In `y ~ I(a - mean(a)) + x1 + x2`, `I(a - mean(a))` changes at a row when only the exposure at other rows changes, so it summarizes the exposure over the rows the model is evaluated at.
      i The model is evaluated at exposure values the data never held, where a summary such as `mean()` or `median()` of the exposure would be taken over those values rather than over the observed exposure.
      i Compute the summary once and use it as a constant, as in `center <- mean(a)` with `I(a - center)`, or use a term that holds it fixed, such as `scale()`, `poly()`, or `splines::ns()`.

---

    Code
      fit_eta(continuous, "gcomp", exposure_type = "continuous", msm_formula = ~ a +
        I(a > median(a)), n_boot = 2)
    Condition
      Error in `check_eta_bias()`:
      ! `msm_formula` must evaluate each row on the values of that row.
      x In `~a + I(a > median(a))`, `I(a > median(a))` changes at a row when only the exposure at other rows changes, so it summarizes the exposure over the rows the model is evaluated at.
      i The model is evaluated at exposure values the data never held, where a summary such as `mean()` or `median()` of the exposure would be taken over those values rather than over the observed exposure.
      i Compute the summary once and use it as a constant, as in `center <- mean(a)` with `I(a - center)`, or use a term that holds it fixed, such as `scale()`, `poly()`, or `splines::ns()`.

# a formula that fails at every other set of exposure values is a classed error

    Code
      fit_eta(continuous, "gcomp", exposure_type = "continuous", msm_formula = ~
        only_observed(a), n_boot = 2)
    Condition
      Error in `check_eta_bias()`:
      ! `msm_formula` must be a model that can be evaluated at any exposure value.
      x `~only_observed(a)` could not be evaluated on any set of exposure values other than the observed ones.
      i A term computed from the exposure values it is given, such as `cut()` at quantiles of the exposure, fails where those values are fewer or repeated; compute such breaks once on the observed exposure and pass them as constants.
      Caused by error in `only_observed()`:
      ! these are not the observed exposure values

# a counterfactual level where the outcome formula fails is a classed error

    Code
      fit_eta(data, "gcomp", outcome_formula = y ~ relevel(factor(a > 10), "TRUE") +
        x1 + x2, n_boot = 2)
    Condition
      Error in `check_eta_bias()`:
      ! `outcome_formula` must be a model that can be evaluated at any exposure value.
      x `y ~ relevel(factor(a > 10), "TRUE") + x1 + x2` could not be evaluated at exposure values away from the observed data.
      i A term whose levels follow the values it is given fails where those values reach only one of them; give it fixed levels, as in `factor(a > 0, levels = c(FALSE, TRUE))`.
      Caused by error in `relevel.factor()`:
      ! 'ref' must be an existing level

# a summary of a covariate is a classed error where the outcome model is read on other rows

    Code
      run(y ~ a * I(x1 - mean(x1)) + x2)
    Condition
      Error in `check_eta_bias()`:
      ! `outcome_formula` must evaluate each row on the values of that row.
      x In `y ~ a * I(x1 - mean(x1)) + x2`, `I(x1 - mean(x1))` changes at a row when only other rows change, so it summarizes a column over the rows the model is evaluated at.
      i The outcome model of a continuous exposure is evaluated on the distinct rows of each resample, rows other than those it was fitted on. A summary such as `mean()` or `median()` of a covariate would be taken over those rows rather than over the rows the model was fitted on.
      i Compute the summary once and use it as a constant, as in `center <- mean(x)` with `I(x - center)`, or use a term that holds it fixed, such as `scale()`, `poly()`, or `splines::ns()`.

# a summary of the exposure's count in a working model is a classed error

    Code
      run(~ I(a / length(a)))
    Condition
      Error in `check_eta_bias()`:
      ! `msm_formula` must evaluate each row on the values of that row.
      x In `~I(a/length(a))`, `I(a/length(a))` changes at a value when only the number of values changes, so it summarizes the exposure over the values the model is evaluated at.
      i The working model is evaluated at a different number of exposure values than there are observed rows. A summary such as `length()` or `sum()` of the exposure would be taken over those values rather than over the observed exposure.
      i Compute the summary once and use it as a constant, as in `n_obs <- length(a)` with `I(a / n_obs)`.

# a formula that cannot be evaluated on part of the rows is a classed error

    Code
      fit_eta(continuous, "gcomp", exposure_type = "continuous", outcome_formula = y ~
        a + every_row(x1) + x2, n_boot = 2)
    Condition
      Error in `check_eta_bias()`:
      ! `outcome_formula` must be a model that can be evaluated on part of the rows.
      x `y ~ a + every_row(x1) + x2` could not be evaluated on either half of the rows.
      i The outcome model of a continuous exposure is evaluated on the distinct rows of each resample, rows other than those it was fitted on.
      Caused by error in `every_row()`:
      ! needs every one of the 200 rows

# an outcome model with no residual degrees of freedom is a classed error

    Code
      fit_eta(data, "gcomp", outcome_formula = y ~ a + cut(x1, breaks) + x2, n_boot = 2)
    Condition
      Error in `check_eta_bias()`:
      ! The outcome model must leave residual degrees of freedom.
      x `y ~ a + cut(x1, breaks) + x2` has as many free coefficients as the 200 observed rows, so it reproduces every observed outcome and leaves no outcome variation for the bootstrap outcomes to be drawn with.
      i Fit an outcome model with fewer coefficients than rows.

# a formula that fails on the columns keeps its own error

    Code
      fit_eta(data, "ipw", exposure_formula = a ~ poly(x1, 400) + x2, n_boot = 2)
    Condition
      Error in `check_eta_bias()`:
      ! `exposure_formula` could not be evaluated on the columns the model is fitted on.
      x Evaluating `a ~ poly(x1, 400) + x2` on them raised the error below.
      Caused by error in `poly()`:
      ! 'degree' must be less than number of unique points

---

    Code
      fit_eta(continuous, "gcomp", exposure_type = "continuous", msm_formula = ~
        relevel(factor(a > 0), "nope"), n_boot = 2)
    Condition
      Error in `check_eta_bias()`:
      ! `msm_formula` must be a working model of the observed exposure.
      x `~relevel(factor(a > 0), "nope")` could not be evaluated on it.
      Caused by error in `relevel.factor()`:
      ! 'ref' must be an existing level

# a formula that fails only on reordered rows is named as a whole

    Code
      fit_eta(data, "ipw", exposure_formula = a ~ in_order(x1) + x2, n_boot = 2)
    Condition
      Error in `check_eta_bias()`:
      ! `exposure_formula` must read its variables from the columns the model is fitted on.
      x `a ~ in_order(x1) + x2` could be evaluated on the rows of the data in order but not on the same rows reordered, so it reads values from outside those columns or from the order of the rows.
      i Each bootstrap draw resamples the rows of the data, and values from outside them would not be resampled with them.
      i Add the vector to `.data` as a column, select it in `.covariates`, and refer to it by its column name.
      Caused by error in `in_order()`:
      ! the rows are out of order

# an outcome formula undefined at observed exposures is a classed error

    Code
      fit_eta(data, "ipw", exposure_type = "continuous", outcome_formula = y ~ log(a) +
        x1 + x2, n_boot = 5)
    Condition
      Error in `check_eta_bias()`:
      ! `outcome_formula` must be defined at every observed row.
      x `y ~ log(a) + x1 + x2` has no finite prediction at 100 observed rows.

# a working-model term constant over the observed exposure is a classed error

    Code
      fit_eta(data, "gcomp", exposure_type = "continuous", msm_formula = ~ I(a > 100),
      n_boot = 5)
    Condition
      Error in `check_eta_bias()`:
      ! `msm_formula` must have linearly independent terms over the observed exposure.
      x `~I(a > 100)` has 2 columns but rank 1 there.

# a working model with no projection over the drawn range is a classed error

    Code
      withr::with_seed(1, check_eta_bias(data, a, y, w, estimator = "gcomp",
        exposure_type = "continuous", msm_formula = ~ I(a > 10), n_boot = 5))
    Condition
      Error in `check_eta_bias()`:
      ! The working model has no projection over the range the exposure is drawn from.
      x Its terms are undefined over too much of that range, or do not vary enough there, for their coefficients to be told apart.

# the infinite weight variance note is stable

    Code
      res <- fit_eta(data, "ipw", exposure_type = "continuous", n_boot = 5)
    Message
      i The stabilized weights have no finite variance under the fitted treatment mechanism: the marginal variance of the exposure, 3.05, is at least twice the conditional variance, 1.13. Uncapped inverse probability weighting estimates can be heavy-tailed, so their bias and spread can settle slowly as `n_boot` grows. Add a positive `truncation_grid` level to cap the weights.

# the function-estimator argument messages are stable

    Code
      check_eta_bias(data, a, y, c(x1, x2), estimator = list(estimate), n_boot = 10)
    Condition
      Error in `check_eta_bias()`:
      ! `estimator` must be the name of a built-in estimator, a function, or a length-one list whose name labels the function it holds.
      i The built-in estimators are "ipw", "gcomp", and "aipw".
      i A bare function is labeled "custom".
      x Found a <list>.

---

    Code
      check_eta_bias(data, a, y, c(x1, x2), estimator = estimate, truncation = c(0.05,
        0.95), n_boot = 10)
    Condition
      Error in `check_eta_bias()`:
      ! `truncation` bounds a fitted nuisance model, which an estimator of your own never receives.
      x `estimator` is the function labeled "custom".
      i Truncate inside the function, or diagnose a built-in estimator to sweep the bound.

---

    Code
      check_eta_bias(data, a, y, c(x1, x2), estimator = estimate, truncation_grid = c(
        0, 0.05), n_boot = 10)
    Condition
      Error in `check_eta_bias()`:
      ! `truncation_grid` bounds a fitted nuisance model, which an estimator of your own never receives.
      x `estimator` is the function labeled "custom".
      i Truncate inside the function, or diagnose a built-in estimator to sweep the bound.

# the estimator return messages are stable

    Code
      check_eta_bias(data, a, y, c(x1, x2), estimator = function(.data) c(0.25, 0.5),
      n_boot = 10)
    Condition
      Error in `check_eta_bias()`:
      ! The `estimator` function must return 1 numeric value, one per estimand term.
      x It returned 2 values of type <numeric>.
      i The estimand term is "1 - 0".

---

    Code
      check_eta_bias(data, a, y, c(x1, x2), estimator = function(.data) c(zzz = 0.25),
      n_boot = 10)
    Condition
      Error in `check_eta_bias()`:
      ! The `estimator` function's return must be named by the estimand term or not named at all.
      x It returned "zzz".
      i The estimand term is "1 - 0".
      i An unnamed return is read in term order.

---

    Code
      check_eta_bias(data, a, y, c(x1, x2), estimator = function(.data) stop(
        "no estimate here"), n_boot = 5)
    Condition
      Error in `check_eta_bias()`:
      ! Every bootstrap draw was dropped, leaving no estimate to compare against the truth.
      i A draw is dropped when it leaves an exposure level empty, when its estimate is not finite, or when an estimator supplied as a function raises an error on it.
      i A non-finite estimate arises when a fitted probability is exactly 0 or 1, or when a weight is degenerate.

# the custom estimator print method is stable

    Code
      print(res)
    Output
      
      -- ETA bias --------------------------------------------------------------------
      Exposure: "a" (binary)
      Observations: 120
      Estimator: cbps
      Bootstrap draws: 10
      Truth: 0.581
      ETA.Bias: -0.331 (MC SE 0; -Inf bootstrap SDs)

