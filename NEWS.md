# positively 0.1.0

* Initial CRAN release.

positively provides diagnostics for positivity violations and extrapolation in
causal inference, covering binary, categorical, and continuous exposures as
well as time-varying treatments.

* `check_positivity()` detects the exposure type, or uses the one declared in
  `exposure_type`, runs the diagnostics appropriate to that type, and returns a
  `positivity_check()` container. It runs `check_edp()` and `check_port()` for
  every type, `check_extrapolation()` for binary exposures, and
  `check_hat_values()` and `check_hdr()` for continuous exposures.
  `check_eta_bias()` needs an outcome and `check_density_ratios()` needs
  density ratios you supply, so you call them separately. `sniff_violations()` collects the
  findings from a set of diagnostics into one table.

* Point-treatment diagnostics:

  * `check_edp()` computes effective data points (Ring and Schomaker, 2026).
  * `check_port()` identifies subgroups with limited exposure support using
    positivity regression trees (Danelian et al., 2023).
  * `check_hat_values()` computes hat values for continuous exposures (Moodie
    and Schulz, 2025).
  * `check_hdr()` computes the highest density region non-overlap ratio for
    continuous exposures (Bao and Schomaker, 2025). `hdr_density_normal()` is
    the default conditional-density estimator, and `new_hdr_density()`
    constructs others.
  * `check_extrapolation()` diagnoses extrapolation for binary exposures with
    Gower distances and convex hull membership (King and Zeng, 2006).
  * `check_eta_bias()` estimates the bias of a chosen estimator under the
    fitted treatment and outcome models with the parametric bootstrap
    (Petersen et al., 2012).
  * `check_density_ratios()` summarizes density ratios supplied as a numeric
    vector, a matrix with one column per time point, a fitted lmtp model, or
    a weight vector from the propensity package.

* Time-varying diagnostics: `check_port_seq()` applies the sequential
  positivity regression tree (Chatton et al., 2025), and `check_hdr_seq()`
  computes the highest density region non-overlap ratio at each time point.

* Every diagnostic returns a result object with `tidy()`, `glance()`,
  `summary()`, and `print()` methods, and an `autoplot()` method that draws a
  ggplot2 plot. `pull_plot_data()` returns the data behind each plot.

* `pos_violations` and `pos_violations_long` are simulated datasets with known
  positivity violations.

* `positivity_diagnostic()` is the parent class for developers who build new
  diagnostics.
