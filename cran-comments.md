## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission. The note is the incoming feasibility check's
  "New submission".

## Dependencies

positively imports causalgenerics and requires causalgenerics (>= 0.2.0),
which is on CRAN. It is the first release of causalgenerics that exports
`detect_exposure_type()`, which positively uses to classify exposures.

propensity is suggested, with propensity (>= 0.1.0). One test compares
positively's stabilized weights for a continuous exposure with those of
propensity 0.2.0, which is on CRAN, and skips under earlier versions.

## Test environments

TODO: list the win-builder and R-hub results here once they have been run.
