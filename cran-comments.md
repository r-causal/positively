## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission. The one note is the "New submission" note from
  the incoming feasibility check.

## Dependencies

positively imports causalgenerics (>= 0.2.0), which is on CRAN. Version 0.2.0
is the first to export `detect_exposure_type()`, the function positively uses
to classify exposures.

positively suggests propensity (>= 0.1.0). One test compares
positively's stabilized weights for a continuous exposure with those of
propensity 0.2.0, which is on CRAN, and skips under earlier versions.

## Test environments

TODO: list the win-builder and R-hub results here once they have been run.
