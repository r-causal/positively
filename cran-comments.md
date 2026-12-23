## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new release.

## Dependencies

positively imports causalgenerics and requires causalgenerics (>= TODO: fill in
the released version), which provides `detect_exposure_type()`. TODO: confirm
that this causalgenerics version is on CRAN before submitting, and describe its
status here.

## Test environments

TODO: list the win-builder and R-hub results here once they have been run.

## Before submission

TODO: bump the version in DESCRIPTION from 0.0.0.9000 to 0.1.0, to match the
heading in NEWS.md.

TODO: remove the `Remotes` field from DESCRIPTION once causalgenerics is on
CRAN. R CMD check reports it as an unknown field in the incoming feasibility
note until then.
