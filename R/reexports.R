# Re-export the broom-ecosystem generics so that tidy() and glance() are
# available with `library(positively)` alone, without qualifying them as
# `generics::tidy()`. positively registers S7 methods on both generics for its
# result classes. The positivity_check container has neither by design: its
# children carry their own, reached with `x$port` and the like.

#' @importFrom generics tidy
#' @export
generics::tidy

#' @importFrom generics glance
#' @export
generics::glance

#' @importFrom ggplot2 autoplot
#' @export
ggplot2::autoplot
