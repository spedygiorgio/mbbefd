# Unit tests for the fast maximum likelihood fit of the MBBEFD distribution
# (fitDR.fastmle()). The constrained procedure is the reference: fitDR() uses it
# when an optimizer option, such as control$maxit, is given.
library(testthat)
library(mbbefd)

context("Fast fit of the MBBEFD distribution")

constrained <- function(x, dist)
  suppressWarnings(fitDR(x, dist, control = list(maxit = 100L)))

test_that("the fast -LL/n agrees with LLfunc()", {
  set.seed(1)
  x <- c(rMBBEFD(200, 5, 3), 0, 1)
  nll <- mbbefd:::fitDR.nll.MBBEFD(x)
  # general case on each side of b = 1 and gb = 1, then the two special cases
  for (th in list(c(5, 3), c(5, .1), c(5, .6), c(3, 1), c(4, .25)))
    expect_equal(nll(c(log(th[1] - 1), log(th[2]))),
                 -mbbefd:::LLfunc(x, th, "MBBEFD") / length(x))
})

test_that("the fast fit gives the same result as the constrained fits", {
  # one sample per domain (b > 1; b < 1, gb < 1; b < 1, gb > 1) and b = 1
  set.seed(2)
  for (th in list(c(5, 3), c(10, .05), c(5, .6), c(5, 1)))
  {
    x <- rMBBEFD(500, th[1], th[2])
    for (dist in c("MBBEFD", "mbbefd"))
    {
      expect_false(is.null(mbbefd:::fitDR.fastmle(x, dist, "default", list(trace = 0))))
      f <- fitDR(x, dist)
      ref <- constrained(x, dist)
      expect_identical(names(f), names(ref))
      expect_s3_class(f, c("fitDR", "fitdist"), exact = TRUE)
      expect_gt(f$loglik, ref$loglik - 1e-6)
      expect_equal(f$estimate, ref$estimate, tolerance = 1e-3)
      expect_equal(f$sd, ref$sd, tolerance = 1e-2)
    }
  }
})

test_that("degenerate data are left to the constrained fits", {
  # a single value below 1: the likelihood has no interior maximum
  expect_null(mbbefd:::fitDR.fastmle(c(.5, .5, 1), "MBBEFD", "default", list(trace = 0)))
  expect_null(mbbefd:::fitDR.fastmle(c(1, 1, 1), "mbbefd", "default", list(trace = 0)))
})
