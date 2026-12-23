# Unit tests for the quantile functions (arguments lower.tail and log.p) and for
# one-inflated distributions with vector parameters of the continuous part.
library(testthat)
library(mbbefd)

context("Quantile functions and vector parameters")

p <- c(0, .1, .3, .6, .95, 1)

test_that("lower.tail and log.p in quantile functions", {
  # the four ways to give the same probability must give the same quantile
  qlist <- list(function(...) qoiunif(..., p1 = .1),
                function(...) qoibeta(..., shape1 = 2, shape2 = 3, p1 = .1),
                function(...) qoistpareto(..., a = 2, p1 = .1),
                function(...) qoigbeta(..., shape0 = 2, shape1 = 2, shape2 = 3, p1 = .1),
                function(...) qgbeta(..., shape0 = 2, shape1 = 2, shape2 = 3),
                function(...) qstpareto(..., a = 2),
                function(...) qmbbefd(..., a = -.5, b = 3),
                function(...) qMBBEFD(..., g = 5, b = 3))
  for (q in qlist)
  {
    ref <- q(p)
    expect_true(all(is.finite(ref)))
    expect_equal(q(1 - p, lower.tail = FALSE), ref)
    expect_equal(q(log(p), log.p = TRUE), ref)
    expect_equal(q(log(1 - p), lower.tail = FALSE, log.p = TRUE), ref)
  }
})

test_that("one-inflated quantiles invert the distribution function", {
  x <- c(.1, .4, .8)
  for (lower in c(TRUE, FALSE))
    for (logp in c(TRUE, FALSE))
      expect_equal(qoibeta(poibeta(x, 2, 3, .1, lower.tail = lower, log.p = logp), 2, 3, .1,
                           lower.tail = lower, log.p = logp), x)
  # invalid probabilities
  expect_equal(qoibeta(c(-.1, 1.1, NaN), 2, 3, .1), rep(NaN, 3))
})

test_that("missing values in the MBBEFD quantile functions", {
  # a missing probability or parameter gives NaN and leaves the other values unchanged;
  # b covers the domains b > 1, b < 1 and the special cases b = 1 and gb = 1 (a = Inf)
  prob <- c(NA, .3, NaN, .95, 0)
  for (b in c(3, .5, 1, .2))
    expect_equal(qMBBEFD(prob, 5, b), c(NaN, qMBBEFD(.3, 5, b), NaN, 1, 0))
  expect_equal(qMBBEFD(.3, c(5, NA, 5), c(3, 3, NA)), c(qMBBEFD(.3, 5, 3), NaN, NaN))
  expect_equal(qmbbefd(prob, -.5, 3), c(NaN, qmbbefd(.3, -.5, 3), NaN, 1, 0))
  expect_equal(qmbbefd(prob, Inf, .2), c(NaN, qmbbefd(.3, Inf, .2), NaN, 1, 0))
  expect_equal(qmbbefd(.3, c(-.5, NA, -.5), c(3, 3, NA)), c(qmbbefd(.3, -.5, 3), NaN, NaN))
})

test_that("vector shape parameters are matched with their observation", {
  # total losses, invalid and missing values are mixed with regular values
  x <- c(1, .2, NaN, .4, -.1, .6)
  prob <- c(.99, .2, NaN, .4, -.1, .6)
  s1 <- 1:6
  # one call with vectors must be the same as one call per observation
  same <- function(f, y, ...)
    expect_equal(expect_silent(f(y, s1, 2, .1, ...)), mapply(f, y, s1, 2, .1, MoreArgs = list(...)))
  same(doibeta, x)
  same(doibeta, x, log = TRUE)
  same(poibeta, x)
  same(qoibeta, prob)
  same(ecoibeta, x)
  same(moibeta, c(1, 2, 1, 2, 1, 2))
  expect_equal(doigbeta(x, 2, s1, 2, .1), mapply(doigbeta, x, 2, s1, 2, .1))
  expect_equal(qoigbeta(prob, 2, s1, 2, .1), mapply(qoigbeta, prob, 2, s1, 2, .1))
  # the parameters can be longer than x, or shorter
  expect_equal(doibeta(.5, 1:3, 2, .1), mapply(doibeta, .5, 1:3, 2, .1))
  expect_equal(doibeta(x, 1:2, 2, .1), doibeta(x, rep(1:2, 3), 2, .1))
})

test_that("random generation with vector shape parameters", {
  set.seed(1)
  # alternating means 1/51 and 50/51 for the continuous part
  r <- roibeta(2e4, shape1 = c(1, 50), shape2 = c(50, 1), p1 = .3)
  expect_length(r, 2e4)
  expect_equal(mean(r[c(TRUE, FALSE)]), .3 + .7 / 51, tolerance = .05)
  expect_equal(mean(r[c(FALSE, TRUE)]), .3 + .7 * 50 / 51, tolerance = .01)
})
