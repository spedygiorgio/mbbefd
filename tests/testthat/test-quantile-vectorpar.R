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
  # NA gives NA and NaN gives NaN, as in base R, and they leave the other values unchanged;
  # b covers the domains b > 1, b < 1 and the special cases b = 1 and gb = 1 (a = Inf)
  prob <- c(NA, .3, NaN, .95, 0)
  for (b in c(3, .5, 1, .2))
    expect_equal(qMBBEFD(prob, 5, b), c(NA, qMBBEFD(.3, 5, b), NaN, 1, 0))
  expect_equal(qMBBEFD(.3, c(5, NA, 5), c(3, 3, NA)), c(qMBBEFD(.3, 5, 3), NA, NA))
  expect_equal(qmbbefd(prob, -.5, 3), c(NA, qmbbefd(.3, -.5, 3), NaN, 1, 0))
  expect_equal(qmbbefd(prob, Inf, .2), c(NA, qmbbefd(.3, Inf, .2), NaN, 1, 0))
  expect_equal(qmbbefd(.3, c(-.5, NA, -.5), c(3, 3, NA)), c(qmbbefd(.3, -.5, 3), NA, NA))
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

test_that("vector shape parameter of the shifted truncated Pareto distribution", {
  # a = 1 is a special case of the exposure curve and of the mean
  x <- c(1, .2, NaN, .4, -.1, .6)
  prob <- c(.99, .2, NaN, .4, -.1, .6)
  a <- c(.5, 1, 2, 1, 3, 4)
  same <- function(f, y, ...)
    expect_equal(expect_silent(f(y, a, .1, ...)), mapply(f, y, a, .1, MoreArgs = list(...)))
  same(doistpareto, x)
  same(doistpareto, x, log = TRUE)
  same(poistpareto, x)
  same(qoistpareto, prob)
  same(ecoistpareto, x)
  expect_equal(moistpareto(1, a, .1), mapply(moistpareto, 1, a, .1))
  # several p1 with a scalar a
  expect_equal(moistpareto(1, 2, c(.1, .2)), mapply(moistpareto, 1, 2, c(.1, .2)))
  # an invalid a gives NaN, a missing a gives NA, and they leave the other values unchanged
  bad <- c(2, -1, NA, 0)
  expect_equal(poistpareto(.2, bad, .1), c(poistpareto(.2, 2, .1), NaN, NA, NaN))
  expect_equal(doistpareto(.2, bad, .1), c(doistpareto(.2, 2, .1), NaN, NA, NaN))
  expect_equal(qoistpareto(.2, bad, .1), c(qoistpareto(.2, 2, .1), NaN, NA, NaN))
  expect_equal(moistpareto(1, bad, .1), c(moistpareto(1, 2, .1), NaN, NA, NaN))
  # closed forms against numerical integration of the survival function
  surv <- function(t, s) 1 - poistpareto(t, s, .1)
  for (s in c(.5, 1, 3))
  {
    mu <- integrate(surv, 0, 1, s = s)$value
    expect_equal(moistpareto(1, s, .1), mu, tolerance = 1e-6)
    expect_equal(ecoistpareto(.4, s, .1), integrate(surv, 0, .4, s = s)$value / mu, tolerance = 1e-6)
  }
})

test_that("random generation with a vector shape of the shifted truncated Pareto", {
  set.seed(1)
  r <- roistpareto(2e4, a = c(1, 20), p1 = .3)
  expect_length(r, 2e4)
  expect_equal(mean(r[c(TRUE, FALSE)]), moistpareto(1, 1, .3), tolerance = .02)
  expect_equal(mean(r[c(FALSE, TRUE)]), moistpareto(1, 20, .3), tolerance = .02)
})

test_that("missing values in the other MBBEFD functions", {
  # a missing value or parameter gives NA (NaN if it is NaN) and leaves the other
  # elements unchanged, in the regular domain and in the special and degenerate cases
  check <- function(f, x, par1, b, ...)
  {
    i <- c(1, 3)
    full <- f(x[i], par1, b, ...)
    expect_false(anyNA(full))
    for (na in list(NA_real_, NaN))
    {
      expect_identical(f(c(x[1], na, x[3]), par1, b, ...), c(full[1], na, full[2]))
      expect_identical(f(x[i[c(1, 1, 2)]], c(par1, na, par1), b, ...), c(full[1], na, full[2]))
      expect_identical(f(x[i[c(1, 1, 2)]], par1, c(b, na, b), ...), c(full[1], na, full[2]))
      expect_identical(f(na, par1, b, ...), na)
    }
  }
  # (g, b): general cases, b = 1, gb = 1, g = 1, b = 0
  for (par in list(c(20, 5), c(5, 0.1), c(5, 0.5), c(5, 1), c(5, 0.2), c(1, 3), c(5, 0)))
  {
    for (f in list(dMBBEFD, pMBBEFD, ecMBBEFD))
      check(f, c(0.2, 0.5, 1), par[1], par[2])
    check(dMBBEFD, c(0.2, 0.5, 1), par[1], par[2], log = TRUE)
    check(pMBBEFD, c(0.2, 0.5, 1), par[1], par[2], lower.tail = FALSE, log.p = TRUE)
    check(mMBBEFD, c(1, 2, 2), par[1], par[2])
    expect_identical(is.na(tlMBBEFD(c(par[1], NA, par[1]), par[2])), c(FALSE, TRUE, FALSE))
    expect_identical(is.na(tlMBBEFD(par[1], c(par[2], NA, par[2]))), c(FALSE, TRUE, FALSE))
  }
  # (a, b): general cases, a = Inf, b = 1, a = 0, b = 0
  for (par in list(c(0.5, 0.2), c(-0.5, 5), c(-2, 0.5), c(Inf, 0.2), c(0.5, 1), c(0, 0.5), c(0.5, 0)))
  {
    for (f in list(dmbbefd, pmbbefd, ecmbbefd))
      check(f, c(0.2, 0.5, 1), par[1], par[2])
    check(dmbbefd, c(0.2, 0.5, 1), par[1], par[2], log = TRUE)
    check(pmbbefd, c(0.2, 0.5, 1), par[1], par[2], lower.tail = FALSE, log.p = TRUE)
    check(mmbbefd, c(1, 2, 2), par[1], par[2])
    expect_identical(is.na(tlmbbefd(c(par[1], NA, par[1]), par[2])), c(FALSE, TRUE, FALSE))
    expect_identical(is.na(tlmbbefd(par[1], c(par[2], NA, par[2]))), c(FALSE, TRUE, FALSE))
  }
})

test_that("NA and NaN are treated as in base R in all the families", {
  # same pattern as dexp(), pexp(), qexp(): NA stays NA, NaN stays NaN
  x <- c(.25, NA, .5, NaN, .75)
  pattern <- function(y)
    ifelse(is.nan(y), "NaN", ifelse(is.na(y), "NA", "value"))
  expect_identical(pattern(dexp(x)), c("value", "NA", "value", "NaN", "value"))
  par <- list(oiunif = list(p1 = .3), oibeta = list(2, 3, p1 = .3), oistpareto = list(2, p1 = .3),
              oigbeta = list(2, 2, 3, p1 = .3), gbeta = list(2, 2, 3), stpareto = list(2),
              MBBEFD = list(5, 3), mbbefd = list(-.5, 3))
  for (fam in names(par))
  {
    for (type in c("d", "p", "q", "ec", "m"))
    {
      # only the mean is implemented for the shifted truncated Pareto
      y <- if (type == "m") c(1, NA, 1, NaN, 1) else x
      f <- function(y, ...) do.call(paste0(type, fam), c(list(y), par[[fam]], list(...)))
      res <- f(y)
      expect_identical(pattern(res), pattern(y), info = paste0(type, fam))
      expect_equal(res[c(1, 3, 5)], f(y[c(1, 3, 5)]), info = paste0(type, fam))
      # NA alone is a logical vector
      expect_identical(pattern(f(NA)), "NA", info = paste0(type, fam))
      if (type == "d")
        expect_identical(pattern(f(y, log = TRUE)), pattern(y), info = paste0(type, fam))
      if (type == "p")
        expect_identical(pattern(f(y, lower.tail = FALSE, log.p = TRUE)), pattern(y), info = paste0(type, fam))
      if (type == "q")
        expect_identical(pattern(f(log(y), lower.tail = FALSE, log.p = TRUE)), pattern(y), info = paste0(type, fam))
    }
  }
  # parameters
  p1 <- c(.3, NA, NaN, 2)
  expect_identical(pattern(doibeta(.5, 2, 3, p1)), c("value", "NA", "NaN", "NaN"))
  expect_identical(pattern(tloibeta(2, 3, p1)), c("value", "NA", "NaN", "NaN"))
  expect_identical(pattern(pgbeta(.5, c(2, NA, NaN, -1), 2, 3)), c("value", "NA", "NaN", "NaN"))
  # the random generators give NaN for missing parameters, as rexp()
  expect_identical(pattern(rstpareto(3, c(2, NA, NaN))), c("value", "NaN", "NaN"))
  expect_identical(pattern(rgbeta(3, c(2, NA, NaN), 2, 3)), c("value", "NaN", "NaN"))
})

test_that("random generation of one-inflated distributions with invalid or missing p1", {
  # an invalid or missing p1 gives NaN and does not change the other elements:
  # some of them used to be 0
  n <- 3000
  gen <- list(function(p1) roiunif(n, p1), function(p1) roibeta(n, 2, 3, p1),
              function(p1) roistpareto(n, 2, p1), function(p1) roigbeta(n, 2, 2, 3, p1))
  for (r in gen)
    for (bad in c(NA, NaN, 2))
    {
      set.seed(1)
      y <- expect_silent(r(c(.3, bad, .6)))
      expect_identical(is.nan(y), rep(c(FALSE, TRUE, FALSE), n / 3))
      expect_true(all(y[!is.nan(y)] > 0))
      expect_equal(mean(y[c(TRUE, FALSE, FALSE)] == 1), .3, tolerance = .15)
      expect_equal(mean(y[c(FALSE, FALSE, TRUE)] == 1), .6, tolerance = .15)
    }
})
