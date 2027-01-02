# File overview: generic functions for one-inflated distributions on [0,1].
# A one-inflated distribution mixes a total loss with probability p1 (X = 1)
# and a continuous distribution on [0,1) with probability 1 - p1:
#   F(x) = (1 - p1) F0(x) + p1 * 1(x >= 1).
# Each function takes the corresponding function of the continuous part
# (dfun, pfun, qfun, rfun, ecfun, mfun) and passes its parameters through "...".
# All functions are vectorized in x, p1 and the parameters of the continuous part
# (recycled to a common length), and return NaN for invalid p1 (outside [0,1]).

# Missing values are treated as in base R (e.g. dexp()) by the d, p, q, ec, m and
# tl functions of the package: NA in an argument gives NA, NaN gives NaN (NA if
# another argument is NA). The random generators give NaN, as rexp().
# is_na_only() finds the elements where at least one argument is NA but not NaN
# (the arguments must have the same length).
is_na_only <- function(...)
  Reduce(`|`, lapply(list(...), function(z) is.na(z) & !is.nan(z)))
# c(NA) alone is a logical vector: it is accepted as data, as in base R
is_numeric_or_na <- function(z)
  is.numeric(z) || (is.logical(z) && all(is.na(z)))

# Parameters of the continuous part, passed through "...": as in the d, p, q, r
# functions of base R, a numeric parameter with several values is recycled along
# the observations. recycle_dots() recycles these parameters to length m and
# subset_dots() keeps the values of the selected observations (id), so that each
# observation is used with its own parameters. Scalar and non-numeric arguments
# are passed unchanged.
isvecpar <- function(z)
  is.numeric(z) && length(z) > 1
recycle_dots <- function(dots, m)
  lapply(dots, function(z) if (isvecpar(z)) rep_len(z, length.out = m) else z)
subset_dots <- function(dots, id)
  lapply(dots, function(z) if (isvecpar(z)) z[id] else z)
# length of the longest numeric parameter (1 if there is none)
maxlen_dots <- function(dots)
  max(1, lengths(dots[vapply(dots, is.numeric, logical(1))]))

#d, p, q, r function for one-inflated distribution


# "Density": (1 - p1) f0(x) for 0 <= x < 1, p1 at x = 1 (the point mass,
# as needed by the likelihood), 0 outside [0,1].
doifun <- function(x, dfun, p1, log = FALSE, ...)
{
  #sanity check
  stopifnot(is.numeric(p1))

  if (min(length(p1), length(x)) <= 0)
    return(numeric(0))

  dots <- list(...)
  m <- max(length(p1), length(x), maxlen_dots(dots))
  dots <- recycle_dots(dots, m)
  p1 <- rep_len(p1, length.out = m)
  x <- rep_len(x, length.out = m)

  na <- is_na_only(x, p1)
  res <- rep(NaN, m)

  #x == 1
  idmain <- x == 1 & p1 >= 0 & p1 <= 1 & !is.na(x) & !is.na(p1)
  if (!log)
  {
    res[idmain] <- p1[idmain]
  } else
    res[idmain] <- log(p1[idmain])
  # x not in [0,1]
  idmain <- (x > 1 | x < 0) & p1 >= 0 & p1 <= 1 & !is.na(x) & !is.na(p1)
  if (!log)
  {
    res[idmain] <- 0
  } else
    res[idmain] <- -Inf
  # x in [0,1)
  idmain <- 0 <= x & x < 1 & p1 >= 0 & p1 <= 1 & !is.na(x) & !is.na(p1)
  f0 <- do.call(dfun, c(list(x[idmain], log = log), subset_dots(dots, idmain)))
  if (!log)
  {
    res[idmain] <- f0 * (1 - p1[idmain])
  } else
    res[idmain] <- f0 + log(1 - p1[idmain])
  res[na] <- NA
  res
}

# Distribution function (1 - p1) F0(q) + p1 1(q >= 1).
poifun <- function(q, pfun, p1, lower.tail = TRUE, log.p = FALSE, ...)
{
  #sanity check
  stopifnot(is.numeric(p1))

  if (min(length(p1), length(q)) <= 0)
    return(numeric(0))

  dots <- list(...)
  m <- max(length(p1), length(q), maxlen_dots(dots))
  dots <- recycle_dots(dots, m)
  p1 <- rep_len(p1, length.out = m)
  q <- rep_len(q, length.out = m)

  na <- is_na_only(q, p1)
  res <- rep(NaN, m)

  idmain <- p1 >= 0 & p1 <= 1 & !is.nan(q) & !is.na(p1)
  F0 <- do.call(pfun, c(list(q[idmain], lower.tail = TRUE, log.p = FALSE), subset_dots(dots, idmain)))
  res[idmain] <- F0 * (1 - p1[idmain]) + p1[idmain] * (q[idmain] >= 1)

  if (!lower.tail)
    res <- 1 - res
  if (log.p)
    res <- log(res)
  res[na] <- NA
  res
}


# Quantile function: for p < 1 - p1 it is the quantile of the continuous part at
# level p / (1 - p1); for p >= 1 - p1 it is 1 (total loss).
qoifun <- function(p, qfun, p1, lower.tail = TRUE, log.p = FALSE, ...)
{
  #sanity check
  stopifnot(is.numeric(p1))

  if (min(length(p1), length(p)) <= 0)
    return(numeric(0))

  dots <- list(...)
  m <- max(length(p1), length(p), maxlen_dots(dots))
  dots <- recycle_dots(dots, m)
  p1 <- rep_len(p1, length.out = m)
  p <- rep_len(p, length.out = m)

  #back to lower tail probabilities: first undo the log, then the upper tail
  if (log.p)
    p <- exp(p)
  if (!lower.tail)
    p <- 1 - p

  na <- is_na_only(p, p1)
  res <- rep(NaN, m)

  idmain <- p1 >= 0 & p1 < 1 & p >= 0 & p < 1 - p1 & !is.na(p) & !is.na(p1)
  p0 <- p[idmain] / (1 - p1[idmain]) #level for the continuous part
  res[idmain] <- do.call(qfun, c(list(p0, lower.tail = TRUE, log.p = FALSE), subset_dots(dots, idmain)))

  idmain <- p1 >= 0 & p1 < 1 & p <= 1 & p >= 1 - p1 & !is.na(p) & !is.na(p1)
  res[idmain] <- 1
  res[na] <- NA
  res
}

# Random generation: draw a Bernoulli(p1) total loss indicator, then draw
# from the continuous part for the observations that are not total losses.
roifun <- function(n, rfun, p1, ...)
{
  #sanity check
  stopifnot(is.numeric(p1))
  if (length(n) > 1)
    n <- length(n)
  if (min(length(p1), n) <= 0)
    return(numeric(0))

  dots <- list(...)
  m <- max(length(p1), n, maxlen_dots(dots))
  dots <- recycle_dots(dots, m)
  p1 <- rep_len(p1, length.out = m)

  res <- rep(NaN, m)

  idmain <- p1 >= 0 & p1 <= 1 & !is.na(p1)
  res[idmain] <- rbinom(sum(idmain), 1, p1[idmain])

  #notone has one element per observation: idmain can contain FALSE (invalid or missing p1)
  notone <- idmain
  notone[idmain] <- res[idmain] != 1
  res[notone] <- do.call(rfun, c(list(sum(notone)), subset_dots(dots, notone)))

  res
}

#exposure curve and moment functions
# Exposure curve of the mixture. With G0 and E0 the exposure curve and mean of
# the continuous part, E[min(X,x)] = (1-p1) E0 G0(x) + p1 x and E[X] = (1-p1) E0 + p1,
# so G(x) = ((1-p1) G0(x) + p1 x / E0) / (1 - p1 + p1 / E0).
ecoifun <- function(x, ecfun, mfun, p1, ...)
{
  #sanity check
  stopifnot(is.numeric(p1))

  if (min(length(p1), length(x)) <= 0)
    return(numeric(0))

  dots <- list(...)
  m <- max(length(p1), length(x), maxlen_dots(dots))
  dots <- recycle_dots(dots, m)
  p1 <- rep_len(p1, length.out = m)
  x <- rep_len(x, length.out = m)

  na <- is_na_only(x, p1)
  res <- rep(NaN, m)

  idmain <- x >= 0 & x <= 1  & p1 >= 0 & p1 <= 1 & !is.na(x) & !is.na(p1)

  dots <- subset_dots(dots, idmain)
  G0 <- do.call(ecfun, c(list(x[idmain]), dots)) #exposure curve, already restricted to idmain
  E0 <- do.call(mfun, c(list(order = 1), dots)) #expectation

  res[idmain] <- ((1 - p1[idmain]) * G0 + p1[idmain] * x[idmain] / E0) / (1 - p1[idmain] + p1[idmain] / E0)
  res[na] <- NA
  res
}


# moment function
# Raw moment E[X^k] = p1 * 1^k + (1 - p1) E0[X^k].
moifun <- function(order, mfun, p1, ...)
{
  #sanity check
  stopifnot(is.numeric(p1))
  stopifnot(is_numeric_or_na(order))

  if (min(length(p1), length(order)) <= 0)
    return(numeric(0))

  dots <- list(...)
  m <- max(length(p1), length(order), maxlen_dots(dots))
  dots <- recycle_dots(dots, m)
  p1 <- rep_len(p1, length.out = m)
  order <- rep_len(order, length.out = m)
  na <- is_na_only(order, p1)
  res <- rep(NaN, m)

  idmain <- p1 >= 0 & p1 <= 1 & !is.na(order) & !is.na(p1)
  E0 <- do.call(mfun, c(list(order = order[idmain]), subset_dots(dots, idmain))) #expectation
  res[idmain] <- p1[idmain] + (1 - p1[idmain]) * E0
  res[na] <- NA
  res
}

#total loss function
# Total loss probability P(X = 1) = p1.
tloifun <- function(p1, ...)
{
  #sanity check
  stopifnot(is.numeric(p1))
  if (length(p1) <= 0)
    return(numeric(0))

  m <- length(p1)
  na <- is_na_only(p1)
  res <- rep(NaN, m)

  idmain <- p1 >= 0 & p1 <= 1 & !is.na(p1)
  res[idmain] <- p1[idmain]
  res[na] <- NA
  res
}
