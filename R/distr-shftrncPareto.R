# File overview: the shifted truncated Pareto distribution on [0,1], with
# shape a > 0. It is the Pareto distribution of X + 1 (support [1, +Inf))
# truncated to [1, 2] and shifted back to [0, 1]:
#   F(x) = (1 - (x+1)^(-a)) / (1 - 2^(-a)),  0 <= x <= 1.
# It is used as the continuous part of the one-inflated distribution oistpareto.
#d, p, q, r function for shifted truncated Pareto distribution
# All functions are vectorized in the data and in the shape a (recycled to a
# common length) and return NaN when a is not positive; missing values are treated
# as in base R (see is_na_only()).

# recycle the data and the shape a to a common length; the data are left
# untouched when they are the longest, so that their names and dim are kept
recycle_stpareto <- function(x, a)
{
  m <- if (min(length(x), length(a)) <= 0) 0 else max(length(x), length(a))
  if (length(x) != m)
    x <- rep_len(x, m)
  a <- rep_len(a, m)
  list(x = x, a = a, badshape = !(a > 0) | is.na(a), na = is_na_only(x, a))
}

#should it be dstpareto01?
# density f(x) = a (x+1)^(-a-1) / (1 - 2^(-a)) on [0,1], zero elsewhere
dstpareto <- function(x, a, log = FALSE)
{
  arg <- recycle_stpareto(x, a)
  x <- arg$x
  a <- arg$a

  res <- a * (x + 1)^(-a - 1) / (1 - 2^(-a))
  res[x > 1] <- 0
  res[x < 0] <- 0
  res[arg$badshape] <- NaN

  if (log)
    res <- log(res)
  res[arg$na] <- NA
  res
}

# distribution function (see the file overview)
pstpareto <- function(q, a, lower.tail = TRUE, log.p = FALSE)
{
  arg <- recycle_stpareto(q, a)
  q <- arg$x
  a <- arg$a

  res <- (1 - (q + 1)^(-a)) / (1 - 2^(-a))
  res[q >= 1] <- 1
  res[q <= 0] <- 0
  res[arg$badshape] <- NaN

  if (!lower.tail)
    res <- 1 - res
  if (log.p)
    res <- log(res)
  res[arg$na] <- NA
  res
}


# quantile function: inverse of pstpareto
qstpareto <- function(p, a, lower.tail = TRUE, log.p = FALSE)
{
  arg <- recycle_stpareto(p, a)
  p <- arg$x
  a <- arg$a

  #back to lower tail probabilities: first undo the log, then the upper tail
  if (log.p)
    p <- exp(p)
  if (!lower.tail)
    p <- 1 - p

  res <- (1 - p * (1 - 2^(-a)))^(-1 / a) - 1
  res[p < 0 | p > 1] <- NaN
  res[arg$badshape] <- NaN
  res[arg$na] <- NA
  res
}

# random generation by inversion: Q(U) with U uniform on (0,1)
rstpareto <- function(n, a)
{
  n <- ifelse(length(n) > 1, length(n), n)
  # as in base R, only the first n values of a longer a are used
  res <- qstpareto(runif(n, 0, 1), rep_len(a, n))
  res[is.na(res)] <- NaN
  res
}


# exposure curve G(x) = E[min(X,x)] / E[X], in closed form (special case a = 1)
ecstpareto <- function(x, a)
{
  arg <- recycle_stpareto(x, a)
  x <- arg$x
  a <- arg$a

  res <- ((x + 1)^(-a + 1) - 2^(-a) * x * (-a + 1) - 1) / (2^(-a + 1) - 2^(-a) * (-a + 1) - 1)
  id1 <- which(a == 1)
  res[id1] <- (2 * log(x[id1] + 1) - x[id1]) / (2 * log(2) - 1)

  res[x < 0] <- 0
  res[x > 1] <- 1
  res[arg$badshape] <- NaN
  res[arg$na] <- NA
  res
}

# raw moment: only the mean (order 1) is implemented, in closed form
mstpareto <- function(order, a)
{
  if (any(order != 1, na.rm = TRUE))
    stop("not yet implemented")

  arg <- recycle_stpareto(order, a)
  a <- arg$a

  res <- (2^(-a + 1) - 2^(-a) * (-a + 1) - 1) / (-a + 1) / (1 - 2^(-a))
  res[which(a == 1)] <- 2 * log(2) - 1
  res[arg$badshape] <- NaN
  res[is.na(arg$x)] <- NaN
  res[arg$na] <- NA
  res
}
