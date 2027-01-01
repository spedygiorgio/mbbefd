# File overview: log-likelihood of the destruction rate models and, for MBBEFD,
# its analytical gradient and Hessian. They are used by fitDR() for maximum
# likelihood estimation (gradient-based optimizer) and for the standard errors.
#
# Reminder on the likelihood of a destruction rate X in [0,1]: the distribution
# has a density f on [0,1) and a point mass P(X = 1) at total loss. The density
# functions d<dist>() return f(x) for x < 1 and P(X = 1) for x = 1, so that
# LL = sum(log(d<dist>(x))) is the correct log-likelihood for both parts
# (see e.g. Gatti and Wuthrich, 2024, Section 4).

#log-likelihood function
# log-likelihood: dist is the distribution name (the density is d<dist>),
# theta the vector of parameters in the order of the density arguments
LLfunc <- function(obs, theta, dist)
{
  dist <- match.arg(dist, c("oiunif", "oistpareto", "oibeta", "oigbeta", "mbbefd", "MBBEFD",
                           "unif", "stpareto", "beta", "gbeta"))
  ddist <- paste0("d", dist)
  sum(log(do.call(ddist, c(list(obs), as.list(theta)))))
}


#gradient of the log-likelihood function : only valid for parameter domain D1, D2
# Gradient of the log-likelihood with respect to the two parameters.
# The formulas are valid on all the domains used by fitDR() (b > 1; b < 1 with
# gb < 1; b < 1 with gb > 1), as they only differentiate log|.| terms.
# Each g1 / g2 helper returns the derivative of log f(x) for one observation;
# the results are summed over the observations.
grLLfunc <- function(obs, theta, dist)
{
  dist <- match.arg(dist, c("mbbefd", "MBBEFD"))
  # MBBEFD(a,b): for x < 1, f(x) = -a (a+1) log(b) b^x / (a + b^x)^2 and
  # for x = 1, P(X = 1) = (a+1) b / (a + b).
  # One term per observation, computed with vector operations: id1 marks the
  # total losses, y holds the observations below 1.
  theta <- unname(theta)
  id1 <- obs == 1
  y <- obs[!id1]
  res1 <- res2 <- numeric(length(obs))
  if (dist == "mbbefd")
  {
    a <- theta[1]
    b <- theta[2]
    by <- b^y
    # d log f / d a
    res1[id1] <- (b - 1) / (a + 1) / (a + b)
    res1[!id1] <- (2 * a + 1) / (a * (a + 1)) - 2 / (a + by)
    # d log f / d b
    res2[id1] <- a / (b * (a + b))
    res2[!id1] <- y / b + 1 / (b * log(b)) - 2 * by * y / (b * (a + by))
  # MBBEFD(g,b): for x < 1, f(x) = (g-1)(b-1) log(b) b^(1-x) / ((g-1) b^(1-x) + 1 - gb)^2
  # and for x = 1, P(X = 1) = 1/g.
  } else
  {
    g <- theta[1]
    b <- theta[2]
    denom <- (g - 1) * b^(1 - y) + 1 - g * b
    # d log f / d g
    res1[id1] <- -1 / g
    res1[!id1] <- 1 / (g - 1) - 2 * (b^(1 - y) - b) / denom
    # d log f / d b: zero for total losses; the last term is the derivative of -2 log(denom)
    res2[!id1] <- 1 / (b - 1) + 1 / (b * log(b)) + (1 - y) / b +
      -2 * ((g - 1) * (1 - y) * b^(-y) - g) / denom
  }
  c(sum(res1), sum(res2))
}

heLLfunc <- function(obs, theta, dist)
{
  dist <- match.arg(dist, c("mbbefd", "MBBEFD"))
  if (dist == "mbbefd")
  {
    a <- unname(theta[1])
    b <- unname(theta[2])
    n1 <- sum(obs == 1)
    y <- obs[obs != 1]
    n <- length(y)
    by <- b^y
    denom <- a + by
    h11 <- n1 * (1 / (a + b)^2 - 1 / (a + 1)^2) + 2 * sum(1 / denom^2) - n * (1 / a^2 + 1 / (a + 1)^2)
    h21 <- n1 / (a + b)^2 + 2 * sum(y * by / denom^2) / b
    h22 <- n1 * (1 / (a + b)^2 - 1 / b^2) +
      (sum(y) - n * (log(b) + 1) / log(b)^2 - 2 * a * sum(y / denom) - 2 * a * sum(y^2 * by / denom^2)) / b^2
    rbind(c(h11, h21), c(h21, h22))
  } else
  {
    stop("not yet implemented.")
  }
}
