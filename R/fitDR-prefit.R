# File overview: helpers of fitDR() (see fitDR.R):
# - prefitDR.mle(): starting values for the MBBEFD and GB1 fits;
# - d<dist>1/2/3(): densities on transformed (unconstrained) parameters, used
#   by the pre-fit; they must be exported because fitdistrplus::mledist()
#   looks up the density "d" + distr by name;
# - fitDR.selectbest(): choice of the best fit among the domains and Hessian;
# - tlmme.MBBEFD(): exact total-loss-moment-matching estimator of MBBEFD.

#search good starting values
#for MBBEFD, the parameter space is split in three domains (see fitDR()):
# D1: b > 1; D2: b < 1, gb < 1; D3: b < 1, gb > 1
# Pre-fit: maximize the likelihood without constraints, on transformed
# parameters u such that the original parameters are Trans.*(u) and always lie in
# the right domain (see util-CInftransform.R). The optimum, mapped back to the
# original parameters, is used as starting value of the constrained fit.
# The result is a list of starting values (one per domain), with NA when a
# pre-fit fails; fitDR() then keeps its default starting values.
prefitDR.mle <- function(x, dist, control = list(trace = 0, REPORT = 1, maxit = 100), ...)
{
  if (dist == "mbbefd")
  {

    # MBBEFD(a,b): one pre-fit per domain, all starting from u = (0, 0)
    prefit1 <- mledist(x, distr = "mbbefd1", optim.method = "BFGS", start = list(a = 0, b = 0),
                       silent = TRUE, control = control, ...)
    prefit2 <- mledist(x, distr = "mbbefd2", optim.method = "BFGS", start = list(a = 0, b = 0),
                       silent = TRUE, control = control, ...)
    prefit3 <- mledist(x, distr = "mbbefd3", optim.method = "BFGS", start = list(a = 0, b = 0),
                       silent = TRUE, control = control, ...)

    # map the optimum back to the original parameters
    if (prefit1$convergence %in% 0:1) #either successful or reached the iter limit
    {
      initpar1 <- c(Trans.m10(prefit1$estimate["a"]), Trans.1Inf(prefit1$estimate["b"]))
    } else
    {
      initpar1 <- c(NA, NA)
    }

    if (prefit2$convergence %in% 0:1)
    {
      initpar2 <- c(Trans.0Inf(prefit2$estimate["a"]), Trans.01(prefit2$estimate["b"]))
    } else
    {
      initpar2 <- c(NA, NA)
    }

    if (prefit3$convergence %in% 0:1)
    {
      initpar3 <- c(Trans.mInfm1(prefit3$estimate["a"]), Trans.01(prefit3$estimate["b"]))
    } else
    {
      initpar3 <- c(NA, NA)
    }

    list(initpar1, initpar2, initpar3)

  } else if (dist == "MBBEFD")
  {
    #no constraint for the new param
    # MBBEFD(g,b), domain D1: g = 1 + exp(u1), b = 1 + exp(u2), no constraint needed
    prefit1 <- mledist(x, distr = "MBBEFD1", optim.method = "BFGS", start = list(g = 0, b = 0),
                       silent = TRUE, control = control, ...)

    # In D2 and D3, g = 1 + exp(u1) and b = logistic(u2) is not enough: gb < 1 (D2)
    # or gb > 1 (D3) is a linear constraint on (u1, u2), handled by stats::constrOptim().
    # constrOptim2 adapts constrOptim() to the custom.optim interface of mledist().
    constrOptim2 <- function(par, fn, gr = NULL, ui, ci, ...)
      constrOptim(theta = unlist(par), f = fn, grad = gr, ui = ui, ci = ci, ...)
    #constraint is  g+b < 0 <=> -g-b > 0 (new param)
    prefit2 <- mledist(x, distr = "MBBEFD2", optim.method = "BFGS", custom.optim = constrOptim2,
                       start = list(g = -1, b = 0), ui = cbind(-1, -1), ci = 0,
                       silent = TRUE, control = control, ...)
    #constraint is gb > 1 <=> g+b > 0 (new param)
    prefit3 <- mledist(x, distr = "MBBEFD3", optim.method = "BFGS", custom.optim = constrOptim2,
                       start = list(g = 1, b = 0), ui = cbind(1, 1), ci = 0,
                       silent = TRUE, control = control, ...)
    # map the optimum back to the original parameters
    if (prefit1$convergence %in% 0:1) #either successful or reached the iter limit
    {
      initpar1 <- c(Trans.1Inf(prefit1$estimate["g"]), Trans.1Inf(prefit1$estimate["b"]))
    } else
    {
      initpar1 <- c(NA, NA)
    }

    if (prefit2$convergence %in% 0:1)
    {
      initpar2 <- c(Trans.1Inf(prefit2$estimate["g"]), Trans.01(prefit2$estimate["b"]))
    } else
    {
      initpar2 <- c(NA, NA)
    }

    if (prefit3$convergence %in% 0:1)
    {
      initpar3 <- c(Trans.1Inf(prefit3$estimate["g"]), Trans.01(prefit3$estimate["b"]))
    } else
    {
      initpar3 <- c(NA, NA)
    }

    list(initpar1, initpar2, initpar3)

  # GB1 (continuous part of oigbeta): the three shape parameters are positive,
  # shape = exp(u); total losses are removed first
  } else if (dist == "oigbeta")
  {
    x <- x[x != 1]
    prefit <- mledist(x, distr = "gbeta1", optim.method = "BFGS", silent = TRUE, control = control,
                  start = list(shape0 = 0, shape1 = 0, shape2 = 0))
    if (prefit$convergence %in% 0:1)
    {
      initpar <- Trans.0Inf(prefit$estimate)
    } else
    {
      initpar <- c(NA, NA)
    }
    initpar
  } else
    stop("wrong distribution in prefitDR.mle().")
}

# Densities on transformed parameters (u1, u2): each one maps (u1, u2) to the
# parameters of the corresponding domain and calls the original density.
#Transformed distribution (internal use)

#MBBEFD(a,b)
#domain : (a,b) in (-1, 0) x (1, +Inf)
dmbbefd1 <- function(x, a, b, log = FALSE)
  dmbbefd(x, Trans.m10(a), Trans.1Inf(b), log = log)
#domain : (a,b) in (0, +Inf) x (0, 1)
dmbbefd2 <- function(x, a, b, log = FALSE)
  dmbbefd(x, Trans.0Inf(a), Trans.01(b), log = log)
#domain : (a,b) in (-Inf, -1) x (0, 1)
dmbbefd3 <- function(x, a, b, log = FALSE)
  dmbbefd(x, Trans.mInfm1(a), Trans.01(b), log = log)

#MBBEFD(g,b)
#domain : (g,b) in (1, +Inf) x (1, +Inf)
#with gb > 1 (old param) : always verified in param
dMBBEFD1 <- function(x, g, b, log = FALSE)
  dMBBEFD(x, Trans.1Inf(g), Trans.1Inf(b), log = log)
#domain : (g,b) in (1, +Inf) x (0, 1)
# with gb < 1 (old param) : g < -b in new param
dMBBEFD2 <- function(x, g, b, log = FALSE)
  dMBBEFD(x, Trans.1Inf(g), Trans.01(b), log = log)
#domain : (g,b) in (1, +Inf) x (0, 1)
# with gb > 1 (old param) : g > -b in new param
dMBBEFD3 <- function(x, g, b, log = FALSE)
  dMBBEFD(x, Trans.1Inf(g), Trans.01(b), log = log)


#OI-GB1
dgbeta1 <- function(x, shape0, shape1, shape2, log = FALSE)
  dgbeta(x, Trans.0Inf(shape0), Trans.0Inf(shape1), Trans.0Inf(shape2), log = log)


# Keep the converged fit with the highest log-likelihood and compute the Hessian
# of -LL/n at the optimum (used by fitDR.addcomp() for the standard errors).
# When every domain fails, the first fit (with NA estimates) is returned.
#select the best MLE among several parameter domains and compute the Hessian of -LL/n
#fitlist: list of mledist() outputs (convergence == 100 means failure)
#hessian.fun: optional function returning the analytical Hessian of -LL/n at par
#polish: optional function(estimate) returning list(estimate, loglik) or NULL, used to
#refine the estimate of each converged fit (see fitDR.polish.MBBEFD() below)
fitDR.selectbest <- function(fitlist, x, minusLL, grLL, hessian.fun = NULL, polish = NULL)
{
  ok <- vapply(fitlist, function(f)
    !is.null(f$convergence) && f$convergence != 100 && isTRUE(is.finite(f$loglik)),
    logical(1))
  if (!any(ok))
    return(list(fit = fitlist[[1]], hessian = NULL))
  #refine each converged fit; the refined estimate replaces the original one only
  #if it increases the log-likelihood
  if (!is.null(polish))
    for (i in which(ok))
    {
      p <- try(polish(fitlist[[i]]$estimate), silent = TRUE)
      if (!inherits(p, "try-error") && !is.null(p) && all(is.finite(p$estimate)) &&
         isTRUE(p$loglik > fitlist[[i]]$loglik))
      {
        fitlist[[i]]$estimate <- p$estimate
        fitlist[[i]]$loglik <- p$loglik
      }
    }
  ll <- vapply(fitlist, function(f) if (isTRUE(is.finite(f$loglik))) f$loglik else -Inf, numeric(1))
  ll[!ok] <- -Inf
  f1 <- fitlist[[which.max(ll)]]
  if (!is.null(hessian.fun))
  {
    fHess <- try(hessian.fun(f1$estimate), silent = TRUE)
  } else
  {
    #steps relative to the parameter values: the default absolute step (1e-3) of optimHess()
    #is too large for parameters close to a boundary or with small values
    ndeps <- pmax(abs(f1$estimate), 1e-6) * 1e-4
    fHess <- try(optimHess(par = f1$estimate, fn = minusLL, gr = grLL, obs = x,
                           control = list(ndeps = ndeps)), silent = TRUE)
  }
  if (inherits(fHess, "try-error") || any(!is.finite(fHess)))
    fHess <- NULL
  list(fit = f1, hessian = fHess)
}

# -LL/n of MBBEFD(g,b) as a function of u = (log(g - 1), log(b)), for the
# observations x. The sum is split once between total losses and values below 1,
# so that one evaluation is much cheaper than a call to dMBBEFD(). Returns 1e10
# when the likelihood cannot be computed.
fitDR.nll.MBBEFD <- function(x)
{
  n <- length(x)
  n1 <- sum(x == 1)
  y <- x[x < 1]
  sum1y <- sum(1 - y)
  function(u)
  {
    if (!all(is.finite(u)) || any(abs(u) > 300))
      return(1e10)
    g <- 1 + exp(u[1])
    b <- exp(u[2])
    if (b == 1 || g * b == 1) #special cases of the density
      v <- -LLfunc(obs = x, theta = c(g, b), dist = "MBBEFD") / n
    else
    {
      denom <- (g - 1) * b^(1 - y) + 1 - g * b
      v <- (n1 * log(g) - (n - n1) * (u[1] + log((b - 1) * u[2])) - u[2] * sum1y + 2 * sum(log(abs(denom)))) / n
    }
    if (is.finite(v)) v else 1e10
  }
}

# Unconstrained maximization of the likelihood of MBBEFD(g,b), in
# u = (log(g - 1), log(b)), which covers the whole parameter space g > 1, b > 0
# (Gatti and Wuthrich, 2024, Section 3.1). In (g,b) the log-likelihood is
# continuous across the domain boundaries b = 1 and gb = 1 (the special cases
# "g only" and "b only"). It is used by fitDR.fastmle() from several starting
# values and, in the constrained procedure of fitDR(), to refine the estimate of
# each domain: the adaptive barrier stops short of the boundaries.
#x: data; gb: starting value c(g, b)
#returns list(estimate = c(g = ..., b = ...), loglik = ...) or NULL on failure
fitDR.polish.MBBEFD <- function(x, gb, fn = NULL)
{
  gb <- unname(gb)
  if (!all(is.finite(gb)) || gb[1] <= 1 || gb[2] <= 0)
    return(NULL)
  n <- length(x)
  #-LL/n and its gradient in u (chain rule: dg/du1 = g - 1, db/du2 = b)
  # fn: function(u) returning -LL/n; dMBBEFD() is used unless the caller gives a
  # faster one (see fitDR.nll.MBBEFD())
  if (is.null(fn))
    fn <- function(u)
    {
      v <- -LLfunc(obs = x, theta = c(1 + exp(u[1]), exp(u[2])), dist = "MBBEFD") / n
      if (is.finite(v)) v else 1e10
    }
  gr <- function(u)
  {
    th <- c(1 + exp(u[1]), exp(u[2]))
    gg <- -grLLfunc(obs = x, theta = th, dist = "MBBEFD") / n * c(th[1] - 1, th[2])
    if (all(is.finite(gg))) gg else c(0, 0)
  }
  u0 <- c(log(gb[1] - 1), log(gb[2]))
  #a starting point exactly on b = 1 has a singular analytical gradient: move it slightly
  if (abs(u0[2]) < 1e-6)
    u0[2] <- 1e-4
  res <- optim(u0, fn, gr, method = "BFGS", control = list(maxit = 1000, reltol = 1e-14))
  #BFGS sometimes stops early with the analytical gradient near b = 1 (where it is
  #computed with cancellation): restart once with the numerical gradient
  res2 <- optim(res$par, fn, method = "BFGS", control = list(maxit = 1000, reltol = 1e-14))
  if (res2$value < res$value)
    res <- res2
  if (res$convergence != 0 || res$value >= 1e10)
    return(NULL)
  est <- c(g = 1 + exp(res$par[1]), b = exp(res$par[2]))
  list(estimate = est, loglik = LLfunc(obs = x, theta = unname(est), dist = "MBBEFD"))
}

#same refinement for MBBEFD(a,b): the estimate is converted to (g,b), refined, and
#converted back with a = (g-1) b / (1 - gb). Near b = 1 the parameter a is close
#to -1 and the log-likelihood is very flat in (a,b), which is why the refinement
#is done in (g,b).
fitDR.polish.mbbefd <- function(x, ab)
{
  a <- unname(ab[1])
  b <- unname(ab[2])
  g <- (a + b) / ((a + 1) * b)
  p <- fitDR.polish.MBBEFD(x, c(g, b))
  if (is.null(p))
    return(NULL)
  g <- unname(p$estimate["g"])
  b <- unname(p$estimate["b"])
  a <- (g - 1) * b / (1 - g * b)
  #not representable in (a,b): b = 1 (a = -1) or gb = 1 (a = Inf)
  if (!is.finite(a) || abs(a + 1) < 1e-12)
    return(NULL)
  est <- c(a = a, b = b)
  list(estimate = est, loglik = LLfunc(obs = x, theta = unname(est), dist = "mbbefd"))
}

#exact total-loss-moment-matching estimator for MBBEFD(g,b), see Bernegger (1997), Section 4.1:
#g = 1/p where p = P(X = 1) is the empirical total loss, and
#b solves E[X] = mean(x), as E[X] is decreasing in b from 1 (b -> 0) to 1/g (b -> +Inf).
tlmme.MBBEFD <- function(x)
{
  # the system has a solution if and only if 0 < p < mean < 1 (the mean of an
  # MBBEFD distribution with P(X = 1) = p lies in (p, 1))
  p <- etl(x, na.rm = TRUE)
  m <- mean(x, na.rm = TRUE)
  if (!(p > 0 && p < 1 && m > p && m < 1))
  {
    warning("the total-loss-moment-matching estimator requires 0 < etl(x) < mean(x) < 1.")
    return(list(estimate = c(g = NA, b = NA), convergence = 100))
  }
  g <- 1 / p
  # Solve on log(b) so that the search covers b in (0, +Inf); extendInt widens
  # the initial interval as needed, using the fact that the function decreases.
  meandiff <- function(logb) mMBBEFD(1, g, exp(logb)) - m
  res <- try(uniroot(meandiff, interval = c(-5, 5), extendInt = "downX",
                     tol = sqrt(.Machine$double.eps) * 1e-4, maxiter = 1000), silent = TRUE)
  if (inherits(res, "try-error") || !is.finite(res$root))
    return(list(estimate = c(g = NA, b = NA), convergence = 100))
  list(estimate = c(g = g, b = exp(res$root)), convergence = 0)
}

# Fast MLE of the MBBEFD distribution: unconstrained maximization of the
# likelihood from one starting value in each domain (b > 1; b < 1 with gb < 1;
# b < 1 with gb > 1), keeping the best one. g starts at the inverse of the
# empirical total loss. Returns the output of fitDR.addcomp(), or NULL when the
# fit fails, the data are degenerate or the estimate is not an interior maximum
# (fitDR() then uses the constrained procedure).
fitDR.fastmle <- function(x, dist, optim.method, control)
{
  if (length(unique(x[x < 1])) < 2)
    return(NULL)
  n <- length(x)
  g0 <- if (any(x == 1)) max(1 / etl(x), 1.01) else 2
  starts <- list(c(g0, 5), c(g0, 1 / (2 * g0)), c(g0, (1 + 1 / g0) / 2))
  nll <- fitDR.nll.MBBEFD(x)
  fits <- lapply(starts, function(s) try(fitDR.polish.MBBEFD(x, s, fn = nll), silent = TRUE))
  fits <- Filter(function(p) is.list(p) && isTRUE(is.finite(p$loglik)), fits)
  if (length(fits) == 0)
    return(NULL)
  best <- fits[[which.max(vapply(fits, function(p) p$loglik, numeric(1)))]]
  theta <- best$estimate
  # an estimate running away (b close to 0 or very large, huge g) means that the
  # likelihood has no interior maximum: leave these cases to the constrained fits
  if (abs(log(theta["b"])) > 12 || theta["g"] > 1e7)
    return(NULL)

  if (dist == "mbbefd")
  {
    g <- unname(theta["g"])
    b <- unname(theta["b"])
    #b = 1 (a = -1) and gb = 1 (a = Inf) are not representable in (a,b): move b slightly
    if (abs(b - 1) < 1e-8 || abs(g * b - 1) < 1e-8)
      b <- b * (1 + 1e-6)
    theta <- c(a = (g - 1) * b / (1 - g * b), b = b)
    loglik <- LLfunc(obs = x, theta = unname(theta), dist = dist)
  } else
    loglik <- best$loglik

  # -LL/n and its gradient, with the argument names used by fitDR.selectbest()
  minusLL <- function(x, fix.arg, obs, ddistnam)
    -LLfunc(obs = obs, theta = x, dist = dist) / length(obs)
  grLL <- function(x, fix.arg, obs, ddistnam)
    -grLLfunc(obs = obs, theta = x, dist = dist) / length(obs)
  heLL <- if (dist == "mbbefd") function(par) -heLLfunc(obs = x, theta = par, dist = dist) / n
  # same Hessian (hence standard errors) as in the constrained procedure
  fit <- list(estimate = theta, loglik = loglik, convergence = 0)
  sel <- fitDR.selectbest(list(fit), x = x, minusLL = minusLL, grLL = grLL, hessian.fun = heLL)
  if (!isTRUE(is.finite(loglik)))
    return(NULL)
  fitDR.addcomp(x = x, theta = theta, hessian = sel$hessian, vcov = NULL, dist = dist,
                method = "mle", convergence = 0, optim.method = optim.method, control = control)
}
