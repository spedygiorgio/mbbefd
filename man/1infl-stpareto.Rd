\name{oistpareto}
\alias{oistpareto}
\alias{doistpareto}
\alias{poistpareto}
\alias{qoistpareto}
\alias{roistpareto}
\alias{ecoistpareto}
\alias{moistpareto}
\alias{tloistpareto}

\title{
One-inflated shifted truncated pareto distribution
}
\description{
These functions perform probabilistic analysis as well as random sampling 
on one-inflated shifted truncated pareto distribution.

}
\usage{

doistpareto(x, a, p1, log=FALSE)
poistpareto(q, a, p1, lower.tail = TRUE, log.p = FALSE)
qoistpareto(p, a, p1, lower.tail = TRUE, log.p = FALSE)
roistpareto(n, a, p1)
ecoistpareto(x, a, p1)
moistpareto(order, a, p1)
tloistpareto(a, p1)

}

\arguments{
\item{x, q}{
vector of quantiles.
}
\item{p}{
vector of probabilities.
}
\item{n}{
number of observations. If \code{length(n) > 1}, the length is take to be the number required.
}
\item{a, p1}{
parameters. Vectors are recycled along the observations.
}
\item{order}{
order of the raw moment.
}
\item{log, log.p}{
logical; if \code{TRUE}, probabilities \code{p} are given as log(p).
}
\item{lower.tail}{
logical; if \code{TRUE} (default), probabilities are \eqn{P[X <= x]}, otherwise, \eqn{P[X> x]}.
}

}
\details{
\code{d,p,q,ec,m,tl}-\code{oistpareto} functions computes the density function,
the distribution function, the quantile function, the exposure curve function, 
raw moments and total loss of the one-inflated shifted truncated pareto distribution.
\code{roistpareto} generates random variates of this distribution.

}
\value{
A numeric value or a vector.

Missing values are treated as in base R: except for random generation,
\code{NA} gives \code{NA} and \code{NaN} gives \code{NaN}; invalid
parameters give \code{NaN}.
}

\author{
Dutang Christophe
}
\seealso{
\code{\link{mbbefd-distr}} and \code{\link{oidistribution}}.
}
\examples{

#density
curve(doistpareto(x, 2, 1/3), n=200)

#cdf
curve(poistpareto(x, 2, 1/3), n=200)
}
\keyword{distribution}
