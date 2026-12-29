\name{fit_mixture}
\alias{fit_mixture}
\title{Mixture model on the sphere with a given number of components}

\description{
Fits a mixture with \eqn{K} components by the EM algorithm. If several models are given, the
solution with the lowest BIC (or ICL) is returned.
}

\usage{
fit_mixture(y, K, model = "CESAG", criterion = c("BIC", "ICL"),
control = em_control())
}

\arguments{
\item{y}{An \eqn{n \times 3}{n x 3} matrix (or data frame) of unit vectors.}
\item{K}{The number of components, a positive integer.}
\item{model}{One or several of the models listed in Details.}
\item{criterion}{The criterion that chooses among several models, "BIC" or "ICL".}
\item{control}{The settings of the algorithm, see \code{\link{em_control}}.}
}

\details{
The models are:
\describe{
\item{\code{"ESAG"}}{ESAG(\eqn{\mu}, \eqn{\gamma}) of Paine et al. (2018).}
\item{\code{"CESAG-VV"}, \code{"CESAG-EV"}, \code{"CESAG-VE"}, \code{"CESAG-EE"}}{Contaminated
ESAG, \eqn{\delta} ESAG(\eqn{\mu}, \eqn{\gamma}) + \eqn{(1 - \delta)} ESAG(\eqn{\alpha\mu},
\eqn{\gamma}). The letters say whether \eqn{\delta} (first) and \eqn{\alpha} (second) vary (V) or
are equal (E) across components.}
\item{\code{"CESAG"}}{The four contaminated ESAG models together.}
\item{\code{"KMM"}}{Kent(\eqn{\kappa}, \eqn{\beta}).}
\item{\code{"CKMM"}}{Contaminated Kent of Dong and Melnykov (2024), \eqn{\delta}
Kent(\eqn{\kappa}, \eqn{\beta}) + \eqn{(1 - \delta)} Kent(\eqn{\alpha\kappa}, \eqn{\beta}).}
\item{\code{"CKMM-S"}}{The same with Kent(\eqn{\alpha\kappa}, \eqn{\alpha\beta}), which keeps the
shape.}
\item{\code{"SESPC"}}{SESPC(\eqn{\mu}, \eqn{\gamma}) of Tsagris and Alzeley (2025).}
\item{\code{"ESAG+noise"}}{ESAG mixture with an additional uniform component.}
}
In all contaminated models \eqn{\delta} is at least 0.5 and \eqn{\alpha} lies between 0.01 and
0.999.

The models nested in the requested ones are fitted too, because their solutions are used as
starting values. Some of the starting partitions are random, so use \code{\link{set.seed}} for
reproducible results. The likelihood of real data often has many local maxima, so more random
starts than the default may be needed, for example \code{control = em_control(n_random = 60)}.

The starting partitions use the matrix of distances between all observations, so the memory needed
grows with \eqn{n^2}.
}

\value{
A list with
\item{model, K}{The model and the number of components.}
\item{prob}{The mixing proportions. For "ESAG+noise" the last element belongs to the uniform
component.}
\item{par}{A list with the parameters: \code{mu} (\eqn{K \times 3}{K x 3}) and \code{gamma}
(\eqn{K \times 2}{K x 2}), or \code{kappa}, \code{beta} and \code{G} for the Kent models, where
\code{G} is a list of \eqn{K} matrices with the mean direction, the major axis and the minor axis
in the columns; and \code{delta} and \code{alpha} for the contaminated models.}
\item{loglik, n_par, BIC, ICL}{The log-likelihood, the number of free parameters and the information
criteria (lower is better).}
\item{cluster}{The cluster of each observation, 0 for the uniform component.}
\item{scatter}{TRUE for the observations identified as scatter.}
\item{tau}{The posterior probabilities of the components.}
\item{nu}{The posterior probabilities of the primary subcomponent given the component; only for the
contaminated models.}
\item{theta}{The parameters as the EM algorithm uses them.}
}

\references{
Dong A. and Melnykov V. (2024). Contaminated Kent mixture model for clustering non-spherical
directional data with heavy tails or scatter. Statistics and Probability Letters, 208, 110058.

Kent J. T. (1982). The Fisher-Bingham distribution on the sphere. Journal of the Royal Statistical
Society, Series B, 44, 71--80.

Paine P. J., Preston S. P., Tsagris M. and Wood A. T. A. (2018). An elliptically symmetric angular
Gaussian distribution. Statistics and Computing, 28, 689--697.

Tsagris M. and Alzeley O. (2025). Circular and spherical projected Cauchy distributions: a novel
framework for directional data modelling. Australian and New Zealand Journal of Statistics, 67,
77--103.
}

\seealso{
\code{\link{select_mixture}}, \code{\link{em_control}}
}

\examples{
# Earthquakes near Fiji.
lat <- quakes$lat * pi / 180
long <- quakes$long * pi / 180
y <- cbind(cos(lat) * cos(long), cos(lat) * sin(long), sin(lat))

set.seed(1)
esag <- fit_mixture(y, K = 2, model = "ESAG", control = em_control(n_random = 2))
esag$par
table(esag$cluster)
}
