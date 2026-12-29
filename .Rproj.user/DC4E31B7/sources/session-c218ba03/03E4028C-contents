\name{select_mixture}
\alias{select_mixture}
\title{Choice of the number of components and of the mixture model}
\description{
Fits mixtures with \eqn{1, \ldots, K_{max}}{1, ..., K_max} components, for one or several models,
and chooses the solution with the lowest BIC or ICL.
}

\usage{
select_mixture(y, K_max, model = "CESAG", criterion = c("BIC", "ICL"),
control = em_control())
}

\arguments{
\item{y}{An \eqn{n \times 3}{n x 3} matrix (or data frame) of unit vectors.}
\item{K_max}{The largest number of components, a positive integer.}
\item{model}{One or several of the models listed in \code{\link{fit_mixture}}.}
\item{criterion}{The criterion that chooses the solution, "BIC" or "ICL".}
\item{control}{The settings of the algorithm, see \code{\link{em_control}}.}
}

\details{
The solution with \eqn{K - 1} components gives additional starting partitions for \eqn{K}
components, by splitting each of its clusters in two. \code{\link{fit_mixture}} does not have these
starts, so for the same \eqn{K} the two functions may return different local maxima.

Combinations of model and \eqn{K} without a valid solution, for example because a cluster is too
small, are left out of the table.
}

\value{
A list with
\item{best}{The chosen solution, in the form returned by \code{\link{fit_mixture}}.}
\item{table}{A data frame with the model, \eqn{K}, log-likelihood, number of parameters, BIC and ICL
of all solutions.}
\item{fits}{All solutions, as \code{fits[[model]][[K]]}.}
}

\seealso{
\code{\link{fit_mixture}}, \code{\link{em_control}}
}

\examples{
# Earthquakes near Fiji.
lat <- quakes$lat * pi / 180
long <- quakes$long * pi / 180
y <- cbind(cos(lat) * cos(long), cos(lat) * sin(long), sin(lat))

set.seed(1)
res <- select_mixture(y, K_max = 2, model = "ESAG", control = em_control(n_random = 2))
res$table
}
