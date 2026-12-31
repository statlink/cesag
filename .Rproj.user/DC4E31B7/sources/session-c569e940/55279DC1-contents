\name{em_control}
\alias{em_control}
\title{Settings of the EM algorithm}
\description{
Settings for the \code{control} argument of \code{\link{fit_mixture}} and
\code{\link{select_mixture}}.
}

\usage{
em_control(n_random = 8, tol = 1e-04, max_iter = 500, min_size = 10,
min_width = 0, cores = 1)
}

\arguments{
\item{n_random}{The number of random starting partitions.}
\item{tol}{The EM algorithm stops when the log-likelihood increases by less than this value.}
\item{max_iter}{The maximum number of iterations.}
\item{min_size}{Every cluster must have more observations than this.}
\item{min_width}{Solutions with a component narrower than this, in radians along its minor axis,
are discarded. Useful with data recorded to a known precision.}
\item{cores}{The number of EM runs in parallel, by forking; not used on Windows.}
}

\value{
A list with the settings.
}

\seealso{
\code{\link{fit_mixture}}, \code{\link{select_mixture}}
}

\examples{
em_control(n_random = 60)
}
