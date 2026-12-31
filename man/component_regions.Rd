\name{component_regions}
\alias{component_regions}
\title{Regions of highest density of the components of a mixture}

\description{
For every component of a fitted mixture, the curves on the sphere that enclose its region of
highest density with a given probability.
}

\usage{
component_regions(fit, level = 0.5, n = 401)
}

\arguments{
\item{fit}{A solution in the form returned by \code{\link{fit_mixture}}: its value, or the element
\code{best} or \code{fits[[model]][[K]]} of the value of \code{\link{select_mixture}}.}
\item{level}{The probability of each region, a number between 0 and 1.}
\item{n}{The number of grid points in each direction, a whole number of at least 50; see
Details.}
}

\details{
The region of highest density with probability \code{level} is the set of points where the density
of the component is above a constant, chosen so that the region has that probability under the
component. No region with the same probability has a smaller area (Hyndman, 1996). In the
contaminated models the primary subcomponent of every component has a region, and the secondary
subcomponent has one if the component has a secondary subcomponent, that is, if its
\eqn{\delta}{delta} is below 0.98. The uniform component of "ESAG+noise" has none.

The density is evaluated on a grid of \eqn{n \times n}{n x n} points in the tangent plane at the
mean direction, which the exponential map wraps around the sphere. The probability of a cell is
the density at its center times the area of the cell on the sphere; a cell within which the
density changes much is divided further for this. The cells are taken in the order of decreasing
density until their probabilities add up to \code{level}, and the curves are the contour of the
density at the value of the last cell. The grid is fitted to the region, of which it covers about
twice the extent. The accuracy is that of the grid: a part of a region that is only a few cells
wide is drawn coarsely, and a region for which the grid does not settle, or the probabilities of
the cells do not add up, is left out with a warning that asks for a larger \code{n}.

For a wide component, such as a secondary subcomponent with a small \eqn{\alpha}{alpha}, the grid
covers the whole sphere. The point opposite to the mean direction is the circle of radius
\eqn{\pi}{pi} in the tangent plane, so a region that reaches the far side of the sphere, or that
contains this point, is found in the same way as any other; the spacing of the grid is then
\eqn{2\pi / (n - 1)}{2 pi / (n - 1)}, which is 0.9 degrees for the default \code{n}. Such a region
can be the larger of the two parts into which a curve divides the sphere: the region is always
the side of the curves with the higher density.

A region can have more than one curve. A distribution of low concentration can have two modes, at
the same distance from the mean direction on either side of it along the major axis: an ESAG or
SESPC distribution with a small \eqn{|\mu|}{|mu|} and an elongated shape, whether it is a
component or a secondary subcomponent, and the secondary subcomponent
Kent(\eqn{\alpha\kappa}{alpha kappa}, \eqn{\beta}{beta}) when
\eqn{2\beta > \alpha\kappa}{2 beta > alpha kappa}. The region is then in two parts, one around
each mode, unless \code{level} is large enough for them to join.
}

\value{
A data frame with one row for each point of a curve:
\item{component}{The number of the component.}
\item{part}{"primary" or "secondary", the subcomponent of a contaminated model; "primary" for the
other models.}
\item{path}{The number of the curve within the region.}
\item{x, y, z}{The point, a unit vector. The points of a curve are in order along the curve, and
the last one is equal to the first.}
}

\references{
Hyndman R. J. (1996). Computing and graphing highest density regions. The American Statistician,
50, 120--126.
}

\seealso{
\code{\link{plot_sphere}}, \code{\link{fit_mixture}}
}

\examples{
# Earthquakes near Fiji.
lat <- quakes$lat * pi / 180
long <- quakes$long * pi / 180
y <- cbind(cos(lat) * cos(long), cos(lat) * sin(long), sin(lat))

set.seed(1)
esag <- fit_mixture(y, K = 2, model = "ESAG", control = em_control(n_random = 2))
regions <- component_regions(esag)
head(regions)
table(regions$component, regions$path)
}
