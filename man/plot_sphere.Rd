\name{plot_sphere}
\alias{plot_sphere}
\title{Plot of a mixture on the sphere}

\description{
Draws the data and the regions of highest density of the components of a fitted mixture on the
unit sphere, with the rgl package.
}

\usage{
plot_sphere(y, fit, level = 0.5, col = NULL, add = FALSE, n = 401)
}

\arguments{
\item{y}{The data, a matrix (or data frame) of unit vectors with three columns.}
\item{fit}{The solution for these data, in the form returned by \code{\link{fit_mixture}}.}
\item{level}{The probability of the regions, see \code{\link{component_regions}}.}
\item{col}{A color for each component. The default has ten distinct colors; with more than ten
components it is \code{rainbow(K)}.}
\item{add}{If TRUE, the points and the curves are added to the current rgl scene. If FALSE, a new
scene is opened and the sphere is drawn first.}
\item{n}{The number of grid points for the regions, see \code{\link{component_regions}}.}
}

\details{
An observation has the color of its cluster. The observations identified as scatter are open
circles and the other observations are filled points; the observations assigned to the uniform
component of "ESAG+noise" are gray open circles. The curves are those of
\code{\link{component_regions}}, solid for a component or its primary subcomponent and dashed for
a secondary subcomponent, which is drawn only if the component has one.

A new scene opens in a window of 800 by 800 pixels and faces the mean direction of the data, with
the third coordinate axis pointing upwards; the gray lines are the parallels and meridians of that
axis, 30 degrees apart. The sphere is not transparent, so the far side is seen only after turning
the sphere with the mouse. The scene is an ordinary rgl scene: it can be changed with the
functions of rgl, and saved as an image with \code{rgl::snapshot3d} or as a web page with
\code{rgl::rglwidget} and \code{htmlwidgets::saveWidget}. Where rgl has no window of its own (its
null device, for example on a server), \code{rgl::rglwidget()} shows the scene.
}

\value{
The data frame of \code{\link{component_regions}}, invisibly.
}

\seealso{
\code{\link{component_regions}}, \code{\link{fit_mixture}}
}

\examples{
# Earthquakes near Fiji.
lat <- quakes$lat * pi / 180
long <- quakes$long * pi / 180
y <- cbind(cos(lat) * cos(long), cos(lat) * sin(long), sin(lat))

set.seed(1)
fit <- fit_mixture(y, K = 2, model = "CESAG-EE", control = em_control(n_random = 2))
if (requireNamespace("rgl", quietly = TRUE)) {
  plot_sphere(y, fit)
}
}
