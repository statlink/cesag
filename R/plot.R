# Regions of highest density of the components, and the plot of a mixture on the sphere.

SECOND_PART <- 0.98    # a component has a secondary subcomponent if its delta is below this

# Colors of the clusters in plot_sphere().
CLUSTER_COLORS <- c("#1F77B4", "#FF7F0E", "#2CA02C", "#D62728", "#9467BD", "#8C564B", "#E377C2",
                    "#000000", "#BCBD22", "#17BECF")

# sin(r) / r, and zero from r = pi on: the factor of the exponential map, and the area on the
# sphere of a unit of area of the tangent plane at the distance r from the point of contact.
area_factor <- function(r) ifelse(r > 0, sin(pmin(r, pi)) / r, 1)

# Exponential map at G[, 1]: the points of the sphere at the coordinates (x, y) of the tangent
# plane, measured along G[, 2] and G[, 3]. Points at the distance pi or more are mapped to -G[, 1].
from_plane <- function(x, y, G) {
  r <- sqrt(x^2 + y^2)
  s <- area_factor(r)
  cbind(cos(pmin(r, pi)), s * x, s * y) %*% t(G)
}

# Frame of a component, or of its secondary subcomponent if alpha < 1: G has the mean direction,
# the major axis and the minor axis in the columns. mode and scale say where the grid of
# region_curves() starts: mode is the angle between the mean direction and the two modes of a Kent
# distribution with 2 beta > kappa, and 0 otherwise; scale holds the standard deviations of the
# two coordinates of from_plane() at a mode, at high concentration, and for SESPC those of the
# ESAG distribution with the same parameters.
component_frame <- function(theta, info, alpha) {
  shape <- kent_from_theta(theta)
  G <- shape$G
  mode <- 0
  if (info$kent) {
    kappa <- alpha * shape$kappa
    beta <- if (info$law == 3) alpha * shape$beta else shape$beta
    if (kappa < 2 * beta) {
      mode <- acos(kappa / (2 * beta))
      scale <- c(1 / sqrt(2 * beta), mode / sqrt(4 * beta)) / sin(mode)
    } else {
      scale <- 1 / sqrt(kappa + c(-2, 2) * beta)
    }
  } else {
    # For ESAG and SESPC, kent_from_theta() returns |mu| as kappa and the minor axis first.
    G <- G[, c(1, 3, 2)]
    g <- sqrt(sum(theta[4:5]^2))
    lambda <- sqrt(1 + g^2) + g
    scale <- c(sqrt(lambda), 1 / sqrt(lambda)) / (alpha * shape$kappa)
  }
  list(G = G, mode = mode, scale = scale)
}

# Probability of the cells with centers (x, y) and sides `step` under the density f of the plane,
# by the three-point Gauss rule in each direction. A cell for which this differs by more than
# 0.3% from the density at the center times the area is divided into 3 x 3 cells, which are
# computed in the same way, down to `depth` divisions.
cell_mass <- function(f, x, y, step, depth) {
  u <- rep(c(-1, 0, 1), 3)
  v <- rep(c(-1, 0, 1), each = 3)
  node <- sqrt(3 / 5) / 2
  value <- matrix(f(rep(x, each = 9) + u * node * step[1],
                    rep(y, each = 9) + v * node * step[2]), 9) * prod(step)
  mass <- colSums(value * (c(5, 8, 5)[u + 2] * c(5, 8, 5)[v + 2] / 324))
  rough <- which(abs(mass - value[5, ]) > 0.003 * mass & mass > 1e-10)
  if (depth > 0 && length(rough)) {
    parts <- cell_mass(f, rep(x[rough], each = 9) + u * step[1] / 3,
                       rep(y[rough], each = 9) + v * step[2] / 3, step / 3, depth - 1)
    mass[rough] <- colSums(matrix(parts, 9))
  }
  mass
}

# Curves around the region of highest density with probability `level`, or NULL if the region is
# not resolved. The density is symmetric about the plane of G[, 1] and G[, 2] and about the plane
# of G[, 1] and G[, 3]; mode and scale say where the grid starts, see component_frame().
#
# The density is evaluated on an n x n grid in the tangent plane at G[, 1]. The cells are taken in
# the order of decreasing density until their probability reaches `level`, and the region is the
# set of these cells. The grid is then fitted to the region, of which it covers twice the extent
# and at most the whole sphere, until it changes by less than a factor 1.5. If the region has two
# parts far from each other, one on each side of G[, 1] along G[, 2], the grid covers the part on
# the side of G[, 2] and the other part is its mirror image (twin). The region is not resolved if
# 20 grids do not settle this, or if the probabilities of the cells do not add up.
region_curves <- function(logdens, G, mode, scale, level, n) {
  density <- function(x, y) exp(logdens(from_plane(x, y, G))) * area_factor(sqrt(x^2 + y^2))
  edge <- seq_len(n) %in% c(1, n)
  border <- rep(edge, n) | rep(edge, each = n)
  i <- 2:(n - 1)
  # The grid covers x from box[1] to box[2] and y from -box[3] to box[3]. It starts with 1.5 times
  # the extent that the region would have for a normal distribution.
  half <- pmin(1.5 * sqrt(-2 * log(1 - level)) * scale, pi)
  box <- c(mode - half[1], min(mode + half[1], pi), half[2])
  if (box[1] <= 0) box[1] <- -box[2]
  for (pass in 1:20) {
    twin <- box[1] > 0
    whole <- box[1] == -pi && box[3] == pi
    x <- seq(box[1], box[2], length.out = n)
    y <- seq(-box[3], box[3], length.out = n)
    gx <- rep(x, n)
    gy <- rep(y, each = n)
    step <- c(x[2] - x[1], y[2] - y[1])
    l <- logdens(from_plane(gx, gy, G))
    d <- matrix(exp(l), n, n)
    mass <- d * area_factor(sqrt(gx^2 + gy^2)) * prod(step)
    # The density at the center is not enough for a cell if its density, or that of an adjacent
    # cell, differs by more than 0.6% from the mean of the four cells around it.
    rough <- matrix(FALSE, n, n)
    rough[i, i] <- abs(d[i - 1, i] + d[i + 1, i] + d[i, i - 1] + d[i, i + 1] - 4 * d[i, i]) >
      0.024 * d[i, i]
    rough[i, i] <- rough[i, i] | rough[i - 1, i] | rough[i + 1, i] | rough[i, i - 1] |
      rough[i, i + 1]
    rough <- which(rough & mass > 1e-10)
    mass[rough] <- cell_mass(density, gx[rough], gy[rough], step, 6)
    mass <- mass * (1 + twin)
    o <- order(l, decreasing = TRUE)
    last <- min(sum(cumsum(mass[o]) < level) + 1, n^2)
    inside <- l >= l[o[last]]
    reach <- range(abs(gx[inside]))
    top <- max(abs(gy[inside]))
    new <- c(mean(reach) + c(-1, 1) * (diff(reach) + 2 * step[1]), 2 * top + 2 * step[2])
    if (new[1] <= 0) new[1:2] <- c(-1, 1) * (2 * reach[2] + 2 * step[1])
    new <- pmax(pmin(new, pi), -pi)
    cut_off <- !whole && any(inside[border])
    change <- c(new[2] - new[1], new[3]) / c(box[2] - box[1], box[3])
    settled <- !cut_off && all(abs(log(change)) < log(1.5))
    if (settled) break
    box <- new
  }
  # The cells cannot hold more than the whole probability, and on the whole sphere they hold it.
  total <- sum(mass)
  if (!settled || total > 1.001 || (whole && total < max(level, 0.999))) return(NULL)
  # The contour is taken just below the density of the last cell: by symmetry other cells have the
  # same density, and contourLines() breaks a curve that passes through grid points.
  lines <- grDevices::contourLines(x, y, matrix(l, n, n),
                                   levels = l[o[last]] - 1e-6 * diff(range(l[inside])))
  if (twin) lines <- c(lines, lapply(lines, function(line) list(x = -line$x, y = line$y)))
  do.call(rbind, lapply(seq_along(lines), function(j) {
    p <- from_plane(lines[[j]]$x, lines[[j]]$y, G)
    data.frame(path = j, x = p[, 1], y = p[, 2], z = p[, 3])
  }))
}

# Region of highest density with probability `level` of every component of a solution of
# fit_mixture(), as closed curves on the sphere; for the contaminated models, of the primary and
# of the secondary subcomponent, the latter only if the component has one (SECOND_PART). The
# uniform component of ESAG+noise has no region.
component_regions <- function(fit, level = 0.5, n = 401) {
  if (!is.list(fit) || is.null(fit$model) || is.null(fit$theta)) {
    stop("fit must be a solution of fit_mixture()")
  }
  if (!is.numeric(level) || length(level) != 1 || is.na(level) || level <= 0 || level >= 1) {
    stop("level must be a number between 0 and 1")
  }
  if (!is.numeric(n) || length(n) != 1 || is.na(n) || n < 50 || n != round(n)) {
    stop("n must be a whole number, at least 50")
  }
  info <- model_info(fit$model)
  out <- list(data.frame(component = integer(0), part = character(0), path = integer(0),
                         x = numeric(0), y = numeric(0), z = numeric(0),
                         stringsAsFactors = FALSE))
  for (k in seq_len(nrow(fit$theta))) {
    theta <- fit$theta[k, 1:5, drop = FALSE]
    second <- info$contaminated && fit$theta[k, 6] < SECOND_PART
    for (part in c("primary", if (second) "secondary")) {
      alpha <- if (part == "primary") 1 else fit$theta[k, 7]
      frame <- component_frame(theta, info, alpha)
      logdens <- function(p) drop(cpp_logdens(theta, alpha, p, info$law))
      curves <- region_curves(logdens, frame$G, frame$mode, frame$scale, level, n)
      if (is.null(curves)) {
        warning("the region of component ", k, " (", part, ") is not resolved with n = ", n,
                " and is left out; use a larger n")
      } else {
        out <- c(out, list(data.frame(component = k, part = part, curves,
                                      stringsAsFactors = FALSE)))
      }
    }
  }
  do.call(rbind, out)
}

# The data on the unit sphere, drawn with rgl: filled points in the color of their cluster, open
# circles for the observations identified as scatter (gray for those of the uniform component),
# and the regions of component_regions(), solid for a component or primary subcomponent and dashed
# for a secondary subcomponent. Everything on the sphere is drawn in this order without writing to
# the depth buffer, and the polygon offset keeps the sphere itself behind it.
plot_sphere <- function(y, fit, level = 0.5, col = NULL, add = FALSE, n = 401) {
  if (!requireNamespace("rgl", quietly = TRUE)) stop("plot_sphere() needs the package rgl")
  y <- check_data(y)
  regions <- component_regions(fit, level, n)
  if (nrow(y) != length(fit$cluster)) stop("y must be the data of the fit")
  if (is.null(col)) {
    col <- if (fit$K > 10) grDevices::rainbow(fit$K) else CLUSTER_COLORS[seq_len(fit$K)]
  }
  if (length(col) != fit$K) stop("col must have one color for each component")

  if (!add) {
    rgl::open3d(windowRect = c(50, 50, 850, 850))
    long <- seq(-pi, pi, length.out = 181)
    lat <- seq(-pi / 2, pi / 2, length.out = 91)
    rgl::surface3d(outer(cos(long), cos(lat)), outer(sin(long), cos(lat)),
                   outer(rep(1, 181), sin(lat)), col = "gray90", lit = FALSE, polygon_offset = 5)
    for (a in seq(-60, 60, 30) * pi / 180) {
      rgl::lines3d(cbind(cos(a) * cos(long), cos(a) * sin(long), sin(a)), col = "gray70",
                   depth_mask = FALSE)
    }
    for (a in seq(0, 150, 30) * pi / 180) {
      rgl::lines3d(cbind(cos(long) * cos(a), cos(long) * sin(a), sin(long)), col = "gray70",
                   depth_mask = FALSE)
    }
    # The mean direction of the data faces the viewer and the third axis points upwards. The small
    # shift keeps this defined when the mean direction is a pole.
    front <- colMeans(y) + c(1e-8, 0, 0)
    front <- front / sqrt(sum(front^2))
    side <- sqrt(sum(front[1:2]^2))
    right <- c(-front[2], front[1], 0) / side
    up <- c(-front[3] * front[1:2], side^2) / side
    rgl::view3d(userMatrix = rbind(cbind(rbind(right, up, front), 0), c(0, 0, 0, 1)), fov = 0,
                zoom = 0.7)
  }

  dots <- function(rows, colors, size) {
    rgl::points3d(y[rows, , drop = FALSE], col = colors, size = size, point_antialias = TRUE,
                  depth_mask = FALSE)
  }
  colors <- c("gray40", col)[fit$cluster + 1]
  flagged <- fit$scatter
  if (any(!flagged)) dots(!flagged, colors[!flagged], 6)
  if (any(flagged)) {
    dots(flagged, colors[flagged], 9)
    dots(flagged, "gray90", 5)
  }

  # rgl has no line types: a dashed curve is every other stretch of the curve. Each curve lies on
  # a wider white one, which sets it off from the points.
  for (curve in split(regions, regions[c("component", "part", "path")], drop = TRUE)) {
    p <- as.matrix(curve[c("x", "y", "z")])
    i <- seq_len(nrow(p) - 1)
    if (curve$part[1] == "secondary") {
      s <- cumsum(c(0, sqrt(rowSums(diff(p)^2))))
      dash <- min(0.05, s[length(s)] / 40)
      i <- i[floor((s[-1] + s[-length(s)]) / (2 * dash)) %% 2 == 0]
    }
    p <- p[rbind(i, i + 1), ]
    rgl::segments3d(p, col = "white", lwd = 4, depth_mask = FALSE)
    rgl::segments3d(p, col = col[curve$component[1]], lwd = 2, depth_mask = FALSE)
  }
  invisible(regions)
}
