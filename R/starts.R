# Starting partitions of the EM algorithm. None of them depends on the coordinate axes.

# Coordinates in the tangent plane at the mean direction (logarithm map).
tangent_coordinates <- function(y) {
  m <- Rfast::colmeans(y)
  if (sqrt(sum(m^2)) <= 1e-3) m <- eigen(crossprod(y), symmetric = TRUE)$vectors[, 1]
  m <- m / sqrt(sum(m^2))
  uv <- y %*% tangent_axes(m)
  r <- sqrt( Rfast::rowsums(uv^2) )
  r[r < 1e-12] <- 1
  acos(pmin(pmax(drop(y %*% m), -1), 1)) * uv / r
}

# Gaussian mixture in the tangent plane, in the principal axes of the points.
gaussian_partition <- function(y, K) {
  mclustBIC <- mclust::mclustBIC    # Mclust() looks for it here
  models <- c("EII", "VII", "EEE", "VEE", "EVE", "VVE", "EEV", "VEV", "EVV", "VVV")
  x <- tangent_coordinates(y)
  x <- sweep(x, 2, Rfast::colmeans(x))
  x <- x %*% eigen(crossprod(x), symmetric = TRUE)$vectors
  for (j in 1:2) if (x[which.max(abs(x[, j])), j] < 0) x[, j] <- -x[, j]
  fit <- suppressWarnings(mclust::Mclust(x, G = K, modelNames = models, verbose = FALSE))
  fit$classification
}

# k-means without the 15% of the points that are farthest from their tenth nearest neighbor.
trimmed_partition <- function(y, K) {
  far <- apply(as.matrix(dist(y)), 1, function(d) sort(d, partial = 11)[11])
  keep <- rank(far, ties.method = "first") <= round(0.85 * nrow(y))
  centers <- kmeans(y[keep, , drop = FALSE], K, nstart = 20, iter.max = 50)$centers
  max.col(y %*% t(to_sphere(centers)), ties.method = "first")
}

# Centers drawn as in k-means++, each point assigned to the nearest one.
random_partition <- function(y, K) {
  n <- nrow(y)
  centers <- sample.int(n, 1)
  d <- pmax(1 - drop(y %*% y[centers, ]), 0)
  for (j in seq_len(K - 1)) {
    centers <- c(centers, if (sum(d) > 0) sample.int(n, 1, prob = d) else sample.int(n, 1))
    d <- pmin(d, pmax(1 - drop(y %*% y[centers[j + 1], ]), 0))
  }
  max.col(y %*% t(y[centers, , drop = FALSE]), ties.method = "first")
}

# TRUE if two partitions are equal up to the labels.
same_partition <- function(a, b) {
  tab <- table(a, b) > 0
  all( Rfast::rowsums(tab) == 1 ) && all( Rfast::colsums(tab) == 1 )
}

# Adds a partition into K clusters unless the list already has it.
add_partition <- function(partitions, cluster, K) {
  if (length(unique(cluster)) != K) return(partitions)
  if (any(vapply(partitions, same_partition, logical(1), b = cluster))) return(partitions)
  c(partitions, list(as.integer(cluster)))
}

start_partitions <- function(y, K, n_random) {
  if (K == 1) return(list(rep(1L, nrow(y))))
  methods <- list(function() kmeans(y, K, nstart = 20, iter.max = 50)$cluster,
                  function() cutree(hclust(dist(y), method = "ward.D2"), K),
                  function() trimmed_partition(y, K),
                  function() gaussian_partition(y, K))
  out <- list()
  for (method in methods) out <- add_partition(out, tryCatch(method(), error = function(e) NULL), K)
  for (i in seq_len(n_random)) out <- add_partition(out, random_partition(y, K), K)
  out
}

# Partitions obtained by splitting one cluster of a solution with one component less.
split_partitions <- function(y, cluster, min_size) {
  K <- max(cluster)
  out <- list()
  for (j in seq_len(K)) {
    own <- which(cluster == j)
    if (length(own) < 2 * (min_size + 1)) next
    km <- tryCatch(kmeans(y[own, , drop = FALSE], 2, nstart = 5, iter.max = 50),
                   error = function(e) NULL)
    if (is.null(km)) next
    cl <- cluster
    cl[own[km$cluster == 2]] <- K + 1L
    out <- c(out, list(as.integer(cl)))
  }
  out
}
