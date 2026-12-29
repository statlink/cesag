# Parameters, random generation and density of the mixtures.
#
# ESAG(mu, gamma): direction of X ~ N_3(mu, V) with V mu = mu and |V| = 1 (Paine et al., 2018).
# SESPC(mu, gamma): the same with a Cauchy vector (Tsagris and Alzeley, 2025).
# Kent(kappa, beta, G): G = (mean direction, major axis, minor axis), 2 beta < kappa.

RHO_MAX <- 1 - 2e-5    # largest value of 2 beta / kappa, as in src/core.cpp

to_sphere <- function(x) x / sqrt(rowSums(x^2))

check_data <- function(y) {
  y <- unname(as.matrix(y))
  if (ncol(y) != 3 || anyNA(y) || any(abs(rowSums(y^2) - 1) > 1e-6)) {
    stop("y must be an n x 3 matrix of unit vectors")
  }
  y
}

# 3 x 2 matrix of the tangent axes at mu (Paine et al., 2018). They are not defined when
# mu_2 = mu_3 = 0, so mu is moved off the first axis slightly.
tangent_axes <- function(mu) {
  len <- sqrt(sum(mu^2))
  if (len < 1e-150) {
    mu <- c(0, 0, 1e-150)
    len <- 1e-150
  }
  shift <- 1e-10 * min(len, 1)
  if (sqrt(mu[2]^2 + mu[3]^2) < shift) mu[2] <- shift
  m0 <- sqrt(mu[2]^2 + mu[3]^2)
  len <- sqrt(sum(mu^2))
  cbind(c(-m0^2, mu[1] * mu[2], mu[1] * mu[3]) / (m0 * len), c(0, -mu[3], mu[2]) / m0)
}

# Inverse of the matrix V of ESAG(mu, gamma).
esag_vinv <- function(mu, gamma) {
  xi <- tangent_axes(mu)
  a <- sqrt(1 + sum(gamma^2)) - 1
  diag(3) + xi %*% matrix(c(a + gamma[1], gamma[2], gamma[2], a - gamma[1]), 2) %*% t(xi)
}

# The EM algorithm uses (mu, g) for a Kent component: kappa = |mu|,
# 2 beta / kappa = RHO_MAX tanh|g|, and the major axis is at the angle atan2(g2, g1) / 2 from the
# first tangent axis.
kent_from_theta <- function(theta) {
  mu <- theta[1:3]
  g <- theta[4:5]
  kappa <- sqrt(sum(mu^2))
  psi <- atan2(g[2], g[1]) / 2
  axes <- tangent_axes(mu) %*% cbind(c(cos(psi), sin(psi)), c(-sin(psi), cos(psi)))
  list(kappa = kappa, beta = kappa * RHO_MAX * tanh(sqrt(sum(g^2))) / 2,
       G = unname(cbind(mu / kappa, axes)))
}

kent_to_theta <- function(kappa, beta, G) {
  if (2 * beta >= kappa) stop("2 beta must be less than kappa")
  major <- crossprod(tangent_axes(G[, 1]), G[, 2])
  psi <- atan2(major[2], major[1])
  size <- atanh(min(2 * beta / (kappa * RHO_MAX), 1 - 1e-12))
  c(kappa * G[, 1], size * c(cos(2 * psi), sin(2 * psi)))
}

r_esag <- function(n, mu, gamma) {
  #z <- matrix(rnorm(3 * n), n) %*% chol( solve(esag_vinv(mu, gamma)) )
  #to_sphere(sweep(z, 2, mu, "+"))
  z <- rangen::Rnorm.mat(n, 3) %*% chol( solve(esag_vinv(mu, gamma)) )
  to_sphere( Rfast::eachrow(2, mu, "+") )
}

r_sespc <- function(n, mu, gamma) {
  #z <- matrix(rnorm(3 * n), n) %*% chol(solve(esag_vinv(mu, gamma)))
  #to_sphere(sweep(z / sqrt(rchisq(n, 1)), 2, mu, "+"))
  z <- rangen::Rnorm.mat(n, 3) %*% chol( solve(esag_vinv(mu, gamma)) )
  to_sphere( Rfast::eachrow( z / sqrt(rchisq(n, 1) ), mu, "+") )
}

# Rejection sampler, also valid for 2 beta > kappa. The cosine of the angle to the mean direction
# is proposed from a truncated normal, or from an exponential when the center of the normal is far
# above 1; the angle phi from the major axis is then drawn given the cosine.
r_kent <- function(n, kappa, beta, G) {
  center <- if (beta > 0) kappa / (2 * beta) else Inf
  sdev <- if (beta > 0) 1 / sqrt(2 * beta) else 0
  normal <- beta > 0 && (center - 1) / sdev < 6
  y <- matrix(0, 0, 3)
  while (nrow(y) < n) {
    m <- max(2 * (n - nrow(y)), 64)
    p <- runif(m)
    if (normal) {
      lo <- pnorm((-1 - center) / sdev)
      hi <- pnorm((1 - center) / sdev)
      cosine <- pmin(pmax(center + sdev * qnorm(lo + p * (hi - lo)), -1), 1)
      log_accept <- 0
    } else {
      rate <- kappa - 2 * beta
      cosine <- 1 + log(p + (1 - p) * exp(-2 * rate)) / rate
      log_accept <- -beta * (1 - cosine)^2
    }
    x <- beta * (1 - cosine^2)
    keep <- log(runif(m)) < log_accept + log(besselI(x, 0, expon.scaled = TRUE))
    cosine <- cosine[keep]
    x <- x[keep]
    phi <- numeric(length(x))
    left <- seq_along(x)
    while (length(left)) {
      cand <- runif(length(left), 0, 2 * pi)
      ok <- log(runif(length(left))) < x[left] * (cos(2 * cand) - 1)
      phi[left[ok]] <- cand[ok]
      left <- left[!ok]
    }
    sine <- sqrt(pmax(1 - cosine^2, 0))
    y <- rbind(y, cbind(cosine, sine * cos(phi), sine * sin(phi)) %*% t(G))
  }
  unname(y[seq_len(n), , drop = FALSE])
}

# Checks prob and par and returns the parameters as theta.
check_mixture <- function(model, prob, par) {
  theta <- theta_from_par(model, par)
  size <- nrow(theta) + model_info(model)$noise
  if (length(prob) != size) stop("prob must have ", size, " elements")
  theta
}

# n observations from a mixture. prob and par have the form of the output of fit_mixture():
#   ESAG, SESPC, ESAG+noise: par = list(mu = K x 3 matrix, gamma = K x 2 matrix);
#   KMM: par = list(kappa, beta, G = list of K 3 x 3 matrices);
#   contaminated models: also delta and alpha, of length K.
# For ESAG+noise, prob has K + 1 elements, the last for the uniform component.
# Returns the data y, the cluster of each observation (0 for the uniform component), and scatter,
# TRUE for an observation from a secondary subcomponent or the uniform component.
r_mixture <- function(n, model, prob, par) {
  info <- model_info(model)
  K <- nrow(check_mixture(model, prob, par))
  cluster <- sample.int(length(prob), n, replace = TRUE, prob = prob)
  scatter <- cluster > K
  y <- matrix(0, n, 3)
  if (any(scatter)) y[scatter, ] <- to_sphere(matrix(rnorm(3 * sum(scatter)), ncol = 3))
  draw <- function(m, k, alpha) {
    if (info$kent) {
      beta <- if (model == "CKMM-S") alpha * par$beta[k] else par$beta[k]
      return(r_kent(m, alpha * par$kappa[k], beta, par$G[[k]]))
    }
    sampler <- if (model == "SESPC") r_sespc else r_esag
    sampler(m, alpha * par$mu[k, ], par$gamma[k, ])
  }
  for (k in seq_len(K)) {
    own <- which(cluster == k)
    second <- if (info$contaminated) runif(length(own)) > par$delta[k] else logical(length(own))
    if (any(!second)) y[own[!second], ] <- draw(sum(!second), k, 1)
    if (any(second)) y[own[second], ] <- draw(sum(second), k, par$alpha[k])
    scatter[own] <- second
  }
  cluster[cluster > K] <- 0L
  list(y = y, cluster = cluster, scatter = scatter)
}

# Density of a mixture at the rows of y; prob and par as in r_mixture().
d_mixture <- function(y, model, prob, par, log = FALSE) {
  theta <- check_mixture(model, prob, par)
  logdens <- e_step(check_data(y), model_info(model), prob, theta)$logdens
  if (log) logdens else exp(logdens)
}
