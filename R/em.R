# EM algorithm for a mixture with K components.
#
# theta has one row per component, (mu1, mu2, mu3, g1, g2), followed by (delta, alpha) for the
# contaminated models: delta is the submixture weight of the primary subcomponent and alpha the
# multiplier of the secondary one. For ESAG and SESPC, (g1, g2) is gamma; for Kent, see
# kent_from_theta(). For ESAG+noise, prob has K + 1 elements, the last for the uniform component.

# A model comes after the models nested in it.
MODELS <- c("ESAG", "SESPC", "KMM", "ESAG+noise", "CESAG-EE", "CESAG-EV", "CESAG-VE", "CESAG-VV",
            "CKMM", "CKMM-S")

ALPHA_RANGE <- c(0.01, 0.999)    # as in src/core.cpp
DELTA_MIN <- 0.5                 # the primary subcomponent has at least half of the weight

model_info <- function(model) {
  if (!model %in% MODELS) stop("unknown model: ", model)
  list(law = switch(model, SESPC = 1L, KMM = 2L, CKMM = 2L, `CKMM-S` = 3L, 0L),
       kent = grepl("KMM", model),
       contaminated = grepl("^C", model),
       noise = model == "ESAG+noise",
       common_delta = model %in% c("CESAG-EE", "CESAG-EV"),
       common_alpha = model %in% c("CESAG-EE", "CESAG-VE"))
}

n_par <- function(model, K) {
  info <- model_info(model)
  delta <- if (info$common_delta) 1 else K
  alpha <- if (info$common_alpha) 1 else K
  6 * K - 1 + info$noise + info$contaminated * (delta + alpha)
}

em_control <- function(n_random = 8,       # number of random starting partitions
                       tol = 1e-4,         # EM stops when the log-likelihood increases by less
                       max_iter = 500,     # maximum number of iterations
                       min_size = 10,      # every cluster must have more observations than this
                       min_width = 0,      # smallest width in radians, see component_width()
                       cores = 1) {        # EM runs in parallel by forking; not used on Windows
  list(n_random = n_random, tol = tol, max_iter = max_iter, min_size = min_size,
       min_width = min_width, cores = cores)
}

alpha_to_eta <- function(alpha) {
  p <- (alpha - ALPHA_RANGE[1]) / diff(ALPHA_RANGE)
  min(max(qlogis(min(max(p, 0), 1)), -30), 30)
}

eta_to_alpha <- function(eta) ALPHA_RANGE[1] + diff(ALPHA_RANGE) * plogis(eta)

# Maximizes the weighted log-likelihood of one component by BFGS with the exact gradient.
# x = (mu, g), or (mu, g, eta) when alpha is estimated too. The search uses scaled variables, so
# that it works at any concentration, and the result is never worse than the starting value.
maximize_component <- function(x, y, w1, w2, law, alpha, maxit, reltol = 1e-8) {
  g_max <- 5    # a Kent component hardly changes beyond this value of |g|
  kent <- law >= 2
  mu <- x[1:3]
  r <- sqrt(sum(mu^2))
  if (!(r >= 1e-150)) return(x)
  along <- if (kent) max(r, 1) else max(r / 2, 1)
  across <- if (r < 0.05) r else if (kent) max(sqrt(r), 1) else 1
  S <- cbind(along * mu / r, across * tangent_axes(mu))
  rest <- seq_along(x)[-(1:3)]
  to_x <- function(z) {
    p <- c(mu + drop(S %*% z[1:3]), x[rest] + z[rest])
    if (kent && (norm <- sqrt(sum(p[4:5]^2))) > g_max) p[4:5] <- p[4:5] * g_max / norm
    p
  }
  last <- NULL
  current <- NULL
  evaluate <- function(z) {
    if (!identical(z, last)) {
      res <- cpp_objective(to_x(z), y, w1, w2, law, alpha)
      grad <- res$gradient
      g <- x[4:5] + z[4:5]
      norm <- sqrt(sum(g^2))
      if (kent && norm > g_max) {
        grad[4:5] <- (g_max / norm) * (grad[4:5] - g / norm * sum(g / norm * grad[4:5]))
      }
      current <<- list(value = res$value, gradient = c(drop(crossprod(S, grad[1:3])), grad[rest]))
      last <<- z
    }
    current
  }
  z0 <- numeric(length(x))
  start <- evaluate(z0)$value
  if (!is.finite(start)) return(x)
  opt <- tryCatch(optim(z0, function(z) evaluate(z)$value, function(z) evaluate(z)$gradient,
                        method = "BFGS", control = list(maxit = maxit, reltol = reltol)),
                  error = function(e) NULL)
  if (is.null(opt) || !all(is.finite(opt$par))) return(x)
  new <- to_x(opt$par)
  value <- cpp_objective(new, y, w1, w2, law, alpha)$value
  if (is.finite(value) && value <= start) new else x
}

# Maximum likelihood estimate of (mu, g) for a single ESAG, SESPC or Kent distribution.
fit_component <- function(y, law) {
  law <- min(law, 2L)
  w <- rep(1, nrow(y))
  m <- Rfast::colmeans(y)
  if (!(sqrt(sum(m^2)) > 1e-12)) m <- 1e-6 * y[1, ]
  rbar <- min(sqrt(sum(m^2)), 0.999)
  kappa <- max(rbar * (3 - rbar^2) / (1 - rbar^2), 1)
  x <- c((if (law == 2) kappa else sqrt(kappa)) * m / sqrt(sum(m^2)), 0, 0)
  for (i in 1:8) {
    new <- maximize_component(x, y, w, numeric(0), law, 1, 500, reltol = 1e-13)
    done <- max(abs(new - x)) < 1e-9 * max(1, sqrt(sum(x[1:3]^2)))
    x <- new
    if (done) break
  }
  x
}

# tau: posterior probabilities of the components; nu: posterior probability of the primary
# subcomponent given the component.
e_step <- function(y, info, prob, theta) {
  K <- nrow(theta)
  base <- theta[, 1:5, drop = FALSE]
  lcomp <- cpp_logdens(base, rep(1, K), y, info$law)
  nu <- NULL
  if (info$contaminated) {
    l1 <- sweep(lcomp, 2, log(theta[, 6]), "+")
    l2 <- sweep(cpp_logdens(base, theta[, 7], y, info$law), 2, log1p(-theta[, 6]), "+")
    m <- pmax(l1, l2)
    lcomp <- m + log(exp(l1 - m) + exp(l2 - m))
    nu <- exp(l1 - lcomp)
  }
  lw <- sweep(lcomp, 2, log(prob[seq_len(K)]), "+")
  if (info$noise) lw <- cbind(lw, log(prob[K + 1]) - log(4 * pi))
  m <- lw[cbind(seq_len(nrow(lw)), max.col(lw, ties.method = "first"))]
  logdens <- m + log(rowSums(exp(lw - m)))
  list(logdens = logdens, loglik = sum(logdens), tau = exp(lw - logdens), nu = nu)
}

update_common_alpha <- function(y, info, theta, w2) {
  base <- theta[, 1:5, drop = FALSE]
  q <- function(a) sum(w2 * cpp_logdens(base, rep(a, nrow(theta)), y, info$law))
  opt <- optimize(q, ALPHA_RANGE, maximum = TRUE, tol = 1e-6)
  if (is.finite(opt$objective) && opt$objective >= q(theta[1, 7])) opt$maximum else theta[1, 7]
}

m_step <- function(y, info, theta, es) {
  maxit <- 15
  K <- nrow(theta)
  tau <- es$tau[, seq_len(K), drop = FALSE]
  if (!info$contaminated) {
    for (k in seq_len(K)) {
      theta[k, 1:5] <- maximize_component(theta[k, 1:5], y, tau[, k], numeric(0), info$law, 1,
                                          maxit)
    }
    return(list(prob = colMeans(es$tau), theta = theta))
  }
  w1 <- tau * es$nu
  w2 <- tau - w1
  delta <- if (info$common_delta) sum(w1) / sum(tau) else colSums(w1) / colSums(tau)
  theta[, 6] <- pmin(pmax(delta, DELTA_MIN), 1 - 1e-8)
  for (k in seq_len(K)) {
    if (info$common_alpha) {
      theta[k, 1:5] <- maximize_component(theta[k, 1:5], y, w1[, k], w2[, k], info$law,
                                          theta[k, 7], maxit)
    } else {
      x <- maximize_component(c(theta[k, 1:5], alpha_to_eta(theta[k, 7])), y, w1[, k], w2[, k],
                              info$law, 0, maxit)
      theta[k, ] <- c(x[1:5], theta[k, 6], eta_to_alpha(x[6]))
    }
  }
  if (info$common_alpha) theta[, 7] <- update_common_alpha(y, info, theta, w2)
  list(prob = colMeans(es$tau), theta = theta)
}

# One EM run from given starting values. Returns NULL if a component vanishes.
em_run <- function(y, model, prob, theta, tol, max_iter) {
  info <- model_info(model)
  K <- nrow(theta)
  best <- NULL
  previous <- -Inf
  for (iter in seq_len(max_iter)) {
    es <- e_step(y, info, prob, theta)
    if (!is.finite(es$loglik)) return(NULL)
    if (is.null(best) || es$loglik > best$loglik) {
      best <- list(loglik = es$loglik, prob = prob, theta = theta, tau = es$tau, nu = es$nu)
    }
    if (es$loglik - previous <= tol || iter == max_iter) break
    previous <- es$loglik
    ms <- m_step(y, info, theta, es)
    prob <- ms$prob
    theta <- ms$theta
    if (min(prob[seq_len(K)]) * nrow(y) < 2) return(NULL)
  }
  best
}
