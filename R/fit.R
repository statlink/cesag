# Fitting and model selection.

# Models nested in each model. Their solutions with the same K are starting values, and candidates
# as they are, so that the log-likelihood of a model is not below that of a model nested in it, up
# to about 1e-8 per observation.
NESTED <- list(`ESAG+noise` = "ESAG", `CESAG-EE` = "ESAG", `CESAG-EV` = "CESAG-EE",
               `CESAG-VE` = "CESAG-EE", `CESAG-VV` = c("CESAG-EV", "CESAG-VE"),
               CKMM = "KMM", `CKMM-S` = "KMM")

# "CESAG" stands for the four CESAG models.
expand_models <- function(model) {
  cesag <- grep("^CESAG", MODELS, value = TRUE)
  models <- unique(unlist(lapply(model, function(m) if (m == "CESAG") cesag else m)))
  unknown <- setdiff(models, MODELS)
  if (length(unknown)) stop("unknown model: ", paste(unknown, collapse = ", "))
  models
}

with_nested <- function(models) {
  repeat {
    larger <- union(models, unlist(NESTED[models]))
    if (length(larger) == length(models)) return(MODELS[MODELS %in% models])
    models <- larger
  }
}

# Standard deviation along the minor axis at high concentration. With data recorded to a known
# precision, em_control(min_width = ) discards solutions with a component narrower than that.
component_width <- function(theta, model) {
  size <- sqrt( Rfast::rowsums(theta[, 1:3, drop = FALSE]^2) )
  g <- sqrt( Rfast::rowsums(theta[, 4:5, drop = FALSE]^2) )
  if (model_info(model)$kent) return(1 / sqrt(size * (1 + RHO_MAX * tanh(g))))
  1 / (size * sqrt(sqrt(1 + g^2) + g))
}

# Starting values from a partition: one distribution fitted to each cluster.
values_from_partition <- function(y, cluster, K, model) {
  info <- model_info(model)
  fit <- function(k) fit_component(y[cluster == k, , drop = FALSE], info$law)
  theta <- t(vapply(seq_len(K), fit, numeric(5)))
  if (info$contaminated) theta <- cbind(theta, 0.9, 0.5)
  prob <- tabulate(cluster, K) / length(cluster)
  if (info$noise) prob <- c(0.95 * prob, 0.05)
  list(prob = prob, theta = theta)
}

# Values of a model from the solution of a model nested in it. The weight of the secondary
# subcomponents, or of the uniform component, is small for a start, and negligible to reproduce the
# solution itself.
values_from_nested <- function(fit, model, negligible = FALSE) {
  info <- model_info(model)
  theta <- fit$theta
  prob <- fit$prob
  if (info$contaminated && ncol(theta) == 5) {
    theta <- cbind(theta, if (negligible) 1 - 1e-8 else 0.99, 0.9)
  }
  if (info$noise) {
    noise <- if (negligible) 1e-10 else 0.05
    prob <- c((1 - noise) * prob, noise)
  }
  list(prob = prob, theta = theta)
}

# Best solution over the starting partitions and the solutions of the nested models, or NULL.
best_run <- function(y, K, model, partitions, nested, control) {
  partitions <- Filter(function(cl) min(tabulate(cl, K)) > control$min_size, partitions)
  starts <- lapply(partitions, function(cl) {
    tryCatch(values_from_partition(y, cl, K, model), error = function(e) NULL)
  })
  starts <- c(Filter(Negate(is.null), starts), lapply(nested, values_from_nested, model = model))
  as_is <- lapply(nested, values_from_nested, model = model, negligible = TRUE)
  jobs <- c(lapply(starts, c, list(max_iter = control$max_iter)),
            lapply(as_is, c, list(max_iter = 1)))
  run <- function(s) em_run(y, model, s$prob, s$theta, control$tol, s$max_iter)
  runs <- if (control$cores > 1 && .Platform$OS.type != "windows") {
    parallel::mclapply(jobs, run, mc.cores = control$cores, mc.preschedule = FALSE)
  } else {
    lapply(jobs, run)
  }
  best <- NULL
  for (fit in runs) {
    if (inherits(fit, "try-error")) stop("an EM run failed: ", fit)
    if (is.null(fit) || (!is.null(best) && fit$loglik <= best$loglik)) next
    cluster <- max.col(fit$tau, ties.method = "first")
    if (min(tabulate(cluster, K)) <= control$min_size) next
    if (min(component_width(fit$theta, model)) < control$min_width) next
    best <- fit
  }
  best
}

par_from_theta <- function(model, theta) {
  info <- model_info(model)
  if (info$kent) {
    kent <- lapply(seq_len(nrow(theta)), function(k) kent_from_theta(theta[k, ]))
    par <- list(kappa = vapply(kent, `[[`, 0, "kappa"), beta = vapply(kent, `[[`, 0, "beta"),
                G = lapply(kent, `[[`, "G"))
  } else {
    par <- list(mu = unname(theta[, 1:3, drop = FALSE]), gamma = unname(theta[, 4:5, drop = FALSE]))
  }
  if (info$contaminated) par <- c(par, list(delta = theta[, 6], alpha = theta[, 7]))
  par
}

theta_from_par <- function(model, par) {
  info <- model_info(model)
  theta <- if (info$kent) {
    kent <- function(k) kent_to_theta(par$kappa[k], par$beta[k], par$G[[k]])
    t(vapply(seq_along(par$kappa), kent, numeric(5)))
  } else {
    cbind(par$mu, par$gamma)
  }
  if (info$contaminated) theta <- cbind(theta, par$delta, par$alpha)
  theta
}

# Clusters, scatter points and information criteria of a solution.
complete_fit <- function(fit, model, K) {
  info <- model_info(model)
  n <- nrow(fit$tau)
  cluster <- max.col(fit$tau, ties.method = "first")
  scatter <- if (info$contaminated) fit$nu[cbind(seq_len(n), cluster)] < 0.5 else cluster > K
  cluster[cluster > K] <- 0L
  tau <- fit$tau[fit$tau > 0]
  bic <- -2 * fit$loglik + n_par(model, K) * log(n)
  list(model = model, K = K, prob = fit$prob, par = par_from_theta(model, fit$theta),
       loglik = fit$loglik, n_par = n_par(model, K), BIC = bic,
       ICL = bic - 2 * sum(tau * log(tau)), cluster = cluster, scatter = scatter,
       tau = fit$tau, nu = fit$nu, theta = fit$theta)
}

# All mixtures with K in `orders`, for the given models and the models nested in them.
fit_all <- function(y, orders, models, control) {
  y <- check_data(y)
  shared <- lapply(orders, function(K) start_partitions(y, K, control$n_random))
  fits <- list()
  for (model in with_nested(models)) {
    fits[[model]] <- vector("list", max(orders))
    for (i in seq_along(orders)) {
      K <- orders[i]
      partitions <- shared[[i]]
      previous <- if (K > 1) fits[[model]][[K - 1]]
      if (!is.null(previous)) {
        assigned <- max.col(previous$tau[, seq_len(K - 1), drop = FALSE], ties.method = "first")
        for (split in split_partitions(y, assigned, control$min_size)) {
          partitions <- add_partition(partitions, split, K)
        }
      }
      nested <- Filter(Negate(is.null), lapply(fits[NESTED[[model]]], function(f) f[[K]]))
      best <- best_run(y, K, model, partitions, nested, control)
      if (!is.null(best)) fits[[model]][[K]] <- complete_fit(best, model, K)
    }
  }
  fits
}

check_order <- function(K) {
  if (length(K) != 1 || is.na(K) || K < 1 || K != round(K)) stop("K must be a positive integer")
}

# Mixture with K components. model is one or several of MODELS, or "CESAG" for its four models; of
# several, the one with the lowest criterion is returned.
fit_mixture <- function(y, K, model = "CESAG", criterion = c("BIC", "ICL"),
                        control = em_control()) {
  criterion <- match.arg(criterion)
  check_order(K)
  models <- expand_models(model)
  fits <- lapply(fit_all(y, K, models, control)[models], function(f) f[[K]])
  fits <- Filter(Negate(is.null), fits)
  if (!length(fits)) stop("no valid solution")
  fits[[which.min(vapply(fits, `[[`, 0, criterion))]]
}

# Mixtures with 1, ..., K_max components for one or several models. Returns the solution with the
# lowest criterion, the table of all solutions, and all solutions as fits[[model]][[K]].
select_mixture <- function(y, K_max, model = "CESAG", criterion = c("BIC", "ICL"),
                           control = em_control()) {
  criterion <- match.arg(criterion)
  check_order(K_max)
  models <- expand_models(model)
  fits <- fit_all(y, seq_len(K_max), models, control)[models]
  rows <- lapply(unlist(fits, recursive = FALSE), function(f) {
    if (!is.null(f)) data.frame(f[c("model", "K", "loglik", "n_par", "BIC", "ICL")])
  })
  table <- do.call(rbind, unname(rows))
  if (is.null(table)) stop("no valid solution")
  s <- table[order(table[[criterion]], table$n_par)[1], ]
  list(best = fits[[s$model]][[s$K]], table = table, fits = fits)
}
