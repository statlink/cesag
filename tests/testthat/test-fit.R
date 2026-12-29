par <- list(mu = 5 * rbind(c(-0.927, -0.282, 0.249), c(-0.886, -0.008, -0.464)),
            gamma = rbind(c(1, 1), c(-1, 1)), delta = c(0.9, 0.9), alpha = c(0.3, 0.3))
set.seed(1)
x <- cesag:::r_mixture(300, "CESAG-VV", c(0.5, 0.5), par)
control <- em_control(n_random = 2)

test_that("fit_mixture returns a consistent solution", {
  fit <- fit_mixture(x$y, K = 2, model = "CESAG-EE", control = control)
  expect_equal(fit$model, "CESAG-EE")
  expect_equal(dim(fit$par$mu), c(2, 3))
  expect_equal(sum(fit$prob), 1)
  expect_equal(fit$BIC, -2 * fit$loglik + 13 * log(300))
  d <- cesag:::d_mixture(x$y, fit$model, fit$prob, fit$par, log = TRUE)
  expect_equal(sum(d), fit$loglik)
  agree <- mean(fit$cluster == x$cluster)
  expect_gt(max(agree, 1 - agree), 0.8)
})

test_that("select_mixture returns the solution with the lowest criterion", {
  res <- select_mixture(x$y, K_max = 2, model = c("ESAG", "CESAG-EE"), control = control)
  expect_equal(nrow(res$table), 4)
  expect_equal(res$best$BIC, min(res$table$BIC))
  for (K in 1:2) {
    expect_gte(res$fits[["CESAG-EE"]][[K]]$loglik, res$fits[["ESAG"]][[K]]$loglik - 1e-4)
  }
})

test_that("invalid input is refused", {
  expect_error(fit_mixture(2 * x$y, K = 2), "unit vectors")
  expect_error(fit_mixture(x$y, K = 1.5), "positive integer")
  expect_error(select_mixture(x$y, K_max = 0), "positive integer")
  expect_error(fit_mixture(x$y, K = 1, model = "other"), "unknown model")
})
