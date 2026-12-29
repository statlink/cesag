library(cesag)

# Two elongated clusters in which 10% of the points come from the secondary subcomponents.
par <- list(mu = 5 * rbind(c(-0.927, -0.282, 0.249), c(-0.886, -0.008, -0.464)),
            gamma = rbind(c(1, 1), c(-1, 1)), delta = c(0.9, 0.9), alpha = c(0.3, 0.3))
set.seed(1)
x <- cesag:::r_mixture(400, "CESAG-VV", c(0.5, 0.5), par)

# Number of components and CESAG model chosen by BIC.
res <- select_mixture(x$y, K_max = 3)
res$best[c("model", "K", "prob", "par", "BIC")]
table(true = x$cluster, estimated = res$best$cluster)
table(true = x$scatter, estimated = res$best$scatter)

# The number of components that the other models choose for the same data.
models <- c("ESAG", "KMM", "CKMM", "CKMM-S", "SESPC", "ESAG+noise")
others <- select_mixture(x$y, K_max = 3, model = models)
do.call(rbind, lapply(split(others$table, others$table$model), function(t) t[which.min(t$BIC), ]))

# Earthquakes near Fiji with three components (Fig. 8 of the paper).
lat <- quakes$lat * pi / 180
long <- quakes$long * pi / 180
y <- cbind(cos(lat) * cos(long), cos(lat) * sin(long), sin(lat))
fiji <- fit_mixture(y, K = 3, model = "CESAG")
fiji$model
fiji$BIC - fit_mixture(y, K = 3, model = "ESAG")$BIC
table(cluster = fiji$cluster, scatter = fiji$scatter)
