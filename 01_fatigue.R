# Fatigue development: B * P + H + A * W + T:(A * W) + (1 + B + P || participant).
source("common.R")
d0 <- read_rings()
# Build sum-coded time interactions; common.R removes T = (27*B + 4*P)/31.
rhs <- ~ B * P + H + A * W + T * (A * W)

for (source in c("TB", "ECR", "AD", "Borg")) {
  d <- d0
  d$Y <- if (source == "Borg") d$borg_cr10 else log(d[[paste0("dimitrov_", source, "_ratio")]])
  d <- d[!is.na(d$Y), ]
  h_mean <- mean(1 - exp(-(d$ring_order - 1) / 10))
  d$H <- 1 - exp(-(d$ring_order - 1) / 10) - h_mean
  ordinal <- source == "Borg"
  prior <- function(terms, y) {
    sd <- rep(if (ordinal) 1 else .7, length(terms))
    sd[grepl("A|W", terms)] <- if (ordinal) .7 else .5
    sd[grepl("T:|:T|B:P", terms)] <- if (ordinal) .7 else .35
    list(mean = rep(0, length(terms)), sd = sd,
         tau = rep(if (ordinal) 1 else .8, 3), sigma = 1)
  }
  folder <- file.path("results", "fatigue", source)
  fit <- fit_model(d, "Y", rhs, ~ 1 + B + P, if (ordinal) 3L else 1L,
                   "identity", prior, folder, warmup = 800, sampling = 1200,
                   seed = 20261019 + sum(utf8ToInt(source)))
  fit$h_mean <- h_mean
  saveRDS(fit, file.path(folder, "posterior.rds"))
  fatigue_mean <- function(grid) {
    mu <- predict_mean(fit, grid)
    if (ordinal) mu else exp(mu + fit$sigma^2 / 2)
  }
  grid_at <- function(ring) {
    g <- condition_grid()
    g$B <- ((ring - 1) %/% 9 + 1 - 4) / 3
    g$P <- ((ring - 1) %% 9 + 1 - 5) / 4
    g$T <- (ring - 32) / 31
    g$H <- 1 - exp(-(ring - 1) / 10) - h_mean
    g
  }
  curve <- sapply(1:63, function(r) rowMeans(fatigue_mean(grid_at(r))))
  write.csv(data.frame(ring_order = 1:63, t(apply(curve, 2, summarize))),
            file.path(folder, "timecourse.csv"), row.names = FALSE)
  change <- function(a, b) if (ordinal) a - b else 100 * (a / b - 1)
  contrasts <- list(whole_task = change(curve[, 63], curve[, 1]),
                    block_1 = change(curve[, 9], curve[, 1]),
                    block_7 = change(curve[, 63], curve[, 55]),
                    mean_boundary = rowMeans(change(curve[, seq(10, 55, 9)], curve[, seq(9, 54, 9)])))
  write.csv(data.frame(contrast = names(contrasts),
                       unit = if (ordinal) "CR10 points" else "percent",
                       do.call(rbind, lapply(contrasts, summarize))),
            file.path(folder, "changes.csv"), row.names = FALSE)
  grid <- grid_at(32)
  mu <- fatigue_mean(grid)
  write.csv(data.frame(A = grid$A, W = grid$W, t(apply(mu, 2, summarize))),
            file.path(folder, "condition_levels.csv"), row.names = FALSE)
}
