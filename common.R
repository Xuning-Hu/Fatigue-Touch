library(cmdstanr)
library(posterior)
options(contrasts = c("contr.sum", "contr.poly"))

work <- tempdir()
file.copy("mixed.stan", file.path(work, "mixed.stan"), overwrite = TRUE)
model <- cmdstan_model(file.path(work, "mixed.stan"))

read_rings <- function(derived = FALSE) {
  if (derived) {
    connection <- pipe(paste(shQuote(Sys.getenv("PYTHON", "python")), "prepare_metrics.py"), open = "r")
    d <- read.csv(connection)
    close(connection)
  } else d <- read.csv("data/ring_measures.csv", fileEncoding = "UTF-8-BOM")
  d <- d[order(d$participant_id, d$ring_order), ]
  d$A <- factor(d$A_deg, levels = c(15, 30, 45))
  d$W <- factor(d$W_deg, levels = c(1.5, 2.5, 3.5))
  d$B <- (d$block - 4) / 3
  d$P <- (d$within_block_position - 5) / 4
  d$T <- (d$ring_order - 32) / 31
  d
}

decompose <- function(d, source) {
  F <- if (source == "Borg") d$borg_cr10 else log(d[[paste0("dimitrov_", source, "_ratio")]]) / log(1.1)
  person <- tapply(F, d$participant_id, mean, na.rm = TRUE)
  d$FW <- F - person[as.character(d$participant_id)]
  d$FB <- person[as.character(d$participant_id)] - mean(person)
  scales <- c(FW = sd(d$FW, na.rm = TRUE), FB = sd(person))
  d$FW <- d$FW / scales["FW"]
  d$FB <- d$FB / scales["FB"]
  list(data = d, scales = scales)
}

summarize <- function(x) {
  p <- mean(x > 0)
  c(estimate = mean(x), lower = unname(quantile(x, .025)), upper = unname(quantile(x, .975)),
    Pr_positive = p, P_dir = if (mean(x) >= 0) p else 1 - p)
}

fit_model <- function(d, outcome, rhs, random, family, transform, prior, folder,
                      fatigue_scales = c(FW = 1, FB = 1), ar = FALSE,
                      standardized = TRUE, warmup = 1000, sampling = 1500, seed = 20261020) {
  columns <- c(outcome, all.vars(rhs), all.vars(random))
  d <- d[complete.cases(d[, columns]), ]
  X <- model.matrix(rhs, d)
  X <- X[, colnames(X) != "T", drop = FALSE]
  if (family == 3) X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  Z <- model.matrix(random, d)
  y <- switch(transform, identity = d[[outcome]], log = log(d[[outcome]]),
              log1p = log1p(d[[outcome]] / 100))
  center <- if (family == 1 && standardized) mean(y) else 0
  scale <- if (family == 1 && standardized) sd(y) else 1
  priors <- prior(colnames(X), y)
  id <- as.integer(factor(d$participant_id))
  prev <- c(0L, head(seq_len(nrow(d)), -1))
  prev[c(TRUE, diff(id) != 0)] <- 0L
  gap <- c(1L, diff(d$ring_order))
  gap[prev == 0] <- 1L
  dat <- list(N = nrow(d), K = ncol(X), J = max(id), L = ncol(Z), family = family,
              ar = as.integer(ar), C = 11L, X = X, Z = Z, id = id,
              prev = as.integer(prev), gap = as.integer(gap), y = (y - center) / scale,
              successes = if (family == 2) as.integer(d$successes) else rep(0L, nrow(d)),
              trials = if (family == 2) as.integer(d$trials) else rep(0L, nrow(d)),
              category = if (family == 3) as.integer(y) + 1L else rep(1L, nrow(d)),
              beta_mean = priors$mean, beta_sd = priors$sd,
              tau_sd = priors$tau, sigma_sd = priors$sigma)
  fit <- model$sample(data = dat, seed = seed, chains = 4, parallel_chains = 4,
                      iter_warmup = warmup, iter_sampling = sampling, adapt_delta = .97,
                      max_treedepth = 12, metric = "dense_e", refresh = 100,
                      output_dir = work)
  variables <- c("beta", "tau", "b0", "z_slope", if (family == 1) "sigma",
                 if (family == 3) "cutpoints", if (ar) "rho")
  draws <- as.matrix(fit$draws(variables, format = "draws_matrix"))
  beta <- draws[, paste0("beta[", seq_len(ncol(X)), "]"), drop = FALSE]
  colnames(beta) <- colnames(X)
  sigma <- if (family == 1) draws[, "sigma[1]"] * scale else 0
  cuts <- if (family == 3) draws[, paste0("cutpoints[", 1:10, "]"), drop = FALSE] else NULL
  result <- list(beta = beta, sigma = sigma, cutpoints = cuts, center = center, scale = scale,
                 family = family, transform = transform, rhs = rhs, fatigue_scales = fatigue_scales,
                 outcome = outcome, N = nrow(d), participants = max(id), ar1 = ar)
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  saveRDS(result, file.path(folder, "posterior.rds"))
  write.csv(fit$summary(variables), file.path(folder, "sampling.csv"), row.names = FALSE)
  write.csv(as.data.frame(fit$diagnostic_summary()), file.path(folder, "diagnostics.csv"), row.names = FALSE)
  write.csv(data.frame(term = colnames(X), mean = priors$mean, sd = priors$sd),
            file.path(folder, "fixed_priors.csv"), row.names = FALSE)
  write.csv(data.frame(term = colnames(Z), half_normal_sd = priors$tau),
            file.path(folder, "random_priors.csv"), row.names = FALSE)
  coefficients <- beta * scale
  if (family != 3) coefficients[, "(Intercept)"] <- coefficients[, "(Intercept)"] + center
  for (component in c("FW", "FB")) {
    selected <- grepl(component, colnames(coefficients), fixed = TRUE)
    coefficients[, selected] <- coefficients[, selected, drop = FALSE] / fatigue_scales[component]
  }
  table <- data.frame(term = colnames(coefficients), t(apply(coefficients, 2, summarize)))
  write.csv(table, file.path(folder, "coefficients.csv"), row.names = FALSE)
  tau <- draws[, paste0("tau[", seq_len(ncol(Z)), "]"), drop = FALSE] * scale
  if ("FW" %in% colnames(Z)) tau[, colnames(Z) == "FW"] <- tau[, colnames(Z) == "FW"] / fatigue_scales["FW"]
  write.csv(data.frame(term = colnames(Z), t(apply(tau, 2, summarize))),
            file.path(folder, "random_effects.csv"), row.names = FALSE)
  result
}

predict_mean <- function(fit, grid) {
  X <- model.matrix(fit$rhs, grid)[, colnames(fit$beta), drop = FALSE]
  eta <- fit$beta %*% t(X) * fit$scale + fit$center
  if (fit$family == 2) return(plogis(eta))
  if (fit$family == 3) {
    mu <- eta * 0
    for (k in 1:10) mu <- mu + plogis(eta - fit$cutpoints[, k])
    return(mu)
  }
  switch(fit$transform, identity = eta, log = exp(eta + fit$sigma^2 / 2),
         log1p = 100 * expm1(eta + fit$sigma^2 / 2))
}

condition_grid <- function() {
  g <- expand.grid(A = factor(c(15, 30, 45)), W = factor(c(1.5, 2.5, 3.5)))
  g$FW <- g$FB <- 0
  g
}

export_associations <- function(fit, folder) {
  g <- condition_grid()
  multiplier <- if (fit$family == 2) 100 else 1
  effects <- cells <- interactions <- list()
  for (component in c("FW", "FB")) {
    low <- high <- g
    low[[component]] <- -.5 / fit$fatigue_scales[component]
    high[[component]] <- .5 / fit$fatigue_scales[component]
    delta <- multiplier * (predict_mean(fit, high) - predict_mean(fit, low))
    effects[[component]] <- data.frame(component, t(summarize(rowMeans(delta))))
    cells[[component]] <- data.frame(component, A = g$A, W = g$W, t(apply(delta, 2, summarize)))
    if (fit$family == 2) {
      change <- model.matrix(fit$rhs, high) - model.matrix(fit$rhs, low)
      odds <- exp(fit$beta %*% t(change[, colnames(fit$beta), drop = FALSE]))
      cells[[component]]$OR <- colMeans(odds)
      cells[[component]]$OR_lower <- apply(odds, 2, quantile, .025)
      cells[[component]]$OR_upper <- apply(odds, 2, quantile, .975)
    }
    marginal <- list()
    for (factor in c("A", "W")) {
      marginal[[factor]] <- sapply(levels(g[[factor]]), function(level) rowMeans(delta[, g[[factor]] == level, drop = FALSE]))
      for (pair in list(c(1, 2), c(2, 3), c(1, 3))) {
        if (factor == "W") pair <- rev(pair)
        contrast <- paste0(factor, levels(g[[factor]])[pair[2]], "-", levels(g[[factor]])[pair[1]])
        value <- marginal[[factor]][, pair[2]] - marginal[[factor]][, pair[1]]
        interactions[[length(interactions) + 1]] <- data.frame(component, contrast, t(summarize(value)))
      }
    }
    at <- function(a, w) delta[, g$A == a & g$W == w]
    for (a in list(c(15, 30), c(30, 45), c(15, 45))) for (w in list(c(1.5, 2.5), c(2.5, 3.5), c(1.5, 3.5))) {
      value <- (at(a[2], w[1]) - at(a[1], w[1])) - (at(a[2], w[2]) - at(a[1], w[2]))
      contrast <- paste0("A", a[2], "-", a[1], "_W", w[1], "-", w[2])
      interactions[[length(interactions) + 1]] <- data.frame(component, contrast, t(summarize(value)))
    }
  }
  write.csv(do.call(rbind, effects), file.path(folder, "effects.csv"), row.names = FALSE)
  write.csv(do.call(rbind, cells), file.path(folder, "conditions.csv"), row.names = FALSE)
  write.csv(do.call(rbind, interactions), file.path(folder, "interactions.csv"), row.names = FALSE)
}

regular_prior <- function(family) function(terms, y) {
  sd <- rep(.5, length(terms))
  sd[terms == "(Intercept)"] <- 1
  if (family == 2) {
    sd <- sd * 1.5
    sd[terms == "(Intercept)"] <- 2.5
  }
  list(mean = rep(0, length(terms)), sd = sd, tau = c(.8, .5), sigma = 1)
}
