# Pointing performance: A * W * (FW + FB) + (1 + FW || participant).
source("common.R")
d0 <- read_rings(derived = TRUE)
rhs <- ~ A * W * (FW + FB)
outcomes <- c("T_selection", "T_first", "T_recovery", "P_failure", "MAE_xy", "sigma_xy")

for (source in c("TB", "ECR", "AD", "Borg")) {
  components <- decompose(d0, source)
  for (outcome in outcomes) {
    d <- components$data
    family <- if (outcome == "P_failure") 2L else 1L
    transform <- if (family == 2) "identity" else if (outcome == "T_recovery") "log1p" else "log"
    d$successes <- d$failure_count
    d$trials <- d$n
    timing_or_failure <- outcome %in% c("T_selection", "T_first", "P_failure")
    prior <- if (timing_or_failure) function(terms, y) {
      order <- lengths(strsplit(terms, ":", fixed = TRUE))
      sd <- (if (family == 2) 1 else .2) * 2^(-pmax(0, order - 1))
      sd[1] <- if (family == 2) 1.5 else .35
      mean <- rep(0, length(terms))
      if (family == 1) mean[1] <- median(y)
      list(mean = mean, sd = sd, tau = if (family == 2) c(1, .5) else c(.3, .15), sigma = .25)
    } else regular_prior(family)
    folder <- file.path("results", "performance", outcome, source)
    fit <- fit_model(d, outcome, rhs, ~ 1 + FW, family, transform, prior, folder,
                     fatigue_scales = components$scales, standardized = !timing_or_failure,
                     seed = 20261018 + sum(utf8ToInt(paste(outcome, source))))
    export_associations(fit, folder)
  }
}
