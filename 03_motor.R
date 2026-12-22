# Motor strategy: A * W * (FW + FB) + (1 + FW || participant).
source("common.R")
d0 <- read_rings(derived = TRUE)
rhs <- ~ A * W * (FW + FB)

for (source in c("TB", "ECR", "AD", "Borg")) {
  components <- decompose(d0, source)
  for (outcome in c("HE", "EF", "VP", "P_correction")) {
    d <- components$data
    family <- if (outcome == "P_correction") 2L else 1L
    d$successes <- d$correction_count
    d$trials <- d$correction_trials
    folder <- file.path("results", "motor", outcome, source)
    fit <- fit_model(d, outcome, rhs, ~ 1 + FW, family, "identity", regular_prior(family), folder,
                     fatigue_scales = components$scales, ar = outcome %in% c("HE", "EF"),
                     warmup = 650, sampling = 900,
                     seed = 20261020 + sum(utf8ToInt(paste(outcome, source))))
    export_associations(fit, folder)
  }
}
