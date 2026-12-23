# Simulation experiment on the synthetic design.
# Usage: Rscript scripts/06_simulation_experiment.R condition first last [output.csv]
#   e.g. Rscript scripts/06_simulation_experiment.R strong 1 2
# condition is moderate, moderate_weak, strong or strong_weak. Takes 20 to 40 seconds per replication.
# Seeds are the same as in the paper, but the paper uses the survey covariates, so the estimates will not be the same.
# Keep the order of the conditions in match() below, the seeds depend on it.
source('R/estimators.R'); source('R/synthetic_data.R'); e <- globalenv(); SEED_BASE <- 2026200000L
a <- commandArgs(TRUE); stopifnot(length(a) >= 3); g <- read.csv('data/generating_values.csv')
k <- match(a[1], c('moderate', 'strong', 'moderate_weak', 'strong_weak')); stopifnot(!is.na(k)); truth <- g[[a[1]]]
out <- if (length(a) > 3) a[4] else sprintf('results/synthetic_simulation_%s_%s_%s.csv', a[1], a[2], a[3])
s <- synthetic_design()
rows <- lapply(as.integer(a[2]):as.integer(a[3]), function(r) {
  x <- simulate_outcomes(s$design, truth, SEED_BASE + 100000L * k + r)
  p <- fit_plugin(e, x); i <- fit_i2s(e, x, p$par[57:71], p$par[1:56]); j <- fit_joint(e, x, i$par); stopifnot(p$ok, i$ok, j$ok)
  data.frame(condition = a[1], replication = r, parameter = g$parameter, truth = truth, plug_in = p$par, plug_in_se = se_plugin(e, x, p$par),
             two_step = i$par, two_step_se = se_i2s(e, x, i$par), joint = j$par, joint_se = se_joint(e, x, j$par)) })
d <- do.call(rbind, rows); write.csv(d, out, row.names = FALSE)
print(d[d$parameter == g$parameter[56], ], digits = 3, row.names = FALSE)
