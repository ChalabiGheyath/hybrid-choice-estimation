# Fit the plug-in, integrated two-step and joint estimators to the synthetic benchmark (about one minute).
source('R/estimators.R'); source('R/synthetic_data.R'); e <- globalenv()
p <- read.csv('data/synthetic_people.csv'); w <- read.csv('data/synthetic_workdays.csv')
s <- design_from_tables(p[setdiff(names(p), paste0('indicator', 1:3))], w[c('person', 'weekday')])
x <- list(Y = as.matrix(p[paste0('indicator', 1:3)]), d = c(s$design, list(choice = match(w$choice, c('PT', 'WFH', 'CAR', 'OTHER')))))
truth <- read.csv('data/generating_values.csv')$benchmark
plug <- fit_plugin(e, x); two <- fit_i2s(e, x, plug$par[57:71], plug$par[1:56]); joint <- fit_joint(e, x, two$par)
stopifnot(plug$ok, two$ok, joint$ok)
se <- cbind(se_plugin(e, x, plug$par), se_i2s(e, x, two$par), se_joint(e, x, joint$par))
out <- data.frame(parameter = c(s$design$terms, 'attitude_coefficient', read.csv('data/generating_values.csv')$parameter[57:71]), truth = truth,
  plug_in = plug$par, plug_in_se = se[, 1], two_step = two$par, two_step_se = se[, 2], joint = joint$par, joint_se = se[, 3])
write.csv(out, 'results/synthetic_benchmark_estimates.csv', row.names = FALSE)
print(out[56:59, ], digits = 4)
