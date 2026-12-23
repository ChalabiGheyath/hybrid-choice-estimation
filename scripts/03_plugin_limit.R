# Exact plug-in limit of Proposition 1 on the synthetic design, against Equation (7) (a few seconds).
source('R/estimators.R'); source('R/synthetic_data.R'); e <- globalenv()
g <- read.csv('data/generating_values.csv'); X <- synthetic_design()$design$X
tau <- matrix(rep(c(-1.5, -.5, .5, 1.5), 3), 4, 3)
strong <- c(.8, 1.1, 1.3); weak <- c(.4, .55, .65)
cases <- list(list('Moderate effect', .5, strong, 0), list('Moderate effect, weak indicators', .5, weak, 0), list('Strong effect', 1.5, strong, 0),
              list('Strong effect, weak indicators', 1.5, weak, 0), list('Moderate effect, omitted person effect (SD 1)', .5, strong, 1))
out <- do.call(rbind, lapply(cases, function(k) { z <- plugin_target(e, X, c(g$benchmark[1:55], k[[2]]), measurement_pack(k[[3]], tau), sigma = k[[4]])
  data.frame(case = k[[1]], alpha0 = z$alpha0, exact_limit = z$alpha_target, exact_ratio = z$ratio, eq7_ratio = z$kappa_eq7, eq7_with_person_effect = z$kappa_with_person_effect) }))
write.csv(out, 'results/synthetic_plugin_limits.csv', row.names = FALSE); print(out, digits = 4)
