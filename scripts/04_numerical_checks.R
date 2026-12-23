# Numerical checks on the synthetic benchmark: analytic against numerical derivatives, 161 against 321
# quadrature nodes, and agreement of the routes to the joint maximum.
source('R/estimators.R'); source('R/synthetic_data.R'); e <- globalenv()
g <- read.csv('data/generating_values.csv'); x <- simulate_outcomes(synthetic_design()$design, g$benchmark, seed = 20260102L)
start <- c(rep(0, 56), measurement_pack(rep(1, 3), matrix(rep(c(-1.5, -.5, .5, 1.5), 3), 4, 3)))
f <- expanded_joint(x$Y, x$d, 161L); h <- expanded_joint(x$Y, x$d, 321L)
timed <- function(fun) { t0 <- proc.time(); p <- fun(); list(p = p, cpu = sum((proc.time() - t0)[1:2])) }
routes <- list(
  'Trust-region Newton' = timed(function() sensitivity_tr(f, start)$par),
  'BHHH, then Newton' = timed(function() expanded_polish(f, sensitivity_bhhh(f, start)$par, 6L)$par),
  'Quasi-Newton, scaled, then Newton' = timed(function() expanded_polish(f, nlminb(start, f$fn, f$gr, scale = sensitivity_scale(f$he(start)),
      control = list(iter.max = 1000, eval.max = 3000, rel.tol = 1e-6))$par, 30L)$par))
p <- routes[[1]]$p; H <- f$he(p)
Hn <- inference_numeric_jacobian(f$gr, p, 1e-5); gn <- sapply(c(1, 30, 56, 60), function(i) { d <- replace(numeric(71), i, 1e-5); q <- p + .1; (f$fn(q + d) - f$fn(q - d)) / 2e-5 - f$gr(q)[i] })
# gradient is checked away from the optimum (p + .1), at the optimum it is zero anyway
check <- c(max_gradient = max(abs(f$gr(p))), min_eigenvalue = min(eigen(H, symmetric = TRUE)$values), gradient_vs_numerical = max(abs(gn)),
  hessian_vs_numerical = max(abs(H - Hn)) / (1 + max(abs(Hn))), objective_161_vs_321 = abs(f$fn(p) - h$fn(p)),
  largest_route_difference = max(sapply(routes, function(r) max(abs(r$p - p)))))
stopifnot(check['max_gradient'] < 1e-4, check['min_eigenvalue'] > 1e-8, check['gradient_vs_numerical'] < 1e-3, check['hessian_vs_numerical'] < 1e-5,
  check['objective_161_vs_321'] < 1e-5, check['largest_route_difference'] < 1e-5)
print(check); print(sapply(routes, `[[`, 'cpu')); cat('All checks passed.\n')
