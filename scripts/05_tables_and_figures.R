# Tables 3, 4, 5, S3, S4 and Figures 2(a) and 3 from the saved results. Writes to results/tables and results/figures.
dir.create('results/tables', FALSE); dir.create('results/figures', FALSE)
rd <- function(f) read.csv(file.path('results', f), stringsAsFactors = FALSE)
conditions <- c('moderate', 'moderate_weak', 'strong', 'strong_weak'); c2 <- (16 * sqrt(3) / (15 * pi))^2
source('R/estimators.R'); e <- globalenv()

# Attenuation-adjusted coefficient, Equation (8), from the plug-in fit alone
mean_posterior_variance <- function(theta) {
  m <- measurement_unpack(theta); g <- expand.grid(1:5, 1:5, 1:5); q <- normal_quadrature(161L)
  z <- q$nodes; lw <- log(q$weights)
  prob <- lapply(1:3, function(j) sapply(1:5, function(k) pnorm(c(-Inf, m$tau[, j], Inf)[k + 1] - m$lambda[j] * z) - pnorm(c(-Inf, m$tau[, j], Inf)[k] - m$lambda[j] * z)))
  sum(apply(g, 1, function(k) { w <- exp(lw) * prob[[1]][, k[1]] * prob[[2]][, k[2]] * prob[[3]][, k[3]]; p <- sum(w); w <- w / p; p * (sum(w * z^2) - sum(w * z)^2) }))
}
s <- rd('simulation_estimates.csv'); s$id <- paste(s$condition, s$replication)
a <- s[s$parameter == s$parameter[56], ]
theta <- split(s$plug_in, s$id); a$adjusted <- mapply(function(alpha, id) alpha / sqrt(1 - c2 * alpha^2 * mean_posterior_variance(theta[[id]][57:71])), a$plug_in, a$id)
recovery <- function(x, se, truth) {
  n <- length(x); out <- data.frame(datasets = n, bias = mean(x - truth), bias_mcse = sd(x) / sqrt(n), rmse = sqrt(mean((x - truth)^2)), empirical_sd = sd(x), mean_se = NA, covered = NA, exact_low = NA, exact_high = NA)
  if (!is.null(se)) { k <- sum(abs(x - truth) <= 1.96 * se); ci <- binom.test(k, n)$conf.int; out[6:9] <- c(mean(se), k, ci) }
  out }
summarise <- function(d) do.call(rbind, lapply(intersect(conditions, d$condition), function(k) { z <- d[d$condition == k, ]
  cbind(condition = k, estimator = c('Plug-in', 'Attenuation-adjusted', 'Integrated two-step', 'Joint'),
        rbind(recovery(z$plug_in, z$plug_in_se, z$truth), recovery(z$adjusted, NULL, z$truth), recovery(z$two_step, z$two_step_se, z$truth), recovery(z$joint, z$joint_se, z$truth))) }))
save_table <- function(x, f) { write.csv(x, file.path('results/tables', f), row.names = FALSE); cat('\n', f, '\n'); print(x, digits = 3, row.names = FALSE) }
# Table 3 uses the first 30 datasets, Table S3 all 100
t3 <- summarise(a[a$replication <= 30, ]); save_table(t3, 'table3_attitude_recovery.csv')
u <- rd('simulation_separated.csv'); u$truth <- 1.5; u$adjusted <- NA   # two datasets with no finite car ownership coefficients, see README
v <- c('condition', 'replication', 'truth', 'plug_in', 'plug_in_se', 'two_step', 'two_step_se', 'joint', 'joint_se', 'adjusted')
s3 <- summarise(rbind(a[a$condition %in% c('strong', 'strong_weak'), v], u[v])); save_table(s3[s3$estimator != 'Attenuation-adjusted', ], 'tableS3_coverage_100_datasets.csv')

# Table 4
b <- rd('application_bootstrap.csv'); b$ratio <- b$plug_in / b$joint
save_table(do.call(rbind, lapply(split(b, b$generating_model), function(z) data.frame(generating_model = z$generating_model[1], datasets = nrow(z), plug_in = mean(z$plug_in), two_step = mean(z$two_step), joint = mean(z$joint),
  ratio = mean(z$ratio), ratio_low = quantile(z$ratio, .025), ratio_high = quantile(z$ratio, .975)))), 'table4_application_bootstrap.csv')

# Table S4
q <- rd('contrast_estimates.csv')
save_table(do.call(rbind, lapply(split(q, list(q$alternative, q$contrast, q$condition), drop = TRUE), function(z) data.frame(condition = z$condition[1], contrast = z$contrast[1], alternative = z$alternative[1],
  truth_pp = mean(z$truth_pp), plug_in_rmse = sqrt(mean((z$plug_in_pp - z$truth_pp)^2)), joint_rmse = sqrt(mean((z$joint_pp - z$truth_pp)^2))))), 'tableS4_contrast_recovery.csv')

# Table 5, ratios are paired by dataset
w <- rd('timing_routes.csv'); w$id <- paste(w$condition, w$replication); ref <- w[w$route == 'Plug-in', ]
routes <- c('BHHH, then Newton', 'Newton, sequential start', 'Trust-region Newton', 'Newton, joint warm-up', 'Quasi-Newton, scaled, then Newton', 'Quasi-Newton, unscaled, then Newton')
set.seed(1); t5 <- do.call(rbind, lapply(routes, function(r) { z <- w[w$route == r, ]; p <- ref[match(z$id, ref$id), ]; x <- z$total_cpu_s / p$total_cpu_s
  ci <- quantile(replicate(10000, median(sample(x, replace = TRUE))), c(.025, .975))
  data.frame(route = r, estimation_s = median(z$estimation_cpu_s), covariance_s = median(z$covariance_cpu_s), total_s = median(z$total_cpu_s), estimation_ratio = median(z$estimation_cpu_s / p$estimation_cpu_s),
             total_ratio = median(x), low = ci[[1]], high = ci[[2]], summed_ratio = sum(z$total_cpu_s) / sum(p$total_cpu_s), elapsed_ratio = median(z$total_elapsed_s / p$total_elapsed_s)) }))
save_table(t5, 'table5_route_costs.csv')

# Figure 2(a). The .259 and .558 are the average posterior variances with the stronger and weaker loadings
png('results/figures/figure2a.png', 1800, 1200, res = 220); par(mar = c(4.5, 5, 1, 1))
index <- c2 * c(.5, .5, 1.5, 1.5)^2 * c(.259, .558, .259, .558); alpha <- c(.5, .5, 1.5, 1.5)
curve(100 * ((1 + x)^-.5 - 1), 0, .5, ylim = c(-25, 10), lty = 2, xlab = 'Attenuation index', ylab = 'Relative bias of the attitude coefficient (%)')
for (j in 1:3) { z <- t3[t3$estimator == c('Plug-in', 'Integrated two-step', 'Joint')[j], ]; x <- index + c(-.006, 0, .006)[j]; y <- 100 * z$bias / alpha; m <- 200 * z$bias_mcse / alpha
  arrows(x, y - m, x, y + m, angle = 90, code = 3, length = .03); points(x, y, pch = c(19, 17, 21)[j], bg = 'white', cex = 1.3) }
legend('bottomleft', c('Equation (7)', 'Plug-in', 'Integrated two-step', 'Joint'), lty = c(2, NA, NA, NA), pch = c(NA, 19, 17, 21), bty = 'n'); invisible(dev.off())

# Figure 3
v <- rd('timing_covariance_verification.csv'); png('results/figures/figure3.png', 1800, 1800, res = 220); par(mfrow = c(2, 1), mar = c(4.5, 14, 1, 1))
o <- 6:1; h <- barplot(t5$total_ratio[o], horiz = TRUE, log = 'x', xlim = c(1, 10), names.arg = t5$route[o], las = 1, xlab = 'Total CPU time relative to the plug-in fit (log scale)'); arrows(t5$low[o], h, t5$high[o], h, angle = 90, code = 3, length = .03)
m <- sapply(c('Plug-in', 'Joint'), function(k) { z <- v[v$estimator == k, ]; c(median(z$covariance_elapsed_s), median(z$numerical_derivatives_elapsed_s) + median(z$covariance_161_nodes_elapsed_s)) })
barplot(m, horiz = TRUE, las = 1, col = c('grey30', 'grey85'), xlab = 'Median elapsed time per dataset (s)', legend.text = c('Covariance', 'Numerical verification')); invisible(dev.off())
