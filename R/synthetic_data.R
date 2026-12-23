# Made-up survey design with the same size as the application (726 people, up to 5 workdays, 55 utility terms).
# Covariates are drawn independently from round-number shares. Nothing here comes from the survey records.
synthetic_design <- function(seed = 20260101L, people = 726L) {
  RNGkind('Mersenne-Twister', 'Inversion', 'Rejection'); set.seed(seed)
  pick <- function(shares) { u <- runif(people); findInterval(u, cumsum(shares)[-length(shares)]) + 1L }
  is_level <- function(x, l) as.numeric(x == l)
  schedule <- pick(c(.40, .25, .25, .08, .02)); age <- pick(c(.35, .40, .20, .05)); edu <- pick(c(.25, .45, .30))
  income <- pick(c(.20, .40, .25, .15)); size <- pick(c(.20, .35, .45)); cars <- pick(c(.10, .45, .45))
  employment <- pick(c(.75, .20, .05)); hours <- pick(c(.65, .15, .20)); company <- pick(c(.30, .30, .40))
  child15 <- rbinom(people, 1, .30)
  p <- data.frame(person = 1:people,
    schedule_self_fixed = is_level(schedule, 2), schedule_flexible = is_level(schedule, 3), schedule_variable = is_level(schedule, 4), schedule_shift = is_level(schedule, 5),
    age_35_49 = is_level(age, 2), age_50_64 = is_level(age, 3), age_65plus = is_level(age, 4),
    office_industry = rbinom(people, 1, .45), white_collar = rbinom(people, 1, .85), cbd = rbinom(people, 1, .30), female = rbinom(people, 1, .50),
    edu_bachelor = is_level(edu, 2), edu_postgraduate = is_level(edu, 3),
    income_2 = is_level(income, 2), income_3 = is_level(income, 3), income_4 = is_level(income, 4),
    hhsize_2 = is_level(size, 2), hhsize_3plus = is_level(size, 3), child_u15 = child15, child_u6 = child15 * rbinom(people, 1, .50),
    cars_1 = is_level(cars, 2), cars_2plus = is_level(cars, 3), part_time = is_level(employment, 2), other_employment = is_level(employment, 3),
    hours_under31 = is_level(hours, 2), hours_over40 = is_level(hours, 3), company_medium = is_level(company, 2), company_large = is_level(company, 3),
    log_commute = round(log1p(rexp(people, 1 / 15)), 3), log_home_cbd = round(log1p(rexp(people, 1 / 20)), 3))
  days <- lapply(1:people, function(i) sort(sample.int(5L, sample(3:5, 1, prob = c(.05, .15, .80)))))
  w <- data.frame(person = rep(1:people, lengths(days)), weekday = unlist(days))
  design_from_tables(p, w)
}
# Build the workday x alternative x term array. Only the variables listed below enter all three non-reference utilities.
design_from_tables <- function(p, w) {
  alt <- c('PT', 'WFH', 'CAR', 'OTHER'); D <- nrow(w); cols <- list()
  add <- function(value, alternatives, label) for (a in alternatives) { m <- matrix(0, D, 4); m[, match(a, alt)] <- value; cols[[paste(a, label, sep = '_')]] <<- m }
  nonref <- alt[-1]
  add(1, nonref, 'constant')
  for (a in nonref) for (d in 2:5) add(as.numeric(w$weekday == d), a, c('', 'Tuesday', 'Wednesday', 'Thursday', 'Friday')[d])
  for (v in setdiff(names(p), 'person')) add(p[[v]][w$person], if (v %in% c('cbd', 'cars_1', 'cars_2plus', 'log_commute', 'log_home_cbd')) nonref else 'WFH', v)
  X <- array(unlist(cols), c(D, 4, length(cols)), dimnames = list(NULL, alt, names(cols)))
  list(people_table = p, workday_table = w, design = list(X = X, terms = names(cols), cluster = as.integer(w$person), people = nrow(p)))
}
# Indicators and choices for one replication. truth: 71 generating values; sigma: SD of an optional person effect.
simulate_outcomes <- function(design, truth, seed, sigma = 0) {
  RNGkind('Mersenne-Twister', 'Inversion', 'Rejection'); set.seed(seed)
  m <- measurement_unpack(truth[57:71]); G <- design$people; eta <- rnorm(G); omega <- rnorm(G)
  Y <- sapply(1:3, function(j) findInterval(m$lambda[j] * eta + rnorm(G), m$tau[, j]) + 1L)
  U <- sapply(1:4, function(k) drop(design$X[, k, ] %*% truth[1:55]))
  U[, 2] <- U[, 2] + (truth[56] * eta + sigma * omega)[design$cluster]
  p <- exp(U - apply(U, 1, max)); p <- p / rowSums(p)
  design$choice <- 1L + rowSums(runif(nrow(p)) > t(apply(p, 1, cumsum))[, 1:3])
  list(Y = Y, d = design, truth = truth)
}
