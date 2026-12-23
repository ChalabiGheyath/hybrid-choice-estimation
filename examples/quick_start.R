# Quick start: commuting by car, bicycle, bus or train, with an attitude towards cycling.
# The data are simulated here, so we know the true values. Run from the main folder:
#   Rscript examples/quick_start.R
source('R/fit_hcm.R')
set.seed(1)
people <- 500; days <- 4
person <- rep(1:people, each = days); n <- length(person)
alternatives <- c('car', 'bicycle', 'bus', 'train')

# travel time (10 minutes) and cost (dollars)
time <- cbind(car = runif(n, 1, 5), bicycle = runif(n, 1.5, 7), bus = runif(n, 2, 7), train = runif(n, 1.5, 6))
cost <- cbind(car = runif(n, 3, 12), bicycle = 0, bus = runif(n, 2, 5), train = runif(n, 2, 6))
terms <- list(
  constant_bicycle = in_utility(1, 'bicycle', alternatives, n),
  constant_bus     = in_utility(1, 'bus', alternatives, n),
  constant_train   = in_utility(1, 'train', alternatives, n),
  time = time, cost = cost)
truth <- c(-0.5, -0.3, 0.2, -0.5, -0.2, attitude = 1.5)

# attitude of each person and the answers to the three questions
eta <- rnorm(people)
indicators <- sapply(c(0.5, 0.7, 0.6), function(loading) findInterval(loading * eta + rnorm(people), c(-1.5, -0.5, 0.5, 1.5)) + 1)

# choices
U <- Reduce(`+`, Map(`*`, terms, truth[1:5]))
U[, 'bicycle'] <- U[, 'bicycle'] + truth['attitude'] * eta[person]
choice <- alternatives[max.col(U - log(-log(matrix(runif(4 * n), n))))]

fit <- fit_hcm(choice, terms, person, indicators, alternatives, attitude_in = 'bicycle')
print(round(cbind(true = truth, fit$estimates[1:6, ]), 3))
