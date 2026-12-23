# Write the synthetic benchmark dataset (covariates, workdays, indicators and choices) to data/.
source('R/estimators.R'); source('R/synthetic_data.R')
g <- read.csv('data/generating_values.csv')
s <- synthetic_design(); stopifnot(length(s$design$terms) == 55L)
truth <- g$benchmark; x <- simulate_outcomes(s$design, truth, seed = 20260102L)
write.csv(cbind(s$people_table, setNames(as.data.frame(x$Y), paste0('indicator', 1:3))), 'data/synthetic_people.csv', row.names = FALSE)
write.csv(cbind(s$workday_table, choice = c('PT', 'WFH', 'CAR', 'OTHER')[x$d$choice]), 'data/synthetic_workdays.csv', row.names = FALSE)
cat('Synthetic benchmark written:', nrow(x$Y), 'people,', length(x$d$choice), 'workdays\n')
