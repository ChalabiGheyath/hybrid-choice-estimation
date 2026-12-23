# fit_hcm(): run the three estimators on your own data.
#
# The model has four alternatives, one attitude that enters the utility of one alternative, and three
# indicators answered on a 1 to 5 scale. The number of utility terms is free.
# Run from the main folder of the repository, estimators.R is read from R/.

# Put a variable (or 1 for a constant) in the utility of one or more alternatives and 0 in the others
in_utility <- function(x, of, alternatives, rows = length(x)) {
  stopifnot(all(of %in% alternatives), length(x) %in% c(1L, rows))
  m <- matrix(0, rows, length(alternatives), dimnames = list(NULL, alternatives))
  m[, of] <- x
  m
}

# choice        name of the chosen alternative, one per choice
# terms         named list, one matrix per coefficient (rows = choices, columns = alternatives)
# person        person number for each choice, 1, 2, ..., matching the rows of indicators
# indicators    three columns with answers 1 to 5, one row per person
# alternatives  the four names, in the column order used in terms
# attitude_in   the alternative whose utility contains the attitude
fit_hcm <- function(choice, terms, person, indicators, alternatives, attitude_in) {
  Y <- as.matrix(indicators); D <- length(choice); person <- as.integer(person)
  if (length(alternatives) != 4) stop('the code is written for four alternatives')
  if (!attitude_in %in% alternatives) stop('attitude_in is not one of the alternatives')
  if (!all(choice %in% alternatives)) stop('choice has a missing or unknown alternative')
  if (!setequal(unique(choice), alternatives)) stop('every alternative must be chosen at least once')
  if (is.null(names(terms)) || any(names(terms) == '')) stop('give every term a name')
  if (ncol(Y) != 3 || !all(Y %in% 1:5)) stop('indicators must be three columns with values 1 to 5, no missing values')
  if (!all(apply(Y, 2, function(y) length(unique(y))) == 5)) stop('each indicator needs at least one answer in every category')
  if (length(person) != D || !setequal(person, seq_len(nrow(Y)))) stop('person must run from 1 to the number of rows in indicators')
  if (!all(vapply(terms, function(m) identical(dim(m), c(D, 4L)), TRUE))) stop('each term must be a matrix with one row per choice and four columns')
  if (!all(vapply(terms, function(m) all(is.finite(m)), TRUE))) stop('terms cannot have missing values')

  # estimators.R expects the alternative with the attitude in second place
  other <- which(alternatives != attitude_in)
  order4 <- c(other[1], match(attitude_in, alternatives), other[2:3]); B <- length(terms)
  X <- array(0, c(D, 4L, B))
  for (b in seq_len(B)) X[, , b] <- terms[[b]][, order4]
  x <- list(Y = Y, d = list(X = X, cluster = person, people = nrow(Y), choice = match(choice, alternatives[order4])))

  e <- new.env(); sys.source('R/estimators.R', e)
  e$P56 <- B + 1L  # position of the attitude coefficient, 56 in the paper
  k <- seq_len(B + 1L)
  plug <- e$fit_plugin(e, x);                            if (!plug$ok) stop('plug-in estimation did not converge')
  two <- e$fit_i2s(e, x, plug$par[-k], plug$par[k]);     if (!two$ok) stop('two-step estimation did not converge')
  joint <- e$fit_joint(e, x, two$par);                   if (!joint$ok) stop('joint estimation did not converge')
  out <- data.frame(plug_in = plug$par, plug_in_se = e$se_plugin(e, x, plug$par),
                    two_step = two$par, two_step_se = e$se_i2s(e, x, two$par),
                    joint = joint$par, joint_se = e$se_joint(e, x, joint$par))
  rownames(out) <- c(names(terms), 'attitude', paste0('log_loading_', 1:3),
                     paste0('item', rep(1:3, each = 4), c('_threshold1', '_log_gap2', '_log_gap3', '_log_gap4')))
  list(estimates = out, loglik = -joint$objective, people = nrow(Y), choices = D)
}
