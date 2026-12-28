## Arguments and controls of mmsbm(): what is refused, what is warned about, and what
## initial values do

## mmsbm() on one of the test data sets, without standard errors, with some controls or
## arguments replaced
fit_uni <- function(control = list(), ...){
  args <- test_call("uni_static", c(list(hessian = FALSE), control))
  extra <- list(...)
  args[names(extra)] <- extra
  do.call(mmsbm, args)
}
fit_bip <- function(control = list(), ...){
  args <- test_call("bi_static", c(list(hessian = FALSE), control))
  extra <- list(...)
  args[names(extra)] <- extra
  do.call(mmsbm, args)
}

test_that("malformed descriptions of the network are refused", {
  d <- test_data("uni_static")
  b <- test_data("bi_static")
  expect_error(fit_uni(bipartite = NA), "bipartite must be TRUE or FALSE")
  expect_error(fit_uni(n.blocks = c(2, 2, 2)), "n.blocks must have one element, or one per family of nodes")
  expect_error(fit_bip(data.monad = b$monad[[1]]), "data.monad must be a list with one data frame \\(or NULL\\) per family")
  expect_error(fit_uni(formula.dyad = y ~ w), "Variable not found in data.dyad: w")
  expect_error(fit_uni(formula.monad = ~ w), "Variable not found in data.monad: w")
  expect_error(fit_uni(data.monad = NULL), "Monadic dataset not defined")
  expect_error(fit_uni(data.dyad = rbind(d$dyad, d$dyad[1, ])), "do not uniquely identify observations in data.dyad")
  expect_error(fit_uni(data.monad = rbind(d$monad, d$monad[1, ])), "do not uniquely identify observations in data.monad")
  expect_error(fit_uni(data.monad = d$monad[-1, ]), "Nodes in data.dyad missing from data.monad")
  ## The monadic data of a model of several periods must hold the time variable
  args <- test_call("uni_dynamic", list(hessian = FALSE))
  args$data.monad <- args$data.monad[, c("node", "x")]
  expect_error(do.call(mmsbm, args), "Variable not found in data.monad: time")
})

test_that("the sizes of the model must be whole numbers of at least one", {
  ## A whole number computed in floating point (0.1 * 3 * 10 is not exactly 3) is taken as
  ## that number
  three <- fit_uni(n.blocks = 3)
  for(k in list(0.1 * 3 * 10, 3 + 1e-12, 3 - 1e-12)){
    nearly <- fit_uni(n.blocks = k)
    expect_identical(nearly$forms$n.blocks, 3)
    expect_identical(nearly$MixedMembership, three$MixedMembership)
  }
  ## (and a whole number given as an integer is stored as it was given)
  expect_identical(fit_uni(n.blocks = 3L)$forms$n.blocks, 3L)
  for(k in list(0, -1, 2.5, "2", NA, Inf, numeric(0))){
    expect_error(fit_uni(n.blocks = k), "n.blocks must be a whole number of groups, at least one")
  }
  expect_error(fit_bip(n.blocks = c(2, 0)), "n.blocks must be a whole number of groups, at least one \\(a single number, or one per family")
  for(m in list(0, 1.5, "2", NA, c(1, 2))){
    expect_error(fit_uni(n.hmmstates = m), "n.hmmstates must be a single whole number of hidden Markov states")
  }
})

test_that("data that cannot be used say why", {
  d <- test_data("uni_static")
  expect_error(fit_uni(data.dyad = d$dyad[0, ]), "data.dyad has no rows")
  expect_error(fit_uni(data.monad = d$monad[0, ]), "data.monad has no rows")
  expect_error(fit_uni(nodeID = NULL), "nodeID must name the node identifier in data.monad")
  ## A list of controls in the place of 'bipartite', where 0.2.0.4 had mmsbm.control
  expect_error(mmsbm(y ~ z, ~ x, "sender", "receiver", "node", NULL, d$dyad, d$monad, 2, 1, TRUE, list(seed = 1)),
               "must be passed by name \\(mmsbm.control = \\)")
  ## Date-times are not time periods
  args <- test_call("uni_dynamic", list(hessian = FALSE))
  origin <- as.POSIXct("2001-01-01", tz = "UTC")
  args$data.dyad$time <- origin + args$data.dyad$time
  args$data.monad$time <- origin + args$data.monad$time
  expect_error(do.call(mmsbm, args), "holds date-times \\(class POSIXct\\), which are not supported")
  ## The values of a time variable with a single period are not used, whatever their class
  static <- fit_uni(timeID = "time", data.dyad = transform(d$dyad, time = origin), data.monad = transform(d$monad, time = origin))
  plain <- fit_uni()
  expect_identical(static$MixedMembership, plain$MixedMembership)
  expect_identical(colnames(static$Kappa), "1")
})

test_that("dyads with missing edge values or identifiers are left out with a message", {
  d <- test_data("uni_static")
  dyad <- d$dyad
  dyad$y[c(3, 30)] <- NA
  dyad$sender[7] <- NA
  expect_message(fit <- fit_uni(data.dyad = dyad), "3 of 380 dyads were left out of the model")
  expect_identical(nrow(fit$dyadic.data), 377L)
  ## So are dyads for which a term of the formula cannot be computed
  negative <- transform(d$dyad, z = replace(z, 7, -20))
  expect_message(fit <- suppressWarnings(fit_uni(formula.dyad = y ~ log(z + 10), data.dyad = negative)),
                 "1 of 380 dyads were left out of the model: .* or a term of formula.dyad that cannot be computed")
  expect_identical(nrow(fit$dyadic.data), 379L)
  expect_error(fit_uni(data.dyad = transform(d$dyad, y = NA_real_)), "No dyad in data.dyad is free of missing values")
})

test_that("a dyadic predictor without variation is reported before estimation", {
  d <- test_data("uni_static")
  flat <- transform(d$dyad, z = 3)
  ## With standard errors, which cannot be computed, it is an error; without, a warning
  expect_error(fit_uni(list(hessian = TRUE), data.dyad = flat), "Dyadic predictor without variation: z")
  expect_warning(fit_uni(data.dyad = flat), "Dyadic predictor without variation: z.*not an estimate")
  ## Dyads that were not observed at all (no edge value, no predictor) leave the indicator of
  ## missing values without variation: the message is about the dyads, not about the formula
  unobserved <- d$dyad
  unobserved[c(4, 40, 140), c("y", "z")] <- NA
  expect_error(suppressMessages(fit_uni(list(hessian = TRUE), data.dyad = unobserved)),
               "Indicator of missing values without variation: z_missing.*Remove those dyads from data.dyad, or use missing = \"listwise deletion\"")
  expect_warning(suppressMessages(fit_uni(data.dyad = unobserved)),
                 "Indicator of missing values without variation: z_missing.*not an estimate. Remove those dyads")
  listwise <- fit_uni(list(missing = "listwise deletion"), data.dyad = unobserved)
  expect_named(listwise$DyadCoef, "z")
  ## A predictor without any value is itself without variation: its indicator, which marks
  ## every dyad of the model, is not blamed on dyads that would have been left out
  empty <- tryCatch(fit_uni(list(hessian = TRUE), data.dyad = transform(d$dyad, z = NA_real_)), error = conditionMessage)
  expect_match(empty, "Dyadic predictor without variation: z\\.")
  expect_false(grepl("Remove those dyads", empty))
  ## (when it enters through a term with another variable, the term varies and the indicator
  ## is what is reported)
  expect_error(fit_uni(list(hessian = TRUE), formula.dyad = y ~ I(z + w), data.dyad = transform(d$dyad, w = rev(z), z = NA_real_)),
               "Indicator of missing values without variation: z_missing. No dyad in the model has a value of z")
  ## A term that is not finite on a dyad is named (it was reported as a predictor "NA")
  expect_error(fit_uni(formula.dyad = y ~ log(z - min(z))), "with values that are not finite.*: log\\(z - min\\(z\\)\\)")
  ## A categorical predictor with a single value has no design matrix: an error in any case
  expect_error(fit_uni(formula.dyad = y ~ z + kind, data.dyad = transform(d$dyad, kind = "a")),
               "Dyadic predictor without variation: kind. A predictor that takes a single value")
  expect_error(fit_uni(formula.dyad = y ~ z + factor(kind), data.dyad = transform(d$dyad, kind = 1)),
               "Dyadic predictor without variation: factor\\(kind\\)")
})

test_that("an undirected network that lists its dyads in both directions is reported", {
  d <- test_data("uni_undirected")
  both <- rbind(d$dyad, transform(d$dyad, sender = receiver, receiver = sender))
  expect_warning(fit <- fit_uni(data.dyad = both, data.monad = d$monad, directed = FALSE),
                 "190 of the 380 rows of data.dyad repeat a dyad with its two nodes exchanged")
  expect_identical(nrow(fit$dyadic.data), 380L)
  ## Listed once, or in a directed network, there is nothing to report
  expect_warning(fit_uni(data.dyad = d$dyad, data.monad = d$monad, directed = FALSE), NA)
  expect_warning(fit_uni(data.dyad = both, data.monad = d$monad), NA)
})

test_that("edge values and numbers of trials are checked", {
  d <- test_data("uni_static")
  expect_error(fit_uni(data.dyad = transform(d$dyad, y = as.character(y))), "must be a numeric variable")
  expect_error(fit_uni(data.dyad = transform(d$dyad, y = 2 * y)), "must lie between zero and one")
  expect_error(fit_uni(data.dyad = transform(d$dyad, n = 1.5), trialsID = "n"), "must be whole numbers, and at least one")
  expect_error(fit_uni(data.dyad = transform(d$dyad, n = 0), trialsID = "n"), "must be whole numbers, and at least one")
  expect_error(fit_uni(data.dyad = transform(d$dyad, y = 3 * y, n = 2), trialsID = "n"),
               "whole numbers between zero and the number of trials")
  expect_error(fit_uni(trialsID = "n"), "Variable not found in data.dyad: n")
})

test_that("bipartite networks are fitted as directed, with a message", {
  expect_message(fit <- fit_bip(directed = FALSE), "Bipartite networks are modeled as directed")
  expect_true(fit$forms$directed)
  expect_identical(fit$MixedMembership1, fit_bip()$MixedMembership1)
})

test_that("names that are not controls are ignored with a warning", {
  expect_warning(fit <- fit_uni(list(batchsize = 0.2, states = 3)),
                 "Ignoring elements of mmsbm.control that are not control parameters: batchsize, states")
  expect_identical(fit$n_states, 1)
  expect_identical(fit$MixedMembership, fit_uni()$MixedMembership)
  expect_warning(fit_bip(list(batchsize = 0.2)), "not control parameters: batchsize")
})

test_that("controls of an initializer that the model does not use are ignored with a warning", {
  ## Those of the one-mode initializer in a bipartite model
  expect_warning(fit <- fit_bip(list(init_gibbs = TRUE, alpha = 0.1)),
                 "do not apply to bipartite networks observed in a single time period: init_gibbs, alpha")
  expect_equal(fit$MixedMembership1, fit_bip()$MixedMembership1)
  ## Those of the period-by-period fits in a one-mode model, and in a bipartite model of one period
  expect_warning(fit_uni(list(init_nstarts = c(2, 2), init_svi = FALSE)), "do not apply to one-mode networks: init_nstarts, init_svi")
  expect_warning(fit_bip(list(init_nstarts = c(2, 2))), "single time period: init_nstarts")
  ## Used where they apply, without a warning
  expect_warning(fit_uni(list(spectral = FALSE, permute = FALSE)), NA)
  args <- test_call("bi_dynamic", list(hessian = FALSE, init_nstarts = c(1, 1), init_vi_iter = 50))
  expect_warning(do.call(mmsbm, args), NA)
  args$mmsbm.control$spectral <- FALSE
  expect_warning(do.call(mmsbm, args), "do not apply to bipartite networks: spectral")
})

test_that("controls of stochastic variational inference are checked", {
  for(fit_fun in list(fit_uni, fit_bip)){
    expect_error(fit_fun(list(svi = TRUE, batch_size = 0)), "must be a single proportion of nodes, greater than zero and at most one")
    expect_error(fit_fun(list(svi = TRUE, batch_size = 1.5)), "must be a single proportion of nodes")
    expect_error(fit_fun(list(svi = TRUE, batch_size = c(0.1, 0.2, 0.3))), "batch_size")
    expect_error(fit_fun(list(svi = TRUE, forget_rate = 0.2)), "forget_rate must be in \\(0.5,1\\]")
    expect_error(fit_fun(list(svi = TRUE, delay = -1)), "delay must be non-negative")
  }
})

test_that("a batch size given without stochastic inference is ignored with a warning", {
  expect_warning(fit <- fit_uni(list(batch_size = 0.3)), "Ignoring batch_size, which is used by stochastic variational inference only")
  expect_identical(fit$MixedMembership, fit_uni()$MixedMembership)
  ## Bipartite models are fitted in full batch unless asked otherwise
  expect_warning(fit_bip(list(batch_size = 0.3, svi = NULL)), "svi is FALSE \\(its default for bipartite networks\\)")
  expect_warning(fit_bip(list(batch_size = 1, svi = NULL)), NA)
  expect_warning(fit_bip(list(svi = NULL)), NA)
})

test_that("a prior mean of the blockmodel at odds with 'assortative' is switched, with a warning", {
  expect_warning(fit_uni(list(mu_block = c(-5, 5))), "mu_block is not consistent with assortative argument")
  expect_warning(fit_uni(list(mu_block = c(-5, 5), assortative = FALSE)), NA)
  expect_warning(fit_uni(list(assortative = FALSE)), NA)
})

test_that("initial state probabilities must be probabilities of the states of every period", {
  args <- test_call("uni_dynamic", list(hessian = FALSE))
  with_kappa <- function(kappa){
    args$mmsbm.control$kappa_init_t <- kappa
    do.call(mmsbm, args)
  }
  expect_error(with_kappa(matrix(0.5, 2, 3)), "kappa_init_t must be a matrix with a row per hidden Markov state \\(2\\) and a column per time period \\(4\\)")
  expect_error(with_kappa(matrix(c(1, 0.75), 2, 4)), "its columns must sum to one")
  expect_error(with_kappa(matrix(c(1.5, -0.5), 2, 4)), "its columns must sum to one")
  fit <- with_kappa(cbind(c(1, 0), c(1, 0), c(0, 1), c(0, 1)))
  expect_identical(dim(fit$Kappa), c(2L, 4L))
  expect_equal(colSums(fit$Kappa), rep(1, 4), ignore_attr = TRUE)
})

test_that("initial memberships must be mixed-membership vectors of nodes of the model", {
  expect_error(fit_uni(list(mm_init_t = matrix(1 / 3, 3, 20))), "must be a numeric matrix with a row per group \\(2\\)")
  expect_error(fit_uni(list(mm_init_t = matrix(1, 2, 20))), "must be mixed-membership vectors")
  expect_error(fit_uni(list(mm_init_t = matrix(c(1.5, -0.5), 2, 20))), "must be mixed-membership vectors")
  expect_error(fit_uni(list(mm_init_t = matrix(0.5, 2, 7))), "has no column names, so it must have a column for every node")
  expect_error(fit_uni(list(mm_init_t = matrix(0.5, 2, 2, dimnames = list(NULL, c("a", "b"))))),
               "must have different names of the form \"nodeID@timeID\"")
  expect_error(fit_bip(list(mm_init_t = matrix(0.5, 2, 14))), "'mm_init_t' must be a list with one element per family of nodes")
})

test_that("initial memberships are matched to nodes by name", {
  start <- fit_uni()$MixedMembership
  in_order <- fit_uni(list(mm_init_t = start))
  shuffled <- fit_uni(list(mm_init_t = start[, c(20:11, 1:10)]))
  expect_identical(shuffled$MixedMembership, in_order$MixedMembership)
  expect_identical(shuffled$LowerBound, in_order$LowerBound)
  ## Without names, columns are taken in the order of the memberships that are returned
  expect_identical(fit_uni(list(mm_init_t = unname(start)))$MixedMembership, in_order$MixedMembership)
})

test_that("memberships listed in fixed_mm stay at their initial values", {
  init <- matrix(c(0.9, 0.1), 2, 3, dimnames = list(NULL, c("n01@1", "n02@1", "n03@1")))
  fit <- fit_uni(list(mm_init_t = init, fixed_mm = colnames(init)))
  expect_equal(fit$MixedMembership[, colnames(init)], init, tolerance = 1e-8, ignore_attr = TRUE)
  ## The other nodes are estimated
  expect_gt(max(abs(fit$MixedMembership[1, -(1:3)] - 0.9)), 0.05)
})

test_that("elements of fixed_mm that name no node are reported", {
  init <- matrix(c(0.9, 0.1), 2, 3, dimnames = list(NULL, c("n01@1", "n02@1", "n03@1")))
  expect_warning(fit <- fit_uni(list(mm_init_t = init, fixed_mm = c("n01", "n02", "n03@1"))),
                 "fixed_mm names 2 nodes that are not in the model, and are ignored: n01, n02")
  expect_equal(fit$MixedMembership[, "n03@1"], c(0.9, 0.1), tolerance = 1e-8, ignore_attr = TRUE)
  expect_error(fit_bip(list(fixed_mm = "s01@1")), "'fixed_mm' must be a list with one element per family of nodes")
  expect_warning(fit_bip(list(fixed_mm = list(NULL, "r99@1"))), "fixed_mm\\[\\[2\\]\\] names 1 node that is not in the model")
})

test_that("initial values of the blockmodel and of the coefficients must have the dimensions of the model", {
  expect_error(fit_uni(list(b_init_t = matrix(0, 3, 3))), "b_init_t must be a matrix with a row per group of receivers \\(2\\) and a column per group of senders \\(2\\)")
  ## Groups of receivers along rows: three by two in a model of two groups of senders and three of receivers
  expect_error(fit_bip(list(b_init_t = matrix(0, 2, 3))), "a row per group of receivers \\(3\\) and a column per group of senders \\(2\\)")
  expect_error(fit_bip(list(b_init_t = matrix(0, 3, 2))), NA)
  expect_error(fit_uni(list(beta_init = array(0, c(1, 2, 1)))), "beta_init must be an array with a row per monadic predictor")
})

test_that("controls can be given under the names of earlier bipartite versions", {
  start <- fit_bip()
  mm <- list(start$MixedMembership1, start$MixedMembership2)
  new_names <- fit_bip(list(mm_init_t = mm, b_init_t = t(start$BlockModel)))
  old_names <- fit_bip(list(mm_init_t1 = mm[[1]], mm_init_t2 = mm[[2]], block_init_t = t(start$BlockModel)))
  expect_identical(old_names$MixedMembership1, new_names$MixedMembership1)
  expect_identical(old_names$BlockModel, new_names$BlockModel)
  expect_error(fit_bip(list(mm_init_t = mm, mm_init_t1 = mm[[1]])), "Control 'mm_init_t' is given more than once: also as 'mm_init_t1'")
  expect_error(fit_uni(list(fixed_mm2 = "n01@1")), "a family of nodes that the model does not have")
})

test_that("priors of coefficients are given by name, once, and in the shape of the model", {
  expect_error(fit_uni(list(var_beta = c(1, 2))), "'var_beta' holds several values, so its rows must be named")
  expect_error(fit_uni(list(mu_gamma = c(1, 2))), "'mu_gamma' holds several values")
  expect_error(fit_uni(list(var_gamma = c(w = 2))), "'var_gamma' is named after predictors that are not in the model: w")
  expect_error(fit_uni(list(mu_gamma = c(z = 2, z = 3))), "'mu_gamma' names a predictor more than once: z")
  expect_error(fit_uni(list(mu_beta = array(0, c(1, 3, 1), dimnames = list("x", NULL, NULL)))),
               "'mu_beta' is an array of dimensions 1 x 3 x 1")
  expect_error(fit_bip(list(var_beta = list(c(x = 1), c(1, 2)))), "'var_beta\\[\\[2\\]\\]' holds several values")
  ## Valid forms: one value for all predictors, values named after some of them, an array
  expect_error(fit_uni(list(var_beta = 2, mu_gamma = c(z = 1))), NA)
  expect_error(fit_uni(list(var_beta = c(x = 2), mu_beta = array(0, c(1, 2, 1), dimnames = list("x", NULL, NULL)))), NA)
  expect_error(fit_bip(list(var_beta = list(c(x = 1), 3))), NA)
})

test_that("a prior set by name changes the coefficient it is for", {
  ## A tight prior at zero on the dyadic coefficient shrinks it
  free <- fit_uni()
  tight <- fit_uni(list(var_gamma = c(z = 1e-4)))
  expect_gt(abs(free$DyadCoef[["z"]]), 0.2)
  expect_lt(abs(tight$DyadCoef[["z"]]), 0.05)
  ## A tight prior on the slope of the monadic predictor does the same in every group
  flat <- fit_uni(list(var_beta = c(x = 1e-4)))
  expect_lt(max(abs(flat$MonadCoef["x", , 1])), 0.05)
  expect_gt(max(abs(free$MonadCoef["x", , 1])), 0.5)
})

test_that("a model with several hidden Markov states is estimated on a single period", {
  d <- test_data("uni_static")
  expect_warning(fit <- mmsbm(y ~ z, ~ x, senderID = "sender", receiverID = "receiver", nodeID = "node",
                              data.dyad = d$dyad, data.monad = d$monad, n.blocks = 2, n.hmmstates = 2,
                              mmsbm.control = list(seed = 123, svi = FALSE, hessian = FALSE)),
                 "hidden Markov states cannot be told apart")
  ## The states are equally likely in the only period
  expect_equal(unname(fit$Kappa), matrix(0.5, 2, 1))
  expect_true(all(is.finite(fit$MixedMembership)))
  expect_equal(colSums(fit$MixedMembership), rep(1, ncol(fit$MixedMembership)), ignore_attr = TRUE)
  expect_true(all(is.finite(predict(fit))))
  ## There are no transitions to run forward: forecasts keep the state probabilities, and
  ## are the in-sample predictions
  expect_true(all(fit$TransitionKernel == 0))
  expect_equal(predict(fit, forecast = TRUE), predict(fit))
  expect_equal(predict(fit, forecast = TRUE, type = "mm"), predict(fit, type = "mm"))
  pred <- predict(fit, new.data.dyad = d$dyad, new.data.monad = d$monad, forecast = TRUE, type = "response")
  expect_true(all(is.finite(pred)))
  expect_equal(pred, predict(fit, new.data.dyad = d$dyad, new.data.monad = d$monad, type = "response"))
  ## With standard errors, the warning about the states is not followed by one per draw of
  ## the latent variables saying that states are empty
  seen <- character()
  fit <- withCallingHandlers(mmsbm(y ~ z, ~ x, senderID = "sender", receiverID = "receiver", nodeID = "node",
                                   data.dyad = d$dyad, data.monad = d$monad, n.blocks = 2, n.hmmstates = 2,
                                   mmsbm.control = list(seed = 123, svi = FALSE, se_sim = 3)),
                             warning = function(w){
                               seen <<- c(seen, conditionMessage(w))
                               invokeRestart("muffleWarning")
                             })
  expect_identical(sum(grepl("cannot be told apart", seen)), 1L)
  expect_false(any(grepl("states are empty", seen)))
  expect_false(anyNA(fit$vcov_monad))
})
