## bootBlockmodel(): parametric bootstrap of the blockmodel, and the two things it is built
## on: networks drawn from a fitted model, and the model estimated again from what the fitted
## object holds

## bootBlockmodel() without its two warnings, about refits that were left out and about
## standard errors far above the robust ones: whether the refits of these small networks give
## them depends on rounding
quiet_boot <- function(...){
  withCallingHandlers(bootBlockmodel(...), warning = function(w){
    if(grepl("refits were left out|more than three times the robust one", conditionMessage(w))){
      invokeRestart("muffleWarning")
    }
  })
}

## Calls of .refitModel(), .matchGroups() or .simDraw() are counted, and `change` is applied
## to the result of those whose number it is given, for the rest of the calling test
local_changed_step <- function(step, change, env = parent.frame()){
  n_call <- 0L
  original <- get(step, asNamespace("NetMix"))
  changed <- function(...){
    n_call <<- n_call + 1L
    change(n_call, original(...))
  }
  do.call(local_mocked_bindings, c(stats::setNames(list(changed), step), list(.package = "NetMix", .env = env)))
}

## The model of a fitted object estimated again on the edge values `y` from `seed`, as the
## refits of the bootstrap are
refit <- function(fit, y = fit$Y, seed = fit$seed){
  fams <- seq_len(if(fit$bipartite) 2L else 1L)
  dyad <- NetMix:::.predDyad(fit)
  monad <- lapply(fams, function(f)NetMix:::.predMonad(fit, f))
  NetMix:::.refitModel(NetMix:::.refitSpec(fit, dyad, monad), y, seed)
}

## Elements of a fit that must be those of another fit of the same model to the same data
expect_same_estimates <- function(new, old, info = NULL){
  elements <- c("BlockModel", "DyadCoef", "Kappa", "TransitionKernel", "LowerBound", "niter", "converged",
                grep("^(MixedMembership|MonadCoef|CountMatrix)", names(old), value = TRUE))
  for(el in elements){
    expect_identical(unname(unclass(new[[el]])), unname(unclass(old[[el]])), info = paste(info, el))
  }
  for(el in grep("^MixedMembership", names(old), value = TRUE)){
    expect_identical(colnames(new[[el]]), colnames(old[[el]]), info = paste(info, el))
  }
}

## One network drawn from a fitted model, written out step by step: a hidden Markov state for
## every period (with the probabilities in Kappa), a mixed-membership vector for every node
## under the coefficients of the state of its period (from its concentrations plus, with
## `counts`, its counts of group instantiations), a group for the sender and for the receiver of
## every dyad, and the edges. Random numbers are drawn in the order in which simulate() draws them.
reference_draw <- function(fit, counts){
  fams <- seq_len(if(fit$bipartite) 2L else 1L)
  rf <- length(fams)
  dyad <- NetMix:::.predDyad(fit)
  monad <- lapply(fams, function(f)NetMix:::.predMonad(fit, f))
  node_period <- lapply(monad, function(m)as.character(m$data[["(tid)"]]))
  periods <- unique(unlist(node_period))
  kappa <- fit$Kappa[, periods, drop = FALSE]
  states <- matrix(apply(kappa, 2, function(prob)rmultinom(1, 1, prob)), nrow = nrow(kappa))
  mm <- lapply(fams, function(f){
    coefs <- NetMix:::.fam(fit, "MonadCoef", f)
    in_state <- states[, match(node_period[[f]], periods), drop = FALSE]
    draws <- lapply(seq_len(dim(coefs)[3]), function(m){
      alpha <- t(exp(monad[[f]]$X %*% coefs[, , m]))
      if(counts){
        alpha <- alpha + t(monad[[f]]$C_mat)
      }
      matrix(apply(alpha, 2, function(a){
        g <- rgamma(length(a), a, 1)
        g / sum(g)
      }), nrow = nrow(alpha))
    })
    Reduce("+", lapply(seq_along(draws), function(m)draws[[m]] * rep(in_state[m, ], each = nrow(draws[[m]]))))
  })
  node_of <- function(id, m){
    match(paste(dyad$data[[id]], dyad$data[["(tid)"]], sep = "@"),
          paste(m$data[["(nid)"]], m$data[["(tid)"]], sep = "@"))
  }
  z <- getZ(mm[[1]][, node_of("(sid)", monad[[1]]), drop = FALSE])
  w <- getZ(mm[[rf]][, node_of("(rid)", monad[[rf]]), drop = FALSE])
  groups <- cbind(c(seq_len(nrow(z)) %*% z), c(seq_len(nrow(w)) %*% w))
  eta <- fit$BlockModel[groups] + c(dyad$X %*% c(0, fit$DyadCoef))
  trials <- if(is.null(fit$forms$trialsID)) 1 else fit$dyadic.data[["(trialid)"]]
  list(Y = rbinom(length(eta), trials, plogis(eta)), MixedMembership = mm)
}

## The setup from which bootBlockmodel() draws the networks of a fitted model
sim_setup <- function(fit){
  fams <- seq_len(if(fit$bipartite) 2L else 1L)
  dyad <- NetMix:::.predDyad(fit)
  monad <- lapply(fams, function(f)NetMix:::.predMonad(fit, f))
  NetMix:::.simSetup(fit, dyad, monad, NetMix:::.dyadNodes(fit, dyad, monad[c(1L, length(fams))]))
}

test_that("the result has the layout of the blockmodel and of its covariance matrix", {
  for(name in c("uni_static", "uni_undirected", "bi_static")){
    fit <- test_fit(name)
    bt <- quiet_boot(fit, n.boot = 6, seed = 5)
    expect_named(bt, c("vcov", "se", "se.robust", "replicates", "n.boot", "n.used", "left.out", "refits"), info = name)
    ## One parameter per pair of groups, as in vcov(): a single one for the two pairs that two
    ## groups of an undirected network form
    expect_identical(dimnames(bt$vcov), dimnames(vcov(fit, "BlockModel")), info = name)
    expect_identical(colnames(bt$replicates), colnames(bt$vcov), info = name)
    expect_equal(bt$vcov, stats::cov(bt$replicates), info = name)
    expect_identical(dimnames(bt$se), dimnames(fit$BlockModel), info = name)
    expect_identical(dimnames(bt$se.robust), dimnames(fit$BlockModel), info = name)
    ## The robust standard errors: 1.4826 times the median absolute deviation of the replicates
    robust <- apply(bt$replicates, 2, function(v)1.4826 * stats::median(abs(v - stats::median(v))))
    if(name == "uni_undirected"){
      expect_identical(nrow(bt$vcov), 3L)
      expect_identical(bt$se, t(bt$se))
      expect_equal(bt$se[lower.tri(bt$se, TRUE)], sqrt(diag(bt$vcov)), ignore_attr = TRUE)
      expect_identical(bt$se.robust, t(bt$se.robust))
      expect_equal(bt$se.robust[lower.tri(bt$se.robust, TRUE)], robust, ignore_attr = TRUE)
    } else {
      expect_equal(c(bt$se), sqrt(diag(bt$vcov)), ignore_attr = TRUE, info = name)
      expect_equal(c(bt$se.robust), robust, ignore_attr = TRUE, info = name)
    }
    expect_true(all(is.finite(bt$se) & bt$se > 0), info = name)
    expect_true(all(is.finite(bt$se.robust) & bt$se.robust > 0), info = name)
    ## Every refit is accounted for
    expect_identical(bt$n.boot, 6L, info = name)
    expect_named(bt$left.out, c("error", "not.converged", "poor.match"), info = name)
    expect_identical(bt$n.used + sum(bt$left.out), 6L, info = name)
    expect_identical(nrow(bt$refits), 6L, info = name)
    expect_named(bt$refits, c("status", "cor", "block.agrees"), info = name)
    expect_identical(rownames(bt$replicates), as.character(which(bt$refits$status == "used")), info = name)
    expect_identical(nrow(bt$replicates), bt$n.used, info = name)
    expect_true(all(bt$refits$cor[bt$refits$status == "used"] >= 0.5), info = name)
    ## The matrix can take the place of the one in the fitted object, which vcov() returns
    fit$vcov_blockmodel <- bt$vcov
    expect_identical(vcov(fit, "BlockModel"), bt$vcov, info = name)
  }
})

test_that("a fit without standard errors gets the same layout", {
  fit <- do.call(mmsbm, test_call("uni_static", list(hessian = FALSE)))
  expect_null(fit$vcov_blockmodel)
  bt <- quiet_boot(fit, n.boot = 4, seed = 5)
  expect_identical(dimnames(bt$vcov), dimnames(vcov(test_fit("uni_static"), "BlockModel")))
})

test_that("the refits of well-separated groups keep the groups of the fit apart", {
  ## Ties within the first group are much more likely than within the second
  fit <- test_fit("uni_static")
  block <- fit$BlockModel
  bt <- quiet_boot(fit, n.boot = 10, seed = 3)
  avg <- colMeans(bt$replicates)
  expect_lt(abs(avg[["Group 1:Group 1"]] - block[1, 1]), abs(avg[["Group 1:Group 1"]] - block[2, 2]))
  expect_lt(abs(avg[["Group 2:Group 2"]] - block[2, 2]), abs(avg[["Group 2:Group 2"]] - block[1, 1]))
})

test_that("groups are matched through the memberships that were drawn", {
  set.seed(1)
  drawn <- prop.table(matrix(rgamma(3 * 12, 0.5), 3), 2)
  ## A refit that recovers the memberships under other labels: its first group is the third, ...
  est <- drawn[c(3, 1, 2), ]
  match <- NetMix:::.matchGroups(est, drawn)
  expect_identical(match$perm, c(2L, 3L, 1L))
  expect_identical(est[match$perm, ], drawn)
  expect_equal(match$cor, 1)
  ## Equal memberships in every group, for every node, match no order of the groups
  expect_true(is.na(NetMix:::.matchGroups(matrix(1 / 3, 3, 12), drawn)$cor))
})

test_that("the same seed gives the same result, and leaves the generator in the same state", {
  fit <- test_fit("uni_static")
  first <- quiet_boot(fit, n.boot = 4, seed = 8)
  state <- .Random.seed
  expect_identical(quiet_boot(fit, n.boot = 4, seed = 8), first)
  expect_identical(.Random.seed, state)
  ## Without a seed the current state of the generator is used
  set.seed(8)
  expect_identical(quiet_boot(fit, n.boot = 4), first)
  expect_false(identical(quiet_boot(fit, n.boot = 4, seed = 9)$replicates, first$replicates))
})

test_that("the first refits of a longer run are the refits of a shorter run with the same seed", {
  fit <- test_fit("uni_static")
  short <- quiet_boot(fit, n.boot = 3, seed = 8)
  state <- .Random.seed
  long <- quiet_boot(fit, n.boot = 6, seed = 8)
  ## ... and the generator is left in the same state, however many refits there are
  expect_identical(.Random.seed, state)
  expect_identical(long$refits[1:3, ], short$refits)
  expect_gt(nrow(short$replicates), 0L)
  expect_identical(long$replicates[rownames(short$replicates), , drop = FALSE], short$replicates)
  expect_false(identical(long$refits[4:6, "cor"], short$refits[, "cor"]))
})

test_that("refits handed to the workers of a parallel plan give the same result", {
  fits <- lapply(c("uni_static", "bi_dynamic_binomial"), test_fit)
  sequential <- lapply(fits, function(fit)quiet_boot(fit, n.boot = 4, seed = 8))
  state <- .Random.seed
  local_two_workers()
  expect_true(NetMix:::.parallelPlan())
  for(i in seq_along(fits)){
    parallel <- quiet_boot(fits[[i]], n.boot = 4, seed = 8)
    expect_identical(parallel$refits$status, sequential[[i]]$refits$status)
    ## (workers that use another linear algebra library than the session differ by rounding)
    expect_equal(parallel, sequential[[i]], tolerance = 1e-8)
  }
  expect_identical(.Random.seed, state)
})

test_that("the model is estimated again exactly from what the fitted object holds", {
  for(name in all_fits){
    fit <- test_fit(name)
    expect_same_estimates(suppressWarnings(refit(fit)), fit, info = name)
  }
})

test_that("the controls of the call are kept, without initial values", {
  fit <- test_fit("bi_dynamic")
  kept <- fit$forms$mmsbm.control
  expect_setequal(names(kept), c("seed", "svi", "init_nstarts", "mu_beta", "var_beta", "mu_gamma", "var_gamma"))
  expect_identical(kept$seed, 123)
  expect_identical(kept$init_nstarts, c(2, 1))
  ## Priors are those of the model: a value per coefficient of each family, group and state
  expect_identical(dim(kept$var_beta[[1]]), c(2L, 2L, 2L))
  expect_identical(rownames(kept$var_beta[[2]]), c("(Intercept)", "x"))
  expect_identical(names(kept$var_gamma), "z")
  expect_identical(fit$forms$start.values, character(0))

  args <- test_call("uni_static", list(hessian = FALSE, gamma_init = 0.2, var_gamma = 2))
  with_start <- do.call(mmsbm, args)
  expect_identical(with_start$forms$start.values, "gamma_init")
  expect_false("gamma_init" %in% names(with_start$forms$mmsbm.control))
  expect_equal(with_start$forms$mmsbm.control$var_gamma, 2, ignore_attr = TRUE)
  ## Refits start from the default initial values: here, as a fit without the initial value does
  args$mmsbm.control$gamma_init <- NULL
  expect_same_estimates(refit(with_start), do.call(mmsbm, args))
})

test_that("models with missing values are estimated again on the observations that were used", {
  d <- test_data("uni_static")
  set.seed(3)
  monad <- transform(d$monad, w = rnorm(20))
  monad$x[c(2, 9)] <- NA
  dyad <- d$dyad
  dyad$z[c(5, 50, 200)] <- NA
  for(method in c("indicator method", "listwise deletion")){
    fit <- suppressMessages(mmsbm(y ~ z, ~ x * w, senderID = "sender", receiverID = "receiver", nodeID = "node",
                                  data.dyad = dyad, data.monad = monad, n.blocks = 2,
                                  mmsbm.control = list(seed = 1, svi = FALSE, hessian = FALSE, missing = method,
                                                       var_beta = c(x = 2), mu_gamma = 0.1)))
    if(method == "indicator method"){
      expect_identical(nrow(fit$dyadic.data), nrow(dyad), info = method)
      expect_true(all(c("x_missing", "x:w") %in% rownames(fit$MonadCoef)), info = method)
      expect_named(fit$DyadCoef, c("z", "z_missing"), info = method)
    } else {
      ## Two nodes, and the dyads they take part in, are not in the model
      expect_identical(ncol(fit$MixedMembership), 18L, info = method)
      expect_lt(nrow(fit$dyadic.data), nrow(dyad) - 3L)
    }
    expect_same_estimates(suppressMessages(refit(fit)), fit, info = method)
    bt <- quiet_boot(fit, n.boot = 4, seed = 2)
    expect_identical(dim(bt$vcov), c(4L, 4L), info = method)
    expect_identical(bt$n.used + sum(bt$left.out), 4L, info = method)
  }
})

test_that("binomial models are estimated again with the trials of every dyad", {
  fit <- test_fit("bi_binomial")
  fams <- 1:2
  dyad <- NetMix:::.predDyad(fit)
  monad <- lapply(fams, function(f)NetMix:::.predMonad(fit, f))
  spec <- NetMix:::.refitSpec(fit, dyad, monad)
  expect_identical(spec$trialsID, "trials")
  expect_identical(spec$data.dyad$trials, fit$dyadic.data[["(trialid)"]])
  ## Networks are drawn with those trials
  set.seed(1)
  net <- NetMix:::.simDraw(sim_setup(fit), counts = FALSE)
  expect_true(all(net$Y >= 0 & net$Y <= 4))
  expect_gt(max(net$Y), 1)
  bt <- quiet_boot(fit, n.boot = 4, seed = 5)
  expect_identical(dimnames(bt$se), dimnames(fit$BlockModel))
  expect_identical(bt$n.used + sum(bt$left.out), 4L)
})

test_that("simulate() draws what it drew before networks were drawn by a function of their own", {
  for(name in all_fits){
    fit <- test_fit(name)
    set.seed(4)
    expected <- list(reference_draw(fit, counts = TRUE)$Y, reference_draw(fit, counts = TRUE)$Y)
    state <- .Random.seed
    sims <- simulate(fit, nsim = 2, seed = 4)
    expect_identical(sims[[1]], expected[[1]], info = name)
    expect_identical(sims[[2]], expected[[2]], info = name)
    expect_identical(.Random.seed, state, info = name)
  }
})

test_that("the networks of the bootstrap are drawn from the monadic coefficients alone", {
  for(name in all_fits){
    fit <- test_fit(name)
    set.seed(6)
    expected <- reference_draw(fit, counts = FALSE)
    set.seed(6)
    net <- NetMix:::.simDraw(sim_setup(fit), counts = FALSE)
    expect_identical(net$Y, expected$Y, info = name)
    expect_identical(net$MixedMembership, expected$MixedMembership, info = name)
  }
  ## Memberships average to the shares that the coefficients give each node, which are not the
  ## memberships estimated for it from its ties
  fit <- test_fit("uni_static")
  setup <- sim_setup(fit)
  set.seed(1)
  avg <- Reduce("+", lapply(1:300, function(i)NetMix:::.simDraw(setup, counts = FALSE)$MixedMembership[[1]])) / 300
  alpha <- t(exp(NetMix:::.predMonad(fit, 1)$X %*% fit$MonadCoef[, , 1]))
  expect_equal(avg, prop.table(alpha, 2), tolerance = 0.1, ignore_attr = TRUE)
  expect_gt(max(abs(avg - fit$MixedMembership)), 0.2)
})

test_that("with several hidden Markov states, every period is drawn in its estimated state", {
  fit <- test_fit("uni_dynamic")
  ## The states of the four periods are estimated with next to no doubt
  expect_true(all(fit$Kappa < 1e-4 | fit$Kappa > 1 - 1e-4))
  setup <- sim_setup(fit)
  set.seed(2)
  avg <- Reduce("+", lapply(1:300, function(i)NetMix:::.simDraw(setup, counts = FALSE)$MixedMembership[[1]])) / 300
  ## Shares that the coefficients of the state of its period give each node
  X <- NetMix:::.predMonad(fit, 1)$X
  state <- apply(fit$Kappa, 2, which.max)[as.character(fit$monadic.data[["(tid)"]])]
  share <- vapply(seq_len(nrow(X)), function(i){
    prop.table(exp(c(X[i, ] %*% fit$MonadCoef[, , state[i]])))
  }, numeric(2))
  expect_equal(avg, share, tolerance = 0.1, ignore_attr = TRUE)
  ## ... which are not those of the other state
  other <- vapply(seq_len(nrow(X)), function(i){
    prop.table(exp(c(X[i, ] %*% fit$MonadCoef[, , 3L - state[i]])))
  }, numeric(2))
  expect_gt(max(abs(avg - other)), 0.2)
})

test_that("objects that cannot be bootstrapped are refused", {
  fit <- test_fit("uni_static")
  expect_error(bootBlockmodel(list()), "must be a model estimated by mmsbm")
  for(n in list(1, 2.5, 1e10, NA, Inf, c(4, 5), "4")){
    expect_error(bootBlockmodel(fit, n.boot = n),
                 "'n.boot' must be a whole number of refits, at least two and at most one million", info = format(n))
  }
  expect_error(bootBlockmodel(fit, verbose = NA), "'verbose' must be TRUE or FALSE")
  ## A model estimated before the controls of the call were kept
  earlier <- fit
  earlier$forms$mmsbm.control <- NULL
  expect_error(bootBlockmodel(earlier), "does not hold the controls of its call")
  ## A model that did not converge
  stopped <- suppressWarnings(do.call(mmsbm, test_call("uni_static", list(hessian = FALSE, vi_iter = 2))))
  expect_false(as.logical(stopped$converged))
  expect_error(bootBlockmodel(stopped), "The model did not converge")
  ## A model with nodes whose memberships were fixed
  args <- test_call("uni_static", list(hessian = FALSE, fixed_mm = "n01@1",
                                       mm_init_t = matrix(c(0.9, 0.1), 2, 1, dimnames = list(NULL, "n01@1"))))
  fixed <- do.call(mmsbm, args)
  expect_setequal(fixed$forms$start.values, c("mm_init_t", "fixed_mm"))
  expect_error(bootBlockmodel(fixed), "held fixed \\(control fixed_mm\\)")
})

test_that("a model of shares without numbers of trials is refused, and the generator left alone", {
  ## (these fits stop after two iterations: the refusals tested here come before that of a model
  ## that did not converge, which is the one that a model with an accepted outcome then meets)
  args <- test_call("uni_static", list(hessian = FALSE, vi_iter = 2))
  ## Successes out of eight trials, given as shares: networks drawn from such a model have edges
  ## of zero and one only
  set.seed(2)
  successes <- rbinom(nrow(args$data.dyad), 8, 0.2 + 0.5 * args$data.dyad$y)
  args$data.dyad$y <- successes / 8
  shares <- without_convergence_warning(do.call(mmsbm, args))
  expect_null(shares$forms$trialsID)
  expect_false(as.logical(shares$converged))
  state <- .Random.seed
  expect_error(bootBlockmodel(shares, n.boot = 4, seed = 1),
               "edge values of the model are not all zero or one.*without numbers of trials \\(trialsID\\)")
  expect_identical(.Random.seed, state)
  ## The same successes with their numbers of trials are accepted
  args$data.dyad$y <- successes
  args$data.dyad$trials <- 8
  args$trialsID <- "trials"
  counts <- without_convergence_warning(do.call(mmsbm, args))
  expect_error(bootBlockmodel(counts, n.boot = 4, seed = 1), "The model did not converge")
  ## ... and so is an outcome of TRUE and FALSE
  args <- test_call("uni_static", list(hessian = FALSE, vi_iter = 2))
  args$data.dyad$y <- args$data.dyad$y == 1
  logical_outcome <- without_convergence_warning(do.call(mmsbm, args))
  expect_type(logical_outcome$Y, "logical")
  expect_error(bootBlockmodel(logical_outcome, n.boot = 4, seed = 1), "The model did not converge")
})

test_that("a model with a formula without an intercept is refused", {
  args <- test_call("uni_static", list(hessian = FALSE, vi_iter = 2))
  args$formula.monad <- ~ 0 + x
  no_monad <- without_convergence_warning(do.call(mmsbm, args))
  expect_identical(rownames(no_monad$MonadCoef), "x")
  expect_error(bootBlockmodel(no_monad, n.boot = 4), "has a formula without an intercept")
  args <- test_call("uni_static", list(hessian = FALSE, vi_iter = 2))
  args$formula.dyad <- y ~ z - 1
  no_dyad <- without_convergence_warning(do.call(mmsbm, args))
  expect_error(bootBlockmodel(no_dyad, n.boot = 4), "has a formula without an intercept")
})

test_that("refits that are left out are counted, and too many of them are an error", {
  fit <- test_fit("uni_static")
  ## Refits that cannot converge: they stop after two iterations
  short <- fit
  short$forms$mmsbm.control$vi_iter <- 2
  expect_error(bootBlockmodel(short, n.boot = 4, seed = 1),
               "4 of the 4 refits were left out \\(0 stopped with an error, 4 did not converge, 0 had groups")
  expect_error(bootBlockmodel(short, n.boot = 4, seed = 1), "a larger vi_iter in the original call")
  ## Refits that stop with an error
  broken <- fit
  broken$forms$mmsbm.control$conv_tol <- "a"
  expect_error(bootBlockmodel(broken, n.boot = 4, seed = 1),
               "4 of the 4 refits were left out \\(4 stopped with an error.*The first error was")
})

test_that("a warning says how many refits were left out", {
  skip_if(utils::packageVersion("testthat") < "3.2.0", "needs local_mocked_bindings()")
  fit <- test_fit("uni_static")
  ## The second and the fifth refit stop with an error
  local_changed_step(".refitModel", function(n, refit)if(n %in% c(2L, 5L)) stop("no fit") else refit)
  warned <- capture_warnings(bt <- bootBlockmodel(fit, n.boot = 10, seed = 5))
  warned <- grep("more than three times the robust one", warned, value = TRUE, invert = TRUE)
  expect_length(warned, 1)
  expect_match(warned, "of the 10 refits were left out \\(2 stopped with an error")
  expect_match(warned, "The standard errors describe the [0-9]+ refits that remain")
  expect_identical(bt$left.out[["error"]], 2L)
  expect_identical(bt$refits$status[c(2, 5)], c("error", "error"))
  expect_true(all(is.na(bt$refits$cor[c(2, 5)])))
  expect_identical(bt$n.used, sum(bt$refits$status == "used"))
  expect_identical(nrow(bt$replicates), bt$n.used)
})

test_that("an error in the draw of a network or in the match of the groups leaves one refit out", {
  skip_if(utils::packageVersion("testthat") < "3.2.0", "needs local_mocked_bindings()")
  fit <- test_fit("uni_static")
  all_refits <- quiet_boot(fit, n.boot = 5, seed = 5)
  with_error_in <- function(step){
    local_changed_step(step, function(n, result)if(n == 3L) stop("no ", step) else result)
    quiet_boot(fit, n.boot = 5, seed = 5)
  }
  for(step in c(".simDraw", ".matchGroups")){
    bt <- with_error_in(step)
    expect_identical(bt$refits$status[3], "error", info = step)
    expect_identical(bt$left.out[["error"]], 1L, info = step)
    ## The other refits are what they are without the error
    expect_identical(bt$refits[-3, ], all_refits$refits[-3, ], info = step)
    expect_identical(bt$replicates, all_refits$replicates[rownames(bt$replicates), ], info = step)
  }
  ## The error of the first refit that failed is given when too many did
  local_changed_step(".matchGroups", function(n, result)stop("no match of refit ", n))
  expect_error(bootBlockmodel(fit, n.boot = 4, seed = 5),
               "4 of the 4 refits were left out \\(4 stopped with an error.*The first error was: no match of refit 1")
})

test_that("a standard error far above the robust one gives a warning that names the parameter", {
  skip_if(utils::packageVersion("testthat") < "3.2.0", "needs local_mocked_bindings()")
  fit <- test_fit("uni_static")
  plain <- quiet_boot(fit, n.boot = 10, seed = 5)
  ## One refit of ten, among those that are used, with a blockmodel far from those of the others
  far <- which(plain$refits$status == "used")[2]
  local_changed_step(".refitModel", function(n, refit){
    if(n == far){
      refit$BlockModel[] <- refit$BlockModel + 60
    }
    refit
  })
  warned <- capture_warnings(bt <- bootBlockmodel(fit, n.boot = 10, seed = 5))
  warned <- grep("refits were left out", warned, value = TRUE, invert = TRUE)
  expect_length(warned, 1)
  expect_match(warned, "is more than three times the robust one \\(se.robust\\) for 4 of the 4 parameters of the blockmodel: ")
  expect_match(warned, "Group 1:Group 1, Group 2:Group 1, Group 1:Group 2, Group 2:Group 2", fixed = TRUE)
  ## (with so few refits, the warning adds that the two can differ by chance)
  expect_match(warned, "With [0-9]+ refits the two can also differ this much by chance")
  ## The refit is kept: it decides the standard errors, and hardly moves the robust ones
  expect_identical(bt$refits$status, plain$refits$status)
  expect_true(all(bt$se > 3 * bt$se.robust))
  expect_true(all(bt$se > 10 * plain$se))
  expect_true(all(bt$se.robust < 3 * plain$se.robust))
  others <- rownames(plain$replicates) != as.character(far)
  expect_equal(bt$replicates[others, ], plain$replicates[others, ])
  expect_equal(bt$replicates[!others, ], plain$replicates[!others, ] + 60)
})

test_that("verbose = TRUE prints a line per refit", {
  fit <- test_fit("uni_static")
  expect_output(quiet_boot(fit, n.boot = 2, seed = 1, verbose = TRUE), "Refit 2 of 2: ")
  expect_silent(quiet_boot(fit, n.boot = 2, seed = 1))
})
