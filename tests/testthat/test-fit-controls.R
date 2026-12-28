## Defaults of the controls, the formulas kept with a fit, and other kinds of edges

test_that("bipartite models are estimated in full batch by default, one-mode models stochastically", {
  full_batch <- do.call(mmsbm, test_call("bi_static", list(hessian = FALSE)))
  default <- do.call(mmsbm, test_call("bi_static", list(hessian = FALSE, svi = NULL)))
  expect_identical(default$MixedMembership1, full_batch$MixedMembership1)
  expect_identical(default$LowerBound, full_batch$LowerBound)

  ## With few iterations, a stochastic fit differs from a full-batch one
  args <- test_call("uni_static", list(hessian = FALSE, svi = NULL, vi_iter = 10))
  default <- suppressWarnings(do.call(mmsbm, args))
  stochastic <- suppressWarnings(do.call(mmsbm, test_call("uni_static", list(hessian = FALSE, svi = TRUE, vi_iter = 10))))
  full_batch <- suppressWarnings(do.call(mmsbm, test_call("uni_static", list(hessian = FALSE, vi_iter = 10))))
  expect_identical(default$MixedMembership, stochastic$MixedMembership)
  expect_false(identical(default$MixedMembership, full_batch$MixedMembership))
})

test_that("the optimizer keeps its current values and group indicators a fixed order by default", {
  for(name in c("uni_static", "bi_static")){
    default <- do.call(mmsbm, test_call(name, list(hessian = FALSE)))
    explicit <- do.call(mmsbm, test_call(name, list(hessian = FALSE, opt_restart = FALSE, phi_shuffle = FALSE)))
    expect_identical(explicit$LowerBound, default$LowerBound, info = name)
    ## Both switches can be turned on
    switched <- suppressWarnings(do.call(mmsbm, test_call(name, list(hessian = FALSE, opt_restart = TRUE, phi_shuffle = TRUE, vi_iter = 30))))
    expect_true(is.finite(switched$LowerBound), info = name)
    mm <- if(switched$bipartite) switched$MixedMembership1 else switched$MixedMembership
    expect_equal(colSums(mm), rep(1, ncol(mm)), tolerance = 1e-8, ignore_attr = TRUE, info = name)
  }
})

test_that("one-mode initial memberships can come from k-means or from a Gibbs sampler", {
  for(control in list(list(spectral = FALSE), list(init_gibbs = TRUE), list(init_gibbs = TRUE, alpha = 0.5))){
    fit <- do.call(mmsbm, test_call("uni_static", c(list(hessian = FALSE), control)))
    expect_identical(dim(fit$MixedMembership), c(2L, 20L))
    expect_true(is.finite(fit$LowerBound))
  }
  ## Groups of several periods are matched exactly or by graph matching
  fit <- do.call(mmsbm, test_call("uni_dynamic", list(hessian = FALSE, permute = FALSE, init_gibbs = FALSE)))
  expect_identical(dim(fit$MixedMembership), c(2L, 60L))
})

test_that("the period-specific fits that initialize dynamic bipartite models can run in parallel", {
  skip_if_not_installed("future.apply")
  sequential <- do.call(mmsbm, test_call("bi_dynamic", list(hessian = FALSE)))
  parallel <- do.call(mmsbm, test_call("bi_dynamic", list(hessian = FALSE, init_parallel = TRUE)))
  expect_identical(parallel$init, sequential$init)
  expect_equal(parallel$MixedMembership1, sequential$MixedMembership1, tolerance = 1e-8)
  expect_equal(parallel$LowerBound, sequential$LowerBound, tolerance = 1e-8)
})

test_that("initial memberships given for every node skip the period-specific fits", {
  start <- test_fit("bi_dynamic")
  fit <- do.call(mmsbm, test_call("bi_dynamic", list(hessian = FALSE,
                                                     mm_init_t = list(start$MixedMembership1, start$MixedMembership2))))
  expect_null(fit$init)
  expect_identical(dim(fit$MixedMembership1), dim(start$MixedMembership1))
})

test_that("a model fitted inside a function can be used outside it", {
  fit_in_function <- function(d){
    dyad_formula <- y ~ z
    monad_formula <- ~ x
    mmsbm(dyad_formula, monad_formula, senderID = "sender", receiverID = "receiver", nodeID = "node",
          data.dyad = d$dyad, data.monad = d$monad, n.blocks = 2,
          mmsbm.control = list(seed = 1, svi = FALSE, hessian = FALSE))
  }
  d <- test_data("uni_static")
  fit <- fit_in_function(d)
  ## The formulas themselves are kept, not the names of the variables that held them
  expect_s3_class(fit$forms$formula.dyad, "formula")
  expect_s3_class(fit$forms$formula.monad, "formula")
  expect_identical(all.vars(fit$forms$formula.monad), "x")
  expect_identical(dim(predict(fit, new.data.monad = d$monad[1:4, ], type = "mm")), c(2L, 4L))
  expect_length(simulate(fit, seed = 1, new.data.dyad = d$dyad[1:9, ])[[1]], 9)
  expect_length(covFX(fit, "x", 1), 7)
})

test_that("the default monadic formula does not keep the workspace of mmsbm()", {
  d <- test_data("uni_static")
  fit <- mmsbm(y ~ z, senderID = "sender", receiverID = "receiver", data.dyad = d$dyad, n.blocks = 2,
               mmsbm.control = list(seed = 1, svi = FALSE, hessian = FALSE))
  expect_s3_class(fit$forms$formula.monad, "formula")
  kept <- ls(environment(fit$forms$formula.monad), all.names = TRUE)
  expect_false(any(c("soc_mats", "mfd", "ctrl", "X_t") %in% kept))
  ## Nor do the models returned by chooseK()
  res <- chooseK(y ~ z, k1 = 2, senderID = "sender", receiverID = "receiver",
                 train.data.dyad = d$dyad[1:300, ], test.data.dyad = d$dyad[301:380, ],
                 mmsbm.control = list(seed = 1, svi = FALSE, hessian = FALSE))
  kept <- ls(environment(res$train_models[[1]]$forms$formula.monad), all.names = TRUE)
  expect_false(any(c("soc_mats", "mfd", "train_models", "ktry") %in% kept))
})

test_that("one-mode models take binomial edges and proportions", {
  d <- test_data("uni_static")
  set.seed(9)
  dyad <- transform(d$dyad, n = 5)
  dyad$y <- rbinom(nrow(dyad), 5, ifelse(d$dyad$y == 1, 0.8, 0.1))
  for(gibbs in c(FALSE, TRUE)){
    fit <- mmsbm(y ~ z, ~ x, senderID = "sender", receiverID = "receiver", nodeID = "node",
                 data.dyad = dyad, data.monad = d$monad, n.blocks = 2, trialsID = "n",
                 mmsbm.control = list(seed = 1, svi = FALSE, hessian = FALSE, init_gibbs = gibbs))
    expect_identical(fit$forms$trialsID, "n")
    expect_equal(colSums(fit$MixedMembership), rep(1, 20), tolerance = 1e-8, ignore_attr = TRUE)
    expect_true(all(simulate(fit, seed = 1)[[1]] <= 5))
    ## The planted groups carry over from the binary network
    expect_gt(mm_cor(fit$MixedMembership, d$truth), 0.8)
  }
  ## Edge values between zero and one need no trials
  fit <- mmsbm(I(y / n) ~ z, ~ x, senderID = "sender", receiverID = "receiver", nodeID = "node",
               data.dyad = dyad, data.monad = d$monad, n.blocks = 2,
               mmsbm.control = list(seed = 1, svi = FALSE, hessian = FALSE))
  expect_true(all(fit$Y >= 0 & fit$Y <= 1))
  expect_true(is.finite(fit$LowerBound))
})

test_that("verbose fits report their progress", {
  args <- test_call("uni_static", list(hessian = FALSE, verbose = TRUE))
  out <- capture.output(fit <- do.call(mmsbm, args))
  expect_true(any(grepl("Estimating model", out, fixed = TRUE)))
  expect_true(any(grepl("done after", out, fixed = TRUE)))
})

test_that("a model of a single period with many groups does not try every order of its groups", {
  ## Trying the 11! orders of eleven groups would take hours; a single period needs none
  d <- test_data("uni_static")
  setTimeLimit(elapsed = 60, transient = TRUE)
  on.exit(setTimeLimit(elapsed = Inf))
  fit <- suppressWarnings(mmsbm(y ~ 1, ~ 1, senderID = "sender", receiverID = "receiver",
                                data.dyad = d$dyad, n.blocks = 11,
                                mmsbm.control = list(seed = 123, svi = FALSE, hessian = FALSE, vi_iter = 3)))
  expect_identical(dim(fit$MixedMembership), c(11L, 20L))
  expect_identical(dim(fit$BlockModel), c(11L, 11L))
})
