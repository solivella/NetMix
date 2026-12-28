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
  default <- do.call(mmsbm, test_call("uni_static", list(hessian = FALSE)))
  for(control in list(list(spectral = FALSE), list(init_gibbs = TRUE), list(init_gibbs = TRUE, alpha = 0.5))){
    fit <- do.call(mmsbm, test_call("uni_static", c(list(hessian = FALSE), control)))
    expect_identical(dim(fit$MixedMembership), c(2L, 20L))
    expect_true(is.finite(fit$LowerBound))
    ## The sampler starts the model elsewhere. (Plain k-means can find the clusters of the
    ## spectral initializer, as it does on these data, and give the same fit.)
    if(isTRUE(control$init_gibbs)){
      expect_false(identical(fit$MixedMembership, default$MixedMembership))
    }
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

test_that("the controls of the initial fits of dynamic bipartite models are used", {
  skip_on_cran()   # five fits of a dynamic bipartite model: about five seconds
  default <- test_fit("bi_dynamic")
  for(control in list(list(init_svi = FALSE), list(init_conv_tol = 0.1), list(init_batch_size = 0.5),
                      list(beta_init_ols = FALSE), list(b_init_mm = FALSE))){
    fit <- without_convergence_warning(do.call(mmsbm, test_call("bi_dynamic", c(list(hessian = FALSE), control))))
    expect_false(identical(fit$MixedMembership1, default$MixedMembership1), info = names(control))
    expect_equal(colSums(fit$MixedMembership1), rep(1, 36), tolerance = 1e-8, ignore_attr = TRUE)
  }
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

test_that("controls have their documented defaults for one-mode and for bipartite models", {
  control <- NetMix:::.mmsbmControl
  one_mode <- control(list(), 2, 1, TRUE, FALSE)
  bipartite <- control(list(), c(2, 3), 1, TRUE, TRUE)
  shared <- list(spectral = TRUE, init_gibbs = FALSE, threads = 1, alpha = 1, delay = 1,
                 missing = "indicator method", vi_iter = 500, hessian = TRUE, se_sim = 10,
                 dyad_vcov_samp = 100, opt_iter = 1e4, assortative = TRUE, mu_block = c(5, -5),
                 var_block = c(5, 5), mu_gamma = 0, var_gamma = 5, eta = 1, permute = TRUE,
                 conv_tol = 1e-3, verbose = FALSE, opt_restart = FALSE, phi_shuffle = FALSE,
                 init_nstarts = c(5, 5), init_vi_iter = 1e4, init_conv_tol = 1e-3, init_svi = TRUE,
                 init_parallel = FALSE)
  for(nm in names(shared)){
    expect_identical(one_mode[[nm]], shared[[nm]], info = paste("one-mode,", nm))
    expect_identical(bipartite[[nm]], shared[[nm]], info = paste("bipartite,", nm))
  }
  ## One-mode models: stochastic inference on batches of 5% of the nodes, initial coefficients
  ## and blockmodel drawn from their priors
  expect_true(one_mode$svi)
  expect_identical(one_mode$batch_size, list(0.05))
  expect_identical(one_mode$forget_rate, 0.75)
  expect_false(one_mode$beta_init_ols)
  expect_false(one_mode$b_init_mm)
  expect_identical(one_mode[c("mu_beta", "var_beta")], list(mu_beta = list(0), var_beta = list(5)))
  ## Bipartite models: full batch, initial coefficients and blockmodel from the initial memberships
  expect_false(bipartite$svi)
  expect_identical(bipartite$batch_size, list(1, 1))
  expect_identical(bipartite$init_batch_size, list(1, 1))
  expect_identical(bipartite$forget_rate, 0)
  expect_true(bipartite$beta_init_ols)
  expect_true(bipartite$b_init_mm)
  expect_identical(bipartite[c("mu_beta", "var_beta")], list(mu_beta = list(0, 0), var_beta = list(5, 5)))
  ## Stochastic inference asked for in a bipartite model uses the same batches as one-mode models
  expect_identical(control(list(svi = TRUE), c(2, 3), 1, TRUE, TRUE)$batch_size, list(0.05, 0.05))
  ## Several hidden Markov states: initial memberships from the Gibbs sampler, for every model
  expect_true(control(list(), 2, 2, TRUE, FALSE)$init_gibbs)
  expect_true(control(list(), c(2, 3), 2, TRUE, TRUE)$init_gibbs)
  ## A disassortative model switches the prior means of the blockmodel
  expect_identical(control(list(assortative = FALSE), 2, 1, TRUE, FALSE)$mu_block, c(-5, 5))
})
