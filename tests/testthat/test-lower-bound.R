## LowerBound: the value returned with a fit is the variational bound at the returned
## estimates, recomputed here in plain R (helper-bound.R) from the elements of the fit

test_that("the lower bound of full-batch fits equals an independent computation", {
  for(name in all_fits){
    fit <- test_fit(name)
    expect_equal(fit$LowerBound, lower_bound_r(fit), tolerance = 1e-9, info = name)
  }
})

test_that("the lower bound of stochastic fits is evaluated at the current estimates for all dyads", {
  for(name in c("uni_static", "uni_dynamic", "bi_static", "bi_dynamic")){
    ## (few iterations, also for the period-specific fits that initialize the dynamic bipartite model)
    args <- test_call(name, list(svi = TRUE, batch_size = 0.3, vi_iter = 25, init_vi_iter = 200, hessian = FALSE))
    fit <- suppressWarnings(do.call(mmsbm, args))
    expect_equal(fit$LowerBound, lower_bound_r(fit), tolerance = 1e-9, info = name)
  }
})

test_that("the lower bound holds for models without predictors and for a given 'eta'", {
  d <- test_data("uni_dynamic")
  fit <- mmsbm(y ~ 1, senderID = "sender", receiverID = "receiver", timeID = "time",
               data.dyad = d$dyad, n.blocks = 2, n.hmmstates = 2,
               mmsbm.control = list(seed = 5, svi = FALSE, hessian = FALSE, eta = 3))
  ## No predictors: every node has the same concentrations, and the bound needs no scaling
  dyad <- fit$dyadic.data
  loglik <- 0
  for(g in 1:2){
    for(h in 1:2){
      p <- plogis(fit$BlockModel[g, h])
      loglik <- loglik + sum(fit$SenderPhi[g, ] * fit$ReceiverPhi[h, ] * (fit$Y * log(p) + (1 - fit$Y) * log1p(-p)))
    }
  }
  xlogx <- function(p)ifelse(p > 0, p * log(p), 0)
  entropy <- -sum(xlogx(fit$SenderPhi)) - sum(xlogx(fit$ReceiverPhi))
  period <- match(as.character(fit$monadic.data[["(tid)"]]), colnames(fit$Kappa))
  node <- 0
  for(m in 1:2){
    alpha <- matrix(exp(fit$MonadCoef[1, , m]), nrow(fit$CountMatrix), 2, byrow = TRUE)
    per_node <- rowSums(lgamma(alpha + fit$CountMatrix) - lgamma(alpha)) +
      lgamma(rowSums(alpha)) - lgamma(rowSums(alpha) + c(fit$TotNodes))
    node <- node + sum(per_node * fit$Kappa[m, period])
  }
  prior <- -sum(0.5 * (fit$BlockModel - matrix(c(5, -5, -5, 5), 2))^2 / 5) - sum(0.5 * fit$MonadCoef^2 / 5)
  expect_equal(fit$LowerBound, loglik + entropy + node + prior + bound_hmm(fit$Kappa, eta = 3), tolerance = 1e-9)
})

test_that("the lower bound stays below what the estimates allow", {
  ## No bound of the log joint density can exceed the log-likelihood of every dyad under the
  ## pair of groups that suits it best
  for(name in c("uni_static", "uni_dynamic", "bi_static", "bi_dynamic")){
    fit <- test_fit(name)
    lin <- fit$dyadic.data$z * fit$DyadCoef[["z"]]
    best <- rep(-Inf, length(fit$Y))
    for(g in seq_len(nrow(fit$BlockModel))){
      for(h in seq_len(ncol(fit$BlockModel))){
        p <- plogis(fit$BlockModel[g, h] + lin)
        best <- pmax(best, fit$Y * log(p) + (1 - fit$Y) * log1p(-p))
      }
    }
    expect_lt(fit$LowerBound, sum(best))
  }
})

test_that("the bound is returned for every iteration from the second one on", {
  fit <- test_fit("uni_static")
  expect_length(fit$LowerBound_full, fit$niter - 2)
  ## It grows with the size of the network: it is a sum over dyads and nodes, not an average
  expect_lt(fit$LowerBound, -0.1 * nrow(fit$dyadic.data))
})
