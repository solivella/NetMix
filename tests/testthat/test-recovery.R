## Recovery of planted structure: networks simulated from the model in plain R
## (helper-simulate.R), fitted with default controls. Estimated mixed-memberships must
## correlate with the true ones, under the best relabelling of the groups. These fits take
## longer than the rest of the suite and are not run on CRAN.

fit_default <- function(d, n.blocks, seed, ...){
  suppressWarnings(mmsbm(y ~ z, ~ x, senderID = "sender", receiverID = "receiver", nodeID = "node",
                         data.dyad = d$dyad, data.monad = d$monad, n.blocks = n.blocks,
                         mmsbm.control = list(seed = seed), ...))
}

test_that("a static one-mode model recovers planted memberships", {
  skip_on_cran()
  for(seed in 1:2){
    d <- sim_onemode(n = 100, seed = seed)
    fit <- fit_default(d, 2, seed + 100)
    expect_gt(mm_cor(fit$MixedMembership, d$truth), 0.8)
  }
})

test_that("a static undirected one-mode model recovers planted memberships", {
  skip_on_cran()
  for(seed in 1:2){
    d <- sim_onemode(n = 100, directed = FALSE, seed = seed)
    fit <- fit_default(d, 2, seed + 100, directed = FALSE)
    expect_gt(mm_cor(fit$MixedMembership, d$truth), 0.75)
  }
})

test_that("a dynamic one-mode model recovers planted memberships, and its states in full batch", {
  skip_on_cran()
  ## Six periods; in the last three, memberships hardly depend on the predictor
  d <- sim_onemode(n = 50, times = 1:6, states = c(1, 1, 1, 2, 2, 2),
                   slopes = rbind(c(2, -2), c(0.3, -0.3)), seed = 1)
  fit <- fit_default(d, 2, 101, timeID = "time", n.hmmstates = 2)
  expect_gt(mm_cor(fit$MixedMembership, d$truth), 0.9)

  full_batch <- suppressWarnings(mmsbm(y ~ z, ~ x, senderID = "sender", receiverID = "receiver", nodeID = "node",
                                       timeID = "time", data.dyad = d$dyad, data.monad = d$monad,
                                       n.blocks = 2, n.hmmstates = 2,
                                       mmsbm.control = list(seed = 101, svi = FALSE, hessian = FALSE)))
  expect_gt(mm_cor(full_batch$MixedMembership, d$truth), 0.9)
  state <- apply(full_batch$Kappa, 2, which.max)
  expect_identical(unname(state == state[1]), c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE))
})

test_that("a static bipartite model recovers planted memberships", {
  skip_on_cran()
  for(seed in 1:2){
    d <- sim_bipartite(n = c(30, 20), seed = seed)
    fit <- fit_default(d, c(2, 2), seed + 100, bipartite = TRUE)
    expect_gt(mm_cor(fit$MixedMembership1, d$truth[[1]]), 0.9)
    expect_gt(mm_cor(fit$MixedMembership2, d$truth[[2]]), 0.9)
  }
})

test_that("a static bipartite model with binomial edges recovers planted memberships", {
  skip_on_cran()
  for(seed in 1:2){
    d <- sim_bipartite(n = c(30, 20), n_blocks = c(2, 3), trials = 5, seed = seed)
    fit <- fit_default(d, c(2, 3), seed + 100, bipartite = TRUE, trialsID = "trials")
    expect_gt(mm_cor(fit$MixedMembership1, d$truth[[1]]), 0.8)
    expect_gt(mm_cor(fit$MixedMembership2, d$truth[[2]]), 0.8)
  }
})

test_that("a dynamic bipartite model recovers planted memberships", {
  skip_on_cran()
  ## Four periods; in the last two, the memberships of senders hardly depend on the predictor
  d <- sim_bipartite(n = c(20, 15), times = 1:4, states = c(1, 1, 2, 2),
                     slopes = list(rbind(c(2, -2), c(0.3, -0.3)), sim_slopes(2, 2)), seed = 1)
  fit <- fit_default(d, c(2, 2), 101, bipartite = TRUE, timeID = "time", n.hmmstates = 2)
  expect_gt(mm_cor(fit$MixedMembership1, d$truth[[1]]), 0.85)
  expect_gt(mm_cor(fit$MixedMembership2, d$truth[[2]]), 0.85)
  expect_true(as.logical(fit$converged))
})
