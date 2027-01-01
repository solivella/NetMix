## mmsbm_fit(), the interface to the estimation routine, called directly on a small
## one-mode model of two periods without predictors

## Arguments of mmsbm_fit() for eight nodes in two groups observed in two periods (or in one)
fitter_args <- function(svi = TRUE, n_periods = 2){
  n <- 8
  k <- 2
  pairs <- expand.grid(s = seq_len(n), r = seq_len(n))
  pairs <- pairs[pairs$s != pairs$r, ]
  dyad <- do.call(rbind, lapply(seq_len(n_periods) - 1, function(t)cbind(pairs, t = t)))
  n_dyad <- nrow(dyad)
  set.seed(1)
  group <- rep(1:2, length.out = n)
  y <- rbinom(n_dyad, 1, ifelse(group[dyad$s] == group[dyad$r], 0.8, 0.1))
  mm <- matrix(0.2, k, n * n_periods)
  mm[cbind(rep(group, n_periods), seq_len(n * n_periods))] <- 0.8
  list(z_t = matrix(0, 1, n_dyad),
       x_t = list(matrix(1, 1, n * n_periods)),
       y = as.numeric(y),
       trials = rep(1, n_dyad),
       time_id_dyad = dyad$t,
       time_id_node = list(rep(seq_len(n_periods) - 1, each = n)),
       nodes_per_period = list(rep(n, n_periods)),
       node_id_dyad = cbind(dyad$s - 1 + n * dyad$t, dyad$r - 1 + n * dyad$t),
       node_id_period = list(lapply(seq_len(n_periods) - 1L, function(t)t * n + seq_len(n) - 1L)),
       mu_b = matrix(c(5, -5, -5, 5), k, k),
       var_b = matrix(5, k, k),
       mu_beta = list(array(0, c(1, k, 1))),
       var_beta = list(array(5, c(1, k, 1))),
       mu_gamma = numeric(0),
       var_gamma = numeric(0),
       pi_init = list(mm),
       kappa_init_t = matrix(1, 1, n_periods),
       b_init_t = matrix(c(1, -1, -1, 1), k, k),
       beta_init = list(array(0, c(1, k, 1))),
       gamma_init = 0,
       control = list(blocks = k, states = 1, times = n_periods, directed = TRUE, opt_iter = 1e4,
                      threads = 1, eta = 1, forget_rate = if(svi) 0.75 else 0, delay = 1,
                      verbose = FALSE, vi_iter = 50, svi = svi, conv_tol = 1e-3,
                      opt_restart = FALSE, phi_shuffle = FALSE,
                      batch_size = list(rep(if(svi) 4 else n, n_periods)),
                      node_est = list(rep(1, n * n_periods))))
}

test_that("mmsbm_fit() returns node-level results as lists with one element per family", {
  set.seed(1)
  res <- do.call(mmsbm_fit, fitter_args(svi = FALSE))
  expect_named(res, c("MixedMembership", "CountMatrix", "SenderPhi", "ReceiverPhi", "TotNodes", "BlockModel",
                      "DyadCoef", "TransitionKernel", "MonadCoef", "Kappa", "n_states", "n_blocks",
                      "LowerBound", "niter", "converged", "LowerBound_full"))
  for(el in c("MixedMembership", "CountMatrix", "TotNodes", "MonadCoef")){
    expect_type(res[[el]], "list")
    expect_length(res[[el]], 1)
  }
  expect_identical(dim(res$MixedMembership[[1]]), c(2L, 16L))
  expect_equal(colSums(res$MixedMembership[[1]]), rep(1, 16), tolerance = 1e-8)
  expect_identical(dim(res$CountMatrix[[1]]), c(16L, 2L))
  expect_equal(c(res$TotNodes[[1]]), rep(14, 16))
  expect_identical(dim(res$SenderPhi), c(2L, 112L))
  expect_identical(dim(res$MonadCoef[[1]]), c(1L, 2L, 1L))
  expect_true(as.logical(res$converged))
  ## The planted groups (odd and even nodes) are found
  odd <- rep(c(TRUE, FALSE), 8)
  expect_gt(abs(mean(res$MixedMembership[[1]][1, odd]) - mean(res$MixedMembership[[1]][1, !odd])), 0.8)
})

test_that("mmsbm_fit() runs stochastic inference on batches of the nodes of each period", {
  set.seed(1)
  res <- do.call(mmsbm_fit, fitter_args(svi = TRUE))
  expect_equal(colSums(res$MixedMembership[[1]]), rep(1, 16), tolerance = 1e-8)
  expect_true(is.finite(res$LowerBound))
})

test_that("mmsbm_fit() checks the lists of nodes of each period", {
  ## Positions are zero-based: lists numbered from one are refused, also in full batch
  for(svi in c(TRUE, FALSE)){
    args <- fitter_args(svi)
    args$node_id_period <- list(lapply(args$node_id_period[[1]], function(x)x + 1L))
    expect_error(do.call(mmsbm_fit, args), "must hold, for every time period, the zero-based positions of the nodes")
  }
  args <- fitter_args()
  args$node_id_period[[1]][[1]][1] <- 9L
  expect_error(do.call(mmsbm_fit, args), "element 1 of time period 1 of node family 1 \\(9\\) is out of range, of another period, or repeated")
  args <- fitter_args()
  args$node_id_period[[1]][[1]][2] <- 0L
  expect_error(do.call(mmsbm_fit, args), "out of range, of another period, or repeated")
  args <- fitter_args()
  args$time_id_dyad[1] <- 5
  expect_error(do.call(mmsbm_fit, args), "A dyad refers to a time period that is not in the model")
})

test_that("mmsbm_fit() draws batches and checks its node lists in the same way for a single period", {
  for(svi in c(TRUE, FALSE)){
    set.seed(1)
    res <- do.call(mmsbm_fit, fitter_args(svi, n_periods = 1))
    expect_equal(colSums(res$MixedMembership[[1]]), rep(1, 8), tolerance = 1e-8, info = paste("svi:", svi))
    args <- fitter_args(svi, n_periods = 1)
    args$node_id_period <- list(list(integer(0)))
    expect_error(do.call(mmsbm_fit, args), "lists 0 nodes for time period 1 of node family 1, which has 8")
  }
  args <- fitter_args(n_periods = 1)
  args$control$batch_size <- list(9)
  expect_error(do.call(mmsbm_fit, args), "The batch of time period 1 of node family 1 is empty or larger than its number of nodes")
  ## Batches are drawn from the node list, as for several periods: the same random numbers
  ## pick other nodes from the list in another order
  args <- fitter_args(n_periods = 1)
  set.seed(1)
  ordered <- do.call(mmsbm_fit, args)
  args$node_id_period <- list(list(rev(args$node_id_period[[1]][[1]])))
  set.seed(1)
  reversed <- do.call(mmsbm_fit, args)
  expect_false(identical(reversed$MixedMembership, ordered$MixedMembership))
})

test_that("mmsbm_fit() needs one batch per period, neither empty nor larger than the period", {
  args <- fitter_args()
  args$control$batch_size <- list(c(4, 0))
  expect_error(do.call(mmsbm_fit, args), "The batch of time period 2 of node family 1 is empty or larger than its number of nodes")
  args$control$batch_size <- list(c(4, 20))
  expect_error(do.call(mmsbm_fit, args), "The batch of time period 2 of node family 1 is empty or larger than its number of nodes")
  args$control$batch_size <- list(c(4, 4, 4))
  expect_error(do.call(mmsbm_fit, args), "Node family 1 needs one batch size per time period")
})

test_that("mmsbm_fit() returns the posterior mode of the blockmodel when the groups are known", {
  ## 24 nodes held in one of three groups with (practical) certainty and no predictors: given
  ## the groups, every entry of the blockmodel is the intercept of a logistic regression on the
  ## dyads of its pair of groups, with a normal prior (mean 5 on the diagonal and -5 off it,
  ## variance 5). In an undirected network a dyad counts for its pair of groups whichever of
  ## its two nodes is listed first.
  n <- 24
  k <- 3
  set.seed(3)
  group <- sample(rep(seq_len(k), each = n / k))
  prob <- matrix(c(0.7, 0.3, 0.15, 0.3, 0.6, 0.4, 0.15, 0.4, 0.8), k, k)
  mm <- matrix(1e-6, k, n)
  mm[cbind(group, seq_len(n))] <- 1 - (k - 1) * 1e-6
  prior_mean <- matrix(-5, k, k)
  diag(prior_mean) <- 5
  mode_of <- function(successes, dyads, mean){
    stats::uniroot(function(b)successes - dyads * plogis(b) - (b - mean) / 5, c(-20, 20), tol = 1e-10)$root
  }
  for(directed in c(FALSE, TRUE)){
    pairs <- if(directed) as.matrix(expand.grid(seq_len(n), seq_len(n))) else t(utils::combn(n, 2))
    pairs <- pairs[pairs[, 1] != pairs[, 2], ]
    n_dyad <- nrow(pairs)
    y <- rbinom(n_dyad, 1, prob[cbind(group[pairs[, 1]], group[pairs[, 2]])])
    res <- mmsbm_fit(z_t = matrix(0, 1, n_dyad), x_t = list(matrix(1, 1, n)), y = as.numeric(y),
                     trials = rep(1, n_dyad), time_id_dyad = rep(0, n_dyad), time_id_node = list(rep(0, n)),
                     nodes_per_period = list(n), node_id_dyad = pairs - 1,
                     node_id_period = list(list(seq_len(n) - 1L)),
                     mu_b = prior_mean, var_b = matrix(5, k, k),
                     mu_beta = list(array(0, c(1, k, 1))), var_beta = list(array(5, c(1, k, 1))),
                     mu_gamma = numeric(0), var_gamma = numeric(0), pi_init = list(mm),
                     kappa_init_t = matrix(1, 1, 1), b_init_t = matrix(0, k, k),
                     beta_init = list(array(0, c(1, k, 1))), gamma_init = 0,
                     control = list(blocks = k, states = 1, times = 1, directed = directed, opt_iter = 1e4,
                                    threads = 1, eta = 1, forget_rate = 0, delay = 1, verbose = FALSE,
                                    vi_iter = 300, svi = FALSE, conv_tol = 1e-5, opt_restart = FALSE,
                                    phi_shuffle = FALSE, batch_size = list(n), node_est = list(rep(0, n))))
    ## Groups of the sender and of the receiver of every dyad (of its two nodes, in increasing
    ## order, when the network is undirected)
    g_send <- group[pairs[, 1]]
    g_rec <- group[pairs[, 2]]
    if(!directed){
      first <- pmin(g_send, g_rec)
      g_rec <- pmax(g_send, g_rec)
      g_send <- first
    }
    expected <- matrix(NA, k, k)
    for(g in seq_len(k)){
      for(h in seq_len(k)){
        in_pair <- (g_send == g) & (g_rec == h)
        if(directed || (g <= h)){
          ## Receiver groups along rows, as mmsbm_fit() returns the blockmodel
          expected[h, g] <- mode_of(sum(y[in_pair]), sum(in_pair), prior_mean[h, g])
          if(!directed){
            expected[g, h] <- expected[h, g]
          }
        }
      }
    }
    expect_true(as.logical(res$converged), info = paste("directed:", directed))
    expect_lt(max(abs(res$BlockModel - expected)), 0.01, label = paste("distance to the posterior mode, directed:", directed))
  }
})
