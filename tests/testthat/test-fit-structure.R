## Elements of a fitted model: names, dimensions, labels and the constraints they satisfy,
## for every kind of model.

## Checks everything that does not depend on the kind of model, given what the kind implies
expect_fit_structure <- function(name){
  fit <- test_fit(name)
  d <- test_data(name)
  bipartite <- startsWith(name, "bi_")
  dynamic <- grepl("dynamic", name)
  undirected <- name == "uni_undirected"
  n_fam <- if(bipartite) 2L else 1L
  rf <- n_fam
  sfx <- if(bipartite) 1:2 else ""
  monad <- if(bipartite) d$monad else list(d$monad)
  n_blocks <- if(bipartite) vapply(d$truth, nrow, 1L) else nrow(d$truth)
  times <- if(dynamic) sort(unique(d$dyad$time)) else 1
  n_states <- if(dynamic) 2L else 1L
  n_dyad <- nrow(d$dyad)
  dyad_time <- if(dynamic) d$dyad$time else rep(1, n_dyad)

  expect_s3_class(fit, "mmsbm")
  expect_identical(fit$bipartite, bipartite)
  per_family <- c("MixedMembership", "CountMatrix", "TotNodes", "MonadCoef", "n_blocks", "vcov_monad")
  shared <- c("SenderPhi", "ReceiverPhi", "BlockModel", "DyadCoef", "TransitionKernel", "Kappa", "n_states",
              "LowerBound", "LowerBound_full", "niter", "converged", "vcov_blockmodel", "vcov_dyad",
              "monadic.data", "dyadic.data", "Y", "NodeIndex", "forms", "seed", "call", "bipartite", "control")
  expected <- c(paste0(rep(per_family, each = n_fam), sfx), shared, if(bipartite && dynamic) "init")
  expect_setequal(names(fit), expected)

  ## Node-level elements, family by family
  node_names <- vector("list", n_fam)
  for(f in seq_len(n_fam)){
    m <- monad[[f]]
    node_names[[f]] <- paste(m$node, if(dynamic) m$time else 1, sep = "@")
    n_node <- nrow(m)
    k <- n_blocks[f]
    mm <- fit[[paste0("MixedMembership", sfx[f])]]
    expect_identical(dim(mm), c(k, n_node))
    expect_identical(colnames(mm), node_names[[f]])
    expect_true(all(mm >= 0 & mm <= 1))
    expect_equal(colSums(mm), rep(1, n_node), tolerance = 1e-8, ignore_attr = TRUE)

    counts <- fit[[paste0("CountMatrix", sfx[f])]]
    tot <- fit[[paste0("TotNodes", sfx[f])]]
    expect_identical(dim(counts), c(n_node, k))
    expect_true(all(counts >= 0))
    ## A node takes part in the dyads it sends and, unless receivers are another family, in those it receives
    roles <- list(paste(d$dyad$sender, dyad_time, sep = "@"), paste(d$dyad$receiver, dyad_time, sep = "@"))
    roles <- roles[c(1L, rf) == f]
    n_dyads_node <- vapply(node_names[[f]], function(id)sum(unlist(roles) == id), 1L)
    expect_equal(c(tot), n_dyads_node, ignore_attr = TRUE)
    expect_equal(rowSums(counts), n_dyads_node, tolerance = 1e-8, ignore_attr = TRUE)

    coefs <- fit[[paste0("MonadCoef", sfx[f])]]
    expect_identical(dim(coefs), c(2L, k, n_states))
    expect_identical(dimnames(coefs)[1:2], list(c("(Intercept)", "x"), paste("Group", seq_len(k))))
    expect_true(all(is.finite(coefs)))
    expect_equal(fit[[paste0("n_blocks", sfx[f])]], k)

    vc <- fit[[paste0("vcov_monad", sfx[f])]]
    vc_names <- paste(rep(paste("State", seq_len(n_states)), each = 2 * k),
                      rep(paste("Group", seq_len(k)), each = 2, times = n_states),
                      rep(c("(Intercept)", "x"), times = k * n_states), sep = ":")
    expect_identical(dimnames(vc), list(vc_names, vc_names))
    expect_equal(vc, t(vc), tolerance = 1e-8)
    expect_true(all(diag(vc) > 0))
  }

  ## Group indicators of the two nodes of every dyad
  expect_identical(dim(fit$SenderPhi), c(n_blocks[1], n_dyad))
  expect_identical(dim(fit$ReceiverPhi), c(n_blocks[rf], n_dyad))
  expect_equal(colSums(fit$SenderPhi), rep(1, n_dyad), tolerance = 1e-8)
  expect_equal(colSums(fit$ReceiverPhi), rep(1, n_dyad), tolerance = 1e-8)
  expect_identical(dim(fit$NodeIndex), c(n_dyad, 2L))
  expect_identical(node_names[[1]][fit$NodeIndex[, 1] + 1], paste(d$dyad$sender, dyad_time, sep = "@"))
  expect_identical(node_names[[rf]][fit$NodeIndex[, 2] + 1], paste(d$dyad$receiver, dyad_time, sep = "@"))

  ## Blockmodel: groups of senders along rows, groups of receivers along columns
  group_names <- lapply(seq_len(n_fam), function(f){
    paste(if(bipartite) paste(f, "Group") else "Group", seq_len(n_blocks[f]))
  })
  expect_identical(dim(fit$BlockModel), c(n_blocks[1], n_blocks[rf]))
  expect_identical(dimnames(fit$BlockModel), group_names[c(1L, rf)])
  expect_true(all(is.finite(fit$BlockModel)))
  block_pairs <- outer(group_names[[1]], group_names[[rf]], paste, sep = ":")
  block_par <- if(undirected) block_pairs[lower.tri(block_pairs, diag = TRUE)] else c(block_pairs)
  expect_identical(dimnames(fit$vcov_blockmodel), list(block_par, block_par))
  expect_true(all(diag(fit$vcov_blockmodel) > 0))
  if(undirected){
    expect_equal(fit$BlockModel, t(fit$BlockModel), tolerance = 1e-10)
  }

  expect_named(fit$DyadCoef, "z")
  expect_identical(dimnames(fit$vcov_dyad), list("z", "z"))
  expect_gt(fit$vcov_dyad[1, 1], 0)

  ## Hidden Markov states
  expect_identical(dim(fit$Kappa), c(n_states, length(times)))
  expect_identical(colnames(fit$Kappa), as.character(times))
  expect_equal(colSums(fit$Kappa), rep(1, length(times)), tolerance = 1e-8, ignore_attr = TRUE)
  expect_true(all(fit$Kappa >= 0))
  expect_equal(fit$n_states, n_states)
  state_names <- paste("State", seq_len(n_states))
  expect_identical(dimnames(fit$TransitionKernel), list(state_names, state_names))
  if(n_states > 1){
    expect_true(all(fit$TransitionKernel >= 0))
    expect_equal(rowSums(fit$TransitionKernel), rep(1, n_states), tolerance = 1e-8, ignore_attr = TRUE)
  }

  ## Convergence and lower bound
  expect_true(as.logical(fit$converged))
  expect_true(is.finite(fit$LowerBound))
  expect_true(all(is.finite(fit$LowerBound_full)))
  expect_identical(fit$LowerBound, fit$LowerBound_full[length(fit$LowerBound_full)])
  expect_equal(fit$niter, length(fit$LowerBound_full) + 2)

  ## Data and arguments kept for the methods
  expect_equal(fit$Y, d$dyad$y, ignore_attr = TRUE)
  expect_identical(nrow(fit$dyadic.data), n_dyad)
  expect_true(all(c("y", "z", "(tid)", "(sid)", "(rid)", if(grepl("binomial", name)) "(trialid)") %in% names(fit$dyadic.data)))
  model_frames <- if(bipartite) fit$monadic.data else list(fit$monadic.data)
  expect_length(model_frames, n_fam)
  for(f in seq_len(n_fam)){
    expect_named(model_frames[[f]], c("x", "(tid)", "(nid)"))
    expect_equal(model_frames[[f]]$x, monad[[f]]$x)
  }
  expect_identical(fit$seed, 123)
  expect_true(is.call(fit$call))
  expect_true(all(c("directed", "senderID", "receiverID", "timeID", "nodeID", "n.blocks", "hessian",
                    "formula.dyad", "formula.monad", "predvars.dyad", "predvars.monad") %in% names(fit$forms)))
  expect_identical(fit$forms$directed, !undirected)
  expect_equal(fit$forms$n.blocks, n_blocks, ignore_attr = TRUE)
  expect_s3_class(fit$forms$formula.dyad, "formula")
  if(bipartite){
    expect_length(fit$forms$formula.monad, 2)
    expect_length(fit$forms$nodeID, 2)
  } else {
    expect_s3_class(fit$forms$formula.monad, "formula")
  }
  expect_identical(fit$forms$trialsID, if(grepl("binomial", name)) "trials")
}

test_that("a static one-mode fit has the documented elements", {
  expect_fit_structure("uni_static")
})

test_that("an undirected one-mode fit has a symmetric blockmodel with one parameter per pair of groups", {
  expect_fit_structure("uni_undirected")
  expect_identical(dim(test_fit("uni_undirected")$vcov_blockmodel), c(3L, 3L))
})

test_that("a dynamic one-mode fit with two hidden Markov states has the documented elements", {
  expect_fit_structure("uni_dynamic")
})

test_that("a static bipartite fit has the documented elements for each family of nodes", {
  expect_fit_structure("bi_static")
  fit <- test_fit("bi_static")
  ## Two groups of senders along rows, three groups of receivers along columns
  expect_identical(dim(fit$BlockModel), c(2L, 3L))
  expect_identical(rownames(fit$BlockModel), c("1 Group 1", "1 Group 2"))
  expect_identical(colnames(fit$BlockModel), c("2 Group 1", "2 Group 2", "2 Group 3"))
})

test_that("a static bipartite fit with binomial edges has the documented elements", {
  expect_fit_structure("bi_binomial")
  fit <- test_fit("bi_binomial")
  expect_identical(fit$dyadic.data[["(trialid)"]], test_data("bi_binomial")$dyad$trials)
  expect_true(any(fit$Y > 1))
})

test_that("a dynamic bipartite fit has the documented elements", {
  expect_fit_structure("bi_dynamic")
  init <- test_fit("bi_dynamic")$init
  expect_s3_class(init, "data.frame")
  expect_named(init, c("period", "seed", "LowerBound", "niter", "converged"))
  expect_identical(init$period, c("1", "2", "3"))
})

test_that("a dynamic bipartite fit with binomial edges has the documented elements", {
  expect_fit_structure("bi_dynamic_binomial")
})

test_that("the blockmodel is oriented as the group indicators: senders along rows", {
  ## In-sample predictions on the link scale combine the memberships of the sender (rows of
  ## the blockmodel) and of the receiver (columns) of every dyad
  for(name in c("uni_static", "bi_static", "bi_dynamic")){
    fit <- test_fit(name)
    send <- if(fit$bipartite) fit$MixedMembership1 else fit$MixedMembership
    rec <- if(fit$bipartite) fit$MixedMembership2 else fit$MixedMembership
    s <- send[, fit$NodeIndex[, 1] + 1, drop = FALSE]
    r <- rec[, fit$NodeIndex[, 2] + 1, drop = FALSE]
    by_hand <- colSums(s * (fit$BlockModel %*% r)) + fit$dyadic.data$z * fit$DyadCoef[["z"]]
    expect_equal(predict(fit, type = "link"), by_hand, tolerance = 1e-8, ignore_attr = TRUE, info = name)
  }
})

test_that("a one-mode blockmodel has the ties sent by a group along its row", {
  ## Planted blockmodel that is not symmetric: the first group sends ties to the second far more
  ## often than the second to the first. The tie rates between the groups that the senders and
  ## the receivers of the dyads instantiate are computed from the group indicators alone.
  d <- sim_onemode(n = 24, block = rbind(c(2.5, 0), c(-3, 0.5)), seed = 21)
  fit <- mmsbm(y ~ 1, ~ x, senderID = "sender", receiverID = "receiver", nodeID = "node",
               data.dyad = d$dyad, data.monad = d$monad, n.blocks = 2,
               mmsbm.control = list(seed = 123, svi = FALSE, hessian = FALSE))
  rate <- matrix(NA, 2, 2)
  for(g in 1:2){
    for(h in 1:2){
      w <- fit$SenderPhi[g, ] * fit$ReceiverPhi[h, ]
      rate[g, h] <- sum(w * fit$Y) / sum(w)
    }
  }
  ## The two groups are told apart, and the two directions between them differ
  expect_gt(mm_cor(fit$MixedMembership, d$truth), 0.8)
  expect_gt(abs(rate[1, 2] - rate[2, 1]), 0.2)
  expect_lt(max(abs(plogis(fit$BlockModel) - rate)), 0.1)
  expect_gt(max(abs(plogis(t(fit$BlockModel)) - rate)), 0.2)
})

test_that("fits with the same seed are identical, and the seed is returned", {
  args <- test_call("uni_static", list(hessian = FALSE))
  fit1 <- do.call(mmsbm, args)
  fit2 <- do.call(mmsbm, args)
  expect_identical(fit1$MixedMembership, fit2$MixedMembership)
  expect_identical(fit1$LowerBound, fit2$LowerBound)
  expect_identical(fit1$seed, 123)
  ## Without standard errors, no covariance matrix is returned
  expect_null(fit1$vcov_blockmodel)
  expect_null(vcov(fit1, "MonadCoef"))
  expect_false(fit1$forms$hessian)

  args <- test_call("bi_dynamic", list(hessian = FALSE))
  fit1 <- do.call(mmsbm, args)
  fit2 <- do.call(mmsbm, args)
  expect_identical(fit1$MixedMembership1, fit2$MixedMembership1)
  expect_identical(fit1$init, fit2$init)
})

test_that("stochastic variational inference returns the same structure", {
  ## One-mode models use it by default; bipartite ones when asked
  fit <- suppressWarnings(do.call(mmsbm, test_call("uni_dynamic", list(svi = NULL, batch_size = 0.3, vi_iter = 30, hessian = FALSE))))
  expect_s3_class(fit, "mmsbm")
  expect_identical(dim(fit$MixedMembership), c(2L, 60L))
  expect_equal(colSums(fit$MixedMembership), rep(1, 60), tolerance = 1e-8, ignore_attr = TRUE)
  expect_equal(colSums(fit$Kappa), rep(1, 4), tolerance = 1e-8, ignore_attr = TRUE)
  expect_true(is.finite(fit$LowerBound))

  fit <- suppressWarnings(do.call(mmsbm, test_call("bi_static", list(svi = TRUE, batch_size = 0.5, vi_iter = 30, hessian = FALSE))))
  expect_identical(dim(fit$MixedMembership2), c(3L, 10L))
  expect_equal(colSums(fit$MixedMembership1), rep(1, 14), tolerance = 1e-8, ignore_attr = TRUE)
  expect_true(is.finite(fit$LowerBound))
})

test_that("a fit that stops at the iteration limit warns and is flagged as not converged", {
  args <- test_call("uni_static", list(vi_iter = 3, hessian = FALSE))
  expect_warning(fit <- do.call(mmsbm, args), "did not converge after 3 iterations")
  expect_false(as.logical(fit$converged))
  expect_equal(fit$niter, 4)
  ## When standard errors are computed, the same warning says that they should not be used:
  ## one warning about convergence, not two
  about_convergence <- function(control){
    warned <- character()
    withCallingHandlers(do.call(mmsbm, test_call("uni_static", control)), warning = function(w){
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    grep("converge", warned, value = TRUE)
  }
  expect_identical(about_convergence(list(vi_iter = 3, hessian = FALSE)), "Model did not converge after 3 iterations.\n")
  expect_identical(about_convergence(list(vi_iter = 3)),
                   "Model did not converge after 3 iterations. Standard errors of a fit that did not converge should not be used.\n")
})

test_that("a model with a single latent group puts every node in it", {
  args <- test_call("uni_static", list(hessian = FALSE))
  args$n.blocks <- 1
  fit <- do.call(mmsbm, args)
  expect_identical(dim(fit$MixedMembership), c(1L, 20L))
  expect_equal(c(fit$MixedMembership), rep(1, 20))
  expect_identical(dim(fit$BlockModel), c(1L, 1L))

  args <- test_call("bi_static", list(hessian = FALSE))
  args$n.blocks <- c(1, 2)
  fit <- do.call(mmsbm, args)
  expect_equal(c(fit$MixedMembership1), rep(1, 14))
  expect_identical(dim(fit$BlockModel), c(1L, 2L))
})

test_that("models need no monadic or dyadic predictors", {
  d <- test_data("uni_static")
  fit <- mmsbm(y ~ 1, senderID = "sender", receiverID = "receiver", data.dyad = d$dyad, n.blocks = 2,
               mmsbm.control = list(seed = 1, svi = FALSE, hessian = FALSE))
  expect_length(fit$DyadCoef, 0)
  expect_identical(dimnames(fit$MonadCoef)[[1]], "(Intercept)")
  expect_identical(dim(fit$MixedMembership), c(2L, 20L))
  expect_setequal(colnames(fit$MixedMembership), paste0(d$monad$node, "@1"))

  b <- test_data("bi_static")
  fit <- mmsbm(y ~ 1, senderID = "sender", receiverID = "receiver", data.dyad = b$dyad, n.blocks = c(2, 3),
               bipartite = TRUE, mmsbm.control = list(seed = 1, hessian = FALSE))
  expect_identical(dim(fit$MixedMembership1), c(2L, 14L))
  expect_identical(dim(fit$MixedMembership2), c(3L, 10L))
  expect_identical(dim(fit$MonadCoef2), c(1L, 3L, 1L))
})

test_that("a bipartite fit accepts one formula and one node identifier for both families", {
  args <- test_call("bi_static", list(hessian = FALSE))
  fit_one <- do.call(mmsbm, args)
  args$formula.monad <- list(~ x, ~ x)
  args$nodeID <- list("node", "node")
  fit_two <- do.call(mmsbm, args)
  expect_identical(fit_one$MixedMembership1, fit_two$MixedMembership1)
  expect_identical(fit_one$MonadCoef2, fit_two$MonadCoef2)
})
