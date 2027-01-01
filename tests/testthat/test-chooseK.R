## chooseK(): number of latent groups by out-of-sample predictive performance

## Area under the ROC curve: share of pairs of a tie and a non-tie in which the tie has the
## larger prediction, counting equal predictions as one half
auc_by_hand <- function(pred, y){
  diffs <- outer(pred[y == 1], pred[y == 0], "-")
  mean((diffs > 0) + 0.5 * (diffs == 0))
}

test_that("chooseK() fits one model per number of groups and scores it on held-out dyads", {
  d <- test_data("uni_static")
  set.seed(7)
  test <- sample(nrow(d$dyad), 76)
  res <- chooseK(y ~ z, ~ x, k1 = 1:3, senderID = "sender", receiverID = "receiver", nodeID = "node",
                 train.data.dyad = d$dyad[-test, ], test.data.dyad = d$dyad[test, ], train.data.monad = d$monad,
                 mmsbm.control = list(seed = 1, svi = FALSE, hessian = FALSE))
  expect_named(res, c("bestk", "k", "train_models", "pred_response", "model_auc"))
  expect_identical(res$k, data.frame(k1 = 1:3))
  expect_length(res$train_models, 3)
  for(i in 1:3){
    expect_s3_class(res$train_models[[i]], "mmsbm")
    expect_identical(nrow(res$train_models[[i]]$MixedMembership), i)
    expect_identical(nrow(res$train_models[[i]]$dyadic.data), nrow(d$dyad) - 76L)
    expect_length(res$pred_response[[i]], 76)
    ## Predictions and scores are those of the model on the test dyads
    expect_equal(res$pred_response[[i]],
                 predict(res$train_models[[i]], new.data.dyad = d$dyad[test, ], type = "response"))
    expect_equal(res$model_auc[i], auc_by_hand(res$pred_response[[i]], d$dyad$y[test]))
  }
  expect_identical(res$bestk$k1, res$k$k1[which.max(res$model_auc)])
  ## The data have two groups: a single group predicts worse
  expect_gt(res$model_auc[2], res$model_auc[1] + 0.1)
  ## Monadic data for the test dyads: memberships then come from the predictors alone
  with_monad <- chooseK(y ~ z, ~ x, k1 = 2, senderID = "sender", receiverID = "receiver", nodeID = "node",
                        train.data.dyad = d$dyad[-test, ], test.data.dyad = d$dyad[test, ],
                        train.data.monad = d$monad, test.data.monad = d$monad,
                        mmsbm.control = list(seed = 1, svi = FALSE, hessian = FALSE))
  expect_identical(with_monad$train_models[[1]]$MixedMembership, res$train_models[[2]]$MixedMembership)
  expect_equal(with_monad$pred_response[[1]],
               predict(res$train_models[[2]], new.data.dyad = d$dyad[test, ], new.data.monad = d$monad, type = "response"))
  expect_gt(max(abs(with_monad$pred_response[[1]] - res$pred_response[[2]])), 0.01)
})

test_that("chooseK() searches both families of a bipartite network", {
  b <- test_data("bi_binomial")
  set.seed(7)
  test <- sample(nrow(b$dyad), 35)
  ## (one of the four models can stop at vi_iter under other initial labellings)
  res <- without_convergence_warning(
    chooseK(y ~ z, ~ x, bipartite = TRUE, k1 = 1:2, k2 = c(1, 3),
            senderID = "sender", receiverID = "receiver", nodeID = "node", trialsID = "trials",
            train.data.dyad = b$dyad[-test, ], test.data.dyad = b$dyad[test, ], train.data.monad = b$monad,
            mmsbm.control = list(seed = 1, hessian = FALSE)))
  expect_identical(nrow(res$k), 4L)
  expect_named(res$k, c("k1", "k2"))
  expect_length(res$model_auc, 4)
  expect_true(all(res$model_auc >= 0 & res$model_auc <= 1))
  expect_identical(nrow(res$bestk), 1L)
  for(i in 1:4){
    expect_identical(nrow(res$train_models[[i]]$MixedMembership1), res$k$k1[i])
    expect_identical(nrow(res$train_models[[i]]$MixedMembership2), as.integer(res$k$k2[i]))
  }
  ## With binomial edges, successes and failures of the test dyads are compared
  y <- b$dyad$y[test]
  n <- b$dyad$trials[test]
  expanded_pred <- rep(res$pred_response[[4]], times = n)
  expanded_y <- unlist(Map(function(s, m)rep(c(1, 0), c(s, m - s)), y, n))
  expect_equal(res$model_auc[4], auc_by_hand(expanded_pred, expanded_y))
})

test_that("chooseK() refuses numbers of groups that are not positive integers", {
  d <- test_data("uni_static")
  call_with <- function(...){
    chooseK(y ~ z, ~ x, senderID = "sender", receiverID = "receiver", nodeID = "node",
            train.data.dyad = d$dyad, test.data.dyad = d$dyad, train.data.monad = d$monad,
            mmsbm.control = list(seed = 1, svi = FALSE, hessian = FALSE), ...)
  }
  expect_error(call_with(k1 = c(0, 2)), "All values in k1 must be positive integers")
  expect_error(call_with(k1 = 2.5), "All values in k1 must be positive integers")
  expect_error(call_with(k1 = c(2, NA)), "All values in k1 must be positive integers")
  expect_error(call_with(k1 = 2, bipartite = TRUE), "Bipartite networks need both k1 and k2")
})
