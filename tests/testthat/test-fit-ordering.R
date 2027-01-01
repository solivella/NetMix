## Time periods and the order of the rows of the data: periods are taken in order of time,
## and nodes are matched by name, so that neither the order in which periods are listed nor
## the order of the rows of the monadic data changes a model estimated in full batch

## Largest absolute difference between two fits in memberships (matched by node), state
## probabilities, blockmodel, coefficients and lower bound
fit_distance <- function(a, b){
  mm <- grep("^MixedMembership", names(a), value = TRUE)
  coefs <- grep("^MonadCoef", names(a), value = TRUE)
  max(vapply(mm, function(el)max(abs(a[[el]] - b[[el]][, colnames(a[[el]])])), 0),
      vapply(coefs, function(el)max(abs(a[[el]] - b[[el]])), 0),
      abs(a$Kappa - b$Kappa), abs(a$TransitionKernel - b$TransitionKernel),
      abs(a$BlockModel - b$BlockModel), abs(a$DyadCoef - b$DyadCoef),
      abs(a$LowerBound - b$LowerBound))
}

test_that("the order of the rows of the monadic data does not change a static fit", {
  args <- test_call("uni_static", list(hessian = FALSE))
  fit <- do.call(mmsbm, args)
  args$data.monad <- args$data.monad[c(11:20, 5:1, 6:10), ]
  shuffled <- do.call(mmsbm, args)
  expect_identical(colnames(shuffled$MixedMembership), paste0(args$data.monad$node, "@1"))
  expect_lt(fit_distance(fit, shuffled), 1e-6)

  args <- test_call("bi_static", list(hessian = FALSE))
  fit <- do.call(mmsbm, args)
  args$data.monad <- list(args$data.monad[[1]][14:1, ], args$data.monad[[2]][c(6:10, 1:5), ])
  shuffled <- do.call(mmsbm, args)
  expect_lt(fit_distance(fit, shuffled), 1e-6)
})

test_that("periods are taken in order of time, however the data list them", {
  args <- test_call("uni_dynamic", list(hessian = FALSE))
  fit <- do.call(mmsbm, args)
  ## Latest period first in the dyadic data; monadic data listed node by node
  args$data.dyad <- args$data.dyad[order(-args$data.dyad$time), ]
  args$data.monad <- args$data.monad[order(args$data.monad$node, -args$data.monad$time), ]
  reordered <- do.call(mmsbm, args)
  expect_identical(colnames(reordered$Kappa), c("2001", "2002", "2003", "2004"))
  expect_identical(colnames(reordered$MixedMembership), paste(args$data.monad$node, args$data.monad$time, sep = "@"))
  expect_lt(fit_distance(fit, reordered), 1e-6)
  ## The two fits tell the same periods apart
  expect_identical(apply(reordered$Kappa, 2, which.max), apply(fit$Kappa, 2, which.max))
  ## State probabilities are looked up by period: in-sample predictions are the fitted memberships
  expect_equal(predict(reordered, type = "mm"), reordered$MixedMembership, tolerance = 1e-8, ignore_attr = TRUE)
})

test_that("a dynamic bipartite fit does not depend on the order in which periods and nodes are listed", {
  args <- test_call("bi_dynamic", list(hessian = FALSE))
  fit <- do.call(mmsbm, args)
  args$data.dyad <- args$data.dyad[order(-args$data.dyad$time), ]
  args$data.monad <- lapply(args$data.monad, function(m)m[order(m$node), ])
  reordered <- do.call(mmsbm, args)
  expect_identical(colnames(reordered$Kappa), c("1", "2", "3"))
  expect_lt(fit_distance(fit, reordered), 1e-6)
  expect_identical(reordered$init$period, c("1", "2", "3"))
})

test_that("periods that are dates are named as dates", {
  args <- test_call("uni_dynamic", list(hessian = FALSE))
  dates <- as.Date(c("2001-01-01", "2002-01-01", "2003-01-01", "2004-01-01"))
  args$data.dyad$time <- dates[args$data.dyad$time - 2000]
  args$data.monad$time <- dates[args$data.monad$time - 2000]
  fit <- do.call(mmsbm, args)
  expect_identical(colnames(fit$Kappa), as.character(dates))
  expect_identical(colnames(fit$MixedMembership)[1], "n01@2001-01-01")
  ## Methods look periods up by these names
  expect_equal(predict(fit, type = "mm"), fit$MixedMembership, tolerance = 1e-8, ignore_attr = TRUE)
  expect_length(head(fit, n = 3, t = dates[2])[[1]], 3)
  expect_length(simulate(fit, seed = 1)[[1]], nrow(args$data.dyad))
  ## The estimates are those of the same data with years as periods
  years <- test_fit("uni_dynamic")
  expect_equal(fit$Kappa, years$Kappa, tolerance = 1e-8, ignore_attr = TRUE)
  expect_equal(fit$MixedMembership, years$MixedMembership, tolerance = 1e-8, ignore_attr = TRUE)
  expect_equal(fit$LowerBound, years$LowerBound, tolerance = 1e-8)
})

test_that("stochastic inference runs on panels whose periods differ in size and are not listed in order", {
  args <- test_call("uni_dynamic", list(hessian = FALSE, svi = TRUE, batch_size = 0.2, vi_iter = 20))
  ## Six nodes are not observed in 2003
  absent <- sprintf("n%02d", 1:6)
  args$data.monad <- subset(args$data.monad, !(time == 2003 & node %in% absent))
  args$data.dyad <- subset(args$data.dyad, !(time == 2003 & (sender %in% absent | receiver %in% absent)))
  args$data.dyad <- args$data.dyad[order(-args$data.dyad$time), ]
  fit <- suppressWarnings(do.call(mmsbm, args))
  expect_identical(colnames(fit$Kappa), c("2001", "2002", "2003", "2004"))
  expect_identical(ncol(fit$MixedMembership), 54L)
  expect_true(all(is.finite(fit$MixedMembership)))
  expect_true(is.finite(fit$LowerBound))
})

test_that("a model can have as many hidden Markov states as periods", {
  args <- test_call("uni_dynamic", list(hessian = FALSE))
  args$data.dyad <- subset(args$data.dyad, time <= 2002)
  args$data.monad <- subset(args$data.monad, time <= 2002)
  fit <- do.call(mmsbm, args)
  expect_identical(dim(fit$Kappa), c(2L, 2L))
  expect_equal(colSums(fit$Kappa), c(1, 1), ignore_attr = TRUE)
  expect_true(all(is.finite(fit$MonadCoef)))
})

test_that("a period can have no more nodes than there are groups", {
  args <- test_call("uni_dynamic", list(hessian = FALSE))
  args$n.hmmstates <- 1
  kept <- c("n01", "n02")
  args$data.dyad <- subset(args$data.dyad, time == 2001 | (time == 2002 & sender %in% kept & receiver %in% kept))
  args$data.monad <- subset(args$data.monad, time == 2001 | (time == 2002 & node %in% kept))
  fit <- do.call(mmsbm, args)
  expect_identical(colnames(fit$MixedMembership)[16:17], c("n01@2002", "n02@2002"))
  expect_equal(colSums(fit$MixedMembership), rep(1, 17), ignore_attr = TRUE)
  expect_true(all(is.finite(fit$BlockModel)))
})
