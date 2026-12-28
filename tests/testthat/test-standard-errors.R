## Covariance matrices of the coefficients

test_that("covariance matrices are symmetric and positive definite", {
  for(name in all_fits){
    fit <- test_fit(name)
    for(vc in vcov(fit)){
      expect_equal(vc, t(vc), tolerance = 1e-8, info = name)
      expect_true(all(eigen(vc, symmetric = TRUE, only.values = TRUE)$values > 0), info = name)
    }
  }
})

test_that("standard errors follow the units of the predictors", {
  ## The same data with the monadic predictor in units a hundred times larger and the
  ## dyadic predictor in units ten times smaller: the same model, with slopes and their
  ## standard errors rescaled accordingly
  args <- test_call("uni_static")
  fit <- without_repair_warning(do.call(mmsbm, args))
  args$data.monad$x <- args$data.monad$x / 100
  args$data.dyad$z <- args$data.dyad$z * 10
  rescaled <- without_repair_warning(do.call(mmsbm, args))

  expect_equal(rescaled$MonadCoef["x", , 1], 100 * fit$MonadCoef["x", , 1], tolerance = 1e-5)
  expect_equal(rescaled$MonadCoef["(Intercept)", , 1], fit$MonadCoef["(Intercept)", , 1], tolerance = 1e-5)
  se <- sqrt(diag(fit$vcov_monad))
  se_rescaled <- sqrt(diag(rescaled$vcov_monad))
  slope <- grepl(":x$", names(se))
  expect_equal(se_rescaled[slope], 100 * se[slope], tolerance = 1e-5)
  expect_equal(se_rescaled[!slope], se[!slope], tolerance = 1e-5)

  expect_equal(rescaled$DyadCoef, fit$DyadCoef / 10, tolerance = 1e-5)
  expect_equal(sqrt(rescaled$vcov_dyad), sqrt(fit$vcov_dyad) / 10, tolerance = 1e-5)
  expect_equal(rescaled$vcov_blockmodel, fit$vcov_blockmodel, tolerance = 1e-5)
})

test_that("the covariance of the blockmodel is the inverse of information plus prior precision", {
  ## Undirected network of 24 nodes, each in one of four groups with certainty, and no
  ## dyadic predictors: given the groups, the blockmodel is a logistic regression on the
  ## indicators of the ten pairs of groups, and with all dyads in use its covariance is
  ## diagonal: 1 / (dyads of the pair * p * (1 - p) + 1 / prior variance)
  n_blocks <- 4
  set.seed(2)
  group <- sample(rep(seq_len(n_blocks), 6))
  pairs <- t(utils::combn(24, 2))
  n_dyad <- nrow(pairs)
  send_phi <- rec_phi <- matrix(0, n_blocks, n_dyad)
  send_phi[cbind(group[pairs[, 1]], seq_len(n_dyad))] <- 1
  rec_phi[cbind(group[pairs[, 2]], seq_len(n_dyad))] <- 1
  group_names <- paste("Group", seq_len(n_blocks))
  block <- matrix(-1, n_blocks, n_blocks, dimnames = list(group_names, group_names))
  diag(block) <- c(1, 0.5, 0, -0.5)
  block[2, 1] <- block[1, 2] <- -2
  block[4, 1] <- block[1, 4] <- 0.3
  block[3, 2] <- block[2, 3] <- -0.7
  res <- NetMix:::.vcovTheta(send_phi, rec_phi, block, numeric(0), matrix(0, n_dyad, 1), rep(1, n_dyad),
                             matrix(5, n_blocks, n_blocks), numeric(0), directed = FALSE,
                             n.sim = 2, min_samp = n_dyad, z_mean = numeric(0), z_sd = numeric(0))
  expect_null(res$dyad)
  par_names <- outer(group_names, group_names, paste, sep = ":")
  par_names <- par_names[lower.tri(par_names, diag = TRUE)]
  expect_identical(rownames(res$blockmodel), par_names)
  ## A dyad counts for the pair of groups of its two nodes, whichever is listed first
  larger <- pmax(group[pairs[, 1]], group[pairs[, 2]])
  smaller <- pmin(group[pairs[, 1]], group[pairs[, 2]])
  n_pair <- table(factor(paste0("Group ", larger, ":Group ", smaller), levels = par_names))
  p <- plogis(block[lower.tri(block, diag = TRUE)])
  expected <- 1 / (c(n_pair) * p * (1 - p) + 1 / 5)
  expect_equal(diag(res$blockmodel), expected, tolerance = 1e-8, ignore_attr = TRUE)
  expect_equal(res$blockmodel[upper.tri(res$blockmodel)], rep(0, 45), tolerance = 1e-10)
})

test_that("a covariance matrix that had to be made positive definite is reported", {
  ## The inverse of this Hessian has a negative eigenvalue
  hess <- matrix(c(2, 3, 3, 2), 2, 2)
  fixed <- NetMix:::.pdInverse(hess)
  expect_true(fixed$repaired)
  expect_true(all(eigen(as.matrix(fixed$vc), symmetric = TRUE, only.values = TRUE)$values > 0))
  proper <- NetMix:::.pdInverse(matrix(c(2, 1, 1, 2), 2, 2))
  expect_false(proper$repaired)
  expect_equal(as.matrix(proper$vc), solve(matrix(c(2, 1, 1, 2), 2, 2)), tolerance = 1e-10, ignore_attr = TRUE)

  expect_warning(NetMix:::.warnRepaired(list(fixed, proper, fixed), "the monadic coefficients"),
                 "The inverse Hessian of the monadic coefficients was not positive definite in 2 of the 3 draws")
  expect_warning(NetMix:::.warnRepaired(list(proper, proper), "the monadic coefficients"), NA)
})

test_that("the number of draws behind the covariance matrices is a control", {
  fit <- without_repair_warning(do.call(mmsbm, test_call("bi_static", list(se_sim = 2))))
  expect_identical(dim(fit$vcov_monad1), c(4L, 4L))
  expect_identical(dim(fit$vcov_monad2), c(6L, 6L))
  expect_identical(dim(fit$vcov_blockmodel), c(6L, 6L))
  ## Estimates do not depend on it
  expect_identical(fit$MonadCoef1, test_fit("bi_static")$MonadCoef1)
})
