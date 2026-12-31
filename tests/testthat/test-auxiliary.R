## The exported low-level routines (approxB, getZ, alphaLBound, alphaGrad) and the internal
## helpers that set initial values, priors and the order of periods

## Soft memberships of `n` nodes in `k` groups (groups along rows) and edge values for all pairs
soft_network <- function(n = 30, k = 3){
  set.seed(4)
  pi_mat <- apply(matrix(rgamma(n * k, 0.3), k, n), 2, function(x)x / sum(x))
  pairs <- t(utils::combn(n, 2))
  list(pi_mat = pi_mat, pairs = pairs, y = rbinom(nrow(pairs), 1, 0.3))
}

test_that("approxB() averages edge values by the groups of sender and receiver", {
  net <- soft_network()
  approx <- approxB(net$y, net$pairs - 1L, net$pi_mat)
  expected <- matrix(NA, 3, 3)
  for(g in 1:3){
    for(h in 1:3){
      w <- net$pi_mat[g, net$pairs[, 1]] * net$pi_mat[h, net$pairs[, 2]]
      ## Groups of receivers along rows
      expected[h, g] <- sum(net$y * w) / sum(w)
    }
  }
  expect_equal(approx, expected, tolerance = 1e-12, ignore_attr = TRUE)
  expect_identical(approxB(net$y, net$pairs - 1L, net$pi_mat, TRUE), approx)
})

test_that("approxB() of an undirected network uses every dyad between two groups", {
  ## Four nodes in groups 1, 2, 2, 1. The four dyads between the groups have values 1, 0, 1, 1,
  ## the dyad within group 1 has value 1, and the dyad within group 2 has value 0
  pi_mat <- cbind(c(1, 0), c(0, 1), c(0, 1), c(1, 0))
  pairs <- t(utils::combn(0:3, 2))
  approx <- approxB(c(1, 0, 1, 0, 1, 1), pairs, pi_mat, FALSE)
  expect_equal(approx, matrix(c(1, 0.75, 0.75, 0), 2, 2), ignore_attr = TRUE)

  net <- soft_network()
  approx <- approxB(net$y, net$pairs - 1L, net$pi_mat, FALSE)
  expect_equal(approx, t(approx), tolerance = 1e-14)
  expected <- matrix(NA, 3, 3)
  for(g in 1:3){
    for(h in 1:3){
      w <- net$pi_mat[g, net$pairs[, 1]] * net$pi_mat[h, net$pairs[, 2]]
      if(g != h){
        w <- w + net$pi_mat[h, net$pairs[, 1]] * net$pi_mat[g, net$pairs[, 2]]
      }
      expected[g, h] <- sum(net$y * w) / sum(w)
    }
  }
  expect_equal(approx, expected, tolerance = 1e-12, ignore_attr = TRUE)
  ## The order in which the two nodes of a dyad are listed does not matter
  swapped <- net$pairs
  swapped[seq(1, nrow(swapped), by = 2), ] <- swapped[seq(1, nrow(swapped), by = 2), 2:1]
  expect_equal(approxB(net$y, swapped - 1L, net$pi_mat, FALSE), approx, tolerance = 1e-12)
})

test_that("among orders of the groups that are equally close, the first one tried is kept", {
  ## Both orders of two groups are at the same distance from the target; rounding error in
  ## either direction must not decide between them
  target <- matrix(c(0.6, 0.4, 0.4, 0.6), 2, 2)
  tied <- matrix(0.5, 2, 2)
  for(noise in list(0, c(1e-13, 0, 0, 1e-13), c(0, 1e-13, 1e-13, 0))){
    expect_identical(NetMix:::.alignBlocks(tied + noise, target)$perm, list(1:2, 1:2))
    expect_identical(NetMix:::.alignBlocks(tied + noise, target, joint = TRUE)$perm, list(1:2, 1:2))
  }
  ## (the same for a target that the two orders do not reach by the same computations)
  expect_identical(NetMix:::.alignBlocks(tied + c(1e-13, 0, 0, 0), matrix(c(0.6, 0.3, 0.4, 0.7), 2, 2), joint = TRUE)$perm,
                   list(1:2, 1:2))
  ## An order that is closer by more than rounding error is taken
  expect_identical(NetMix:::.alignBlocks(matrix(c(0.2, 0.5, 0.5, 0.9), 2, 2), matrix(c(0.9, 0.5, 0.5, 0.2), 2, 2), joint = TRUE)$perm,
                   list(2:1, 2:1))
})

test_that("the helper behind initial blockmodels computes the proportions of approxB()", {
  ## One-mode initial values and the blockmodel implied by initial memberships share it
  net <- soft_network()
  for(directed in c(TRUE, FALSE)){
    block <- NetMix:::.blockTies(net$y, 1, net$pairs - 1L, list(net$pi_mat, net$pi_mat), directed)
    expect_equal(block$ties / block$total, approxB(net$y, net$pairs - 1L, net$pi_mat, directed),
                 tolerance = 1e-12, ignore_attr = TRUE)
  }
})

test_that("getZ() draws one group per column, with the given probabilities", {
  certain <- cbind(c(1, 0, 0), c(0, 0, 1), c(0, 1, 0), c(1, 0, 0))
  expect_identical(getZ(certain), matrix(as.integer(certain), 3, 4))
  set.seed(8)
  draws <- getZ(matrix(c(0.2, 0.5, 0.3), 3, 4000))
  expect_identical(dim(draws), c(3L, 4000L))
  expect_true(all(colSums(draws) == 1))
  expect_equal(rowMeans(draws), c(0.2, 0.5, 0.3), tolerance = 0.1)
})

test_that("getZ() stays inside its matrix whatever the probabilities are", {
  ## Columns that sum to less than one: a draw above the sum takes the last group, and
  ## is not written to the next column
  set.seed(9)
  draws <- getZ(matrix(c(0.2, 0.3), 2, 2000))
  expect_true(all(colSums(draws) == 1))
  expect_gt(mean(draws[2, ]), 0.7)
  ## Columns that are not finite get no draw, and leave the other columns alone
  set.seed(1)
  expect_silent(draws <- getZ(matrix(c(0.5, 0.5, NaN, NaN, 0.2, 0.8, NaN, NaN), 2)))
  expect_identical(colSums(draws), c(1, 0, 1, 0))
  ## The other columns take the draws they would take without them
  set.seed(1)
  expect_identical(draws[, c(1, 3)], getZ(matrix(c(0.5, 0.5, 0, 1, 0.2, 0.8, 0, 1), 2))[, c(1, 3)])
})

test_that("the group numbers behind standard errors are the draws of getZ()", {
  ## From the same seed, the number of the row that holds the one in every column of
  ## getZ(), and zero for a column without a draw; the generator is left in the same state
  set.seed(3)
  pi_mat <- apply(matrix(rgamma(3 * 500, 0.5), 3, 500), 2, function(x)x / sum(x))
  pi_mat[, c(7, 320)] <- NaN
  pi_mat[, 11] <- c(0.2, 0.3, 0.1)
  set.seed(10)
  indicators <- getZ(pi_mat)
  after_indicators <- .Random.seed
  set.seed(10)
  groups <- NetMix:::.getZGroup(pi_mat)
  expect_identical(.Random.seed, after_indicators)
  expect_identical(groups, as.integer(colSums(indicators * 1:3)))
  expect_identical(groups[c(7, 320)], c(0L, 0L))
  expect_identical(sort(unique(groups)), 0:3)
  ## Both take one uniform number for every column, also for a column without a draw
  set.seed(10)
  invisible(runif(ncol(pi_mat)))
  expect_identical(.Random.seed, after_indicators)
})

test_that("alphaLBound() is the negative log posterior of the monadic coefficients", {
  set.seed(1)
  x_t <- rbind(1, rnorm(5))
  par <- rnorm(4, 0, 0.5)
  counts <- matrix(as.integer(c(3, 1, 0, 4, 2, 2, 4, 0, 1, 3)), 2, 5)
  tot <- colSums(counts)
  var_beta <- array(5, c(2, 2, 1))
  mu_beta <- array(0.3, c(2, 2, 1))
  one_state <- matrix(1L, 1, 1)
  value <- alphaLBound(par, tot, counts, x_t, one_state, rep(0L, 5), var_beta, mu_beta)
  alpha <- exp(t(x_t) %*% matrix(par, 2, 2))
  expected <- sum(lgamma(alpha + t(counts)) - lgamma(alpha)) + sum(lgamma(rowSums(alpha)) - lgamma(rowSums(alpha) + tot)) -
    sum(0.5 * (par - 0.3)^2 / 5)
  expect_equal(value, -expected, tolerance = 1e-10)

  ## alphaGrad() is its gradient
  gradient <- alphaGrad(par, tot, counts, x_t, one_state, rep(0L, 5), var_beta, mu_beta)
  numeric_gradient <- vapply(1:4, function(i){
    step <- replace(numeric(4), i, 1e-6)
    (alphaLBound(par + step, tot, counts, x_t, one_state, rep(0L, 5), var_beta, mu_beta) -
       alphaLBound(par - step, tot, counts, x_t, one_state, rep(0L, 5), var_beta, mu_beta)) / 2e-6
  }, 0)
  expect_equal(c(gradient), numeric_gradient, tolerance = 1e-6)
})

test_that("alphaLBound() is accurate at large concentrations", {
  ## One node with group counts 7 and 3 and concentrations in the billions: the differences
  ## of log gamma functions equal sums of logarithms, which do not cancel
  conc <- c(3e9, 5e9)
  value <- alphaLBound(log(conc), 10L, matrix(c(7L, 3L), 2, 1), matrix(1, 1, 1), matrix(1L, 1, 1), 0L,
                       array(1, c(1, 2, 1)), array(log(conc), c(1, 2, 1)))
  exact <- sum(log(conc[1] + 0:6)) + sum(log(conc[2] + 0:2)) - sum(log(sum(conc) + 0:9))
  expect_equal(value, -exact, tolerance = 1e-12)
})

test_that("priors go to the predictors they are named after, and defaults to the others", {
  transf <- NetMix:::.transf_muvar
  design <- matrix(0, 3, 3, dimnames = list(NULL, c("(Intercept)", "x", "x_missing")))
  ## A single value is for every predictor; indicators of missing values keep their own default
  expect_named(transf(2, 5, FALSE, design, what = "var_gamma", default_missing = 1), colnames(design))
  dyadic <- function(orig)unname(c(transf(orig, 5, FALSE, design, what = "var_gamma", default_missing = 1)))
  expect_identical(dyadic(2), c(2, 2, 1))
  expect_identical(dyadic(5), c(5, 5, 1))
  ## A named value is for its predictor only
  expect_identical(dyadic(c(x = 3)), c(5, 3, 1))
  expect_identical(dyadic(c(x_missing = 4)), c(5, 5, 4))
  expect_identical(dyadic(c(x_missing = 4, x = 3)), c(5, 3, 4))
  ## Monadic priors: one value per group and state, from a named vector or a matrix
  from_vector <- transf(c(x = 3), 5, TRUE, design, 2, 2, "var_beta", default_missing = 1)
  expect_identical(dim(from_vector), c(3L, 2L, 2L))
  expect_identical(rownames(from_vector), colnames(design))
  expect_true(all(from_vector["x", , ] == 3) && all(from_vector["(Intercept)", , ] == 5) && all(from_vector["x_missing", , ] == 1))
  from_matrix <- transf(matrix(1:2, 1, 2, dimnames = list("x", NULL)), 5, TRUE, design, 2, 2, "var_beta", default_missing = 1)
  expect_identical(from_matrix["x", , 1], c(1, 2))
  expect_identical(from_matrix["x", , 2], c(1, 2))
})

test_that("periods are ordered by time when they have an order of their own", {
  period_order <- NetMix:::.periodOrder
  expect_identical(period_order(c(2003, 2001, 2003, 2002)), c(2001, 2002, 2003))
  expect_identical(period_order(as.Date(c("2002-05-01", "2001-05-01"))), as.Date(c("2001-05-01", "2002-05-01")))
  expect_identical(as.character(period_order(factor(c("mid", "late", "early"), levels = c("early", "mid", "late"), ordered = TRUE))),
                   c("early", "mid", "late"))
  ## Labels without an order keep the order in which they appear
  expect_identical(period_order(c("mid", "early", "mid", "late")), c("mid", "early", "late"))
})

test_that("blockmodels are aligned by the closest relabelling of their groups", {
  align <- NetMix:::.alignBlocks
  target <- matrix(c(0.9, 0.1, 0.2, 0.5), 2, 2)
  ## One family of nodes: rows and columns are relabelled together
  res <- align(target[2:1, 2:1], target, joint = TRUE)
  expect_identical(res$perm, list(2:1, 2:1))
  expect_equal(res$dist, 0)
  ## Two families: rows and columns have labels of their own
  wide <- matrix(c(0.9, 0.1, 0.2, 0.5, 0.3, 0.7), 2, 3)
  res <- align(wide[2:1, c(3, 1, 2)], wide)
  expect_identical(res$perm, list(2:1, c(2L, 3L, 1L)))
  expect_equal(res$dist, 0)
  ## A target that fits two labellings equally well: the one with the larger values first
  prior <- matrix(c(0.99, 0.01, 0.01, 0.99), 2, 2)
  block <- matrix(c(0.3, 0.05, 0.05, 0.8), 2, 2)
  expect_identical(align(block, prior, canonical = TRUE)$perm, list(2:1, 2:1))
  expect_identical(align(block[2:1, 2:1], prior, canonical = TRUE)$perm, list(1:2, 1:2))
})

test_that("the initial partition of a bipartite network recovers clear groups", {
  ## Senders and receivers in two groups each, with ties within pairs of groups
  set.seed(6)
  row_group <- rep(1:2, each = 10)
  col_group <- rep(1:2, times = c(7, 8))
  prob <- rbind(c(0.9, 0.05), c(0.05, 0.7))
  soc_mat <- matrix(rbinom(300, 1, prob[cbind(rep(row_group, 15), rep(col_group, each = 20))]), 20, 15,
                    dimnames = list(paste0("s", 1:20), paste0("r", 1:15)))
  init <- NetMix:::.initPiCocluster(soc_mat, c(2, 2))
  expect_identical(dim(init[[1]]), c(2L, 20L))
  expect_identical(dim(init[[2]]), c(2L, 15L))
  expect_identical(colnames(init[[1]]), rownames(soc_mat))
  expect_identical(colnames(init[[2]]), colnames(soc_mat))
  ## Every node in one group, and the planted groups up to their labels
  expect_true(all(init[[1]] %in% c(0, 1)) && all(colSums(init[[1]]) == 1))
  planted <- function(group, nodes)matrix(diag(2)[, group], 2, dimnames = list(NULL, nodes))
  expect_equal(mm_cor(init[[1]], planted(row_group, rownames(soc_mat))), 1)
  expect_equal(mm_cor(init[[2]], planted(col_group, colnames(soc_mat))), 1)

  ## Families can have different numbers of groups, none of which starts empty
  init <- NetMix:::.initPiCocluster(soc_mat, c(2, 3))
  expect_identical(dim(init[[2]]), c(3L, 15L))
  expect_true(all(rowSums(init[[1]]) > 0) && all(rowSums(init[[2]]) > 0))

  ## A network without ties cannot be clustered: every group still gets nodes
  empty <- matrix(0, 6, 4, dimnames = list(letters[1:6], LETTERS[1:4]))
  init <- NetMix:::.initPiCocluster(empty, c(2, 2))
  expect_true(all(rowSums(init[[1]]) > 0) && all(rowSums(init[[2]]) > 0))
  expect_true(all(colSums(init[[1]]) == 1))
})

test_that("the initial blockmodel implied by a partition holds the tie rates between its groups", {
  ## Senders 1, 2 in group 1 and 3 in group 2; receivers 1 in group 1 and 2 in group 2
  send <- cbind(c(1, 0), c(1, 0), c(0, 1))
  rec <- cbind(c(1, 0), c(0, 1))
  ids <- cbind(rep(0:2, times = 2), rep(0:1, each = 3))
  y <- c(3, 1, 0, 0, 2, 4)
  trials <- rep(4, 6)
  init <- NetMix:::.initBlock(y, trials, ids, list(send, rec), directed = TRUE)
  ## Log-odds of successes plus one half over trials plus one; groups of receivers along rows
  expected <- qlogis(rbind(c((3 + 1) + 0.5, 0 + 0.5) / c(8 + 1, 4 + 1),
                           c((0 + 2) + 0.5, 4 + 0.5) / c(8 + 1, 4 + 1)))
  expect_equal(init, expected, tolerance = 1e-12)
})

test_that("edge values other than zero and one are split at their mean for the Gibbs initializer", {
  binary <- NetMix:::.binaryTies
  zero_one <- matrix(c(0, 1, 1, 0), 2, 2)
  expect_identical(binary(zero_one), zero_one)
  expect_identical(binary(matrix(c(0, 0.2, 0.9, 0.5), 2, 2)), matrix(c(0, 0, 1, 1), 2, 2))
})

test_that("the functions of stats that the package calls are imported", {
  imports <- parent.env(asNamespace("NetMix"))
  for(fun in c("qlogis", "plogis", "kmeans", "optimHess", "model.matrix")){
    expect_true(exists(fun, envir = imports, inherits = FALSE), info = fun)
  }
})
