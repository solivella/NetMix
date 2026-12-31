## Covariance matrices of the coefficients

## Arguments of alphaLBound() and alphaGrad() for the monadic coefficients of family `f` of a
## fitted model with the monadic formula ~ x and default priors, rebuilt from what mmsbm()
## returns: the objective that these coefficients maximize, in the coefficients of the
## standardized predictor (centered, divided by twice its standard deviation), on which the
## priors are defined. `par` holds the estimates on that scale and `jac` the derivative of
## the reported coefficients with respect to them.
monad_objective <- function(fit, f = 1){
  suffix <- if(fit$bipartite) f else ""
  dat <- if(fit$bipartite) fit$monadic.data[[f]] else fit$monadic.data
  beta <- fit[[paste0("MonadCoef", suffix)]]
  center <- mean(dat$x)
  scale <- 2 * sd(dat$x)
  par <- beta
  par[1, , ] <- beta[1, , ] + center * beta[2, , ]
  par[2, , ] <- beta[2, , ] * scale
  period <- if(ncol(fit$Kappa) > 1) match(as.character(dat[["(tid)"]]), colnames(fit$Kappa)) - 1L else rep(0L, nrow(dat))
  list(par = c(par),
       args = list(tot_nodes = fit[[paste0("TotNodes", suffix)]], c_t = t(fit[[paste0("CountMatrix", suffix)]]),
                   x_t = rbind(1, (dat$x - center) / scale), s_mat = fit$Kappa, t_id = period,
                   var_beta = array(5, dim(beta)), mu_beta = array(0, dim(beta))),
       jac = kronecker(diag(length(beta) / 2), rbind(c(1, -center / scale), c(0, 1 / scale))))
}

## Hessian of alphaLBound() at `par` by central differences of its gradient
monad_hessian <- function(par, args, step = 1e-4){
  hess <- vapply(seq_along(par), function(i){
    shift <- replace(numeric(length(par)), i, step)
    c(do.call(alphaGrad, c(list(par = par + shift), args)) - do.call(alphaGrad, c(list(par = par - shift), args))) / (2 * step)
  }, numeric(length(par)))
  (hess + t(hess)) / 2
}

## Inputs of .vcovBeta() for six nodes that take part in ten dyads each, in two groups, with an
## intercept and one predictor. `intercept` and `slope` are the coefficients of each group.
vcov_beta_inputs <- function(intercept, slope){
  x <- c(-1, 1, -0.5, 0.5, -1.5, 1.5)
  list(C_mat = cbind(c(9, 1, 8, 2, 10, 0), c(1, 9, 2, 8, 0, 10)),
       beta_coef = array(rbind(intercept, slope), c(2, 2, 1), dimnames = list(c("(Intercept)", "x"), c("Group 1", "Group 2"), NULL)),
       n.blk = 2, n.hmm = 1, n.nodes = rep(10L, 6), mu.beta = array(0, c(2, 2, 1)), var.beta = array(5, c(2, 2, 1)),
       est_kappa = matrix(1, 1, 1), t_id_n = rep(0L, 6), X = rbind(1, x))
}

## Covariance matrix of the monadic coefficients of family `f` of a fitted model, written from
## the model in plain R: without alphaLBound(), alphaGrad() or the standardized scale on which
## the package computes it. It is the inverse of the Hessian, in the coefficients as they are
## reported, of minus the objective
##   sum over hidden states m and nodes i of Kappa[m, period of i] *
##     {lgamma(A) - lgamma(A + N_i) + sum over groups g of [lgamma(a_g + C_ig) - lgamma(a_g)]}
##   - sum of (coefficients of the standardized predictors)^2 / (2 * 5)
## where a_g = exp(x_i' b[, g, m]) and A is their sum over groups, N_i is the number of dyads
## of the node (TotNodes) and C_ig the expected number of times that it instantiates group g
## (CountMatrix). The second line is the default prior, with mean zero and variance 5 for the
## coefficients of the standardized predictors: centered and, if they take more than two
## values, divided by twice their standard deviation. The Hessian is taken by second
## differences of the objective at two step sizes, extrapolated to a step of zero.
reference_vcov_monad <- function(fit, f = 1){
  suffix <- if(fit$bipartite) f else ""
  dat <- if(fit$bipartite) fit$monadic.data[[f]] else fit$monadic.data
  form <- if(fit$bipartite) fit$forms$formula.monad[[f]] else fit$forms$formula.monad
  b <- fit[[paste0("MonadCoef", suffix)]]
  x <- model.matrix(form, dat)
  counts <- fit[[paste0("CountMatrix", suffix)]]
  dyads <- c(fit[[paste0("TotNodes", suffix)]])
  period <- match(as.character(dat[["(tid)"]]), colnames(fit$Kappa))
  center <- colMeans(x)[-1]
  scale <- apply(x[, -1, drop = FALSE], 2, function(v)if(length(unique(v)) > 2) 2 * sd(v) else 1)
  objective <- function(par){
    b <- array(par, dim(b))
    value <- 0
    for(m in seq_len(dim(b)[3])){
      a <- exp(x %*% b[, , m])
      node <- lgamma(rowSums(a)) - lgamma(rowSums(a) + dyads) + rowSums(lgamma(a + counts) - lgamma(a))
      value <- value + sum(fit$Kappa[m, period] * node)
      slopes <- matrix(b[-1, , m], nrow(b) - 1)
      standardized <- rbind(b[1, , m] + colSums(slopes * center), slopes * scale)
      value <- value - sum(standardized^2) / (2 * 5)
    }
    -value
  }
  hessian <- function(step){
    n <- length(b)
    at <- function(i, j, si, sj){
      shift <- numeric(n)
      shift[i] <- shift[i] + si * step
      shift[j] <- shift[j] + sj * step
      objective(c(b) + shift)
    }
    hess <- matrix(0, n, n)
    for(i in seq_len(n)){
      for(j in i:n){
        hess[i, j] <- hess[j, i] <- (at(i, j, 1, 1) - at(i, j, 1, -1) - at(i, j, -1, 1) + at(i, j, -1, -1)) / (4 * step^2)
      }
    }
    hess
  }
  solve((4 * hessian(0.005) - hessian(0.01)) / 3)
}

## Models whose monadic coefficients are not at a maximum of their objective: stochastic fits
## stopped after a few dozen iterations. In the one-mode network that is so for its one family
## of nodes; in the bipartite network, for the receivers only. (When this was written the
## lowest eigenvalue of the Hessian was -0.7 and -0.2, against 80 and 37 for the largest, and
## 0.33 for the lowest of the senders: far from zero, so that rounding does not decide which
## matrices are missing.) The warnings of each fit are kept in `warnings`.
no_se_fit <- function(name){
  key <- paste0("fit_no_se_", name)
  if(is.null(.test_cache[[key]])){
    args <- switch(name,
                   uni = {
                     d <- sim_onemode(n = 20, seed = 110)
                     modifyList(test_call("uni_static", list(svi = TRUE, vi_iter = 60)), list(data.dyad = d$dyad, data.monad = d$monad))
                   },
                   bi = test_call("bi_static", list(svi = TRUE, vi_iter = 50)))
    warned <- character()
    fit <- withCallingHandlers(do.call(mmsbm, args), warning = function(w){
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    .test_cache[[key]] <- list(fit = fit, warnings = warned)
  }
  .test_cache[[key]]
}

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
  fit <- do.call(mmsbm, args)
  args$data.monad$x <- args$data.monad$x / 100
  args$data.dyad$z <- args$data.dyad$z * 10
  rescaled <- do.call(mmsbm, args)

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

test_that("the covariance of the blockmodel and of the dyadic coefficients is the inverse of the weighted information", {
  ## Directed network with every sender and receiver in one of two groups with certainty,
  ## one dyadic predictor and one to four trials per dyad: given the groups, a binomial
  ## regression on the indicators of the four pairs of groups and the predictor. With all
  ## dyads in use, the covariance of its coefficients is the inverse of the sum over dyads
  ## of trials * p * (1 - p) * x x', plus the prior precisions
  n_dyad <- 300
  set.seed(5)
  g <- sample(1:2, n_dyad, replace = TRUE)
  h <- sample(1:2, n_dyad, replace = TRUE)
  send_phi <- rec_phi <- matrix(0, 2, n_dyad)
  send_phi[cbind(g, seq_len(n_dyad))] <- 1
  rec_phi[cbind(h, seq_len(n_dyad))] <- 1
  z <- matrix(rnorm(n_dyad), n_dyad, 1, dimnames = list(NULL, "z"))
  trials <- sample(1:4, n_dyad, replace = TRUE)
  group_names <- paste("Group", 1:2)
  block <- matrix(c(0.8, -1.5, -2, 0.2), 2, 2, dimnames = list(group_names, group_names))
  var_block <- matrix(c(5, 4, 3, 2), 2, 2)
  z_mean <- 0.3
  z_sd <- 1.7
  res <- NetMix:::.vcovTheta(send_phi, rec_phi, block, c(z = 0.6), z, trials, var_block, 2.5, directed = TRUE,
                             n.sim = 2, min_samp = n_dyad, z_mean = z_mean, z_sd = z_sd)

  ## (the parameter of senders in group g and receivers in group h is number g + 2 * (h - 1))
  x <- cbind(outer(g + 2 * (h - 1), 1:4, "==") * 1, z)
  p <- plogis(c(x %*% c(block, 0.6)))
  info <- matrix(0, 5, 5)
  for(d in seq_len(n_dyad)){
    info <- info + trials[d] * p[d] * (1 - p[d]) * tcrossprod(x[d, ])
  }
  vc <- solve(info + diag(1 / c(var_block, 2.5)))
  ## The coefficients that are returned are those of the predictor before it was centered
  ## at z_mean and divided by z_sd: its slope over z_sd, and every pair of groups minus
  ## z_mean times that
  to_original <- rbind(cbind(diag(4), -z_mean / z_sd), c(0, 0, 0, 0, 1 / z_sd))
  expected <- to_original %*% vc %*% t(to_original)
  expect_equal(res$blockmodel, expected[1:4, 1:4], tolerance = 1e-10, ignore_attr = TRUE)
  expect_equal(res$dyad, expected[5, 5, drop = FALSE], tolerance = 1e-10, ignore_attr = TRUE)
  expect_identical(rownames(res$blockmodel), c(outer(group_names, group_names, paste, sep = ":")))
  expect_identical(dimnames(res$dyad), list("z", "z"))
})

test_that("the information in a sample of the dyads is scaled up to all of them", {
  ## Every sender in group 2 and every receiver in group 1 with certainty, and no dyadic
  ## predictor: whichever dyads are sampled, all of them inform the same parameter of the
  ## blockmodel. Its information is the number of sampled dyads times p * (1 - p), times
  ## all dyads over the sampled ones, plus the prior precision: the same for every sample
  ## and every size of sample. The other pairs of groups keep their prior variance.
  group_names <- paste("Group", 1:2)
  block <- matrix(c(0.8, -1.5, -2, 0.2), 2, 2, dimnames = list(group_names, group_names))
  var_block <- matrix(c(5, 4, 3, 2), 2, 2)
  p <- plogis(block[2, 1])
  vcov_of <- function(n_dyad, min_samp){
    NetMix:::.vcovTheta(matrix(c(0, 1), 2, n_dyad), matrix(c(1, 0), 2, n_dyad), block, numeric(0),
                        matrix(0, n_dyad, 1), rep(1, n_dyad), var_block, numeric(0), directed = TRUE,
                        n.sim = 3, min_samp = min_samp, z_mean = numeric(0), z_sd = numeric(0))$blockmodel
  }
  expected <- function(n_dyad){
    diag(c(5, 1 / (n_dyad * p * (1 - p) + 1 / 4), 3, 2))
  }
  ## A tenth of 3000 dyads, 1200 of them, and all of them
  set.seed(8)
  expect_equal(vcov_of(3000, 100), expected(3000), tolerance = 1e-10, ignore_attr = TRUE)
  expect_equal(vcov_of(3000, 1200), expected(3000), tolerance = 1e-10, ignore_attr = TRUE)
  expect_equal(vcov_of(3000, 5000), expected(3000), tolerance = 1e-10, ignore_attr = TRUE)
  ## A sample of two dyads, of 12
  expect_equal(vcov_of(12, 2), expected(12), tolerance = 1e-10, ignore_attr = TRUE)
})

test_that("a sample with a single dyad that can be used stops the computation", {
  ## As above. A dyad whose group probabilities are not finite has no draw of its groups and
  ## no row in the design matrix of the sample. With a single row left, the weights of all
  ## sampled dyads would be recycled along it (with four parameters and the trials used here,
  ## which differ between dyads: a wrong matrix in most samples of two to four dyads, an
  ## error of R for more). The function stops and says why, also when the sample itself is a
  ## single dyad.
  group_names <- paste("Group", 1:2)
  block <- matrix(c(0.8, -1.5, -2, 0.2), 2, 2, dimnames = list(group_names, group_names))
  var_block <- matrix(c(5, 4, 3, 2), 2, 2)
  vcov_of <- function(send_phi, min_samp){
    n_dyad <- ncol(send_phi)
    NetMix:::.vcovTheta(send_phi, matrix(c(1, 0), 2, n_dyad), block, numeric(0),
                        matrix(0, n_dyad, 1), seq_len(n_dyad) + 1, var_block, numeric(0), directed = TRUE,
                        n.sim = 2, min_samp = min_samp, z_mean = numeric(0), z_sd = numeric(0))$blockmodel
  }
  ## All of 3 and all of 6 dyads sampled, of which only the first has finite probabilities
  for(n_dyad in c(3, 6)){
    send_phi <- matrix(c(0, 1), 2, n_dyad)
    send_phi[, -1] <- NaN
    expect_error(vcov_of(send_phi, n_dyad),
                 paste("a single dyad with finite group probabilities in a sample of", n_dyad), fixed = TRUE)
  }
  ## One dyad sampled of 12, all with finite probabilities
  expect_error(vcov_of(matrix(c(0, 1), 2, 12), 1),
               "a single dyad with finite group probabilities in a sample of 1 ", fixed = TRUE)
  ## Two dyads with finite probabilities, both sampled: the information of two and of three
  ## trials behind one parameter
  send_phi <- matrix(c(0, 1), 2, 2)
  p <- plogis(block[2, 1])
  expect_equal(vcov_of(send_phi, 2), diag(c(5, 1 / (5 * p * (1 - p) + 1 / 4), 3, 2)),
               tolerance = 1e-10, ignore_attr = TRUE)
})

test_that("mmsbm() stops when a single dyad is sampled for the standard errors", {
  ## Twelve dyads and no dyadic predictor. A tenth of the dyads is one dyad, and it is the
  ## sample when dyad_vcov_samp is below 2
  nodes <- paste0("n", 1:4)
  dyads <- expand.grid(sender = nodes, receiver = nodes, stringsAsFactors = FALSE)
  dyads <- dyads[dyads$sender != dyads$receiver, ]
  dyads$y <- rep(c(1, 0, 0, 1, 1, 0), 2)
  fit_with <- function(min_samp){
    without_convergence_warning(
      mmsbm(y ~ 1, ~ 1, senderID = "sender", receiverID = "receiver", nodeID = "node",
            data.dyad = dyads, data.monad = data.frame(node = nodes), n.blocks = 2,
            mmsbm.control = list(seed = 123, svi = FALSE, dyad_vcov_samp = min_samp)))
  }
  for(min_samp in c(1, 1.5, 0)){
    expect_error(fit_with(min_samp),
                 paste("Bad sample for dyadic vcov computation; a single dyad with finite group",
                       "probabilities in a sample of 1 (see control dyad_vcov_samp)."), fixed = TRUE)
  }
  ## Two dyads sampled
  expect_identical(dim(fit_with(2)$vcov_blockmodel), c(4L, 4L))
})

test_that("a sample of dyads in which a predictor does not vary is drawn again", {
  ## As above, with a predictor that is zero in every dyad but one, and 100 of 400 dyads
  ## sampled in each of 6 draws. A sample without that dyad has no variation in the
  ## predictor and is replaced by the next one, until a sample holds it. Every sample that
  ## is used therefore has 99 dyads with the predictor at zero and the one where it is 2,
  ## and the information is the same for all of them.
  n_dyad <- 400
  n_samp <- 100
  send_phi <- matrix(c(0, 1), 2, n_dyad)
  rec_phi <- matrix(c(1, 0), 2, n_dyad)
  z <- matrix(0, n_dyad, 1, dimnames = list(NULL, "z"))
  z[137, 1] <- 2
  group_names <- paste("Group", 1:2)
  block <- matrix(c(0.8, -1.5, -2, 0.2), 2, 2, dimnames = list(group_names, group_names))
  var_block <- matrix(c(5, 4, 3, 2), 2, 2)
  set.seed(22)
  res <- NetMix:::.vcovTheta(send_phi, rec_phi, block, c(z = 0.6), z, rep(1, n_dyad), var_block, 2.5,
                             directed = TRUE, n.sim = 6, min_samp = n_samp, z_mean = 0, z_sd = 1)
  p_zero <- plogis(block[2, 1])
  p_two <- plogis(block[2, 1] + 0.6 * 2)
  w_zero <- p_zero * (1 - p_zero)
  w_two <- p_two * (1 - p_two)
  info <- matrix(0, 5, 5)
  info[2, 2] <- (n_samp - 1) * w_zero + w_two
  info[2, 5] <- info[5, 2] <- w_two * 2
  info[5, 5] <- w_two * 2^2
  vc <- solve(info * n_dyad / n_samp + diag(1 / c(var_block, 2.5)))
  expect_equal(res$blockmodel, vc[1:4, 1:4], tolerance = 1e-10, ignore_attr = TRUE)
  expect_equal(res$dyad, vc[5, 5, drop = FALSE], tolerance = 1e-10, ignore_attr = TRUE)
  ## A predictor that is not zero and takes one value in all dyads varies in no sample: the
  ## computation stops after 100 samples
  z[, 1] <- 1
  expect_error(NetMix:::.vcovTheta(send_phi, rec_phi, block, c(z = 0.6), z, rep(1, n_dyad), var_block, 2.5,
                                   directed = TRUE, n.sim = 2, min_samp = n_samp, z_mean = 0, z_sd = 1),
               "too little variation in dyadic covariates")
})

test_that("the covariance of the blockmodel and of the dyadic coefficients takes memory in proportion to the dyads", {
  ## 40000 dyads, of which 4000 are sampled in each draw of the groups. A matrix with a row
  ## and a column per sampled dyad, as a diagonal matrix of their weights would be, takes
  ## 8 * 4000^2 bytes (122 Mb). What the function allocates is measured as the growth of
  ## the memory in use by vectors up to its largest value during the call (which counts
  ## what was allocated and released, until it is collected), and must stay well below
  n_dyad <- 40000
  set.seed(6)
  p <- runif(n_dyad)
  q <- runif(n_dyad)
  send_phi <- rbind(p, 1 - p)
  rec_phi <- rbind(q, 1 - q)
  z <- matrix(rnorm(n_dyad), n_dyad, 1, dimnames = list(NULL, "z"))
  trials <- rep(1, n_dyad)
  group_names <- paste("Group", 1:2)
  block <- matrix(c(0.8, -1.5, -2, 0.2), 2, 2, dimnames = list(group_names, group_names))
  before <- gc(reset = TRUE)
  res <- NetMix:::.vcovTheta(send_phi, rec_phi, block, c(z = 0.6), z, trials, matrix(5, 2, 2), 5, directed = TRUE,
                             n.sim = 2, min_samp = 100, z_mean = 0, z_sd = 1)
  after <- gc()
  ## (the last column of gc() is the largest memory in use since the reset, in Mb; the
  ## second is the memory in use)
  allocated_mb <- after["Vcells", ncol(after)] - before["Vcells", 2]
  expect_lt(allocated_mb, 30)
  expect_identical(dim(res$blockmodel), c(4L, 4L))
  expect_true(all(is.finite(res$blockmodel)) && is.finite(res$dyad))
})

test_that("the groups drawn for the dyads are held as one number per dyad and draw", {
  ## 40000 dyads, 6 groups of senders and of receivers, 30 draws. The groups of all draws
  ## are made first and held until the last draw is used. As numbers they take 4 bytes per
  ## dyad and draw for senders and as many for receivers (9.2 Mb in all); as the indicator
  ## matrices of getZ(), 4 bytes per dyad, draw and group (54.9 Mb). What is held is read
  ## when the draws exist: R evaluates an argument when the function first uses it, and
  ## the function uses the prior variances right after it has drawn the groups. They are
  ## handed over as an expression that first collects and then reads the memory in use by
  ## vectors, and the generator. A reading after a collection does not depend on when R
  ## collects by itself, as the largest memory in use during the call does
  n_dyad <- 40000
  n_group <- 6
  n_sim <- 30
  set.seed(6)
  phi_of <- function(){
    gam <- matrix(rgamma(n_group * n_dyad, 1), n_group, n_dyad)
    gam / rep(colSums(gam), each = n_group)
  }
  send_phi <- phi_of()
  rec_phi <- phi_of()
  group_names <- paste("Group", seq_len(n_group))
  block <- matrix(rnorm(n_group^2), n_group, n_group, dimnames = list(group_names, group_names))
  no_predictor <- matrix(0, n_dyad, 1)
  trials <- rep(1, n_dyad)
  set.seed(1)
  before <- gc()
  used_mb <- generator <- NULL
  res <- NetMix:::.vcovTheta(send_phi, rec_phi, block, numeric(0), no_predictor, trials,
                             {
                               used_mb <- gc()["Vcells", 2]
                               generator <- .Random.seed
                               matrix(5, n_group, n_group)
                             },
                             numeric(0), directed = TRUE, n.sim = n_sim, min_samp = 100,
                             z_mean = numeric(0), z_sd = numeric(0))
  ## The reading was taken when the groups of all draws had been made: one uniform number
  ## per dyad and draw for senders, and one for receivers
  set.seed(1)
  invisible(runif(2 * n_sim * n_dyad))
  expect_identical(generator, .Random.seed)
  expect_lt(used_mb - before["Vcells", 2], 20)
  expect_identical(dim(res$blockmodel), c(36L, 36L))
  expect_true(all(is.finite(res$blockmodel)))
})

test_that("the monadic coefficients are at a stationary point of the objective behind their covariance matrix", {
  ## The gradient of the objective given the expected group counts of the nodes and the
  ## probabilities of the hidden Markov states, in units of standard errors (as the step
  ## that Newton's method would take from the estimates), for fits stopped at the default
  ## tolerance: one-mode and bipartite, one period and several with two hidden states
  for(name in all_fits){
    fit <- test_fit(name)
    for(f in seq_len(1 + fit$bipartite)){
      obj <- monad_objective(fit, f)
      gradient <- c(do.call(alphaGrad, c(list(par = obj$par), obj$args)))
      vc <- solve(monad_hessian(obj$par, obj$args))
      expect_lt(max(abs(vc %*% gradient) / sqrt(diag(vc))), 0.2, label = paste("Step from the estimates of", name, "in standard errors"))
    }
  }
  ## and for a fit run to a tight tolerance
  skip_on_cran()
  fit <- do.call(mmsbm, test_call("uni_static", list(conv_tol = 1e-6, vi_iter = 50000)))
  expect_true(fit$converged)
  obj <- monad_objective(fit)
  gradient <- c(do.call(alphaGrad, c(list(par = obj$par), obj$args)))
  vc <- solve(monad_hessian(obj$par, obj$args))
  expect_lt(max(abs(vc %*% gradient) / sqrt(diag(vc))), 1e-3)
})

test_that("the covariance of the monadic coefficients is the inverse Hessian at expected counts and state probabilities", {
  ## Recomputed from the returned object: expected counts that are not whole numbers and,
  ## with several hidden states, the probabilities of the states as weights of the periods
  for(name in all_fits){
    fit <- test_fit(name)
    for(f in seq_len(1 + fit$bipartite)){
      obj <- monad_objective(fit, f)
      expected <- obj$jac %*% solve(monad_hessian(obj$par, obj$args)) %*% t(obj$jac)
      vc <- fit[[paste0("vcov_monad", if(fit$bipartite) f else "")]]
      expect_equal(vc, expected, tolerance = 1e-5, ignore_attr = TRUE, info = paste(name, f))
    }
  }
  ## The fits with two hidden states have both states in use, and one of them has
  ## probabilities of the states strictly between zero and one
  expect_true(all(rowSums(test_fit("uni_dynamic")$Kappa) >= 1))
  kappa <- test_fit("bi_dynamic_binomial")$Kappa
  expect_true(any((kappa > 1e-6) & (kappa < 1 - 1e-6)))
})

test_that("alphaLBound() and alphaGrad() take counts and state weights that are not whole numbers", {
  inp <- vcov_beta_inputs(c(0, 0), c(-1, 1))
  args <- list(tot_nodes = inp$n.nodes, x_t = inp$X, t_id = inp$t_id_n, var_beta = inp$var.beta, mu_beta = inp$mu.beta)
  value <- function(c_t, weight){
    do.call(alphaLBound, c(list(par = c(inp$beta_coef), c_t = c_t, s_mat = matrix(weight, 1, 1)), args))
  }
  ## The objective in plain R, for counts that are not whole (each node still takes part in
  ## ten dyads)
  counts <- 0.9 * t(inp$C_mat) + 0.5
  alpha <- exp(t(inp$X) %*% inp$beta_coef[, , 1])
  node_terms <- rowSums(lgamma(alpha + t(counts)) - lgamma(alpha)) - (lgamma(rowSums(alpha) + 10) - lgamma(rowSums(alpha)))
  prior <- sum(c(inp$beta_coef)^2) / (2 * 5)
  expect_equal(value(counts, 1), -sum(node_terms) + prior, tolerance = 1e-10)
  ## and with the nodes weighted by the probability of the state
  expect_equal(value(counts, 0.4), -0.4 * sum(node_terms) + prior, tolerance = 1e-10)
  gradient <- do.call(alphaGrad, c(list(par = c(inp$beta_coef), c_t = counts, s_mat = matrix(0.4, 1, 1)), args))
  numeric_gradient <- vapply(1:4, function(i){
    step <- replace(numeric(4), i, 1e-6)
    (do.call(alphaLBound, c(list(par = c(inp$beta_coef) + step, c_t = counts, s_mat = matrix(0.4, 1, 1)), args)) -
       do.call(alphaLBound, c(list(par = c(inp$beta_coef) - step, c_t = counts, s_mat = matrix(0.4, 1, 1)), args))) / 2e-6
  }, 1)
  expect_equal(c(gradient), numeric_gradient, tolerance = 1e-6)
})

test_that("the covariance of the monadic coefficients uses no random numbers", {
  inp <- vcov_beta_inputs(c(0, 0), c(-1, 1))
  set.seed(1)
  before <- .Random.seed
  expect_warning(first <- do.call(NetMix:::.vcovBeta, inp), NA)
  expect_identical(.Random.seed, before)
  set.seed(2)
  runif(3)
  expect_identical(do.call(NetMix:::.vcovBeta, inp), first)
  expect_identical(rownames(first), c("State 1:Group 1:(Intercept)", "State 1:Group 1:x", "State 1:Group 2:(Intercept)", "State 1:Group 2:x"))
  expect_true(all(eigen(first, symmetric = TRUE, only.values = TRUE)$values > 0))

  ## In a fit, the number of draws of the latent variables and the random numbers used
  ## before the matrices are computed change the matrices of the blockmodel and of the
  ## dyadic coefficients only
  fit <- test_fit("uni_dynamic")
  other <- do.call(mmsbm, test_call("uni_dynamic", list(se_sim = 3)))
  expect_identical(other$MonadCoef, fit$MonadCoef)
  expect_identical(other$vcov_monad, fit$vcov_monad)
  expect_false(isTRUE(all.equal(other$vcov_blockmodel, fit$vcov_blockmodel)))
})

test_that("the covariance of the monadic coefficients agrees with a reference written from the model", {
  ## Two predictors, one of them a factor with three levels, in a one-mode network; both
  ## families of a bipartite network; and two hidden Markov states
  args <- test_call("uni_static")
  args$data.monad$g <- factor(rep(c("a", "b", "c"), length.out = nrow(args$data.monad)))
  args$formula.monad <- ~ x + g
  with_factor <- do.call(mmsbm, args)
  expect_identical(rownames(with_factor$MonadCoef), c("(Intercept)", "x", "gb", "gc"))
  expect_identical(dim(with_factor$vcov_monad), c(8L, 8L))
  expect_equal(with_factor$vcov_monad, reference_vcov_monad(with_factor), tolerance = 1e-5, ignore_attr = TRUE)
  bipartite <- test_fit("bi_static")
  expect_equal(bipartite$vcov_monad1, reference_vcov_monad(bipartite, 1), tolerance = 1e-5, ignore_attr = TRUE)
  expect_equal(bipartite$vcov_monad2, reference_vcov_monad(bipartite, 2), tolerance = 1e-5, ignore_attr = TRUE)
  two_states <- test_fit("uni_dynamic")
  expect_equal(two_states$vcov_monad, reference_vcov_monad(two_states), tolerance = 1e-5, ignore_attr = TRUE)
})

test_that("monadic coefficients that are not at a maximum of their objective get no covariance matrix, with a warning", {
  ## Coefficients far from the maximum of the objective given these counts: the same large
  ## concentration for every node, where the counts follow the predictor
  inp <- vcov_beta_inputs(c(3, 3), c(0, 0))
  hess <- optimHess(c(inp$beta_coef), alphaLBound, alphaGrad, tot_nodes = inp$n.nodes, c_t = t(inp$C_mat), x_t = inp$X,
                    s_mat = inp$est_kappa, t_id = inp$t_id_n, var_beta = inp$var.beta, mu_beta = inp$mu.beta)
  expect_true(any(eigen(hess, symmetric = TRUE, only.values = TRUE)$values < 0))
  warned <- character()
  vc <- withCallingHandlers(do.call(NetMix:::.vcovBeta, c(inp, list(what = "the monadic coefficients of family 2"))),
                            warning = function(w){
                              warned <<- c(warned, conditionMessage(w))
                              invokeRestart("muffleWarning")
                            })
  ## One warning, which says what happened, when it happens, what is returned and what to do
  expect_length(warned, 1)
  expect_match(warned, "The estimates of the monadic coefficients of family 2 are not at a maximum of their objective", fixed = TRUE)
  expect_match(warned, "stochastic fits (svi = TRUE), whether or not they report convergence, and in fits that stop before converging",
               fixed = TRUE)
  expect_match(warned, "No standard errors are returned for these coefficients (their covariance matrix is NA)", fixed = TRUE)
  expect_match(warned, "fitting with svi = FALSE to a tighter conv_tol usually gives them", fixed = TRUE)
  ## The matrix is NA throughout, with its usual dimensions and names: it is not altered to
  ## make it positive definite
  at_maximum <- do.call(NetMix:::.vcovBeta, vcov_beta_inputs(c(0, 0), c(-1, 1)))
  expect_true(all(is.na(vc)))
  expect_identical(dimnames(vc), dimnames(at_maximum))
  expect_identical(NetMix:::.transfVcovBeta(vc, c(0, 0.3), c(1, 2), 2, 1), vc)
  ## A Hessian that cannot be computed gives the same, and says so
  expect_warning(vc <- do.call(NetMix:::.vcovBeta, vcov_beta_inputs(c(720, 720), c(0, 0))),
                 "The Hessian of the objective of the monadic coefficients has values that are not finite")
  expect_true(all(is.na(vc)))
  ## No warning at the maximum, nor in the converged fits shared by the tests
  expect_warning(do.call(NetMix:::.vcovBeta, vcov_beta_inputs(c(0, 0), c(-1, 1))), NA)
  expect_false(anyNA(at_maximum))
  skip_on_cran()
  for(name in c("uni_static", "bi_static", "uni_dynamic")){
    expect_warning(do.call(mmsbm, test_call(name)), NA)
  }
})

test_that("a model without standard errors of its monadic coefficients says so once, and is summarized", {
  uni <- no_se_fit("uni")
  fit <- uni$fit
  ## Two warnings: that the fit did not converge, and that these coefficients have no
  ## standard errors
  expect_length(uni$warnings, 2)
  expect_match(uni$warnings[1], "Model did not converge after 60 iterations. Standard errors of a fit that did not converge should not be used.",
               fixed = TRUE)
  expect_match(uni$warnings[2], "The estimates of the monadic coefficients are not at a maximum of their objective", fixed = TRUE)
  ## vcov() returns the matrix of NA under its usual names; the other matrices are there
  expect_true(all(is.na(fit$vcov_monad)))
  expect_identical(vcov(fit, "MonadCoef"), fit$vcov_monad)
  expect_identical(rownames(fit$vcov_monad), c("State 1:Group 1:(Intercept)", "State 1:Group 1:x", "State 1:Group 2:(Intercept)", "State 1:Group 2:x"))
  expect_true(all(is.finite(vcov(fit, "BlockModel"))) && all(is.finite(vcov(fit, "DyadCoef"))))
  ## summary() reports the coefficients with missing standard errors, without a warning
  expect_warning(capture.output(summ <- summary(fit)), NA)
  expect_equal(summ[["Monadic Coefficients"]][, "Coefficient"], c(fit$MonadCoef), ignore_attr = TRUE)
  expect_true(all(is.na(summ[["Monadic Coefficients"]][, "Std. Error"])))
  expect_true(all(is.finite(summ[["Dyadic Coefficients"]][, "Std. Error"])))
  expect_true(any(grepl("NA", capture.output(summary(fit)), fixed = TRUE)))

  ## In a bipartite model, family by family: here the senders have standard errors and the
  ## receivers do not
  bi <- no_se_fit("bi")
  fit <- bi$fit
  expect_length(bi$warnings, 2)
  expect_match(bi$warnings[2], "The estimates of the monadic coefficients of family 2 are not at a maximum of their objective", fixed = TRUE)
  expect_true(all(is.finite(vcov(fit, "MonadCoef1"))))
  expect_true(all(eigen(fit$vcov_monad1, symmetric = TRUE, only.values = TRUE)$values > 0))
  expect_true(all(is.na(vcov(fit, "MonadCoef2"))))
  expect_identical(dim(fit$vcov_monad2), c(6L, 6L))
  expect_warning(capture.output(summ <- summary(fit)), NA)
  expect_equal(summ[["Monadic Coefficients 1"]][, "Std. Error"], sqrt(diag(fit$vcov_monad1)), ignore_attr = TRUE)
  expect_true(all(is.na(summ[["Monadic Coefficients 2"]][, "Std. Error"])))
})

test_that("methods that need the standard errors of monadic coefficients stop when there are none", {
  fit <- no_se_fit("uni")$fit
  why <- "not available for this model: mmsbm() returned no covariance matrix for them (it is NA), with a warning"
  expect_error(predict(fit, samples = 3), "Sampling regression coefficients (samples > 1) requires the standard errors of the monadic coefficients, which are",
               fixed = TRUE)
  expect_error(predict(fit, samples = 3), why, fixed = TRUE)
  expect_error(predict(fit, type = "mm", samples = 2), why, fixed = TRUE)
  expect_error(coef_delta(fit, "x"), "Standard errors of differences require the standard errors of the monadic coefficients, which are",
               fixed = TRUE)
  expect_error(coef_delta(fit, "x"), "Fitting with svi = FALSE to a tighter conv_tol usually gives them", fixed = TRUE)
  ## What does not use them works as for any model
  expect_length(predict(fit), nrow(fit$dyadic.data))
  expect_identical(dim(predict(fit, type = "mm")), dim(fit$MixedMembership))
  expect_length(simulate(fit, nsim = 2, seed = 1), 2)
  expect_type(covFX(fit, "x", 0.1), "list")

  ## In a bipartite model the message names the family, and the family that has standard
  ## errors can be used
  fit <- no_se_fit("bi")$fit
  expect_error(predict(fit, samples = 3), "requires the standard errors of the monadic coefficients of family 2, which are not available", fixed = TRUE)
  expect_error(coef_delta(fit, "x", family = 2), "require the standard errors of the monadic coefficients of family 2, which are not available",
               fixed = TRUE)
  delta <- coef_delta(fit, "x", family = 1)
  expect_true(all(is.finite(delta)))
})

test_that("hidden Markov states that hold next to no period are reported", {
  kappa <- rbind(c(1, 1, 0.99, 0), c(0, 0, 0.01, 1), c(1e-12, 0, 0, 1e-9))
  expect_warning(NetMix:::.warnEmptyStates(kappa),
                 "Hidden Markov state 3 holds next to no time period (expected number of periods in this state: 1e-09)", fixed = TRUE)
  expect_warning(NetMix:::.warnEmptyStates(kappa), "by their prior alone as that number goes to zero", fixed = TRUE)
  expect_warning(NetMix:::.warnEmptyStates(kappa[c(3, 1, 3), ]), "Hidden Markov states 1, 3 hold next to no time period")
  ## A state with a share of some periods is in use
  expect_warning(NetMix:::.warnEmptyStates(rbind(c(0.7, 0.6, 0.8), c(0.3, 0.4, 0.2))), NA)
  ## With a single period the states cannot be told apart, which mmsbm() reports itself
  expect_warning(NetMix:::.warnEmptyStates(matrix(c(1, 0), 2, 1)), NA)

  ## The coefficients of such a state have the covariance matrix of their prior
  inp <- vcov_beta_inputs(c(0, 0), c(-1, 1))
  inp$n.hmm <- 2
  inp$beta_coef <- array(c(inp$beta_coef, rep(0, 4)), c(2, 2, 2), dimnames = c(dimnames(inp$beta_coef)[1:2], list(NULL)))
  inp$mu.beta <- array(0, c(2, 2, 2))
  inp$var.beta <- array(5, c(2, 2, 2))
  inp$est_kappa <- matrix(c(1, 0), 2, 1)
  vc <- do.call(NetMix:::.vcovBeta, inp)
  expect_identical(rownames(vc)[5:8], sub("State 1", "State 2", rownames(vc)[1:4], fixed = TRUE))
  expect_equal(vc[5:8, 5:8], diag(5, 4), tolerance = 1e-8, ignore_attr = TRUE)
  expect_equal(vc[1:4, 1:4], do.call(NetMix:::.vcovBeta, vcov_beta_inputs(c(0, 0), c(-1, 1))), tolerance = 1e-8, ignore_attr = TRUE)
  ## but only when the state holds nothing: with a tenth of the period, which is also below
  ## the threshold of the warning, the data count and the variances are smaller
  inp$est_kappa <- matrix(c(0.9, 0.1), 2, 1)
  vc <- do.call(NetMix:::.vcovBeta, inp)
  expect_true(all(diag(vc)[5:8] < 0.9 * 5))
})

test_that("a covariance matrix that had to be made positive definite in some draws is reported", {
  ## The inverse of this Hessian has a negative eigenvalue
  hess <- matrix(c(2, 3, 3, 2), 2, 2)
  fixed <- NetMix:::.pdInverse(hess)
  expect_true(fixed$repaired)
  expect_true(all(eigen(as.matrix(fixed$vc), symmetric = TRUE, only.values = TRUE)$values > 0))
  proper <- NetMix:::.pdInverse(matrix(c(2, 1, 1, 2), 2, 2))
  expect_false(proper$repaired)
  expect_equal(as.matrix(proper$vc), solve(matrix(c(2, 1, 1, 2), 2, 2)), tolerance = 1e-10, ignore_attr = TRUE)

  expect_warning(NetMix:::.warnRepaired(list(fixed, proper, fixed), "the blockmodel and the dyadic coefficients"),
                 "The inverse Hessian of the blockmodel and the dyadic coefficients was not positive definite in 2 of the 3 draws")
  expect_warning(NetMix:::.warnRepaired(list(proper, proper), "the blockmodel and the dyadic coefficients"), NA)
})

test_that("the number of draws behind the matrices of the blockmodel and of the dyadic coefficients is a control", {
  fit <- do.call(mmsbm, test_call("bi_static", list(se_sim = 2)))
  expect_identical(dim(fit$vcov_monad1), c(4L, 4L))
  expect_identical(dim(fit$vcov_monad2), c(6L, 6L))
  expect_identical(dim(fit$vcov_blockmodel), c(6L, 6L))
  ## Estimates do not depend on it, nor do the matrices of the monadic coefficients
  expect_identical(fit$MonadCoef1, test_fit("bi_static")$MonadCoef1)
  expect_identical(fit$vcov_monad1, test_fit("bi_static")$vcov_monad1)
  expect_identical(fit$vcov_monad2, test_fit("bi_static")$vcov_monad2)
  expect_false(isTRUE(all.equal(fit$vcov_blockmodel, test_fit("bi_static")$vcov_blockmodel)))
})
