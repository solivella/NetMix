## Covariance matrices from the equations that the estimates solve:
## vcov(type = "sandwich") and vcov(type = "profile")

## A model of the tests rebuilt in plain R from the data it was fitted to (formulas y ~ z and
## ~ x), without the functions that compute the matrices. Predictors are standardized as the
## model does (centered, divided by twice their standard deviation) and the coefficients are
## those of the standardized predictors, on which the priors are defined: mean 0 and variance
## 5 for regression coefficients, means 5 (pairs of groups with the same number) and -5 and
## variance 5 for the blockmodel, unless `priors` says otherwise (mu_block, var_block,
## var_beta, var_gamma). `fixed` names nodes whose memberships were held fixed.
##
## Parameters are ordered: monadic coefficients (family; hidden state; group; intercept, x),
## blockmodel (column-major, groups of senders along rows; undirected: on and below the main
## diagonal), dyadic coefficient. `map` is the derivative of the coefficients that mmsbm()
## returns with respect to them.
equations_model <- function(fit, dat, priors = list(), fixed = character()){
  pr <- list(mu_block = c(5, -5), var_block = c(5, 5), var_beta = 5, var_gamma = 5)
  pr[names(priors)] <- priors
  n_fam <- if(fit$bipartite) 2L else 1L
  monad <- if(fit$bipartite) dat$monad else list(dat$monad)
  field <- function(what, f)if(fit$bipartite) fit[[paste0(what, f)]] else fit[[what]]
  static <- ncol(fit$Kappa) == 1L
  label <- function(node, time)paste(node, if(static) 1 else time, sep = "@")
  period <- function(time)if(static) rep(1L, length(time)) else match(as.character(time), colnames(fit$Kappa))
  n_state <- nrow(fit$Kappa)
  nodes <- lapply(seq_len(n_fam), function(f){
    rows <- match(colnames(field("MixedMembership", f)), label(monad[[f]]$node, monad[[f]]$time))
    x <- monad[[f]]$x[rows]
    list(x = cbind(1, (x - mean(x)) / (2 * sd(x))), center = mean(x), scale = 2 * sd(x),
         period = period(monad[[f]]$time[rows]), est = !(colnames(field("MixedMembership", f)) %in% fixed),
         K = ncol(field("MonadCoef", f)))
  })
  send <- match(label(dat$dyad$sender, dat$dyad$time), colnames(field("MixedMembership", 1)))
  rec <- match(label(dat$dyad$receiver, dat$dyad$time), colnames(field("MixedMembership", n_fam)))
  for(f in seq_len(n_fam)){
    nodes[[f]]$dyads <- (if(f == 1L) tabulate(send, nrow(nodes[[f]]$x)) else 0) +
      (if(f == n_fam) tabulate(rec, nrow(nodes[[f]]$x)) else 0)
  }
  z <- (dat$dyad$z - mean(dat$dyad$z)) / (2 * sd(dat$dyad$z))
  Ks <- nodes[[1]]$K
  Kr <- nodes[[n_fam]]$K
  cell_par <- matrix(seq_len(Ks * Kr), Ks, Kr)
  if(!fit$forms$directed){
    cell_par[] <- 0L
    cell_par[lower.tri(cell_par, TRUE)] <- seq_len(Ks * (Ks + 1) / 2)
    cell_par <- pmax(cell_par, t(cell_par))
  }
  n_block <- max(cell_par)
  first <- match(seq_len(n_block), cell_par)

  ## Coefficients of the standardized predictors, and the map back
  par <- numeric(0)
  map <- matrix(0, 0, 0)
  for(f in seq_len(n_fam)){
    b <- field("MonadCoef", f)
    jac <- rbind(c(1, -nodes[[f]]$center / nodes[[f]]$scale), c(0, 1 / nodes[[f]]$scale))
    for(m in seq_len(n_state)){
      for(g in seq_len(nodes[[f]]$K)){
        par <- c(par, b[1, g, m] + nodes[[f]]$center * b[2, g, m], b[2, g, m] * nodes[[f]]$scale)
        map <- rbind(cbind(map, matrix(0, nrow(map), 2)), cbind(matrix(0, 2, ncol(map)), jac))
      }
    }
  }
  n_beta <- length(par)
  par <- c(par, (unname(fit$BlockModel) + mean(dat$dyad$z) * fit$DyadCoef)[first], unname(fit$DyadCoef) * 2 * sd(dat$dyad$z))
  map <- rbind(cbind(map, matrix(0, n_beta, n_block + 1)),
               cbind(matrix(0, n_block, n_beta), diag(n_block), -mean(dat$dyad$z) / (2 * sd(dat$dyad$z))),
               c(rep(0, n_beta + n_block), 1 / (2 * sd(dat$dyad$z))))
  on_diag <- (row(cell_par) == col(cell_par))[first]
  list(nodes = nodes, send = send, rec = rec, z = z, y = dat$dyad$y,
       trials = if(is.null(dat$dyad$trials)) rep(1, nrow(dat$dyad)) else dat$dyad$trials,
       period = period(dat$dyad$time), kappa = unname(fit$Kappa), n_state = n_state, Ks = Ks, Kr = Kr,
       cell_par = cell_par, n_block = n_block, n_beta = n_beta, par = par, map = map,
       mu_block = ifelse(on_diag, pr$mu_block[1], pr$mu_block[2]), var_block = ifelse(on_diag, pr$var_block[1], pr$var_block[2]),
       var_beta = pr$var_beta, var_gamma = pr$var_gamma)
}

## Dirichlet parameters of the nodes of every family at coefficients `par`: nodes by groups by states
equations_alpha <- function(mod, par){
  off <- 0
  lapply(mod$nodes, function(nd){
    beta <- array(par[off + seq_len(2 * nd$K * mod$n_state)], c(2, nd$K, mod$n_state))
    off <<- off + length(beta)
    array(apply(beta, 3, function(b)exp(nd$x %*% b)), c(nrow(nd$x), nd$K, mod$n_state))
  })
}

## Linear predictor of every dyad (rows) and cell of the blockmodel (columns, column-major)
equations_eta <- function(mod, par){
  block <- par[mod$n_beta + mod$cell_par]
  outer(mod$z * par[length(par)], block, "+")
}

## Counts of every node: the sum of the probabilities of its group indicators
equations_counts <- function(mod, phi, om){
  n_fam <- length(mod$nodes)
  res <- lapply(mod$nodes, function(nd)matrix(0, nrow(nd$x), nd$K))
  for(d in seq_along(mod$y)){
    res[[1]][mod$send[d], ] <- res[[1]][mod$send[d], ] + phi[, d]
    res[[n_fam]][mod$rec[d], ] <- res[[n_fam]][mod$rec[d], ] + om[, d]
  }
  res
}

## Scores of the M-step at coefficients `par` and probabilities `phi` (senders) and `om`
## (receivers) of the group indicators, each a column per dyad: one row per node and monadic
## coefficient of its family (`node`), one row per dyad and blockmodel parameter or dyadic
## coefficient (`dyad`), without the priors; and their sums with the priors (`total`).
equations_scores <- function(mod, par, phi, om){
  alpha <- equations_alpha(mod, par)
  counts <- equations_counts(mod, phi, om)
  node <- lapply(seq_along(mod$nodes), function(f){
    nd <- mod$nodes[[f]]
    do.call(cbind, lapply(seq_len(mod$n_state), function(m){
      a <- matrix(alpha[[f]][, , m], nrow(nd$x), nd$K)
      term <- digamma(rowSums(a)) - digamma(rowSums(a) + nd$dyads) + digamma(a + counts[[f]]) - digamma(a)
      do.call(cbind, lapply(seq_len(nd$K), function(g)nd$x * (mod$kappa[m, nd$period] * a[, g] * term[, g])))
    }))
  })
  resid <- mod$y - mod$trials * plogis(equations_eta(mod, par))
  weight <- t(phi)[, c(row(mod$cell_par)), drop = FALSE] * t(om)[, c(col(mod$cell_par)), drop = FALSE] * resid
  dyad <- cbind(vapply(seq_len(mod$n_block), function(k)rowSums(weight[, c(mod$cell_par) == k, drop = FALSE]), numeric(length(mod$y))),
                mod$z * rowSums(weight))
  theta <- mod$n_beta + seq_len(mod$n_block + 1)
  prior <- c(-par[seq_len(mod$n_beta)] / mod$var_beta, -(par[theta] - c(mod$mu_block, 0)) / c(mod$var_block, mod$var_gamma))
  list(node = node, dyad = dyad, total = c(unlist(lapply(node, colSums)), colSums(dyad)) + prior)
}

## One sweep of the E-step over the dyads, sender first, written out:
##   phi[g] prop. to exp(sum_m kappa[m] log(alpha[g, m] + count[g] - phi[g]) + sum_h om[h] loglik[g, h])
## and the same for the receiver; nodes with fixed memberships are skipped
equations_sweep <- function(mod, par, phi, om){
  alpha <- equations_alpha(mod, par)
  eta <- equations_eta(mod, par)
  loglik <- mod$y * eta - mod$trials * log1p(exp(eta))
  counts <- equations_counts(mod, phi, om)
  n_fam <- length(mod$nodes)
  for(d in seq_along(mod$y)){
    ll <- matrix(loglik[d, ], mod$Ks, mod$Kr)
    kap <- mod$kappa[, mod$period[d]]
    p <- mod$send[d]
    if(mod$nodes[[1]]$est[p]){
      a <- matrix(alpha[[1]][p, , ], mod$Ks, mod$n_state)
      new <- exp(c(log(a + counts[[1]][p, ] - phi[, d]) %*% kap) + c(ll %*% om[, d]))
      new <- new / sum(new)
      counts[[1]][p, ] <- counts[[1]][p, ] - phi[, d] + new
      phi[, d] <- new
    }
    p <- mod$rec[d]
    if(mod$nodes[[n_fam]]$est[p]){
      a <- matrix(alpha[[n_fam]][p, , ], mod$Kr, mod$n_state)
      new <- exp(c(log(a + counts[[n_fam]][p, ] - om[, d]) %*% kap) + c(phi[, d] %*% ll))
      new <- new / sum(new)
      counts[[n_fam]][p, ] <- counts[[n_fam]][p, ] - om[, d] + new
      om[, d] <- new
    }
  }
  list(phi = phi, om = om)
}

## The E-step by the compiled sweeps of the package, from inputs built here
equations_estep <- function(mod, par, phi, om, tol = 1e-13, max_sweeps = 100000L){
  alpha <- lapply(equations_alpha(mod, par), aperm, c(2, 1, 3))
  res <- NetMix:::.estepSweeps(phi, om, mod$y, mod$trials, mod$z * par[length(par)],
                               matrix(par[mod$n_beta + mod$cell_par], mod$Ks, mod$Kr), cbind(mod$send, mod$rec) - 1L, alpha,
                               lapply(mod$nodes, function(nd)matrix(mod$kappa[, nd$period], mod$n_state)),
                               lapply(mod$nodes, function(nd)as.integer(nd$est)), tol, max_sweeps)
  list(phi = res$send_phi, om = res$rec_phi, sweeps = res$sweeps)
}

## The two matrices by brute force: A by central differences of the M-step scores, with the
## E-step run to convergence at every shifted vector of coefficients from its solution at the
## estimates; V from the scores of every node and dyad
equations_vcov <- function(mod, phi, om, step = 1e-4){
  at <- equations_estep(mod, mod$par, phi, om)
  A <- vapply(seq_along(mod$par), function(j){
    shift <- replace(numeric(length(mod$par)), j, step)
    up <- equations_estep(mod, mod$par + shift, at$phi, at$om)
    down <- equations_estep(mod, mod$par - shift, at$phi, at$om)
    (equations_scores(mod, mod$par + shift, up$phi, up$om)$total -
        equations_scores(mod, mod$par - shift, down$phi, down$om)$total) / (2 * step)
  }, numeric(length(mod$par)))
  scores <- equations_scores(mod, mod$par, at$phi, at$om)
  V <- matrix(0, length(mod$par), length(mod$par))
  off <- 0
  for(node in scores$node){
    V[off + seq_len(ncol(node)), off + seq_len(ncol(node))] <- crossprod(node)
    off <- off + ncol(node)
  }
  V[off + seq_len(ncol(scores$dyad)), off + seq_len(ncol(scores$dyad))] <- crossprod(scores$dyad)
  A_inv <- solve(A)
  list(A = A, V = V,
       profile = mod$map %*% (-(A_inv + t(A_inv)) / 2) %*% t(mod$map),
       sandwich = mod$map %*% A_inv %*% V %*% t(A_inv) %*% t(mod$map))
}

## vcov() of one type as one matrix of all parameters, in the order of equations_model()
## (its blocks between sets of parameters are zero here: vcov() does not return them)
joint_vcov <- function(fit, type){
  sets <- vcov(fit, type = type)
  sets <- sets[c(grep("MonadCoef", names(sets), value = TRUE), "BlockModel", "DyadCoef")]
  as.matrix(Matrix::bdiag(lapply(sets, unname)))
}
same_blocks <- function(reference, joint){
  reference[joint == 0] <- 0
  reference
}

## Runs `expr` without the warnings that vcov() raises about the probabilities of the hidden
## Markov states, about a model that did not converge and about estimates that are not close
## to solving the equations: whether the small models of the tests have such probabilities
## near zero or one, whether they converge (which can depend on rounding, and so on the
## platform) and how closely (most are fitted with the default tolerance), is not what the
## tests that use this are about
without_fit_warnings <- function(expr){
  withCallingHandlers(expr, warning = function(w){
    if(grepl("probabilities of the hidden Markov states", conditionMessage(w), fixed = TRUE) ||
       grepl("The model did not converge", conditionMessage(w), fixed = TRUE) ||
       grepl("The estimates are not close to solving the equations", conditionMessage(w), fixed = TRUE)){
      invokeRestart("muffleWarning")
    }
  })
}

## The warnings that `expr` raises, as character strings
warnings_of <- function(expr){
  seen <- character(0)
  withCallingHandlers(expr, warning = function(w){
    seen <<- c(seen, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  seen
}

test_that("the sandwich and profile matrices equal a brute-force computation from the estimating equations", {
  for(name in all_fits){
    fit <- test_fit(name)
    mod <- equations_model(fit, test_data(name))
    brute <- equations_vcov(mod, unname(fit$SenderPhi), unname(fit$ReceiverPhi))
    res <- without_fit_warnings(NetMix:::.vcovSandwich(fit, check = FALSE, tol = 1e-13, max_sweeps = 100000L))
    ## The same coefficients of the standardized predictors, and the same map back
    expect_equal(res$model$par, mod$par, tolerance = 1e-12, info = name)
    expect_equal(res$model$map, mod$map, tolerance = 1e-12, info = name)
    ## The derivative of the M-step scores along the solution of the E-step (the differences
    ## are good to about seven digits), and the sum of squared scores
    expect_lt(max(abs(res$A - brute$A)) / max(abs(brute$A)), 1e-5)
    expect_equal(res$V, brute$V, tolerance = 1e-10, info = name)
    ## The two matrices for the coefficients of the standardized predictors: the inverse of
    ## minus A, made symmetric, and the sandwich; those for the estimates are their images
    A_inv <- solve(res$A)
    expect_equal(res$profile_std, -(A_inv + t(A_inv)) / 2, tolerance = 1e-12, info = name)
    expect_identical(res$profile_std, t(res$profile_std), info = name)
    expect_equal(res$sandwich_std, A_inv %*% res$V %*% t(A_inv), tolerance = 1e-12, info = name)
    expect_equal(res$profile, mod$map %*% res$profile_std %*% t(mod$map), tolerance = 1e-12, info = name)
    expect_equal(res$sandwich, mod$map %*% res$sandwich_std %*% t(mod$map), tolerance = 1e-12, info = name)
    ## The matrices that vcov() returns are their blocks, on the scale of the estimates
    for(type in c("profile", "sandwich")){
      joint <- without_fit_warnings(joint_vcov(fit, type))
      expect_equal(joint, same_blocks(brute[[type]], joint), tolerance = 1e-4, info = paste(name, type))
      expect_equal(same_blocks(res[[type]], joint), joint, tolerance = 1e-6, info = paste(name, type))
    }
  }
})

test_that("the E-step behind the matrices is that of the estimation, and solves its equations", {
  for(name in c("uni_static", "bi_binomial", "uni_dynamic")){
    fit <- test_fit(name)
    mod <- equations_model(fit, test_data(name))
    phi <- unname(fit$SenderPhi)
    om <- unname(fit$ReceiverPhi)
    ## Two compiled sweeps are two sweeps written out in R
    twice <- equations_estep(mod, mod$par, phi, om, tol = -1, max_sweeps = 2L)
    written <- equations_sweep(mod, mod$par, phi, om)
    written <- equations_sweep(mod, mod$par, written$phi, written$om)
    expect_equal(twice$phi, written$phi, tolerance = 1e-12, info = name)
    expect_equal(twice$om, written$om, tolerance = 1e-12, info = name)
    ## At convergence another sweep changes nothing, and the diagnostics say so
    solved <- equations_estep(mod, mod$par, phi, om)
    again <- equations_sweep(mod, mod$par, solved$phi, solved$om)
    expect_lt(max(abs(again$phi - solved$phi), abs(again$om - solved$om)), 1e-11)
    diagnostics <- without_fit_warnings(NetMix:::.vcovSandwich(fit, check = FALSE, tol = 1e-13, max_sweeps = 100000L))$diagnostics
    expect_named(diagnostics, c("score", "estep_before", "estep_after", "sweeps", "asymmetry", "newton_step"))
    expect_lt(diagnostics[["estep_after"]], 1e-11)
    expect_gt(diagnostics[["estep_before"]], diagnostics[["estep_after"]])
    expect_equal(diagnostics[["sweeps"]], solved$sweeps, info = name)
    expect_equal(diagnostics[["score"]], max(abs(equations_scores(mod, mod$par, solved$phi, solved$om)$total)),
                 tolerance = 1e-8, info = name)
  }

  ## The estimation routine itself, made to run its E-step alone: no step of the optimizers,
  ## three iterations, from the memberships and coefficients of a fit. The compiled sweeps
  ## give the same probabilities from the same start. (With several hidden states the routine
  ## also updates their probabilities, which the sweeps hold fixed: one state here.)
  for(name in c("uni_undirected", "bi_binomial")){
    fit <- test_fit(name)
    mod <- equations_model(fit, test_data(name))
    n_fam <- length(mod$nodes)
    mm <- if(fit$bipartite) list(fit$MixedMembership1, fit$MixedMembership2) else list(fit$MixedMembership)
    beta <- lapply(seq_len(n_fam), function(f){
      array(mod$par[(if(f == 1L) 0 else 2 * mod$Ks) + seq_len(2 * mod$nodes[[f]]$K)], c(2, mod$nodes[[f]]$K, 1))
    })
    block <- matrix(mod$par[mod$n_beta + mod$cell_par], mod$Ks, mod$Kr)
    estep_only <- do.call(mmsbm, test_call(name, control = list(
      opt_iter = 0, conv_tol = -1, vi_iter = 3, hessian = FALSE,
      mm_init_t = if(fit$bipartite) mm else mm[[1]], beta_init = if(fit$bipartite) beta else beta[[1]],
      b_init_t = t(block), gamma_init = mod$par[length(mod$par)]))) |> without_convergence_warning()
    sweeps <- equations_estep(mod, mod$par, unname(mm[[1]])[, mod$send], unname(mm[[n_fam]])[, mod$rec],
                              tol = -1, max_sweeps = 3L)
    expect_equal(unname(estep_only$BlockModel), unname(fit$BlockModel), tolerance = 1e-12, info = name)
    expect_equal(unname(estep_only$SenderPhi), sweeps$phi, tolerance = 1e-12, info = name)
    expect_equal(unname(estep_only$ReceiverPhi), sweeps$om, tolerance = 1e-12, info = name)
  }

  ## Positions that are not those of a node or of a blockmodel parameter stop the compiled
  ## functions
  fit <- test_fit("uni_static")
  mod <- equations_model(fit, test_data("uni_static"))
  sweeps_at <- function(node_pos){
    NetMix:::.estepSweeps(unname(fit$SenderPhi), unname(fit$ReceiverPhi), mod$y, mod$trials, mod$z * mod$par[length(mod$par)],
                          matrix(mod$par[mod$n_beta + mod$cell_par], mod$Ks, mod$Kr), node_pos,
                          lapply(equations_alpha(mod, mod$par), aperm, c(2, 1, 3)),
                          list(matrix(mod$kappa[, mod$nodes[[1]]$period], mod$n_state)), list(as.integer(mod$nodes[[1]]$est)), 1e-10, 2L)
  }
  expect_named(sweeps_at(cbind(mod$send, mod$rec) - 1L),
               c("send_phi", "rec_phi", "counts", "sweeps", "change", "resid_before", "resid_after"))
  expect_error(sweeps_at(cbind(mod$send, mod$rec) - 2L), "must not be negative")
  expect_error(sweeps_at(cbind(mod$send, mod$rec)), "not in its node family")
})

test_that("priors and nodes with fixed memberships are those of the estimation", {
  d <- sim_onemode(n = 14, seed = 31)
  fixed <- paste0(d$monad$node[1:3], "@1")
  mm_fixed <- cbind(c(0.9, 0.1), c(0.2, 0.8), c(0.5, 0.5))
  colnames(mm_fixed) <- fixed
  priors <- list(mu_block = c(1, -2), var_block = c(3, 8), var_beta = 2, var_gamma = 0.5)
  fit <- mmsbm(y ~ z, ~ x, senderID = "sender", receiverID = "receiver", nodeID = "node",
               data.dyad = d$dyad, data.monad = d$monad, n.blocks = 2,
               mmsbm.control = c(list(seed = 2, svi = FALSE, hessian = FALSE, fixed_mm = fixed, mm_init_t = mm_fixed), priors)) |>
    without_convergence_warning()
  ## What the fitted object keeps of the estimation
  expect_named(fit$control, c("svi", "mu_beta", "var_beta", "mu_gamma", "var_gamma", "mu_block", "var_block", "fixed_mm"))
  expect_false(fit$control$svi)
  expect_identical(fit$control$fixed_mm, list(1:3))
  expect_identical(dim(fit$control$var_beta[[1]]), c(2L, 2L, 1L))
  expect_true(all(fit$control$var_beta[[1]] == 2))
  expect_identical(c(fit$control$mu_block, fit$control$var_block, unname(fit$control$var_gamma)), c(1, -2, 3, 8, 0.5))
  expect_identical(test_fit("uni_static")$control$fixed_mm, list(integer(0)))
  expect_identical(lengths(test_fit("bi_static")$control$fixed_mm), c(0L, 0L))

  ## The indicators of missing values that the model adds keep their own prior variance (one)
  ## when a variance is given for the predictors
  d_miss <- d
  d_miss$monad$x[2] <- NA
  d_miss$dyad$z[5] <- NA
  miss <- mmsbm(y ~ z, ~ x, senderID = "sender", receiverID = "receiver", nodeID = "node",
                data.dyad = d_miss$dyad, data.monad = d_miss$monad, n.blocks = 2,
                mmsbm.control = list(seed = 2, svi = FALSE, hessian = FALSE, var_beta = 2, var_gamma = 0.5)) |>
    without_convergence_warning()
  expect_equal(miss$control$var_beta[[1]][, 1, 1], c("(Intercept)" = 2, x = 2, x_missing = 1))
  expect_equal(c(miss$control$var_gamma), c(z = 0.5, z_missing = 1))
  expect_identical(rownames(without_fit_warnings(vcov(miss, type = "sandwich"))$DyadCoef), c("z", "z_missing"))
  
  mod <- equations_model(fit, d, priors, fixed)
  brute <- equations_vcov(mod, unname(fit$SenderPhi), unname(fit$ReceiverPhi))
  res <- NetMix:::.vcovSandwich(fit, check = FALSE, tol = 1e-13, max_sweeps = 100000L)
  expect_lt(max(abs(res$A - brute$A)) / max(abs(brute$A)), 1e-5)
  expect_equal(res$V, brute$V, tolerance = 1e-10)
  expect_equal(res$sandwich, brute$sandwich, tolerance = 1e-4)
  ## With the default priors, or all nodes taken as estimated, the reference is another matrix
  for(other in list(equations_model(fit, d, list(), fixed), equations_model(fit, d, priors))){
    expect_gt(max(abs(res$A - equations_vcov(other, unname(fit$SenderPhi), unname(fit$ReceiverPhi))$A)) / max(abs(res$A)), 1e-3)
  }
})

test_that("the matrices have the names, the order and the scale of the stored ones", {
  for(name in all_fits){
    fit <- test_fit(name)
    stored <- vcov(fit)
    for(type in c("sandwich", "profile")){
      computed <- without_fit_warnings(vcov(fit, type = type))
      expect_named(computed, names(stored), info = name)
      expect_identical(lapply(computed, dimnames), lapply(stored, dimnames), info = name)
      for(set in names(stored)){
        expect_identical(without_fit_warnings(vcov(fit, set, type = type)), computed[[set]], info = name)
        expect_equal(computed[[set]], t(computed[[set]]), tolerance = 1e-12, info = name)
        expect_true(all(diag(computed[[set]]) > 0), info = paste(name, type, set))
      }
    }
  }
  ## A model without dyadic predictors has no matrix for them, as in the stored ones
  args <- test_call("uni_static", control = list(hessian = FALSE))
  args$formula.dyad <- y ~ 1
  no_dyadic <- do.call(mmsbm, args) |> without_convergence_warning()
  expect_null(without_fit_warnings(vcov(no_dyadic, type = "sandwich"))$DyadCoef)
  expect_named(without_fit_warnings(vcov(no_dyadic, type = "profile")), c("MonadCoef", "DyadCoef", "BlockModel"))

  ## The same data with the monadic predictor in other units and the dyadic predictor in
  ## other units and shifted: the same model, with covariances rescaled accordingly. The
  ## shift moves the blockmodel by the shift times the dyadic coefficient.
  args <- test_call("uni_static", control = list(hessian = FALSE, conv_tol = 1e-6, vi_iter = 5000))
  fit <- do.call(mmsbm, args) |> without_convergence_warning()
  args$data.monad$x <- args$data.monad$x / 100
  args$data.dyad$z <- args$data.dyad$z * 10 + 3
  rescaled <- do.call(mmsbm, args) |> without_convergence_warning()
  for(type in c("sandwich", "profile")){
    vc <- without_fit_warnings(vcov(fit, type = type))
    vc_rescaled <- without_fit_warnings(vcov(rescaled, type = type))
    units <- rep(c(1, 100), 2)
    expect_equal(vc_rescaled$MonadCoef, vc$MonadCoef * tcrossprod(units), tolerance = 1e-4, info = type)
    expect_equal(vc_rescaled$DyadCoef, vc$DyadCoef / 100, tolerance = 1e-4, info = type)
    ## (blockmodel and dyadic coefficient are parameters 5 to 9 of the joint matrix)
    block_dyad <- NetMix:::.vcovSandwich(fit, check = FALSE)[[type]][5:9, 5:9]
    shift <- cbind(diag(4), -0.3)
    expect_equal(unname(vc_rescaled$BlockModel), shift %*% block_dyad %*% t(shift), tolerance = 1e-4, info = type)
  }
})

test_that("the stored matrices are returned as before, and do not depend on hessian for the other types", {
  for(name in all_fits){
    fit <- test_fit(name)
    expect_identical(vcov(fit, type = "default"), vcov(fit), info = name)
    expect_identical(vcov(fit, "BlockModel", "default"), fit$vcov_blockmodel, info = name)
  }
  expect_error(vcov(test_fit("uni_static"), type = "robust"), "'arg' should be one of")
  expect_error(vcov(test_fit("uni_static"), "Blockmodel", type = "sandwich"), "'param' must be one of")
  ## The matrices computed from the fitted object need none of the stored ones
  with_stored <- test_fit("bi_static")
  without <- do.call(mmsbm, test_call("bi_static", control = list(hessian = FALSE))) |> without_convergence_warning()
  expect_null(vcov(without)$BlockModel)
  for(type in c("sandwich", "profile")){
    expect_equal(without_fit_warnings(vcov(without, type = type)), without_fit_warnings(vcov(with_stored, type = type)),
                 tolerance = 1e-10, info = type)
  }
})

test_that("stochastic fits are refused, and fits that did not converge or lack the controls say so", {
  stochastic <- suppressWarnings(do.call(mmsbm, test_call("uni_static", control = list(svi = TRUE, vi_iter = 5, hessian = FALSE))))
  expect_true(stochastic$control$svi)
  for(type in c("sandwich", "profile")){
    expect_error(vcov(stochastic, type = type), "not defined for stochastic fits (svi = TRUE", fixed = TRUE)
  }
  expect_null(vcov(stochastic)$BlockModel)
  ## (the set asked for is checked first)
  expect_error(vcov(stochastic, "Blockmodel", type = "sandwich"), "'param' must be one of")
  ## A number given for svi makes a stochastic fit too: it is recorded and refused as one
  by_number <- suppressWarnings(do.call(mmsbm, test_call("uni_static", control = list(svi = 1, vi_iter = 5, hessian = FALSE))))
  expect_identical(by_number$BlockModel, stochastic$BlockModel)
  expect_identical(by_number$control$svi, TRUE)
  expect_error(vcov(by_number, type = "sandwich"), "not defined for stochastic fits (svi = TRUE", fixed = TRUE)
  expect_identical(test_fit("uni_static")$control$svi, FALSE)
  for(svi in list(1, 2L, NA, NULL)){
    altered <- test_fit("uni_static")
    altered$control["svi"] <- list(svi)
    expect_error(vcov(altered, type = "profile"), "not defined for stochastic fits (svi = TRUE", fixed = TRUE)
  }

  stopped <- suppressWarnings(do.call(mmsbm, test_call("uni_static", control = list(vi_iter = 3, conv_tol = 1e-12, hessian = FALSE))))
  expect_equal(as.logical(stopped$converged), FALSE)
  expect_warning(vc <- vcov(stopped, type = "sandwich"), "The model did not converge", fixed = TRUE)
  expect_true(all(diag(vc$BlockModel) > 0))
  ## The function that does the work computes for both without a word when told not to check
  expect_warning(NetMix:::.vcovSandwich(stopped, check = FALSE), NA)
  expect_warning(res <- NetMix:::.vcovSandwich(stochastic, check = FALSE), NA)
  expect_named(res, c("A", "V", "profile_std", "sandwich_std", "profile", "sandwich", "model", "diagnostics"))

  earlier <- test_fit("uni_static")
  earlier$control <- NULL
  expect_error(vcov(earlier, type = "sandwich"), "did not store them. Fit the model again", fixed = TRUE)
  expect_identical(vcov(earlier), vcov(test_fit("uni_static")))
  partial <- test_fit("uni_static")
  partial$control[c("var_beta", "mu_block")] <- NULL
  expect_error(vcov(partial, type = "sandwich"), "lacks var_beta, mu_block, which", fixed = TRUE)

  ## A dyadic predictor without variation has a coefficient that is not an estimate (mmsbm()
  ## says so, and stops if it is to compute standard errors itself)
  args <- test_call("uni_static", control = list(hessian = FALSE))
  args$data.dyad$flat <- 2
  args$formula.dyad <- y ~ z + flat
  flat <- suppressWarnings(do.call(mmsbm, args))
  expect_error(vcov(flat, type = "sandwich"), "A dyadic predictor takes a single value", fixed = TRUE)
  
  ## An E-step that is stopped before it converges is reported
  expect_warning(NetMix:::.vcovSandwich(test_fit("uni_static"), check = FALSE, max_sweeps = 1L),
                 "The E-step did not converge at the estimates in 1 sweeps")
})

test_that("estimates that are not close to solving the equations are reported", {
  ## Fitted with the default tolerance: a Newton step toward the solution of the M-step
  ## equations would move a coefficient of the standardized predictors by more than a
  ## twentieth of its standard error
  loose <- test_fit("uni_static")
  expect_true(as.logical(loose$converged))
  expect_gt(NetMix:::.vcovSandwich(loose, check = FALSE)$diagnostics[["newton_step"]], 0.1)
  for(type in c("sandwich", "profile")){
    expect_warning(vcov(loose, type = type), "The estimates are not close to solving the equations", fixed = TRUE)
  }
  expect_warning(NetMix:::.vcovSandwich(loose, check = FALSE), NA)
  ## A model fitted to a small tolerance: nothing is said
  tight <- do.call(mmsbm, test_call("bi_binomial", control = list(hessian = FALSE, conv_tol = 1e-6, vi_iter = 30000)))
  expect_true(as.logical(tight$converged))
  expect_lt(NetMix:::.vcovSandwich(tight)$diagnostics[["newton_step"]], 0.01)
  for(type in c("sandwich", "profile")){
    expect_warning(vcov(tight, type = type), NA)
  }
  ## A fit that did not converge is told that, and no more
  stopped <- suppressWarnings(do.call(mmsbm, test_call("uni_static", control = list(vi_iter = 3, conv_tol = 1e-12, hessian = FALSE))))
  expect_match(warnings_of(vcov(stopped, type = "sandwich")), "The model did not converge", fixed = TRUE)

  ## The step is measured in the larger of the two standard errors of a coefficient of the
  ## standardized predictors. With the blockmodel (coefficients 5 to 8) moved to where every
  ## tie has probability zero or one, its sandwich variances are zero and the step is counted
  ## in profile standard errors.
  held <- loose
  held$BlockModel[] <- c(800, -800, -800, 800)
  cases <- list(list(loose, "uni_static"), list(held, "uni_static"), list(tight, "bi_binomial"), list(test_fit("uni_dynamic"), "uni_dynamic"))
  for(case in cases){
    fit <- case[[1]]
    mod <- equations_model(fit, test_data(case[[2]]))
    res <- without_fit_warnings(NetMix:::.vcovSandwich(fit, check = FALSE, tol = 1e-13, max_sweeps = 100000L))
    at <- equations_estep(mod, mod$par, unname(fit$SenderPhi), unname(fit$ReceiverPhi))
    step <- abs(solve(res$A, equations_scores(mod, mod$par, at$phi, at$om)$total))
    expect_equal(res$diagnostics[["newton_step"]], max(step / sqrt(pmax(diag(res$sandwich_std), diag(res$profile_std)))),
                 tolerance = 1e-6, info = case[[2]])
  }
  res <- NetMix:::.vcovSandwich(held, check = FALSE)
  expect_equal(unname(diag(res$sandwich_std)[5:8]), rep(0, 4), tolerance = 1e-12)
  expect_true(all(diag(res$profile_std)[5:8] > 1))
  expect_gt(res$diagnostics[["newton_step"]], 100)
})

test_that("a profile matrix that is not positive definite is reported", {
  ## Three iterations into the estimation the estimates are far from solving the equations,
  ## and the inverse of minus the derivative of the M-step gradients has negative variances
  stopped <- suppressWarnings(do.call(mmsbm, test_call("uni_undirected", control = list(vi_iter = 3, conv_tol = 1e-12, hessian = FALSE))))
  res <- NetMix:::.vcovSandwich(stopped, check = FALSE)
  expect_true(NetMix:::.notPosDef(res$profile_std))
  expect_false(NetMix:::.notPosDef(res$sandwich_std))
  n_bad <- sum(diag(res$profile) <= 0)
  expect_gt(n_bad, 1)
  seen <- warnings_of(vc <- vcov(stopped, type = "profile"))
  expect_length(seen, 2)
  expect_match(seen[1], "The model did not converge", fixed = TRUE)
  expect_match(seen[2], paste0("is not positive definite (", n_bad, " of its 8 variances are not positive): it is not a covariance matrix"),
               fixed = TRUE)
  expect_identical(vc, NetMix:::.splitVcov(res$profile, res$model))
  expect_false(any(grepl("positive definite", warnings_of(vcov(stopped, type = "sandwich")))))
  ## A fit that reports convergence gets it as well
  stopped$converged <- TRUE
  expect_true(any(grepl("is not positive definite", warnings_of(vcov(stopped, type = "profile")), fixed = TRUE)))
  expect_false(any(grepl("positive definite", warnings_of(vcov(stopped, type = "sandwich")))))
  ## Not positive definite without a negative variance, and matrices that are not finite
  expect_true(NetMix:::.notPosDef(matrix(c(1, 2, 2, 1), 2)))
  expect_true(NetMix:::.notPosDef(matrix(c(1, NaN, NaN, 1), 2)))
  expect_true(NetMix:::.notPosDef(matrix(0, 2, 2)))
  expect_false(NetMix:::.notPosDef(diag(2)))

  ## The donations of the package's data with the default controls (a full-batch fit that
  ## reports convergence): the warning is given exactly when the matrix calls for it
  data("elite_bipartite", package = "NetMix", envir = environment())
  elite <- mmsbm(Donated ~ 1, senderID = "Elite", receiverID = "Campaign", data.dyad = elite_bipartite, bipartite = TRUE,
                 n.blocks = c(2, 2), mmsbm.control = list(seed = 123, hessian = FALSE)) |> without_convergence_warning()
  not_pd <- NetMix:::.notPosDef(NetMix:::.vcovSandwich(elite, check = FALSE)$profile_std)
  expect_identical(any(grepl("is not positive definite", warnings_of(vcov(elite, type = "profile")), fixed = TRUE)), not_pd)

  ## A matrix without negative variances that is not positive definite is reported too
  skip_if(utils::packageVersion("testthat") < "3.2.0", "needs local_mocked_bindings()")
  compute <- NetMix:::.vcovSandwich
  local_mocked_bindings(.vcovSandwich = function(...){
    res <- compute(...)
    res$profile_std[] <- 1
    res
  }, .package = "NetMix")
  fit <- test_fit("uni_static")
  expect_match(warnings_of(without_fit_warnings(vcov(fit, type = "profile"))),
               "of all coefficients is not positive definite: it is not a covariance matrix", fixed = TRUE)
  expect_warning(without_fit_warnings(vcov(fit, type = "sandwich")), NA)
})

test_that("a count system that cannot be solved stops the computation", {
  skip_if(utils::packageVersion("testthat") < "3.2.0", "needs local_mocked_bindings()")
  sums <- NetMix:::.sandwichDyads
  local_mocked_bindings(.sandwichDyads = function(...){
    res <- sums(...)
    res$IMc[] <- 0
    res
  }, .package = "NetMix")
  expect_error(NetMix:::.vcovSandwich(test_fit("uni_static"), check = FALSE),
               "The equations of the E-step cannot be solved for the response of its solution", fixed = TRUE)
})

test_that("hidden Markov state probabilities that are not near zero or one are reported", {
  fit <- test_fit("uni_dynamic")
  sure <- fit
  sure$Kappa[] <- rbind(c(1, 1, 0, 0), c(0, 0, 1, 1))
  expect_warning(vc <- NetMix:::.vcovSandwich(sure, check = FALSE)$sandwich, NA)
  unsure <- sure
  unsure$Kappa[, 2] <- c(0.7, 0.3)
  expect_warning(vc_unsure <- NetMix:::.vcovSandwich(unsure, check = FALSE)$sandwich,
                 "not all close to zero or one (period 2002)", fixed = TRUE)
  ## The probabilities enter the matrices as weights of the states
  expect_gt(max(abs(diag(vc_unsure) / diag(vc) - 1)), 1e-3)
  ## A single period has several states only in name: nothing is updated, and nothing said
  args <- test_call("uni_static", control = list(hessian = FALSE))
  args$n.hmmstates <- 2
  one_period <- suppressWarnings(do.call(mmsbm, args))
  expect_equal(unname(one_period$Kappa[, 1]), c(0.5, 0.5))
  expect_warning(NetMix:::.vcovSandwich(one_period, check = FALSE), NA)

  ## A state that holds no period: its monadic coefficients (5 to 8 of the 8 of this model)
  ## have no sampling variance of type "sandwich", and the function says so
  empty <- sure
  empty$Kappa[] <- rbind(rep(1, 4), rep(0, 4))
  expect_warning(res <- NetMix:::.vcovSandwich(empty, check = FALSE),
                 "Hidden Markov state 2 holds next to no time period (expected number of periods in this state: 0)", fixed = TRUE)
  expect_equal(diag(res$sandwich_std)[5:8], rep(0, 4), tolerance = 1e-12)
  expect_true(all(diag(res$sandwich_std)[1:4] > 1e-4))
  expect_equal(diag(res$profile_std)[5:8], rep(5, 4), tolerance = 1e-8)
})

test_that("coefficients that the data do not inform have no sampling variance of type sandwich", {
  ## A family of nodes with a single group
  args <- test_call("bi_static", control = list(hessian = FALSE))
  args$n.blocks <- c(1, 2)
  fit <- do.call(mmsbm, args) |> without_convergence_warning()
  expect_equal(c(fit$MonadCoef1), c(0, 0), tolerance = 1e-8)
  vc <- without_fit_warnings(vcov(fit, type = "sandwich"))
  expect_equal(unname(diag(vc$MonadCoef1)), c(0, 0), tolerance = 1e-12)
  expect_true(all(diag(vc$MonadCoef2) > 0))
  expect_true(all(diag(without_fit_warnings(vcov(fit, type = "profile"))$MonadCoef1) > 0))

  ## A monadic predictor that takes a single value
  args <- test_call("uni_static", control = list(hessian = FALSE))
  args$data.monad$flat <- 3
  args$formula.monad <- ~ x + flat
  fit <- do.call(mmsbm, args) |> without_convergence_warning()
  ## (its coefficients go to the prior mean, slowly: this fit has the default tolerance)
  expect_lt(max(abs(fit$MonadCoef["flat", , 1])), 0.05)
  vc <- without_fit_warnings(vcov(fit, type = "sandwich"))$MonadCoef
  flat <- grep(":flat$", rownames(vc))
  expect_identical(flat, c(3L, 6L))
  expect_equal(unname(diag(vc)[flat]), c(0, 0), tolerance = 1e-12)
  expect_true(all(diag(vc)[-flat] > 0))
  expect_true(all(diag(without_fit_warnings(vcov(fit, type = "profile"))$MonadCoef)[flat] > 1))
})

test_that("the standardization of a design matrix is that of the model frames", {
  d <- test_data("uni_static")$dyad
  d$binary <- as.numeric(d$z > 0)
  mf <- model.frame(y ~ z + binary + I(z^2), d)
  for(keep in c(TRUE, FALSE)){
    expect_identical(NetMix:::.scaleDesign(model.matrix(terms(mf), mf), keep), NetMix:::.scaleVars(mf, keep))
  }
})
