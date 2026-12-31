## ---------------------------------------------------------------------------------------------
## Sandwich and profile covariance matrices of the coefficients (vcov(type = "sandwich"),
## vcov(type = "profile"))
## ---------------------------------------------------------------------------------------------
## The estimates of mmsbm() solve two sets of equations. E-step: the probabilities of the group
## indicators of every dyad are a fixed point of their update, given the coefficients. M-step:
## the scores of the monadic coefficients (the gradient of their objective, a sum over nodes
## given the counts of each node, the sums of the probabilities of its indicators) and those
## of the blockmodel and the dyadic coefficients (a sum over dyads given the probabilities)
## are zero. All of it is defined for the coefficients of the standardized predictors, where
## the priors live. With
##   A  the derivative of the M-step scores with respect to the coefficients while the E-step
##      stays solved, and
##   V  the sum over dyads of the outer product of the score of each dyad (blockmodel and
##      dyadic coefficients) plus the sum over nodes of the outer product of the score of each
##      node (monadic coefficients), with no block between the two sets,
## the "profile" matrix is the inverse of minus A, made symmetric, and the "sandwich" matrix
## is A^-1 V A^-T. Both are then expressed on the scale of the coefficients that are returned.
## The probabilities of the hidden Markov states are held at their estimates throughout: how
## they respond to the coefficients is left out, which matters when they are not near zero or
## one (they are updated only in models with several states and several periods).

## digamma(a + c) - digamma(a) and trigamma(a + c) - trigamma(a) for c >= 0. From 1e6 on (the
## threshold of the estimation routine), where the plain differences lose digits to
## cancellation, the leading terms of the asymptotic series of the two functions are used
## instead.
.digammaDiff <- function(a, c){
  res <- digamma(a + c) - digamma(a)
  big <- which(a >= 1e6)
  if(length(big) > 0L){
    a <- a[big]
    b <- a + c[big]
    res[big] <- log1p(c[big] / a) + 0.5 * c[big] / (a * b) + c[big] * (a + b) / (12 * a^2 * b^2)
  }
  res
}
.trigammaDiff <- function(a, c){
  res <- trigamma(a + c) - trigamma(a)
  big <- which(a >= 1e6)
  if(length(big) > 0L){
    a <- a[big]
    b <- a + c[big]
    res[big] <- -c[big] / (a * b) - c[big] * (a + b) / (2 * a^2 * b^2) -
      c[big] * (a^2 + a * b + b^2) / (6 * a^3 * b^3)
  }
  res
}

## The standardization of .scaleVars(), for a design matrix `A` that is already built
## (intercept first): predictors are centered, and those with more than two distinct values
## divided by twice their standard deviation; centers and scales are returned as attributes.
.scaleDesign <- function(A, keep_const = TRUE){
  which_cont <- which(apply(A, 2, function(a)length(unique(a))>2))
  A_sd <- rep(1, ncol(A))
  A_sd[which_cont] <- apply(A[,which_cont, drop = FALSE], 2, sd)*2
  A <- scale(A, TRUE, A_sd)
  constx <- which(colnames(A)=="(Intercept)")
  if(keep_const){
    A[,constx] <- 1
    attr(A, "scaled:scale") <- c(1, attr(A, "scaled:scale")[-constx])
    attr(A, "scaled:center") <- c(0, attr(A, "scaled:center")[-constx])
  } else {
    attr_tmp <- list(attr(A, "scaled:center")[-constx],
                     attr(A, "scaled:scale")[-constx])
    A <- A[,-constx, drop = FALSE]
    attr(A, "scaled:center") <- attr_tmp[[1]]
    attr(A, "scaled:scale") <- attr_tmp[[2]]
  }
  return(A)
}

## What the matrices are computed from, rebuilt from a fitted object: data, designs of the
## standardized predictors, priors, the coefficients of the standardized predictors (`par`)
## and the linear map from them to the coefficients that are returned (`map`). Parameters are
## ordered as `par`: monadic coefficients (family; state; group; predictor), blockmodel (in
## column-major order, groups of senders along rows; for undirected networks the elements on
## and below the main diagonal), dyadic coefficients. `index` gives the positions of each set
## under the names used by vcov(), and `names` the names of the parameters of each set.
.sandwichModel <- function(object){
  n_fam <- .nfam(object)
  fams <- seq_len(n_fam)
  rf <- .rfam(object)
  ctrl <- object$control
  n_state <- nrow(object$Kappa)
  K <- vapply(fams, function(f)ncol(.fam(object, "MonadCoef", f)), 1L)

  ## Dyads
  dyad <- .predDyad(object)
  Z <- .scaleDesign(dyad$X, FALSE)
  z_mean <- attr(Z, "scaled:center")
  z_sd <- attr(Z, "scaled:scale")
  n_pred <- ncol(Z)
  Z <- matrix(Z, nrow(Z), n_pred)
  if(any(!is.finite(Z)) || any(apply(Z, 2, function(z)all(z == z[1])))){
    stop("A dyadic predictor takes a single value, or values that are not finite: its coefficient is not an estimate, ",
         "and these covariance matrices are not computed.")
  }
  y <- as.numeric(object$Y)
  trials <- if(is.null(dyad$trials)) rep(1, length(y)) else as.numeric(dyad$trials)
  node_id <- object$NodeIndex
  storage.mode(node_id) <- "integer"
  period_dyad <- as.integer(object$forms$t_id_d)

  ## Nodes of each family. A node is observed in one period: that of its dyads.
  X <- lapply(fams, function(f).scaleDesign(.predMonad(object, f)$X))
  x_mean <- lapply(X, attr, "scaled:center")
  x_sd <- lapply(X, attr, "scaled:scale")
  X <- lapply(X, function(x)matrix(x, nrow(x), ncol(x)))
  n_node <- vapply(X, nrow, 1L)
  n_coef <- vapply(X, ncol, 1L)
  role_of <- lapply(fams, function(f)which(c(1L, rf) == f))
  period_node <- lapply(fams, function(f){
    res <- integer(n_node[f])
    for(role in role_of[[f]]){
      res[node_id[, role] + 1L] <- period_dyad
    }
    res
  })
  kappa <- lapply(fams, function(f)matrix(object$Kappa[, period_node[[f]] + 1L], n_state, n_node[f]))
  tot_nodes <- lapply(fams, function(f){
    Reduce("+", lapply(role_of[[f]], function(role)tabulate(node_id[, role] + 1L, n_node[f])))
  })
  node_est <- lapply(fams, function(f){
    res <- rep(1L, n_node[f])
    res[ctrl$fixed_mm[[f]]] <- 0L
    res
  })

  ## Blockmodel parameter of every cell, and their priors
  directed <- isTRUE(object$forms$directed) || (n_fam > 1L)
  par_ind <- matrix(seq_len(K[1] * K[rf]), K[1], K[rf])
  if(!directed){
    par_ind[] <- 0L
    par_ind[lower.tri(par_ind, TRUE)] <- seq_len(K[1] * (K[1] + 1L) / 2L)
    par_ind <- pmax(par_ind, t(par_ind))
  }
  n_block <- max(par_ind)
  first_cell <- match(seq_len(n_block), c(par_ind))
  on_diag <- (row(par_ind) == col(par_ind))[first_cell]
  mu_block <- ifelse(on_diag, ctrl$mu_block[1], ctrl$mu_block[2])
  var_block <- ifelse(on_diag, ctrl$var_block[1], ctrl$var_block[2])

  ## Coefficients of the standardized predictors, and the map back from them: the
  ## inverse and the Jacobian of what mmsbm() applies to its estimates
  beta <- lapply(fams, function(f){
    b <- unclass(.fam(object, "MonadCoef", f))
    res <- array(b, c(n_coef[f], K[f], n_state))
    for(m in seq_len(n_state)){
      b_m <- matrix(b[,,m], n_coef[f], K[f])
      res[,,m] <- b_m * x_sd[[f]]
      res[1,,m] <- b_m[1,] + colSums(b_m[-1,,drop = FALSE] * x_mean[[f]][-1])
    }
    res
  })
  gamma <- unname(c(object$DyadCoef)) * z_sd
  block <- unname(object$BlockModel) + sum(z_mean * unname(c(object$DyadCoef)))

  n_beta <- n_coef * K * n_state
  off_beta <- c(0L, cumsum(n_beta))[fams]
  n_par <- sum(n_beta) + n_block + n_pred
  index <- c(lapply(fams, function(f)off_beta[f] + seq_len(n_beta[f])),
             list(sum(n_beta) + n_block + seq_len(n_pred), sum(n_beta) + seq_len(n_block)))
  names(index) <- c(names(.famList(object, "MonadCoef")), "DyadCoef", "BlockModel")
  map <- diag(n_par)
  for(f in fams){
    jac <- diag(1 / x_sd[[f]], n_coef[f])
    jac[1, -1] <- -x_mean[[f]][-1] / x_sd[[f]][-1]
    map[index[[f]], index[[f]]] <- kronecker(diag(K[f] * n_state), jac)
  }
  if(n_pred > 0L){
    map[index$DyadCoef, index$DyadCoef] <- diag(1 / z_sd, n_pred)
    map[index$BlockModel, index$DyadCoef] <- rep(-z_mean / z_sd, each = n_block)
  }

  ## Names of the parameters, as in the matrices that mmsbm() stores
  par_names <- lapply(fams, function(f){
    coefs <- .fam(object, "MonadCoef", f)
    paste(rep(paste("State", seq_len(n_state)), each = n_coef[f] * K[f]),
          rep(colnames(coefs), each = n_coef[f], times = n_state),
          rep(rownames(coefs), times = K[f] * n_state),
          sep = ":")
  })
  bm_names <- outer(rownames(object$BlockModel), colnames(object$BlockModel), paste, sep = ":")
  par_names <- c(par_names, list(names(object$DyadCoef), bm_names[first_cell]))
  names(par_names) <- names(index)

  list(n_fam = n_fam, rf = rf, K = K, n_state = n_state, n_node = n_node, n_coef = n_coef,
       y = y, trials = trials, Z = Z, node_id = node_id, X = X, kappa = kappa, tot_nodes = tot_nodes,
       node_est = node_est, par_ind = par_ind, n_block = n_block, first_cell = first_cell,
       mu_beta = ctrl$mu_beta, var_beta = ctrl$var_beta, mu_gamma = c(ctrl$mu_gamma), var_gamma = c(ctrl$var_gamma),
       mu_block = mu_block, var_block = var_block,
       beta = beta, block = block, gamma = gamma,
       par = c(unlist(lapply(beta, c)), block[first_cell], gamma),
       n_par = n_par, index = index, map = map, names = par_names)
}

## Covariance matrices of the estimates of a fitted model from the equations that they solve.
## Returns a list with `A` and `V` (see the top of this file), the two matrices for the
## coefficients of the standardized predictors (`profile_std`, `sandwich_std`) and for the
## coefficients as they are returned (`profile`, `sandwich`), the model behind them (`model`,
## see .sandwichModel(); its element `index` locates each set of parameters), and
## `diagnostics`: the largest M-step score at the solution of the E-step (`score`), the largest
## violation of the equations of the E-step by the probabilities of the fitted object
## (`estep_before`) and after the E-step was run to convergence at the estimates
## (`estep_after`), the number of sweeps that took (`sweeps`), the largest difference between
## `A` and its transpose over the largest element of `A` (`asymmetry`), and the largest change
## of a coefficient of the standardized predictors that one Newton step toward the solution of
## the M-step equations would make, in units of the larger of its sandwich and profile standard
## errors (`newton_step`): how far the estimates are from solving the equations, against their
## sampling variation.
## (The larger of the two, so that a coefficient held by its prior, whose sandwich standard
## error is next to zero, is measured against its profile standard error.)
##
## The E-step is first run at the estimates, from the probabilities of the fitted object, until
## no probability changes by more than `tol` in a sweep (at most `max_sweeps` sweeps): the
## probabilities that mmsbm() returns are those of the E-step before its last M-step.
## `check = FALSE` skips the checks of what kind of fit this is: it computes for stochastic
## fits and says nothing about fits that did not converge or whose estimates are not close to
## solving the equations, for use in studies.
.vcovSandwich <- function(object, check = TRUE, tol = 1e-10, max_sweeps = 5000L){
  if(is.null(object$control)){
    stop("The fitted object does not hold the priors and the controls that these covariance matrices are ",
         "computed from (its element control): it was fitted with a version of the package that did not store them. ",
         "Fit the model again.")
  }
  lacking <- setdiff(c("svi", "mu_beta", "var_beta", "mu_gamma", "var_gamma", "mu_block", "var_block", "fixed_mm"),
                     names(object$control))
  if(length(lacking) > 0L){
    stop("The element control of the fitted object lacks ", paste(lacking, collapse = ", "), ", which these covariance ",
         "matrices are computed from. Fit the model again.")
  }
  converged <- isTRUE(as.logical(object$converged))
  if(check){
    ## (full batch only if svi is recorded as FALSE, or as a value that as.logical() reads as FALSE)
    if(!identical(as.logical(object$control$svi), FALSE)){
      stop("These covariance matrices are not defined for stochastic fits (svi = TRUE, the default for unipartite ",
           "networks): the equations that they differentiate need not hold at the estimates of such a fit. ",
           "Fit the model with svi = FALSE.")
    }
    if(!converged){
      warning("The model did not converge, so the equations that these covariance matrices differentiate ",
              "need not hold at its estimates: the matrices should not be used.", call. = FALSE)
    }
  }
  mod <- .sandwichModel(object)
  fams <- seq_len(mod$n_fam)
  n_state <- mod$n_state
  ## (the state probabilities are updated only when there are several states and periods)
  if((n_state > 1L) && (ncol(object$Kappa) > 1L) && (max(object$Kappa * (1 - object$Kappa)) > 1e-3)){
    unsure <- colnames(object$Kappa)[apply(object$Kappa * (1 - object$Kappa), 2, max) > 1e-3]
    warning("These covariance matrices hold the probabilities of the hidden Markov states at their estimates (Kappa), and ",
            "leave out how they respond to the coefficients. In this model they are not all close to zero or one (period",
            if(length(unsure) > 1) "s", " ", paste(unsure, collapse = ", "), "), so what is left out need not be small.",
            call. = FALSE)
  }
  ## (a state without periods, by the measure of the warning that mmsbm() gives about them)
  in_state <- rowSums(object$Kappa)
  if((ncol(object$Kappa) > 1L) && any(in_state < 0.5)){
    empty <- which(in_state < 0.5)
    warning("Hidden Markov state", if(length(empty) > 1) "s", " ", paste(empty, collapse = ", "),
            if(length(empty) > 1) " hold" else " holds", " next to no time period (expected number of periods in ",
            if(length(empty) > 1) "these states: " else "this state: ", paste(signif(in_state[empty], 2), collapse = ", "),
            "). The monadic coefficients of such a state are informed by little data, and by their prior alone as that ",
            "number goes to zero: their variances of type \"sandwich\" then go to zero, and those of type \"profile\" ",
            "to the variances that the prior implies.", call. = FALSE)
  }

  ## Dirichlet parameters of every node (nodes x groups, by state), and the E-step at the
  ## estimates from the probabilities of the fitted object
  alpha <- lapply(fams, function(f){
    lapply(seq_len(n_state), function(m)exp(mod$X[[f]] %*% matrix(mod$beta[[f]][,,m], mod$n_coef[f], mod$K[f])))
  })
  alpha_t <- lapply(fams, function(f){
    array(unlist(lapply(alpha[[f]], t)), c(mod$K[f], mod$n_node[f], n_state))
  })
  lin_dyad <- c(mod$Z %*% mod$gamma)
  estep <- .estepSweeps(unname(object$SenderPhi), unname(object$ReceiverPhi), mod$y, mod$trials, lin_dyad,
                        mod$block, mod$node_id, alpha_t, mod$kappa, mod$node_est, tol, max_sweeps)
  if(estep$change > tol){
    warning("The E-step did not converge at the estimates in ", max_sweeps, " sweeps (a probability still changed by ",
            signif(estep$change, 2), " in the last one): the covariance matrices are computed at probabilities that do ",
            "not solve it.", call. = FALSE)
  }

  ## Sums over dyads
  dy <- .sandwichDyads(estep$send_phi, estep$rec_phi, mod$y, mod$trials, lin_dyad, t(mod$Z), mod$block,
                       mod$par_ind - 1L, mod$node_id, alpha_t, mod$kappa, mod$node_est, lapply(mod$X, t))

  ## Sums over nodes: scores of the monadic coefficients (`score_node`, a row per node), their
  ## derivative with respect to the coefficients at fixed counts, and with respect to the counts
  n_par <- mod$n_par
  n_slot <- sum(mod$n_node * mod$K)
  off_slot <- c(0L, cumsum(mod$n_node * mod$K))[fams]
  score <- numeric(n_par)
  A <- matrix(0, n_par, n_par)
  V <- matrix(0, n_par, n_par)
  d_count <- matrix(0, n_par, n_slot)
  for(f in fams){
    X <- mod$X[[f]]
    n_coef <- mod$n_coef[f]
    counts <- t(estep$counts[[f]])
    tot <- mod$tot_nodes[[f]]
    score_node <- matrix(0, mod$n_node[f], length(mod$index[[f]]))
    for(m in seq_len(n_state)){
      al <- alpha[[f]][[m]]
      al_sum <- rowSums(al)
      w <- mod$kappa[[f]][m, ]
      dig <- .digammaDiff(al, counts) - .digammaDiff(al_sum, tot)
      own <- al * dig + al^2 * .trigammaDiff(al, counts)
      cross <- -.trigammaDiff(al_sum, tot)
      for(g in seq_len(mod$K[f])){
        cols <- ((m - 1L) * mod$K[f] + g - 1L) * n_coef + seq_len(n_coef)
        score_node[, cols] <- X * (w * al[, g] * dig[, g])
        slots <- off_slot[f] + (seq_len(mod$n_node[f]) - 1L) * mod$K[f] + g
        d_count[cbind(rep(mod$index[[f]][cols], each = mod$n_node[f]), rep(slots, n_coef))] <-
          X * (w * al[, g] * trigamma(al[, g] + counts[, g]))
        for(g2 in seq_len(mod$K[f])){
          cols2 <- ((m - 1L) * mod$K[f] + g2 - 1L) * n_coef + seq_len(n_coef)
          A[mod$index[[f]][cols], mod$index[[f]][cols2]] <-
            crossprod(X * (w * (al[, g] * al[, g2] * cross + (g == g2) * own[, g])), X)
        }
      }
    }
    score[mod$index[[f]]] <- colSums(score_node) - (c(mod$beta[[f]]) - c(mod$mu_beta[[f]])) / c(mod$var_beta[[f]])
    diag(A)[mod$index[[f]]] <- diag(A)[mod$index[[f]]] - 1 / c(mod$var_beta[[f]])
    V[mod$index[[f]], mod$index[[f]]] <- crossprod(score_node)
  }

  ## Blockmodel and dyadic coefficients, and the terms of A that come from the E-step
  theta <- c(mod$index$BlockModel, mod$index$DyadCoef)
  prior_mean <- c(mod$mu_block, mod$mu_gamma)
  prior_var <- c(mod$var_block, mod$var_gamma)
  score[theta] <- dy$score - (mod$par[theta] - prior_mean) / prior_var
  A[theta, theta] <- dy$Hth - diag(1 / prior_var, length(theta))
  A[theta, ] <- A[theta, ] + dy$H2
  V[theta, theta] <- dy$Vth
  d_count[theta, ] <- dy$L
  if(!all(is.finite(dy$IMc)) || !all(is.finite(dy$G)) || !all(is.finite(A)) || !all(is.finite(d_count))){
    stop("The derivatives of the equations of the estimates are not finite at the estimates: ",
         "the covariance matrices cannot be computed.")
  }
  ## (the response of the counts to the coefficients: the solution of the count system)
  count_resp <- tryCatch(solve(dy$IMc, dy$G), error = function(e)NULL)
  if(is.null(count_resp)){
    stop("The equations of the E-step cannot be solved for the response of its solution to the coefficients at the ",
         "estimates (their derivative is singular): the covariance matrices cannot be computed.")
  }
  A <- A + d_count %*% count_resp

  A_inv <- tryCatch(solve(A), error = function(e)NULL)
  if(is.null(A_inv)){
    stop("The derivative of the equations of the estimates is singular at the estimates: the covariance matrices ",
         "cannot be computed.")
  }
  profile_std <- -(A_inv + t(A_inv)) / 2
  sandwich_std <- A_inv %*% V %*% t(A_inv)
  sandwich_std <- (sandwich_std + t(sandwich_std)) / 2
  to_returned <- function(vc){
    res <- mod$map %*% vc %*% t(mod$map)
    (res + t(res)) / 2
  }
  se <- sqrt(pmax(diag(sandwich_std), diag(profile_std), 0))
  newton_step <- abs(c(A_inv %*% score))[se > 0] / se[se > 0]
  newton_step <- if(length(newton_step) > 0L) max(newton_step) else 0
  if(check && converged && (newton_step > .newton_step_max)){
    warning("The estimates are not close to solving the equations that these covariance matrices differentiate: one Newton ",
            "step toward their solution would move a coefficient of the standardized predictors by ", signif(newton_step, 2),
            " times its standard error (a warning is given above ", .newton_step_max, "). The matrices can be far from those ",
            "at the solution. Fit the model with a smaller conv_tol.", call. = FALSE)
  }
  list(A = A, V = V,
       profile_std = profile_std, sandwich_std = sandwich_std,
       profile = to_returned(profile_std), sandwich = to_returned(sandwich_std),
       model = mod,
       diagnostics = c(score = max(abs(score)), estep_before = estep$resid_before, estep_after = dy$resid,
                       sweeps = estep$sweeps, asymmetry = max(abs(A - t(A))) / max(abs(A)),
                       newton_step = newton_step))
}

## The largest Newton step (see `newton_step` above) of a fit that reported convergence about
## which vcov() says nothing. A judgement: in fits of small simulated networks, nearly all
## fits with conv_tol = 1e-5 (the tolerance of the simulations in which the standard errors
## were studied) had a smaller step, and nearly all fits with the default conv_tol a larger
## one (see the Details of ?vcov.mmsbm).
.newton_step_max <- 0.05

## Is the symmetric matrix `vc` not positive definite (or not finite)?
.notPosDef <- function(vc){
  !all(is.finite(vc)) || (min(eigen(vc, symmetric = TRUE, only.values = TRUE)$values) <= 0)
}

## The matrix `vc` of all parameters (a result of .vcovSandwich()) as vcov() returns its
## matrices: one per set of parameters, named as the matrices that mmsbm() stores. The model
## has no matrix for a set without parameters (no dyadic predictors).
.splitVcov <- function(vc, mod){
  res <- lapply(names(mod$index), function(set){
    ind <- mod$index[[set]]
    if(length(ind) == 0L){
      return(NULL)
    }
    block <- vc[ind, ind, drop = FALSE]
    dimnames(block) <- list(mod$names[[set]], mod$names[[set]])
    block
  })
  names(res) <- names(mod$index)
  res
}
