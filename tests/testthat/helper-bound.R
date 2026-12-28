## The lower bound that mmsbm() reports, recomputed in plain R from the elements of a fitted
## model. It is the variational bound of the log joint density of the data and the
## coefficients, with mixed memberships and transition probabilities integrated out and
## expected group counts in place of the counts:
##
##   expected log-likelihood of the edges
##   + entropy of the group indicators of senders and receivers
##   + Dirichlet-multinomial terms of every node, weighted by the state probabilities of its period
##   + log priors of the blockmodel and of the dyadic and monadic coefficients (without the
##     normalizing constants of the normal densities)
##   + terms of the hidden Markov chain.
##
## Written for the models of helper-fits.R: default priors, one numeric monadic predictor `x`
## per family of nodes, at most one numeric dyadic predictor `z`. `eta` is the concentration
## of the transition probabilities (control `eta`), whose default is the number of periods
## over the number of states when there are several states.

## Terms of the Markov chain, E[log p(S)] + entropy, by enumeration of every sequence of states:
##   log p(S) = -log M + sum_m [lgamma(M eta) - lgamma(M eta + U_m.)] + sum_mn [lgamma(eta + U_mn) - lgamma(eta)],
## with U_mn the number of transitions from state m to state n in the sequence.
bound_hmm <- function(kappa, eta){
  n_states <- nrow(kappa)
  n_times <- ncol(kappa)
  if(n_states < 2){
    return(0)
  }
  entropy <- -sum(ifelse(kappa > 0, kappa * log(kappa), 0))
  paths <- as.matrix(expand.grid(rep(list(seq_len(n_states)), n_times)))
  val <- 0
  for(i in seq_len(nrow(paths))){
    s <- paths[i, ]
    q <- prod(kappa[cbind(s, seq_len(n_times))])
    trans <- matrix(0, n_states, n_states)
    for(t in seq_len(n_times)[-1]){
      trans[s[t - 1], s[t]] <- trans[s[t - 1], s[t]] + 1
    }
    val <- val + q * (-log(n_states) +
                        sum(lgamma(n_states * eta) - lgamma(n_states * eta + rowSums(trans))) +
                        sum(lgamma(eta + trans) - lgamma(eta)))
  }
  val + entropy
}

## Center and scale that mmsbm() applies to a numeric predictor before estimation: priors
## are for the coefficients of the standardized predictors
bound_scale <- function(v){
  list(center = mean(v), scale = if(length(unique(v)) > 2) 2 * stats::sd(v) else 1)
}

lower_bound_r <- function(fit, eta = if(nrow(fit$Kappa) > 1) ncol(fit$Kappa) / nrow(fit$Kappa) else 1){
  bipartite <- isTRUE(fit$bipartite)
  dyad <- fit$dyadic.data
  y <- fit$Y
  trials <- if(is.null(fit$forms$trialsID)) rep(1, length(y)) else dyad[["(trialid)"]]
  block <- fit$BlockModel
  has_z <- length(fit$DyadCoef) > 0
  lin <- if(has_z) dyad$z * fit$DyadCoef[["z"]] else rep(0, length(y))

  ## Edges and group indicators
  loglik <- 0
  for(g in seq_len(nrow(block))){
    for(h in seq_len(ncol(block))){
      p <- stats::plogis(block[g, h] + lin)
      loglik <- loglik + sum(fit$SenderPhi[g, ] * fit$ReceiverPhi[h, ] *
                               (y * log(p) + (trials - y) * log1p(-p) + lchoose(trials, y)))
    }
  }
  xlogx <- function(p)ifelse(p > 0, p * log(p), 0)
  entropy <- -sum(xlogx(fit$SenderPhi)) - sum(xlogx(fit$ReceiverPhi))

  ## Priors of the blockmodel (mean 5 on its main diagonal and -5 off it, variance 5) and of
  ## the dyadic coefficient (mean 0, variance 5), on the scale of the standardized predictor.
  ## In an undirected network the two cells of a pair of groups are one parameter.
  block_std <- block
  prior <- 0
  if(has_z){
    sc <- bound_scale(dyad$z)
    block_std <- block + sc$center * fit$DyadCoef[["z"]]
    prior <- prior - 0.5 * (fit$DyadCoef[["z"]] * sc$scale)^2 / 5
  }
  mu_block <- matrix(-5, nrow(block), ncol(block))
  diag(mu_block) <- 5
  cells <- if(!bipartite && !fit$forms$directed) upper.tri(block, diag = TRUE) else matrix(TRUE, nrow(block), ncol(block))
  prior <- prior - sum(0.5 * (block_std - mu_block)[cells]^2 / 5)

  ## Nodes of every family, and priors of their coefficients (mean 0, variance 5)
  node <- 0
  for(f in seq_len(if(bipartite) 2 else 1)){
    sfx <- if(bipartite) f else ""
    monad <- if(bipartite) fit$monadic.data[[f]] else fit$monadic.data
    beta <- fit[[paste0("MonadCoef", sfx)]]
    counts <- fit[[paste0("CountMatrix", sfx)]]
    n_dyads <- c(fit[[paste0("TotNodes", sfx)]])
    period <- match(as.character(monad[["(tid)"]]), colnames(fit$Kappa))
    sc <- bound_scale(monad$x)
    for(m in seq_len(nrow(fit$Kappa))){
      alpha <- exp(cbind(1, monad$x) %*% beta[, , m])
      per_node <- rowSums(lgamma(alpha + counts) - lgamma(alpha)) +
        lgamma(rowSums(alpha)) - lgamma(rowSums(alpha) + n_dyads)
      node <- node + sum(per_node * fit$Kappa[m, period])
      beta_std <- rbind(beta["(Intercept)", , m] + sc$center * beta["x", , m], beta["x", , m] * sc$scale)
      prior <- prior - sum(0.5 * beta_std^2 / 5)
    }
  }
  loglik + entropy + node + prior + bound_hmm(fit$Kappa, eta)
}
