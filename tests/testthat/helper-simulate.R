## Networks simulated from the model in plain R, without any function of the package, so
## that tests of the package do not depend on its own simulate() method.
##
## A network has one family of nodes (one-mode) or two (bipartite: senders, then receivers).
## Every node has one numeric predictor, `x`, which drives its mixed-membership; every dyad
## has one numeric predictor, `z`. Edges are Bernoulli, or binomial when `trials` is given.

## Rows of a matrix of Dirichlet draws, one per row of the matrix of concentrations `alpha`
sim_dirichlet <- function(alpha){
  draws <- matrix(rgamma(length(alpha), shape = alpha), nrow(alpha), ncol(alpha))
  draws / rowSums(draws)
}

## Group (1, ..., K) drawn for each row of the matrix of probabilities `p`
sim_group <- function(p){
  u <- runif(nrow(p))
  1L + rowSums(u > t(apply(p, 1, cumsum))[, -ncol(p), drop = FALSE])
}

## Monadic data of one family of nodes: `n` nodes named with `prefix`, observed in every one of
## `times`, with their true mixed-memberships (columns pi1, pi2, ...). The predictor of a node
## is the same in all periods. Memberships are Dirichlet with concentrations
## conc * exp(intercepts[state, ] + slopes[state, ] * x), where `state` is the hidden Markov
## state of the period (a row of the two matrices of coefficients).
sim_nodes <- function(n, n_blocks, times, states, intercepts, slopes, prefix, conc = 0.3){
  dat <- data.frame(node = rep(sprintf("%s%02d", prefix, seq_len(n)), times = length(times)),
                    time = rep(times, each = n),
                    x = rep(rnorm(n), times = length(times)),
                    stringsAsFactors = FALSE)
  node_state <- rep(states, each = n)
  alpha <- conc * exp(intercepts[node_state, , drop = FALSE] + slopes[node_state, , drop = FALSE] * dat$x)
  pi_mat <- sim_dirichlet(alpha)
  colnames(pi_mat) <- paste0("pi", seq_len(n_blocks))
  cbind(dat, pi_mat)
}

## Default coefficients: a blockmodel (log-odds of a tie between groups) with ties within
## groups, at rates that tell the groups apart; no intercepts; and slopes that spread the
## nodes over the groups according to their predictor, the same in every hidden Markov state.
sim_block <- function(k1, k2 = k1){
  block <- matrix(-3, k1, k2)
  diag(block) <- seq(2.5, 0.5, length.out = min(k1, k2))
  block
}
sim_slopes <- function(n_states, n_blocks){
  matrix(rep(seq(2, -2, length.out = n_blocks), each = n_states), n_states, n_blocks)
}
sim_intercepts <- function(n_states, n_blocks){
  matrix(0, n_states, n_blocks)
}

## One-mode network. `block` holds the log-odds of a tie between groups (senders along rows);
## `states` the hidden Markov state of every period; `intercepts` and `slopes` the monadic
## coefficients (a row per state, a column per group). Returns the dyadic data, the monadic
## data and the true mixed-memberships (groups along rows, columns named "node@time").
sim_onemode <- function(n = 30, n_blocks = 2, times = 1, states = rep(1L, length(times)),
                        block = sim_block(n_blocks), intercepts = sim_intercepts(max(states), n_blocks),
                        slopes = sim_slopes(max(states), n_blocks), gamma = 0.5, directed = TRUE, seed = 1){
  set.seed(seed)
  monad <- sim_nodes(n, n_blocks, times, states, intercepts, slopes, "n")
  pi_cols <- paste0("pi", seq_len(n_blocks))
  dyad <- do.call(rbind, lapply(times, function(tt){
    nodes <- monad[monad$time == tt, ]
    pairs <- expand.grid(s = seq_len(n), r = seq_len(n))
    pairs <- pairs[if(directed) pairs$s != pairs$r else pairs$s < pairs$r, ]
    g <- sim_group(as.matrix(nodes[pairs$s, pi_cols]))
    h <- sim_group(as.matrix(nodes[pairs$r, pi_cols]))
    z <- rnorm(nrow(pairs))
    data.frame(sender = nodes$node[pairs$s], receiver = nodes$node[pairs$r], time = tt, z = z,
               y = rbinom(nrow(pairs), 1, plogis(block[cbind(g, h)] + gamma * z)),
               stringsAsFactors = FALSE)
  }))
  truth <- t(as.matrix(monad[, pi_cols]))
  dimnames(truth) <- list(NULL, paste(monad$node, monad$time, sep = "@"))
  list(dyad = dyad, monad = monad[, c("node", "time", "x")], truth = truth, block = block)
}

## Bipartite network of `n[1]` senders and `n[2]` receivers with `n_blocks[1]` and `n_blocks[2]`
## groups. With `trials`, edges are numbers of successes out of that many trials (column `trials`).
## `intercepts` and `slopes` are lists of two matrices (senders, receivers). Returns the dyadic
## data, a list of two monadic data sets and a list of two matrices of true mixed-memberships.
sim_bipartite <- function(n = c(20, 15), n_blocks = c(2, 2), times = 1, states = rep(1L, length(times)),
                          block = sim_block(n_blocks[1], n_blocks[2]),
                          intercepts = lapply(n_blocks, function(k)sim_intercepts(max(states), k)),
                          slopes = lapply(n_blocks, function(k)sim_slopes(max(states), k)),
                          gamma = 0.5, trials = NULL, seed = 1){
  set.seed(seed)
  monad <- lapply(1:2, function(f){
    sim_nodes(n[f], n_blocks[f], times, states, intercepts[[f]], slopes[[f]], c("s", "r")[f])
  })
  pi_cols <- lapply(n_blocks, function(k)paste0("pi", seq_len(k)))
  dyad <- do.call(rbind, lapply(times, function(tt){
    nodes <- lapply(monad, function(m)m[m$time == tt, ])
    pairs <- expand.grid(s = seq_len(n[1]), r = seq_len(n[2]))
    g <- sim_group(as.matrix(nodes[[1]][pairs$s, pi_cols[[1]]]))
    h <- sim_group(as.matrix(nodes[[2]][pairs$r, pi_cols[[2]]]))
    z <- rnorm(nrow(pairs))
    size <- if(is.null(trials)) 1L else rep_len(trials, nrow(pairs))
    res <- data.frame(sender = nodes[[1]]$node[pairs$s], receiver = nodes[[2]]$node[pairs$r], time = tt, z = z,
                      y = rbinom(nrow(pairs), size, plogis(block[cbind(g, h)] + gamma * z)),
                      stringsAsFactors = FALSE)
    if(!is.null(trials)){
      res$trials <- size
    }
    res
  }))
  truth <- lapply(1:2, function(f){
    mm <- t(as.matrix(monad[[f]][, pi_cols[[f]]]))
    dimnames(mm) <- list(NULL, paste(monad[[f]]$node, monad[[f]]$time, sep = "@"))
    mm
  })
  list(dyad = dyad, monad = lapply(monad, function(m)m[, c("node", "time", "x")]), truth = truth, block = block)
}

## Correlation between estimated and true mixed-memberships (groups along rows, nodes along
## columns matched by name), under the relabelling of the estimated groups that maximizes it.
mm_cor <- function(est, truth){
  est <- est[, colnames(truth), drop = FALSE]
  k <- nrow(truth)
  perms <- if(k == 1L) matrix(1L, 1, 1) else gtools::permutations(k, k)
  max(apply(perms, 1, function(p)stats::cor(c(est[p, ]), c(truth))))
}
