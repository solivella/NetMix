## Initial values for the mixed-membership vectors and the monadic coefficients.
##
## .initPi() is the only entry point used by mmsbm(); it returns one matrix of initial
## memberships per node family (blocks along rows, node-periods along columns, columns
## named "node@time"). Columns follow the sociomatrices, not the order nodes are stored in:
## they are to be matched to nodes by name. The strategy depends on the model:
##   one-mode networks             -> .initPiUnipartite()  spectral / k-means / collapsed Gibbs
##   two-mode networks, one period -> .initPiCocluster()   spectral co-clustering
##   two-mode networks, T periods  -> .initPiRefit()       static fits per period, with block
##                                                         labels matched over time

#' @rdname auxfuns
.initPi <- function(soc_mats,
                    dyads,
                    edges,
                    nodes_pp,
                    dyads_pp,
                    n.blocks, periods, directed, ctrl,
                    bipartite = FALSE, fit_period = NULL){
  if(!bipartite){
    list(.initPiUnipartite(soc_mats, dyads, edges, nodes_pp, dyads_pp,
                           n.blocks, periods, directed, ctrl))
  } else if(periods == 1){
    .initPiCocluster(soc_mats[[1]], n.blocks, ctrl$mu_block)
  } else {
    .initPiRefit(periods, ctrl, fit_period)
  }
}

## Sociomatrix with binary ties, for the initializer that is made for them (collapsed Gibbs
## sampler): other edge values (e.g. the proportions of successes of binomial
## outcomes) are split at their mean.
.binaryTies <- function(soc_mat){
  if(any(soc_mat != 0 & soc_mat != 1)){
    soc_mat <- (soc_mat > mean(soc_mat)) * 1
  }
  return(soc_mat)
}

## One-mode networks: cluster the nodes of every period (spectral clustering with degree
## correction, k-means on the normalized sociomatrix, or lda's collapsed Gibbs sampler),
## approximate each period's blockmodel and use it to give blocks the same labels in all periods.
.initPiUnipartite <- function(soc_mats, dyads, edges, nodes_pp, dyads_pp,
                              n.blocks, periods, directed, ctrl){
  if(n.blocks[1] == 1L){
    ## Nothing to cluster: every node is in the only block
    nodes <- unlist(lapply(soc_mats, colnames))
    return(matrix(1, 1, length(nodes), dimnames = list(1, nodes)))
  }
  temp_res <- vector("list", periods)
  for(i in 1:periods){
    mn <- ncol(soc_mats[[i]])
    if(mn <= n.blocks[1]){
      ## Nothing to cluster in a period with no more nodes than blocks: one node per block
      MixedMembership <- t(.transf(diag(n.blocks[1])[seq_len(mn), , drop = FALSE]))
      dimnames(MixedMembership) <- list(1:n.blocks[1], colnames(soc_mats[[i]]))
    } else if(!ctrl$init_gibbs) {
      if(directed){
        D_o <- 1/sqrt(.rowSums(soc_mats[[i]], mn, mn) + 1)
        D_i <- 1/sqrt(.colSums(soc_mats[[i]], mn, mn) + 1)
        C_o <- t(D_o * soc_mats[[i]])
        C_i <- t(D_i * t(soc_mats[[i]]))
        U <- t(C_o * D_i) %*% C_o +
          t(C_i * D_o) %*% C_i
      } else {
        D <- 1/sqrt(.rowSums(soc_mats[[i]], mn, mn) + 1)
        U <- t(D * soc_mats[[i]]) * D
      }
      if(ctrl$spectral) {
        n_elem <- n.blocks[1] + 1
        eig <- eigen(U)
        sel_val <- order(abs(eig$values), decreasing = TRUE)[1:n_elem]
        eta <- eig$vectors[,sel_val] %*% diag(eig$values[sel_val])
        target <- eta[,2:n_elem] / (eta[,1] + 1e-8)
        sig <- 1 - (eig$values[n_elem] / (eig$values[n.blocks[1]]))
        sig <- ifelse(is.finite(sig), sig, 0)
        if(abs(sig) > 0.1){
          target <- target[,1:(n_elem - 2), drop = FALSE]
        }
      } else {
        target <- U
      }
      ## (with no more distinct rows than blocks, k-means is given centers. How many rows are
      ## distinct can depend on rounding, so the choice, and the draws for the centers, are
      ## made where the number of draws does not matter: see .clusterOrder())
      clust_internal <- .clusterOrder({
        if(nrow(unique(target)) > n.blocks[1]){
          fitted(kmeans(x = target,
                        centers = n.blocks[1],
                        iter.max = 15,
                        nstart = 10), "classes")
        } else {
          init_c <- sample(1:nrow(target), n.blocks[1], replace = FALSE)
          cents <- jitter(target[init_c, ])
          fitted(suppressWarnings(kmeans(x = target,
                                         centers = cents,
                                         iter.max = 15,
                                         algorithm = "Lloyd",
                                         nstart = 1)), "classes")
        }
      })

      phi_internal <- model.matrix(~ factor(clust_internal, 1:n.blocks[1]) - 1)
      phi_internal <- .transf(phi_internal)
      rownames(phi_internal) <- rownames(soc_mats[[i]])
      colnames(phi_internal) <- 1:n.blocks[1]
      MixedMembership <- t(phi_internal)
    } else {
      n_prior <- (dyads_pp[i] - nodes_pp[i]) * .05
      a <- plogis(ctrl$mu_block) * n_prior
      b <- n_prior - a
      lda_beta_prior <- lapply(list(b,a),
                               function(prior){
                                 mat <- matrix(prior[2], n.blocks[1], n.blocks[1])
                                 diag(mat) <- prior[1]
                                 return(mat)
                               })
      ret <- lda::mmsb.collapsed.gibbs.sampler(network = .binaryTies(soc_mats[[i]]),
                                               K = n.blocks[1],
                                               num.iterations = 75L,
                                               burnin = 25L,
                                               alpha = ctrl$alpha,
                                               beta.prior = lda_beta_prior)
      MixedMembership <- prop.table(ret$document_expects, 2)
      colnames(MixedMembership) <- colnames(soc_mats[[i]])
    }
    int_dyad_id <- apply(dyads[[i]][,c("(sid)","(rid)")],
                         2,
                         function(x)match(x, colnames(MixedMembership)) - 1)
    ## The proportions of ties between blocks serve to match the blocks of the periods: a
    ## single period whose orders of blocks are searched needs none (see below)
    BlockModel <- NULL
    if((length(soc_mats) > 1) || !isTRUE(ctrl$permute)){
      block_ties <- .blockTies(edges[[i]], 1, int_dyad_id, list(MixedMembership, MixedMembership), directed)
      BlockModel <- unname(block_ties$ties / block_ties$total)
      if(ctrl$init_gibbs && any(is.nan(BlockModel))){
        BlockModel[is.nan(BlockModel)] <- 0.0
      }
    }
    temp_res[[i]] <- list(BlockModel = BlockModel,
                          MixedMembership = MixedMembership)
  }
  ## Blocks get the labels they have in the period with most nodes
  ref <- which.max(sapply(soc_mats, ncol))
  target <- temp_res[[ref]]$BlockModel
  mm_init_t <- do.call(cbind, lapply(seq_along(temp_res), function(i){
    x <- temp_res[[i]]
    ## That period needs no search: among all orders of its blocks, the exhaustive search keeps
    ## the first one at the smallest distance from the target, which is the order they are in.
    ## (The search tries all n.blocks! orders, which is not feasible beyond some ten blocks; a
    ## model of a single period, whose only period is the reference, never needs it.)
    if((i == ref) && isTRUE(ctrl$permute)){
      return(x$MixedMembership)
    }
    perm <- .alignBlocks(x$BlockModel, target, joint = TRUE, exhaustive = ctrl$permute)$perm[[1]]
    x$MixedMembership[perm, , drop = FALSE]
  }))
  rownames(mm_init_t) <- 1:n.blocks[1]
  return(mm_init_t)
}

## Two-mode network observed once: hard block assignments of senders (rows) and receivers
## (columns) by spectral co-clustering (Dhillon, 2001): k-means on the leading singular vectors
## of the sociomatrix, once its rows and columns are scaled by their degrees (regularized by
## the average degree). As many vectors are used as the family with fewer blocks has blocks:
## the rank of a matrix of tie probabilities with that block structure, beyond which singular
## vectors only hold noise. Edge values other than zero and one (e.g. the proportions of
## successes of binomial outcomes) are used as they are. When this fails, or leaves some of the
## requested blocks of either family empty, nodes are assigned to blocks at random instead.
## A partition says nothing about how its blocks are numbered, while the prior of the blockmodel
## (`mu_block`: its mean on the main diagonal and elsewhere) tells the block pairs with the same
## number from the others. The blocks of the two families are therefore numbered so that the
## tie proportions between them are as close to the prior mean as an order of the blocks can
## make them, as the blocks of period fits are (.matchPeriods()).
.initPiCocluster <- function(soc_mat, n.blocks, mu_block = NULL){
  n_nodes <- dim(soc_mat)
  classes <- tryCatch({
    scale <- lapply(list(rowSums(soc_mat), colSums(soc_mat)), function(deg)sqrt(deg + mean(deg)))
    n_vec <- min(n.blocks[1:2], n_nodes)
    dec <- svd(soc_mat / scale[[1]] / rep(scale[[2]], each = n_nodes[1]), nu = n_vec, nv = n_vec)
    lapply(1:2, function(f){
      .clusterOrder(suppressWarnings(kmeans(list(dec$u, dec$v)[[f]] / scale[[f]], centers = n.blocks[f],
                                            iter.max = 30, nstart = 20))$cluster)
    })
  }, error = function(e)list(NULL, NULL))
  usable <- all(vapply(1:2, function(f){
    (length(classes[[f]]) == n_nodes[f]) && (length(unique(classes[[f]])) == n.blocks[f])
  }, TRUE))
  ## (every order of the blocks is tried: with many blocks, they keep the order in which they
  ## first appear among the nodes)
  if(usable && !is.null(mu_block) && (prod(factorial(n.blocks[1:2])) <= 20000)){
    ## Proportion of ties between every pair of blocks, receivers along rows as in the blockmodel
    implied <- vapply(seq_len(n.blocks[1]), function(g){
      vapply(seq_len(n.blocks[2]), function(h){
        mean(soc_mat[classes[[1]] == g, classes[[2]] == h])
      }, 0.0)
    }, numeric(n.blocks[2]))
    implied <- matrix(implied, n.blocks[2], n.blocks[1])
    prior <- array(plogis(mu_block[2]), dim(implied))
    diag(prior) <- plogis(mu_block[1])
    perm <- .alignBlocks(implied, prior, canonical = TRUE)$perm
    classes <- list(match(classes[[1]], perm[[2]]), match(classes[[2]], perm[[1]]))
  }
  lapply(1:2, function(f){
    block <- if(usable) classes[[f]] else sample(rep_len(seq_len(n.blocks[f]), n_nodes[f]))
    mm <- matrix(0, n.blocks[f], n_nodes[f], dimnames = list(NULL, dimnames(soc_mat)[[f]]))
    mm[cbind(block, seq_len(n_nodes[f]))] <- 1
    mm
  })
}

## Predictors of the static fit of one period, taken from a design matrix of the full model
## (`des`, the rows of the period): its columns that vary within the period, since the others
## cannot be told apart from the intercept there. Returns them as a data frame with syntactic
## names (`prefix` and a number), the names they have in the full model (`cols`), and the
## right-hand side of a formula that includes them all (`rhs`).
.periodDesign <- function(des, prefix){
  varies <- vapply(seq_len(ncol(des)), function(j)length(unique(des[,j])) > 1, TRUE)
  dat <- as.data.frame(des[, varies, drop = FALSE])
  names(dat) <- sprintf("%s%d", prefix, seq_along(dat))
  list(data = dat,
       cols = colnames(des)[varies],
       rhs = if(length(dat) > 0) paste(names(dat), collapse = " + ") else "1")
}

## Two-mode network observed over several periods: a static model is fitted to every period.
## `fit_period(i, seed)` fits the i-th period and returns its memberships (list, one matrix per
## node family), `BlockModel`, `LowerBound`, `niter`, `converged` and `period`. The first period
## keeps the start with the highest lower bound; every later period keeps the start whose
## blockmodel can be brought closest to the first period's. Block labels are then matched over
## time.
.initPiRefit <- function(periods, ctrl, fit_period){
  .checkBatchSize(ctrl$init_batch_size, "init_batch_size")
  n_starts <- rep_len(ctrl$init_nstarts, 2)
  jobs <- data.frame(period = rep(seq_len(periods), times = c(n_starts[1], rep(n_starts[2], periods - 1))))
  jobs$seed <- sample(100:9999, nrow(jobs))

  ## Every fit reseeds the generator. Reseeding it afterwards, with a value drawn now, makes
  ## what follows independent of how, and in which process, the fits were run.
  seed_after <- sample.int(.Machine$integer.max, 1)
  run_job <- function(j){
    fit_period(jobs$period[j], jobs$seed[j])
  }
  fits <- .runJobs(nrow(jobs), run_job, ctrl$init_parallel, "initial fits",
                   "control init_parallel = FALSE does so without trying")
  set.seed(seed_after)

  ## Blockmodels are compared as tie probabilities
  blocks <- lapply(fits, function(x)plogis(x$BlockModel))
  chosen <- integer(periods)
  first <- which(jobs$period == 1)
  chosen[1] <- first[which.max(vapply(fits[first], function(x)x$LowerBound, 0.0))[1]]
  if(is.na(chosen[1])){
    chosen[1] <- first[1]
  }
  for(i in seq_len(periods)[-1]){
    cand <- which(jobs$period == i)
    dists <- vapply(blocks[cand], function(x).alignBlocks(x, blocks[[chosen[1]]])$dist, 0.0)
    chosen[i] <- cand[which.min(dists)]
  }

  ## Labels are arbitrary but for the prior of the blockmodel, which tells its main diagonal
  ## from the rest
  prior <- array(plogis(ctrl$mu_block[2]), dim(blocks[[1]]))
  diag(prior) <- plogis(ctrl$mu_block[1])
  perms <- .matchPeriods(lapply(fits[chosen], function(x)x$MixedMembership), blocks[chosen], prior)
  res <- lapply(1:2, function(f){
    do.call(cbind, lapply(seq_len(periods), function(i){
      fits[[chosen[i]]]$MixedMembership[[f]][perms[[i]][[f]], , drop = FALSE]
    }))
  })
  attr(res, "init") <- data.frame(period = vapply(fits[chosen], function(x)as.character(x$period), ""),
                                  seed = jobs$seed[chosen],
                                  LowerBound = vapply(fits[chosen], function(x)x$LowerBound, 0.0),
                                  niter = vapply(fits[chosen], function(x)x$niter, 0.0),
                                  converged = vapply(fits[chosen], function(x)as.logical(x$converged), TRUE))
  return(res)
}

## Block labels of period-specific fits, matched over time. `mms` holds, for every period, the
## memberships of each node family (blocks along rows, columns named "node@time"); `blocks`,
## the blockmodels, as tie probabilities (sender blocks along rows); `prior`, the prior mean of
## the blockmodel on the same scale. Returns, for every period, the order in which the blocks of
## each family are to be taken.
## Every period is matched in turn to those before it: among all orders of its blocks, the one
## under which its blockmodel and the memberships of its nodes that were observed before differ
## least from those of earlier periods (their averages, once matched). Differences are measured
## by the mean squared difference between blockmodels, plus that between memberships in each
## family. Blockmodels alone would not do: swapping the labels of both families can leave a
## blockmodel almost unchanged, while the nodes still tell the two labellings apart. The labels
## common to all periods are then set to those that bring the average blockmodel closest to
## its prior mean.
.matchPeriods <- function(mms, blocks, prior){
  periods <- length(mms)
  by_node <- function(mm){
    colnames(mm) <- sub("@[^@]*$", "", colnames(mm))
    return(mm)
  }
  orders <- lapply(dim(prior), function(k)gtools::permutations(k, k))
  perms <- vector("list", periods)
  perms[[1]] <- lapply(dim(prior), seq_len)
  aligned <- blocks[1]
  ## Sum of the memberships of every node in the periods matched so far, and their number
  seen <- lapply(mms[[1]], by_node)
  times <- lapply(seen, function(mm){
    n <- rep(1, ncol(mm))
    names(n) <- colnames(mm)
    return(n)
  })
  for(i in seq_len(periods)[-1]){
    mm <- lapply(mms[[i]], by_node)
    block_avg <- Reduce("+", aligned) / (i - 1)
    node_dist <- lapply(1:2, function(f){
      shared <- intersect(colnames(mm[[f]]), colnames(seen[[f]]))
      if(length(shared) == 0){
        return(rep(0, nrow(orders[[f]])))
      }
      mm_avg <- sweep(seen[[f]][, shared, drop = FALSE], 2, times[[f]][shared], "/")
      apply(orders[[f]], 1, function(ord)mean((mm[[f]][ord, shared, drop = FALSE] - mm_avg)^2))
    })
    perms[[i]] <- perms[[1]]
    best_dist <- Inf
    for(r in seq_len(nrow(orders[[1]]))){
      for(s in seq_len(nrow(orders[[2]]))){
        dist <- mean((blocks[[i]][orders[[1]][r,], orders[[2]][s,], drop = FALSE] - block_avg)^2) +
          node_dist[[1]][r] + node_dist[[2]][s]
        if(isTRUE(dist < best_dist)){
          perms[[i]] <- list(orders[[1]][r,], orders[[2]][s,])
          best_dist <- dist
        }
      }
    }
    aligned[[i]] <- blocks[[i]][perms[[i]][[1]], perms[[i]][[2]], drop = FALSE]
    for(f in 1:2){
      mm_f <- mm[[f]][perms[[i]][[f]], , drop = FALSE]
      old <- intersect(colnames(mm_f), colnames(seen[[f]]))
      new <- setdiff(colnames(mm_f), old)
      seen[[f]][, old] <- seen[[f]][, old] + mm_f[, old]
      times[[f]][old] <- times[[f]][old] + 1
      seen[[f]] <- cbind(seen[[f]], mm_f[, new, drop = FALSE])
      times[[f]][new] <- 1
    }
  }
  ## The prior only tells the main diagonal from the rest: labellings that differ by an exchange
  ## of groups in both families are equally close to it, and one of them is taken by a fixed rule
  common <- .alignBlocks(Reduce("+", aligned) / periods, prior, canonical = TRUE)$perm
  lapply(perms, function(x)list(x[[1]][common[[1]]], x[[2]][common[[2]]]))
}

## Order of the rows and of the columns of a blockmodel (`block`, possibly rectangular) that
## brings it closest, in Frobenius norm, to a target. With `joint = TRUE` rows and columns are
## the blocks of one family of nodes, and are given the same order. All orders are tried,
## unless `exhaustive = FALSE` (for a single family only): the blocks are then matched by graph
## matching, which is faster for many blocks but may miss the closest order. `canonical = TRUE`
## is for targets that several orders fit equally well (see below).
.alignBlocks <- function(block, target, joint = FALSE, exhaustive = TRUE, canonical = FALSE){
  if(joint && !exhaustive){
    P <- as.matrix(igraph::match_vertices(plogis(block), plogis(target),
                                          m = 0, start = diag(ncol(block)), iteration = 10)$P)
    perm <- max.col(P, ties.method = "first")
    return(list(perm = list(perm, perm), dist = base::norm(block[perm, perm, drop = FALSE] - target, type = "f")))
  }
  row_perms <- gtools::permutations(nrow(block), nrow(block))
  col_perms <- gtools::permutations(ncol(block), ncol(block))
  best <- list(perm = list(row_perms[1,], col_perms[1,]), dist = Inf, first = -Inf, cand = NULL)
  ## Permutations at the same distance from the target differ in their computed distances by
  ## rounding error only, which depends on such things as the order of the rows of the data.
  ## Among them the first one tried is kept or, with `canonical`, the one whose larger
  ## elements come first: the one with the largest weighted sum of its elements and, among
  ## orders that tie in that sum as well (as happens with few nodes per block, whose tie
  ## proportions are simple fractions), the one that is larger at the first element at which
  ## they differ. Which order is tried first depends on how the blocks were numbered
  ## beforehand, and with it on the order of the rows of the data.
  tol <- if(canonical) 1e-8 else 1e-10
  weight <- array(rev(seq_along(block)), dim(block))
  for(i in seq_len(nrow(row_perms))){
    for(j in if(joint) i else seq_len(nrow(col_perms))){
      cand <- block[row_perms[i,], col_perms[j,], drop = FALSE]
      dist <- base::norm(cand - target, type = "f")
      first <- if(canonical) sum(weight * cand) else 0.0
      closer <- isTRUE(dist < best$dist - tol)
      if(!closer && canonical && isTRUE(abs(dist - best$dist) <= tol)){
        closer <- isTRUE(first > best$first + tol) ||
          (isTRUE(abs(first - best$first) <= tol) && .largerFirst(cand, best$cand, tol))
      }
      if(closer){
        best <- list(perm = list(row_perms[i,], col_perms[j,]), dist = dist, first = first, cand = cand)
      }
    }
  }
  return(best[c("perm", "dist")])
}

## Is the first element at which two matrices differ (by more than `tol`) larger in `a`?
.largerFirst <- function(a, b, tol){
  d <- as.vector(a - b)
  d <- d[abs(d) > tol]
  (length(d) > 0) && (d[1] > 0)
}

## Initial memberships supplied by the user for one node family (`what` is how they are
## called in messages), checked against the model: a row per block, columns that are
## probability vectors, and columns either named
## after the node-periods they are for ("node@time"; names of other node-periods are ignored)
## or, without names, one per node-period in the order nodes are stored in (`ntid`).
.userMM <- function(mm, n.blocks, ntid, what){
  if(is.null(mm)){
    return(NULL)
  }
  if(!is.matrix(mm) || !is.numeric(mm) || (nrow(mm) != n.blocks)){
    stop(what, " must be a numeric matrix with a row per group (", n.blocks, ") and a column per node and time period.")
  }
  if(anyNA(mm) || any(mm < 0) || !isTRUE(all.equal(colSums(mm), rep(1.0, ncol(mm)), check.attributes = FALSE))){
    stop("Columns of ", what, " must be mixed-membership vectors: values that are not negative and sum to one.")
  }
  if(is.null(colnames(mm))){
    if(ncol(mm) != length(ntid)){
      stop(what, " has no column names, so it must have a column for every node and time period in the model (",
           length(ntid), "), in the order of the mixed-memberships that are returned. ",
           "Name its columns \"nodeID@timeID\" to give initial values for some nodes only.")
    }
    colnames(mm) <- ntid
  } else if(anyDuplicated(colnames(mm)) || !any(colnames(mm) %in% ntid)){
    stop("Columns of ", what, " must have different names of the form \"nodeID@timeID\" (\"nodeID@1\" when a single ",
         "time period is observed), identifying nodes in the model; e.g. \"", ntid[1], "\".")
  }
  return(mm)
}

## Initial blockmodel implied by initial memberships (`mms`: those of the senders and of the
## receivers, node-periods along columns): the log-odds of a tie between every pair of groups,
## from the proportion of successes among the trials of the dyads expected to join them (half a
## success and half a failure are added, so that it is finite). `ids` holds the zero-based
## positions of the sender and of the receiver of every dyad. Receiver groups along rows.
.initBlock <- function(y, trials, ids, mms, directed){
  expected <- .blockTies(y, trials, ids, mms, directed)
  qlogis((expected$ties + 0.5) / (expected$total + 1))
}

## Successes (`ties`) and trials (`total`) of the dyads expected to join every pair of groups,
## given memberships (arguments as in .initBlock()). Receiver groups along rows.
.blockTies <- function(y, trials, ids, mms, directed){
  w_send <- t(mms[[1]][, ids[,1] + 1, drop = FALSE])
  rec <- mms[[2]][, ids[,2] + 1, drop = FALSE]
  ties <- rec %*% (w_send * y)
  total <- rec %*% (w_send * trials)
  if(!directed){
    ties <- ties + t(ties)
    total <- total + t(total)
  }
  list(ties = ties, total = total)
}

## Initial monadic coefficients of one node family (predictors by blocks by HMM states):
## either the least-squares fit of the initial memberships on the design matrix, used for
## every state, or a draw from the prior.
.initBeta <- function(X, mm_init, mu_beta, var_beta, ols){
  prot <- array(.1, dim(mu_beta)[-3], dimnames = dimnames(mu_beta)[-3])
  if(ols){
    ## Coefficients of columns without variation are not identified
    coefs <- lm.fit(X, t(mm_init))$coefficients
    coefs[is.na(coefs)] <- 0
    beta_init <- vapply(seq.int(dim(mu_beta)[3]),
                        function(m){
                          array(coefs, dim(mu_beta)[-3])
                        }, prot)
  } else {
    beta_init <- vapply(seq.int(dim(mu_beta)[3]),
                        function(m){
                          array(rnorm(length(mu_beta[,,m]), mu_beta[,,m], sqrt(var_beta[,,m])), dim(mu_beta)[-3])
                        }, prot)
  }
  ## vapply() returns a plain vector for a single predictor and a single block
  array(beta_init, dim(mu_beta), dimnames(mu_beta))
}

## Cluster labels of a call to k-means, numbered in the order in which the clusters first appear
## among the rows that were clustered. `kmeans_call` is that call, which is evaluated here.
## Two things about k-means depend on rounding, which differs between linear algebra libraries
## (BLAS), and are taken out here:
## - it numbers its clusters after the random start that it returns, and when several starts
##   reach the same partition rounding decides which one that is;
## - it draws its starting centers among the distinct rows, and rows that are equal but for
##   rounding make the number of random draws vary: the generator is therefore given a seed
##   drawn beforehand, so that what follows does not depend on how many draws were made
##   (also when k-means stops with an error, which the co-clustering initializer survives).
## The partition itself is as k-means returns it, and can still depend on rounding.
.clusterOrder <- function(kmeans_call){
  seed_after <- sample.int(.Machine$integer.max, 1)
  on.exit(set.seed(seed_after))
  cluster <- kmeans_call
  match(cluster, unique(cluster))
}

## Results of `run_job(j)` for j = 1, ..., n, as a list: fits of the model that each set their
## own seed, so that the results do not depend on where, or in which order, they are run. With
## `parallel` they are handed to the plan of futures of the user when it has workers (see
## .parallelPlan()); otherwise, or when the plan cannot run them, they run here, one after
## another. `what` is how the fits are called in messages, and `hint` what the user can do to
## have them run here without trying the plan.
.runJobs <- function(n, run_job, parallel, what, hint){
  fits <- NULL
  if(parallel && .parallelPlan()){
    ## Each fit sets its own seed; workers need the kind of generator used here, the option
    ## that decides how numbers are written in labels, and the same build of this package. An
    ## error of a fit is returned as a value, to tell it from a failure of the plan: only the
    ## latter, or workers with another build, make the fits run here instead, where they give
    ## the same result.
    rng_kind <- RNGkind()
    opts <- options("scipen")
    stamp <- .buildStamp()
    fits <- tryCatch(withCallingHandlers(
      future.apply::future_lapply(seq_len(n), function(j){
        ## (a build without a stamp is another build)
        if(!identical(tryCatch(.buildStamp(), error = function(e)NULL), stamp)){
          return(structure(list(), class = "other_build"))
        }
        old_kind <- RNGkind()
        old_opts <- options(opts)
        on.exit({
          options(old_opts)
          suppressWarnings(RNGkind(old_kind[1], old_kind[2], old_kind[3]))
        })
        suppressWarnings(RNGkind(rng_kind[1], rng_kind[2], rng_kind[3]))
        tryCatch(run_job(j), error = function(e)structure(list(condition = e), class = "period_fit_error"))
      }, future.seed = NULL),
      ## (future.apply warns that it cancels the other fits before it passes an error on, which
      ## the error or warning given here already says)
      warning = function(w){
        if(grepl("^Caught .*Canceling all iterations", conditionMessage(w), useBytes = TRUE)){
          invokeRestart("muffleWarning")
        }
      }),
    error = function(e){
      if(inherits(e, "FutureInterruptError")){
        stop("The ", what, " were interrupted, or a worker of the future::plan() stopped (",
             .firstLine(conditionMessage(e)), ").", call. = FALSE)
      }
      warning("The ", what, " could not be run under the current future::plan() and are run one after ",
              "another instead (", hint, "). The plan failed with: ",
              .firstLine(conditionMessage(e)), call. = FALSE)
      NULL
    })
    failed <- which(vapply(fits, inherits, TRUE, "period_fit_error"))
    if(length(failed) > 0){
      stop(fits[[failed[1]]]$condition)
    }
    if(any(vapply(fits, inherits, TRUE, "other_build"))){
      warning("The workers of the current future::plan() have another build of package NetMix than this session: ",
              "the ", what, " are run one after another instead (", hint, ").", call. = FALSE)
      fits <- NULL
    }
  }
  if(is.null(fits)){
    fits <- lapply(seq_len(n), run_job)
  }
  fits
}

## Is there a plan of futures with several workers to hand fits to (see .runJobs())? Not under the
## sequential plan or with a single worker (the fits then run here, by lapply(): nothing is
## gained from futures, which would turn an interrupt into an error and limit the size of the
## data), nor in a forked process, which shares with its parent the connections to the workers
## of the plan: one that was forked after the package was loaded (it is not the process that
## loaded it; see .onLoad()), or one forked by package parallel (mclapply(), mcparallel())
## before the package was loaded. A plan that cannot say how many workers it has is handed the
## fits: if it cannot run them either, they run here with a warning that gives its reason.
.parallelPlan <- function(){
  identical(.session$pid, Sys.getpid()) &&
    requireNamespace("future.apply", quietly = TRUE) &&
    requireNamespace("future", quietly = TRUE) &&
    !inherits(future::plan(), "sequential") &&
    isTRUE(tryCatch(future::nbrOfWorkers(), error = function(e)Inf) > 1) &&
    !.forkedChild()
}

## (package parallelly comes with package future; its versions before 1.29.0 cannot tell)
.forkedChild <- function(){
  requireNamespace("parallelly", quietly = TRUE) &&
    is.function(forked <- get0("isForkedChild", envir = asNamespace("parallelly"), inherits = FALSE)) &&
    isTRUE(forked())
}

## What tells one build of the package from another: its version and when its source package
## was made, which every installation of a release shares, or, for a package installed from a
## source directory, when it was installed. It is read when the package is loaded, and not when
## it is asked for: the files of an installed package can be replaced while a process still
## runs the code it loaded from them (a session after the package is installed again, the
## workers of a plan after it is installed again and loaded anew in the session). A stamp
## that cannot be read equals no other. (A build made from an edited copy of an unpacked
## release tarball and installed from its directory keeps the stamp of the release.)
.readStamp <- function(libname, pkgname){
  stamp <- tryCatch(read.dcf(system.file("DESCRIPTION", package = pkgname, lib.loc = libname),
                             fields = c("Version", "Packaged", "Built"))[1,],
                    error = function(e){
                      c(Version = "unknown", Packaged = NA,
                        Built = paste(Sys.getpid(), format(Sys.time(), "%Y-%m-%d %H:%M:%OS6")))
                    })
  if(!is.na(stamp[["Packaged"]])){
    stamp[["Built"]] <- NA
  }
  unname(stamp)
}
.buildStamp <- function(){
  .session$stamp
}

## First line of a message, shortened: those of package future run to several hundred characters
.firstLine <- function(msg, width = 400){
  tryCatch({
    msg <- paste(msg, collapse = " ")
    ## (bytes that are not valid in the encoding of the session, as a path can have, would make
    ## the functions below warn or fail)
    if(!validEnc(msg)){
      msg <- iconv(msg, sub = "?")
    }
    msg <- trimws(strsplit(msg, "\n", fixed = TRUE)[[1]])
    msg <- msg[nzchar(msg)][1]
    if(is.na(msg)){
      ""
    } else if(nchar(msg) > width){
      paste0(substr(msg, 1, width), "...")
    } else {
      msg
    }
  }, error = function(e)"")
}
