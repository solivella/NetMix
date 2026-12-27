## Initial values for the mixed-membership vectors and the monadic coefficients.
##
## .initPi() is the only entry point used by mmsbm(); it returns one matrix of initial
## memberships per node family (blocks along rows, node-periods along columns, columns
## named "node@time"). The strategy depends on the model:
##   one-mode networks             -> .initPiUnipartite()  spectral / k-means / collapsed Gibbs
##   two-mode networks, one period -> .initPiCocluster()   binary co-clustering
##   two-mode networks, T periods  -> .initPiRefit()       static fits per period, then alignment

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
    .initPiCocluster(soc_mats[[1]], n.blocks)
  } else {
    .initPiRefit(periods, ctrl, fit_period)
  }
}

## One-mode networks: cluster the nodes of every period (spectral clustering with degree
## correction, k-means on the normalized sociomatrix, or lda's collapsed Gibbs sampler),
## approximate each period's blockmodel and use it to give blocks the same labels in all periods.
.initPiUnipartite <- function(soc_mats, dyads, edges, nodes_pp, dyads_pp,
                              n.blocks, periods, directed, ctrl){
  temp_res <- vector("list", periods)
  for(i in 1:periods){
    if(!ctrl$init_gibbs) {
      mn <- ncol(soc_mats[[i]])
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
      if(nrow(unique(target)) > n.blocks[1]){
        clust_internal <- fitted(kmeans(x = target,
                                        centers = n.blocks[1],
                                        iter.max = 15,
                                        nstart = 10), "classes")

      } else {
        init_c <- sample(1:nrow(target), n.blocks[1], replace = FALSE)
        cents <- jitter(target[init_c, ])
        clust_internal <- fitted(suppressWarnings(kmeans(x = target,
                                                         centers = cents,
                                                         iter.max = 15,
                                                         algorithm = "Lloyd",
                                                         nstart = 1)), "classes")
      }

      phi_internal <- model.matrix(~ factor(clust_internal, 1:n.blocks[1]) - 1)
      phi_internal <- .transf(phi_internal)
      rownames(phi_internal) <- rownames(soc_mats[[i]])
      colnames(phi_internal) <- 1:n.blocks[1]
      MixedMembership <- t(phi_internal)
      int_dyad_id <- apply(dyads[[i]][,c("(sid)","(rid)")],
                           2,
                           function(x)match(x, colnames(MixedMembership)) - 1)
      BlockModel <- approxB(edges[[i]], int_dyad_id, MixedMembership)
      temp_res[[i]] <- list(BlockModel = BlockModel,
                            MixedMembership = MixedMembership)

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
      ret <- lda::mmsb.collapsed.gibbs.sampler(network = soc_mats[[i]],
                                               K = n.blocks[1],
                                               num.iterations = 75L,
                                               burnin = 25L,
                                               alpha = ctrl$alpha,
                                               beta.prior = lda_beta_prior)
      MixedMembership <- prop.table(ret$document_expects, 2)
      colnames(MixedMembership) <- colnames(soc_mats[[i]])
      int_dyad_id <- apply(dyads[[i]][,c("(sid)","(rid)")], 2,
                           function(x)match(x, colnames(MixedMembership)) - 1)
      BlockModel <- approxB(edges[[i]], int_dyad_id, MixedMembership)
      if(any(is.nan(BlockModel))){
        BlockModel[is.nan(BlockModel)] <- 0.0
      }
      temp_res[[i]] <- list(BlockModel = BlockModel,
                            MixedMembership = MixedMembership)
    }
  }
  block_models <- lapply(temp_res, function(x)x$BlockModel)
  target_ind <- which.max(sapply(soc_mats, ncol))
  perms_temp <- .findPerm(block_models, target_mat = block_models[[target_ind]], use_perms = ctrl$permute)
  phis_temp <- lapply(temp_res, function(x)x$MixedMembership)
  phi.ord <- as.numeric(lapply(phis_temp, function(x)strsplit(colnames(x), "@")[[1]][2])) # to get correct temporal order
  mm_init_t <- do.call(cbind,mapply(function(phi,perm){perm %*% phi},
                                    phis_temp[order(phi.ord)], perms_temp, SIMPLIFY = FALSE))
  rownames(mm_init_t) <- 1:n.blocks[1]
  return(mm_init_t)
}

## Two-mode network observed once: hard block assignments of senders (rows) and receivers
## (columns) from a binary latent block model.
.initPiCocluster <- function(soc_mat, n.blocks){
  if(!requireNamespace("blockcluster", quietly = TRUE)){
    stop("Package 'blockcluster' is needed to initialize the mixed-memberships of bipartite networks. ",
         "Install it, or supply initial values through 'mm_init_t'.")
  }
  ## Co-clustering needs binary ties; other edge values (e.g. binomial proportions)
  ## are split at their mean
  if(any(soc_mat != 0 & soc_mat != 1)){
    soc_mat <- (soc_mat > mean(soc_mat)) * 1
  }
  ## blockcluster reports its progress with cat()
  utils::capture.output(clust <- blockcluster::coclusterBinary(soc_mat, nbcocluster = n.blocks[1:2]))
  classes <- list(clust@rowclass, clust@colclass)
  n_nodes <- dim(soc_mat)
  lapply(1:2, function(f){
    block <- classes[[f]] + 1
    if(!clust@successful || (length(block) != n_nodes[f])){
      block <- sample(rep_len(seq_len(n.blocks[f]), n_nodes[f]))
    }
    mm <- matrix(0, n.blocks[f], n_nodes[f], dimnames = list(NULL, dimnames(soc_mat)[[f]]))
    mm[cbind(block, seq_len(n_nodes[f]))] <- 1
    mm
  })
}

## Two-mode network observed over several periods: a static model is fitted to every period.
## `fit_period(i, seed)` fits the i-th period and returns its memberships (list, one matrix per
## node family), `BlockModel`, `LowerBound`, `niter`, `converged` and `period`. The first period
## keeps the start with the highest lower bound; every later period keeps the start whose
## blockmodel can be brought closest to the first period's. Block labels are then matched over
## time.
.initPiRefit <- function(periods, ctrl, fit_period){
  n_starts <- rep_len(ctrl$init_nstarts, 2)
  jobs <- data.frame(period = rep(seq_len(periods), times = c(n_starts[1], rep(n_starts[2], periods - 1))))
  jobs$seed <- sample(100:9999, nrow(jobs))

  ## Every fit reseeds the generator. Reseeding it afterwards, with a value drawn now, makes
  ## what follows independent of how, and in which process, the fits were run.
  seed_after <- sample.int(.Machine$integer.max, 1)
  run_job <- function(j){
    fit_period(jobs$period[j], jobs$seed[j])
  }
  if(ctrl$init_parallel && requireNamespace("future.apply", quietly = TRUE)){
    ## Each fit sets its own seed; workers only need the kind of generator used here
    rng_kind <- RNGkind()
    fits <- future.apply::future_lapply(seq_len(nrow(jobs)), function(j){
      RNGkind(rng_kind[1], rng_kind[2], rng_kind[3])
      run_job(j)
    }, future.seed = NULL)
  } else {
    if(ctrl$init_parallel){
      warning("Package 'future.apply' is not available; running initial fits sequentially.")
    }
    fits <- lapply(seq_len(nrow(jobs)), run_job)
  }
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

  ## Match block labels over time: each period to the average of the aligned blockmodels of
  ## the periods before it, and then the first period to the average of all others
  blocks <- blocks[chosen]
  perms <- vector("list", periods)
  aligned <- blocks[1]
  for(i in seq_len(periods)[-1]){
    perms[[i]] <- .alignBlocks(blocks[[i]], Reduce("+", aligned) / (i - 1))$perm
    aligned[[i]] <- blocks[[i]][perms[[i]][[1]], perms[[i]][[2]], drop = FALSE]
  }
  perms[[1]] <- .alignBlocks(blocks[[1]], Reduce("+", aligned[-1]) / (periods - 1))$perm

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

## Row and column permutations of a (possibly rectangular) blockmodel that bring it closest,
## in Frobenius norm, to a target; all permutations are tried.
.alignBlocks <- function(block, target){
  row_perms <- gtools::permutations(nrow(block), nrow(block))
  col_perms <- gtools::permutations(ncol(block), ncol(block))
  best <- list(perm = list(row_perms[1,], col_perms[1,]), dist = Inf)
  for(i in seq_len(nrow(row_perms))){
    for(j in seq_len(nrow(col_perms))){
      dist <- base::norm(block[row_perms[i,], col_perms[j,], drop = FALSE] - target, type = "f")
      if(isTRUE(dist < best$dist)){
        best <- list(perm = list(row_perms[i,], col_perms[j,]), dist = dist)
      }
    }
  }
  return(best)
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
    vapply(seq.int(dim(mu_beta)[3]),
           function(m){
             array(coefs, dim(mu_beta)[-3])
           }, prot)
  } else {
    vapply(seq.int(dim(mu_beta)[3]),
           function(m){
             array(rnorm(mu_beta[,,m], mu_beta[,,m], sqrt(var_beta[,,m])), dim(mu_beta)[-3])
           }, prot)
  }
}
