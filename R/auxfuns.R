#' @name auxfuns
#' @title Internal functions and generics for \code{mmsbm} package
#' 
#' @description  These are various utilities and generic methods used by 
#' the main package function. 
#' 
#' @details These functions are meant for internal use only.
#' 
#' @param mat Numeric matrix.
#' @param p Numeric scalar; power to raise matrix to.
#' @param block_list List of matrices; each element is a square, numeric matrix 
#'                   that defines a blockmodel,
#' @param target_mat Numeric matrix; reference blockmodel that those in block_list should 
#'                   be aligned to. Optional, defaults to \code{NULL}.
#' @param use_perms Boolean; should all row/column permutations be explored when
#'                  realigning matrices? defaults to \code{TRUE}.
#' @param X Numeric matrix; design matrix of monadic predictors.
#' @param beta Numeric array; array of coefficients associated with monadic predictors. 
#'             It of dimensions Nr. Predictors by Nr. of Blocks by Nr. of HMM states.
#' @param alpha_list List of mixed-membership parameter matrices. 
#' @param kappa Numeric matrix; matrix of marginal HMM state probabilities.
#' @param C_mat Numeric matrix; matrix of posterior counts of block instantiations per node. 
#' @param colPalette A function produced by \code{colorRamp}.
#' @param range The range of values to label the legend.
#' @param par Vector of parameter values.
#' @param tot_nodes Integer vector; total number of nodes each node interacts with.
#' @param c_t Integer matrix; samples from Poisson-Binomial counts of a node instantiating a group.
#' @param x_t Numeric matrix; transposed monadic design matrices.
#' @param s_mat Integer matrix; Samples of HMM states by time period. 
#' @param t_id Integer vector; for each node, what time-period is it observed in? zero-indexed.
#' @param mu_beta,var_beta Numeric arrays; prior mean and variances of monadic coefficients.
#' @param orig Object to be transformed.
#' @param is_var Boolean. Is the object to be transformed a variance term?
#' @param is_array Boolean. Is the object to be transformed an array?
#' @param des.mat Numeric matrix. Design matrix corresponding to transformed object.
#' @param nblock Number of groups in model, defaults to \code{NULL}.
#' @param nstate Number of hidden Markov states in model, defaults to \code{NULL}.
#' @param x,keep_const Internal arguments for matrix scaling.
#' @param y,d_id,pi_mat,directed Internal arguments for blockmodel approximation.
#' @param soc_mats,dyads,edges,nodes_pp,dyads_pp,n.blocks,periods,ctrl Internal arguments for MM computation.
#' @param bipartite Boolean. Does the network have two families of nodes (senders and receivers)?
#' @param fit_period Function of a period index and a seed that fits a static model to that period; used to 
#'                   initialize mixed-memberships of bipartite networks observed over several periods.
#' @param all_phi,beta_coef,n.sim,n.blk,n.hmm,n.nodes,n.periods,mu.beta,var.beta,est_kappa,t_id_n, Additional internal arguments for covariance estimation.
#' @param ... Numeric vectors; vectors of potentially different length to be cbind-ed.
#' 
#' @author Santiago Olivella (olivella@@unc.edu), Adeline Lo (aylo@@wisc.edu), Tyler Pratt (tyler.pratt@@yale.edu), Kosuke Imai (imai@@harvard.edu)
#'
#' @return See individual return section for each function:
#' \describe{
#'       \item{.cbind.fill}{Matrix of \code{cbind}'ed elements in \code{...}, with missing values in each vector filled with \code{NA}.}
#'       \item{.mpower}{Matrix; the result of raising \code{mat} to the \code{p} power.}
#'       \item{.findPerm}{List of permuted blockmodel matrices.}
#'       \item{.transf}{Matrix with transformed mixed-membership vectors along its rows, s.t. no element is equal to 0.0 or 1.0.}
#'       \item{.compute.alpha}{List of predicted alpha matrices, one element per HMM state.}
#'       \item{.e.pi}{Matrix of predicted mixed-membership vectors along its rows, with expectation computed over marginal 
#'                     distribution over HMM states for each time period.}
#'       \item{.initPi}{List of matrices of initial mixed-membership vectors (blocks along rows), one per family of nodes.}
#'       \item{.vcovBeta}{Approximate variance-covariance matrix of the monadic coefficients of one family of nodes.}
#'     }
#' 
#' @rdname auxfuns
.cbind.fill<-function(...){
  nm <- list(...) 
  nm <- lapply(nm, as.matrix)
  rnames <- unique(unlist(lapply(nm, rownames)))
  mat <- matrix(NA, nrow = length(rnames), ncol = length(nm), 
                dimnames = list(rnames, 1:length(nm)))
  for (x in seq_along(nm)) {
    mat[rownames(nm[[x]]), x] <- nm[[x]]
  }
  return(mat)
}

#' @rdname auxfuns
.scaleVars <- function(x, keep_const = TRUE){
  A <- model.matrix(terms(x), x) #assumes intercept comes first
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

#' @rdname auxfuns
.transf_muvar <- function(orig, is_var, is_array, des.mat, nblock=NULL, nstate=NULL){
  if(is_array){
    tmp <- array(ifelse(is_var, 1.0, 0.0), c(ncol(des.mat), nblock, nstate))
    rownames(tmp) <- colnames(des.mat)
  } else {
    tmp <- array(ifelse(is_var, 1.0, 0.0), ncol(des.mat))
    names(tmp) <- colnames(des.mat)
  }
  if(length(orig) > 1){
    if(is_array){
      tmp[rownames(orig),,] <- orig
    } else {
      tmp[names(orig)] <- orig
    }
  } else {
    non_miss <- !grepl("_missing", colnames(des.mat))
    if(is_array){
      tmp[non_miss,,] <- orig
    } else {
      tmp[non_miss] <- orig
    }
  }
  return(tmp)
}

## Adapted from `fields`` package under GPL
#' @rdname auxfuns
.bar.legend <- function(colPalette, range){
  col <- rgb(colPalette(seq(0,1, length.out = 100)), maxColorValue = 255)
  zlim <- c(0, 1)
  opar <- par(no.readonly = TRUE)
  on.exit(par(opar), add = TRUE)
  stick <- TRUE
  nlevel <- length(col)
  midpoints <- seq(zlim[1], zlim[2], length.out=nlevel)
  delta <- (midpoints[2] - midpoints[1])/2
  breaks <- c(midpoints[1] - delta, midpoints + delta)
  legend.mar <- 5.1
  char.size <- par()$cin[1]/par()$din[1]
  offset <- char.size * par()$mar[4]
  legend.width <- char.size * 1.2
  legend.mar <- legend.mar * char.size
  smallplot <- opar$plt
  smallplot[2] <- 1 - legend.mar
  smallplot[1] <- smallplot[2] - legend.width
  pr <- (smallplot[4] - smallplot[3]) * ((1 - 0.9)/2)
  smallplot[4] <- smallplot[4] - pr
  smallplot[3] <- smallplot[3] + pr
  bigplot <- opar$plt
  bigplot[2] <- min(bigplot[2], smallplot[1] - offset)
  dp <- smallplot[2] - smallplot[1]
  smallplot[1] <- min(bigplot[2] + offset, smallplot[1])
  smallplot[2] <- smallplot[1] + dp
  
  if ((smallplot[2] < smallplot[1]) | (smallplot[4] < smallplot[3])) {
    stop("plot region too small to add legend\n")
  }
  ix <- 1:2
  iy <- breaks
  nBreaks <- length(breaks)
  midpoints <- (breaks[1:(nBreaks - 1)] + breaks[2:nBreaks])/2
  iz <- matrix(midpoints, nrow = 1, ncol = length(midpoints))
  
  par(new = TRUE, pty = "m", plt = smallplot, err = -1)
  graphics::image(ix, iy, iz, xaxt = "n", yaxt = "n", xlab = "", 
        ylab = "", col = col, breaks = breaks)
  axis.args <- c(list(side =  4, at = seq(0,1, length.out = 10),
                      labels = round(seq(range[1], range[2], length.out=10),2), 
                      cex.axis=0.75,
                      mgp = c(3, 1, 0), las = 2))
  
  do.call(graphics::axis, axis.args)
  graphics::box()
  legend.args <- list(text = "Edge\nProbability", side = 3, line = 0.5, cex = 1, adj = 0)
  do.call(mtext, legend.args)
}



#' @rdname auxfuns
.mpower <- function(mat, p){
  orig <- mat
  while(p > 1){
    mat <- mat %*% orig
    p <- p - 1 
  }
  return(mat)
}

#' @rdname auxfuns
.findPerm <- function(block_list, target_mat=NULL, use_perms=TRUE){
  tar_nprov <- is.null(target_mat) 
  if(tar_nprov){
    target_mat <- block_list[[1]] 
  }
  n <- ncol(target_mat)
  if(use_perms){
    all_perms <- gtools::permutations(n, n)
  } 
  res <- lapply(seq_along(block_list),
                function(x, t_mat, tar_nprov){
                  if(use_perms){
                    norms <- apply(all_perms, 1,
                                   function(p){
                                     base::norm(block_list[[x]][p, p]-t_mat, type="f")
                                   })
                    P <- as.matrix(as(all_perms[which.min(norms),], "pMatrix"))
                  } else {
                    P <- as.matrix(igraph::match_vertices(plogis(block_list[[x]]),
                                                          plogis(t_mat),
                                                          m = 0,
                                                          start = diag(ncol(block_list[[x]])),
                                                          iteration = 10)$P)
                  }
                  if(tar_nprov){
                    t_mat <- t(P) %*% block_list[[x]] %*% P
                  }
                  return(P)
                }, t_mat = target_mat, tar_nprov = tar_nprov)
  return(res)
}

#' @rdname auxfuns
.transf <- function(mat){
  (mat * (nrow(mat) - 1) + 1/ncol(mat))/nrow(mat)
}

#' @rdname auxfuns
.compute.alpha <- function(X, beta){
  if(dim(beta)[3]==1){
    mu <- exp(X %*% beta[,,1])
    pi.states <- list(t(mu))
  } else {
    pi.states <- lapply(1:dim(beta)[3], function(m){
      mu <- exp(X %*% beta[,,m])
      return(t(mu))
    })
  }
  return(pi.states)
}

#' @rdname auxfuns
.vcovBeta <- function(all_phi, beta_coef, n.sim, n.blk, n.hmm, n.nodes, n.periods,
                      mu.beta, var.beta, est_kappa, t_id_n, X){
  sampleC_perm <- do.call(rbind,
                          lapply(all_phi,
                         function(mat){
                           apply(mat, 2, function(vec)poisbinom::rpoisbinom(n.sim, vec))
                         })) 
  C_samples <- split.data.frame(sampleC_perm, rep(1:n.sim, times = length(all_phi)))
  S_samples <- replicate(n.sim, apply(est_kappa, 2, function(x)sample(1:n.hmm, 1, prob = x)), simplify = FALSE)
  hessBeta_list <- mapply(
    function(C_samp, S_samp, tidn, X_i, Nvec, beta_vec, vbeta, mbeta, periods)
    {
      if(n.hmm > 1) {
        s_matrix <- t(model.matrix(~factor(S_samp, 1:n.hmm) - 1))
      } else {
        s_matrix <- matrix(1, ncol=periods)
      }
      tot_in_state <- rowSums(s_matrix)
      if(any(tot_in_state == 0.0)){
        warning("Some HMM states are empty; no standard errors will be returned for coefficients associated with them.")
      }  
      hess_tmp <- optimHess(c(beta_vec),alphaLBound,alphaGrad,
                            tot_nodes = Nvec,
                            c_t = t(C_samp),
                            x_t = X_i,
                            s_mat = s_matrix,
                            t_id = tidn,
                            var_beta = vbeta,
                            mu_beta = mbeta)
      vc_tmp <- Matrix::forceSymmetric(solve(hess_tmp))
      ev <- eigen(vc_tmp)$value
      if(any(ev<0)){
        vc_tmp <- vc_tmp - diag(min(ev)-1e-4, ncol(vc_tmp))
      }
      ch_vc <- chol(vc_tmp)
      return(t(ch_vc) %*% ch_vc)
    },
    C_samples, S_samples,
    MoreArgs = list(tidn = t_id_n,
                    X_i = X,
                    Nvec = n.nodes,
                    beta_vec = beta_coef, 
                    vbeta = var.beta, 
                    mbeta = mu.beta,
                    periods = n.periods),
    SIMPLIFY=FALSE)
  vcov_monad <- Reduce("+", hessBeta_list)/n.sim
  
  colnames(vcov_monad) <- rownames(vcov_monad) <- paste(rep(paste("State",1:n.hmm), each = prod(dim(beta_coef)[1:2])),
                                                        rep(colnames(beta_coef), each = nrow(beta_coef), times = n.hmm),
                                                        rep(rownames(beta_coef), times = n.blk*n.hmm),
                                                        sep=":")
  return(vcov_monad)
}



#' @rdname auxfuns
.e.pi <- function(alpha_list, kappa, C_mat = NULL){
  if(is.null(C_mat)){
    pi_l <- alpha_list
  } else {
    pi_l <- lapply(alpha_list, function(x) x + t(C_mat))
  }
  if(is.null(dim(kappa))){
    return(proportions(pi_l[[1]], 2))
  } else {
    n_states <- nrow(kappa)
    pi.states <- lapply(1:n_states,
                        function(m){
                          pi_l[[m]] * rep(kappa[m,], each=nrow(pi_l[[m]])) 
                        })
    return(proportions(Reduce("+", pi.states), 2))
  }
}


## ---------------------------------------------------------------------------------------------
## Node families
## ---------------------------------------------------------------------------------------------
## A fitted model has one family of nodes (unipartite networks: every node can send and
## receive) or two (bipartite networks: senders, then receivers). Node-level components of a
## unipartite fit carry no suffix (`MixedMembership`, `MonadCoef`, ...); those of a bipartite
## fit end in the number of the family (`MixedMembership1`, `MixedMembership2`, ...). Methods
## read them through these accessors, and so need not know which kind of model they are given.

## Number of node families
.nfam <- function(x){
  if(isTRUE(x$bipartite)) 2L else 1L
}

## Family that the receivers of a dyad belong to
.rfam <- function(x){
  .nfam(x)
}

.checkFam <- function(x, f){
  if(!(length(f) == 1L && f %in% seq_len(.nfam(x)))){
    stop("Model has ", .nfam(x), " node famil", ifelse(.nfam(x) == 1L, "y", "ies"), 
         "; 'f' must be a single value in 1:", .nfam(x), ".")
  }
}

## Node-level component of family `f`, e.g. .fam(fit, "MixedMembership", 2)
.fam <- function(x, field, f = 1){
  .checkFam(x, f)
  if(.nfam(x) == 1L) x[[field]] else x[[paste0(field, f)]]
}

## Monadic model frame of family `f`
.famdata <- function(x, f = 1){
  .checkFam(x, f)
  if(.nfam(x) == 1L) x$monadic.data else x$monadic.data[[f]]
}

## Monadic formula of family `f`, as a formula object (NULL if the model has none)
.famform <- function(x, f = 1){
  .checkFam(x, f)
  form <- if(.nfam(x) == 1L) x$forms$formula.monad else x$forms$formula.monad[[f]]
  if(!is.null(form) && !inherits(form, "formula")) form <- stats::as.formula(eval(form))
  form
}

## Name of the node identifier in the monadic data of family `f`
.famnode <- function(x, f = 1){
  .checkFam(x, f)
  if(.nfam(x) == 1L) x$forms$nodeID else x$forms$nodeID[[f]]
}

## Value of a per-family argument or control as a list with one element per family: a list
## is taken to hold one element per family, anything else is used for every family.
.perFamily <- function(x, n_fam, what){
  if(is.list(x) && !is.data.frame(x)){
    if(length(x) != n_fam){
      stop("'", what, "' must be a single value or a list with one element per family of nodes (", n_fam, ").")
    }
    return(x)
  }
  rep(list(x), n_fam)
}

## Per-family results under the names used in fitted objects: unsuffixed when there is
## a single family, suffixed with the family number otherwise.
.flattenFam <- function(fit, fields){
  res <- list()
  for(nm in names(fit)){
    if((nm %in% fields) && (length(fit[[nm]]) > 1L)){
      res[paste0(nm, seq_along(fit[[nm]]))] <- as.list(fit[[nm]])
    } else if(nm %in% fields){
      res[nm] <- as.list(fit[[nm]])
    } else {
      res[nm] <- list(fit[[nm]])
    }
  }
  return(res)
}

## ---------------------------------------------------------------------------------------------
## Data preparation
## ---------------------------------------------------------------------------------------------
## Missing values in the predictors of one dataset. "indicator method": missing values are set
## to zero, and an indicator `<variable>_missing` is added to the data and to the formula.
## "listwise deletion": incomplete observations are dropped.
.missHandle <- function(form, dat, method){
  pred <- all.vars(form[[length(form)]])
  if((length(pred) == 0L) || is.null(dat)){
    return(list(form = form, dat = dat))
  }
  if(identical(method, "indicator method")){
    miss <- apply(as.matrix(dat[,pred, drop = FALSE]), 2, function(x){length(na.omit(x))}) < nrow(dat)
    mvars <- names(miss[miss])
    if(length(mvars) > 0){
      m.ind <- apply(as.data.frame(dat[,mvars]), 2, function(x){
        ifelse(is.na(x), 1, 0)
      })
      colnames(m.ind) <- paste(mvars, "_missing", sep="")
      filled <- apply(as.data.frame(dat[,mvars]), 2, function(x){
        x[is.na(x)] <- 0
        return(x)
      })
      two_sided <- length(form) == 3L
      ## Fitted objects have always stored a single zero-filled dyadic predictor as a
      ## one-column matrix with this column name, and monadic ones as plain vectors;
      ## kept so that the stored model frames do not change
      if(two_sided){
        if(length(mvars) == 1L){
          colnames(filled) <- "data.dyad[, md]"
        }
        dat[,mvars] <- filled
      } else {
        dat[,mvars] <- as.vector(filled)
      }
      dat <- cbind(dat, m.ind)
      rhs <- paste(c(if(two_sided) all.vars(form)[-1] else all.vars(form), colnames(m.ind)), collapse = " + ")
      fc <- if(two_sided) paste(as.character(form[[2]]), "~", rhs) else paste("~", rhs)
      form <- as.formula(fc, env = environment(form))
    }
  }
  if(identical(method, "listwise deletion")){
    dat <- dat[apply(as.matrix(dat[,pred]), 1, function(x){!any(is.na(x))}),]
  }
  return(list(form = form, dat = dat))
}

## Model frame of the nodes of one family, restricted to the node-periods found in the dyadic
## data (`dntid`), and its "node@time" identifiers.
.monadData <- function(form, dat, timeID, nodeID, dntid, verbose){
  mfm <- do.call(model.frame, list(formula = form,
                                   data = dat,
                                   drop.unused.levels = TRUE,
                                   tid = as.name(timeID),
                                   nid = as.name(nodeID)))
  if(anyDuplicated(mfm[,c("(tid)","(nid)")])){
    stop("timeID and nodeID do not uniquely identify observations in data.monad.")
  }
  ntid <- do.call(paste, c(mfm[c("(nid)","(tid)")], sep="@"))
  if(!all(dntid %in% ntid))
    stop("Nodes in data.dyad missing from data.monad. Are node and time identifiers identical in data.dyad and data.monad?")
  match_ids <- ntid %in% dntid
  if(any(!match_ids)){
    if(verbose){
      cat("\tSome nodes in data.monad not present in data.dyad; dropping them.\n")
    }
    mfm <- mfm[match_ids, ]
    ntid <- do.call(paste, c(mfm[c("(nid)","(tid)")], sep="@"))
  }
  return(list(mf = mfm, id = ntid))
}

## ---------------------------------------------------------------------------------------------
## Post-processing
## ---------------------------------------------------------------------------------------------
## Monadic coefficients of one family on the original scale of the predictors: slopes are
## divided by the scale used to standardize, and the intercept is shifted accordingly.
.transfBeta <- function(coefs, n.hmm, mean_vec, sd_vec, n.blk, pred_names){
  res <- vapply(1:n.hmm,
                function(ind, coefs, sd_vec, mean_vec){
                  mat <- coefs[,,ind, drop=FALSE]
                  constx <- 1
                  mat[-constx, , 1] <- mat[-constx, , 1] / sd_vec[-constx]
                  if(length(constx)!=0){
                    mat[constx, ,1] <- mat[constx, ,1] - mean_vec[-constx] %*% mat[-constx, , 1]
                  }
                  return(mat)
                },
                array(0.0, c(length(pred_names), n.blk)),
                coefs = coefs,
                sd_vec = sd_vec,
                mean_vec = mean_vec)
  rownames(res) <- pred_names
  colnames(res) <- paste("Group",1:n.blk)
  return(res)
}

## Approximate variance-covariance matrix of blockmodel and dyadic coefficients, averaged over
## `n.sim` draws of the block memberships realized in each dyad. Each draw uses a random subset
## of the dyads (at least `min_samp`, or ten percent of them). `block_model` has sender blocks
## along its rows; `var_block` holds the matching prior variances. Returns the matrices of the
## two sets of parameters (that of the dyadic coefficients is NULL if there are none).
.vcovTheta <- function(send_phi, rec_phi, block_model, dyad_coef, Z, trials,
                       var_block, var_gamma, directed, n.sim, min_samp){
  z_samples <- replicate(n.sim, getZ(send_phi), simplify = FALSE)
  w_samples <- replicate(n.sim, getZ(rec_phi), simplify = FALSE)
  
  group_mat <- matrix(seq_along(block_model), nrow(block_model), ncol(block_model))
  lambda_vec <- c(c(var_block), var_gamma)
  mod_gamma <- c(c(block_model), dyad_coef)
  if(!directed){
    ## Blocks g,h and h,g share one parameter
    group_mat[upper.tri(group_mat)] <- group_mat[lower.tri(group_mat)]
    lambda_vec <- c(c(var_block[lower.tri(var_block, TRUE)]), var_gamma)
    mod_gamma <- c(c(block_model[lower.tri(block_model, TRUE)]), dyad_coef)
  } 
  Z_d <- t(Z)
  has_pred <- any(Z_d!=0)
  hessTheta_list <- mapply(
    function(send_samp, rec_samp)
    {
      n_samp <- min(ncol(Z_d), max(min_samp, floor(ncol(Z_d)*0.10)))
      samp_ind <- sample(1:ncol(Z_d), n_samp)
      tries <- 0
      if(has_pred){  
        while(any(apply(Z_d[,samp_ind,drop=FALSE], 1, stats::sd) == 0.0) & (tries < 100)){
          samp_ind <- sample(1:ncol(Z_d), n_samp)
          tries <- tries + 1
        }
      }
      if(tries >= 100){
        stop("Bad sample for dyadic vcov computation; too little variation in dyadic covariates.")
      }
      group_vec <- model.matrix(~factor(diag(t(send_samp[, samp_ind]) %*% group_mat %*% rec_samp[,samp_ind]), levels = unique(c(group_mat)))-1)
      mod_Z <- group_vec
      if(has_pred){
        mod_Z <- cbind(mod_Z, t(Z_d[,samp_ind, drop=FALSE]))
      }
      s_eta <- plogis(mod_Z %*% mod_gamma)
      D_mat <- diag(c(trials[samp_ind]*s_eta*(1-s_eta)))
      hess_tmp <- ((t(mod_Z) %*% D_mat %*% mod_Z) - diag(1/lambda_vec))*(ncol(Z_d)/n_samp)
      vc_tmp <- Matrix::forceSymmetric(solve(hess_tmp)) 
      ev <- eigen(vc_tmp)$value
      if(any(ev<0)){
        vc_tmp <- vc_tmp - diag(min(ev) - 1e-4, ncol(vc_tmp))
      }
      ch_vc <- chol(vc_tmp)
      return(t(ch_vc) %*% ch_vc)
    },
    z_samples, w_samples,
    SIMPLIFY = FALSE)
  vcovTheta <- Reduce("+", hessTheta_list)/n.sim
  
  n_b_par <- length(unique(c(group_mat)))
  res <- list(blockmodel = vcovTheta[1:n_b_par, 1:n_b_par, drop = FALSE],
              dyad = NULL)
  bm_names <- outer(rownames(block_model), colnames(block_model), paste, sep=":")
  colnames(res$blockmodel) <- rownames(res$blockmodel) <- if(directed){c(bm_names)}else{c(bm_names[lower.tri(bm_names, TRUE)])}
  if(length(dyad_coef) > 0){
    res$dyad <- vcovTheta[(n_b_par + 1):nrow(vcovTheta),
                          (n_b_par + 1):ncol(vcovTheta),
                          drop = FALSE]
    colnames(res$dyad) <- rownames(res$dyad) <- names(dyad_coef)
  }
  return(res)
}
