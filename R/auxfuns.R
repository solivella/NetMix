#' @name auxfuns
#' @title Internal functions and generics for \code{mmsbm} package
#' 
#' @description  These are various utilities and generic methods used by 
#' the main package function. 
#' 
#' @details These functions are meant for internal use only. In all of them, a network has one family of nodes 
#' (unipartite networks) or two (bipartite networks: senders, then receivers), and node-level arguments refer to 
#' the nodes of one family.
#' 
#' @param mat Numeric matrix.
#' @param X Numeric matrix; design matrix of monadic predictors.
#' @param beta Numeric array; array of coefficients associated with monadic predictors. 
#'             It is of dimensions Nr. Predictors by Nr. of Blocks by Nr. of HMM states.
#' @param alpha_list List of mixed-membership parameter matrices. 
#' @param kappa Numeric matrix; matrix of marginal HMM state probabilities, with a row per state and a column per node.
#' @param C_mat Numeric matrix; matrix of posterior counts of block instantiations per node (zeros for nodes without them). 
#' @param colPalette A function produced by \code{colorRamp}.
#' @param range The range of values to label the legend.
#' @param par Vector of parameter values.
#' @param tot_nodes Integer vector; number of times each node takes part in a dyad (as sender or as receiver).
#' @param c_t Numeric matrix; number of times each node instantiates each group (groups along rows, nodes along columns). Expected numbers, 
#'            which need not be whole, are used as they are.
#' @param x_t Numeric matrix; transposed monadic design matrices.
#' @param s_mat Numeric matrix; weight of each HMM state (rows) in each time period (columns): indicators of the state of every period, or 
#'              probabilities of the states.
#' @param t_id Integer vector; for each node, what time-period is it observed in? zero-indexed.
#' @param mu_beta,var_beta Numeric arrays; prior mean and variances of monadic coefficients.
#' @param orig Object to be transformed.
#' @param default Numeric value. Default of the prior parameter to be transformed, given to the predictors that \code{orig} has no value for.
#' @param default_missing Numeric value. Default of the prior parameter for the indicators of missing values (predictors whose names
#'                        end in \code{_missing}) that \code{orig} does not name. Defaults to \code{default}.
#' @param is_array Boolean. Is the object to be transformed an array?
#' @param des.mat Numeric matrix. Design matrix corresponding to transformed object.
#' @param nblock Number of groups in model, defaults to \code{NULL}.
#' @param nstate Number of hidden Markov states in model, defaults to \code{NULL}.
#' @param x,keep_const Internal arguments for matrix scaling.
#' @param y,d_id,pi_mat,directed Internal arguments for blockmodel approximation: edge values, matrix with the (zero-based) positions 
#'                               of the sender and the receiver of each dyad among the columns of \code{pi_mat}, matrix of mixed-memberships 
#'                               (groups along rows, nodes along columns), and whether the network is directed.
#' @param soc_mats,dyads,edges,nodes_pp,dyads_pp,n.blocks,periods,ctrl Internal arguments for MM computation.
#' @param bipartite Boolean. Does the network have two families of nodes (senders and receivers)?
#' @param fit_period Function of a period index (periods in increasing order of time) and a seed that fits a static model 
#'                   to that period; used to initialize mixed-memberships of bipartite networks observed over several periods.
#' @param beta_coef,n.blk,n.hmm,n.nodes,mu.beta,var.beta,est_kappa,t_id_n Additional internal arguments for covariance estimation.
#' @param what Character string; how the parameters or the control at hand are called in messages.
#' @param ... Numeric vectors; vectors of potentially different length to be cbind-ed.
#' 
#' @author Santiago Olivella (olivella@@unc.edu), Adeline Lo (aylo@@wisc.edu), Tyler Pratt (tyler.pratt@@yale.edu), Kosuke Imai (imai@@harvard.edu)
#'
#' @return See individual return section for each function:
#' \describe{
#'       \item{approxB}{Matrix of the proportion of ties between every pair of groups implied by the mixed-memberships in \code{pi_mat}, 
#'                      with the groups of receivers along rows and those of senders along columns.}
#'       \item{getZ}{Integer matrix with the dimensions of \code{pi_mat}: in every column, a one in the row of the group sampled 
#'                   with the probabilities in that column of \code{pi_mat}, and zeros elsewhere.}
#'       \item{alphaLBound}{Value of the negative of the part of the lower bound that depends on the monadic coefficients \code{par} 
#'                          of one family of nodes, their prior included.}
#'       \item{alphaGrad}{One-column matrix with the gradient of \code{alphaLBound} with respect to \code{par}.}
#'       \item{.cbind.fill}{Matrix of \code{cbind}'ed elements in \code{...}, with missing values in each vector filled with \code{NA}.}
#'       \item{.scaleVars}{Design matrix of the model frame \code{x}, with its predictors centered, and those with more than two 
#'                         distinct values divided by twice their standard deviation (without the intercept if \code{keep_const = FALSE}); 
#'                         centers and scales are returned as attributes.}
#'       \item{.transf_muvar}{Vector (or array, if \code{is_array}) of prior means or variances, with an element for every 
#'                            predictor in \code{des.mat} (and every group and hidden Markov state).}
#'       \item{.bar.legend}{Called for its side effect: adds a color legend to the current plot.}
#'       \item{.transf}{Matrix with transformed mixed-membership vectors along its rows, s.t. no element is equal to 0.0 or 1.0.}
#'       \item{.compute.alpha}{List of predicted alpha matrices, one element per HMM state.}
#'       \item{.e.pi}{Matrix of predicted mixed-membership vectors along its rows, with expectation computed over marginal 
#'                     distribution over HMM states for each time period.}
#'       \item{.initPi}{List of matrices of initial mixed-membership vectors (blocks along rows, a column named \code{node@time} per node 
#'                      and time period), one per family of nodes.}
#'       \item{.vcovBeta}{Approximate variance-covariance matrix of the monadic coefficients of one family of nodes: those in \code{beta_coef},
#'                        which must be the coefficients of the design matrix \code{X} that the priors refer to. It is the inverse of the 
#'                        Hessian of \code{alphaLBound} at \code{beta_coef}, given the expected counts in \code{C_mat} and the state 
#'                        probabilities in \code{est_kappa}; a matrix of \code{NA}, with a warning, when that Hessian is not positive 
#'                        definite.}
#'     }
#' 
#' @examples
#' library(NetMix)
#' ## Mixed-memberships of 5 nodes in 2 groups
#' set.seed(123)
#' pi_mat <- prop.table(matrix(runif(10), nrow = 2), 2)
#' ## Sample the group that each node instantiates
#' getZ(pi_mat)
#' ## Proportion of ties between groups, given the edges of 4 dyads
#' ## (nodes are identified by their zero-based position in pi_mat)
#' d_id <- cbind(c(0, 1, 2, 3), c(1, 2, 3, 4))
#' approxB(c(1, 0, 1, 1), d_id, pi_mat)
#' ## Objective of the monadic coefficients, and its gradient, for a model
#' ## with an intercept only, given the group counts of 3 nodes
#' c_t <- matrix(c(3, 1, 2, 2, 0, 4), nrow = 2)
#' alpha_args <- list(par = c(0, 0), tot_nodes = colSums(c_t), c_t = c_t,
#'                    x_t = matrix(1, 1, 3), s_mat = matrix(1, 1, 1),
#'                    t_id = rep(0, 3), var_beta = array(5, c(1, 2, 1)),
#'                    mu_beta = array(0, c(1, 2, 1)))
#' do.call(alphaLBound, alpha_args)
#' do.call(alphaGrad, alpha_args)
#' 
#' @rdname auxfuns
.cbind.fill<-function(...){
  nm <- list(...) 
  nm <- lapply(nm, as.matrix)
  rnames <- unique(unlist(lapply(nm, rownames)))
  mat <- matrix(NA, nrow = length(rnames), ncol = length(nm), 
                dimnames = list(rnames, seq_along(nm)))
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
.transf_muvar <- function(orig, default, is_array, des.mat, nblock=NULL, nstate=NULL, what="prior", default_missing = default){
  ## Every coefficient starts from the default; the indicators of missing values from theirs
  is_missing <- grepl("_missing$", colnames(des.mat))
  if(is_array){
    tmp <- array(default, c(ncol(des.mat), nblock, nstate))
    rownames(tmp) <- colnames(des.mat)
    tmp[is_missing,,] <- default_missing
  } else {
    tmp <- array(default, ncol(des.mat))
    names(tmp) <- colnames(des.mat)
    tmp[is_missing] <- default_missing
  }
  given <- if(is_array && !is.null(dim(orig))) rownames(orig) else names(orig)
  if(is.null(given)){
    if(length(orig) > 1){
      stop("'", what, "' holds several values, so ", if(is_array) "its rows" else "they", " must be named after the predictors ",
           "that they are for. Predictors in the model: ", paste(colnames(des.mat), collapse = ", "), ".")
    }
    ## A single value without a name is for every predictor, but not for the indicators of
    ## missing values, which are not predictors that the user specified
    given <- grep("_missing$", colnames(des.mat), value = TRUE, invert = TRUE)
  }
  unknown <- setdiff(given, colnames(des.mat))
  if(length(unknown) > 0){
    stop("'", what, "' is named after predictors that are not in the model: ", paste(unknown, collapse = ", "),
         ". Predictors in the model: ", paste(colnames(des.mat), collapse = ", "), ".")
  }
  if(anyDuplicated(given) > 0){
    stop("'", what, "' names a predictor more than once: ", paste(unique(given[duplicated(given)]), collapse = ", "), ".")
  }
  ## Beyond its rows (predictors), an array has one column per group and, if it has a third
  ## dimension, one layer per hidden Markov state (or a single layer, for all states): values
  ## of any other shape would be recycled into the wrong cells, or not fit at all
  shape <- dim(orig)
  if(is_array && (length(shape) > 1L)){
    if((length(shape) > 3L) || (shape[2] != nblock) || ((length(shape) == 3L) && !(shape[3] %in% c(1L, nstate)))){
      stop("'", what, "' is an array of dimensions ", paste(shape, collapse = " x "), ": it must have one row per predictor it is for, ",
           "one column per group (", nblock, ") and, optionally, a third dimension with one element per hidden Markov state (", nstate, ").")
    }
  }
  ## Values named after predictors are for those predictors only
  if(is_array){
    tmp[given,,] <- orig
  } else {
    tmp[given] <- orig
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
.vcovBeta <- function(C_mat, beta_coef, n.blk, n.hmm, n.nodes,
                      mu.beta, var.beta, est_kappa, t_id_n, X, what = "the monadic coefficients"){
  ## Inverse of the Hessian, at the estimate, of the objective that the coefficients were
  ## fitted to: alphaLBound() given the expected number of times that every node instantiates
  ## each group and the probabilities of the hidden Markov states. The Hessian is that of the
  ## gradient used in estimation (alphaGrad), by central differences. Nothing is drawn, so the
  ## result does not depend on the state of the random number generator, and leaves it alone.
  hess <- optimHess(c(beta_coef), alphaLBound, alphaGrad,
                    tot_nodes = n.nodes,
                    c_t = t(C_mat),
                    x_t = X,
                    s_mat = est_kappa,
                    t_id = t_id_n,
                    var_beta = var.beta,
                    mu_beta = mu.beta)
  ## At a maximum of the objective the Hessian of minus the objective is positive definite,
  ## and its inverse is the covariance matrix. Where it is not, the estimates are not at a
  ## maximum given these counts and state probabilities, and no curvature there measures
  ## their uncertainty: the matrix is returned as NA, with a warning, and is not altered to
  ## make it positive definite.
  finite <- all(is.finite(hess))
  ev <- if(finite) eigen(hess, symmetric = TRUE, only.values = TRUE)$values else NA_real_
  if(finite && (min(ev) > 1e-12 * max(abs(ev)))){
    vcov_monad <- solve(hess)
    vcov_monad <- (vcov_monad + t(vcov_monad)) / 2
  } else {
    vcov_monad <- matrix(NA_real_, length(beta_coef), length(beta_coef))
    warning(if(finite){
      paste0("The estimates of ", what, " are not at a maximum of their objective given the estimated memberships (the ",
             "Hessian of minus that objective is not positive definite at the estimates). This happens in stochastic fits ",
             "(svi = TRUE), whether or not they report convergence, and in fits that stop before converging. No standard ",
             "errors are returned for these coefficients (their covariance matrix is NA); fitting with svi = FALSE to a ",
             "tighter conv_tol usually gives them.")
    } else {
      paste0("The Hessian of the objective of ", what, " has values that are not finite at their estimates. No standard ",
             "errors are returned for these coefficients (their covariance matrix is NA).")
    }, call. = FALSE)
  }
  colnames(vcov_monad) <- rownames(vcov_monad) <- paste(rep(paste("State",1:n.hmm), each = prod(dim(beta_coef)[1:2])),
                                                        rep(colnames(beta_coef), each = nrow(beta_coef), times = n.hmm),
                                                        rep(rownames(beta_coef), times = n.blk*n.hmm),
                                                        sep=":")
  return(vcov_monad)
}

## Warns about the hidden Markov states that hold next to no period: the sum over periods of
## the probabilities of the state in `est_kappa` (states along rows) is below one half, the
## counterpart for probabilities of a state without any period. The monadic coefficients of
## such a state are informed by little data, and their covariance matrix approaches their
## prior covariance as that sum goes to zero. (With a single period mmsbm() has already said
## that the states cannot be told apart.)
.warnEmptyStates <- function(est_kappa){
  in_state <- rowSums(est_kappa)
  empty <- which(in_state < 0.5)
  if((length(empty) > 0) && (ncol(est_kappa) > 1)){
    warning("Hidden Markov state", if(length(empty) > 1) "s", " ", paste(empty, collapse = ", "),
            if(length(empty) > 1) " hold" else " holds", " next to no time period (expected number of periods in ",
            if(length(empty) > 1) "these states: " else "this state: ", paste(signif(in_state[empty], 2), collapse = ", "),
            "). The monadic coefficients of such a state are informed by little data, and by their prior alone as that ",
            "number goes to zero: only then do their standard errors approach the prior standard deviations.",
            call. = FALSE)
  }
}


## Inverse of the Hessian `hess` of a negative log posterior, as a covariance matrix. Where
## the inverse is not positive definite (the point the Hessian was computed at is not a
## minimum, given the draw of the latent variables behind it), it is made so by adding to
## every variance what the lowest eigenvalue lacks; `repaired` tells whether that was done.
.pdInverse <- function(hess){
  vc <- Matrix::forceSymmetric(solve(hess))
  ev <- eigen(vc)$values
  repaired <- any(ev < 0)
  if(repaired){
    vc <- vc - diag(min(ev) - 1e-4, ncol(vc))
  }
  ch_vc <- chol(vc)
  list(vc = t(ch_vc) %*% ch_vc, repaired = repaired)
}

## Warns if any of the covariance matrices in `draws` (results of .pdInverse(), one per draw
## of the latent variables) had to be made positive definite; `what` names the parameters
.warnRepaired <- function(draws, what){
  n_repaired <- sum(vapply(draws, function(x)x$repaired, TRUE))
  if(n_repaired > 0){
    warning("The inverse Hessian of ", what, " was not positive definite in ", n_repaired, " of the ", length(draws),
            " draws of the latent variables used to approximate their covariance matrix (control 'se_sim'). ",
            "In those draws it was made so by adding a constant to every variance: the standard errors of these ",
            "coefficients are inflated, by an amount that depends on the draws.", call. = FALSE)
  }
}

#' @rdname auxfuns
.e.pi <- function(alpha_list, kappa, C_mat){
  pi.states <- lapply(seq_len(nrow(kappa)),
                      function(m){
                        pi_m <- alpha_list[[m]] + t(C_mat)
                        pi_m * rep(kappa[m,], each=nrow(pi_m)) 
                      })
  return(proportions(Reduce("+", pi.states), 2))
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
    stop("Model has ", .nfam(x), " node famil", 
         ifelse(.nfam(x) == 1L, "y; 'family' can only be 1.", "ies; 'family' must be 1 (senders) or 2 (receivers)."))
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

## Monadic formula of family `f`, as it was used in estimation
.famform <- function(x, f = 1){
  .checkFam(x, f)
  .usedFormula(if(.nfam(x) == 1L) x$forms$formula.monad else x$forms$formula.monad[[f]],
               rownames(.fam(x, "MonadCoef", f)))
}

## Dyadic formula of the model, as it was used in estimation
.dyadform <- function(x){
  .usedFormula(x$forms$formula.dyad, names(x$DyadCoef))
}

## Formula kept in a fitted object. It is the one used in estimation, unless the model was
## fitted with a version of the package before 0.3.0. Those kept formulas as they were written
## in the call to mmsbm(): not evaluated (a formula given through a variable is looked up from
## the global environment; none means no predictors), and without the indicators of missing
## values that the model has coefficients for (`coef_names`), which are added here.
.usedFormula <- function(form, coef_names){
  if(is.null(form)){
    form <- ~ 1
  }
  if(!inherits(form, "formula")){
    form <- stats::as.formula(eval(form, globalenv()))
  }
  miss <- setdiff(grep("_missing$", coef_names, value = TRUE), attr(terms(form), "term.labels"))
  if(length(miss) > 0){
    form <- update(form, paste(c("~ .", miss), collapse = " + "))
  }
  form
}

## Variables of the monadic formula of family `f` as they were evaluated in estimation (NULL
## in objects fitted with versions of the package that did not keep them)
.fampredvars <- function(x, f = 1){
  .checkFam(x, f)
  if(.nfam(x) == 1L) x$forms$predvars.monad else x$forms$predvars.monad[[f]]
}

## Name of the node identifier in the monadic data of family `f`
.famnode <- function(x, f = 1){
  .checkFam(x, f)
  if(.nfam(x) == 1L) x$forms$nodeID else x$forms$nodeID[[f]]
}

## Value of a per-family argument or control as a list with one element per family: a list
## is taken to hold one element per family, anything else is used for every family. Values
## that describe the nodes or the predictors of one family (`recycle = FALSE`) cannot be
## shared, and must come as a list when there are several families.
.perFamily <- function(x, n_fam, what, recycle = TRUE){
  if(is.list(x) && !is.data.frame(x)){
    if(length(x) != n_fam){
      stop("'", what, "' must be ", if(recycle) "a single value or ", "a list with one element per family of nodes (", n_fam, ").")
    }
    return(x)
  }
  if(!recycle && !is.null(x) && (n_fam > 1L)){
    stop("'", what, "' must be a list with one element per family of nodes (senders, then receivers; NULL for a family ",
         "without values): its values are specific to a family.")
  }
  rep(list(x), n_fam)
}

## Name, in messages, of the element of a per-family argument or control that belongs to family `f`
.famLabel <- function(what, f, n_fam){
  if(n_fam == 1L) what else paste0(what, "[[", f, "]]")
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
## Time periods among the values `x` of a time variable, in the order in which the Markov chain
## runs through them: increasing, unless they are labels without an order of their own
## (character strings, factors that are not ordered), which are taken in the order in which
## they first appear
.periodOrder <- function(x){
  ut <- unique(x)
  if(!(is.character(ut) || (is.factor(ut) && !is.ordered(ut)))){
    ut <- sort(ut)
  }
  ut
}

## Missing values in the predictors of one dataset. "indicator method": missing values are set
## to zero (in a predictor that is not numeric, to a category of their own, "0"), and an
## indicator `<variable>_missing` is added to the data and, as one more term, to the formula
## (whose own terms are kept as written). "listwise deletion": incomplete observations are
## dropped.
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
      ## Each predictor is filled on its own, so that it keeps its type whatever the others are
      for(v in mvars){
        x <- dat[[v]]
        if(!(is.numeric(x) || is.logical(x))){
          x <- as.character(x)
        }
        x[is.na(x)] <- 0
        dat[[v]] <- x
      }
      dat <- cbind(dat, m.ind)
      new_terms <- paste(sprintf("`%s`", colnames(m.ind)), collapse = " + ")
      form <- update(form, as.formula(paste(if(length(form) == 3L) ". ~ . +" else "~ . +", new_terms)))
      ## A transformation in the formula must be able to take the zeros
      tt <- stats::delete.response(terms(form))
      evaluated <- model.frame(tt, dat, na.action = stats::na.pass)
      vars <- as.list(attr(tt, "variables"))[-1L]
      for(j in seq_along(vars)){
        filled_vars <- intersect(mvars, all.vars(vars[[j]]))
        if((length(filled_vars) > 0) && is.numeric(evaluated[[j]]) && !all(is.finite(evaluated[[j]]))){
          stop("The indicator method sets missing values of ", paste(filled_vars, collapse = ", "),
               " to zero, which gives non-finite values of ", names(evaluated)[j], ". Transform the variable in the data ",
               "instead of in the formula, or use missing = \"listwise deletion\".")
        }
      }
    }
  }
  if(identical(method, "listwise deletion")){
    dat <- dat[apply(as.matrix(dat[,pred]), 1, function(x){!any(is.na(x))}),]
  }
  return(list(form = form, dat = dat))
}

## Model frame of the nodes of one family, restricted to the node-periods found in the dyadic
## data (`dntid`), and its "node@time" identifiers. `what` is how the data are called in messages.
.monadData <- function(form, dat, timeID, nodeID, dntid, verbose, what = "data.monad"){
  mfm <- do.call(model.frame, list(formula = form,
                                   data = dat,
                                   drop.unused.levels = TRUE,
                                   tid = as.name(timeID),
                                   nid = as.name(nodeID)))
  if(anyDuplicated(mfm[,c("(tid)","(nid)")])){
    stop("timeID and nodeID do not uniquely identify observations in ", what, ".")
  }
  ntid <- do.call(paste, c(mfm[c("(nid)","(tid)")], sep="@"))
  if(!all(dntid %in% ntid))
    stop("Nodes in data.dyad missing from ", what, ". Are node and time identifiers identical in data.dyad and ", what, "?")
  match_ids <- ntid %in% dntid
  if(any(!match_ids)){
    if(verbose){
      cat("\tSome nodes in ", what, " not present in data.dyad; dropping them.\n", sep = "")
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
  ## vapply() returns a plain vector for a single predictor and a single block
  res <- array(res, c(length(pred_names), n.blk, n.hmm))
  rownames(res) <- pred_names
  colnames(res) <- paste("Group",1:n.blk)
  return(res)
}

## Variance-covariance matrix of the monadic coefficients of one family on the original scale
## of the predictors, given that of the coefficients of the standardized predictors (`vc`):
## the linear map of .transfBeta(), applied to the coefficients of every block and HMM state.
.transfVcovBeta <- function(vc, mean_vec, sd_vec, n.blk, n.hmm){
  ## A matrix that could not be computed (all NA, see .vcovBeta()) stays so
  if(anyNA(vc)){
    return(vc)
  }
  constx <- 1
  jac <- diag(1 / sd_vec, length(sd_vec))
  jac[constx, -constx] <- -mean_vec[-constx] / sd_vec[-constx]
  jac_all <- kronecker(diag(n.blk * n.hmm), jac)
  res <- jac_all %*% vc %*% t(jac_all)
  res <- (res + t(res)) / 2
  dimnames(res) <- dimnames(vc)
  return(res)
}

## Approximate variance-covariance matrix of blockmodel and dyadic coefficients, averaged over
## `n.sim` draws of the block memberships realized in each dyad. Each draw uses a random subset
## of the dyads (at least `min_samp`, or ten percent of them). `block_model` has sender blocks
## along its rows; `var_block` holds the matching prior variances. `Z`, `block_model`, `dyad_coef`
## and the prior variances are those of the standardized dyadic predictors, centered at `z_mean`
## and divided by `z_sd`; the result is for the coefficients on the original scale of the
## predictors. Returns the matrices of the two sets of parameters (that of the dyadic
## coefficients is NULL if there are none).
.vcovTheta <- function(send_phi, rec_phi, block_model, dyad_coef, Z, trials,
                       var_block, var_gamma, directed, n.sim, min_samp, z_mean, z_sd){
  ## Group drawn for the sender and for the receiver of every dyad in each draw, as its
  ## number (zero for a dyad without a draw): the draws of getZ(), in one integer per dyad
  ## where its indicators take one per dyad and group
  z_samples <- replicate(n.sim, .getZGroup(send_phi), simplify = FALSE)
  w_samples <- replicate(n.sim, .getZGroup(rec_phi), simplify = FALSE)
  
  group_mat <- matrix(seq_along(block_model), nrow(block_model), ncol(block_model))
  lambda_vec <- c(c(var_block), var_gamma)
  mod_gamma <- c(c(block_model), dyad_coef)
  if(!directed){
    ## Blocks g,h and h,g share one parameter
    group_mat[upper.tri(group_mat)] <- t(group_mat)[upper.tri(group_mat)]
    lambda_vec <- c(c(var_block[lower.tri(var_block, TRUE)]), var_gamma)
    mod_gamma <- c(c(block_model[lower.tri(block_model, TRUE)]), dyad_coef)
  } 
  group_par <- unique(c(group_mat))
  n_dyad <- nrow(Z)
  has_pred <- any(Z!=0)
  hessTheta_list <- mapply(
    function(send_samp, rec_samp)
    {
      n_samp <- min(n_dyad, max(min_samp, floor(n_dyad*0.10)))
      samp_ind <- sample(1:n_dyad, n_samp)
      tries <- 0
      if(has_pred){  
        while(any(apply(Z[samp_ind,,drop=FALSE], 2, stats::sd) == 0.0) & (tries < 100)){
          samp_ind <- sample(1:n_dyad, n_samp)
          tries <- tries + 1
        }
      }
      if(tries >= 100){
        stop("Bad sample for dyadic vcov computation; too little variation in dyadic covariates.")
      }
      ## Indicators of the blockmodel parameter behind each sampled dyad, from the blocks
      ## its sender and its receiver were drawn in
      mod_Z <- outer(group_mat[cbind(send_samp[samp_ind], rec_samp[samp_ind])], group_par, "==") * 1
      if(has_pred){
        mod_Z <- cbind(mod_Z, Z[samp_ind,,drop=FALSE])
      }
      s_eta <- plogis(mod_Z %*% mod_gamma)
      ## A sampled dyad whose group probabilities are not finite has no draw of its groups and
      ## no row in the design matrix. The computation stops when a single row is left, also
      ## when a single dyad was sampled: with more dyads sampled, R would recycle the weights
      ## of all of them along that row
      if(nrow(mod_Z) == 1){
        stop("Bad sample for dyadic vcov computation; a single dyad with finite group probabilities in a sample of ",
             length(samp_ind), " (see control dyad_vcov_samp).")
      }
      ## Weight of each sampled dyad in the information. The rows of the design matrix are
      ## multiplied by the weights: a diagonal matrix of them would have as many cells as the
      ## square of the number of sampled dyads
      w_dyad <- c(trials[samp_ind]*s_eta*(1-s_eta))
      ## Information in the sampled dyads, scaled up to all of them, plus the prior precision
      hess_tmp <- (t(mod_Z * w_dyad) %*% mod_Z) * (n_dyad/n_samp) + diag(1/lambda_vec, length(lambda_vec))
      return(.pdInverse(hess_tmp))
    },
    z_samples, w_samples,
    SIMPLIFY = FALSE)
  .warnRepaired(hessTheta_list, "the blockmodel and the dyadic coefficients")
  vcovTheta <- Reduce("+", lapply(hessTheta_list, function(x)x$vc))/n.sim
  
  n_b_par <- length(group_par)
  ## On the original scale, a dyadic coefficient is that of the standardized predictor over
  ## its scale, and every blockmodel parameter is shifted by the centers times these
  if(length(dyad_coef) > 0){
    jac <- diag(c(rep(1, n_b_par), 1 / z_sd), n_b_par + length(z_sd))
    jac[seq_len(n_b_par), n_b_par + seq_along(z_sd)] <- rep(-z_mean / z_sd, each = n_b_par)
    vcovTheta <- jac %*% vcovTheta %*% t(jac)
    vcovTheta <- (vcovTheta + t(vcovTheta)) / 2
  }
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

## ---------------------------------------------------------------------------------------------
## Data behind predictions and simulations (shared by predict(), simulate(), and gof())
## ---------------------------------------------------------------------------------------------
## Each of these takes either the data stored in the fitted object, or new data named as the
## data given to mmsbm(). Monadic data are handled one family of nodes at a time.

## New monadic data as a list with one element (possibly NULL) per family of nodes. `dots` are
## the other arguments of the calling method: the methods for bipartite fits of earlier
## development versions took the new monadic data of each family as `new.data.monad1` and
## `new.data.monad2`, which are still accepted; any other named argument is not used, and
## says so (it would otherwise be dropped without notice, and in-sample values returned).
.newMonad <- function(object, new.data.monad, dots = list(), caller = "predict()"){
  n_fam <- .nfam(object)
  old <- c("new.data.monad1", "new.data.monad2")
  ## (one that is passed as NULL, as a wrapper that always names both would, is not given)
  given <- intersect(old, names(dots)[!vapply(dots, is.null, TRUE)])
  if(length(given) > 0){
    if(!is.null(new.data.monad)){
      stop("New monadic data are given more than once: as 'new.data.monad' and as '", paste(given, collapse = "', '"), "'.")
    }
    if((n_fam == 1L) && ("new.data.monad2" %in% given)){
      stop("'new.data.monad2' is for the receivers of a bipartite network, a family of nodes that the model does not have.")
    }
    new.data.monad <- lapply(old[seq_len(n_fam)], function(nm)dots[[nm]])
    if(n_fam == 1L){
      new.data.monad <- new.data.monad[[1]]
    }
  }
  ignored <- setdiff(names(dots), c(old, ""))
  if(length(ignored) > 0){
    warning("Arguments that ", caller, " does not use for 'mmsbm' objects were ignored: ", paste(ignored, collapse = ", "), ".",
            call. = FALSE)
  }
  if(is.null(new.data.monad)){
    return(vector("list", n_fam))
  }
  if(is.data.frame(new.data.monad)){
    if(n_fam > 1L){
      stop("'new.data.monad' must be a list with one data frame (or NULL) per family of nodes.")
    }
    return(list(new.data.monad))
  }
  if(!(is.list(new.data.monad) && (length(new.data.monad) == n_fam))){
    stop("'new.data.monad' must be a data frame or, for bipartite networks, a list with one data frame (or NULL) per family of nodes.")
  }
  new.data.monad
}

## Name of the column holding time periods in new data, added if need be: data for a model
## of a single period need no time variable, and may be a copy of a stored model frame.
.newTime <- function(object, dat){
  static <- ncol(object$Kappa) == 1L
  tid <- object$forms$timeID
  if(!static && !is.null(tid) && (tid %in% colnames(dat))){
    return(list(data = dat, tid = tid))
  }
  if(!("(tid)" %in% colnames(dat))){
    if(!static){
      stop("Dynamic model estimated, but no timeID provided in new data.")
    }
    dat[["(tid)"]] <- rep(colnames(object$Kappa), nrow(dat))
  }
  list(data = dat, tid = "(tid)")
}

## Name of an identifier in new data: the one used to estimate the model or, in data
## laid out as a stored model frame, the name it has there
.newID <- function(dat, id, mf_id){
  if(!is.null(id) && (id %in% colnames(dat))) id else mf_id
}

## New data handled as the data used in estimation were by the "indicator method" for
## missing values: for every indicator `<variable>_missing` that the model has a coefficient
## for (`coef_names`) and the data lack, the indicator is added and the missing values of the
## variable are set to zero.
.missIndicators <- function(dat, coef_names){
  for(ind in grep("_missing$", coef_names, value = TRUE)){
    v <- sub("_missing$", "", ind)
    if(!(ind %in% colnames(dat)) && (v %in% colnames(dat))){
      miss <- is.na(dat[[v]])
      dat[[ind]] <- as.numeric(miss)
      if(!(is.numeric(dat[[v]]) || is.logical(dat[[v]]))){
        dat[[v]] <- as.character(dat[[v]])
      }
      dat[[v]][miss] <- 0
    }
  }
  dat
}

## Design matrix of the predictors in `form`, with the columns `coef_names`. `dat` holds
## either the variables in the formula or, as the model frames stored in fitted objects do,
## its evaluated terms (e.g. a column named "log(x)"). Terms are evaluated as they were in
## estimation: transformations that depend on the data they are given (e.g. poly(), scale(),
## splines) use the constants computed then (`predvars`, the "predvars" attribute of the
## terms of the model frame used in estimation, without the response), not ones recomputed
## from `dat`; and categorical predictors are given the levels they have in `stored`, that
## model frame, so that `dat` need not include all of them. Missing values are handled as they were in estimation if the model
## has indicators for them; otherwise rows with missing values are kept, with missing
## values: rows of the result match those of `dat`.
.designMatrix <- function(form, dat, stored, coef_names, what, predvars = NULL){
  dat <- .missIndicators(dat, coef_names)
  tt <- stats::delete.response(terms(form))
  if(length(predvars) == length(attr(tt, "variables"))){
    attr(tt, "predvars") <- predvars
  }
  term_vars <- vapply(as.list(attr(tt, "variables"))[-1L],
                      function(x){
                        paste(deparse(x, width.cutoff = 500L,
                                      backtick = !is.symbol(x) && is.language(x)), collapse = " ")
                      },
                      "")
  if(all(term_vars %in% colnames(dat))){
    mf <- dat[,term_vars, drop = FALSE]
  } else {
    mf <- model.frame(tt, dat, na.action = stats::na.pass)
  }
  for(v in intersect(term_vars, colnames(stored))){
    if(is.factor(stored[[v]]) || is.character(stored[[v]])){
      lev <- levels(as.factor(stored[[v]]))
      unknown <- setdiff(as.character(mf[[v]]), c(lev, NA))
      if(length(unknown) > 0){
        stop("Values of ", v, " in the ", what, " data that were not in the data used to estimate the model: ",
             paste(unknown, collapse = ", "), ".")
      }
      mf[[v]] <- factor(mf[[v]], levels = lev)
    }
  }
  attr(mf, "terms") <- tt
  X <- model.matrix(tt, mf)
  if(!setequal(colnames(X), coef_names)){
    stop("Predictors in the ", what, " data do not match the estimated coefficients (",
         paste(union(setdiff(colnames(X), coef_names), setdiff(coef_names, colnames(X))), collapse = ", "),
         ").")
  }
  X[,coef_names, drop = FALSE]
}

## Dyads to predict: data, names of its identifiers, design matrix (intercept first), and
## number of trials per dyad (NULL unless the model is binomial)
.predDyad <- function(object, new.data.dyad = NULL){
  if(is.null(new.data.dyad)){
    res <- list(data = object$dyadic.data, tid = "(tid)", sid = "(sid)", rid = "(rid)")
  } else {
    res <- .newTime(object, as.data.frame(new.data.dyad))
    res$sid <- .newID(res$data, object$forms$senderID, "(sid)")
    res$rid <- .newID(res$data, object$forms$receiverID, "(rid)")
  }
  res$X <- .designMatrix(.dyadform(object), res$data, object$dyadic.data, c("(Intercept)", names(object$DyadCoef)), "dyadic",
                         object$forms$predvars.dyad)
  if(!is.null(object$forms$trialsID)){
    res$trials <- res$data[[.newID(res$data, object$forms$trialsID, "(trialid)")]]
  }
  res
}

## Nodes of family `f` to predict memberships for: data, names of its identifiers, design
## matrix, and counts of group instantiations (none for nodes with new data). New data may
## lack the node identifier `nid`: memberships are predicted from the predictors alone.
.predMonad <- function(object, f, new.data.monad = NULL){
  coefs <- .fam(object, "MonadCoef", f)
  if(is.null(new.data.monad)){
    res <- list(data = .famdata(object, f), tid = "(tid)", nid = "(nid)",
                C_mat = .fam(object, "CountMatrix", f))
  } else {
    res <- .newTime(object, as.data.frame(new.data.monad))
    res$nid <- .newID(res$data, .famnode(object, f), "(nid)")
    res$C_mat <- matrix(0, ncol = .fam(object, "n_blocks", f), nrow = nrow(res$data))
  }
  res$X <- .designMatrix(.famform(object, f), res$data, .famdata(object, f), rownames(coefs), "monadic",
                         .fampredvars(object, f))
  res
}

## Do the monadic data `monad` of a family (a result of .predMonad()) identify their nodes?
.hasNodeID <- function(monad){
  monad$nid %in% colnames(monad$data)
}

## Position, in the monadic data of the families of senders and of receivers, of the
## nodes of every dyad. `monad` holds the results of .predMonad() for the two families;
## new monadic data must identify their nodes for dyads to be matched to them.
.dyadNodes <- function(object, dyad, monad){
  for(r in 1:2){
    if(!.hasNodeID(monad[[r]])){
      f <- c(1L, .rfam(object))[r]
      node_var <- if(is.null(.famnode(object, f))) "(nid)" else .famnode(object, f)
      stop("The new monadic data", if(.nfam(object) > 1L) paste(" of family", f), " must identify nodes in a column named '", 
           node_var, "'", if(identical(node_var, "nid")) " (the name they have in a model estimated without monadic data)", ".")
    }
  }
  node_ind <- function(id, m){
    match(paste(dyad$data[,id], dyad$data[,dyad$tid], sep = "@"),
          paste(m$data[,m$nid], m$data[,m$tid], sep = "@"))
  }
  list(s = node_ind(dyad$sid, monad[[1]]),
       r = node_ind(dyad$rid, monad[[2]]))
}

## Probabilities of the HMM states in each of the periods in `times` (a list with the periods of
## the nodes of each family), along columns named after the periods. Periods of the model
## have the probabilities estimated for them. Periods after its last one are reached by running
## the Markov chain forward from it: taken in their order (that of .periodOrder(), over all
## families), each is one step of the chain after the one before, whatever their labels; gaps
## between labels are ignored, as they are in estimation. `forecast` says which periods these
## are: "none" (a period that is not in the model is then an error), "all", or "new", those
## that are not in the model.
.predKappa <- function(object, times, forecast = c("none", "all", "new")){
  forecast <- match.arg(forecast)
  periods <- .periodOrder(do.call(c, unname(times)))
  labels <- as.character(periods)
  in_model <- labels %in% colnames(object$Kappa)
  ahead <- switch(forecast, none = rep(FALSE, length(labels)), all = rep(TRUE, length(labels)), new = !in_model)
  if(any(!ahead & !in_model)){
    stop("Time periods not in the estimated model: ", paste(labels[!ahead & !in_model], collapse = ", "),
         ". Use 'forecast' to predict periods after the last one.")
  }
  if(forecast == "new"){
    ## Labels that have an order must come after the last period of the model
    last <- colnames(object$Kappa)[ncol(object$Kappa)]
    before <- if(is.numeric(periods)){
      periods < suppressWarnings(as.numeric(last))
    } else if(inherits(periods, "Date")){
      periods < as.Date(last)
    } else {
      rep(FALSE, length(labels))
    }
    if(any(ahead & before, na.rm = TRUE)){
      stop("Backcasting not supported: time periods that are not in the estimated model must follow its last one (", last, 
           "). Not in the model: ", paste(labels[ahead & before], collapse = ", "), ".")
    }
    ## Other labels (character strings, factors) have no order that could be checked: any of
    ## them that is not in the model, a misspelled one included, is taken as a later period. 
    ## Say which ones are, where it matters (a single state has no chain to run forward).
    if(any(ahead) && !(is.numeric(periods) || inherits(periods, "Date")) && (nrow(object$Kappa) > 1L)){
      message("Time periods that are not in the estimated model are taken to follow its last one (", last, 
              "), in this order: ", paste(labels[ahead], collapse = ", "), ".")
    }
  }
  kappa <- matrix(1, nrow(object$Kappa), length(labels), dimnames = list(NULL, labels))
  kappa[,!ahead] <- object$Kappa[,labels[!ahead]]
  ## A single state has probability one in every period (and no transition kernel)
  if(nrow(kappa) > 1L){
    last_kappa <- object$Kappa[,ncol(object$Kappa)]
    ## A model with several states and a single period has no transitions (its kernel holds
    ## zeros): later periods keep the state probabilities of that period
    kernel <- object$TransitionKernel
    if(all(kernel == 0)){
      kernel <- diag(nrow(kernel))
    }
    for(t in which(ahead)){
      last_kappa <- last_kappa %*% kernel
      kappa[,t] <- last_kappa
    }
  }
  kappa
}

## Blockmodel term of the linear predictor of every dyad: the log-odds of a tie between the
## groups of its sender and of its receiver, averaged over the group memberships (or indicators)
## in the matching columns of `send` and `rec`. `block` has the groups of senders along rows.
.blockTerm <- function(send, rec, block){
  eta <- array(0.0, ncol(send))
  for(i in seq_along(eta)){
    eta[i] <- send[,i] %*% block %*% rec[,i]
  }
  eta
}

## Stops when the covariance matrix `vc` of the monadic coefficients of family `f` of model `x`
## is the matrix of NA that mmsbm() returns when it could not compute it (see .vcovBeta());
## `use` says what the matrix was needed for.
.needVcovMonad <- function(x, vc, f, use){
  if(!is.null(vc) && anyNA(vc)){
    stop(use, " the standard errors of the monadic coefficients", if(.nfam(x) > 1L) paste(" of family", f),
         ", which are not available for this model: mmsbm() returned no covariance matrix for them (it is NA), with a ",
         "warning. This happens when the estimates of these coefficients are not at a maximum of their objective given ",
         "the estimated memberships: in stochastic fits (svi = TRUE), whether or not they report convergence, and in fits ",
         "that stop before converging. Fitting with svi = FALSE to a tighter conv_tol usually gives them.", call. = FALSE)
  }
  invisible(vc)
}

## List of `samples` sets of coefficients shaped as `est`: the estimates themselves, or draws
## from a normal distribution with covariance `vc` centered at them
.coefDraws <- function(est, vc, samples){
  if((samples == 1) || (length(est) == 0L)){
    return(rep(list(est), samples))
  }
  if(is.null(vc)){
    stop("Sampling regression coefficients requires a model estimated with hessian = TRUE.")
  }
  draws <- MASS::mvrnorm(samples, c(est), vc)
  lapply(seq_len(samples), function(j){
    est[] <- draws[j,]
    est
  })
}

## ---------------------------------------------------------------------------------------------
## Helpers shared by other methods
## ---------------------------------------------------------------------------------------------
## Component `field` of every family of nodes, in a list named after `label`: as is when
## the model has a single family, followed by the number of the family otherwise.
.famList <- function(x, field, label = field){
  fams <- seq_len(.nfam(x))
  res <- lapply(fams, function(f).fam(x, field, f))
  names(res) <- paste0(label, if(length(fams) > 1L) fams)
  res
}

## Element `param` of the named list of parameter sets `sets`, or all of them
.pickParam <- function(sets, param){
  choices <- c(names(sets), "All")
  if(!(is.character(param) && (length(param) == 1L) && (param %in% choices))){
    stop("'param' must be one of ", paste0("\"", choices, "\"", collapse = ", "), ".")
  }
  if(param == "All") sets else sets[[param]]
}

## Averages, for every node of family `family`, of the values in `pred` (one per dyad of the
## model) over the dyads that the node takes part in, in any of the roles that the family
## plays. Named after the nodes.
.nodeAvg <- function(fm, pred, family){
  ## Identifiers are compared as labels: factors in the dyadic and in the monadic data need
  ## not have the same levels
  label <- function(x){
    if(is.factor(x)) as.character(x) else x
  }
  role_ids <- lapply(fm$dyadic.data[c("(sid)", "(rid)")[c(1L, .rfam(fm)) == family]], label)
  nodes <- unique(label(.famdata(fm, family)[,"(nid)"]))
  res <- sapply(nodes, function(x){
    mean(pred[Reduce("|", lapply(role_ids, function(id)id==x))])})
  names(res) <- nodes
  res
}

## Stops unless the packages that a plot needs are installed
.needPackage <- function(pkgs){
  for(pkg in pkgs){
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Package \"", pkg, "\" needed to produce requested plot. Please install it.",
           call. = FALSE)
    }
  }
}

## Aesthetic mapping to the variables named in `...`
.aesNames <- function(...){
  do.call(ggplot2::aes, lapply(list(...), as.name))
}
