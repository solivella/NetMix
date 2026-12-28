#' Simulate a complete sociomatrix from an \code{mmsbm} object
#'
#' The function generates one sample network from the posterior predictive of the model represented by a fitted \code{mmsbm} object.
#'
#' @param object An object of class \code{mmsbm}, a result of a call to \code{mmsbm}
#' @param nsim Number of networks to simulate
#' @param seed RNG seed.
#' @param new.data.dyad An optional \code{data.frame} object. If not \code{NULL}, use these 
#'                      dyadic predictor values instead of those used to fit the original model. For models with 
#'                      a binomial outcome, it must include the number of trials of every dyad (the variable given 
#'                      as \code{trialsID} to \code{mmsbm}).
#' @param new.data.monad An optional \code{data.frame} object. See \code{new.data.dyad}. For bipartite
#'                       networks, a list with one \code{data.frame} (or \code{NULL}) per family of nodes, senders first. 
#' @param ... Currently ignored
#' 
#' @details Each simulated network is obtained by sampling, in turn, a hidden Markov state for every time period,
#'          a mixed-membership vector for every node (from its posterior distribution given the sampled state or, for 
#'          nodes in \code{new.data.monad}, from the distribution implied by their monadic predictors), the 
#'          groups that the sender and the receiver of every dyad instantiate, and the edges themselves. This holds for
#'          nodes of both families in bipartite networks. Time periods after the last one used to estimate the model 
#'          can be simulated if time is numeric.
#' 
#' @return List of length \code{nsim} of simulated networks. 
#'         If \code{new.data.dyad = NULL}, each element is a vector of length \code{nrow(object$dyadic.data)}. 
#'         Else, vector of length \code{nrow(new.data.dyad)}. Elements are zero or one or, for models with a 
#'         binomial outcome (\code{trialsID}), a number of successes out of the trials of each dyad. 
#'         If \code{seed} is not NULL, return object includes its value as attribute "seed".
#' @method simulate mmsbm
#'
#' @author Santiago Olivella (olivella@@unc.edu), Adeline Lo (aylo@@wisc.edu), Tyler Pratt (tyler.pratt@@yale.edu), Kosuke Imai (imai@@harvard.edu)
#' 
#' @examples 
#' library(NetMix)
#' ## Load datasets
#' data("lazega_dyadic")
#' data("lazega_monadic")
#' ## Estimate model with 2 groups
#' lazega_mmsbm <- mmsbm(SocializeWith ~ Coworkers,
#'                       ~  School + Practice + Status,
#'                       senderID = "Lawyer1",
#'                       receiverID = "Lawyer2",
#'                       nodeID = "Lawyer",
#'                       data.dyad = lazega_dyadic,
#'                       data.monad = lazega_monadic,
#'                       n.blocks = 2,
#'                       mmsbm.control = list(seed = 123, 
#'                                            conv_tol = 1e-2,
#'                                            hessian = FALSE))
#' 
#' ## Simulate 5 new networks
#' lazega_sim <- simulate(lazega_mmsbm, nsim = 5, seed = 123)
#' 

simulate.mmsbm <- function(object, 
                           nsim = 1,
                           seed = NULL,
                           new.data.dyad = NULL,
                           new.data.monad  = NULL, 
                           ...)
{
  if(!is.null(seed)){
    set.seed(seed)
  }
  fams <- seq_len(.nfam(object))
  rf <- .rfam(object)
  new.data.monad <- .newMonad(object, new.data.monad)
  dyad <- .predDyad(object, new.data.dyad)
  monad <- lapply(fams, function(f).predMonad(object, f, new.data.monad[[f]]))
  ind <- .dyadNodes(dyad, monad[c(1L, rf)])
  if(anyNA(unlist(ind))){
    stop("Some nodes in the dyadic data are not in the monadic data.")
  }
  gamma <- c(0, object$DyadCoef)
  if(!is.null(object$forms$trialsID) && is.null(dyad$trials)){
    stop("The model has a binomial outcome: 'new.data.dyad' must include the number of trials of every dyad, in a variable named '",
         object$forms$trialsID, "'.")
  }
  trials <- if(is.null(dyad$trials)) 1 else dyad$trials
  n_dyad <- nrow(dyad$X)
  n_states <- nrow(object$Kappa)
  alpha_mats <- lapply(fams, function(f){
    .compute.alpha(monad[[f]]$X, .fam(object, "MonadCoef", f))
  })
  
  ## One hidden Markov chain for all families of nodes. Periods after the last one 
  ## in the model are reached by running the chain forward.
  times <- lapply(monad, function(m)m$data[,m$tid])
  unique_t <- unique(do.call(c, times))
  last_t <- colnames(object$Kappa)[ncol(object$Kappa)]
  draw_state <- function(x){
    if(as.character(x) %in% colnames(object$Kappa)){
      return(rmultinom(1, 1, object$Kappa[,as.character(x)]))
    }
    if(n_states == 1L){
      return(1)
    }
    steps <- suppressWarnings(as.numeric(as.character(x)) - as.numeric(last_t))
    if(is.na(steps)){
      stop("Time periods that are not in the estimated model can only be simulated if time is numeric.")
    }
    if(steps < 0){
      stop("Backcasting not supported.")
    }
    new_kappa <- object$Kappa[,ncol(object$Kappa)] %*% .mpower(round(object$TransitionKernel, 10), steps)
    return(rmultinom(1, 1, new_kappa))
  }
  
  res <- lapply(seq_len(nsim), function(n){
    states <- matrix(unlist(lapply(seq_along(unique_t), function(i)draw_state(unique_t[i]))),
                     nrow = n_states)
    p <- lapply(fams, function(f){
      n_blk <- .fam(object, "n_blocks", f)
      states_ind <- states[,match(times[[f]], unique_t), drop = FALSE]
      ## apply() returns a plain vector for a family with a single block
      pi_l <- lapply(alpha_mats[[f]],
                     function(x){
                       matrix(apply(x + t(monad[[f]]$C_mat), 2,
                                    function(alpha){
                                      res <- rgamma(n_blk, alpha, 1)
                                      res/sum(res)}),
                              nrow = n_blk)})
      pi.states <- lapply(1:n_states,
                          function(m){
                            pi_l[[m]] * rep(states_ind[m,], each=nrow(pi_l[[m]])) 
                          })
      Reduce("+", pi.states)
    })
    
    z <- getZ(p[[1]][,ind$s, drop = FALSE])
    w <- getZ(p[[rf]][,ind$r, drop = FALSE])
    
    eta_dyad <- array(0.0, n_dyad) 
    for(i in seq_len(n_dyad)){ 
      eta_dyad[i] <- z[,i] %*% object$BlockModel %*% w[,i]
    }
    eta_dyad <- eta_dyad + c(dyad$X %*% gamma)
    
    probs <- plogis(eta_dyad)
    res_int  <- rbinom(length(probs), trials, probs)
    return(res_int)
  })
  if(!is.null(seed)){
    attr(res, "seed") <- seed
  }
  return(res)
}
