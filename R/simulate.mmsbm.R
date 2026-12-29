#' Simulate a complete sociomatrix from an \code{mmsbm} object
#'
#' The function generates sample networks from the posterior predictive of the model represented by a fitted \code{mmsbm} object.
#'
#' @param object An object of class \code{mmsbm}, a result of a call to \code{mmsbm}
#' @param nsim Number of networks to simulate. Defaults to 1.
#' @param seed RNG seed. Defaults to \code{NULL}: the current state of the RNG is used.
#' @param new.data.dyad An optional \code{data.frame} object. If not \code{NULL}, use these 
#'                      dyadic predictor values instead of those used to fit the original model. For models with 
#'                      a binomial outcome, it must include the number of trials of every dyad (the variable given 
#'                      as \code{trialsID} to \code{mmsbm}).
#' @param new.data.monad An optional \code{data.frame} object. See \code{new.data.dyad}. For bipartite
#'                       networks, a list with one \code{data.frame} (or \code{NULL}) per family of nodes, senders first. 
#'                       Every node in the dyadic data must be in the monadic data (those used to estimate the model 
#'                       or, for nodes with new monadic data, these). 
#' @param ... \code{new.data.monad1} and \code{new.data.monad2}, the names under which earlier development versions took the 
#'     new monadic data of senders and of receivers, are accepted in place of \code{new.data.monad}. Other arguments are ignored, 
#'     with a warning for named ones.
#' 
#' @details Each simulated network is obtained by sampling, in turn, a hidden Markov state for every time period,
#'          a mixed-membership vector for every node (from its posterior distribution given the sampled state or, for 
#'          nodes in \code{new.data.monad}, from the distribution implied by their monadic predictors), the 
#'          groups that the sender and the receiver of every dyad instantiate, and the edges themselves. This holds for
#'          nodes of both families in bipartite networks. 
#'          
#'          Time periods in the data that are not among those used to estimate the model are taken to come after the last of them, 
#'          and their hidden Markov states are drawn by running the chain forward: the first such period is one step of the 
#'          chain after the last period of the model, the second two steps after it, and so on. They are taken in increasing order (in the 
#'          order in which they appear if they are character strings or factors that are not ordered), over the data of both 
#'          families of nodes in bipartite networks; as in estimation, gaps between the labels of periods are ignored. 
#'          This is the rule \code{\link{predict.mmsbm}} follows with \code{forecast = TRUE}, which treats every period in its 
#'          new data as coming after the model's last one. Numeric periods or dates that are not in the model and precede its last 
#'          period are an error. Periods labelled by character strings or factors cannot be checked in this way: every label 
#'          that is not in the model is taken as a later period, and a message lists the periods so treated. 
#' 
#' @return List of length \code{nsim} of simulated networks. 
#'         If \code{new.data.dyad = NULL}, each element is a vector of length \code{nrow(object$dyadic.data)}. 
#'         Else, vector of length \code{nrow(new.data.dyad)}. Elements are zero or one or, for models with a 
#'         binomial outcome (\code{trialsID}), a number of successes out of the trials of each dyad. 
#'         They are \code{NA} for dyads of \code{new.data.dyad} that lack a value of a dyadic predictor (or their number 
#'         of trials), and for the dyads of a node that lacks a value of a monadic predictor in \code{new.data.monad}, 
#'         whose mixed-membership cannot be computed. A missing value of a predictor has this effect unless the model 
#'         has an indicator of missing values for that predictor; it has none when it was estimated with 
#'         \code{missing = "listwise deletion"}, or when the predictor had no missing values in the data it was 
#'         estimated on. \code{\link{predict.mmsbm}} returns \code{NA} for the same dyads. 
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
#'                                            svi = FALSE,
#'                                            conv_tol = 1e-2,
#'                                            hessian = FALSE))
#' 
#' ## Simulate 5 new networks
#' lazega_sim <- simulate(lazega_mmsbm, nsim = 5, seed = 123)
#' 
#' ## Bipartite network: donations from business elites (senders)
#' ## to presidential campaigns (receivers)
#' data("elite_bipartite")
#' elite_mmsbm <- mmsbm(Donated ~ 1,
#'                      senderID = "Elite",
#'                      receiverID = "Campaign",
#'                      data.dyad = elite_bipartite,
#'                      bipartite = TRUE,
#'                      n.blocks = c(2, 2),
#'                      mmsbm.control = list(seed = 123,
#'                                           hessian = FALSE))
#' 
#' ## Simulate 5 networks of donations
#' elite_sim <- simulate(elite_mmsbm, nsim = 5, seed = 123)
#' ## Observed and simulated numbers of donations
#' sum(elite_bipartite$Donated)
#' sapply(elite_sim, sum)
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
  new.data.monad <- .newMonad(object, new.data.monad, list(...), "simulate()")
  dyad <- .predDyad(object, new.data.dyad)
  monad <- lapply(fams, function(f).predMonad(object, f, new.data.monad[[f]]))
  ind <- .dyadNodes(object, dyad, monad[c(1L, rf)])
  if(anyNA(unlist(ind))){
    stop("Some nodes in the dyadic data are not in the monadic data.")
  }
  if(!is.null(object$forms$trialsID) && is.null(dyad$trials)){
    stop("The model has a binomial outcome: 'new.data.dyad' must include the number of trials of every dyad, in a variable named '",
         object$forms$trialsID, "'.")
  }
  setup <- .simSetup(object, dyad, monad, ind)
  res <- lapply(seq_len(nsim), function(n).simDraw(setup)$Y)
  if(!is.null(seed)){
    attr(res, "seed") <- seed
  }
  return(res)
}

## What every network simulated from a fitted model is drawn from: for each family of nodes,
## the concentrations that the monadic coefficients give its nodes in every hidden Markov state
## (`alpha`) and their counts of group instantiations (`counts`; groups along rows); the
## probabilities of the states in every period (`kappa`); the positions of the sender and of
## the receiver of every dyad among the nodes (`ind`); the part of the linear predictor that
## comes from the dyadic predictors (`eta_dyad`) and the numbers of trials. `dyad` and `monad`
## are the results of .predDyad() and of .predMonad() for each family, and `ind` that of
## .dyadNodes().
.simSetup <- function(object, dyad, monad, ind){
  fams <- seq_len(.nfam(object))
  times <- lapply(monad, function(m)as.character(m$data[,m$tid]))
  unique_t <- unique(unlist(times))
  ## One hidden Markov chain for all families of nodes. Periods that are not in the model 
  ## are reached by running the chain forward from its last period.
  kappa <- .predKappa(object, lapply(monad, function(m)m$data[,m$tid]), "new")[,unique_t, drop = FALSE]
  list(n_blocks = lapply(fams, function(f).fam(object, "n_blocks", f)),
       alpha = lapply(fams, function(f).compute.alpha(monad[[f]]$X, .fam(object, "MonadCoef", f))),
       counts = lapply(monad, function(m)t(m$C_mat)),
       kappa = kappa,
       ## Period of every node, as a column of `kappa`
       period = lapply(times, match, unique_t),
       ind = ind,
       block = object$BlockModel,
       eta_dyad = c(dyad$X %*% c(0, object$DyadCoef)),
       trials = if(is.null(dyad$trials)) 1 else dyad$trials)
}

## One network drawn from the model described by `setup` (a result of .simSetup()): a hidden
## Markov state for every period, a mixed-membership vector for every node, the groups that
## the sender and the receiver of every dyad instantiate, and the edges. With `counts = TRUE`
## the membership of a node is drawn from its posterior distribution given the edges that the
## model was estimated on (its concentrations plus its counts of group instantiations), as
## simulate() does; with `counts = FALSE`, from the Dirichlet distribution that its monadic
## predictors give it, which is what the model says of a network that has not been observed.
## Returns the edges (`Y`) and the memberships that were drawn (`MixedMembership`: for each
## family, groups along rows and nodes along columns).
.simDraw <- function(setup, counts = TRUE){
  fams <- seq_along(setup$alpha)
  rf <- length(fams)
  n_states <- nrow(setup$kappa)
  states <- matrix(apply(setup$kappa, 2, function(prob)rmultinom(1, 1, prob)), nrow = n_states)
  p <- lapply(fams, function(f){
    n_blk <- setup$n_blocks[[f]]
    states_ind <- states[,setup$period[[f]], drop = FALSE]
    ## apply() returns a plain vector for a family with a single block
    pi_l <- lapply(setup$alpha[[f]],
                   function(x){
                     matrix(apply(if(counts) x + setup$counts[[f]] else x, 2,
                                  function(alpha){
                                    ## No draw for a node whose predictors are missing
                                    if(anyNA(alpha)){
                                      return(rep(NA_real_, n_blk))
                                    }
                                    res <- rgamma(n_blk, alpha, 1)
                                    ## With very small concentrations every draw can underflow to zero.
                                    ## In that limit the node belongs to a single group, which is drawn
                                    ## with probabilities proportional to the concentrations
                                    if((sum(res) == 0) && any(alpha > 0)){
                                      res[sample.int(n_blk, 1, prob = alpha)] <- 1
                                    }
                                    res/sum(res)}),
                            nrow = n_blk)})
    pi.states <- lapply(1:n_states,
                        function(m){
                          pi_l[[m]] * rep(states_ind[m,], each=nrow(pi_l[[m]])) 
                        })
    Reduce("+", pi.states)
  })
  
  z <- getZ(p[[1]][,setup$ind$s, drop = FALSE])
  w <- getZ(p[[rf]][,setup$ind$r, drop = FALSE])
  
  eta_dyad <- .blockTerm(z, w, setup$block) + setup$eta_dyad
  ## A node whose mixed-membership is missing (missing predictor values in new monadic data
  ## of a model fitted by listwise deletion, or concentrations that are all zero or not
  ## finite) instantiates no group: no edge is simulated
  no_group <- (colSums(z) == 0) | (colSums(w) == 0)
  
  probs <- plogis(eta_dyad)
  trials <- setup$trials
  ## Nor is one simulated for a dyad without a value of a dyadic predictor or without its 
  ## number of trials (in new dyadic data)
  no_tie <- no_group | is.na(probs) | is.na(rep_len(trials, length(probs)))
  if(!any(no_tie)){
    return(list(Y = rbinom(length(probs), trials, probs), MixedMembership = p))
  }
  res_int <- rep(NA_integer_, length(probs))
  res_int[!no_tie] <- rbinom(sum(!no_tie), rep_len(trials, length(probs))[!no_tie], probs[!no_tie])
  list(Y = res_int, MixedMembership = p)
}
