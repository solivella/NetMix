#' Predict edges based on estimated mmsbm model
#'
#' The function produces expected posterior edges based
#' on estimated parameters and (optionally new) predictor data. It can also return 
#' predicted mixed-memberships of nodes.
#'
#' @param object Object of class \code{mmsbm}.
#' @param new.data.dyad An optional \code{data.frame} object with dyadic predictors, and sender, receiver
#'     (and, for models with more than one time period, time) identifiers named as in the data used
#'     to estimate the model. Defaults to those data.
#' @param new.data.monad An optional \code{data.frame} object with monadic predictors, and node (and time) identifiers; 
#'     the node identifier can be left out when \code{type = "mm"}. 
#'     For bipartite networks, a list with one \code{data.frame} (or \code{NULL}, to keep the nodes used to estimate 
#'     the model) per family of nodes, senders first. 
#'     Mixed-memberships of nodes with new monadic data are predicted from the monadic predictors alone. 
#' @param forecast Boolean. Should prediction forecast into the future? Defaults to FALSE. If \code{TRUE},
#'     the time periods in the monadic data (the new data, if given) are taken to come, in order, after the last period 
#'     used in estimation, each one step of the hidden Markov chain after the one before.
#' @param type Character string. The default, "link", returns the linear predictor of edges (the log-odds of the 
#'     blockmodel, averaged over the mixed-memberships of sender and receiver, plus the effects of the dyadic predictors). 
#'     The alternative "response" returns its inverse logit. The alternative "mm" returns predicted mixed-membership vectors.
#' @param samples Integer. If larger than 1, predictions are computed for as many draws of the monadic and dyadic
#'     coefficients from normal distributions centered at their estimates, with the variance-covariance matrices 
#'     stored in the fitted object; the blockmodel is held at its estimate. Requires a model estimated with 
#'     \code{hessian = TRUE}. Defaults to 1: predictions based on the estimated coefficients.
#' @param ... \code{new.data.monad1} and \code{new.data.monad2} (senders, receivers) are accepted in place of
#'     \code{new.data.monad}; other arguments are ignored.
#'
#' @return For \code{type = "link"} and \code{type = "response"}, vector with one element per dyad: of
#'     length \code{nrow(object$dyadic.data)} if \code{new.data.dyad = NULL}, of length \code{nrow(new.data.dyad)} otherwise.
#'     For \code{type = "mm"}, matrix of predicted mixed-memberships, with one row per group and one column per row 
#'     of the monadic data (named \code{"node@time"} if the data identify their nodes). For bipartite networks, a list 
#'     of two such matrices named \code{MixedMembership1} (senders) and \code{MixedMembership2} (receivers). 
#'     If \code{samples > 1}, results have one more dimension, of length \code{samples}.
#'
#' @method predict mmsbm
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
#' ## Get in-sample predicted edge probabilities
#' lazega_preds <- predict(lazega_mmsbm, type = "response")
#'
#' ## Bipartite network: donations from business elites (senders)
#' ## to presidential campaigns (receivers), with the party of each
#' ## campaign as a predictor of its group memberships
#' data("elite_bipartite")
#' campaigns <- data.frame(Campaign = c("Clinton", "Dodd", "Giuliani",
#'                                      "McCain", "Obama", "Romney"),
#'                         Republican = c(0, 0, 1, 1, 0, 1))
#' elite_mmsbm <- mmsbm(Donated ~ 1,
#'                      list(~ 1, ~ Republican),
#'                      senderID = "Elite",
#'                      receiverID = "Campaign",
#'                      nodeID = list(NULL, "Campaign"),
#'                      data.dyad = elite_bipartite,
#'                      data.monad = list(NULL, campaigns),
#'                      bipartite = TRUE,
#'                      n.blocks = c(2, 2),
#'                      mmsbm.control = list(seed = 123,
#'                                           hessian = FALSE))
#'
#' ## In-sample predicted probabilities of a donation
#' elite_preds <- predict(elite_mmsbm, type = "response")
#' ## Mixed-memberships of each family of nodes
#' str(predict(elite_mmsbm, type = "mm"))
#' ## Mixed-memberships of two new campaigns, from their party alone.
#' ## New monadic data are a list with one element per family
#' new_campaigns <- data.frame(Campaign = c("New 1", "New 2"),
#'                             Republican = c(0, 1))
#' predict(elite_mmsbm,
#'         new.data.monad = list(NULL, new_campaigns),
#'         type = "mm")$MixedMembership2
#'



predict.mmsbm <- function(object,
                          new.data.dyad = NULL,
                          new.data.monad  = NULL,
                          forecast = FALSE,
                          type = c("link", "response","mm"),
                          samples = 1,
                          ...)
{
  type <- match.arg(type)
  if(!(isTRUE(forecast) || isFALSE(forecast))){
    stop("'forecast' must be TRUE or FALSE.")
  }
  if(!((length(samples) == 1L) && is.numeric(samples) && (samples >= 1) && (samples %% 1 == 0))){
    stop("'samples' must be a positive integer.")
  }
  fams <- seq_len(.nfam(object))
  rf <- .rfam(object)
  new.data.monad <- .newMonad(object, new.data.monad, list(...), "predict()")
  monad <- lapply(fams, function(f).predMonad(object, f, new.data.monad[[f]]))

  ## Monadic coefficients (estimates, or draws from their sampling distribution), and
  ## the expected mixed-memberships they imply for every node
  beta <- lapply(fams, function(f){
    vc <- .fam(object, "vcov_monad", f)
    if(samples > 1){
      .needVcovMonad(object, vc, f, "Sampling regression coefficients (samples > 1) requires")
    }
    .coefDraws(.fam(object, "MonadCoef", f), vc, samples)
  })
  ## Hidden Markov state probabilities of every period. With forecast = TRUE the periods that
  ## are forecast are those of the new monadic data: a family of nodes without new data keeps
  ## the periods of the model, and the probabilities estimated for them (without any new data, 
  ## every period of the data used in estimation is forecast)
  times <- lapply(monad, function(m)m$data[,m$tid])
  is_new <- !vapply(new.data.monad, is.null, TRUE)
  ahead <- forecast & (is_new | !any(is_new))
  kappa <- list(if(any(!ahead)) .predKappa(object, times[!ahead], "none"),
                if(any(ahead)) .predKappa(object, times[ahead], "all"))
  p <- lapply(fams, function(f){
    kappa_f <- kappa[[ahead[f] + 1L]][,as.character(times[[f]]), drop = FALSE]
    lapply(beta[[f]], function(b){
      .e.pi(.compute.alpha(monad[[f]]$X, b), kappa_f, monad[[f]]$C_mat)
    })
  })
  if(type == "mm"){
    ## Columns are named as the mixed-memberships of the fitted model are: "node@time" (new
    ## monadic data that do not identify their nodes: after their rows)
    mm <- lapply(fams, function(f){
      res <- if(samples == 1) p[[f]][[1]] else simplify2array(p[[f]])
      nodes <- if(.hasNodeID(monad[[f]])){
        paste(monad[[f]]$data[,monad[[f]]$nid], monad[[f]]$data[,monad[[f]]$tid], sep = "@")
      } else {
        rownames(monad[[f]]$data)
      }
      dimnames(res) <- c(list(paste("Group", seq_len(nrow(res))), nodes),
                         if(samples > 1) list(NULL))
      res
    })
    if(length(fams) == 1L){
      return(mm[[1]])
    }
    names(mm) <- paste0("MixedMembership", fams)
    return(mm)
  }

  dyad <- .predDyad(object, new.data.dyad)
  ind <- .dyadNodes(object, dyad, monad[c(1L, rf)])
  if(anyNA(unlist(ind))){
    warning("Some nodes in the dyadic data are not in the monadic data; predictions for their dyads are missing.")
  }
  gamma <- .coefDraws(object$DyadCoef, object$vcov_dyad, samples)
  n_dyad <- nrow(dyad$X)
  eta_dyad <- vapply(seq_len(samples),
                     function(j){
                       eta <- .blockTerm(p[[1]][[j]][,ind$s, drop = FALSE],
                                         p[[rf]][[j]][,ind$r, drop = FALSE],
                                         object$BlockModel)
                       c(eta + c(dyad$X %*% c(0, gamma[[j]])))
                     },
                     numeric(n_dyad))
  eta_dyad <- if(samples == 1) c(eta_dyad) else matrix(eta_dyad, n_dyad, samples)
  if(type == "link"){
    return(eta_dyad)
  } else {
    return(plogis(eta_dyad))
  }
}
