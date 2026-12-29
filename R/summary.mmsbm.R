#' Summarize 'mmsbm' object
#'
#' The function summarizes the output of a dynMMSBM model object: its size, the estimated blockmodel and 
#' regression coefficients (with standard errors, if available), and the average memberships in latent groups 
#' and hidden Markov states.
#'
#' @param object An object of class \code{mmsbm}, a result of a call to \code{mmsbm}.
#' @param ... Currently ignored
#' @return List with named components, which is printed and returned invisibly:
#'     \describe{
#'       \item{Number of Dyads}{Total number of dyad-time period observations.}
#'       \item{Number of Blocks}{Number of latent groups included in the dynMMSBM model.}
#'       \item{Percent of Observations in Each Block}{Average membership in each latent group, across all node-time periods.}
#'       \item{Blockmodel Matrix}{Matrix of estimated edge formation probabilities between latent groups, with the groups
#'                        of senders along rows and those of receivers along columns.}
#'       \item{Monadic Coefficients}{Array of estimated coefficient values for monadic covariates. Has \code{n.blocks} columns,
#'                        and \code{n.hmmstates} slices. If the model was estimated with \code{hessian = TRUE}, a matrix 
#'                        of coefficients and their standard errors instead, with a row per coefficient named 
#'                        \code{State:Group:predictor}.}
#'       \item{Dyadic Coefficients}{Vector of estimated coefficient values for dyadic covariates, if any. If the model was 
#'                        estimated with \code{hessian = TRUE}, a matrix of coefficients and their standard errors instead.}
#'       \item{Markov State Probabilities}{Average HMM state probabilities across all time periods, for models with more 
#'                        than one HMM state.}
#'     }
#'     For bipartite models, the components that describe nodes are reported for each family of nodes (family 1 are
#'     the senders, family 2 the receivers): \code{Number of Family 1 Blocks}, \code{Number of Family 2 Blocks},
#'     \code{Percent of Observations in Each Family 1 Block}, \code{Percent of Observations in Each Family 2 Block}, 
#'     \code{Monadic Coefficients 1} and \code{Monadic Coefficients 2}.
#'     
#' @note The standard errors are approximate, and intervals built from them cover the true values less often than their 
#'       nominal level; see the Notes in \code{\link{mmsbm}} and \code{\link{vcov.mmsbm}}. Standard errors of the monadic 
#'       coefficients of a family of nodes are reported as \code{NA} when \code{\link{mmsbm}} could not compute them, which it 
#'       says in a warning when the model is estimated.
#'     
#' @method summary mmsbm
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
#'                                            hessian = TRUE))
#' 
#' ## Summarize estimated model
#' summary(lazega_mmsbm)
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
#' ## Results on nodes are reported for each family
#' elite_summary <- summary(elite_mmsbm)
#' names(elite_summary)
#' 

summary.mmsbm <- function(object, ...){
  fams <- seq_len(.nfam(object))
  ## Results on nodes are labelled by family only if the model has several
  several <- length(fams) > 1L
  block_lab <- if(several) paste0("Family ", fams, " ") else ""
  monad_lab <- paste0("Monadic Coefficients", if(several) paste0(" ", fams))
  per_family <- function(fun, labels){
    structure(lapply(fams, fun), names = labels)
  }
  summ <- c(list("Number of Dyads" = nrow(object$dyadic.data)),
            per_family(function(f)nrow(.fam(object, "MixedMembership", f)),
                       paste0("Number of ", block_lab, "Blocks")),
            per_family(function(f)rowMeans(.fam(object, "MixedMembership", f)),
                       paste0("Percent of Observations in Each ", block_lab, "Block")),
            list("Blockmodel Matrix" = exp(object$BlockModel) / (1 + exp(object$BlockModel))),
            per_family(function(f).fam(object, "MonadCoef", f), monad_lab))
  if(length(object$DyadCoef)){
    summ$`Dyadic Coefficients` <- object$DyadCoef
  }
  if(object$n_states > 1){
    summ$`Markov State Probabilities` <-  rowMeans(object$Kappa)
  }

  if(object$forms$hessian){
    if("vcov_dyad" %in% names(object)){
      summ$`Dyadic Coefficients` <- cbind(object$DyadCoef,
                                          sqrt(diag(object$vcov_dyad)))
      colnames(summ$`Dyadic Coefficients`) <- c("Coefficient", "Std. Error")
    }
    
    for(f in fams){
      vcov_monad <- .fam(object, "vcov_monad", f)
      mse <- sqrt(diag(vcov_monad))
      summ[[monad_lab[f]]] <- cbind(c(summ[[monad_lab[f]]]),
                                    mse)
      colnames(summ[[monad_lab[f]]]) <- c("Coefficient", "Std. Error")
      rownames(summ[[monad_lab[f]]]) <- rownames(vcov_monad)
    }

  }
  print(summ)
}
