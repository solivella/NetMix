#' Extract Variance-Covariance Matrix for a Fitted \code{mmsbm} Object
#'
#' The function returns variance-covariance matrices of the monadic coefficients, the dyadic 
#' coefficients and the blockmodel of a fitted \code{mmsbm} object.
#'
#' @details
#' Types \code{"profile"} and \code{"sandwich"} are computed for all parameters jointly. \code{"profile"} is the inverse 
#' of minus the derivative of the M-step gradients with respect to the parameters, taken along the solution of the 
#' E-step. \code{"sandwich"} multiplies the sum of the outer products of the contributions of dyads and 
#' of nodes to these gradients by the inverse of that derivative on the left, and by its transpose on the right.
#'
#' @param object An object of class \code{mmsbm}, a result of a call to \code{mmsbm}
#' @param param Character string, which set of parameters should the vcov be extracted for? One
#'              of \code{"MonadCoef"}, \code{"DyadCoef"}, \code{"BlockModel"} or \code{"All"} (the default).
#'              For bipartite models, the monadic coefficients of the two families of nodes are called 
#'              \code{"MonadCoef1"} (senders) and \code{"MonadCoef2"} (receivers) instead of \code{"MonadCoef"}.  
#' @param type Character string, which covariance matrices should be returned? \code{"default"}: those stored in the 
#'             fitted object by \code{\link{mmsbm}} when \code{hessian = TRUE}. \code{"sandwich"} or \code{"profile"}: 
#'             matrices computed when the function is called (see Details), for models estimated with \code{svi = FALSE} only.
#' @param ... Currently ignored
#' @return For \code{param="All"}, named list with components \code{MonadCoef} (for bipartite models, 
#'         \code{MonadCoef1} and \code{MonadCoef2}), \code{DyadCoef} and \code{BlockModel}. For all other values of 
#'         \code{param}, a numeric covariance matrix. Rows and columns are named \code{State:Group:predictor} for monadic 
#'         coefficients, after the predictors for dyadic coefficients, and \code{sender group:receiver group} for the 
#'         blockmodel (in column-major order; for undirected networks, only the elements on and below its main diagonal). 
#'         \code{DyadCoef} is \code{NULL} if the model has no dyadic predictors. With \code{type = "default"}, all 
#'         components are \code{NULL} if the model was estimated with \code{hessian = FALSE}, and the matrix of monadic
#'         coefficients can be filled with \code{NA} (see \code{vcov_monad} in \code{\link{mmsbm}}).
#'
#' @method vcov mmsbm
#' 
#' @author Santiago Olivella (olivella@@unc.edu), Adeline Lo (aylo@@wisc.edu), Tyler Pratt (tyler.pratt@@yale.edu), Kosuke Imai (imai@@harvard.edu)
#' 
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
#'                                            se_sim = 2)) # Usually requires more samples.
#' 
#' vcov(lazega_mmsbm, "MonadCoef")
#' 
#' ## Standard errors of the blockmodel, as stored and of type "sandwich",
#' ## in a fit with a smaller conv_tol
#' lazega_tight <- mmsbm(SocializeWith ~ Coworkers,
#'                       ~  School + Practice + Status,
#'                       senderID = "Lawyer1",
#'                       receiverID = "Lawyer2",
#'                       nodeID = "Lawyer",
#'                       data.dyad = lazega_dyadic,
#'                       data.monad = lazega_monadic,
#'                       n.blocks = 2,
#'                       mmsbm.control = list(seed = 123, 
#'                                            svi = FALSE,
#'                                            conv_tol = 1e-5,
#'                                            vi_iter = 5000,
#'                                            se_sim = 2))
#' sqrt(diag(vcov(lazega_tight, "BlockModel")))
#' sqrt(diag(vcov(lazega_tight, "BlockModel", type = "sandwich")))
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
#'                                           se_sim = 2))
#' 
#' ## Monadic coefficients of each family have a matrix of their own
#' names(vcov(elite_mmsbm))
#' vcov(elite_mmsbm, "MonadCoef2")
#' 

vcov.mmsbm <- function(object,
                       param = "All",
                       type = c("default", "sandwich", "profile"),
                       ...)
{
  type <- match.arg(type)
  stored <- c(.famList(object, "vcov_monad", "MonadCoef"),
              list(DyadCoef = object$vcov_dyad,
                   BlockModel = object$vcov_blockmodel))
  if(type == "default"){
    return(.pickParam(stored, param))
  }
  ## (the set asked for is checked before anything is computed)
  .pickParam(stored, param)
  res <- .vcovSandwich(object)
  if((type == "profile") && .notPosDef(res$profile_std)){
    n_bad <- sum(diag(res$profile) <= 0)
    warning("The matrix of type \"profile\" of all coefficients is not positive definite",
            if(n_bad > 0) paste0(" (", n_bad, " of its ", ncol(res$profile), " variances ", if(n_bad > 1) "are" else "is",
                                 " not positive)"),
            ": it is not a covariance matrix and should not be used. It need not be positive definite when the ",
            "estimates are not close to solving the equations that it is derived from; fitting the model with a smaller ",
            "conv_tol may give one that is.", call. = FALSE)
  }
  .pickParam(.splitVcov(res[[type]], res$model), param)
}
