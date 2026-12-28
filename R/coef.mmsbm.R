#' Extract Regression Coefficients for a Fitted \code{mmsbm} Object
#'
#' The function returns the estimated coefficients of the monadic predictors (which describe the mixed-memberships of nodes) 
#' and of the dyadic predictors (which describe edges) of a fitted \code{mmsbm} object. 
#'
#' @param object An object of class \code{mmsbm}, a result of a call to \code{mmsbm}
#' @param param Character string, which set of coefficients should be extracted? One
#'              of \code{"MonadCoef"}, \code{"DyadCoef"} or \code{"All"} (the default). For bipartite models, 
#'              the monadic coefficients of the two families of nodes are called \code{"MonadCoef1"} (senders)
#'              and \code{"MonadCoef2"} (receivers) instead of \code{"MonadCoef"}.
#' @param ... Currently ignored
#' @return For \code{param="DyadCoef"}, a named numeric vector (of length zero if the model has no dyadic predictors). 
#'         For \code{param="MonadCoef"} (or \code{"MonadCoef1"}, \code{"MonadCoef2"}), an array with predictors along rows,
#'         latent groups along columns and HMM states along the third dimension. For \code{param="All"}, 
#'         named list of individual return components: \code{MonadCoef} and \code{DyadCoef} or, for bipartite models, 
#'         \code{MonadCoef1}, \code{MonadCoef2} and \code{DyadCoef}. Coefficients are on the scale of the predictors as given 
#'         in the data. The blockmodel is not included; it is the \code{BlockModel} component of the fitted object.   
#'
#' @method coef mmsbm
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
#'                       ~  School,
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
#' coef(lazega_mmsbm, "MonadCoef")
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
#' ## Coefficients of the campaigns (family 2)
#' coef(elite_mmsbm, "MonadCoef2")
#' names(coef(elite_mmsbm))
#' 

coef.mmsbm <- function(object,
                       param = "All",
                       ...)
{
  .pickParam(c(.famList(object, "MonadCoef"),
               list(DyadCoef = object$DyadCoef)),
             param)
}
