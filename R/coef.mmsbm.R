#' Extract Regression Coefficients for a Fitted \code{mmsbm} Object
#'
#' 
#'
#' @param object An object of class \code{mmsbm}, a result of a call to \code{mmsbm}
#' @param param Character string, which set of coefficients should be extracted? One
#'              of \code{"MonadCoef"}, \code{"DyadCoef"} or \code{"All"} (the default). For bipartite models, 
#'              the monadic coefficients of the two families of nodes are called \code{"MonadCoef1"} (senders)
#'              and \code{"MonadCoef2"} (receivers) instead of \code{"MonadCoef"}.
#' @param ... Currently ignored
#' @return For \code{param="DyadCoef"}, a numeric vector. For \code{param="MonadCoef"} (or \code{"MonadCoef1"}, 
#'         \code{"MonadCoef2"}), an array with HMM states along the third dimension. For \code{param="All"}, 
#'         named list of individual return components.   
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
#'                                            conv_tol = 1e-2,
#'                                            hessian = FALSE))
#' 
#' coef(lazega_mmsbm, "MonadCoef")
#' 

coef.mmsbm <- function(object,
                       param = "All",
                       ...)
{
  .pickParam(c(.famList(object, "MonadCoef"),
               list(DyadCoef = object$DyadCoef)),
             param)
}
