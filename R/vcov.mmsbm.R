#' Extract Variance-Covariance Matrix for a Fitted \code{mmsbm} Object
#'
#' The function returns the approximate variance-covariance matrices of the monadic coefficients, the dyadic 
#' coefficients and the blockmodel of an \code{mmsbm} object estimated with \code{hessian = TRUE}.
#'
#' @param object An object of class \code{mmsbm}, a result of a call to \code{mmsbm}
#' @param param Character string, which set of parameters should the vcov be extracted for? One
#'              of \code{"MonadCoef"}, \code{"DyadCoef"}, \code{"BlockModel"} or \code{"All"} (the default).
#'              For bipartite models, the monadic coefficients of the two families of nodes are called 
#'              \code{"MonadCoef1"} (senders) and \code{"MonadCoef2"} (receivers) instead of \code{"MonadCoef"}.  
#' @param ... Currently ignored
#' @return For \code{param="All"}, named list of individual return components: \code{MonadCoef} (for bipartite models, 
#'         \code{MonadCoef1} and \code{MonadCoef2}), \code{DyadCoef} and \code{BlockModel}. For all other values of \code{param},
#'         a numeric covariance matrix, with rows and columns named after the parameters: \code{State:Group:predictor} for monadic 
#'         coefficients (ordered as the elements of the array of coefficients), the names of the predictors for dyadic coefficients, 
#'         and \code{sender group:receiver group} for the blockmodel (in column-major order; for undirected networks, only 
#'         the elements on and below its main diagonal). Components are \code{NULL} if the model was 
#'         estimated with \code{hessian = FALSE}, as is \code{DyadCoef} if the model has no dyadic predictors.  
#'         
#' @note The matrix of the monadic coefficients often requires a correction that inflates its variances, in which case 
#'       \code{\link{mmsbm}} issues a warning when the model is estimated. See the Note in \code{\link{mmsbm}}.
#'       
#'       The matrices of the blockmodel and of the dyadic coefficients take the groups instantiated in every dyad as known, 
#'       and understate the uncertainty about these parameters, whose estimates are also pulled toward zero when memberships 
#'       are mixed. In simulations from the model (two groups, 30 data sets per kind of model), intervals of 
#'       plus or minus 1.96 standard errors covered the true dyadic coefficient in 0 to 73 percent of the data sets, depending 
#'       on the kind of model, and the true blockmodel entries in 0 to 36 percent. Version 0.2.0.4 gave about the same coverage on 
#'       the data sets of the static unipartite model (the same for the dyadic coefficient).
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
#' ## (estimation may warn about the matrix of the monadic coefficients: see Note)
#' vcov(lazega_mmsbm, "MonadCoef")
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
                       ...)
{
  .pickParam(c(.famList(object, "vcov_monad", "MonadCoef"),
               list(DyadCoef = object$vcov_dyad,
                    BlockModel = object$vcov_blockmodel)),
             param)
}
