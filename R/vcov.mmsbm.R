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
#'         estimated with \code{hessian = FALSE}, as is \code{DyadCoef} if the model has no dyadic predictors. A matrix of monadic 
#'         coefficients is filled with \code{NA} when \code{\link{mmsbm}} could not compute it (see Note).  
#'         
#' @note The matrix of the monadic coefficients is the inverse Hessian of minus their objective at the estimates, given the expected 
#'       number of times that every node instantiates each group and the probabilities of the hidden Markov states. It uses no 
#'       random numbers. It leaves out the uncertainty about the memberships, is too small for intercepts in bipartite networks, 
#'       and is not reliable, in either direction, for stochastic fits (\code{svi = TRUE}, the default for unipartite networks), 
#'       whether or not they report convergence, nor for any fit that stopped before converging. When the estimates of the monadic 
#'       coefficients of a family of nodes are not at a maximum of their objective, as happens in such fits, the matrix of that family 
#'       is filled with \code{NA}: \code{\link{mmsbm}} issues a warning when the model is estimated, and no standard errors are 
#'       available for these coefficients. See the Note in \code{\link{mmsbm}}.
#'       
#'       The matrices of the blockmodel and of the dyadic coefficients take the groups instantiated in every dyad as known, 
#'       and understate the uncertainty about these parameters. For the blockmodel, the experimental \code{\link{bootBlockmodel}} 
#'       computes a matrix that includes that uncertainty, by parametric bootstrap, which can be put in place of 
#'       \code{vcov_blockmodel} in the fitted object; its standard errors are not calibrated either (0.68 to 1.63 times the standard 
#'       deviation of the estimates in simulations of nine designs: see its help page). 
#'       In simulations from models with two groups fitted with 
#'       \code{svi = FALSE} (about 14 designs, unipartite networks of 40 to 100 nodes and bipartite networks of 30 by 20 to 80 by 
#'       60 nodes), the mean standard error was 0.39 to 0.69 times the standard deviation of the estimates for the blockmodel in 
#'       all designs but one (0.23 in bipartite networks of 80 senders and 60 receivers with overlapping groups), and 0.46 to 0.94 
#'       times for a dyadic coefficient in all but one (1.01 in unipartite networks of 50 nodes with overlapping groups). New data 
#'       sets move these figures: a second run of the bipartite design of 40 senders and 30 receivers with overlapping groups gave 
#'       0.36 for the blockmodel where the first gave 0.52. In default fits (\code{svi = TRUE}) of unipartite networks of 50 and of 
#'       100 nodes, most of which did not converge, it was 0.16 to 0.31 times for the blockmodel and 0.47 to 0.75 times for a dyadic 
#'       coefficient (three sets of simulations). The estimates are also biased, toward zero in some designs 
#'       and away from zero in others: a dyadic coefficient of 0.5 was estimated at 0.41 to 0.46 on average in one set of 
#'       simulations, and at 0.63 in a bipartite design with nearly pure memberships. In the first of these sets (30 data sets 
#'       per kind of model), intervals of plus or minus 1.96 standard errors covered the true dyadic coefficient in 0 to 73 percent 
#'       of the data sets, depending on the kind of model, and the true blockmodel entries in 0 to 36 percent. Version 0.2.0.4 gave 
#'       about the same coverage on the data sets of the static unipartite model (the same for the dyadic coefficient).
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
#'                                            se_sim = 2)) # Draws behind the matrices of the
#'                                                         # blockmodel and of the dyadic
#'                                                         # coefficients: usually more.
#' 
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
