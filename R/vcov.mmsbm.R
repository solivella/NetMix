#' Extract Variance-Covariance Matrix for a Fitted \code{mmsbm} Object
#'
#' The function returns the approximate variance-covariance matrices of the monadic coefficients, the dyadic 
#' coefficients and the blockmodel of an \code{mmsbm} object: those that \code{mmsbm} computed and stored, if it 
#' was estimated with \code{hessian = TRUE}, or, with \code{type}, matrices computed from the equations that the 
#' estimates solve.
#'
#' @details
#' When a model is estimated on all nodes in every iteration (\code{svi = FALSE}) and run to convergence, its estimates solve 
#' two sets of equations. Given the coefficients, the probabilities of the groups instantiated in every dyad are a fixed point 
#' of their update (the E-step). Given those probabilities, the gradients of the objectives of the monadic coefficients, and 
#' of the blockmodel and the dyadic coefficients, are zero (the M-step). (The probabilities of hidden Markov states have an 
#' update of their own, which is left out: see below.) 
#' With \code{type = "profile"} and \code{type = "sandwich"} the covariance matrices are derived from these equations, for 
#' all coefficients jointly, when the function is called. Both use the matrix \code{A} of derivatives of the M-step gradients 
#' with respect to the coefficients, taken while the probabilities keep solving the E-step, so that the groups instantiated in 
#' the dyads are not treated as known. \code{"profile"} returns the inverse of \code{-A}, the curvature along the solution of 
#' the E-step, made symmetric. 
#' \code{"sandwich"} returns the inverse of \code{A} times \code{V} times the transpose of that inverse, where \code{V} adds 
#' up the outer products of the contributions of every dyad to the gradient of the blockmodel and the dyadic coefficients, and 
#' of the contributions of every node in every time period to the gradient of the monadic coefficients. The matrices are 
#' computed for the coefficients of the standardized predictors, on which the priors are defined, and expressed on the scale of 
#' the coefficients that are returned. The matrix of each set of parameters is a block of one joint matrix, whose other blocks 
#' are not returned.
#' 
#' Both matrices are approximations. How close their standard errors are to the variability of the estimates was studied by 
#' simulation in a limited set of designs: directed unipartite networks of 40 to 120 nodes and bipartite networks of 40 by 30 
#' to 100 by 80 nodes, with binary ties, two or three groups, one hidden Markov state and one or three time periods, fitted with 
#' \code{svi = FALSE} and \code{conv_tol = 1e-5}. Undirected networks, binomial ties, several hidden Markov states, indicators 
#' of missing values and fixed mixed-memberships were not simulated. The matrices describe the variability of the estimates, and 
#' do not correct their bias (see Note). 
#' 
#' They are not defined for stochastic fits (\code{svi = TRUE}, the default for unipartite networks), for which the function 
#' stops. For a fit that did not converge they are computed, with a warning. Before the derivatives are taken, the E-step is 
#' run to convergence at the estimates, from the probabilities in the fitted object. The E-step can have more than one solution 
#' at the same coefficients: the derivatives are taken along the one that the fit is on. 
#' 
#' The M-step equations hold at the estimates only as closely as the fit was converged, and the matrices are meant for fits 
#' with a small \code{conv_tol}. A fit that reports convergence at the default \code{conv_tol} can be far from solving them. 
#' In fits of small simulated networks (20 to 50 nodes; seven kinds of model, 30 data sets each) with \code{svi = FALSE} and the 
#' default \code{conv_tol}, all of which reported convergence, at least one standard error of type \code{"sandwich"} differed 
#' by more than 25 percent from that of the same data fitted with \code{conv_tol = 1e-6} (and at most 40000 iterations) in 71 
#' of 210 fits, and was more than twice or less than half of it in 33, and the matrix of type \code{"profile"} was not positive 
#' definite in 8; with \code{conv_tol = 1e-5}, in 3, 1 and none of 209. Five of the fits with \code{conv_tol = 1e-6} stopped
#' at 40000 iterations without reporting convergence: without those five data sets the first two figures are 66 and 28 of 205
#' with the default \code{conv_tol}, and 2 and 1 of 205 with \code{conv_tol = 1e-5}.
#' The function therefore gives a warning for a fit that reports convergence when one Newton step toward the solution of the
#' M-step equations would move a coefficient of the standardized predictors by more than 0.05 of its standard error (the larger
#' of its standard errors of the two types). That limit is a judgement: in those simulations the step was larger in 198 of the 
#' 210 fits with the default \code{conv_tol}, in 116 of 210 with \code{conv_tol = 1e-4}, in 1 of 209 with \code{1e-5} and in 
#' none of 205 with \code{1e-6}. 
#' It also gives a warning when \code{type = "profile"} and the joint matrix is not positive definite, whatever the fit: such a 
#' matrix is not a covariance matrix, and some of its variances can be negative. The matrix of type \code{"sandwich"} cannot 
#' have negative variances, rounding aside, which does not make it right for such a fit. 
#' 
#' In models with more than one hidden Markov state the matrices take the probabilities of the states (\code{Kappa}) as given, 
#' and leave out how they respond to the coefficients; a warning says so when, in a model with several time periods, these 
#' probabilities are not all close to zero or one. 
#' 
#' A coefficient that the data do not inform is held by its prior: it is estimated at its prior mean, or close to it, whatever 
#' the data, and its variance of type \code{"sandwich"} is zero, or close to zero, while its variance of type \code{"profile"} 
#' is about the one that the prior implies. This is so for the monadic coefficients of a family of nodes with a single group, of a 
#' hidden Markov state that holds next to no time period (a warning says so) and of a predictor that takes a single value, and 
#' for the entries of the blockmodel of a group that next to no node instantiates. For the same reason the standard errors of 
#' type \code{"sandwich"} can be far smaller than those of type \code{"profile"}, with no warning, when the fitted probabilities 
#' of a tie are close to zero or one in most dyads, as when the groups are nearly separated or nearly every dyad is tied: 
#' the contributions of the dyads to the gradients then go to zero, and the estimates are held by the prior. 
#' 
#' With \code{type = "sandwich"} or \code{"profile"} nothing is kept from one call to the next: every call that returns
#' matrices computes the joint matrices of both types again, whichever set of parameters \code{param} names and whichever of
#' the two types is asked for. In a network with many dyads most of the time of such a call can go to running the E-step to
#' convergence, and the call can take longer than the estimation did.
#' For these two types the fitted object must hold the priors and controls of the estimation (its element \code{control}):
#' objects made by versions of the package that did not store them have to be fitted again.
#'
#' @param object An object of class \code{mmsbm}, a result of a call to \code{mmsbm}
#' @param param Character string, which set of parameters should the vcov be extracted for? One
#'              of \code{"MonadCoef"}, \code{"DyadCoef"}, \code{"BlockModel"} or \code{"All"} (the default).
#'              For bipartite models, the monadic coefficients of the two families of nodes are called 
#'              \code{"MonadCoef1"} (senders) and \code{"MonadCoef2"} (receivers) instead of \code{"MonadCoef"}.  
#' @param type Character string, which covariance matrices should be returned? \code{"default"}: those stored in the fitted 
#'             object, computed by \code{\link{mmsbm}} when \code{hessian = TRUE} (see Note). \code{"sandwich"} or 
#'             \code{"profile"}: matrices computed from the equations that the estimates solve, for models fitted with 
#'             \code{svi = FALSE}, whatever the value of \code{hessian} (see Details).
#' @param ... Currently ignored
#' @return For \code{param="All"}, named list of individual return components: \code{MonadCoef} (for bipartite models, 
#'         \code{MonadCoef1} and \code{MonadCoef2}), \code{DyadCoef} and \code{BlockModel}. For all other values of \code{param},
#'         a numeric covariance matrix, with rows and columns named after the parameters: \code{State:Group:predictor} for monadic 
#'         coefficients (ordered as the elements of the array of coefficients), the names of the predictors for dyadic coefficients, 
#'         and \code{sender group:receiver group} for the blockmodel (in column-major order; for undirected networks, only 
#'         the elements on and below its main diagonal). With \code{type = "default"}, components are \code{NULL} if the model was 
#'         estimated with \code{hessian = FALSE}, and a matrix of monadic 
#'         coefficients is filled with \code{NA} when \code{\link{mmsbm}} could not compute it (see Note). 
#'         \code{DyadCoef} is \code{NULL} if the model has no dyadic predictors. The matrices of the other types have the 
#'         same names, order and scale as the default ones.
#'         
#' @note This note is about the matrices that \code{mmsbm} stores (\code{type = "default"}). 
#'       The matrix of the monadic coefficients is the inverse Hessian of minus their objective at the estimates, given the expected 
#'       number of times that every node instantiates each group and the probabilities of the hidden Markov states. It uses no 
#'       random numbers. It leaves out the uncertainty about the memberships, is too small for intercepts in bipartite networks, 
#'       and is not reliable, in either direction, for stochastic fits (\code{svi = TRUE}, the default for unipartite networks), 
#'       whether or not they report convergence, nor for any fit that stopped before converging. When the estimates of the monadic 
#'       coefficients of a family of nodes are not at a maximum of their objective, as happens in such fits, the matrix of that family 
#'       is filled with \code{NA}: \code{\link{mmsbm}} issues a warning when the model is estimated, and no standard errors are 
#'       available for these coefficients. See the Note in \code{\link{mmsbm}}.
#'       
#'       The matrices of the blockmodel and of the dyadic coefficients take the groups instantiated in every dyad as known, 
#'       and understate the uncertainty about these parameters. In simulations from models with two groups fitted with 
#'       \code{svi = FALSE} (15 designs, unipartite networks of 40 to 100 nodes and bipartite networks of 30 by 20 to 80 by 60 
#'       nodes), the mean standard error was 0.36 to 0.69 times the standard deviation of the estimates for the blockmodel in all 
#'       designs but two (0.20 in bipartite networks of 80 senders and 60 receivers with overlapping groups, and 0.85 in those of 40 
#'       senders and 30 receivers with nearly pure memberships, where it was 1.74 for one entry of the blockmodel and 0.59 to 0.81 
#'       for the other three), and 0.44 to 0.94 times for a dyadic coefficient in all but one (1.01 in unipartite networks of 50 
#'       nodes with overlapping groups). New data sets move these figures: a second run of the bipartite design of 40 senders and 30 
#'       receivers with overlapping groups gave 0.36 for the blockmodel and 0.65 for a dyadic coefficient where the first gave 0.46 
#'       and 0.94. Part of these figures were measured on fits of development builds: see the Note in \code{\link{mmsbm}}. In 
#'       default fits (\code{svi = TRUE}) of unipartite networks of 50 and of 100 nodes, most of which did not converge, it was 0.16 
#'       to 0.31 times for the blockmodel and 0.47 to 0.75 times for a dyadic coefficient (three sets of simulations). The estimates 
#'       are also biased, toward zero in some designs and away from zero in others: a dyadic coefficient of 0.5 was estimated at 
#'       0.41 to 0.46 on average in one set of simulations, and at 0.68 in a bipartite design with nearly pure memberships. In the 
#'       first of these sets (30 data sets per kind of model), intervals of plus or minus 1.96 standard errors covered the true 
#'       dyadic coefficient in 0 to 73 percent of the data sets, depending on the kind of model, and the true blockmodel entries in 
#'       0 to 36 percent. Version 0.2.0.4 gave about the same coverage on the data sets of the static unipartite model (the same for 
#'       the dyadic coefficient).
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
#' ## Standard errors of the blockmodel: as stored, and from the equations
#' ## that the estimates solve, for which the model is fitted with a small
#' ## conv_tol (see Details)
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
