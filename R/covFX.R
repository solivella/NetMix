#' Generate estimated monadic covariate effects for estimated mmsbm model
#'
#' The function estimates the effect of a shift in monadic covariate values on the probability of edge formation in the network. 
#'
#' @param fm An object of class \code{mmsbm}, a result of a call to \code{mmsbm}. 
#' @param cov Character string identifying the monadic covariate to be shifted: a numeric predictor, named as in the 
#'            monadic data stored in the fitted model.  
#' @param shift Numeric value specifying the desired increase or decrease in the monadic covariate.  The monadic predictor will be shifted by this value for all nodes and time periods.
#' @param max.val An optional numeric value specifying the maximum possible value for the monadic covariate: shifted values 
#'                above it are set to it. Defaults to \code{FALSE}: no maximum.
#' @param family Integer. For bipartite networks, family of nodes the covariate belongs to: \code{1} for senders (the default), 
#'               \code{2} for receivers. 
#'
#'     
#' @return List with seven named components. The names of the first five include the name of the covariate, written 
#'     \code{<cov>} here (e.g. \code{"Overall Avg. Effect of Age"}):
#'     \describe{
#'       \item{Overall Avg. Effect of <cov>}{Overall average effect of the covariate shift on the predicted probability of edge formation.}
#'       \item{Avg. Effect of <cov> by Time}{Vector of average effects of the covariate shift on the predicted probability of edge formation for each time period.}
#'       \item{Avg. Effect of <cov> by Node}{Vector of average effects of the covariate shift on the predicted probability of edge formation for each node, over 
#'                                  the dyads it takes part in. For bipartite networks, nodes are those of the chosen family, and the name of the 
#'                                  component ends in \code{" (Family 1)"} or \code{" (Family 2)"}.}
#'       \item{Avg. Effect of <cov> by Dyad}{Vector of average effects of the covariate shift on the predicted probability of edge formation for each node dyad, 
#'                                  named \code{sender_receiver}.}
#'       \item{Effect of <cov> by Dyad-Time}{Vector of estimated effects of the covariate shift on the predicted probability of edge formation for each node dyad-time unit, 
#'                                  in the order of the dyads used in estimation.}
#'       \item{Node New Avg Predicted, Node Orig Avg Predicted}{Vectors of average predicted probabilities of edge formation 
#'                                  for each node (of the chosen family, for bipartite networks), after and before the covariate shift, named after the nodes.}
#'     }
#'     
#' @details The effect of the shift is the difference between two sets of predicted probabilities of edge formation, for the dyads used 
#'          in estimation: those predicted from the shifted monadic data, and those predicted from the monadic data as they are. 
#'          Both are obtained as \code{\link{predict.mmsbm}} does for new monadic data: the mixed-memberships of the nodes whose 
#'          covariate is shifted are those implied by their monadic predictors alone (not their fitted values, which are also informed by 
#'          the ties of each node, and which a shift in a covariate would leave almost unchanged). The two sets thus differ only 
#'          because of the shift, and a shift of zero has no effect. In bipartite networks, the nodes of the other family keep their 
#'          fitted mixed-memberships in both sets.
#'          Note that \code{"Node Orig Avg Predicted"} holds averages of those predictions from the monadic predictors, which are 
#'          not the in-sample predictions returned by \code{predict(fm, type = "response")}.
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
#'                       ~  Age,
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
#' ## Compute effect of decreasing every lawyers' age by 10 years
#' fx_list <- covFX(lazega_mmsbm, cov = "Age", shift = -10)
#' fx_list[["Overall Avg. Effect of Age"]]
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
#' ## Effect of every campaign (family 2) being a Republican one
#' elite_fx <- covFX(elite_mmsbm, cov = "Republican", shift = 1,
#'                   max.val = 1, family = 2)
#' elite_fx[["Overall Avg. Effect of Republican"]]
#' elite_fx[["Avg. Effect of Republican by Node (Family 2)"]]
#' 



covFX <- function(fm, cov, shift, max.val=FALSE, family=1){
  monadic.data <- .famdata(fm, family)
  predictors <- setdiff(colnames(monadic.data), c("(nid)", "(tid)"))
  if(!((length(cov) == 1L) && (cov %in% predictors))){
    stop("'cov' must be one of the monadic predictors of the model", 
         if(length(predictors) > 0) paste0(": ", paste(predictors, collapse = ", ")) else ", which has none", ".")
  }
  if(!(is.numeric(monadic.data[,cov]) || is.logical(monadic.data[,cov]))){
    stop("'", cov, "' is not a numeric predictor, so it cannot be shifted.")
  }
  monadic.data2 <- monadic.data
  monadic.data2[,cov] <- monadic.data[,cov] + shift
  if(!isFALSE(max.val)){
    monadic.data2[,cov] <- pmin(monadic.data2[,cov], max.val)
  }
  ## Probabilities before and after the shift are predicted in the same way, from the monadic
  ## predictors of the nodes of the family, so that they differ only because of the shift
  predict.ties <- lapply(list(monadic.data, monadic.data2), function(dat){
    new.data.monad <- vector("list", .nfam(fm))
    new.data.monad[[family]] <- dat
    predict(fm, new.data.monad=new.data.monad, type="response")
  })
  effect <- predict.ties[[2]] - predict.ties[[1]]
  dyad_names <- paste(fm$dyadic.data[,"(sid)"], fm$dyadic.data[,"(rid)"], sep="_")
  FX <- list(mean(effect), #avg
             tapply(effect, fm$dyadic.data[,"(tid)"], mean), #time
             .nodeAvg(fm, effect, family), #node
             tapply(effect, dyad_names, mean),#dyad
             effect, #dyad-time
             .nodeAvg(fm, predict.ties[[2]], family),
             .nodeAvg(fm, predict.ties[[1]], family))
  names(FX[[5]]) <- dyad_names
  names(FX) <- c(paste("Overall Avg. Effect of", cov), paste("Avg. Effect of", cov, "by Time"),
                 paste("Avg. Effect of", cov, "by Node"), paste("Avg. Effect of", cov, "by Dyad"),
                 paste("Effect of", cov, "by Dyad-Time"), "Node New Avg Predicted", "Node Orig Avg Predicted")
  if(.nfam(fm) > 1L){
    names(FX)[3] <- paste0(names(FX)[3], " (Family ", family, ")")
  }
  return(FX)
}
