#' Generate estimated monadic covariate effects for estimated mmsbm model
#'
#' The function estimates the effect of a shift in monadic covariate values on the probability of edge formation in the network. 
#'
#' @param fm An object of class \code{mmsbm}, a result of a call to \code{mmsbm}. 
#' @param cov Character string identifying the monadic covariate to be shifted: a numeric predictor, named as in the 
#'            monadic data stored in the fitted model.  
#' @param shift Numeric value specifying the desired increase or decrease in the monadic covariate.  The monadic predictor will be shifted by this value for all nodes and time periods.
#' @param max.val An optional numeric value specifying the maximum possible value for the monadic covariate.
#' @param family Integer. For bipartite networks, family of nodes the covariate belongs to: \code{1} for senders (the default), 
#'               \code{2} for receivers. 
#'
#'     
#' @return List with named components:
#'     \describe{
#'       \item{Overall Avg. Effect}{Overall average effect of the covariate shift on the predicted probability of edge formation.}
#'       \item{Avg. Effect by Time}{Vector of average effects of the covariate shift on the predicted probability of edge formation for each time period.}
#'       \item{Avg. Effect by Node}{Vector of average effects of the covariate shift on the predicted probability of edge formation for each node. 
#'                                  For bipartite networks, nodes are those of the chosen family, and the name of the component ends in "(Family 1)" or "(Family 2)".}
#'       \item{Avg. Effect by Dyad}{Vector of average effects of the covariate shift on the predicted probability of edge formation for each node dyad.}
#'       \item{Avg. Effect Dyad-Time}{Vector of estimated effects of the covariate shift on the predicted probability of edge formation for each node dyad-time unit.}
#'       \item{Node New Avg Predicted, Node Orig Avg Predicted}{Bipartite networks only: vectors of average predicted probabilities of edge formation 
#'                                  for each node of the chosen family, after and before the covariate shift, named after the nodes.}
#'     }
#'     
#' @details Probabilities before the shift are those predicted for the data used in estimation; probabilities after the shift 
#'          are predicted from the shifted monadic data, as \code{\link{predict.mmsbm}} does for new monadic data. 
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
#'                                            conv_tol = 1e-2, 
#'                                            hessian = FALSE))
#' 
#' ## Compute effect of decreasing every lawyers' age by 10 years
#' fx_list <- covFX(lazega_mmsbm, cov = "Age", shift = -10)
#' fx_list[["Overall Avg. Effect of Age"]]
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
  predict.ties <- predict(fm, type="response")
  monadic.data2 <- monadic.data
  monadic.data2[,cov] <- monadic.data[,cov] + shift
  if(!isFALSE(max.val)){
    monadic.data2[which(monadic.data[,cov] == max(monadic.data[,cov])),cov] <- max.val
  }
  new.data.monad <- vector("list", .nfam(fm))
  new.data.monad[[family]] <- monadic.data2
  predict.ties2 <- predict(fm, new.data.monad=new.data.monad, type="response")
  FX <- list(mean(predict.ties2 - predict.ties), #avg
             tapply(predict.ties2-predict.ties, fm$dyadic.data[,"(tid)"], mean), #time
             .nodeAvg(fm, predict.ties2-predict.ties, family), #node
             tapply(predict.ties2-predict.ties, paste(fm$dyadic.data[,"(sid)"], fm$dyadic.data[,"(rid)"], sep="_"), mean),#dyad
             predict.ties2 - predict.ties) #dyad-time
  names(FX[[5]]) <- paste(fm$dyadic.data[,"(sid)"], fm$dyadic.data[,"(rid)"], sep="_")
  names(FX) <- c(paste("Overall Avg. Effect of", cov), paste("Avg. Effect of", cov, "by Time"),
                 paste("Avg. Effect of", cov, "by Node"), paste("Avg. Effect of", cov, "by Dyad"),
                 paste("Effect of", cov, "by Dyad-Time"))
  if(.nfam(fm) > 1L){
    names(FX)[3] <- paste0(names(FX)[3], " (Family ", family, ")")
    FX <- c(FX, list("Node New Avg Predicted" = .nodeAvg(fm, predict.ties2, family),
                     "Node Orig Avg Predicted" = .nodeAvg(fm, predict.ties, family)))
  }
  return(FX)
}
