#' Plot average predicted mixed-memberships across values of a monadic covariate
#'
#' The function sets a monadic covariate to each of a set of values for all nodes, predicts 
#' their mixed-memberships from the monadic predictors, and plots the average membership 
#' in each latent group against the values of the covariate.
#'
#' @param object An object of class \code{mmsbm}, a result of a call to \code{mmsbm}.
#' @param cov Character string identifying the monadic covariate, a variable in \code{data.monad}.
#' @param data.monad Optional \code{data.frame} with the monadic predictors of the nodes to average over 
#'                   (and, for models of several time periods, their time identifier; the node identifier is not needed); 
#'                   see \code{new.data.monad} in \code{\link{predict.mmsbm}}. 
#'                   For bipartite networks, the data frame of the nodes of \code{family}; a list with one data frame (or 
#'                   \code{NULL}) per family, as \code{predict.mmsbm} takes, is also accepted, and its element for \code{family} is used.
#'                   Defaults to the monadic data used to estimate the model.
#' @param family Integer. For bipartite networks, family of nodes the covariate belongs to: \code{1} for senders 
#'               (the default), \code{2} for receivers.
#' @param values Optional vector of values of the covariate at which to predict. Defaults to 50 equally spaced
#'               values over the range of a numeric covariate, and to all observed values of any other covariate.
#' @param ... Currently ignored.
#'     
#' @return A \code{ggplot} object, with values of the covariate along the x-axis, and the average predicted 
#'         mixed-membership in each latent group along the (stacked) y-axis. The plotted values are in its \code{data} element.
#'         
#' @details Mixed-memberships are predicted as \code{\link{predict.mmsbm}} does for new monadic data: from the monadic 
#'          predictors alone. In models with several hidden Markov states, each node-period uses the estimated state probabilities 
#'          of its time period. Requires package \code{ggplot2}.
#'  
#' @author Kosuke Imai, Adeline Lo, Santiago Olivella, Tyler Pratt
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
#' ## Average predicted memberships as lawyers age
#' ## (strictly requires ggplot2)
#' if(requireNamespace("ggplot2", quietly = TRUE)){
#'   covMM(lazega_mmsbm, cov = "Age")
#' }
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
#' ## Average predicted memberships of campaigns (family 2) of each party
#' if(requireNamespace("ggplot2", quietly = TRUE)){
#'   covMM(elite_mmsbm, cov = "Republican", family = 2, values = c(0, 1))
#' }
#' 

covMM <- function(object, cov, data.monad = NULL, family = 1, values = NULL, ...)
{
  .needPackage("ggplot2")
  .checkFam(object, family)
  if(!is.null(data.monad) && !is.data.frame(data.monad) && is.list(data.monad)){
    ## As the new monadic data of predict(): one element per family of nodes
    if(length(data.monad) != .nfam(object)){
      stop("data.monad must be a data frame with the nodes of the family of 'cov', or a list with one data frame (or NULL) ",
           "per family of nodes.")
    }
    data.monad <- data.monad[[family]]
  }
  if(is.null(data.monad)){
    data.monad <- .famdata(object, family)
  }
  data.monad <- as.data.frame(data.monad)
  if(!((length(cov) == 1L) && (cov %in% colnames(data.monad)))){
    stop("cov must be a variable in data.monad")
  }
  continuous <- is.numeric(data.monad[[cov]])
  if(!continuous){
    ## Every level must remain defined when all nodes are given the same value
    data.monad[[cov]] <- as.factor(data.monad[[cov]])
  }
  if(is.null(values)){
    values <- if(continuous){
      seq(min(data.monad[[cov]]), max(data.monad[[cov]]), length.out = 50)
    } else {
      unique(data.monad[[cov]])
    }
  }
  n_blk <- .fam(object, "n_blocks", family)
  avg_mm <- vapply(seq_along(values),
                   function(i){
                     data.monad[[cov]] <- if(continuous) values[i] else factor(values[i], levels = levels(data.monad[[cov]]))
                     new.data.monad <- vector("list", .nfam(object))
                     new.data.monad[[family]] <- data.monad
                     mm <- predict(object, new.data.monad = new.data.monad, type = "mm")
                     rowMeans(if(is.list(mm)) mm[[family]] else mm)
                   },
                   numeric(n_blk))
  plot_data <- data.frame(x = rep(values, times = n_blk),
                          value = as.vector(t(avg_mm)),
                          group = rep(paste("Group", seq_len(n_blk)), each = length(values)))
  p <- ggplot2::ggplot(plot_data, .aesNames(x = "x", y = "value", fill = "group")) + 
    ggplot2::xlab(cov) +
    ggplot2::ylab("Avg Predicted Mixed Membership")
  if(continuous){
    p <- p + ggplot2::geom_area(alpha = 0.6, colour = "black")
  } else {
    p <- p + ggplot2::geom_bar(alpha = 0.6, position = "stack", stat = "identity", colour = "black")
  }
  return(p)
}
