#' Plot the distribution of a monadic covariate by latent group
#'
#' The function plots the distribution of a monadic covariate among the nodes of each latent group: 
#' a density per group for numeric covariates, and the composition by group of each level of 
#' any other covariate.
#'
#' @param fm An object of class \code{mmsbm}, a result of a call to \code{mmsbm}. 
#' @param cov Character string identifying the monadic covariate, a variable in the monadic data used to estimate the model.  
#' @param family Integer. For bipartite networks, family of nodes the covariate and the latent groups belong to: 
#'               \code{1} for senders (the default), \code{2} for receivers.  
#' @param groupassign Character string. How are nodes assigned to latent groups? With \code{"expected"} (the default),
#'                    every node belongs to each group in proportion to its estimated mixed-membership; with \code{"max"}, 
#'                    every node belongs to the group it has the largest membership in.
#'                    
#' @return A \code{ggplot} object. For numeric covariates, densities of the covariate in each latent group. Otherwise, 
#'         bars with the proportion of the nodes in each level of the covariate that belong to each latent group. 
#'         
#' @details Requires package \code{ggplot2}.
#' 
#' @author Santiago Olivella, Adeline Lo, Tyler Pratt, Kosuke Imai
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
#' ## Age of the lawyers in each group
#' ## (strictly requires ggplot2)
#' if(requireNamespace("ggplot2", quietly = TRUE)){
#'   covGroup(lazega_mmsbm, cov = "Age")
#' }
#' 
#' ## Bipartite network: donations from business elites (senders)
#' ## to presidential campaigns (receivers), with the party of each
#' ## campaign as a predictor of its group memberships
#' data("elite_bipartite")
#' campaigns <- data.frame(Campaign = c("Clinton", "Dodd", "Giuliani",
#'                                      "McCain", "Obama", "Romney"),
#'                         Party = c("Democratic", "Democratic", "Republican",
#'                                   "Republican", "Democratic", "Republican"))
#' elite_mmsbm <- mmsbm(Donated ~ 1,
#'                      list(~ 1, ~ Party),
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
#' ## Composition, by group of campaigns, of the campaigns (family 2)
#' ## of each party
#' if(requireNamespace("ggplot2", quietly = TRUE)){
#'   covGroup(elite_mmsbm, cov = "Party", family = 2)
#' }
#' 

covGroup <- function(fm, cov, family = 1, groupassign = c("expected", "max")){
  .needPackage("ggplot2")
  groupassign <- match.arg(groupassign)
  monadic.data <- .famdata(fm, family)
  if(!((length(cov) == 1L) && (cov %in% colnames(monadic.data)))){
    stop("cov must be a variable in the monadic data of the model.")
  }
  covariate <- monadic.data[[cov]]
  
  ## Weight of every node (rows) in every latent group (columns)
  node_w <- t(.fam(fm, "MixedMembership", family))
  if(groupassign == "max"){
    node_w <- diag(ncol(node_w))[max.col(node_w, ties.method = "first"), , drop = FALSE]
  }
  n_blk <- ncol(node_w)
  
  if(is.numeric(covariate)){
    plot_data <- data.frame(x = rep(covariate, times = n_blk),
                            group = factor(rep(seq_len(n_blk), each = length(covariate))),
                            weight = c(sweep(node_w, 2, colSums(node_w), "/")))
    plot_data <- plot_data[which(plot_data$weight > 0), ]
    p <- ggplot2::ggplot(plot_data, .aesNames(x = "x", colour = "group", weight = "weight")) + 
      ggplot2::geom_density() + 
      ggplot2::xlab(cov) +
      ggplot2::theme_bw() + 
      ggplot2::scale_colour_viridis_d(option = "E")
  } else {
    level_w <- rowsum(node_w, covariate)
    level_w <- level_w / rowSums(level_w)
    plot_data <- data.frame(group = factor(rep(seq_len(n_blk), times = nrow(level_w))),
                            proportion = c(t(level_w)),
                            level = factor(rep(rownames(level_w), each = n_blk), levels = rownames(level_w)))
    p <- ggplot2::ggplot(plot_data, .aesNames(fill = "group", y = "level", x = "proportion")) + 
      ggplot2::ggtitle("Group proportions in each covariate level") +
      ggplot2::geom_bar(position = "fill", stat = "identity") + 
      ggplot2::theme_bw() + 
      ggplot2::scale_fill_viridis_d(option = "E", alpha = 0.75)
  }
  return(p)
}
