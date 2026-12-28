#' Tabulate nodes with highest membership in each latent group
#'
#' The function lists, in a single data frame, the nodes (or node-time periods) with the highest estimated 
#' membership in each latent group.
#'
#' @param membership An object of class \code{mmsbm}, a result of a call to \code{mmsbm}; or a matrix of mixed-memberships
#'                   with latent groups along rows and nodes (or node-time periods) along columns, such as the \code{MixedMembership} 
#'                   component of a fitted model.
#' @param n Integer; number of top members to return for each latent group. 
#' @param names Optional vector of labels for the columns of the membership matrix. Defaults to its column names 
#'              (\code{node@@time}, in a fitted model). 
#' @param family Integer; when \code{membership} is a bipartite model, the family of nodes to be listed: 1 (the default) 
#'               for senders, 2 for receivers. 
#'     
#' @return Data frame with (at most) \code{n} rows per latent group, and columns \code{group} (number of the latent group),
#'         \code{names} (label of the node) and \code{probability} (membership of the node in the group), sorted by 
#'         group and decreasing membership.
#'     
#' @seealso \code{\link{head.mmsbm}} for node-level averages over time. 
#' 
#' @author Kosuke Imai (imai@@harvard.edu), Adeline Lo (aylo@@wisc.edu), Santiago Olivella (olivella@@unc.edu), Tyler Pratt (tyler.pratt@@yale.edu)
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
#'                                            hessian = FALSE))
#' 
#' ## Top 3 lawyers in each estimated latent block
#' topmm(lazega_mmsbm, n = 3)
#' 
#' ## Bipartite network: donations from business elites (senders)
#' ## to presidential campaigns (receivers)
#' data("elite_bipartite")
#' elite_mmsbm <- mmsbm(Donated ~ 1,
#'                      senderID = "Elite",
#'                      receiverID = "Campaign",
#'                      data.dyad = elite_bipartite,
#'                      bipartite = TRUE,
#'                      n.blocks = c(2, 2),
#'                      mmsbm.control = list(seed = 123,
#'                                           hessian = FALSE))
#' 
#' ## Top 3 campaigns (family 2) in each group of campaigns
#' topmm(elite_mmsbm, n = 3, family = 2)
#' ## The same, from the matrix of mixed-memberships
#' topmm(elite_mmsbm$MixedMembership2, n = 3)
#' 

topmm <- function(membership, n=6, names=NULL, family=1){
  if(inherits(membership, "mmsbm")){
    membership <- .fam(membership, "MixedMembership", family)
  }
  if(!is.matrix(membership)){
    stop("'membership' must be a fitted mmsbm model or a matrix of mixed-memberships.")
  }
  if(is.null(names)){
    names <- colnames(membership)
  }
  if(length(names) != ncol(membership)){
    stop("'names' must have one element per column of the membership matrix (", ncol(membership), ").")
  }
  n <- min(n, ncol(membership))
  res <- lapply(seq_len(nrow(membership)), function(i){
    top <- order(membership[i,], decreasing=TRUE)[seq_len(n)]
    data.frame(group=i, names=names[top], probability=membership[i,top], stringsAsFactors=FALSE)
  })
  res <- do.call(rbind, res)
  rownames(res) <- NULL
  return(res)
}
