#' Identify nodes with most frequent membership in latent groups
#'
#' The function lists the nodes (optionally, node-time periods) that most frequently instantiate membership in each latent group.
#'
#' @param x An object of class \code{mmsbm}, a result of a call to \code{mmsbm}. 
#' @param n Numeric or integer; specifies how many units will be identified for each group. Defaults to 6. If the model has 
#'          fewer units, the remaining elements are \code{NA}.
#' @param t Optional vector of time periods to be used for assessing latent group membership. Defaults to all time periods.
#' @param node Logical; indicates whether latent group memberships should be averaged at the node level.  If FALSE, the function returns the node-time period units with highest estimated membership in each latent group.
#' @param t.correct Logical; indicates whether latent group memberships should be corrected for temporal trends.  If TRUE, the average membership 
#'                  in each latent group in a time period is subtracted from the memberships of that time period before they are averaged at the node level. 
#'                  Ignored if \code{node = FALSE}.  
#' @param family Integer; for bipartite models, the family of nodes to be listed: 1 (the default) for senders, 2 for receivers. 
#' @param ... Currently ignored, with a warning for named arguments.
#'     
#' @return List with one entry per latent group of the family of nodes.  Each entry contains a sorted vector of average latent membership probabilities of length \code{n}, 
#'         named after the corresponding nodes (or node-time periods). For bipartite models, entries are named after the latent groups. 
#'
#' @method head mmsbm
#'
#' @author Santiago Olivella (olivella@@unc.edu), Adeline Lo (aylo@@wisc.edu), Tyler Pratt (tyler.pratt@@yale.edu), Kosuke Imai (imai@@harvard.edu)
#' 
#' @examples 
#' library(NetMix)
#' ## Load datasets
#' data("lazega_dyadic")
#' data("lazega_monadic")
#' ## Estimate model with 2 groups
#' set.seed(123)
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
#' ## Show top 6 lawyers in each estimated latent block
#' head(lazega_mmsbm)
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
#' ## Top 3 elites (family 1) and campaigns (family 2) in each of their groups
#' head(elite_mmsbm, n = 3)
#' head(elite_mmsbm, n = 3, family = 2)
#' 

head.mmsbm <- function(x,  n=6, t=NULL, node=TRUE, t.correct=FALSE, family=1, ...){
  ignored <- names(list(...))
  if(length(ignored) > 0){
    warning("Arguments that head() does not use for 'mmsbm' objects were ignored: ", paste(ignored, collapse = ", "), 
            ". Time periods are chosen with 't', and corrected for with 't.correct'.")
  }
  monad <- .famdata(x, family)
  if(is.null(t)){t <- unique(monad[,"(tid)"])}
  in_t <- monad[,"(tid)"] %in% t
  if(!any(in_t)){
    stop("None of the time periods in 't' is in the model. Its time periods: ", 
         paste(unique(monad[,"(tid)"]), collapse = ", "), ".")
  }
  Mem <- .fam(x, "MixedMembership", family)[,in_t, drop=FALSE]
  if(!node){
    top <- lapply(1:nrow(Mem), function(i){sort(Mem[i,], decreasing=TRUE)[1:n]})
  } else {
    if(t.correct){
      ts <- as.character(monad[in_t,"(tid)"])
      ## vapply() returns a plain vector for a family with a single group
      tm <- matrix(vapply(unique(ts), function(i){rowMeans(Mem[,ts==i, drop=FALSE])}, numeric(nrow(Mem))),
                   nrow = nrow(Mem), dimnames = list(NULL, unique(ts)))
      Mem <- Mem - tm[,ts, drop=FALSE]
    }
    Nodes <- monad[in_t,"(nid)"]
    node.mems <- t(do.call(cbind, lapply(unique(Nodes), function(i){
      rowMeans(Mem[,Nodes==i, drop=FALSE])})))
    rownames(node.mems) <- as.character(unique(Nodes))
    top <- lapply(1:nrow(Mem), function(i){
      node.mems[order(node.mems[,i], decreasing=TRUE)[1:n],i]})
  }
  ## Groups are named only where there are two sets of them
  if(.nfam(x) > 1L){
    names(top) <- paste(family, "Group", seq_along(top))
  }
  return(top)
}
