#' Various visualization tools for 'mmsbm' objects
#'
#' The function provides a variety of plotting options for a fitted \code{mmsbm} object.
#'
#' @param x An object of class \code{mmsbm}, a result of a call to \code{mmsbm}.
#' @param type character string denoting the type of plot. The default, "\code{groups}," plots the estimated matrix of
#' group by group edge formation probabilities as a network plot, with nodes representing groups (sized proportional to relative membership)
#' and edge colors encoding probability of between-group ties. For bipartite models, the groups of senders (labelled G1, G2, ...) are drawn 
#' above those of receivers (H1, H2, ...).
#' "\code{blockmodel}" plots the same information, but using a tile plot instead of a network plot; it is preceded by a plot of the observed
#' network, with nodes sorted by the group they are most likely to instantiate (senders along rows and receivers along columns for bipartite
#' models). In that plot a cell is black if its two nodes have a tie in any time period: for models of several periods it shows the union 
#' of the networks of all periods, which can leave few cells white.  "\code{membership}" plots average membership in each latent group by time period ("\code{membership_1}" and "\code{membership_2}" 
#' are accepted as shorthand for the senders and the receivers of bipartite models). "\code{effect}" provides a series of plots
#' showing the estimated effect of a shift in monadic covariate values. "\code{effectchange}" plots the average predicted probability of edge
#' formation of each node before and after such a shift. "\code{hmm}" plots the estimated probability of each hidden Markov state by time period.
#' @param FX with \code{type == "effect"} or \code{type == "effectchange"}; a list resulting from a call to \code{covFX}.
#' Type \code{"effectchange"} uses its elements \code{"Node New Avg Predicted"} and \code{"Node Orig Avg Predicted"}: the average predicted 
#' probabilities of edge formation of each node after and before the shift.
#' @param node with \code{type == "membership"}; identifier(s) of the node(s) for which group membership should be plotted. Defaults to all nodes.
#' @param family for bipartite models, with \code{type == "membership"}, \code{type == "effect"} or \code{type == "effectchange"}; integer indicating
#' the family of nodes to be plotted: 1 (the default) for senders, 2 for receivers.
#' @param nodelabel with \code{type == "effect"} or \code{type == "effectchange"}; optional vector of labels to be used in the node-level plot
#' instead of the node identifiers. It must have one element per row of the monadic data (of family \code{family}) used to estimate the model, in the same order.
#' @param ... With \code{type == "groups"}, optional \code{vertex.label} and \code{vertex.color}: vectors of labels and colors for the
#' groups (for bipartite models, those of senders followed by those of receivers). Ignored otherwise.
#'
#' @return For types \code{"membership"} and \code{"hmm"}, and for type \code{"groups"} of bipartite models, the requested plot as
#' a \code{ggplot} object. Other types are drawn on the current graphics device, and return \code{NULL} invisibly.
#'
#' @details Types \code{"blockmodel"}, \code{"membership"} and \code{"hmm"} require package \code{ggplot2}; so does type \code{"groups"}
#' for bipartite models, together with package \code{ggraph}.
#'
#' @method plot mmsbm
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
#' ## Plot blockmodel as network
#' plot(lazega_mmsbm)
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
#' ## Groups of elites (above) and of campaigns (below), and average
#' ## membership of campaigns in each of their groups
#' ## (strictly require ggplot2 and ggraph)
#' if(requireNamespace("ggplot2", quietly = TRUE)){
#'   if(requireNamespace("ggraph", quietly = TRUE)){
#'     plot(elite_mmsbm)
#'   }
#'   plot(elite_mmsbm, type = "membership", family = 2)
#' }
#'

plot.mmsbm <- function(x, type="groups", FX=NULL, node=NULL, family=1, nodelabel=NULL, ...){
  ## Names that earlier bipartite versions of the package gave to the membership plots
  if(identical(type, "membership_1") || identical(type, "membership_2")){
    family <- match(type, c("membership_1", "membership_2"))
    type <- "membership"
  }
  type <- match.arg(type, c("groups", "blockmodel", "membership", "effect", "effectchange", "hmm"))
  if((type %in% c("effect", "effectchange")) && !(is.list(FX) && (length(FX) >= 5L))){
    stop("Plots of type \"", type, "\" need 'FX', the result of a call to covFX().")
  }
  switch(type,
         groups = .plotGroups(x, ...),
         blockmodel = .plotBlockmodel(x),
         membership = .plotMembership(x, node, family),
         effect = .plotEffect(x, FX, family, nodelabel),
         effectchange = .plotEffectChange(x, FX, family, nodelabel),
         hmm = .plotShares(x$Kappa, colnames(x$Kappa), "Kappa", "State", "HMM State"))
}

## Blockmodel as a network of groups: nodes are groups, sized by average membership in them,
## and edges are colored by the probability of a tie between members of the groups they join.
## Groups of a single family are drawn on a circle; those of two families, on two rows.
.plotGroups <- function(x, vertex.label = NULL, vertex.color = NULL, ...){
  fams <- seq_len(.nfam(x))
  n_blocks <- vapply(fams, function(f)nrow(.fam(x, "MixedMembership", f)), 1L)
  n_vertex <- sum(n_blocks)
  membership <- unlist(lapply(fams, function(f)rowMeans(.fam(x, "MixedMembership", f)))) * 100
  if(is.null(vertex.label)){
    vertex.label <- paste0(rep(c("G", "H")[fams], n_blocks), sequence(n_blocks))
  }
  if(is.null(vertex.color)){
    vertex.color <- if(length(fams) > 1L) "gray50" else "white"
  }
  if((length(vertex.label) != n_vertex) || !(length(vertex.color) %in% c(1L, n_vertex))){
    stop("'vertex.label' and 'vertex.color' must have one element per group (", n_vertex, ").")
  }
  edge_prob <- plogis(x$BlockModel)

  if(length(fams) == 1L){
    colRamp <- colorRamp(c("#DCDCDC","#808080","#000000"))
    g.mode <- ifelse(x$forms$directed, "directed", "undirected")
    block.G <- igraph::graph_from_adjacency_matrix(edge_prob, mode=g.mode, weighted=TRUE)
    ## Edges are shaded by where their probability lies in the range of all of them (a single
    ## group, or equal probabilities, have no range)
    e.weight <- if(diff(range(igraph::E(block.G)$weight)) > 0){
      (1/diff(range(igraph::E(block.G)$weight))) * (igraph::E(block.G)$weight - max(igraph::E(block.G)$weight)) + 1
    } else {
      rep(1, igraph::ecount(block.G))
    }
    e.cols <- rgb(colRamp(e.weight), maxColorValue = 255)
    times.arg <- if(g.mode == "directed") {
      n_blocks
    } else {
      rev(seq_len(n_blocks))
    }
    ## Loops point away from the center of the circle
    loop.rads <- -(((seq_len(n_blocks) - 1) / max(n_blocks - 1, 1) * (2 * pi)) %% (2 * pi))
    loop.rads <- rep(loop.rads, times = times.arg)
    igraph::plot.igraph(block.G, main = "",
                        edge.width=4, edge.color=e.cols,  edge.curved = x$forms$directed, edge.arrow.size = 0.65,
                        edge.loop.angle = loop.rads,
                        vertex.size=membership + 20, vertex.color=vertex.color, vertex.frame.color="black",
                        vertex.label=vertex.label, vertex.label.font=2, vertex.label.cex=1, vertex.label.color="black",
                        layout = igraph::layout_in_circle)
    .bar.legend(colRamp, range(igraph::E(block.G)$weight))
    return(invisible(NULL))
  }

  .needPackage(c("ggplot2", "ggraph"))
  in_family <- rep(fams, n_blocks)
  edges <- data.frame(from = c(row(edge_prob)), to = n_blocks[1] + c(col(edge_prob)), weight = c(edge_prob))
  vertices <- data.frame(name = seq_len(n_vertex), label = vertex.label, membership = membership,
                         stringsAsFactors = FALSE)
  block.G <- igraph::graph_from_data_frame(edges, directed = FALSE, vertices = vertices)
  ## Families on centered rows, senders above receivers, groups in order
  x_pos <- sequence(n_blocks) - (n_blocks[in_family] + 1) / 2
  y_pos <- max(fams) - in_family
  ggraph::ggraph(block.G, layout = "manual", x = x_pos, y = y_pos) +
    ggraph::geom_edge_link(.aesNames(colour = "weight"), linewidth = 1.5) +
    ggraph::geom_node_point(.aesNames(size = "membership"), colour = vertex.color,
                            show.legend = FALSE) +
    ggraph::scale_edge_colour_gradient("Edge\nProbability",
                                       low = "gray90", high = "black",
                                       limits = c(0, 1),
                                       guide = ggraph::guide_edge_colourbar()) +
    ggplot2::scale_size_area(max_size = 15, guide = "none") +
    ggraph::geom_node_text(.aesNames(label = "label"),
                           fontface = "bold",
                           size = 5,
                           nudge_y = ifelse(y_pos > 0, 0.17, -0.17)) +
    ggplot2::scale_x_continuous(expand = c(0, 0.5)) +
    ggplot2::scale_y_continuous(expand = c(0, 0.3)) +
    ggplot2::theme_void() +
    ggplot2::theme(legend.justification = "center",
                   legend.title = ggplot2::element_text(size = 12)) +
    ggplot2::coord_cartesian(clip = "off")
}

## Observed network with nodes sorted by the group they most often instantiate, followed
## by a tile plot of the probabilities of ties between groups
.plotBlockmodel <- function(x){
  .needPackage("ggplot2")
  fams <- seq_len(.nfam(x))
  sorted <- lapply(fams, function(f){
    nodes <- as.character(unique(.famdata(x, f)[,"(nid)"]))
    clusters <- head(x, n = length(nodes), family = f)
    node.mems <- vapply(clusters, function(y)y[nodes], numeric(length(nodes)))
    csort <- apply(node.mems, 1, which.max)
    corder <- order(csort, -node.mems[cbind(seq_along(nodes), csort)])
    breaks <- cumsum(tabulate(csort, ncol(node.mems)))
    list(nodes = nodes[corder],
         breaks = breaks[(breaks > 0) & (breaks < length(nodes))])
  })
  senders <- sorted[[1]]
  receivers <- sorted[[.rfam(x)]]
  MMat <- tapply(x$Y, list(factor(x$dyadic.data[,"(sid)"], levels = senders$nodes),
                           factor(x$dyadic.data[,"(rid)"], levels = receivers$nodes)), sum)
  MMat[is.na(MMat)] <- 0
  ## In a single family of nodes, ties are shown regardless of their direction
  if(length(fams) == 1L){
    MMat <- MMat + t(MMat)
    diag(MMat) <- 0
  }
  axis_lab <- if(length(fams) > 1L) paste("Family", c(1, .rfam(x)), "Nodes") else c("", "")
  plot(1, 1,
       xlim = c(.5, ncol(MMat) + .5),
       ylim = c(.5, nrow(MMat) + .5),
       main = "",
       xlab = axis_lab[2],
       ylab = axis_lab[1],
       type = "n", axes = FALSE)
  polygon.color <- c("white", "black")[1 + (MMat > 0)]
  graphics::rect(col(MMat) - .5, nrow(MMat) - row(MMat) + .5,
                 col(MMat) + .5, nrow(MMat) - row(MMat) + 1.5,
                 border = polygon.color,
                 col = polygon.color)
  abline(h = nrow(MMat) - senders$breaks + .5,
         v = receivers$breaks + .5,
         col="red", lty=2, lwd=2, xpd = FALSE)

  bm <- x$BlockModel
  if(!x$forms$directed){
    bm[upper.tri(bm)] <- NA
  }
  dm <- data.frame(Sender = rep(rownames(bm), times = ncol(bm)),
                   Receiver = rep(colnames(bm), each = nrow(bm)),
                   Val = plogis(c(bm)))
  dm <- dm[complete.cases(dm),]
  dm$Sender  <- factor(dm$Sender, levels=rev(rownames(bm)))
  dm$Receiver  <- factor(dm$Receiver, levels=colnames(bm))
  p <- ggplot2::ggplot(.aesNames(y = "Sender", x = "Receiver", fill="Val"), data = dm) +
    ggplot2::ggtitle("Edge Formation Between Blocs") +
    ggplot2::geom_tile(color = "white") +
    ggplot2::theme_bw() +
    ggplot2::scale_fill_gradient2(low = "#FEE0D2", mid = "#FB6A4A", high = "#99000D",
                                  midpoint = max(dm$Val)/2, limits = c(0,max(dm$Val)), name="Edge\nProbability")
  print(p)
  invisible(NULL)
}

## Average membership in each latent group by time period, among the nodes of a family
.plotMembership <- function(x, node, family){
  monad <- .famdata(x, family)
  MixedMembership <- .fam(x, "MixedMembership", family)
  if(is.null(node)){
    nr <- seq_len(nrow(monad))
  } else {
    nr <- which(monad[,"(nid)"] %in% node)
    if(!length(nr)){
      stop("No node identified as ", paste(node, collapse = ", "), " in the monadic data of the model.")
    }
  }
  avgmems <- lapply(1:nrow(MixedMembership), function(y){
    tapply(MixedMembership[y,nr], monad[nr,"(tid)"], mean)})
  .plotShares(do.call(rbind, avgmems), colnames(x$Kappa), "Avg.Membership", "Group", "Group")
}

## Stacked plot of shares over time. `shares` has one row per category and one column per
## time period, named after it; `periods` are the time periods of the model, in order;
## `value` and `category` name the shares and their categories in the plot
.plotShares <- function(shares, periods, value, category, legend){
  .needPackage("ggplot2")
  time <- .timeAxis(colnames(shares), periods)
  dat <- data.frame(rep(time$at, nrow(shares)),
                    c(t(shares)),
                    factor(rep(1:nrow(shares), each = ncol(shares)), levels = nrow(shares):1))
  colnames(dat) <- c("Time", value, category)
  ## An area needs at least two periods
  geom <- if(ncol(shares) > 1L) ggplot2::geom_area else ggplot2::geom_bar
  p <- ggplot2::ggplot() +
    geom(.aesNames(y = value, x = "Time", fill = category), data = dat,
         stat="identity", position="stack") +
    ggplot2::guides(fill=ggplot2::guide_legend(title=legend))
  ## Default axis breaks are of no use for a single period, or for periods that are not numbers
  if(!time$is_number || (ncol(shares) == 1L)){
    p <- p + ggplot2::scale_x_continuous(breaks = time$at, labels = time$labels)
  }
  return(p)
}

## Positions along an axis of the time periods in `labels`: their values if they are
## numbers, their order among the time periods of the model otherwise
.timeAxis <- function(labels, periods){
  at <- suppressWarnings(as.numeric(labels))
  is_number <- !anyNA(at)
  list(at = if(is_number) at else match(labels, periods),
       labels = labels,
       is_number = is_number)
}

## Effects of a shift in a monadic covariate, as computed by covFX(): their distribution
## over dyads, their average by time period, and their average by node
.plotEffect <- function(x, FX, family, nodelabel){
  ## Stops, before anything is drawn, if `FX` is not for the nodes of this family
  nodes <- .nodeEffects(x, FX, family)
  cov <- strsplit(names(FX)[1], " ")[[1]][5]
  hist(FX[[5]], main=paste("Distribution of Marginal Effects:", cov),
       xlab=paste("Effect of", cov, "on Pr(Edge Formation)"))

  time <- .timeAxis(names(FX[[2]]), colnames(x$Kappa))
  in_time <- order(time$at)
  plot(time$at[in_time], FX[[2]][in_time], type="o",
       xlab="Time", ylab=paste("Effect of", cov, "on Pr(Edge Formation)"), main="Marginal Effect over Time",
       xaxt = if(time$is_number) "s" else "n")
  if(!time$is_number){
    axis(1, at = time$at, labels = time$labels)
  }

  nodes_labels <- .nodeLabels(x, names(nodes), family, nodelabel)
  plot(1, type="n", xlab="Node-Level Estimated Effect", ylab="",
       xlim=c(min(nodes), max(nodes) + 0.001),
       ylim = c(0, length(nodes)), yaxt="n")
  for(i in seq_along(nodes)){
    points(nodes[i],i, pch=19)
    text(nodes[i],i, nodes_labels[i], pos=4, cex=0.7)
  }
  invisible(NULL)
}

## Average predicted probability of edge formation of each node before (gray) and after
## (black) a shift in a monadic covariate, with nodes sorted by the effect of the shift.
.plotEffectChange <- function(x, FX, family, nodelabel){
  nodes <- names(.nodeEffects(x, FX, family))
  predicted <- FX[c("Node Orig Avg Predicted", "Node New Avg Predicted")]
  if(any(vapply(predicted, function(p)is.null(p) || !all(nodes %in% names(p)), TRUE))){
    stop("'FX' must hold the average predicted probabilities of every node before and after the shift, ",
         "as returned by covFX() (elements \"Node Orig Avg Predicted\" and \"Node New Avg Predicted\").")
  }
  orig_nodes <- predicted[[1]][nodes]
  predicted_nodes <- predicted[[2]][nodes]
  plot(1, type="n", xlab="Node-Level Avg. Predicted Pr(Edge Formation)", ylab="",
       xlim=c(min(c(predicted_nodes,orig_nodes)), max(c(predicted_nodes,orig_nodes)) + 0.001),
       ylim = c(0, length(nodes)), yaxt="n")
  graphics::segments(orig_nodes, seq_along(nodes), predicted_nodes, seq_along(nodes), lty="dashed", col="gray")
  points(orig_nodes, seq_along(nodes), pch=19, col="gray")
  points(predicted_nodes, seq_along(nodes), pch=19)
  text(pmax(predicted_nodes, orig_nodes), seq_along(nodes),
       .nodeLabels(x, nodes, family, nodelabel), pos=4, cex=0.5)
  legend("top", legend = c("Original", "Shifted"), pch = 19, col = c("gray", "black"), bty = "n",
         horiz = TRUE, inset = c(0, -0.1), xpd = TRUE)
  invisible(NULL)
}

## Node-level effects in `FX`, the result of covFX(), for the nodes of a family; sorted
.nodeEffects <- function(x, FX, family){
  nodes <- sort(FX[[3]])
  nodes <- nodes[names(nodes) %in% .famdata(x, family)[,"(nid)"]]
  ## covFX() records the family in the name of the node-level effects of bipartite models
  fx_family <- suppressWarnings(as.integer(sub("^.*\\(Family ([0-9]+)\\)$", "\\1", names(FX)[3])))
  if(!is.na(fx_family) && (fx_family != family)){
    stop("'FX' holds the effects of a covariate of the nodes of family ", fx_family, ": use family = ", fx_family, ".")
  }
  if(length(nodes) == 0L){
    stop("None of the nodes with effects in 'FX' is in the monadic data of the model.")
  }
  nodes
}

## Labels of the nodes of a family identified by `ids`: the identifiers, unless `nodelabel`
## has a label for each row of the monadic data of the family
.nodeLabels <- function(x, ids, family, nodelabel){
  if(is.null(nodelabel)){
    return(ids)
  }
  nid <- .famdata(x, family)[,"(nid)"]
  if(length(nodelabel) != length(nid)){
    stop("'nodelabel' must have one element per row of the monadic data of the model (", length(nid), ").")
  }
  nodelabel[match(ids, nid)]
}
