#' Posterior predictive checks using structural network characteristics
#'
#' The function generates a variety of plots that serve as posterior predictive checks on the goodness of fit of a fitted \code{mmsbm} object.
#'
#' Goodness of fit of network models has typically been established by evaluating how the structural characteristics of predicted networks 
#' compare to those of the observed network. When estimated in a Bayesian framework, this approach is equivalent to 
#' conducting posterior predictive checks on these structural quantities of interest. When \code{new.data.dyad} and/or \code{new.data.monad} are
#' passed that are different from those used in estimation, this is equivalent to conducting posterior predictive checks out-of-sample. 
#' 
#' The set of structural features used to determine goodness of fit is somewhat arbitrary, and chosen mostly to incorporate various 
#' first order, second order, and (to the extent possible) third-order characteristics of the network. "Geodesics" focuses on the distribution over 
#' observed and predicted geodesic distances between nodes; "Indegree" and "Outdegree" focuses on the distribution over incoming and outgoing connections 
#' per node; "3-motifs" focus on a distribution over possible connectivity patterns between triads (i.e. the triadic census); "Dyad Shared Partners" focuses on the distribution
#' over the number of shared partners between any two dyads; "Edge Shared Partners" is similarly defined, but w.r.t. edges, rather than dyads; and finally
#' "Incoming K-stars" focuses on a frequency distribution over stars with k=1,... spokes. 
#' 
#' Obtaining samples of the last three structural features can be very computationally expensive, and is discouraged on networks with more than 50
#' nodes.
#' 
#' Bipartite networks are treated as undirected networks between two families of nodes (senders, family 1, and receivers, family 2). 
#' For them, "Degree" additionally reports the distribution of the number of connections of the nodes of each family; "Dyad Shared Partners" 
#' is computed separately for pairs of nodes of each family; and "Incoming K-stars" is replaced by the distribution over stars centered on 
#' nodes of each family. "Indegree", "Outdegree", "3-Motifs" and "Edge Shared Partners" are not defined for these networks. 
#' 
#' Every distribution is reported over the values (degrees, distances, numbers of partners) found in the observed or in the simulated 
#' networks, each at its own value along the horizontal axis (a degree of zero at zero); a value found only in the simulated networks 
#' has an observed frequency of zero, and one found only in the observed network, a simulated frequency of zero.
#' 
#' For bipartite networks, and for networks whose nodes are identified by character strings, structural features are computed on the nodes 
#' that have at least one connection in the corresponding (observed or simulated) network. In unipartite networks whose nodes are identified 
#' by numbers, the nodes of each time period are taken in the order of their identifiers, and those without a connection are also 
#' counted, up to the last node that has one; the identifiers themselves need not be consecutive, or whole numbers. The function is only available for models of 
#' binary edges.  
#' 
#' Dyads for which \code{\link{simulate.mmsbm}} returns no tie (see its Value), and dyads of \code{new.data.dyad} 
#' whose observed tie is missing, are left out of the observed and of the simulated networks, with a warning.
#'  
#'  
#' @param x An object of class \code{mmsbm}, a result of a call to \code{mmsbm}.
#' @param gof_stat Character vector. Accepts any subset from "Geodesics","Degree", "Indegree", "Outdegree", "3-Motifs",
#'                 "Dyad Shared Partners", "Edge Shared Partners", and "Incoming K-stars", or "all". Defaults to 
#'                 \code{c("Geodesics", "Degree")}. For directed unipartite networks, "Degree" is reported as "Indegree" 
#'                 and "Outdegree"; "Indegree", "Outdegree", "3-Motifs" and "Incoming K-stars" are not defined for undirected 
#'                 networks, and requesting them is an error. "all" stands for the features that are defined for the network: 
#'                 all of them in directed unipartite networks; "Geodesics", "Degree", "Dyad Shared Partners" and 
#'                 "Edge Shared Partners" in undirected unipartite networks; and "Geodesics", "Degree", "Dyad Shared Partners" 
#'                 and "Incoming K-stars" in bipartite networks, as described in the details. 
#'                 See details.
#' @param level Double. Level of credible interval for posterior predictive distribution around structural quantities of interest. 
#'              Defaults to 0.95.
#' @param samples Integer. Number of sampled networks from model's posterior predictive using \code{\link{simulate.mmsbm}}. 
#'                Defaults to 50.
#' @param new.data.dyad See \code{\link{simulate.mmsbm}}. Enables out-of-sample checking. Must include the 
#'                      observed edges, under the name of the response in the dyadic formula of the model.
#' @param new.data.monad See \code{\link{simulate.mmsbm}}. Enables out-of-sample checking.
#' @param seed See \code{\link{simulate.mmsbm}}.
#' @param ... \code{new.data.monad1} and \code{new.data.monad2}, the names under which earlier development versions took the 
#'     new monadic data of senders and of receivers, are accepted in place of \code{new.data.monad}. Other arguments are ignored, 
#'     with a warning for named ones.
#'
#' @return A \code{ggplot} object, with a panel per structural feature: the observed distribution (red line) over the 
#'         intervals, of level \code{level}, of the distributions in the simulated networks (gray bars). In models of several 
#'         time periods, each period is a network of its own, and the observed distribution is the median over periods. 
#'         The plotted values are in its \code{data} element.
#'    
#' @author Santiago Olivella (olivella@@unc.edu), Adeline Lo (aylo@@wisc.edu), Tyler Pratt (tyler.pratt@@yale.edu), Kosuke Imai (imai@@harvard.edu)
#' @examples 
#' library(NetMix)
#' ## Load datasets
#' data("lazega_dyadic")
#' data("lazega_monadic")
#' 
#' ## Estimate model with 2 groups
#' lazega_mmsbm <- mmsbm(SocializeWith ~ Coworkers,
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
#' ## Plot observed (red) and simulated (gray) distributions over 
#' ## indegrees
#' ## (typically a larger number of samples would be taken) 
#' ## (strictly requires ggplot2)
#' 
#' if(requireNamespace("ggplot2", quietly = TRUE)){
#'   gof(lazega_mmsbm, gof_stat = "Indegree", samples = 2)
#' }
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
#' ## Degrees of all nodes, and of the nodes of each family
#' if(requireNamespace("ggplot2", quietly = TRUE)){
#'   gof(elite_mmsbm, gof_stat = "Degree", samples = 2)
#' }
#'

gof <- function (x, ...) {
  UseMethod("gof", x)
}

#' @method gof mmsbm
#' @rdname gof
gof.mmsbm <- function(x,
                      gof_stat = c("Geodesics","Degree"),
                      level = 0.95,
                      samples = 50,
                      new.data.dyad = NULL,
                      new.data.monad  = NULL, 
                      seed = NULL,
                      ...
                      ){
  .needPackage("ggplot2")
  new.data.monad <- .newMonad(x, new.data.monad, list(...), "gof()")
  if(!is.null(x$forms$trialsID)){
    stop("Goodness of fit statistics are only available for models of binary edges.")
  }
  bipartite <- .nfam(x) > 1L
  by_family <- function(stat){
    paste(stat, "Family", 1:2)
  }
  
  if((length(gof_stat) == 1) && (gof_stat == "all")){
    gof_stat <- if(bipartite){
      c("Geodesics", "Dyad Shared Partners", "Degree", "Incoming K-stars")
    } else if(x$forms$directed){
      c("Geodesics","3-Motifs", "Dyad Shared Partners", "Edge Shared Partners", "Indegree","Outdegree","Degree","Incoming K-stars")
    } else {
      c("Geodesics", "Dyad Shared Partners", "Edge Shared Partners", "Degree")
    }
  }
  if(bipartite){
    undefined <- intersect(gof_stat, c("Indegree", "Outdegree", "3-Motifs", "Edge Shared Partners"))
    if(length(undefined) > 0){
      stop("Requested statistic not meaningful for bipartite networks: ", paste(undefined, collapse = ", "), ".")
    }
    if("Degree"%in%gof_stat){
      gof_stat <- c(gof_stat, by_family("Degree"))
    }
  } else {
    if(x$forms$directed & ("Degree"%in%gof_stat)){
      gof_stat <- c(gof_stat[-which(gof_stat=="Degree")],"Indegree","Outdegree")
    }
    undefined <- intersect(gof_stat, c("Indegree", "Outdegree", "3-Motifs", "Incoming K-stars"))
    if((length(undefined) > 0) && !x$forms$directed){
      stop("Requested statistic not meaningful for undirected networks: ", paste(undefined, collapse = ", "), ".")
    }
  }
  ## (a statistic asked for twice, as "Indegree" next to "Degree" or in "all", is computed once)
  gof_stat <- unique(gof_stat)
  if(any(c("Dyad Shared Partners", "Edge Shared Partners","Incoming K-stars")%in%gof_stat)){
    .needPackage(c("ergm", "network"))
    message("Resorting to third-party package \"ergm\"; expect substantial increase in computation time.\n")
  }
  if(bipartite){
    if("Dyad Shared Partners"%in%gof_stat){
      gof_stat <- c(gof_stat[-which(gof_stat=="Dyad Shared Partners")], by_family("Dyad Shared Partners"))
    }
    if("Incoming K-stars"%in%gof_stat){
      message("Incoming K-stars are only defined for directed networks; computing k-stars by family of nodes instead.\n")
      gof_stat <- c(gof_stat[-which(gof_stat=="Incoming K-stars")], by_family("K-stars"))
    }
  }
  
  ## Define helper functions
  ## Nodes of a bipartite network that belong to family `f` (senders are stored first)
  in_family <- function(y, f){
    igraph::vertex_attr(y, "type") == (f == 2)
  }
  ## Degree distribution of (a subset of) the nodes, named after the degrees: zero to the 
  ## largest one found. A network without ties has no nodes, and no distribution. 
  degree_dist <- function(y, ...){
    if(igraph::gorder(y) == 0L){
      return(numeric(0))
    }
    res <- igraph::degree_distribution(y, ...)
    names(res) <- seq_along(res) - 1L
    res
  }
  ## Distribution of an ergm term evaluated at 0, ..., `max_val` (none for a network 
  ## without ties). Bipartite networks are passed as matrices with senders along rows. 
  ## ergm finds `net` in the environment of the formula.
  ergm_dist <- function(y, term, max_val){
    if(igraph::gorder(y) == 0L){
      return(numeric(0))
    }
    if(bipartite){
      net <- network::network(igraph::as_adjacency_matrix(y, sparse=FALSE)[in_family(y, 1), in_family(y, 2), drop = FALSE],
                              directed=FALSE, bipartite=TRUE)
    } else {
      net <- network::network(igraph::as_adjacency_matrix(y, sparse=FALSE), directed=igraph::is_directed(y))
    }
    ergm_form <- eval(bquote(net ~ .(as.name(term))(0:.(max_val))))
    prop.table(getS3method("summary", "formula", envir=asNamespace("ergm"))(ergm_form))
  }
  ## Statistic `gof` of every network in `nets`: values named after what they are evaluated at 
  ## (a degree, a distance, a number of partners), one set per network 
  gof_getter <- function(gof, nets){
    ## Statistics of the nodes of one family of a bipartite network ("<statistic> Family <f>");
    ## shared partners and stars are counted among the nodes of the other family
    by_fam <- regmatches(gof, regexec("^(.*) Family ([12])$", gof))[[1]]
    if(length(by_fam) > 0){
      f <- as.integer(by_fam[3])
      return(switch(by_fam[2],
                    "Degree" = lapply(nets,
                                      function(y){
                                        degree_dist(y, v = igraph::V(y)[in_family(y, f)])
                                      }),
                    "Dyad Shared Partners" = sapply(nets,
                                                    function(y){
                                                      ergm_dist(y, paste0("b", f, "dsp"), sum(in_family(y, 3L - f)) - 2)
                                                    }),
                    "K-stars" = sapply(nets,
                                       function(y){
                                         ergm_dist(y, paste0("b", f, "star"), sum(in_family(y, 3L - f)) - 1)
                                       })))
    }
    switch(gof,
           "Indegree" = lapply(nets, degree_dist, mode = "in"),
           "Outdegree" = lapply(nets, degree_dist, mode = "out"),
           "Degree" = lapply(nets, degree_dist, mode = "all"),
           "Geodesics" = lapply(nets,
                               function(y){
                                 prop.table(table(igraph::distances(y)))
                               }),
           "3-Motifs" = sapply(nets,
                            function(y){
                              res <- igraph::triad_census(y)
                              res/sum(res, na.rm=TRUE)
                            }),
           "Dyad Shared Partners" = sapply(nets,
                                           function(y){
                                             ergm_dist(y, "dsp", igraph::gorder(y) - 2)
                                           }),
           "Edge Shared Partners" = sapply(nets,
                                           function(y){
                                             ergm_dist(y, "esp", igraph::gorder(y) - 2)
                                           }),
           "Incoming K-stars" = sapply(nets,
                                       function(y){
                                         ergm_dist(y, "istar", igraph::gorder(y) - 1)
                                       })
    )
  }
  ## Network with the given edges (senders in the first column, receivers in the second) of 
  ## a time period whose nodes are `node_ids`, in increasing order. 
  ## Nodes of the two families of a bipartite network are told apart by a suffix, 
  ## as they may share identifiers (no edges, no nodes). 
  edge_net <- function(edges, node_ids){
    if(!bipartite){
      if(is.numeric(edges[,1]) && is.numeric(edges[,2])){
        ## graph_from_edgelist() takes numbers as positions of vertices, and makes a vertex
        ## for every whole number up to the largest one: numeric identifiers are replaced
        ## by their rank among the identifiers of the period, so that identifiers other than
        ## 1, 2, ... (and the nodes of other periods) add no vertices
        edges <- cbind(match(edges[,1], node_ids), match(edges[,2], node_ids))
      }
      return(igraph::graph_from_edgelist(as.matrix(edges), x$forms$directed))
    }
    ids <- list(paste0(edges[,1], "fam_1", recycle0 = TRUE), paste0(edges[,2], "fam_2", recycle0 = TRUE))
    net <- igraph::make_empty_graph(directed = FALSE)
    for(f in 1:2){
      net <- igraph::add_vertices(net,
                                  nv = length(unique(ids[[f]])),
                                  attr = list(name = unique(ids[[f]]),
                                              type = rep(f == 2, length(unique(ids[[f]])))))
    }
    igraph::add_edges(net, as.vector(rbind(ids[[1]], ids[[2]])))
  }
  ## Value at which a row of statistics is evaluated: the number its name ends in
  stat_val <- function(stat_names){
    as.numeric(sub("^.*?([0-9]+)$", "\\1", stat_names))
  }


  # Get networks

  el <- simulate(x, samples, seed=seed,
                 new.data.dyad,
                 new.data.monad)
  if(!is.null(new.data.dyad)){
    dyad <- .newTime(x, as.data.frame(new.data.dyad))
    var_names <- c(.newID(dyad$data, x$forms$senderID, "(sid)"), .newID(dyad$data, x$forms$receiverID, "(rid)"), dyad$tid)
    obs_y <- dyad$data[, all.vars(.dyadform(x))[1]]
    obs_dyad <- dyad$data[, var_names]
  } else {
    obs_dyad <- x$dyadic.data[,c("(sid)","(rid)","(tid)")]
    obs_y <- x$Y
  }
  ## simulate() returns no tie (NA) for the dyads of a node without a mixed-membership (missing
  ## predictor values in new monadic data) and for dyads without a value of a dyadic predictor;
  ## new dyadic data can also lack the observed tie. These dyads are in none of the networks,
  ## observed or simulated
  no_sim <- Reduce("|", lapply(el, is.na)) | is.na(obs_y)
  if(any(no_sim)){
    if(all(no_sim)){
      stop("No dyad has both an observed and a simulated tie: check the new data for missing values in the outcome ",
           "and in the predictors of nodes and dyads.")
    }
    warning(sum(no_sim), " of ", length(no_sim), " dyads are left out of the observed and of the simulated networks: ",
            "their observed tie is missing, or no tie can be simulated for them (a node without a mixed-membership ",
            "or a missing dyadic predictor: check the predictors in the new data for missing values).", call. = FALSE)
    el <- lapply(el, function(i)i[!no_sim])
    obs_dyad <- obs_dyad[!no_sim, , drop = FALSE]
    obs_y <- obs_y[!no_sim]
  }
  el_obs <- obs_dyad[obs_y==1, , drop = FALSE]


  ## Convert to igraph objects, one network per time period
  periods <- sort(unique(obs_dyad[,3]))
  node_ids <- lapply(periods,
                     function(y){
                       in_period <- obs_dyad[,3] == y
                       sort(unique(c(obs_dyad[in_period,1], obs_dyad[in_period,2])))
                     })
  nets_sim <- lapply(el,
                 function(i){
                   x_full <- cbind(obs_dyad, i)
                   x_sub <- x_full[x_full[,4] == 1, c(1, 2, 3)]
                   lapply(seq_along(periods),
                          function(k){
                            edge_net(x_sub[x_sub[,3]==periods[k], c(1,2)], node_ids[[k]])
                          })
                 })
  ## One observed network per time period, as for the simulated ones: a period without ties
  ## is a network without edges
  net_obs <- lapply(seq_along(periods),
                    function(k){
                      edge_net(el_obs[el_obs[,3]==periods[k], c(1, 2)], node_ids[[k]])
                    })
  ## Compute for simulated nets
  sim_stats_l <- lapply(gof_stat, gof_getter, nets = unlist(nets_sim, recursive = FALSE))
  alpha <- (1 - level)/2
  ## A statistic without values in any network (e.g. geodesics of networks without ties) is left out
  sim_stats <- mapply(function(z, y){
                       if(is.list(z)){
                         z <- do.call(.cbind.fill, z)
                       }
                       if(NROW(z) == 0L){
                         return(NULL)
                       }
                       z[is.na(z)] <- 0
                       res <- as.data.frame(t(apply(z, 1, quantile, probs = c(alpha, 0.5, level + alpha), na.rm=TRUE)))
                       names(res) <- c("LB","Est","UB")
                       res$GOF <- y
                       res$Val <- stat_val(rownames(res))
                       return(res)
                      },
                      sim_stats_l, gof_stat,
                      SIMPLIFY = FALSE)
  sim_stats_full <-  do.call("rbind",sim_stats)
  Observed_l <- lapply(gof_stat, gof_getter, nets = net_obs)
  obs_stats <- mapply(function(z, y){
                        if(is.list(z)){
                          z <- do.call(.cbind.fill, z)
                        }
                      if(NROW(z) == 0L){
                        return(NULL)
                      }
                      z[is.na(z)] <- 0
                      res <- data.frame(Observed = apply(z, 1, median, na.rm=TRUE))
                      res$GOF <- y
                      res$Val <- stat_val(rownames(res))
                      return(res)
                      },
                      Observed_l, gof_stat,
                      SIMPLIFY = FALSE)
  Observed <- do.call("rbind", obs_stats)
  ## A value found only in the simulated networks, or only in the observed ones, has frequency 
  ## zero in the others (which may have no values at all, e.g. if none of them has ties)
  if(is.null(sim_stats_full)){
    sim_stats_full <- data.frame(LB = numeric(0), Est = numeric(0), UB = numeric(0), GOF = character(0), Val = numeric(0))
  }
  if(is.null(Observed)){
    Observed <- data.frame(Observed = numeric(0), GOF = character(0), Val = numeric(0))
  }
  res_df <- merge(sim_stats_full, Observed, by = c("GOF", "Val"), all = TRUE)
  for(v in c("LB", "Est", "UB", "Observed")){
    res_df[[v]][is.na(res_df[[v]])] <- 0
  }

  ## Plot results
  return(ggplot2::ggplot(data=res_df, .aesNames(x="Val", y="Observed")) +
    ggplot2::facet_wrap(~GOF, scales="free") +
    ggplot2::geom_linerange(.aesNames(ymin="LB", ymax="UB"), col="gray60", lwd=2) +
    ggplot2::geom_line(.aesNames(y="Observed"), lwd=1.1, alpha=0.5, col="darkred") +
    ggplot2::theme_bw() +
    ggplot2::xlab("") +
    ggplot2::ylab("Density"))
}
