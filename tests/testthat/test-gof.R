## gof(): posterior predictive checks on structural features of the network

## Shares of the nodes with at least one tie that have each indegree, from zero to the largest
indegree_shares <- function(senders, receivers){
  nodes <- unique(c(senders, receivers))
  indegree <- tabulate(match(receivers, nodes), length(nodes))
  tabulate(indegree + 1, max(indegree) + 1) / length(nodes)
}

test_that("gof() returns a plot with the observed and simulated statistics behind it", {
  skip_if_not_installed("ggplot2")
  fit <- test_fit("uni_static")
  p <- gof(fit, samples = 5, seed = 1)
  expect_s3_class(p, "ggplot")
  with_null_device(expect_error(print(p), NA))
  stats <- p$data
  expect_named(stats, c("GOF", "Val", "LB", "Est", "UB", "Observed"))
  ## "Degree" of a directed network is reported as indegree and outdegree
  expect_setequal(unique(stats$GOF), c("Geodesics", "Indegree", "Outdegree"))
  expect_true(all(stats$LB <= stats$Est & stats$Est <= stats$UB))
  expect_true(all(stats$Observed >= 0 & stats$Observed <= 1))
  expect_false(anyNA(stats))
  ## The same seed gives the same simulated networks
  expect_identical(gof(fit, samples = 5, seed = 1)$data, stats)
  ## A statistic that is asked for twice ("Degree" stands for the other two) is reported once
  expect_identical(gof(fit, gof_stat = c("Geodesics", "Degree", "Indegree", "Outdegree"), samples = 5, seed = 1)$data, stats)
  expect_identical(anyDuplicated(stats[c("GOF", "Val")]), 0L)
})

test_that("the level of the intervals of the simulated statistics can be set", {
  skip_if_not_installed("ggplot2")
  fit <- test_fit("uni_static")
  wide <- gof(fit, gof_stat = "Indegree", samples = 20, seed = 1)$data
  narrow <- gof(fit, gof_stat = "Indegree", samples = 20, seed = 1, level = 0.5)$data
  expect_identical(narrow[c("GOF", "Val", "Est", "Observed")], wide[c("GOF", "Val", "Est", "Observed")])
  expect_true(all(narrow$LB >= wide$LB & narrow$UB <= wide$UB))
  expect_gt(sum(narrow$UB - narrow$LB < wide$UB - wide$LB), 5)
})

test_that("degree statistics are reported at the degrees they belong to", {
  skip_if_not_installed("ggplot2")
  fit <- test_fit("uni_static")
  d <- test_data("uni_static")
  stats <- gof(fit, gof_stat = "Indegree", samples = 3, seed = 1)$data
  stats <- stats[order(stats$Val), ]
  ties <- d$dyad[d$dyad$y == 1, ]
  observed <- indegree_shares(ties$sender, ties$receiver)
  ## From a degree of zero on, without gaps; values beyond the largest observed degree were
  ## found in simulated networks only, and have an observed share of zero
  expect_identical(stats$Val, as.numeric(seq_len(nrow(stats)) - 1))
  expect_gte(nrow(stats), length(observed))
  expect_equal(stats$Observed, c(observed, rep(0, nrow(stats) - length(observed))))
  expect_equal(sum(stats$Observed), 1)
})

test_that("numeric node identifiers are labels, not positions of nodes", {
  skip_if_not_installed("ggplot2")
  d <- test_data("uni_static")
  nodes <- d$monad$node
  stats <- lapply(list(0, 1000, 0.5), function(shift){
    dyad <- transform(d$dyad, sender = match(sender, nodes) + shift, receiver = match(receiver, nodes) + shift)
    monad <- transform(d$monad, node = match(node, nodes) + shift)
    fit <- mmsbm(y ~ z, ~ x, senderID = "sender", receiverID = "receiver", nodeID = "node",
                 data.dyad = dyad, data.monad = monad, n.blocks = 2,
                 mmsbm.control = list(seed = 123, svi = FALSE, hessian = FALSE))
    gof(fit, samples = 3, seed = 1)$data
  })
  ## Identifiers 1001, 1002, ... add no nodes without ties, and identifiers that are not whole
  ## numbers are accepted
  expect_identical(stats[[2]], stats[[1]])
  expect_identical(stats[[3]], stats[[1]])
  ## At most 20 nodes: a node without ties is a twentieth of them or more
  indegree <- stats[[2]][stats[[2]]$GOF == "Indegree", ]
  expect_true(all(indegree$Observed == 0 | indegree$Observed >= 1 / 20 - 1e-12))
})

test_that("gof() treats an observed network without ties as an empty network", {
  skip_if_not_installed("ggplot2")
  fit <- test_fit("uni_static")
  fit$Y[] <- 0L
  stats <- gof(fit, gof_stat = "Indegree", samples = 3, seed = 1)$data
  expect_gt(nrow(stats), 0)
  expect_true(all(stats$Observed == 0))
  expect_gt(sum(stats$Est), 0)
})

test_that("gof() works on every kind of model with binary edges", {
  skip_if_not_installed("ggplot2")
  for(name in c("uni_undirected", "uni_dynamic")){
    p <- gof(test_fit(name), samples = 3, seed = 1)
    expect_s3_class(p, "ggplot")
    expect_gt(nrow(p$data), 0)
  }
  ## An undirected network has degrees, not indegrees and outdegrees
  expect_setequal(unique(gof(test_fit("uni_undirected"), samples = 3, seed = 1)$data$GOF), c("Geodesics", "Degree"))
  for(name in c("bi_static", "bi_dynamic")){
    stats <- gof(test_fit(name), samples = 3, seed = 1)$data
    expect_setequal(unique(stats$GOF), c("Geodesics", "Degree", "Degree Family 1", "Degree Family 2"))
    expect_true(all(stats$LB <= stats$UB))
  }
})

test_that("gof() reports the degrees of senders and of receivers of a bipartite network", {
  skip_if_not_installed("ggplot2")
  fit <- test_fit("bi_static")
  d <- test_data("bi_static")
  stats <- gof(fit, gof_stat = "Degree", samples = 3, seed = 1)$data
  ties <- d$dyad[d$dyad$y == 1, ]
  for(f in 1:2){
    fam <- stats[stats$GOF == paste("Degree Family", f), ]
    fam <- fam[order(fam$Val), ]
    degree <- table(ties[[c("sender", "receiver")[f]]])
    observed <- tabulate(degree + 1, max(degree) + 1) / length(degree)
    expect_equal(fam$Observed[seq_along(observed)], observed)
    expect_identical(fam$Val[1], 0)
  }
  ## A statistic that is named twice is reported once, as for one-mode networks
  expect_identical(gof(fit, gof_stat = c("Degree", "Degree"), samples = 3, seed = 1)$data, stats)
})

test_that("gof() takes new data for out-of-sample checks", {
  skip_if_not_installed("ggplot2")
  fit <- test_fit("uni_static")
  d <- test_data("uni_static")
  ## The data used in estimation, passed as new data, have the observed statistics of the fit
  in_sample <- gof(fit, gof_stat = "Indegree", samples = 3, seed = 1)$data
  as_new <- gof(fit, gof_stat = "Indegree", samples = 3, seed = 1, new.data.dyad = d$dyad)$data
  expect_equal(as_new$Observed, in_sample$Observed)
  ## New monadic data of a bipartite model under the argument names of the earlier methods
  bip <- test_fit("bi_static")
  shifted <- lapply(test_data("bi_static")$monad, function(m)transform(m, x = x + 3))
  expect_identical(gof(bip, gof_stat = "Degree", samples = 3, seed = 1, new.data.monad1 = shifted[[1]],
                       new.data.monad2 = shifted[[2]])$data,
                   gof(bip, gof_stat = "Degree", samples = 3, seed = 1, new.data.monad = shifted)$data)
  expect_warning(gof(fit, gof_stat = "Indegree", samples = 3, seed = 1, sample = 3), "gof\\(\\) does not use.*sample")
})

test_that("gof() refuses statistics that are not defined for the network", {
  skip_if_not_installed("ggplot2")
  expect_error(gof(test_fit("uni_undirected"), gof_stat = "Indegree"), "not meaningful for undirected networks: Indegree")
  expect_error(gof(test_fit("uni_undirected"), gof_stat = c("Degree", "Incoming K-stars", "3-Motifs")),
               "not meaningful for undirected networks: Incoming K-stars, 3-Motifs")
  expect_error(gof(test_fit("bi_static"), gof_stat = c("Geodesics", "Indegree", "3-Motifs")),
               "not meaningful for bipartite networks: Indegree, 3-Motifs")
  expect_error(gof(test_fit("bi_binomial")), "only available for models of binary edges")
})

test_that("gof() computes the statistics that need ergm", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ergm")
  skip_if_not_installed("network")
  expect_message(p <- gof(test_fit("uni_static"), gof_stat = "all", samples = 2, seed = 1), "Resorting to third-party package")
  expect_setequal(unique(p$data$GOF),
                  c("Geodesics", "3-Motifs", "Dyad Shared Partners", "Edge Shared Partners", "Indegree", "Outdegree",
                    "Incoming K-stars"))
  expect_false(anyNA(p$data))
  ## Numbers of shared partners and of spokes start at zero
  for(stat in c("Dyad Shared Partners", "Edge Shared Partners", "Incoming K-stars")){
    expect_identical(min(p$data$Val[p$data$GOF == stat]), 0, info = stat)
  }
  ## Bipartite networks: shared partners and stars by family of nodes
  p <- suppressMessages(gof(test_fit("bi_static"), gof_stat = "all", samples = 2, seed = 1))
  expect_setequal(unique(p$data$GOF),
                  c("Geodesics", "Degree", "Degree Family 1", "Degree Family 2", "Dyad Shared Partners Family 1",
                    "Dyad Shared Partners Family 2", "K-stars Family 1", "K-stars Family 2"))
})

test_that("gof(gof_stat = \"all\") covers the statistics defined for an undirected network", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ergm")
  skip_if_not_installed("network")
  p <- suppressMessages(gof(test_fit("uni_undirected"), gof_stat = "all", samples = 2, seed = 1))
  expect_s3_class(p, "ggplot")
  expect_setequal(unique(p$data$GOF), c("Geodesics", "Degree", "Dyad Shared Partners", "Edge Shared Partners"))
  expect_false(anyNA(p$data))
})

test_that("dyads of nodes without memberships are left out of the observed and simulated networks", {
  skip_if_not_installed("ggplot2")
  observed <- function(stats){
    res <- stats[stats$Observed > 0, c("GOF", "Val", "Observed")]
    res <- res[order(res$GOF, res$Val), ]
    rownames(res) <- NULL
    res
  }
  for(name in c("uni_static", "bi_static")){
    d <- test_data(name)
    ## One node (a sender, in the bipartite model) has no value of its predictor: under listwise
    ## deletion it has no membership in new data, and no ties are simulated for its dyads
    args <- test_call(name, list(missing = "listwise deletion", hessian = FALSE))
    if(name == "bi_static"){
      args$data.monad[[1]]$x[3] <- NA
      affected <- d$dyad$sender == d$monad[[1]]$node[3]
    } else {
      args$data.monad$x[2] <- NA
      affected <- (d$dyad$sender == d$monad$node[2]) | (d$dyad$receiver == d$monad$node[2])
    }
    fit <- do.call(mmsbm, args)
    expect_warning(stats <- gof(fit, gof_stat = "Degree", samples = 3, seed = 1,
                                new.data.dyad = d$dyad, new.data.monad = args$data.monad)$data,
                   paste(sum(affected), "of", nrow(d$dyad), "dyads are left out"))
    expect_false(anyNA(stats))
    ## The observed network is the one of the other dyads
    rest <- gof(fit, gof_stat = "Degree", samples = 3, seed = 1,
                new.data.dyad = d$dyad[!affected, ], new.data.monad = args$data.monad)$data
    expect_equal(observed(stats), observed(rest))
    ## So are dyads of new data without the observed tie or without a dyadic predictor (no
    ## monadic data are given here, and the warning does not blame them)
    fit <- test_fit(name)
    for(column in c("y", "z")){
      holed <- d$dyad
      holed[c(2, 5, 9), column] <- NA
      w <- tryCatch(gof(fit, gof_stat = "Degree", samples = 3, seed = 1, new.data.dyad = holed), warning = conditionMessage)
      expect_match(w, paste("3 of", nrow(d$dyad), "dyads are left out"), info = paste(name, column))
      expect_false(grepl("monadic", w), info = paste(name, column))
      stats <- suppressWarnings(gof(fit, gof_stat = "Degree", samples = 3, seed = 1, new.data.dyad = holed))$data
      rest <- gof(fit, gof_stat = "Degree", samples = 3, seed = 1, new.data.dyad = d$dyad[-c(2, 5, 9), ])$data
      expect_false(anyNA(stats), info = paste(name, column))
      expect_equal(observed(stats), observed(rest), info = paste(name, column))
    }
  }
})

test_that("numeric identifiers of the nodes of other periods add no nodes to a period", {
  skip_if_not_installed("ggplot2")
  ## Two periods with different nodes: the first eight in one, the other seven in the next
  d <- test_data("uni_dynamic")
  nodes <- unique(d$monad$node)
  first <- nodes[1:8]
  keep_dyad <- ((d$dyad$time == 2001) & (d$dyad$sender %in% first) & (d$dyad$receiver %in% first)) |
    ((d$dyad$time == 2002) & !(d$dyad$sender %in% first) & !(d$dyad$receiver %in% first))
  keep_monad <- ((d$monad$time == 2001) & (d$monad$node %in% first)) | ((d$monad$time == 2002) & !(d$monad$node %in% first))
  stats <- lapply(c(FALSE, TRUE), function(numeric){
    id <- function(x) if(numeric) 1000 + match(x, nodes) else x
    dyad <- transform(d$dyad[keep_dyad, ], sender = id(sender), receiver = id(receiver))
    monad <- transform(d$monad[keep_monad, ], node = id(node))
    fit <- mmsbm(y ~ z, ~ x, senderID = "sender", receiverID = "receiver", nodeID = "node", timeID = "time",
                 data.dyad = dyad, data.monad = monad, n.blocks = 2,
                 mmsbm.control = list(seed = 123, svi = FALSE, hessian = FALSE))
    res <- gof(fit, gof_stat = "Degree", samples = 3, seed = 1)$data
    ## (the observed distributions: every node of a period has a tie in it here, while a
    ## simulated network can have a node without ties, which is counted for numbers only)
    res <- res[res$Observed > 0, c("GOF", "Val", "Observed")]
    res <- res[order(res$GOF, res$Val), ]
    rownames(res) <- NULL
    res
  })
  expect_identical(stats[[2]], stats[[1]])
  expect_gt(nrow(stats[[1]]), 0)
})
