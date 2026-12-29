test_that("initial clusters from k-means are numbered in the order in which they first appear", {
  skip_if(utils::packageVersion("testthat") < "3.2.0", "needs local_mocked_bindings()")
  ## The numbering of k-means depends on the random start it returns, and which start that is
  ## can depend on the platform. Here k-means is made to number its clusters in the reverse of
  ## the order in which they first appear, and the fitter to hand back the initial values it
  ## is given without fitting anything: whatever partition k-means finds, the initial groups
  ## and states are in order only if they were renumbered.
  fitter_args <- names(formals(NetMix:::mmsbm_fit))
  local_mocked_bindings(
    kmeans = function(...){
      res <- stats::kmeans(...)
      res$cluster[] <- nrow(res$centers) + 1L - match(res$cluster, unique(res$cluster))
      res
    },
    mmsbm_fit = function(...){
      values <- stats::setNames(list(...), fitter_args)[c("pi_init", "kappa_init_t")]
      stop(structure(class = c("initial_values", "error", "condition"),
                     list(message = "initial values", call = NULL, values = values)))
    },
    .package = "NetMix")
  initial <- function(args){
    tryCatch(do.call(mmsbm, args), initial_values = function(cond)cond$values)
  }
  ## Most likely cluster of every column of `prob`, with the columns taken in order `cols`
  labels <- function(prob, cols = seq_len(ncol(prob))){
    unname(apply(prob[, cols, drop = FALSE], 2, which.max))
  }
  expect_in_order <- function(x, info){
    expect_identical(x, match(x, unique(x)), info = info)
  }

  ## Groups of a one-mode network: nodes are clustered in the order of the sociomatrix, which is
  ## the order in which they first appear in the dyadic data (as senders, then as receivers)
  uni <- test_call("uni_static")
  nodes <- unique(c(uni$data.dyad$sender, uni$data.dyad$receiver))
  expect_in_order(labels(initial(uni)$pi_init[[1]], paste0(nodes, "@1")), "one-mode")

  ## The same when nodes cannot be told apart (no ties at all), where k-means starts from given
  ## centers and all nodes fall in one cluster
  uni$data.dyad$y <- 0
  expect_in_order(labels(initial(uni)$pi_init[[1]], paste0(nodes, "@1")), "one-mode, no ties")

  ## Groups of senders and of receivers of a bipartite network
  bi <- test_call("bi_static")
  pi_init <- initial(bi)$pi_init
  expect_in_order(labels(pi_init[[1]], paste0(unique(bi$data.dyad$sender), "@1")), "senders")
  expect_in_order(labels(pi_init[[2]], paste0(unique(bi$data.dyad$receiver), "@1")), "receivers")

  ## Hidden Markov states: the first period is in the first state
  expect_in_order(labels(initial(test_call("uni_dynamic"))$kappa_init_t), "states")
})

test_that("what is drawn after k-means does not depend on how many numbers k-means drew", {
  skip_if(utils::packageVersion("testthat") < "3.2.0", "needs local_mocked_bindings()")
  ## k-means draws its starts among the distinct rows of its input, and how many rows are distinct
  ## can depend on rounding. Here it is made to draw more numbers before it returns, and the
  ## fitter to hand back the initial values it is given: those drawn after k-means (dyadic
  ## coefficients, the blockmodel of one-mode models, the groups of the Gibbs sampler, which
  ## follows the k-means of the states) must be the same however many numbers it drew.
  fitter_args <- names(formals(NetMix:::mmsbm_fit))
  extra <- new.env()
  local_mocked_bindings(
    kmeans = function(...){
      res <- stats::kmeans(...)
      stats::runif(extra$draws)
      res
    },
    mmsbm_fit = function(...){
      values <- stats::setNames(list(...), fitter_args)[c("pi_init", "kappa_init_t", "b_init_t", "beta_init", "gamma_init")]
      stop(structure(class = c("initial_values", "error", "condition"),
                     list(message = "initial values", call = NULL, values = values)))
    },
    .package = "NetMix")
  initial <- function(args, draws){
    extra$draws <- draws
    tryCatch(do.call(mmsbm, args), initial_values = function(cond)cond$values)
  }
  no_ties <- test_call("uni_static")
  no_ties$data.dyad$y <- 0
  calls <- list("one-mode" = test_call("uni_static"),           # k-means of the nodes
                "one-mode, no ties" = no_ties,                  # k-means from given centers
                "bipartite" = test_call("bi_static"),           # co-clustering
                "states" = test_call("uni_dynamic"))            # k-means of the periods
  for(nm in names(calls)){
    expect_identical(initial(calls[[nm]], 7), initial(calls[[nm]], 0), info = nm)
  }
})
