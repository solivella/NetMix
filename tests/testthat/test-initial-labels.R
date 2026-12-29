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

  ## Groups of senders and of receivers of a bipartite network do not depend on the numbering
  ## of k-means either (they are numbered by the prior of the blockmodel: see below)
  bi <- test_call("bi_static")
  as_numbered <- with_mocked_bindings(initial(bi)$pi_init, kmeans = function(...)stats::kmeans(...), .package = "NetMix")
  expect_identical(initial(bi)$pi_init, as_numbered)

  ## Hidden Markov states: the first period is in the first state
  expect_in_order(labels(initial(test_call("uni_dynamic"))$kappa_init_t), "states")
})

test_that("the initial groups of a bipartite network are numbered by the prior of the blockmodel", {
  ## Senders s1 to s4 send to receivers r5 to r8, and senders s5 to s8 to most of the receivers
  ## r1 to r4 (were the two pairs of groups tied alike, either numbering would do)
  soc <- matrix(0, 8, 8, dimnames = list(paste0("s", 1:8), paste0("r", 1:8)))
  soc[1:4, 5:8] <- 1
  soc[5:8, 1:4] <- 1
  soc[7, 3] <- soc[8, 4] <- soc[6, 1] <- 0
  soc[1, 1] <- 1
  group <- function(init, f){
    stats::setNames(apply(init[[f]], 2, which.max), colnames(init[[f]]))
  }
  set.seed(1)
  ## The default prior expects more ties between groups with the same number
  init <- NetMix:::.initPiCocluster(soc, c(2, 2), c(5, -5))
  expect_identical(unname(group(init, 1)[c("s1", "s5")]), unname(group(init, 2)[c("r5", "r1")]))
  expect_false(group(init, 1)[["s1"]] == group(init, 1)[["s5"]])
  ## A prior that expects fewer of them numbers the same groups the other way
  other <- NetMix:::.initPiCocluster(soc, c(2, 2), c(-5, 5))
  expect_identical(unname(group(other, 1)[c("s1", "s5")]), unname(group(other, 2)[c("r1", "r5")]))
  ## The order in which nodes are listed does not matter
  for(i in 1:5){
    rows <- sample(8)
    cols <- sample(8)
    shuffled <- NetMix:::.initPiCocluster(soc[rows, cols], c(2, 2), c(5, -5))
    expect_identical(group(shuffled, 1)[rownames(soc)], group(init, 1))
    expect_identical(group(shuffled, 2)[colnames(soc)], group(init, 2))
  }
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

test_that("the numbering by the prior pairs the right groups of three, and of families with different numbers of groups", {
  ## With two groups in both families every order of the groups is its own inverse, and the
  ## table of tie proportions can be transposed without consequence. Here sender group A is tied
  ## to receiver group B, B to C and C to A, and to no other: the groups that share a number
  ## must be those pairs under the default prior, and under a prior that expects fewer ties
  ## between groups with the same number when all ties but those are present.
  group <- function(init, f){
    stats::setNames(apply(init[[f]], 2, which.max), colnames(init[[f]]))
  }
  cyc <- matrix(0, 12, 12, dimnames = list(paste0("s", 1:12), paste0("r", 1:12)))
  A <- 1:4; B <- 5:8; C <- 9:12
  cyc[A, B] <- cyc[B, C] <- cyc[C, A] <- 1
  expect_pairs <- function(init, info){
    snd <- group(init, 1); rcv <- group(init, 2)
    expect_identical(unname(snd[c("s1", "s5", "s9")]), unname(rcv[c("r5", "r9", "r1")]), info = info)
    expect_identical(sort(unname(snd[c("s1", "s5", "s9")])), 1:3, info = info)
  }
  set.seed(2)
  for(i in 1:6){
    rows <- sample(12); cols <- sample(12)
    expect_pairs(NetMix:::.initPiCocluster(cyc[rows, cols], c(3, 3), c(5, -5)), paste("default prior", i))
    expect_pairs(NetMix:::.initPiCocluster(1 - cyc[rows, cols], c(3, 3), c(-5, 5)), paste("prior of fewer ties", i))
  }
  ## Two groups of senders and three of receivers: senders 1 to 4 are tied to receivers 5 to 8,
  ## senders 5 to 8 to receivers 9 to 12, and receivers 1 to 4 to nobody: theirs is the group
  ## without a number in common, the third. And the same with senders and receivers exchanged.
  rect <- cyc[1:8, ]
  for(i in 1:4){
    rows <- sample(8); cols <- sample(12)
    init <- NetMix:::.initPiCocluster(rect[rows, cols], c(2, 3), c(5, -5))
    expect_identical(unname(group(init, 1)[c("s1", "s5")]), unname(group(init, 2)[c("r5", "r9")]), info = paste("(2, 3)", i))
    expect_identical(sort(unname(group(init, 1)[c("s1", "s5")])), 1:2, info = paste("(2, 3)", i))
    expect_identical(group(init, 2)[["r1"]], 3L, info = paste("(2, 3)", i))
    init <- NetMix:::.initPiCocluster(t(rect[rows, cols]), c(3, 2), c(5, -5))
    expect_identical(unname(group(init, 2)[c("s1", "s5")]), unname(group(init, 1)[c("r5", "r9")]), info = paste("(3, 2)", i))
    expect_identical(group(init, 1)[["r1"]], 3L, info = paste("(3, 2)", i))
  }
})

test_that("orders of the groups that fit the prior equally well are told apart by a fixed rule", {
  ## Tie proportions of few nodes are simple fractions, and two numberings of the groups can be
  ## at the same distance from the prior mean with the same weighted sum of their elements
  ## (here 3 * (1/9 - 1/6) = 37/54 - 2/3). The numbering kept must not depend on the one the
  ## groups had before, which follows the order of the rows of the data.
  prior <- matrix(plogis(-5), 2, 2)
  diag(prior) <- plogis(5)
  reached <- function(block){
    perm <- NetMix:::.alignBlocks(block, prior, canonical = TRUE)$perm
    block[perm[[1]], perm[[2]]]
  }
  block <- matrix(c(1/9, 37/54, 2/3, 1/6), 2, 2)
  expect_identical(reached(block[2:1, 2:1]), reached(block))
  expect_identical(reached(block[2:1, ]), reached(block))
  expect_identical(reached(block[, 2:1]), reached(block))
})
