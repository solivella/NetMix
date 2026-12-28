## plot(): every type of plot on every kind of model, drawn on a device that writes no file

is_ggplot <- function(p)inherits(p, "ggplot")

test_that("plots of the groups of a one-mode fit are drawn on the device", {
  for(name in c("uni_static", "uni_undirected", "uni_dynamic")){
    fit <- test_fit(name)
    with_null_device({
      expect_null(plot(fit), info = name)
      expect_null(plot(fit, type = "groups", vertex.label = c("A", "B"), vertex.color = "gray80"), info = name)
    })
  }
  expect_error(with_null_device(plot(test_fit("uni_static"), vertex.label = "A")),
               "must have one element per group \\(2\\)")
})

test_that("a model with a single group can be plotted", {
  args <- test_call("uni_static", list(hessian = FALSE))
  args$n.blocks <- 1
  fit <- do.call(mmsbm, args)
  with_null_device(expect_null(plot(fit)))
})

test_that("plots of the groups of a bipartite fit are ggraph objects", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggraph")
  for(name in c("bi_static", "bi_binomial", "bi_dynamic", "bi_dynamic_binomial")){
    fit <- test_fit(name)
    p <- plot(fit)
    expect_true(is_ggplot(p), info = name)
    with_null_device(expect_error(print(p), NA))
  }
  ## One label per group: two groups of senders and three of receivers
  p <- plot(test_fit("bi_static"), vertex.label = c("S1", "S2", "R1", "R2", "R3"))
  expect_true(is_ggplot(p))
  expect_error(plot(test_fit("bi_static"), vertex.label = c("S1", "S2")), "must have one element per group \\(5\\)")
})

test_that("blockmodel plots are drawn for every kind of model", {
  skip_if_not_installed("ggplot2")
  for(name in all_fits){
    with_null_device(expect_null(plot(test_fit(name), type = "blockmodel"), info = name))
  }
})

test_that("membership plots hold the average membership in each group by period", {
  skip_if_not_installed("ggplot2")
  for(name in all_fits){
    fit <- test_fit(name)
    for(f in seq_len(if(fit$bipartite) 2 else 1)){
      p <- plot(fit, type = "membership", family = f)
      expect_true(is_ggplot(p), info = name)
      shares <- p$layers[[1]]$data
      mm <- if(fit$bipartite) fit[[paste0("MixedMembership", f)]] else fit$MixedMembership
      expect_identical(nrow(shares), nrow(mm) * ncol(fit$Kappa), info = name)
      ## Shares of the groups add up to one in every period
      expect_equal(c(tapply(shares$Avg.Membership, shares$Time, sum)), rep(1, ncol(fit$Kappa)),
                   tolerance = 1e-8, ignore_attr = TRUE, info = name)
      with_null_device(expect_error(print(p), NA))
    }
  }
})

test_that("membership plots can be restricted to some nodes", {
  skip_if_not_installed("ggplot2")
  fit <- test_fit("uni_dynamic")
  p <- plot(fit, type = "membership", node = c("n01", "n02"))
  shares <- p$layers[[1]]$data
  monad <- test_data("uni_dynamic")$monad
  chosen <- monad$node %in% c("n01", "n02")
  expected <- tapply(fit$MixedMembership[1, chosen], monad$time[chosen], mean)
  expect_equal(shares$Avg.Membership[shares$Group == 1], c(expected), ignore_attr = TRUE)
  expect_error(plot(fit, type = "membership", node = "nobody"), "No node identified as nobody")
})

test_that("the families of a bipartite fit have membership plots of their own", {
  skip_if_not_installed("ggplot2")
  fit <- test_fit("bi_dynamic")
  receivers <- plot(fit, type = "membership", family = 2)$layers[[1]]$data
  expect_equal(plot(fit, type = "membership_2")$layers[[1]]$data, receivers)
  senders <- plot(fit, type = "membership_1")$layers[[1]]$data
  expect_equal(senders, plot(fit, type = "membership")$layers[[1]]$data)
  expect_false(isTRUE(all.equal(senders$Avg.Membership, receivers$Avg.Membership)))
})

test_that("plots of the hidden Markov states hold the state probabilities by period", {
  skip_if_not_installed("ggplot2")
  for(name in all_fits){
    fit <- test_fit(name)
    p <- plot(fit, type = "hmm")
    expect_true(is_ggplot(p), info = name)
    shares <- p$layers[[1]]$data
    expect_equal(shares$Kappa, c(t(fit$Kappa)), info = name)
    with_null_device(expect_error(print(p), NA))
  }
})

test_that("effect plots are drawn from the result of covFX()", {
  for(name in all_fits){
    fit <- test_fit(name)
    fx <- covFX(fit, "x", 0.5)
    with_null_device({
      expect_null(plot(fit, type = "effect", FX = fx), info = name)
      expect_null(plot(fit, type = "effectchange", FX = fx), info = name)
    })
  }
  fit <- test_fit("bi_static")
  fx2 <- covFX(fit, "x", 0.5, family = 2)
  with_null_device({
    expect_null(plot(fit, type = "effect", FX = fx2, family = 2))
    expect_null(plot(fit, type = "effectchange", FX = fx2, family = 2, nodelabel = LETTERS[1:10]))
    ## Effects of a covariate of the receivers cannot be plotted for the senders
    expect_error(plot(fit, type = "effect", FX = fx2), "use family = 2")
    expect_error(plot(fit, type = "effectchange", FX = fx2, family = 2, nodelabel = LETTERS[1:3]),
                 "'nodelabel' must have one element per row of the monadic data")
  })
})

test_that("plot() refuses unknown types and effect plots without effects", {
  fit <- test_fit("uni_static")
  expect_error(plot(fit, type = "network"), "'arg' should be one of")
  expect_error(plot(fit, type = "effect"), "need 'FX', the result of a call to covFX\\(\\)")
  expect_error(plot(fit, type = "effectchange", FX = list(1, 2)), "need 'FX', the result of a call to covFX\\(\\)")
  ## A list of effects without the predicted probabilities that covFX() returns
  fx <- covFX(fit, "x", 0.5)
  with_null_device(expect_error(plot(fit, type = "effectchange", FX = fx[1:5]),
                                "must hold the average predicted probabilities of every node"))
})
