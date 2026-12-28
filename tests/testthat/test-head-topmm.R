## head() and topmm(): the nodes with the highest membership in each latent group

test_that("head() lists the top nodes of each group by average membership", {
  fit <- test_fit("uni_static")
  top <- head(fit, n = 4)
  expect_length(top, 2)
  for(g in 1:2){
    mm <- fit$MixedMembership[g, ]
    names(mm) <- sub("@1$", "", names(mm))
    expect_equal(top[[g]], sort(mm, decreasing = TRUE)[1:4])
  }
  expect_length(head(fit)[[1]], 6)
})

test_that("head() averages over the periods of a dynamic fit, or over those asked for", {
  fit <- test_fit("uni_dynamic")
  monad <- test_data("uni_dynamic")$monad
  avg <- tapply(fit$MixedMembership[1, ], monad$node, mean)
  top <- head(fit, n = 3)
  expect_equal(c(top[[1]]), c(sort(avg, decreasing = TRUE)[1:3]), ignore_attr = TRUE)
  expect_true(all(names(top[[1]]) %in% monad$node))

  in_2003 <- monad$time == 2003
  top_2003 <- head(fit, n = 3, t = 2003)
  expected <- sort(fit$MixedMembership[2, in_2003], decreasing = TRUE)[1:3]
  expect_equal(c(top_2003[[2]]), c(expected), ignore_attr = TRUE)
  expect_identical(names(top_2003[[2]]), sub("@2003$", "", names(expected)))

  ## Node-periods rather than nodes
  top_np <- head(fit, n = 2, node = FALSE)
  expect_true(all(grepl("@200[1-4]$", names(top_np[[1]]))))
  expect_equal(top_np[[1]], sort(fit$MixedMembership[1, ], decreasing = TRUE)[1:2])

  expect_error(head(fit, t = 1999), "None of the time periods in 't' is in the model")
  expect_warning(head(fit, year = 2003), "Arguments that head\\(\\) does not use")
})

test_that("head() can take out period averages before ranking nodes", {
  fit <- test_fit("uni_dynamic")
  monad <- test_data("uni_dynamic")$monad
  centered <- fit$MixedMembership[1, ] - ave(fit$MixedMembership[1, ], monad$time)
  avg <- tapply(centered, monad$node, mean)
  top <- head(fit, n = 3, t.correct = TRUE)
  expect_equal(c(top[[1]]), c(sort(avg, decreasing = TRUE)[1:3]), ignore_attr = TRUE)
  ## Also for a family of nodes with a single group
  args <- test_call("uni_static", list(hessian = FALSE))
  args$n.blocks <- 1
  one_group <- do.call(mmsbm, args)
  expect_equal(c(head(one_group, n = 2, t.correct = TRUE)[[1]]), c(0, 0), ignore_attr = TRUE)
})

test_that("head() lists the nodes of either family of a bipartite fit", {
  for(name in c("bi_static", "bi_dynamic")){
    fit <- test_fit(name)
    senders <- head(fit, n = 2)
    receivers <- head(fit, n = 2, family = 2)
    expect_named(senders, paste("1 Group", seq_len(nrow(fit$MixedMembership1))), info = name)
    expect_named(receivers, paste("2 Group", seq_len(nrow(fit$MixedMembership2))), info = name)
    expect_true(all(grepl("^s", unlist(lapply(senders, names)))), info = name)
    expect_true(all(grepl("^r", unlist(lapply(receivers, names)))), info = name)
    expect_error(head(fit, family = 3), "'family' must be 1 \\(senders\\) or 2 \\(receivers\\)", info = name)
  }
  expect_error(head(test_fit("uni_static"), family = 2), "'family' can only be 1")
})

test_that("topmm() tabulates the top node-periods of each group", {
  fit <- test_fit("uni_dynamic")
  top <- topmm(fit, n = 3)
  expect_s3_class(top, "data.frame")
  expect_named(top, c("group", "names", "probability"))
  expect_identical(top$group, rep(1:2, each = 3))
  for(g in 1:2){
    expected <- sort(fit$MixedMembership[g, ], decreasing = TRUE)[1:3]
    expect_equal(top$probability[top$group == g], c(expected), ignore_attr = TRUE)
    expect_identical(top$names[top$group == g], names(expected))
  }
  ## A matrix of memberships is taken as it is, with optional labels
  mm <- fit$MixedMembership[, 1:5]
  expect_identical(topmm(mm, n = 2), topmm(mm, n = 2, names = colnames(mm)))
  expect_identical(topmm(mm, n = 2, names = LETTERS[1:5])$names[1], LETTERS[which.max(mm[1, ])])
  ## No more rows than nodes
  expect_identical(nrow(topmm(mm, n = 50)), 10L)
  expect_error(topmm(mm, names = LETTERS[1:3]), "'names' must have one element per column")
  expect_error(topmm(1:3), "must be a fitted mmsbm model or a matrix")
})

test_that("topmm() reads either family of a bipartite fit", {
  fit <- test_fit("bi_static")
  expect_identical(topmm(fit, n = 2), topmm(fit$MixedMembership1, n = 2))
  top2 <- topmm(fit, n = 2, family = 2)
  expect_identical(top2, topmm(fit$MixedMembership2, n = 2))
  expect_identical(top2$group, rep(1:3, each = 2))
})
