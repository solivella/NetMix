## covFX(), covMM(), covGroup() and coef_delta(): what the monadic predictors do

test_that("covFX() returns the same seven components for every kind of model", {
  for(name in all_fits){
    fit <- test_fit(name)
    fx <- covFX(fit, "x", 1)
    n_dyad <- nrow(fit$dyadic.data)
    monad <- if(fit$bipartite) fit$monadic.data[[1]] else fit$monadic.data
    nodes <- unique(monad[["(nid)"]])
    node_label <- paste0("Avg. Effect of x by Node", if(fit$bipartite) " (Family 1)")
    expect_named(fx, c("Overall Avg. Effect of x", "Avg. Effect of x by Time", node_label,
                       "Avg. Effect of x by Dyad", "Effect of x by Dyad-Time",
                       "Node New Avg Predicted", "Node Orig Avg Predicted"), info = name)
    effect <- fx[["Effect of x by Dyad-Time"]]
    expect_length(effect, n_dyad)
    expect_true(all(abs(effect) <= 1), info = name)
    expect_equal(fx[[1]], mean(effect), info = name)
    expect_equal(c(fx[[2]]), c(tapply(effect, fit$dyadic.data[["(tid)"]], mean)), ignore_attr = TRUE, info = name)
    expect_identical(names(fx[[2]]), colnames(fit$Kappa), info = name)
    expect_named(fx[[3]], nodes, info = name)
    expect_named(fx[["Node New Avg Predicted"]], nodes, info = name)
    ## The effect by node is the change in the average predicted probability of its dyads
    expect_equal(fx[[3]], fx[["Node New Avg Predicted"]] - fx[["Node Orig Avg Predicted"]], tolerance = 1e-10, info = name)
    ## The shift does something
    expect_gt(max(abs(effect)), 1e-4)
  }
})

test_that("covFX() takes node identifiers that are factors with different levels", {
  ## In an undirected network listed once, the first node is never a receiver and the last
  ## never a sender: the three identifiers are factors with different sets of levels
  args <- test_call("uni_undirected", list(hessian = FALSE))
  expected <- covFX(do.call(mmsbm, args), "x", 0.5)
  args$data.dyad <- transform(args$data.dyad, sender = factor(sender), receiver = factor(receiver))
  args$data.monad <- transform(args$data.monad, node = factor(node))
  expect_false(identical(levels(args$data.dyad$sender), levels(args$data.dyad$receiver)))
  expect_equal(covFX(do.call(mmsbm, args), "x", 0.5), expected)
})

test_that("a shift of zero has exactly no effect", {
  for(name in c("uni_static", "uni_dynamic", "bi_static", "bi_dynamic")){
    fit <- test_fit(name)
    for(f in seq_len(if(fit$bipartite) 2 else 1)){
      fx <- covFX(fit, "x", 0, family = f)
      expect_identical(fx[[1]], 0, info = name)
      expect_true(all(fx[["Effect of x by Dyad-Time"]] == 0), info = name)
      expect_true(all(fx[[3]] == 0), info = name)
      expect_identical(fx[["Node New Avg Predicted"]], fx[["Node Orig Avg Predicted"]], info = name)
    }
  }
})

test_that("covFX() compares predictions from the monadic predictors, before and after the shift", {
  fit <- test_fit("uni_static")
  d <- test_data("uni_static")
  fx <- covFX(fit, "x", 0.7)
  shifted <- transform(d$monad, x = x + 0.7)
  expected <- predict(fit, new.data.monad = shifted, type = "response") -
    predict(fit, new.data.monad = d$monad, type = "response")
  expect_equal(fx[["Effect of x by Dyad-Time"]], expected, tolerance = 1e-12, ignore_attr = TRUE)
  ## In bipartite networks the other family keeps its fitted memberships
  bip <- test_fit("bi_static")
  b <- test_data("bi_static")
  fx <- covFX(bip, "x", -0.4, family = 2)
  expected <- predict(bip, new.data.monad = list(NULL, transform(b$monad[[2]], x = x - 0.4)), type = "response") -
    predict(bip, new.data.monad = list(NULL, b$monad[[2]]), type = "response")
  expect_equal(fx[["Effect of x by Dyad-Time"]], expected, tolerance = 1e-12, ignore_attr = TRUE)
  expect_named(fx[[3]], unique(b$monad[[2]]$node))
  expect_identical(names(fx)[3], "Avg. Effect of x by Node (Family 2)")
})

test_that("max.val caps the shifted covariate and nothing else", {
  fit <- test_fit("uni_static")
  top <- max(test_data("uni_static")$monad$x)
  ## A cap that no shifted value reaches changes nothing
  expect_identical(covFX(fit, "x", 1, max.val = top + 5), covFX(fit, "x", 1))
  ## Shifts that take every node beyond the cap give the same data, hence the same effects
  expect_equal(covFX(fit, "x", 100, max.val = top), covFX(fit, "x", 200, max.val = top))
  ## A negative shift moves every node, also the one with the largest value
  expect_identical(covFX(fit, "x", -1, max.val = top), covFX(fit, "x", -1))
})

test_that("covFX() refuses covariates that are not numeric predictors of the model", {
  fit <- test_fit("uni_static")
  expect_error(covFX(fit, "w", 1), "'cov' must be one of the monadic predictors of the model: x")
  expect_error(covFX(fit, c("x", "x"), 1), "'cov' must be one of the monadic predictors")
  expect_error(covFX(fit, "x", 1, family = 2), "'family' can only be 1")
  d <- test_data("uni_static")
  monad <- transform(d$monad, kind = rep(c("a", "b"), 10))
  with_factor <- mmsbm(y ~ 1, ~ kind, senderID = "sender", receiverID = "receiver", nodeID = "node",
                       data.dyad = d$dyad, data.monad = monad, n.blocks = 2,
                       mmsbm.control = list(seed = 1, svi = FALSE, hessian = FALSE))
  expect_error(covFX(with_factor, "kind", 1), "'kind' is not a numeric predictor")
})

test_that("covMM() plots average predicted memberships over the range of a covariate", {
  skip_if_not_installed("ggplot2")
  fit <- test_fit("uni_static")
  d <- test_data("uni_static")
  p <- covMM(fit, "x")
  expect_s3_class(p, "ggplot")
  expect_named(p$data, c("x", "value", "group"))
  expect_identical(nrow(p$data), 100L)
  expect_equal(range(p$data$x), range(d$monad$x))
  ## Memberships add up to one at every value of the covariate
  expect_equal(c(tapply(p$data$value, p$data$x, sum)), rep(1, 50), tolerance = 1e-8, ignore_attr = TRUE)
  ## At a given value, every node has the same predictors, hence the same predicted membership
  at <- covMM(fit, "x", values = c(-1, 1))$data
  expect_equal(at$value[at$x == 1 & at$group == "Group 1"],
               predict(fit, new.data.monad = data.frame(node = "a", x = 1), type = "mm")[1, 1], tolerance = 1e-10)
  with_null_device(expect_error(print(p), NA))
  expect_error(covMM(fit, "w"), "cov must be a variable in data.monad")
  ## The nodes to average over need no identifier
  expect_equal(covMM(fit, "x", data.monad = d$monad["x"], values = c(-1, 1))$data, at)
  ## The family is checked before anything is read from a list of data
  expect_error(covMM(fit, "x", data.monad = list(d$monad), family = 2), "'family' can only be 1")
})

test_that("covMM() takes the data of a family of a bipartite fit as a data frame or in a list", {
  skip_if_not_installed("ggplot2")
  fit <- test_fit("bi_static")
  receivers <- test_data("bi_static")$monad[[2]][1:5, ]
  expected <- covMM(fit, "x", data.monad = receivers, family = 2, values = c(-1, 1))$data
  expect_identical(covMM(fit, "x", data.monad = list(NULL, receivers), family = 2, values = c(-1, 1))$data, expected)
  expect_error(covMM(fit, "x", data.monad = list(receivers), family = 2), "or a list with one data frame \\(or NULL\\) per family")
  expect_error(covMM(fit, "x", data.monad = list(NULL, receivers), family = 3), "'family' must be 1 \\(senders\\) or 2 \\(receivers\\)")
})

test_that("covMM() works for both families of a dynamic bipartite fit", {
  skip_if_not_installed("ggplot2")
  fit <- test_fit("bi_dynamic")
  for(f in 1:2){
    p <- covMM(fit, "x", family = f, values = c(-1, 0, 1))
    expect_identical(nrow(p$data), 6L)
    expect_equal(c(tapply(p$data$value, p$data$x, sum)), rep(1, 3), tolerance = 1e-8, ignore_attr = TRUE)
  }
})

test_that("covGroup() plots the distribution of a covariate in each group", {
  skip_if_not_installed("ggplot2")
  fit <- test_fit("uni_static")
  p <- covGroup(fit, "x")
  expect_s3_class(p, "ggplot")
  ## Weights of the nodes in each group add up to one
  expect_equal(c(tapply(p$data$weight, p$data$group, sum)), c(1, 1), tolerance = 1e-8, ignore_attr = TRUE)
  with_null_device(expect_error(print(p), NA))
  ## With every node in its most likely group, each node appears once
  hard <- covGroup(fit, "x", groupassign = "max")
  expect_identical(nrow(hard$data), 20L)
  expect_identical(as.integer(table(hard$data$group)), tabulate(apply(fit$MixedMembership, 2, which.max), 2))
  expect_error(covGroup(fit, "w"), "cov must be a variable in the monadic data")
  expect_error(covGroup(fit, "x", groupassign = "soft"), "'arg' should be one of")

  bip <- test_fit("bi_dynamic")
  p <- covGroup(bip, "x", family = 2)
  expect_s3_class(p, "ggplot")
  expect_equal(c(tapply(p$data$weight, p$data$group, sum)), c(1, 1), tolerance = 1e-8, ignore_attr = TRUE)
})

test_that("covGroup() shows the composition by group of the levels of a categorical covariate", {
  skip_if_not_installed("ggplot2")
  d <- test_data("uni_static")
  monad <- transform(d$monad, kind = ifelse(x > 0, "high", "low"))
  fit <- mmsbm(y ~ 1, ~ kind, senderID = "sender", receiverID = "receiver", nodeID = "node",
               data.dyad = d$dyad, data.monad = monad, n.blocks = 2,
               mmsbm.control = list(seed = 1, svi = FALSE, hessian = FALSE))
  p <- covGroup(fit, "kind")
  expect_named(p$data, c("group", "proportion", "level"))
  expect_identical(nrow(p$data), 4L)
  expect_equal(c(tapply(p$data$proportion, p$data$level, sum)), c(1, 1), tolerance = 1e-8, ignore_attr = TRUE)
  with_null_device(expect_error(print(p), NA))
  ## covMM() takes the levels of such a covariate as its values
  q <- covMM(fit, "kind")
  expect_setequal(as.character(q$data$x), c("high", "low"))
  expect_equal(c(tapply(q$data$value, q$data$x, sum)), c(1, 1), tolerance = 1e-8, ignore_attr = TRUE)
})

test_that("coef_delta() compares the coefficients of a predictor between groups", {
  fit <- test_fit("uni_dynamic")
  for(state in 1:2){
    res <- coef_delta(fit, "x", hmm.state = state)
    expect_identical(dimnames(res), list("Group 2 vs. Group 1", c("Est. Difference", "Std. Error", "z value", "Pr(>|z|)")))
    idx <- paste0("State ", state, ":Group ", 1:2, ":x")
    vc <- fit$vcov_monad[idx, idx]
    expect_equal(res[1, "Est. Difference"], fit$MonadCoef["x", 2, state] - fit$MonadCoef["x", 1, state], ignore_attr = TRUE)
    expect_equal(res[1, "Std. Error"], sqrt(vc[1, 1] + vc[2, 2] - 2 * vc[1, 2]), ignore_attr = TRUE)
    expect_equal(res[1, "z value"], res[1, "Est. Difference"] / res[1, "Std. Error"], ignore_attr = TRUE)
    expect_equal(res[1, "Pr(>|z|)"], 2 * pnorm(-abs(res[1, "z value"])), ignore_attr = TRUE)
  }
  expect_error(coef_delta(fit, "w"), "'.var' must be one of the monadic predictors: \\(Intercept\\), x")
  expect_error(coef_delta(fit, "x", hmm.state = 3), "'hmm.state' must be a single value in 1:2")
})

test_that("coef_delta() compares every pair of groups of either family of a bipartite fit", {
  fit <- test_fit("bi_static")
  expect_identical(rownames(coef_delta(fit, "x")), "Group 2 vs. Group 1")
  res <- coef_delta(fit, "x", family = 2)
  expect_identical(rownames(res), c("Group 2 vs. Group 1", "Group 3 vs. Group 1", "Group 3 vs. Group 2"))
  expect_equal(res[, "Est. Difference"],
               c(fit$MonadCoef2["x", 2, 1] - fit$MonadCoef2["x", 1, 1],
                 fit$MonadCoef2["x", 3, 1] - fit$MonadCoef2["x", 1, 1],
                 fit$MonadCoef2["x", 3, 1] - fit$MonadCoef2["x", 2, 1]), ignore_attr = TRUE)
  expect_true(all(res[, "Std. Error"] > 0))
  expect_true(all(res[, "Pr(>|z|)"] >= 0 & res[, "Pr(>|z|)"] <= 1))
})

test_that("coef_delta() needs standard errors and at least two groups", {
  no_se <- do.call(mmsbm, test_call("uni_static", list(hessian = FALSE)))
  expect_error(coef_delta(no_se, "x"), "require a model estimated with hessian = TRUE")
  args <- test_call("uni_static", list(se_sim = 2))
  args$n.blocks <- 1
  one_group <- without_repair_warning(do.call(mmsbm, args))
  expect_error(coef_delta(one_group, "x"), "need at least two latent groups")
})
