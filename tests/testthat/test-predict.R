## predict(): in sample, with new data, and for periods after the last one of the model

## Expected mixed-memberships (groups along rows) of nodes with predictor `x`, given monadic
## coefficients `coefs` (predictors by groups by states), the probabilities of the hidden
## Markov states in the period of each node (`kappa`: states along rows, a column per node)
## and their counts of group instantiations (`counts`: a row per node; none for new nodes)
mm_by_hand <- function(coefs, x, kappa, counts = 0){
  total <- 0
  for(m in seq_len(dim(coefs)[3])){
    alpha <- exp(cbind(1, x) %*% coefs[, , m]) + counts
    total <- total + alpha * kappa[m, ]
  }
  t(total / rowSums(total))
}

test_that("in-sample predictions have one value per dyad, on both scales", {
  for(name in all_fits){
    fit <- test_fit(name)
    link <- predict(fit)
    expect_length(link, nrow(fit$dyadic.data))
    expect_true(all(is.finite(link)), info = name)
    expect_identical(predict(fit, type = "link"), link, info = name)
    prob <- predict(fit, type = "response")
    expect_equal(prob, plogis(link), info = name)
    expect_true(all(prob > 0 & prob < 1), info = name)
  }
})

test_that("in-sample predicted memberships are the fitted ones", {
  for(name in all_fits){
    fit <- test_fit(name)
    mm <- predict(fit, type = "mm")
    if(fit$bipartite){
      expect_named(mm, c("MixedMembership1", "MixedMembership2"), info = name)
      expect_equal(mm$MixedMembership1, fit$MixedMembership1, tolerance = 1e-8, ignore_attr = TRUE, info = name)
      expect_equal(mm$MixedMembership2, fit$MixedMembership2, tolerance = 1e-8, ignore_attr = TRUE, info = name)
      ## Nodes are named as in the fitted memberships, groups by their number
      expect_identical(colnames(mm$MixedMembership1), colnames(fit$MixedMembership1), info = name)
      expect_identical(colnames(mm$MixedMembership2), colnames(fit$MixedMembership2), info = name)
      expect_identical(rownames(mm$MixedMembership2), paste("Group", seq_len(nrow(fit$MixedMembership2))), info = name)
    } else {
      expect_equal(mm, fit$MixedMembership, tolerance = 1e-8, ignore_attr = TRUE, info = name)
      expect_identical(colnames(mm), colnames(fit$MixedMembership), info = name)
      expect_identical(rownames(mm), paste("Group", seq_len(nrow(mm))), info = name)
    }
  }
  ## New nodes, a family without predictors and draws of the coefficients are named in the same way
  d <- test_data("uni_dynamic")
  fit <- test_fit("uni_dynamic")
  expect_identical(colnames(predict(fit, new.data.monad = d$monad[c(3, 20), ], type = "mm")), c("n03@2001", "n05@2002"))
  set.seed(1)
  draws <- suppressWarnings(predict(fit, type = "mm", samples = 2))
  expect_identical(dimnames(draws), list(c("Group 1", "Group 2"), colnames(fit$MixedMembership), NULL))
  b <- test_data("bi_static")
  plain <- mmsbm(y ~ 1, senderID = "sender", receiverID = "receiver", data.dyad = b$dyad, n.blocks = c(2, 2),
                 bipartite = TRUE, mmsbm.control = list(seed = 1, hessian = FALSE))
  expect_identical(dimnames(predict(plain, type = "mm")$MixedMembership1),
                   list(c("Group 1", "Group 2"), colnames(plain$MixedMembership1)))
})

test_that("in-sample predictions separate ties from non-ties", {
  ## The data have clear block structure, so the fitted probabilities must rank ties first
  for(name in c("uni_static", "uni_undirected", "uni_dynamic", "bi_static", "bi_dynamic")){
    fit <- test_fit(name)
    prob <- predict(fit, type = "response")
    expect_gt(mean(prob[fit$Y == 1]), mean(prob[fit$Y == 0]) + 0.15, label = paste("mean probability of ties,", name))
  }
})

test_that("memberships of nodes with new monadic data come from their predictors alone", {
  fit <- test_fit("uni_static")
  d <- test_data("uni_static")
  new_monad <- data.frame(node = c("a", "b", "c"), x = c(-1, 0, 2))
  mm <- predict(fit, new.data.monad = new_monad, type = "mm")
  expect_identical(dim(mm), c(2L, 3L))
  expect_equal(mm, mm_by_hand(fit$MonadCoef, new_monad$x, matrix(1, 1, 3)), tolerance = 1e-10, ignore_attr = TRUE)

  ## The same nodes with the data used in estimation: predictions are not the fitted values,
  ## and edges follow from them
  mm_all <- predict(fit, new.data.monad = d$monad, type = "mm")
  expect_equal(mm_all, mm_by_hand(fit$MonadCoef, d$monad$x, matrix(1, 1, 20)), tolerance = 1e-10, ignore_attr = TRUE)
  link <- predict(fit, new.data.dyad = d$dyad, new.data.monad = d$monad)
  s <- match(d$dyad$sender, d$monad$node)
  r <- match(d$dyad$receiver, d$monad$node)
  expect_equal(link, colSums(mm_all[, s] * (fit$BlockModel %*% mm_all[, r])) + d$dyad$z * fit$DyadCoef[["z"]],
               tolerance = 1e-10, ignore_attr = TRUE)
})

test_that("memberships are predicted for new monadic data that hold predictors only", {
  fit <- test_fit("uni_static")
  d <- test_data("uni_static")
  new_monad <- data.frame(node = c("a", "b", "c"), x = c(-1, 0, 2))
  ## Without the node identifier, columns are named after the rows of the data
  mm <- predict(fit, new.data.monad = new_monad["x"], type = "mm")
  expect_identical(unname(mm), unname(predict(fit, new.data.monad = new_monad, type = "mm")))
  expect_identical(dimnames(mm), list(c("Group 1", "Group 2"), c("1", "2", "3")))
  expect_identical(dim(predict(fit, new.data.monad = new_monad["x"], type = "mm", samples = 2)), c(2L, 3L, 2L))
  ## One family of a bipartite fit, and a model of several periods (which needs the period)
  bip <- test_fit("bi_static")
  mm2 <- predict(bip, new.data.monad = list(NULL, new_monad["x"]), type = "mm")$MixedMembership2
  expect_identical(unname(mm2), unname(predict(bip, new.data.monad = list(NULL, new_monad), type = "mm")$MixedMembership2))
  dyn <- test_fit("uni_dynamic")
  later <- data.frame(node = c("a", "b"), x = c(-1, 1), time = 2004)
  expect_identical(unname(predict(dyn, new.data.monad = later[c("x", "time")], type = "mm")),
                   unname(predict(dyn, new.data.monad = later, type = "mm")))
  ## Predictions and simulations of ties match dyads to nodes, and need the identifier
  expect_error(predict(fit, new.data.dyad = d$dyad, new.data.monad = d$monad["x"]),
               "must identify nodes in a column named 'node'")
  expect_error(simulate(fit, new.data.dyad = d$dyad, new.data.monad = d$monad["x"]),
               "must identify nodes in a column named 'node'")
  expect_error(predict(bip, new.data.monad = list(NULL, new_monad["x"])),
               "of family 2 must identify nodes in a column named 'node'")
})

test_that("predictions for new dyads use the fitted memberships of their nodes", {
  fit <- test_fit("uni_dynamic")
  d <- test_data("uni_dynamic")
  rows <- c(5, 300, 620, 839)
  new_dyad <- d$dyad[rows, ]
  new_dyad$z <- new_dyad$z + 1
  ## A shift of one in the dyadic predictor moves the linear predictor by its coefficient
  expect_equal(predict(fit, new.data.dyad = new_dyad), predict(fit)[rows] + fit$DyadCoef[["z"]], tolerance = 1e-10)
  expect_length(predict(fit, new.data.dyad = d$dyad[1:7, ], type = "response"), 7)
  ## Models of several periods need the period of every dyad
  expect_error(predict(fit, new.data.dyad = new_dyad[, names(new_dyad) != "time"]),
               "Dynamic model estimated, but no timeID provided")
})

test_that("a row of new data gives the same prediction whatever the other rows are", {
  ## Terms such as poly() and scale() depend on the data they are computed from: new data
  ## must be given the constants obtained in estimation
  d <- test_data("uni_static")
  fit <- mmsbm(y ~ scale(z), ~ poly(x, 2), senderID = "sender", receiverID = "receiver", nodeID = "node",
               data.dyad = d$dyad, data.monad = d$monad, n.blocks = 2,
               mmsbm.control = list(seed = 1, svi = FALSE, hessian = FALSE))
  mm_all <- predict(fit, new.data.monad = d$monad, type = "mm")
  mm_some <- predict(fit, new.data.monad = d$monad[c(3, 9, 17), ], type = "mm")
  expect_equal(mm_some, mm_all[, c(3, 9, 17)], tolerance = 1e-12, ignore_attr = TRUE)

  prob_all <- predict(fit, new.data.dyad = d$dyad, type = "response")
  rows <- c(2, 50, 51, 377)
  expect_equal(predict(fit, new.data.dyad = d$dyad[rows, ], type = "response"), prob_all[rows], tolerance = 1e-12)
  ## The data used in estimation give back the in-sample predictions
  expect_equal(prob_all, predict(fit, type = "response"), tolerance = 1e-12)
  ## The constants are kept in the fitted object
  expect_true(is.call(fit$forms$predvars.dyad))
  expect_true(is.call(fit$forms$predvars.monad))
})

test_that("periods in new data must be periods of the model, unless they are forecast", {
  fit <- test_fit("uni_dynamic")
  d <- test_data("uni_dynamic")
  new_monad <- transform(d$monad[d$monad$time == 2004, ], time = 2005)
  expect_error(predict(fit, new.data.monad = new_monad, type = "mm"), "Time periods not in the estimated model: 2005")
  expect_error(predict(fit, new.data.monad = new_monad, type = "mm", forecast = 1), "'forecast' must be TRUE or FALSE")
  expect_error(predict(fit, new.data.monad = new_monad, type = "mm", forecast = TRUE), NA)
})

test_that("forecasts run the hidden Markov chain forward, one step per new period", {
  fit <- test_fit("uni_dynamic")
  d <- test_data("uni_dynamic")
  last <- d$monad[d$monad$time == 2004, ]
  step1 <- c(fit$Kappa[, "2004"] %*% fit$TransitionKernel)
  step2 <- c(step1 %*% fit$TransitionKernel)
  ## The two states imply different memberships, so the number of steps shows
  expect_gt(max(abs(mm_by_hand(fit$MonadCoef, last$x, matrix(step1, 2, 15)) -
                      mm_by_hand(fit$MonadCoef, last$x, matrix(step2, 2, 15)))), 1e-3)

  one <- predict(fit, new.data.monad = transform(last, time = 2005), type = "mm", forecast = TRUE)
  expect_equal(one, mm_by_hand(fit$MonadCoef, last$x, matrix(step1, 2, 15)), tolerance = 1e-10, ignore_attr = TRUE)
  ## The label of a new period does not matter, only its rank among the new periods
  skipped <- predict(fit, new.data.monad = transform(last, time = 2009), type = "mm", forecast = TRUE)
  expect_equal(skipped, one, tolerance = 1e-12, ignore_attr = TRUE)
  expect_identical(colnames(skipped), sub("2005$", "2009", colnames(one)))

  ## Two new periods, listed latest first: steps follow time, not the order of the rows
  two <- rbind(transform(last, time = 2006), transform(last, time = 2005))
  both <- predict(fit, new.data.monad = two, type = "mm", forecast = TRUE)
  expect_equal(both[, 16:30], one, tolerance = 1e-12, ignore_attr = TRUE)
  expect_equal(both[, 1:15], mm_by_hand(fit$MonadCoef, last$x, matrix(step2, 2, 15)), tolerance = 1e-10, ignore_attr = TRUE)
})

test_that("forecasts without new data take every period of the model as a later period", {
  fit <- test_fit("uni_dynamic")
  d <- test_data("uni_dynamic")
  kappa <- matrix(0, 2, 4)
  state <- fit$Kappa[, "2004"]
  for(t in 1:4){
    state <- c(state %*% fit$TransitionKernel)
    kappa[, t] <- state
  }
  mm <- predict(fit, type = "mm", forecast = TRUE)
  expect_equal(mm, mm_by_hand(fit$MonadCoef, d$monad$x, kappa[, match(d$monad$time, 2001:2004)], fit$CountMatrix),
               tolerance = 1e-10, ignore_attr = TRUE)
  expect_length(predict(fit, forecast = TRUE), nrow(d$dyad))
})

test_that("forecasts of a model with one hidden Markov state are finite", {
  fit <- test_fit("uni_static")
  expect_equal(predict(fit, forecast = TRUE, type = "response"), predict(fit, type = "response"))
  expect_false(anyNA(predict(fit, forecast = TRUE, type = "mm")))
})

test_that("predictions for bipartite networks take new data for either family", {
  fit <- test_fit("bi_static")
  d <- test_data("bi_static")
  new_senders <- data.frame(node = c("u", "v"), x = c(-1.5, 1.5))
  mm <- predict(fit, new.data.monad = list(new_senders, NULL), type = "mm")
  expect_identical(dim(mm$MixedMembership1), c(2L, 2L))
  expect_equal(mm$MixedMembership1, mm_by_hand(fit$MonadCoef1, new_senders$x, matrix(1, 1, 2)),
               tolerance = 1e-10, ignore_attr = TRUE)
  ## Receivers keep their fitted memberships
  expect_equal(mm$MixedMembership2, fit$MixedMembership2, tolerance = 1e-8, ignore_attr = TRUE)

  new_receivers <- data.frame(node = c("p", "q", "r"), x = c(0, 1, 2))
  mm <- predict(fit, new.data.monad = list(NULL, new_receivers), type = "mm")
  expect_identical(dim(mm$MixedMembership2), c(3L, 3L))
  expect_equal(mm$MixedMembership2, mm_by_hand(fit$MonadCoef2, new_receivers$x, matrix(1, 1, 3)),
               tolerance = 1e-10, ignore_attr = TRUE)

  ## Edges between the new senders and the receivers of the model
  new_dyad <- data.frame(sender = rep(c("u", "v"), each = 2), receiver = c("r01", "r02"), z = 0)
  prob <- predict(fit, new.data.dyad = new_dyad, new.data.monad = list(new_senders, NULL), type = "response")
  expect_length(prob, 4)
  expect_true(all(prob > 0 & prob < 1))

  expect_error(predict(fit, new.data.monad = new_senders), "must be a list with one data frame \\(or NULL\\) per family")
  expect_error(predict(fit, new.data.monad = list(new_senders)), "must be a data frame or, for bipartite networks, a list")
})

test_that("forecasts of bipartite models count steps over the families that have new data", {
  fit <- test_fit("bi_dynamic")
  ## Transition probabilities under which one and two steps of the chain differ, whatever was
  ## estimated (the methods read them from the fitted object)
  fit$TransitionKernel[] <- c(0.9, 0.2, 0.1, 0.8)
  d <- test_data("bi_dynamic")
  senders <- transform(d$monad[[1]][d$monad[[1]]$time == 3, ], time = 4)
  receivers <- transform(d$monad[[2]][d$monad[[2]]$time == 3, ], time = 4)
  step1 <- c(fit$Kappa[, "3"] %*% fit$TransitionKernel)
  step2 <- c(step1 %*% fit$TransitionKernel)
  expect_gt(max(abs(mm_by_hand(fit$MonadCoef1, senders$x, matrix(step1, 2, nrow(senders))) -
                      mm_by_hand(fit$MonadCoef1, senders$x, matrix(step2, 2, nrow(senders))))), 1e-3)
  expected <- mm_by_hand(fit$MonadCoef1, senders$x, matrix(step1, 2, nrow(senders)))

  both <- predict(fit, new.data.monad = list(senders, receivers), type = "mm", forecast = TRUE)
  expect_equal(both$MixedMembership1, expected, tolerance = 1e-10, ignore_attr = TRUE)
  ## New data for the senders only: their period is still one step after the last one, and
  ## the receivers keep the periods of the model
  senders_only <- predict(fit, new.data.monad = list(senders, NULL), type = "mm", forecast = TRUE)
  expect_equal(senders_only$MixedMembership1, expected, tolerance = 1e-10, ignore_attr = TRUE)
  expect_equal(senders_only$MixedMembership2, fit$MixedMembership2, tolerance = 1e-8, ignore_attr = TRUE)

  ## Families that list different new periods: steps are counted over both
  later <- rbind(transform(receivers, time = 5), receivers)
  mixed <- predict(fit, new.data.monad = list(transform(senders, time = 5), later), type = "mm", forecast = TRUE)
  expect_equal(mixed$MixedMembership1, mm_by_hand(fit$MonadCoef1, senders$x, matrix(step2, 2, nrow(senders))),
               tolerance = 1e-10, ignore_attr = TRUE)
})

test_that("predictions can be drawn from the sampling distribution of the coefficients", {
  fit <- test_fit("uni_static")
  set.seed(42)
  draws <- predict(fit, type = "response", samples = 4)
  expect_identical(dim(draws), c(nrow(fit$dyadic.data), 4L))
  expect_true(all(draws > 0 & draws < 1))
  expect_gt(max(abs(draws[, 1] - draws[, 2])), 0)
  set.seed(42)
  expect_identical(predict(fit, type = "response", samples = 4), draws)

  bip <- test_fit("bi_dynamic")
  set.seed(42)
  mm <- predict(bip, type = "mm", samples = 3)
  expect_identical(dim(mm$MixedMembership1), c(2L, 36L, 3L))
  expect_identical(dim(mm$MixedMembership2), c(2L, 27L, 3L))
  expect_equal(c(colSums(mm$MixedMembership1)), rep(1, 36 * 3), tolerance = 1e-8)

  expect_error(predict(fit, samples = 0), "'samples' must be a positive integer")
  expect_error(predict(fit, samples = 2.5), "'samples' must be a positive integer")
  no_se <- do.call(mmsbm, test_call("uni_static", list(hessian = FALSE)))
  expect_error(predict(no_se, samples = 2), "requires a model estimated with hessian = TRUE")
})

test_that("dyads whose nodes are not in the monadic data get missing predictions, with a warning", {
  fit <- test_fit("uni_static")
  new_dyad <- data.frame(sender = c("n01", "zz"), receiver = c("n02", "n03"), z = 0)
  expect_warning(pred <- predict(fit, new.data.dyad = new_dyad), "Some nodes in the dyadic data are not in the monadic data")
  expect_identical(is.na(pred), c(FALSE, TRUE))
})

test_that("an unknown type of prediction is refused", {
  expect_error(predict(test_fit("uni_static"), type = "probability"), "'arg' should be one of")
})

test_that("the argument names of the earlier bipartite methods are not dropped in silence", {
  fit <- test_fit("bi_static")
  d <- test_data("bi_static")
  shifted <- lapply(d$monad, function(m)transform(m, x = x + 3))
  expected <- predict(fit, new.data.monad = shifted, type = "mm")
  expect_gt(max(abs(expected$MixedMembership1 - fit$MixedMembership1)), 0.01)
  ## new.data.monad1 and new.data.monad2 stand for the two elements of new.data.monad
  expect_identical(predict(fit, new.data.monad1 = shifted[[1]], new.data.monad2 = shifted[[2]], type = "mm"), expected)
  expect_identical(predict(fit, new.data.monad2 = shifted[[2]], type = "mm"),
                   predict(fit, new.data.monad = list(NULL, shifted[[2]]), type = "mm"))
  expect_identical(simulate(fit, nsim = 2, seed = 4, new.data.monad1 = shifted[[1]], new.data.monad2 = shifted[[2]]),
                   simulate(fit, nsim = 2, seed = 4, new.data.monad = shifted))
  expect_error(predict(fit, new.data.monad = shifted, new.data.monad1 = shifted[[1]]), "given more than once")
  expect_error(predict(test_fit("uni_static"), new.data.monad2 = shifted[[2]]), "a family of nodes that the model does not have")
  ## An earlier name passed as NULL is not given
  expect_identical(predict(fit, new.data.monad = shifted, new.data.monad1 = NULL, new.data.monad2 = NULL, type = "mm"), expected)
  expect_identical(predict(fit, new.data.monad1 = NULL, new.data.monad2 = shifted[[2]], type = "mm"),
                   predict(fit, new.data.monad = list(NULL, shifted[[2]]), type = "mm"))
  uni <- test_fit("uni_static")
  uni_monad <- transform(test_data("uni_static")$monad, x = x + 1)
  expect_identical(predict(uni, new.data.monad1 = uni_monad, new.data.monad2 = NULL, type = "mm"),
                   predict(uni, new.data.monad = uni_monad, type = "mm"))
  ## Any other named argument is reported
  expect_warning(predict(fit, new.data.mond = shifted, type = "mm"), "predict\\(\\) does not use.*new.data.mond")
  expect_warning(simulate(fit, seed = 4, parametric_mm = TRUE), "simulate\\(\\) does not use.*parametric_mm")
})

test_that("a model without monadic data takes new nodes under the identifier it stores", {
  d <- test_data("uni_dynamic")
  fit <- mmsbm(y ~ z, senderID = "sender", receiverID = "receiver", timeID = "time", data.dyad = d$dyad,
               n.blocks = 2, mmsbm.control = list(seed = 123, svi = FALSE, hessian = FALSE))
  later <- transform(d$dyad[d$dyad$time == 2004, ], time = 2005)
  nodes <- unique(d$monad$node)
  expect_error(predict(fit, new.data.dyad = later, new.data.monad = data.frame(node = nodes, time = 2005), forecast = TRUE),
               "must identify nodes in a column named 'nid'")
  pred <- predict(fit, new.data.dyad = later, new.data.monad = data.frame(nid = nodes, time = 2005), forecast = TRUE)
  expect_length(pred, nrow(later))
  expect_false(anyNA(pred))
})

test_that("plots of effects refuse a covFX() result of the other family before drawing", {
  fit <- test_fit("bi_static")
  fx <- covFX(fit, "x", 0.5, family = 2)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  page <- function()grDevices::recordPlot()
  graphics::plot.new()
  before <- page()
  expect_error(plot(fit, type = "effect", FX = fx, family = 1), "use family = 2")
  expect_identical(page(), before)
})
