## The data sets that come with the package, and the models that the help pages fit to them

load_data <- function(...){
  env <- new.env()
  utils::data(list = c(...), package = "NetMix", envir = env)
  env
}

test_that("the data sets have the documented variables", {
  dat <- load_data("lazega_dyadic", "lazega_monadic", "elite_bipartite")
  expect_identical(dim(dat$lazega_dyadic), c(5041L, 4L))
  expect_named(dat$lazega_dyadic, c("Lawyer1", "Lawyer2", "SocializeWith", "Coworkers"))
  expect_true(all(dat$lazega_dyadic$SocializeWith %in% c(0, 1)))
  expect_identical(dim(dat$lazega_monadic), c(71L, 7L))
  expect_named(dat$lazega_monadic, c("Lawyer", "Age", "Gender", "School", "Practice", "Seniority", "Status"))
  ## Every lawyer in a dyad has monadic data
  expect_true(all(unlist(dat$lazega_dyadic[c("Lawyer1", "Lawyer2")]) %in% dat$lazega_monadic$Lawyer))

  ## Every pair of one of 26 elites and one of 6 campaigns, 44 of them donations
  expect_identical(dim(dat$elite_bipartite), c(156L, 3L))
  expect_named(dat$elite_bipartite, c("Donated", "Campaign", "Elite"))
  expect_identical(length(unique(dat$elite_bipartite$Elite)), 26L)
  expect_identical(length(unique(dat$elite_bipartite$Campaign)), 6L)
  expect_identical(anyDuplicated(dat$elite_bipartite[c("Elite", "Campaign")]), 0L)
  expect_equal(sum(dat$elite_bipartite$Donated), 44)
})

test_that("the model of the help pages can be fitted to the Lazega network", {
  dat <- load_data("lazega_dyadic", "lazega_monadic")
  fit <- mmsbm(SocializeWith ~ Coworkers, ~ School + Practice + Status,
               senderID = "Lawyer1", receiverID = "Lawyer2", nodeID = "Lawyer",
               data.dyad = dat$lazega_dyadic, data.monad = dat$lazega_monadic, n.blocks = 2,
               mmsbm.control = list(seed = 123, conv_tol = 1e-2, hessian = FALSE))
  expect_s3_class(fit, "mmsbm")
  expect_identical(dim(fit$MixedMembership), c(2L, 71L))
  expect_identical(colnames(fit$MixedMembership), paste0(dat$lazega_monadic$Lawyer, "@1"))
  expect_equal(colSums(fit$MixedMembership), rep(1, 71), tolerance = 1e-8, ignore_attr = TRUE)
  ## Categorical predictors enter through their levels
  expect_identical(rownames(fit$MonadCoef), c("(Intercept)", "School2", "School3", "Practice2", "Status2"))
  expect_named(fit$DyadCoef, "CoworkersTRUE")
  expect_length(predict(fit, type = "response"), 5041)
  expect_length(simulate(fit, seed = 123)[[1]], 5041)
  expect_length(head(fit)[[1]], 6)
})

test_that("a bipartite model can be fitted to the campaign donations of business elites", {
  dat <- load_data("elite_bipartite")
  fit <- mmsbm(Donated ~ 1, senderID = "Elite", receiverID = "Campaign", data.dyad = dat$elite_bipartite,
               bipartite = TRUE, n.blocks = c(2, 2), mmsbm.control = list(seed = 123, hessian = FALSE))
  expect_true(fit$bipartite)
  expect_identical(dim(fit$MixedMembership1), c(2L, 26L))
  expect_identical(dim(fit$MixedMembership2), c(2L, 6L))
  expect_setequal(sub("@1$", "", colnames(fit$MixedMembership2)), unique(dat$elite_bipartite$Campaign))
  expect_identical(dim(fit$BlockModel), c(2L, 2L))
  campaigns <- head(fit, family = 2)
  expect_named(campaigns, c("2 Group 1", "2 Group 2"))
  expect_setequal(names(campaigns[[1]]), unique(dat$elite_bipartite$Campaign))
})
