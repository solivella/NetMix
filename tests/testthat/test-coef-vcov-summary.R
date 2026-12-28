## coef(), vcov() and summary() on every kind of model

test_that("coef() returns the coefficients of the fit, by set or all together", {
  for(name in all_fits){
    fit <- test_fit(name)
    all_coef <- coef(fit)
    if(fit$bipartite){
      expect_named(all_coef, c("MonadCoef1", "MonadCoef2", "DyadCoef"), info = name)
      expect_identical(coef(fit, "MonadCoef1"), fit$MonadCoef1, info = name)
      expect_identical(coef(fit, "MonadCoef2"), fit$MonadCoef2, info = name)
      expect_error(coef(fit, "MonadCoef"), "'param' must be one of", info = name)
    } else {
      expect_named(all_coef, c("MonadCoef", "DyadCoef"), info = name)
      expect_identical(coef(fit, "MonadCoef"), fit$MonadCoef, info = name)
      expect_error(coef(fit, "MonadCoef1"), "'param' must be one of", info = name)
    }
    expect_identical(coef(fit, "DyadCoef"), fit$DyadCoef, info = name)
    expect_identical(coef(fit, "All"), all_coef, info = name)
  }
})

test_that("coef() and vcov() refuse sets of parameters that do not exist", {
  fit <- test_fit("uni_static")
  expect_error(coef(fit, "BlockModel"), "'param' must be one of")
  expect_error(coef(fit, c("MonadCoef", "DyadCoef")), "'param' must be one of")
  expect_error(vcov(fit, "Blockmodel"), "'param' must be one of")
})

test_that("vcov() returns the covariance matrices of the fit, by set or all together", {
  for(name in all_fits){
    fit <- test_fit(name)
    all_vcov <- vcov(fit)
    if(fit$bipartite){
      expect_named(all_vcov, c("MonadCoef1", "MonadCoef2", "DyadCoef", "BlockModel"), info = name)
      expect_identical(vcov(fit, "MonadCoef1"), fit$vcov_monad1, info = name)
      expect_identical(vcov(fit, "MonadCoef2"), fit$vcov_monad2, info = name)
    } else {
      expect_named(all_vcov, c("MonadCoef", "DyadCoef", "BlockModel"), info = name)
      expect_identical(vcov(fit, "MonadCoef"), fit$vcov_monad, info = name)
    }
    expect_identical(vcov(fit, "DyadCoef"), fit$vcov_dyad, info = name)
    expect_identical(vcov(fit, "BlockModel"), fit$vcov_blockmodel, info = name)
    ## One variance per coefficient, in the order of the coefficients
    for(set in grep("MonadCoef", names(all_vcov), value = TRUE)){
      expect_identical(nrow(all_vcov[[set]]), length(coef(fit, set)), info = name)
    }
  }
})

test_that("summary() of a one-mode fit prints and returns its components", {
  fit <- test_fit("uni_dynamic")
  printed <- capture.output(summ <- summary(fit))
  expect_true(any(grepl("Number of Dyads", printed, fixed = TRUE)))
  expect_named(summ, c("Number of Dyads", "Number of Blocks", "Percent of Observations in Each Block",
                       "Blockmodel Matrix", "Monadic Coefficients", "Dyadic Coefficients",
                       "Markov State Probabilities"))
  expect_identical(summ[["Number of Dyads"]], nrow(test_data("uni_dynamic")$dyad))
  expect_identical(summ[["Number of Blocks"]], 2L)
  expect_equal(summ[["Percent of Observations in Each Block"]], rowMeans(fit$MixedMembership))
  expect_equal(sum(summ[["Percent of Observations in Each Block"]]), 1)
  expect_equal(summ[["Blockmodel Matrix"]], plogis(fit$BlockModel))
  expect_equal(summ[["Markov State Probabilities"]], rowMeans(fit$Kappa))
  ## With standard errors, coefficients come with them
  monad <- summ[["Monadic Coefficients"]]
  expect_identical(colnames(monad), c("Coefficient", "Std. Error"))
  expect_identical(rownames(monad), rownames(fit$vcov_monad))
  expect_equal(monad[, "Coefficient"], c(fit$MonadCoef), ignore_attr = TRUE)
  expect_equal(monad[, "Std. Error"], sqrt(diag(fit$vcov_monad)), ignore_attr = TRUE)
  dyad <- summ[["Dyadic Coefficients"]]
  expect_equal(c(dyad), c(fit$DyadCoef, sqrt(fit$vcov_dyad)), ignore_attr = TRUE)
})

test_that("summary() of a static fit has no Markov state probabilities", {
  capture.output(summ <- summary(test_fit("uni_static")))
  expect_false("Markov State Probabilities" %in% names(summ))
  capture.output(summ <- summary(test_fit("uni_undirected")))
  expect_equal(summ[["Blockmodel Matrix"]], t(summ[["Blockmodel Matrix"]]), tolerance = 1e-10)
})

test_that("summary() of a bipartite fit reports each family of nodes", {
  for(name in c("bi_static", "bi_binomial", "bi_dynamic", "bi_dynamic_binomial")){
    fit <- test_fit(name)
    capture.output(summ <- summary(fit))
    expect_true(all(c("Number of Dyads", "Number of Family 1 Blocks", "Number of Family 2 Blocks",
                      "Percent of Observations in Each Family 1 Block",
                      "Percent of Observations in Each Family 2 Block", "Blockmodel Matrix",
                      "Monadic Coefficients 1", "Monadic Coefficients 2", "Dyadic Coefficients") %in% names(summ)),
                info = name)
    expect_identical(summ[["Number of Family 1 Blocks"]], nrow(fit$MixedMembership1), info = name)
    expect_identical(summ[["Number of Family 2 Blocks"]], nrow(fit$MixedMembership2), info = name)
    expect_equal(summ[["Percent of Observations in Each Family 2 Block"]], rowMeans(fit$MixedMembership2), info = name)
    expect_identical(dim(summ[["Blockmodel Matrix"]]), dim(fit$BlockModel), info = name)
    expect_true(all(summ[["Blockmodel Matrix"]] > 0 & summ[["Blockmodel Matrix"]] < 1), info = name)
    expect_equal(summ[["Monadic Coefficients 2"]][, "Std. Error"], sqrt(diag(fit$vcov_monad2)),
                 ignore_attr = TRUE, info = name)
    expect_identical("Markov State Probabilities" %in% names(summ), grepl("dynamic", name), info = name)
  }
})

test_that("summary() of a fit without standard errors reports the coefficients alone", {
  fit <- do.call(mmsbm, test_call("uni_static", list(hessian = FALSE)))
  capture.output(summ <- summary(fit))
  expect_identical(summ[["Monadic Coefficients"]], fit$MonadCoef)
  expect_identical(summ[["Dyadic Coefficients"]], fit$DyadCoef)
})
