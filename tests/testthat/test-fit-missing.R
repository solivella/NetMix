## Missing values in predictors: indicator method and listwise deletion

## Monadic data of the static one-mode test network with a second numeric predictor and a
## categorical one, and missing values in `x` (two nodes) and in `kind` (one node)
monad_with_missing <- function(){
  d <- test_data("uni_static")
  set.seed(3)
  monad <- transform(d$monad, w = rnorm(20), kind = rep(c("a", "b"), 10))
  monad$x[c(2, 9)] <- NA
  monad$kind[4] <- NA
  monad
}

fit_missing <- function(formula.monad, monad, dyad = test_data("uni_static")$dyad, ...){
  mmsbm(y ~ z, formula.monad, senderID = "sender", receiverID = "receiver", nodeID = "node",
        data.dyad = dyad, data.monad = monad, n.blocks = 2,
        mmsbm.control = list(seed = 1, svi = FALSE, hessian = FALSE, ...))
}

test_that("the indicator method keeps the terms of the formula and adds an indicator", {
  monad <- monad_with_missing()
  fit <- fit_missing(~ x * w, monad)
  expect_identical(rownames(fit$MonadCoef), c("(Intercept)", "x", "w", "x_missing", "x:w"))
  expect_identical(fit$monadic.data$x_missing, as.numeric(is.na(monad$x)))
  expect_identical(fit$monadic.data$x[c(2, 9)], c(0, 0))
  ## The formula that was used is kept, as a formula
  expect_s3_class(fit$forms$formula.monad, "formula")
  expect_setequal(attr(terms(fit$forms$formula.monad), "term.labels"), c("x", "w", "x_missing", "x:w"))

  ## It is the model fitted to data in which zeros and indicator are put in by hand
  by_hand <- transform(monad, x_missing = as.numeric(is.na(x)), x = ifelse(is.na(x), 0, x))
  fit_by_hand <- fit_missing(~ x * w + x_missing, by_hand)
  expect_equal(fit$MonadCoef, fit_by_hand$MonadCoef, tolerance = 1e-8)
  expect_equal(fit$MixedMembership, fit_by_hand$MixedMembership, tolerance = 1e-8)
  expect_equal(fit$LowerBound, fit_by_hand$LowerBound, tolerance = 1e-8)
})

test_that("numeric predictors stay numeric when a categorical predictor has missing values too", {
  monad <- monad_with_missing()
  fit <- fit_missing(~ x + kind, monad)
  ## One slope for `x`; missing categories are a category of their own, "0"
  expect_identical(rownames(fit$MonadCoef), c("(Intercept)", "x", "kinda", "kindb", "x_missing", "kind_missing"))
  expect_type(fit$monadic.data$x, "double")
  expect_identical(fit$monadic.data$kind[4], "0")
  expect_identical(fit$monadic.data$kind_missing, as.numeric(is.na(monad$kind)))
})

test_that("new data with missing values are handled as the data used in estimation", {
  monad <- monad_with_missing()
  for(form in list(~ x * w, ~ x + kind)){
    fit <- fit_missing(form, monad)
    mm <- predict(fit, new.data.monad = monad[1:6, ], type = "mm")
    expect_identical(dim(mm), c(2L, 6L))
    expect_false(anyNA(mm))
    ## A missing value is a zero with its indicator switched on
    filled <- monad[2, ]
    filled$x <- 0
    filled$x_missing <- 1
    expect_equal(mm[, 2], predict(fit, new.data.monad = filled, type = "mm")[, 1], tolerance = 1e-12)
  }
})

test_that("missing values of a dyadic predictor are handled in the same way", {
  d <- test_data("uni_static")
  dyad <- d$dyad
  dyad$z[c(5, 50)] <- NA
  fit <- fit_missing(~ x, d$monad, dyad)
  expect_named(fit$DyadCoef, c("z", "z_missing"))
  ## The predictor is stored as a plain column, with zeros for the missing values
  expect_type(fit$dyadic.data$z, "double")
  expect_identical(fit$dyadic.data$z[c(5, 50)], c(0, 0))
  expect_identical(which(fit$dyadic.data$z_missing == 1), c(5L, 50L))
  expect_identical(nrow(fit$dyadic.data), nrow(dyad))
  pred <- predict(fit, new.data.dyad = dyad[1:10, ])
  expect_length(pred, 10)
  expect_false(anyNA(pred))
  expect_equal(pred, predict(fit)[1:10], tolerance = 1e-10)
})

test_that("indicators of missing values have prior variance one unless they are named", {
  monad <- monad_with_missing()
  fit <- fit_missing(~ x + w, monad)
  ## The same model with the indicator under a name that the indicator method does not know:
  ## it then has the prior of any other predictor (variance 5) unless one is given for it
  by_hand <- transform(monad, flag = as.numeric(is.na(x)), x = ifelse(is.na(x), 0, x))
  with_one <- fit_missing(~ x + w + flag, by_hand, var_beta = c(flag = 1))
  with_default <- fit_missing(~ x + w + flag, by_hand)
  expect_equal(unname(fit$MonadCoef), unname(with_one$MonadCoef), tolerance = 1e-8)
  expect_gt(max(abs(unname(fit$MonadCoef) - unname(with_default$MonadCoef))), 1e-4)
  ## An indicator that is named gets the prior given for it
  named <- fit_missing(~ x + w, monad, var_beta = c(x_missing = 5))
  expect_equal(unname(named$MonadCoef), unname(with_default$MonadCoef), tolerance = 1e-8)
})

test_that("a transformation that cannot take the zeros of the indicator method is refused", {
  monad <- monad_with_missing()
  monad$x <- abs(monad$x) + 1
  expect_error(fit_missing(~ log(x), monad), "The indicator method sets missing values of x to zero, which gives non-finite values of log\\(x\\)")
})

test_that("listwise deletion drops incomplete nodes and dyads", {
  d <- test_data("uni_static")
  monad <- monad_with_missing()
  fit <- fit_missing(~ x, monad, missing = "listwise deletion")
  ## Two nodes have no value of `x`: they leave the model with all their dyads
  expect_identical(ncol(fit$MixedMembership), 18L)
  expect_false(any(c("n02@1", "n09@1") %in% colnames(fit$MixedMembership)))
  expect_identical(nrow(fit$dyadic.data), 18L * 17L)
  expect_identical(rownames(fit$MonadCoef), c("(Intercept)", "x"))

  dyad <- d$dyad
  dyad$z[c(5, 50)] <- NA
  fit <- fit_missing(~ x, d$monad, dyad, missing = "listwise deletion")
  expect_identical(nrow(fit$dyadic.data), nrow(dyad) - 2L)
  expect_named(fit$DyadCoef, "z")
})

test_that("under listwise deletion, new nodes with missing predictors have missing predictions and simulated edges", {
  d <- test_data("uni_static")
  monad <- d$monad
  monad$x[c(2, 9)] <- NA
  fit <- suppressWarnings(fit_missing(~ x, monad, missing = "listwise deletion"))
  affected <- (d$dyad$sender %in% monad$node[c(2, 9)]) | (d$dyad$receiver %in% monad$node[c(2, 9)])
  pred <- predict(fit, new.data.dyad = d$dyad, new.data.monad = monad, type = "response")
  expect_identical(is.na(pred), affected)
  expect_warning(sims <- simulate(fit, nsim = 3, seed = 1, new.data.dyad = d$dyad, new.data.monad = monad), NA)
  for(y in sims){
    expect_identical(is.na(y), affected)
    expect_true(all(y[!affected] %in% c(0, 1)))
  }
})
