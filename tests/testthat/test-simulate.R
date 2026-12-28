## simulate(): networks drawn from a fitted model

test_that("simulate() returns one vector of edges per simulated network", {
  for(name in all_fits){
    fit <- test_fit(name)
    sims <- simulate(fit, nsim = 3, seed = 2)
    expect_type(sims, "list")
    expect_length(sims, 3)
    expect_identical(attr(sims, "seed"), 2, info = name)
    expect_identical(lengths(sims), rep(nrow(fit$dyadic.data), 3), info = name)
    limit <- if(is.null(fit$forms$trialsID)) 1 else fit$dyadic.data[["(trialid)"]]
    for(y in sims){
      expect_true(all(y >= 0 & y <= limit & y == round(y)), info = name)
    }
    ## Networks differ from one another, and are the same for the same seed
    expect_false(identical(sims[[1]], sims[[2]]), info = name)
    expect_identical(simulate(fit, nsim = 3, seed = 2), sims, info = name)
  }
})

test_that("simulate() without a seed uses the current state of the generator", {
  fit <- test_fit("uni_static")
  set.seed(5)
  sims <- simulate(fit)
  expect_length(sims, 1)
  expect_null(attr(sims, "seed"))
  set.seed(5)
  expect_identical(simulate(fit), sims)
})

test_that("simulated networks have about as many ties as the observed one", {
  for(name in c("uni_static", "uni_dynamic", "bi_static", "bi_dynamic")){
    fit <- test_fit(name)
    sims <- simulate(fit, nsim = 20, seed = 1)
    expect_equal(mean(unlist(sims)), mean(fit$Y), tolerance = 0.2, info = name)
  }
  ## Binomial edges: successes out of the trials of every dyad
  fit <- test_fit("bi_binomial")
  sims <- simulate(fit, nsim = 20, seed = 1)
  expect_true(any(unlist(sims) > 1))
  expect_equal(mean(unlist(sims)), mean(fit$Y), tolerance = 0.2)
})

test_that("simulate() takes new dyads and new nodes", {
  fit <- test_fit("uni_static")
  d <- test_data("uni_static")
  expect_identical(lengths(simulate(fit, nsim = 2, seed = 1, new.data.dyad = d$dyad[1:25, ])), c(25L, 25L))
  new_monad <- data.frame(node = c("a", "b", "c"), x = c(-2, 0, 2))
  new_dyad <- data.frame(sender = c("a", "b", "c"), receiver = c("b", "c", "a"), z = 0)
  sims <- simulate(fit, nsim = 1, seed = 1, new.data.dyad = new_dyad, new.data.monad = new_monad)
  expect_length(sims[[1]], 3)
  ## Every node of the new dyads must have monadic data
  expect_error(simulate(fit, new.data.dyad = transform(new_dyad, receiver = "zz"), new.data.monad = new_monad),
               "Some nodes in the dyadic data are not in the monadic data")
})

test_that("simulate() of a binomial model needs the trials of new dyads", {
  fit <- test_fit("bi_binomial")
  d <- test_data("bi_binomial")
  new_dyad <- d$dyad[1:10, ]
  new_dyad$trials <- 7
  sims <- simulate(fit, nsim = 30, seed = 1, new.data.dyad = new_dyad)
  expect_true(all(unlist(sims) <= 7))
  expect_gt(max(unlist(sims)), 4)
  expect_error(simulate(fit, new.data.dyad = new_dyad[, names(new_dyad) != "trials"]),
               "must include the number of trials of every dyad")
})

test_that("simulate() runs the chain forward for later periods and refuses earlier ones", {
  fit <- test_fit("uni_dynamic")
  d <- test_data("uni_dynamic")
  later_monad <- transform(d$monad[d$monad$time == 2004, ], time = 2006)
  later_dyad <- transform(d$dyad[d$dyad$time == 2004, ], time = 2006)
  ## Numeric periods are checked without any message
  expect_message(sims <- simulate(fit, nsim = 2, seed = 1, new.data.dyad = later_dyad, new.data.monad = later_monad), NA)
  expect_identical(lengths(sims), rep(nrow(later_dyad), 2))
  expect_error(simulate(fit, new.data.dyad = transform(later_dyad, time = 1999),
                        new.data.monad = transform(later_monad, time = 1999)),
               "Backcasting not supported")
})

test_that("simulate() says which period labels it takes as later periods", {
  d <- test_data("uni_dynamic")
  labels <- c("first", "second", "third", "fourth")
  dyad <- transform(d$dyad, time = labels[time - 2000])
  monad <- transform(d$monad, time = labels[time - 2000])
  fit <- mmsbm(y ~ z, ~ x, senderID = "sender", receiverID = "receiver", nodeID = "node", timeID = "time",
               data.dyad = dyad, data.monad = monad, n.blocks = 2, n.hmmstates = 2,
               mmsbm.control = list(seed = 123, svi = FALSE, hessian = FALSE))
  ## Labels without an order keep the order in which they appear in the data
  expect_identical(colnames(fit$Kappa), labels)
  expect_message(simulate(fit, seed = 1), NA)
  new_dyad <- transform(dyad[dyad$time == "fourth", ], time = "fifth")
  new_monad <- transform(monad[monad$time == "fourth", ], time = "fifth")
  expect_message(sims <- simulate(fit, seed = 1, new.data.dyad = new_dyad, new.data.monad = new_monad),
                 "taken to follow its last one \\(fourth\\), in this order: fifth")
  expect_length(sims[[1]], nrow(new_dyad))
})

test_that("new nodes with very small concentrations get a group, and simulated ties", {
  fit <- test_fit("uni_static")
  d <- test_data("uni_static")
  ## Intercepts so low that every gamma draw behind a membership vector underflows to zero
  fit$MonadCoef[1, , ] <- fit$MonadCoef[1, , ] - 30
  expect_warning(sims <- simulate(fit, nsim = 3, seed = 1, new.data.dyad = d$dyad, new.data.monad = d$monad), NA)
  expect_false(anyNA(unlist(sims)))
  expect_true(all(unlist(sims) %in% c(0, 1)))
})
