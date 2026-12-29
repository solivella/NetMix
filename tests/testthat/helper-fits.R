## Small simulated data sets and models fitted to them, shared by the test files. Each is
## built the first time it is asked for and kept for the rest of the run.
##
##   uni_static      one-mode, directed, one period
##   uni_undirected  one-mode, undirected, one period
##   uni_dynamic     one-mode, directed, four periods (years), two hidden Markov states
##   bi_static       bipartite, one period, two groups of senders and three of receivers
##   bi_binomial     as bi_static, with numbers of successes out of four trials
##   bi_dynamic      bipartite, three periods, two hidden Markov states
##   bi_dynamic_binomial  as bi_dynamic, with numbers of successes out of three trials
##
## All have one monadic predictor (`x`) per family of nodes and one dyadic predictor (`z`),
## are estimated in full batch (so that they converge in a few iterations) and with
## standard errors.

.test_cache <- new.env()

test_data <- function(name){
  key <- paste0("data_", name)
  if(is.null(.test_cache[[key]])){
    two_states <- rbind(c(2, -2), c(0.3, -0.3))
    .test_cache[[key]] <- switch(
      name,
      uni_static = sim_onemode(n = 20, seed = 11),
      uni_undirected = sim_onemode(n = 20, directed = FALSE, seed = 12),
      uni_dynamic = sim_onemode(n = 15, times = 2001:2004, states = c(1, 1, 2, 2),
                                slopes = two_states, seed = 13),
      bi_static = sim_bipartite(n = c(14, 10), n_blocks = c(2, 3), seed = 14),
      bi_binomial = sim_bipartite(n = c(14, 10), n_blocks = c(2, 3), trials = 4, seed = 15),
      bi_dynamic = sim_bipartite(n = c(12, 9), times = 1:3, states = c(1, 2, 2),
                                 slopes = list(two_states, sim_slopes(2, 2)), seed = 16),
      bi_dynamic_binomial = sim_bipartite(n = c(12, 9), times = 1:3, states = c(1, 2, 2), trials = 3,
                                          slopes = list(two_states, sim_slopes(2, 2)), seed = 17),
      stop("No test data called ", name))
  }
  .test_cache[[key]]
}

## Arguments of mmsbm() for each of the data sets above. `control` is added to the controls;
## a NULL element removes a control, which then takes its default.
test_call <- function(name, control = list()){
  d <- test_data(name)
  bipartite <- startsWith(name, "bi_")
  dynamic <- grepl("dynamic", name)
  binomial <- grepl("binomial", name)
  ctrl <- list(seed = 123, svi = FALSE)
  if(bipartite && dynamic){
    ## Fewer starts than the default for the period-specific fits that initialize the model
    ctrl$init_nstarts <- c(2, 1)
  }
  ctrl[names(control)] <- control
  ctrl <- ctrl[!vapply(ctrl, is.null, TRUE)]
  args <- list(formula.dyad = y ~ z, formula.monad = ~ x,
               senderID = "sender", receiverID = "receiver", nodeID = "node",
               data.dyad = d$dyad, data.monad = d$monad,
               n.blocks = if(bipartite) vapply(d$truth, nrow, 1L) else nrow(d$truth),
               n.hmmstates = if(dynamic) 2 else 1,
               directed = name != "uni_undirected",
               bipartite = bipartite,
               mmsbm.control = ctrl)
  if(dynamic){
    args$timeID <- "time"
  }
  if(binomial){
    args$trialsID <- "trials"
  }
  args
}

## Runs `expr` without the warning that mmsbm() raises when a fit stops at `vi_iter`: whether
## a small model converges can depend on rounding, which differs between platforms. Any other
## warning is left alone.
without_convergence_warning <- function(expr){
  withCallingHandlers(expr, warning = function(w){
    if(grepl("Model did not converge after", conditionMessage(w), fixed = TRUE)){
      invokeRestart("muffleWarning")
    }
  })
}

test_fit <- function(name){
  key <- paste0("fit_", name)
  if(is.null(.test_cache[[key]])){
    .test_cache[[key]] <- do.call(mmsbm, test_call(name))
  }
  .test_cache[[key]]
}

all_fits <- c("uni_static", "uni_undirected", "uni_dynamic",
              "bi_static", "bi_binomial", "bi_dynamic", "bi_dynamic_binomial")

## Runs `code` with a graphics device that draws nowhere
with_null_device <- function(code){
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  force(code)
}

## Sets a plan of two local workers for the rest of the calling test, which is skipped when the
## workers do not have this build of the package (as under devtools::load_all())
local_two_workers <- function(env = parent.frame()){
  skip_on_cran()   # starts two R processes
  skip_if_not_installed("future.apply")
  skip_if_not_installed("future")
  ## (with a single core, the plan warns that it has more workers than cores)
  old_plan <- suppressWarnings(future::plan(future::multisession, workers = 2))
  do.call(on.exit, list(substitute(future::plan(old), list(old = old_plan)), add = TRUE), envir = env)
  theirs <- tryCatch(future::value(future::future(NetMix:::.buildStamp(), packages = "NetMix")),
                     error = function(e)NULL)
  skip_if_not(identical(theirs, NetMix:::.buildStamp()), "the workers do not have this build of the package")
}
