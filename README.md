[![Build Status](https://app.travis-ci.com/solivella/NetMix.svg?branch=main)](https://app.travis-ci.com/github/solivella/NetMix) [![CRAN_Status_Badge](https://www.r-pkg.org/badges/version/NetMix)](https://CRAN.R-project.org/package=NetMix)

# NetMix
NetMix: Dynamic Mixed-Membership Regression for One-Mode and Bipartite Networks. Stochastic collapsed variational inference on mixed-membership stochastic blockmodel for networks, incorporating node-level predictors of mixed-membership vectors, as well as dyad-level predictors. The model accommodates one-mode networks, in which every node can send and receive ties, and two-mode (bipartite) networks, in which senders and receivers are different sets of nodes, each with its own latent groups and node-level predictors. For networks observed over time, the model defines a hidden Markov process that allows the effects of node-level predictors to evolve in discrete, historical periods. In addition, the package offers a variety of utilities for exploring results of estimation, including tools for conducting posterior predictive checks of goodness-of-fit and several plotting functions. 

Main features:

* One function, `mmsbm()`, for one-mode (directed or undirected) and bipartite networks, observed once or over several time periods.
* Binary ties, or binomial ties given as successes out of a number of trials (`trialsID`).
* Node-level predictors of mixed memberships and dyad-level predictors of ties, with missing predictor values handled by indicators or by listwise deletion.
* Full-batch or stochastic variational inference (control `svi`).
* Methods `summary()`, `coef()`, `vcov()`, `head()`, `plot()`, `predict()` and `simulate()` for fitted models, and `gof()` for posterior predictive checks of goodness-of-fit.
* `covFX()`, `covMM()`, `covGroup()`, `coef_delta()` and `topmm()` to explore estimated memberships and the effects of node-level predictors, and `chooseK()` to compare numbers of latent groups by out-of-sample prediction.
* `bootBlockmodel()` (experimental) for standard errors of the blockmodel by parametric bootstrap. They include the uncertainty about the latent groups, but are not calibrated: in simulations of nine designs they were 0.68 to 1.63 times the standard deviation of the estimates (see its help page).

Bipartite networks, binomial ties and the functions `covMM()`, `covGroup()`, `coef_delta()`, `topmm()`, `chooseK()` and `bootBlockmodel()` require version 0.3.0 or later. The file `NEWS` lists what changed in each version, including results that differ from those of earlier versions.

# Installation
To install the latest CRAN version, copy and paste the following in a running R console:
`install.packages("NetMix")`.

For the latest development version, copy and paste the following (assuming you have the `remotes` package installed):
`remotes::install_github("solivella/NetMix")`

The development version is compiled from C++ sources when it is installed, which requires a compiler (Rtools on Windows, the Xcode command line tools on macOS). `packageVersion("NetMix")` shows the version that is installed.

Some functions use packages that are installed separately, and ask for them when they are missing: `ggplot2` (most plots, `gof()`, `covMM()` and `covGroup()`), `ggraph` (plot of the groups of a bipartite model), and `ergm` and `network` (some of the statistics of `gof()`). Bipartite models with several time periods are initialized in parallel when `future` and `future.apply` are installed and a parallel `future::plan()` has been set.

# Examples
A one-mode network: who socializes with whom among the 71 lawyers of a law firm, with two latent groups, attributes of the lawyers as predictors of group membership, and working in the same office as a predictor of ties.

```r
library(NetMix)
data("lazega_dyadic")
data("lazega_monadic")

lazega_fit <- mmsbm(SocializeWith ~ Coworkers,
                    ~ School + Practice + Status,
                    senderID = "Lawyer1",
                    receiverID = "Lawyer2",
                    nodeID = "Lawyer",
                    data.dyad = lazega_dyadic,
                    data.monad = lazega_monadic,
                    n.blocks = 2,
                    mmsbm.control = list(seed = 123,
                                         svi = FALSE,
                                         hessian = FALSE))

## Blockmodel and coefficients
summary(lazega_fit)

## Lawyers with the highest membership in each group
head(lazega_fit)

## Blockmodel as a network of groups
plot(lazega_fit)
```

Here `svi = FALSE` uses all nodes in every iteration, which suits a network of this size; the default for one-mode networks, stochastic variational inference on batches of 5% of the nodes, is meant for large networks. `hessian = FALSE` skips the computation of standard errors.

A bipartite network: donations from 26 members of the U.S. business elite (senders) to 6 presidential campaigns (receivers). With `bipartite = TRUE`, senders and receivers have latent groups of their own, and `n.blocks` gives the number of groups of each.

```r
library(NetMix)
data("elite_bipartite")

elite_fit <- mmsbm(Donated ~ 1,
                   senderID = "Elite",
                   receiverID = "Campaign",
                   data.dyad = elite_bipartite,
                   bipartite = TRUE,
                   n.blocks = c(2, 2),
                   mmsbm.control = list(seed = 123,
                                        hessian = FALSE))

## Log-odds of a donation, from each group of elites (rows) to each group of campaigns (columns)
elite_fit$BlockModel

## Elites, and campaigns, with the highest membership in each of their groups
head(elite_fit, family = 1)
head(elite_fit, family = 2)
```

This network has no predictors, and without node-level predictors all the elites end with practically the same memberships; the Note in `?mmsbm` explains when this happens. When there are node-level predictors in a bipartite model, `formula.monad` and `data.monad` are lists of two elements (senders first), and `nodeID` holds the names of the two node identifiers. For networks observed over several time periods, of either kind, `timeID` names the variable that identifies the period and `n.hmmstates` sets the number of hidden Markov states. See `?mmsbm` for details.
