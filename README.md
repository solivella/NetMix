[![Build Status](https://app.travis-ci.com/solivella/NetMix.svg?branch=main)](https://app.travis-ci.com/github/solivella/NetMix) [![CRAN_Status_Badge](https://www.r-pkg.org/badges/version/NetMix)](https://CRAN.R-project.org/package=NetMix)

# NetMix
NetMix: Dynamic Mixed-Membership Regression for One-Mode and Bipartite Networks. Stochastic collapsed variational inference on mixed-membership stochastic blockmodel for networks, incorporating node-level predictors of mixed-membership vectors, as well as dyad-level predictors. The model accommodates one-mode networks, in which every node can send and receive ties, and two-mode (bipartite) networks, in which senders and receivers are different sets of nodes, each with its own latent groups and node-level predictors. For networks observed over time, the model defines a hidden Markov process that allows the effects of node-level predictors to evolve in discrete, historical periods. In addition, the package offers a variety of utilities for exploring results of estimation, including tools for conducting posterior predictive checks of goodness-of-fit and several plotting functions. 

Main features:

* `mmsbm()` fits one-mode (directed or undirected) and bipartite networks, observed once or over several time periods, with binary or binomial ties.
* Full-batch or stochastic variational inference (control `svi`).
* Methods `summary()`, `coef()`, `vcov()`, `head()`, `plot()`, `predict()`, `simulate()` and `gof()` for fitted models.
* `covFX()`, `covMM()`, `covGroup()`, `coef_delta()` and `topmm()` to explore results, and `chooseK()` to compare numbers of latent groups.

# Installation
To install the latest CRAN version, copy and paste the following in a running R console:
`install.packages("NetMix")`.

For the latest development version, copy and paste the following (assuming you have the `remotes` package installed):
`remotes::install_github("solivella/NetMix")`

Some functions need packages that are installed separately: `ggplot2` and `ggraph` (plots), `ergm` and `network` (some statistics of `gof()`), and `future` and `future.apply` (parallel initialization of bipartite models with several time periods).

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

Here `svi = FALSE` uses all nodes in every iteration, and `hessian = FALSE` skips the computation of standard errors.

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

See `?mmsbm` for node-level predictors in bipartite models and for networks observed over several time periods.
