#' Parametric bootstrap of the blockmodel of an \code{mmsbm} object (experimental)
#'
#' The function simulates networks from a fitted model, estimates the model again on each of them, and returns 
#' the variance-covariance matrix of the blockmodel over these estimates. It is experimental. Its standard errors include 
#' the uncertainty about the latent groups, which those computed by \code{\link{mmsbm}} leave out, but they are not calibrated: 
#' in simulations of nine designs they were between 0.68 and 1.63 times the standard deviation of the estimates (too small in 
#' one design, too large in five, and within Monte Carlo error of it in three). Read section Validation before using them.
#'
#' @param object An object of class \code{mmsbm}: a model estimated by \code{\link{mmsbm}}, with this version of the package, 
#'     that converged. Details lists the models that are refused.
#' @param n.boot Number of networks to simulate; the model is estimated once on each of them. A whole number, at least 2 and 
#'     at most one million. Defaults to 50.
#' @param seed RNG seed. Defaults to \code{NULL}: the current state of the RNG is used.
#' @param verbose Boolean. Should a line be printed for every refit? Defaults to \code{FALSE}.
#'
#' @details Each of the \code{n.boot} networks is drawn from the fitted model, with its estimated coefficients in 
#'     place of the true ones. The nodes, their monadic predictors, the dyads, their dyadic predictors and their numbers of 
#'     trials are those of the data that the model was estimated on, as it used them: without the dyads and nodes that it 
#'     left out, and with its indicators of missing values. What is drawn again are the mixed-membership vector of every node, the 
#'     groups that the sender and the receiver of every dyad instantiate, and the edges. Mixed-memberships are drawn from the 
#'     Dirichlet distribution that the monadic coefficients give each node, and not, as \code{\link{simulate.mmsbm}} draws them for 
#'     the nodes of the model, from their distribution given the observed network. In models with several hidden Markov 
#'     states, the state of every time period is drawn with the probabilities estimated for that period (\code{Kappa}), 
#'     independently of the other periods. When these probabilities are close to zero and one, the sequence of states is in 
#'     effect held at the estimated one; they were within 1e-30 of zero or one in all 100 data sets of the one design with 
#'     several states of section Validation. The sequence is not drawn again from the transition probabilities, which a handful 
#'     of periods determine poorly, so the uncertainty about the sequence of states is left out.
#'     
#'     The model is then estimated on every simulated network with the arguments and the controls of the original call, 
#'     without standard errors, from the default initial values and with a seed of its own. Initial values given to the original call 
#'     (\code{mm_init_t}, \code{kappa_init_t}, \code{b_init_t}, \code{beta_init}, \code{gamma_init}) are not used. 
#'     
#'     The function stops with an error, before it draws anything, for a model that it cannot simulate from or estimate again:
#'     \itemize{
#'       \item A model that did not converge. Its refits, which stop after the same number of iterations, would be left out for the 
#'             same reason. The default call of \code{\link{mmsbm}} for unipartite networks (\code{svi = TRUE} with 
#'             \code{vi_iter = 500}) usually does not converge, and is then refused: of 60 default fits of simulated unipartite 
#'             networks with two groups (20 each of 50, 100 and 200 nodes), none converged. In practice the function needs 
#'             \code{svi = FALSE}, or a larger \code{vi_iter}. Fits with \code{svi = TRUE} that converge are accepted, but 
#'             the standard errors of stochastic fits were not validated (see section Validation), and their refits were 
#'             tried on a few fits only, with \code{vi_iter = 5000} and 10 refits each: all refits were used for five fits of 
#'             simulated networks of 100 nodes, and all had a poor match, so that the function stopped, for a fit of the data 
#'             of the example below.
#'       \item A model whose edge values are not all zero or one and that was estimated without numbers of trials 
#'             (\code{trialsID}), as when shares of successes are given as the outcome. Every edge of a network simulated from 
#'             such a model is zero or one, which varies more than a share does, so the refits would not describe the estimates 
#'             of the model. Give the numbers of successes and the numbers of trials instead.
#'       \item A model with a formula without an intercept (as in \code{formula.monad = ~ 0 + x} or 
#'             \code{formula.dyad = y ~ z - 1}): the refits rebuild the model from its design matrices, to which 
#'             \code{\link{mmsbm}} adds an intercept.
#'       \item A model estimated with \code{fixed_mm}: the fitted object does not record the nodes whose mixed-memberships were held 
#'             fixed.
#'       \item A model estimated with an earlier version of the package, whose object does not hold the controls of its call.
#'     }
#'     
#'     The latent groups of a refit can come in another order than those of the original fit. They are matched through the 
#'     mixed-memberships that were drawn for its network, which are known: in each family of nodes, the groups of the refit 
#'     are taken in the order that maximizes the correlation, over nodes and groups, between its estimated mixed-memberships and 
#'     the drawn ones. A match is poor when that correlation is below 0.5, or is not defined, in a family with more than one 
#'     group. The check has two known weaknesses. The correlation also reflects the sizes of the groups, so the check is weak 
#'     when one group holds most of the nodes: with three quarters of the nodes or more in one group, a refit that gives every 
#'     node the same memberships can reach 0.5. And when mixed-memberships are very mixed, the order that maximizes the 
#'     correlation can be the wrong one without the match being poor: in a constructed case of 40 nodes whose memberships in 
#'     the first group were 0.55 plus small differences between nodes (standard deviation 0.02), and a refit that reproduced these 
#'     differences exactly around 0.45, the two groups were exchanged in all of 200 trials and the refit was used. Whether this 
#'     happens in fitted models is not known.
#'     
#'     Refits with a poor match, refits that did not converge and refits that stopped with an error (in the draw of the network, 
#'     the estimation or the match) are left out, and counted in \code{left.out}. A warning is issued when more than a tenth 
#'     of the refits are left out, and the function stops when more than half are, or when fewer than two remain: the refits 
#'     that remain then describe a selected part of the networks that the model generates. 
#'     The blockmodel plays no part in the match; \code{refits} reports whether it would have ordered the groups in the same way.
#'     
#'     The refits run one after another, unless a parallel \code{future::plan()} with more than one worker has been set: they 
#'     are then handed to its workers. The rules described under control \code{init_parallel} of \code{\link{mmsbm}} apply, but 
#'     not the control itself: set \code{future::plan(future::sequential)} to have the refits run one after another. The function 
#'     itself starts no process. The seeds of all refits are drawn before the first of them, so the result is the same either way. 
#'     They are drawn one refit after another, so that the first refits of a run are the refits of a shorter run with the same 
#'     \code{seed}. As in \code{\link{simulate.mmsbm}}, a \code{seed} restarts the stream of random numbers of the session; 
#'     the function leaves the generator in a state that depends on \code{seed} (or on its state at the call) only, and not 
#'     on \code{n.boot} or on how the refits ran.
#'     
#' @return List with named components:
#'     \describe{
#'       \item{vcov}{Variance-covariance matrix of the blockmodel over the refits that were used, with the rows, columns and 
#'                   names of \code{vcov(object, "BlockModel")}: one parameter per pair of groups, in column-major order (for 
#'                   undirected networks, the elements on and below the main diagonal).}
#'       \item{se}{Standard errors (the square roots of the diagonal of \code{vcov}: the standard deviations of the replicates), 
#'                 in a matrix shaped and named as \code{object$BlockModel}.}
#'       \item{se.robust}{Robust standard errors: 1.4826 times the median absolute deviation of the replicates of each parameter 
#'                 from their median, in a matrix shaped and named as \code{se}. For normally distributed replicates they estimate 
#'                 the same quantity as \code{se}; refits far from the others hardly move them. See section What the result 
#'                 measures for what a large difference between the two means.}
#'       \item{replicates}{Matrix of the blockmodels estimated in the refits that were used, with groups in the order of the 
#'                         original fit: a row per refit (named after its number) and a column per parameter, as in \code{vcov}.}
#'       \item{n.boot}{Number of networks simulated.}
#'       \item{n.used}{Number of refits used.}
#'       \item{left.out}{Number of refits left out, by reason: \code{error}, \code{not.converged} and \code{poor.match}.}
#'       \item{refits}{Data frame with a row per refit: what became of it (\code{status}: \code{"used"}, \code{"error"}, 
#'                     \code{"not converged"} or \code{"poor match"}); the correlation between its mixed-memberships and the 
#'                     drawn ones (\code{cor}: the lowest over the families of nodes; \code{NA} if the refit stopped with an error 
#'                     or no family has several groups); and whether the order of its groups that brings its blockmodel closest 
#'                     to that of the original fit, as probabilities of a tie, is the order found from the memberships 
#'                     (\code{block.agrees}; \code{NA} if the refit stopped with an error, or if the groups have more than 20000 orders).}
#'     }
#'     To have \code{vcov()} return the bootstrap matrix, put it in the fitted object: 
#'     \code{object$vcov_blockmodel <- result$vcov}. No other method uses the covariance matrix of the blockmodel: 
#'     \code{summary} reports the blockmodel without standard errors.
#'     
#' @section What the result measures:
#' The matrix estimates the sampling variability of the estimator of the blockmodel under the fitted model: how much the 
#' estimates change from one network to another when the networks are generated by the estimated coefficients. Group 
#' memberships are drawn and estimated anew in every refit, so it includes the uncertainty about the groups, which the matrix 
#' computed by \code{\link{mmsbm}} (\code{vcov_blockmodel}) leaves out by taking the groups instantiated in every dyad as known. 
#' It is the variability of the estimates of the observed network only as far as the estimator varies under the fitted 
#' model as it does under the model that generated the data, and section Validation shows that it need not.
#' 
#' It does not measure the bias of the estimates (see the Note in \code{\link{mmsbm}}): an interval of plus or minus 1.96 
#' bootstrap standard errors is centered at an estimate that is biased. The mean of the replicates must not be used to correct 
#' that bias. In seven of the nine designs of section Validation, twice the estimate minus the mean of the replicates was 
#' further from the true blockmodel than the estimate was (mean absolute bias over the entries of 0.02 to 0.90 by design, 
#' against 0.01 to 0.40 for the estimate). In the other two, with three groups and with overlapping groups, it was closer 
#' and still far (0.62 and 0.44, against 0.78 and 0.54).
#' 
#' The standard errors in \code{se} are standard deviations over the refits, and a few refits far from the others can decide 
#' them: a refit that ends in another solution of the algorithm, or a simulated network in which two groups have next to no 
#' ties, for which the estimate of their entry is a large negative number. Such refits are part of how the estimator behaves 
#' under the fitted model, and are kept; \code{replicates} shows them. But a run of 50 refits holds such a refit in some 
#' calls and not in others, and \code{se} is several times larger in the calls that hold one. In one simulated unipartite 
#' network of 300 nodes, one refit of 20 ended in another solution, and the standard error of one entry was 2.60 where its 
#' robust counterpart was 0.02. \code{se.robust} is given for this reason, and the function warns, naming the parameters, 
#' when \code{se} is more than three times \code{se.robust} for some parameter. In the simulations of section Validation 
#' that was the case in 33 of 150 data sets with binomial ties, in 7 of 100 of the second bipartite design, in 1 of the 
#' 49 with three groups, and in none of the other six designs. A large difference between \code{se} and \code{se.robust} 
#' means that the replicates are not close to normally distributed (a few of them are far from the rest), that \code{se} 
#' depends on which refits the seed happened to draw, and that an interval of plus or minus 1.96 times either figure has no 
#' claim to cover 95 percent of anything. A small difference does not mean that either is right: see section Validation. 
#' With few refits the two also differ by chance: for normally distributed replicates, the standard deviation is more than 
#' three times the robust scale in 7 percent of samples of 4 values and in 0.8 percent of samples of 10, against 0.03 percent 
#' of samples of 20 (200000 samples each). These rates are per parameter: a call warns when any of its parameters is over the 
#' threshold, and so more often. When fewer than 20 refits were used, the warning adds that the difference can be chance.
#' 
#' The function returns nothing for the other parameters. In earlier simulations of the same procedure (unipartite networks of 
#' 50 nodes, 108 data sets), bootstrap standard errors were no better than \code{vcov_dyad} for a dyadic coefficient, and 
#' twice too large for monadic intercepts.
#' 
#' @section Validation:
#' The bootstrap standard errors are not calibrated. The function was run on networks simulated from known coefficients in 
#' nine designs, with 40 refits per data set. All models have two groups in each family of nodes unless noted, one monadic and 
#' one dyadic predictor, and memberships concentrated in one group unless noted. All were fitted with \code{svi = FALSE} to a 
#' tolerance tighter than the default (\code{conv_tol = 1e-4} with \code{vi_iter = 5000} in unipartite networks, 
#' \code{conv_tol = 1e-5} with \code{vi_iter = 20000} in bipartite ones). For each design, the three ratios are the mean over 
#' data sets of \code{se}, of \code{se.robust} and of the standard errors in \code{vcov_blockmodel}, each divided by the standard 
#' deviation of the estimates across data sets, which is 1 for a correct standard error (geometric mean over the entries of 
#' the blockmodel; for the first two, the range over entries in brackets). The three shares are those of the data sets in 
#' which the estimate plus or minus 1.96 standard errors contained the mean of the estimates, in the same order; they are 95 
#' percent for a correct standard error of a normally distributed estimate.
#' \itemize{
#'   \item Unipartite network of 50 nodes; blockmodel (log-odds of a tie) of 2.5 and 0.5 within the groups and -3 between them 
#'         (120 data sets): 0.99 (0.82 to 1.19), 0.95 (0.78 to 1.14) and 0.62; 94, 92 and 75 percent.
#'   \item Another unipartite network of 50 nodes with the monadic coefficients of the first design, other draws of the 
#'         predictors, a dyadic coefficient of -1 where the first design has 0.5, and a blockmodel of 1 and 2 within the groups 
#'         and -1 and -2 between them (120 data sets): 1.34 (1.25 to 1.51), 1.31 (1.23 to 1.45) and 0.79; 98, 98 and 88 percent.
#'   \item Undirected unipartite network of 50 nodes; 2 and 0.5 within the groups and -2.5 between them (100 data sets): 
#'         1.21 (1.05 to 1.44), 1.13 (0.97 to 1.32) and 0.66; 98, 96 and 81 percent.
#'   \item Unipartite network of 40 nodes with binomial ties of 8 trials; 1.5 and 0 within the groups and -2 between them 
#'         (150 data sets): 1.61 (1.34 to 1.82), 1.13 (0.88 to 1.52) and 0.72; 99, 96 and 88 percent.
#'   \item Unipartite network of 40 nodes observed in four periods, with two hidden Markov states that have monadic slopes of 
#'         opposite sign, and the blockmodel of the first design (100 data sets): 0.97 (0.86 to 1.14), 0.94 (0.83 to 1.10) and 
#'         0.64; 94, 93 and 80 percent.
#'   \item Unipartite network of 50 nodes with overlapping groups: mixed memberships, and a blockmodel of 1.5 and 0 within the 
#'         groups and -1.5 between them (100 data sets): 0.68 (0.62 to 0.80), 0.65 (0.61 to 0.76) and 0.55; 81, 79 and 73 percent. 
#'         Bootstrap standard errors were too small here, by a third. No refit was left out and no warning was given.
#'   \item Unipartite network of 60 nodes with three groups (60 data sets): the function stopped in 11 data sets, in which more 
#'         than half of the refits were left out, and warned in 48 of the other 49. In these 49 data sets, 37 percent 
#'         of the refits were left out (27 percent had not converged after 5000 iterations, and 10 percent had a poor match), 
#'         and the figures were 1.12 (0.82 to 1.44), 0.95 (0.77 to 1.19) and 0.45; 94, 91 and 68 percent. They describe 
#'         the data sets and the refits that were kept.
#'   \item Bipartite network of 40 senders and 30 receivers, with the blockmodel of the first design (100 data sets): 
#'         1.43 (1.24 to 1.56), 1.31 (1.13 to 1.44) and 0.57; 97, 96 and 75 percent.
#'   \item Bipartite network of 50 senders and 40 receivers, with the blockmodel of the second design (100 data sets): 
#'         1.63 (1.49 to 1.78), 1.28 (1.16 to 1.40) and 0.39; 92, 89 and 57 percent.
#' }
#' The ratios of \code{se} have Monte Carlo standard errors of 0.03 to 0.13, and those of \code{se.robust} of 0.03 to 0.11. 
#' All these figures were measured before the seeds of the refits took their present layout. Five designs were run again on 
#' the same data sets with the function as it is (the first two, overlapping groups, binomial ties, and 80 of the 100 data 
#' sets of the second bipartite design): the ratio of \code{se} was 0.99, 1.36, 0.67, 1.64 and 1.63, at most 0.03 from the 
#' figures above. Counts of single refits and of warnings depend on the seeds of the refits, and differed: with overlapping 
#' groups one refit of 4000 was left out, still without a warning, and with binomial ties \code{se} was more than three times 
#' \code{se.robust} in 31 of the 150 data sets where it had been in 33 (15 of them the same data sets). Read together:
#' \itemize{
#'   \item \code{se} was between 0.68 and 1.63 times the standard deviation of the estimates, and \code{se.robust} between 0.65 
#'         and 1.31 times. Both can be too small as well as too large, and nothing in the result tells which. 
#'   \item \code{se.robust} was 2 to 30 percent smaller than \code{se} in every design. It was the closer of the two to the 
#'         standard deviation of the estimates in six designs, and \code{se} in three (the first, the one with four periods and 
#'         the one with overlapping groups). Over the nine designs the ratio was on average 0.30 away from 1 for \code{se} and 
#'         0.18 away for \code{se.robust}. Neither is calibrated.
#'   \item The standard errors of \code{vcov_blockmodel} were too small in all nine designs (0.39 to 0.79), by 0.40 on average. 
#'         They were nonetheless closer to the standard deviation of the estimates than \code{se} in three designs: the second 
#'         (0.79 against 1.34), the one with binomial ties (0.72 against 1.61) and, by 0.02, the second bipartite design (0.39 
#'         against 1.63, which are 0.61 and 0.63 away from 1). In the first bipartite design the two were equally far (0.57 and 
#'         1.43). They were closer than \code{se.robust} in the second design only.
#'   \item An average ratio above 1 does not make intervals conservative. In the second bipartite design \code{se} was 1.63 
#'         times the standard deviation of the estimates on average, and intervals contained the mean of the estimates in 92 
#'         percent of the data sets (89 percent with \code{se.robust}): the standard error varies greatly from one data set to 
#'         another, between 0.46 and 3.07 times that standard deviation (5th and 95th percentiles over data sets and entries).
#'   \item Intervals contained the true values less often than the mean of the estimates wherever the estimates are biased: 
#'         with \code{se}, in 85 percent of the data sets in the first design, 54 percent with three groups and 7 percent with 
#'         overlapping groups (\code{vcov_blockmodel}: 67, 21 and 5 percent).
#' }
#' The cause of the miscalibration was identified in four of the unipartite designs (the first, the second, binomial ties and 
#' overlapping groups; 300 data sets each). The networks of the bootstrap are drawn from the fitted monadic coefficients, 
#' which are biased (see the Note in \code{\link{mmsbm}}), so the spread among the refits is that of the estimator in a world 
#' other than the one that generated the data. When only the monadic coefficients of the true model were replaced by the 
#' averages of their estimates, the standard deviation of the estimates of the blockmodel was 1.02, 1.42, 1.40 and 0.71 times 
#' what it was under the true model in these four designs, where \code{se} was 0.99, 1.34, 1.61 and 0.68 times that standard 
#' deviation. The agreement in the first design is thus what that design happens to give, and not evidence for the method. 
#' Drawing the mixed-memberships given the observed network, as \code{\link{simulate.mmsbm}} does, was tried in five of the 
#' designs (60 to 150 data sets) and is not calibrated either: its ratio was closer to 1 in three of them (0.93 in the second 
#' design, 1.24 with binomial ties and 1.16 in the second bipartite design), but 0.72 in the first design and 0.66 with 
#' overlapping groups.
#' 
#' In the eight designs with two groups, between none and 1.1 percent of the refits were left out, and one data set (of the 
#' second bipartite design) gave the warning about refits left out. The order of the groups that brings the blockmodel of 
#' a refit closest to that of the fit was the order found from the memberships in at least 99.7 percent of the refits that 
#' were used in seven designs, in 96 percent in the second bipartite design, and in 65 percent with three groups. 
#' 
#' The function has not been validated for fits with \code{svi = TRUE}, the default \code{conv_tol} and \code{vi_iter}, 
#' models with missing values, more than three groups, bipartite models with more than two groups in a family of nodes, a 
#' number of refits other than 40, or networks larger than these. In the one bipartite network that was tried with three groups 
#' of receivers (40 senders and 30 receivers, \code{vi_iter = 2000}, 20 refits), the function stopped: 12 refits had not 
#' converged. On two simulated unipartite networks of 300 nodes with the coefficients of the first design (20 refits each), 
#' \code{se} was 1.2 to 2.2 times the standard deviation of the estimates over 40 data sets of that size.
#' 
#' @section Cost:
#' The function estimates the model \code{n.boot} times. In the nine designs above, 40 refits took between 31 and 214 times as 
#' long as the original call with its standard errors (medians of 3 to 298 seconds on one core): refits take 
#' longer than the original fit when they converge slowly, or run to \code{vi_iter} without converging. With a 
#' \code{future::plan()} of two workers, 40 refits of a unipartite network of 50 nodes took about 5 seconds instead of 
#' about 9 (three data sets, each timed three times: 4.7 to 5.6 seconds against 8.5 to 9.1); more workers were not timed. 
#' If the refits are normally distributed, the standard error of a bootstrap standard error is its value divided by the 
#' square root of twice their number: 10 percent with 50 refits, 5 percent with 200.
#'
#' @seealso \code{\link{vcov.mmsbm}}, \code{\link{simulate.mmsbm}}.
#' 
#' @author Santiago Olivella (olivella@@unc.edu), Adeline Lo (aylo@@wisc.edu), Tyler Pratt (tyler.pratt@@yale.edu), Kosuke Imai (imai@@harvard.edu)
#' 
#' @examples 
#' library(NetMix)
#' ## Load datasets
#' data("lazega_dyadic")
#' data("lazega_monadic")
#' ## Estimate model with 2 groups
#' lazega_mmsbm <- mmsbm(SocializeWith ~ Coworkers,
#'                       ~  School + Practice + Status,
#'                       senderID = "Lawyer1",
#'                       receiverID = "Lawyer2",
#'                       nodeID = "Lawyer",
#'                       data.dyad = lazega_dyadic,
#'                       data.monad = lazega_monadic,
#'                       n.blocks = 2,
#'                       mmsbm.control = list(seed = 123, 
#'                                            svi = FALSE,
#'                                            conv_tol = 1e-2,
#'                                            se_sim = 2))
#' 
#' ## Bootstrap standard errors of the blockmodel. Four refits keep the
#' ## example short, and are far too few: use 50 or more.
#' lazega_boot <- bootBlockmodel(lazega_mmsbm, n.boot = 4, seed = 1)
#' lazega_boot$se
#' ## Their robust counterparts
#' lazega_boot$se.robust
#' ## What became of every refit
#' lazega_boot$refits
#' ## Standard errors that take the groups of every dyad as known
#' matrix(sqrt(diag(vcov(lazega_mmsbm, "BlockModel"))), 2)
#' 
#' ## Have vcov() return the bootstrap matrix
#' lazega_mmsbm$vcov_blockmodel <- lazega_boot$vcov
#' vcov(lazega_mmsbm, "BlockModel")
#' 

bootBlockmodel <- function(object,
                           n.boot = 50,
                           seed = NULL,
                           verbose = FALSE)
{
  if(!inherits(object, "mmsbm")){
    stop("'object' must be a model estimated by mmsbm().")
  }
  if(!(is.numeric(n.boot) && (length(n.boot) == 1L) && is.finite(n.boot) && (n.boot >= 2) && (n.boot <= 1e6) &&
       (n.boot %% 1 == 0))){
    stop("'n.boot' must be a whole number of refits, at least two and at most one million.")
  }
  if(!(isTRUE(verbose) || isFALSE(verbose))){
    stop("'verbose' must be TRUE or FALSE.")
  }
  if(is.null(object$forms$mmsbm.control)){
    stop("The fitted object does not hold the controls of its call, which the refits need: it was estimated with an ",
         "earlier version of the package. Estimate the model again with this version.")
  }
  if("fixed_mm" %in% object$forms$start.values){
    stop("The model was estimated with the mixed-memberships of some nodes held fixed (control fixed_mm). The fitted object ",
         "does not record which nodes these are, so networks cannot be simulated from the model, nor the model estimated ",
         "again on them.")
  }
  if(is.null(object$forms$trialsID) && !all(object$Y %in% c(0, 1))){
    stop("The edge values of the model are not all zero or one, and the model was estimated without numbers of trials ",
         "(trialsID). Every edge of a network simulated from such a model is zero or one, which varies more than a value ",
         "in between does, so the refits would not describe the estimates of the model. If the edge values are shares of ",
         "successes, estimate the model on the numbers of successes, with the numbers of trials in trialsID.")
  }
  fams <- seq_len(.nfam(object))
  rf <- .rfam(object)
  ## The model is estimated again from its design matrices, to which mmsbm() adds an intercept
  no_intercept <- function(form)attr(stats::terms(form), "intercept") == 0L
  if(no_intercept(.dyadform(object)) || any(vapply(fams, function(f)no_intercept(.famform(object, f)), TRUE))){
    stop("The model has a formula without an intercept (as in ~ 0 + x or y ~ z - 1), and cannot be estimated again ",
         "from what the fitted object holds.")
  }
  if(!isTRUE(as.logical(object$converged))){
    stop("The model did not converge, so its estimates are not those that the algorithm would settle on, and its refits, ",
         "which stop after the same number of iterations, would be left out for the same reason. Estimate the model until ",
         "it converges (a larger vi_iter; svi = FALSE for small networks) before bootstrapping it.")
  }
  if(!is.null(seed)){
    set.seed(seed)
  }
  n.boot <- as.integer(n.boot)

  ## What networks are drawn from, and what the model is estimated again with
  dyad <- .predDyad(object)
  monad <- lapply(fams, function(f).predMonad(object, f))
  setup <- .simSetup(object, dyad, monad, .dyadNodes(object, dyad, monad[c(1L, rf)]))
  spec <- .refitSpec(object, dyad, monad)

  ## Every refit has a seed for its network and another for its estimation, drawn before the
  ## first refit: the result does not depend on the order, or on the process, in which the
  ## refits run. Each of them reseeds the generator; reseeding it afterwards makes what follows
  ## the call independent of how they were run. The seed for that is drawn first, and those of
  ## the refits one refit after another, so that neither the state in which the generator is
  ## left nor the seeds of the first refits depend on how many refits there are: the first
  ## refits of a longer run are the refits of a shorter one.
  seed_after <- sample.int(.Machine$integer.max, 1L)
  seeds <- t(vapply(seq_len(n.boot), function(b)sample.int(.Machine$integer.max, 2L), integer(2L)))
  refits <- .runJobs(n.boot, .bootJob(setup, spec, seeds, object$BlockModel, verbose), TRUE,
                     "refits of the bootstrap", "future::plan(future::sequential) does so without trying")
  set.seed(seed_after)

  status <- vapply(refits, function(x)x$status, "")
  used <- status == "used"
  left_out <- c(error = sum(status == "error"),
                not.converged = sum(status == "not converged"),
                poor.match = sum(status == "poor match"))
  left_msg <- paste0(n.boot - sum(used), " of the ", n.boot, " refits were left out (", left_out[["error"]],
                     " stopped with an error, ", left_out[["not.converged"]], " did not converge, ", left_out[["poor.match"]],
                     " had groups that could not be matched to those of the model)")
  if(sum(used) < max(2, n.boot / 2)){
    first_error <- if(left_out[["error"]] > 0) refits[[which(status == "error")[1]]]$message
    stop(left_msg, ". With so many left out, the refits that remain describe a selected part of the networks that the ",
         "model generates, and no standard errors are returned. ",
         if(left_out[["poor.match"]] >= max(left_out)){
           paste("Groups cannot be matched when the estimated mixed-memberships of the nodes of a family hardly differ,",
                 "or when the refits do not recover the groups that the networks were generated with.")
         } else if(left_out[["not.converged"]] >= max(left_out)){
           "Refits use the controls of the model: a larger vi_iter in the original call may let them converge."
         } else {
           paste0("The first error was: ", .firstLine(first_error))
         }, call. = FALSE)
  }
  if(sum(used) < 0.9 * n.boot){
    warning(left_msg, ". The standard errors describe the ", sum(used), " refits that remain, and understate the ",
            "variability of the estimates if the refits that were left out differ from them.", call. = FALSE)
  }

  pars <- .blockPars(object$BlockModel, object$forms$directed)
  replicates <- do.call(rbind, lapply(refits[used], function(x)x$block))
  dimnames(replicates) <- list(which(used), names(pars))
  vc <- stats::cov(replicates)
  sds <- sqrt(diag(vc))
  ## A scale that a few refits far from the others do not move: 1.4826 times the median
  ## absolute deviation from the median, which estimates the standard deviation of normally
  ## distributed replicates
  mads <- apply(replicates, 2, stats::mad)
  far <- which(sds > 3 * mads)
  if(length(far) > 0L){
    warning("The bootstrap standard error (se) is more than three times the robust one (se.robust) for ",
            length(far), " of the ", length(pars), " parameters of the blockmodel: ", paste(names(far), collapse = ", "),
            ". Such a standard error is decided by the few refits that are farthest from the others, and can be several ",
            "times smaller or larger with another seed or number of refits. Look at 'replicates', and compare 'se' with ",
            "'se.robust'.",
            ## (with few values, the two scales differ this much by chance alone)
            if(sum(used) < 20L) paste0(" With ", sum(used), " refits the two can also differ this much by chance: use more refits."),
            call. = FALSE)
  }
  ## Values per parameter, in a matrix shaped and named as the blockmodel
  as_block <- function(values){
    res <- object$BlockModel
    if(object$forms$directed){
      res[] <- values
    } else {
      ## One parameter for the two pairs that two groups form
      res[lower.tri(res, TRUE)] <- values
      res[upper.tri(res)] <- t(res)[upper.tri(res)]
    }
    res
  }
  list(vcov = vc,
       se = as_block(sds),
       se.robust = as_block(mads),
       replicates = replicates,
       n.boot = n.boot,
       n.used = sum(used),
       left.out = left_out,
       refits = data.frame(status = status,
                           cor = vapply(refits, function(x)x$cor, 0.0),
                           block.agrees = vapply(refits, function(x)x$agrees, NA)))
}

## Parameters of a blockmodel (groups of senders along rows) as a named vector, in the order
## and with the names of the rows of `vcov_blockmodel`: in column-major order, and for
## undirected networks only the elements on and below the main diagonal
.blockPars <- function(block, directed){
  par_names <- outer(rownames(block), colnames(block), paste, sep = ":")
  keep <- if(directed) rep(TRUE, length(block)) else c(lower.tri(block, TRUE))
  pars <- c(block)[keep]
  names(pars) <- c(par_names)[keep]
  pars
}

## Arguments of a call to mmsbm() that estimates the model of a fitted object again on other
## edge values: `data.dyad$y` and the seed are set by .refitModel(). `dyad` and `monad` are the
## results of .predDyad() and of .predMonad() for each family of nodes.
## The fitted object holds the model frames, in which the terms of the formulas are already
## evaluated (a column named "log(x)", say), and not the data: the model is therefore rebuilt
## from its design matrices, whose columns become predictors with names of their own. These
## are the predictors as they were before mmsbm() standardized them, in the order of the
## coefficients, so that the call standardizes them again to the same values. Rows are those
## of the model frames, in their order: observations with missing values are already left out
## or marked by indicators that are columns of the design matrices, and nothing is left for
## either method for missing data to do. Controls are those of the original call, with the
## priors as the model used them, given by position to the predictors as they are named here.
.refitSpec <- function(object, dyad, monad){
  n_fam <- .nfam(object)
  ctrl <- object$forms$mmsbm.control
  ctrl$hessian <- FALSE
  ctrl$verbose <- FALSE
  ctrl$missing <- "indicator method"
  design <- function(X, prefix){
    if(!identical(colnames(X)[1], "(Intercept)")){
      stop("The model cannot be estimated again from its design matrices: the first coefficient of a formula is not an intercept.")
    }
    dat <- as.data.frame(X[, -1L, drop = FALSE])
    names(dat) <- sprintf("%s%d", prefix, seq_along(dat))
    rownames(dat) <- NULL
    list(data = dat,
         rhs = if(length(dat) > 0L) paste(names(dat), collapse = " + ") else "1")
  }
  ## (the formulas need nothing but the columns of the data built here)
  as_formula <- function(lhs, rhs){
    stats::as.formula(paste(lhs, "~", rhs), env = baseenv())
  }

  des_dyad <- design(dyad$X, "z")
  data_dyad <- data.frame(y = as.vector(object$Y), stringsAsFactors = FALSE)
  data_dyad$sid <- object$dyadic.data[["(sid)"]]
  data_dyad$rid <- object$dyadic.data[["(rid)"]]
  data_dyad$tid <- object$dyadic.data[["(tid)"]]
  if(!is.null(object$forms$trialsID)){
    data_dyad$trials <- object$dyadic.data[["(trialid)"]]
  }
  data_dyad <- cbind(data_dyad, des_dyad$data)
  if(length(des_dyad$data) > 0L){
    for(nm in c("mu_gamma", "var_gamma")){
      ctrl[[nm]] <- as.vector(ctrl[[nm]])
      names(ctrl[[nm]]) <- names(des_dyad$data)
    }
  } else {
    ctrl[c("mu_gamma", "var_gamma")] <- NULL
  }

  des_monad <- lapply(monad, function(m)design(m$X, "x"))
  data_monad <- lapply(seq_len(n_fam), function(f){
    dat <- data.frame(nid = seq_len(nrow(monad[[f]]$data)))
    dat$nid <- monad[[f]]$data[["(nid)"]]
    dat$tid <- monad[[f]]$data[["(tid)"]]
    cbind(dat, des_monad[[f]]$data)
  })
  for(nm in c("mu_beta", "var_beta")){
    for(f in seq_len(n_fam)){
      rownames(ctrl[[nm]][[f]]) <- c("(Intercept)", names(des_monad[[f]]$data))
    }
  }
  form_monad <- lapply(des_monad, function(x)as_formula("", x$rhs))

  args <- list(formula.dyad = as_formula("y", des_dyad$rhs),
               formula.monad = if(n_fam == 1L) form_monad[[1]] else form_monad,
               senderID = "sid",
               receiverID = "rid",
               nodeID = if(n_fam == 1L) "nid" else rep(list("nid"), n_fam),
               timeID = "tid",
               data.dyad = data_dyad,
               data.monad = if(n_fam == 1L) data_monad[[1]] else data_monad,
               n.blocks = object$forms$n.blocks,
               n.hmmstates = nrow(object$Kappa),
               directed = object$forms$directed,
               bipartite = isTRUE(object$bipartite),
               mmsbm.control = ctrl)
  if(!is.null(object$forms$trialsID)){
    args$trialsID <- "trials"
  }
  args
}

## The model of `spec` (a result of .refitSpec()) estimated on the edge values `y`, from `seed`
.refitModel <- function(spec, y, seed){
  spec$data.dyad$y <- y
  spec$mmsbm.control$seed <- seed
  suppressMessages(suppressWarnings(do.call(mmsbm, spec)))
}

## Order of the groups of a refit that matches them to the groups behind the memberships
## `drawn`, given its estimated memberships `mm` (both with groups along rows and the same
## nodes along columns): the order that maximizes the correlation between the two sets of
## memberships over nodes and groups. All orders give the vectors of memberships the same
## means and variances, so it is the order with the largest sum of products, an assignment
## problem. Returns the order (`perm[k]` is the group of the refit matched to group k) and the
## correlation, which is NA when all memberships of either set are equal.
.matchGroups <- function(mm, drawn){
  perm <- as.integer(clue::solve_LSAP(drawn %*% t(mm), maximum = TRUE))
  list(perm = perm,
       cor = suppressWarnings(stats::cor(c(mm[perm, , drop = FALSE]), c(drawn))))
}

## Function of the number of a refit that carries it out: draws a network from the model
## (`setup`, a result of .simSetup()), estimates the model on it (`spec`, a result of
## .refitSpec()), matches the groups of the refit to those of the model and returns its
## blockmodel in their order, as a vector of parameters. `seeds` holds, for every refit, the
## seed of its network and that of its estimation; `target` is the blockmodel of the model.
## The function is built here, and not in bootBlockmodel(), so that what a worker of a
## parallel plan is sent with it does not include the fitted object.
.bootJob <- function(setup, spec, seeds, target, verbose){
  n_blocks <- unlist(setup$n_blocks)
  rf <- length(n_blocks)
  directed <- spec$directed
  min_cor <- 0.5
  one_refit <- function(b){
    res <- list(status = "error", cor = NA_real_, agrees = NA, block = NULL, message = NULL)
    set.seed(seeds[b, 1L])
    net <- .simDraw(setup, counts = FALSE)
    fit <- .refitModel(spec, net$Y, seeds[b, 2L])
    match <- lapply(seq_along(n_blocks), function(f){
      if(n_blocks[f] == 1L){
        return(list(perm = 1L, cor = NA_real_))
      }
      .matchGroups(.fam(fit, "MixedMembership", f), net$MixedMembership[[f]])
    })
    perm <- lapply(match, function(x)x$perm)[c(1L, rf)]
    cors <- vapply(match, function(x)x$cor, 0.0)[n_blocks > 1L]
    res$cor <- if(length(cors) > 0L) min(cors) else NA_real_
    ## The blockmodel plays no part in the match; whether it would have ordered the groups in
    ## the same way is reported (every order is tried: not with many groups)
    n_orders <- if(rf == 1L) factorial(n_blocks[1]) else prod(factorial(n_blocks))
    if(n_orders <= 20000){
      closest <- .alignBlocks(plogis(fit$BlockModel), plogis(target), joint = rf == 1L)$perm
      res$agrees <- identical(as.integer(closest[[1]]), perm[[1]]) && identical(as.integer(closest[[2]]), perm[[2]])
    }
    res$block <- unname(.blockPars(fit$BlockModel[perm[[1]], perm[[2]], drop = FALSE], directed))
    res$status <- if(!isTRUE(as.logical(fit$converged))){
      "not converged"
    } else if((length(cors) > 0L) && !isTRUE(min(cors) >= min_cor)){
      "poor match"
    } else {
      "used"
    }
    res
  }
  function(b){
    ## An error at any step (the draw of the network, the estimation or the match of the groups)
    ## leaves this refit out, and not the others
    res <- tryCatch(one_refit(b), error = function(e){
      list(status = "error", cor = NA_real_, agrees = NA, block = NULL, message = conditionMessage(e))
    })
    if(verbose){
      cat("Refit ", b, " of ", nrow(seeds), ": ", res$status,
          if(!is.na(res$cor)) paste0(" (correlation of memberships ", format(round(res$cor, 2), nsmall = 2), ")"),
          "\n", sep = "")
    }
    res
  }
}
