#' Dynamic mixed-membership stochastic blockmodel with covariates
#'
#' The function estimates a dynamic mixed-membership stochastic
#' blockmodel that incorporates covariates. Networks can be unipartite or bipartite, and can be
#' observed once or over several time periods.
#'
#' Every node has a mixed-membership vector over latent groups, which depends on the node's
#' monadic predictors (\code{formula.monad}). In every dyad, sender and receiver each instantiate one of their
#' groups, and the probability of an edge depends on that pair of groups (the blockmodel) and on the dyadic
#' predictors (\code{formula.dyad}). When \code{n.hmmstates > 1}, the coefficients of the monadic predictors
#' depend on the state of a hidden Markov chain that runs over the time periods. The model is estimated by
#' collapsed variational inference.
#'
#' @param formula.dyad A \code{formula} object. The variable in \code{data.dyad} that contains
#'     binary edges should be used as a LHS, and any dyadic predictors
#'     can be included on the RHS (when no dyadic covariates are available, use \code{y ~ 1}).
#'     Same syntax as a \code{glm} formula. When \code{trialsID} is given, the LHS is the number of
#'     successes out of the corresponding number of trials.
#' @param formula.monad An optional \code{formula} object. LHS is ignored. RHS contains
#'     names of nodal attributes found in \code{data.monad}. When \code{bipartite=TRUE}, a list of
#'     two such formulas (for senders and receivers, in that order); a single formula is used for both
#'     families of nodes.
#' @param senderID Character string. Quoted name of the variable in \code{data.dyad} identifying
#'     the sender node. For undirected networks, the variable simply contains name of first node
#'     in dyad. Cannot contain special character "`@`".
#' @param receiverID Character string. Quoted name of the variable in \code{data.dyad} identifying
#'     the receiver node. For undirected networks, the variable simply contains name of second node
#'     in dyad. Cannot contain special character "`@`".
#' @param nodeID Character string. Quoted name of the variable in \code{data.monad} identifying
#'     a node in either \code{data.dyad[,senderID]} or \code{data.dyad[,receiverID]}. If not \code{NULL},
#'     every node in \code{data.dyad[,senderID]} or \code{data.dyad[,receiverID]} must be present in
#'     \code{data.monad[,nodeID]}. Cannot contain special character "`@`". When \code{bipartite=TRUE},
#'     a list or vector with two such names, for senders and receivers (a single name is used for both).
#' @param timeID Character string. Quoted name of the variable in both \code{data.dyad} and
#'     \code{data.monad} indicating the time in which network (and corresponding nodal attributes)
#'     were observed. The variable typically holds integers; dates (class \code{Date}), character strings and
#'     factors are also accepted, but date-times (class \code{POSIXct}) are not. Time periods are taken in
#'     increasing order of this variable (in order of first appearance in \code{data.dyad}, for character
#'     strings and unordered factors). Cannot contain special character "`@`".
#'     Defaults to \code{NULL}: a single time period.
#' @param data.dyad Data frame. Sociomatrix in ``long'' (i.e. dyadic) format. Must contain at
#'    least three variables: the sender identifier (or identifier of the first node in an undirected network dyad),
#'    the receiver identifier (or identifier of the second node in an undirected network dyad), and the value
#'    of the edge between them. Edge values must lie between zero and one (inclusive) or, when
#'    \code{trialsID} is given, be whole numbers of successes.
#' @param data.monad Data frame. Nodal attributes. Must contain a node identifier matching the names of nodes
#'    used in the \code{data.dyad} data frame. When \code{bipartite=TRUE}, a list of two data frames, with the
#'    attributes of senders and of receivers (in that order); either can be \code{NULL} if the corresponding
#'    formula in \code{formula.monad} has no predictors.
#' @param n.blocks Integer value. How many latent groups should be used to estimate the model? When
#'    \code{bipartite=TRUE}, a vector with the number of groups of senders and of receivers (a single value
#'    is used for both).
#' @param n.hmmstates Integer value. How many hidden Markov states should be used in the HMM? Defaults
#'    to 1 (i.e. no HMM).
#' @param directed Boolean. Is the network directed? Defaults to \code{TRUE}. Bipartite networks are always
#'    treated as directed, from senders to receivers. For an undirected network, \code{data.dyad} must list
#'    every dyad once.
#' @param bipartite Boolean. Is the network bipartite, so that senders and receivers are two different sets
#'    of nodes, each with its own latent groups, nodal attributes and coefficients? Defaults to \code{FALSE}.
#' @param trialsID Optional character string. Quoted name of the variable in \code{data.dyad} with the number of
#'    (binomial) trials of each dyad (whole numbers, at least one). Defaults to \code{NULL}, a single trial per dyad.
#' @param mmsbm.control A named list of optional algorithm control parameters; elements with any other name are ignored,
#'     with a warning. For bipartite networks, parameters marked ``per family'' take either a single
#'     value or a list of two (senders first), and those marked ``list per family''
#'     take a list of two (\code{NULL} for a family without values).
#'     \describe{
#'        \item{seed}{Integer. Seed of the RNG, set with \code{set.seed} at the start of the call. By default, a seed is
#'                    drawn at random and returned in the fitted object, for reproducibility purposes.}
#'        \item{spectral}{Boolean. Type of initialization algorithm for mixed-membership vectors of unipartite networks when \code{init_gibbs=FALSE}.
#'                    If \code{TRUE} (default), use spectral clustering with degree correction; otherwise, use kmeans algorithm.}
#'        \item{init_gibbs}{Boolean. Should a collapsed Gibbs sampler of non-regression mmsbm be used to initialize
#'                    mixed-membership vectors of unipartite networks, instead of a spectral or simple kmeans initialization?
#'                    Defaults to \code{TRUE} if \code{n.hmmstates > 1}, and to \code{FALSE} otherwise.}
#'        \item{alpha}{Numeric positive value. Concentration parameter for collapsed Gibbs sampler to find initial
#'                     mixed-membership values when \code{init_gibbs=TRUE}. Defaults to 1.0.}
#'        \item{missing}{Means of handling missing data. One of "indicator method" (default) or "listwise deletion". Under the indicator method,
#'                       missing values of a predictor are set to zero (to a category \code{"0"}, if the predictor is a factor or a
#'                       character string), and an indicator named after the predictor, with suffix \code{_missing}, is added to the model.
#'                       The coefficients of these indicators have prior mean 0.0 and variance 1.0 unless \code{mu_beta}, \code{var_beta},
#'                       \code{mu_gamma} or \code{var_gamma} name them. Dyads without an edge value or an identifier are left out of the
#'                       model under either method.}
#'        \item{svi}{Boolean; should stochastic variational inference be used? If \code{TRUE}, the regression coefficients and the
#'                   blockmodel are updated, in every iteration, from a random batch of nodes (see \code{batch_size});
#'                   if \code{FALSE}, from all nodes. Defaults to \code{FALSE} for bipartite networks, and to
#'                   \code{TRUE} otherwise.}
#'        \item{vi_iter}{Maximum number of iterations of the variational algorithm. Defaults to 5e2.}
#'        \item{batch_size}{When \code{svi=TRUE}, proportion of nodes sampled in each local step: greater than zero and at most one.
#'                          Defaults to 0.05 when \code{svi=TRUE}, and to 1.0 otherwise. Per family.}
#'        \item{forget_rate}{When \code{svi=TRUE}, value between (0.5,1], controlling speed of decay of weight of prior
#'                            parameter values in global steps. Defaults to 0.75 when \code{svi=TRUE}, and to 0.0 otherwise.}
#'        \item{delay}{When \code{svi=TRUE}, non-negative value controlling weight of past iterations in global steps. Defaults to 1.0 when \code{svi=TRUE},
#'                     and ignored otherwise.}
#'        \item{opt_iter}{Number of maximum iterations of BFGS in global step. Defaults to 10e3.}
#'        \item{opt_restart}{Boolean. Should BFGS for the monadic and dyadic coefficients start, in every global step, from their initial values rather than
#'                           from their current values? Defaults to \code{FALSE}.}
#'        \item{phi_shuffle}{Boolean. Should the order in which the sender and receiver group indicators of a dyad are updated be chosen at random
#'                           (for each dyad and iteration), rather than updating the sender's first? Defaults to \code{FALSE}.}
#'        \item{threads}{Number of threads used in the estimation, if the package was compiled with OpenMP support. Defaults to 1.}
#'        \item{hessian}{Boolean indicating whether variance-covariance matrices of the regression coefficients and of the
#'                       blockmodel should be computed and returned. Defaults to \code{TRUE}.}
#'        \item{assortative}{Boolean indicating whether blockmodel should be assortative (i.e. stronger connections within groups) or disassortative
#'                           (i.e. stronger connections between groups). Defaults to \code{TRUE}.}
#'        \item{mu_block}{Numeric vector with two elements: prior mean of blockmodel's main diagonal elements, and
#'                    prior mean of blockmodel's offdiagonal elements. Defaults to \code{c(5.0, -5.0)} if \code{assortative=TRUE} (default)
#'                    and to \code{c(-5.0, 5.0)} otherwise. In bipartite networks, the main diagonal pairs the g-th group of senders with the
#'                    g-th group of receivers.}
#'        \item{var_block}{Numeric vector with two positive elements: prior variance of blockmodel's main diagonal elements, and
#'                    prior variance of blockmodel's offdiagonal elements. Defaults to \code{c(5.0, 5.0)}.}
#'        \item{mu_beta}{Either single numeric value, in which case the same prior mean is applied to the coefficients of all monadic predictors, or
#'                       an array that is \code{npredictors} by \code{n.blocks} by \code{n.hmmstates}, where \code{npredictors}
#'                       is the number of monadic predictors for which a prior mean is being set (prior means need not be set for all
#'                       predictors). The rows in the array must be named to identify which variables a prior mean is being set for
#'                       (as the rows of \code{MonadCoef} are named). Defaults to a common prior mean of 0.0 for all monadic coefficients. Per family.}
#'        \item{var_beta}{See \code{mu_beta}. Defaults to a common prior variance of 5.0 for the coefficients of the (standardized) monadic predictors. Per family.}
#'        \item{mu_gamma}{Either a single numeric value, in which case the same prior mean is applied to the coefficients of all dyadic predictors, or
#'                        a named vector of numeric values (with names corresponding to the name of the variable
#'                       for which a prior mean is being set). Defaults to a common prior mean of 0.0 for all dyadic coefficients.}
#'        \item{var_gamma}{See \code{mu_gamma}. Defaults to a common prior variance of 5.0 for the coefficients of the (standardized) dyadic predictors.}
#'        \item{eta}{Numeric positive value. Concentration hyper-parameter for HMM. Defaults to the number of time periods divided by
#'                   \code{n.hmmstates} when the model has several time periods and more than one hidden Markov state, and to 1.0 otherwise.}
#'        \item{se_sim}{Number of draws of the groups instantiated in every dyad over which the variance-covariance matrices of the
#'                      blockmodel and of the dyadic coefficients are averaged. Defaults to 10.}
#'        \item{dyad_vcov_samp}{Minimum number of dyads to sample in computation of variance-covariance of dyadic and blockmodel parameters;
#'                              ten percent of the observed dyads are used if that is a larger number. Defaults to 100.}
#'        \item{fixed_mm}{Optional character vector, with \code{"nodeID@timeID"} as elements, indicating which mixed-membership vectors
#'                        should remain constant at their initial values throughout estimation. When only one year is observed, elements should be
#'                         \code{"nodeID@1"}. Typically used with \code{mm_init_t}. List per family (also accepted as \code{fixed_mm1}
#'                         and \code{fixed_mm2}).}
#'        \item{mm_init_t}{Matrix, \code{n.blocks} by nodes across years. Optional initial values for mixed-membership vectors.
#'                           Initial values need not be provided for all nodes: columns are named in \code{nodeID@timeID} format
#'                           (\code{"nodeID@1"} when only one year is observed). A matrix without column names must have the columns
#'                           of the mixed-memberships that are returned, in the same order.
#'                           List per family (also accepted as \code{mm_init_t1} and \code{mm_init_t2}).}
#'        \item{kappa_init_t}{Matrix, \code{n.hmmstates} by number of years. Optional initial values for variational
#'                       parameters for state probabilities. Columns must follow the order of the time periods,
#'                       and sum to one.}
#'        \item{b_init_t}{Matrix, \code{n.blocks} by \code{n.blocks}. Optional initial values for blockmodel, with groups of receivers along
#'                        rows and groups of senders along columns (the transpose of the \code{BlockModel} that is returned); in bipartite
#'                        models, \code{n.blocks[2]} by \code{n.blocks[1]}. Values are log-odds of a tie at the means of the
#'                        dyadic predictors. Also accepted as \code{block_init_t}.}
#'        \item{b_init_mm}{Boolean. When \code{b_init_t} is not given, should the initial blockmodel be the one implied by the initial
#'                         mixed-memberships, rather than a draw from its prior? Defaults
#'                         to \code{TRUE} for bipartite networks, and to \code{FALSE} otherwise.}
#'        \item{beta_init}{Array, \code{predictors} (including the intercept) by \code{n.blocks} by \code{n.hmmstates}. Optional initial values
#'                         for monadic coefficients, on the scale of the standardized predictors. List per family (also accepted as \code{beta1_init}
#'                         and \code{beta2_init}).}
#'        \item{beta_init_ols}{Boolean. When \code{beta_init} is not given, should initial monadic coefficients be the least-squares coefficients of the
#'                             initial mixed-memberships on the (standardized) monadic predictors, rather than draws from their prior? Defaults to \code{TRUE}
#'                             for bipartite networks, and to \code{FALSE} otherwise.}
#'        \item{gamma_init}{Vector. Optional initial values for dyadic coefficients, one per dyadic predictor in the order of \code{DyadCoef},
#'                          on the scale of the standardized predictors: predictors are centered and, if they take more than two values,
#'                          divided by twice their standard deviation.}
#'        \item{permute}{Boolean. Should all permutations be tested to realign initial block models in dynamic, unipartite case? If \code{FALSE}, realignment is
#'                      done by graph matching instead. Defaults to \code{TRUE}.}
#'        \item{init_nstarts}{Vector of two integers. Bipartite networks observed over several time periods are initialized by fitting a static model to
#'                            each period, from this many random starts in the first period and in each of the later periods, respectively.
#'                            Defaults to \code{c(5, 5)}.}
#'        \item{init_svi}{Boolean. Should the period-specific fits (see \code{init_nstarts}) use stochastic variational inference? Defaults to \code{TRUE}.}
#'        \item{init_batch_size}{When \code{init_svi=TRUE}, proportion of nodes sampled in each local step of the period-specific fits.
#'                               Defaults to the value of \code{batch_size} used by the model (hence to 1.0 when \code{svi=FALSE}). Per family.}
#'        \item{init_vi_iter}{Maximum number of iterations of each of the period-specific fits. Defaults to 1e4.}
#'        \item{init_conv_tol}{Convergence tolerance of each of the period-specific fits. Defaults to 1e-2.}
#'        \item{init_parallel}{Boolean. Should the period-specific fits run in parallel? They do if a parallel \code{future::plan()}
#'                             with more than one worker has been set and packages \code{future} and \code{future.apply} are installed;
#'                             otherwise they run one after another. Defaults to \code{TRUE}.}
#'        \item{conv_tol}{Numeric value. Absolute tolerance for VI convergence: the algorithm stops when no regression coefficient or
#'                        element of the blockmodel changes by more than this between iterations. Defaults to 1e-3.}
#'        \item{verbose}{Boolean. Should extra information be printed as model iterates? Defaults to FALSE.}
#'        }
#'
#' @return Object of class \code{mmsbm}. List with named components (for bipartite networks, components marked with an asterisk are returned once for
#'     each family of nodes, with names ending in \code{1} for senders and in \code{2} for receivers; e.g. \code{MixedMembership1} and \code{MixedMembership2}):
#'     \describe{
#'       \item{MixedMembership*}{Matrix of variational posterior of mean of mixed-membership vectors. \code{n.blocks} by
#'                              \code{nodes}, with a column for every node in every time period in which it is observed, named \code{nodeID@timeID}.}
#'       \item{CountMatrix*}{Matrix, \code{nodes} by \code{n.blocks}, of the expected number of times each node instantiates each group.}
#'       \item{TotNodes*}{One-column matrix with the number of times each node (in each time period) is the sender or the receiver of a dyad.}
#'       \item{SenderPhi, ReceiverPhi}{Matrices of the probabilities with which the sender and the receiver of each dyad instantiate each
#'                         of their groups. A row per group and a column per dyad, in the order of \code{dyadic.data}.}
#'       \item{BlockModel}{\code{n.blocks} by \code{n.blocks} matrix of estimated tie log-odds between members
#'                         of corresponding latent groups. The blockmodel. Groups of senders along rows and groups of receivers
#'                         along columns; for bipartite networks, \code{n.blocks[1]} by \code{n.blocks[2]}.}
#'       \item{vcov_blockmodel}{If \code{hessian=TRUE}, variance-covariance matrix of parameters in blockmodel, ordered in column-major order
#'                         (for undirected networks, of the elements on and below its main diagonal).}
#'       \item{MonadCoef*}{Array of estimated coefficient values for monadic covariates. Has a row per predictor (the intercept first),
#'                        \code{n.blocks} columns, and \code{n.hmmstates} slices.}
#'       \item{vcov_monad*}{If \code{hessian=TRUE}, variance-covariance matrix of monadic coefficients, with rows and columns named
#'                         \code{State:Group:predictor}. Filled with \code{NA}, with a warning, if the Hessian it is computed
#'                         from is not positive definite.}
#'       \item{DyadCoef}{Vector of estimated coefficient values for dyadic covariates.}
#'       \item{vcov_dyad}{If \code{hessian=TRUE} and the model has dyadic covariates, variance-covariance matrix of dyadic coefficients.}
#'       \item{TransitionKernel}{Matrix of estimated HMM transition probabilities, from the state in the row to the state in the column.
#'                               A matrix of zeros when there is a single state or a single time period.}
#'       \item{Kappa}{Matrix of marginal probabilities of being in an HMM state at any given point in time.
#'                    \code{n.hmmstates} by years (or whatever time interval networks are observed at).}
#'       \item{n_states, n_blocks*}{Number of hidden Markov states and of latent groups.}
#'       \item{LowerBound}{Final value of the variational lower bound.}
#'       \item{LowerBound_full}{Vector of lower bound values across iterations (from the second one on).}
#'       \item{niter}{Number of VI iterations run, plus one.}
#'       \item{converged}{Convergence indicator; \code{FALSE} indicates failure to converge.}
#'       \item{NodeIndex}{Matrix with a row per dyad and two columns: the (zero-based) positions of its sender and of its receiver among the columns of
#'                        \code{MixedMembership} (of \code{MixedMembership1} and \code{MixedMembership2}, for bipartite networks).}
#'       \item{monadic.data, dyadic.data}{Model frames used during estimation (stripped of attributes). Node, sender, receiver and time
#'                                        identifiers are in columns \code{(nid)}, \code{(sid)}, \code{(rid)} and \code{(tid)} and,
#'                                        when \code{trialsID} is given, the numbers of trials in column \code{(trialid)}. For bipartite networks,
#'                                        \code{monadic.data} is a list of two model frames.}
#'       \item{Y}{Vector of edge values (numbers of successes, when \code{trialsID} is given).}
#'       \item{forms}{Values of selected formal arguments used by other methods. For bipartite networks, its elements
#'                    \code{formula.monad}, \code{predvars.monad} and \code{nodeID} are lists of two.}
#'       \item{seed}{The value of RNG seed used during estimation.}
#'       \item{call}{Original (unevaluated) function call.}
#'       \item{bipartite}{Was a bipartite model estimated?}
#'       \item{init}{For bipartite networks observed over several time periods (unless \code{mm_init_t} covers every node), a data frame
#'                   describing the period-specific fits used to initialize the model, with a row per time period (period, seed,
#'                   lower bound, number of iterations and convergence).}
#'       \item{control}{List of estimation settings used by \code{\link{vcov.mmsbm}}: \code{svi}, the prior means and variances
#'                      as used in estimation, and \code{fixed_mm}, the positions of the nodes whose
#'                      mixed-memberships were held fixed.}
#'     }
#'
#' @section Bipartite networks:
#' With \code{bipartite = TRUE}, the nodes identified by \code{senderID} are family 1 and those identified by
#' \code{receiverID} are family 2. Methods that work on one family of nodes at a time, such as \code{\link{head.mmsbm}} or
#' \code{\link{covFX}}, take an argument \code{family}.
#'
#' @author Santiago Olivella (olivella@@unc.edu), Adeline Lo (aylo@@wisc.edu), Tyler Pratt (tyler.pratt@@yale.edu), Kosuke Imai (imai@@harvard.edu)
#'
#' @examples
#' library(NetMix)
#' ## Load datasets
#' data("lazega_dyadic")
#' data("lazega_monadic")
#' ## Estimate model with 2 groups
#' ## `hessian=TRUE` also computes and stores variance-covariance
#' ## matrices of the estimates, which increases computation time.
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
#'                                            hessian = FALSE))
#'
#' ## Estimated blockmodel, as probabilities of a tie between groups
#' round(plogis(lazega_mmsbm$BlockModel), 2)
#'
#' ## Bipartite network: donations from business elites (senders)
#' ## to presidential campaigns (receivers)
#' data("elite_bipartite")
#' ## Party of each campaign, as a predictor of its group memberships
#' campaigns <- data.frame(Campaign = c("Clinton", "Dodd", "Giuliani",
#'                                      "McCain", "Obama", "Romney"),
#'                         Republican = c(0, 0, 1, 1, 0, 1))
#' ## Estimate model with 2 groups of elites and 2 groups of campaigns;
#' ## elites have no predictors, and need no monadic data
#' elite_mmsbm <- mmsbm(Donated ~ 1,
#'                      list(~ 1, ~ Republican),
#'                      senderID = "Elite",
#'                      receiverID = "Campaign",
#'                      nodeID = list(NULL, "Campaign"),
#'                      data.dyad = elite_bipartite,
#'                      data.monad = list(NULL, campaigns),
#'                      bipartite = TRUE,
#'                      n.blocks = c(2, 2),
#'                      mmsbm.control = list(seed = 123,
#'                                           hessian = FALSE))
#'
#' ## Components that describe nodes come once per family
#' names(elite_mmsbm)
#' ## Mixed-memberships of the campaigns (family 2)
#' round(elite_mmsbm$MixedMembership2, 2)
#' ## Mixed-memberships of the first four elites (family 1)
#' round(elite_mmsbm$MixedMembership1[, 1:4], 2)
#' ## Probabilities of a donation, by groups of elites (rows)
#' ## and of campaigns (columns)
#' round(plogis(elite_mmsbm$BlockModel), 2)
#'

mmsbm <- function(formula.dyad,
                  formula.monad=~1,
                  senderID, 
                  receiverID,
                  nodeID = NULL,
                  timeID = NULL,
                  data.dyad,
                  data.monad = NULL,
                  n.blocks,
                  n.hmmstates = 1,
                  directed = TRUE,
                  bipartite = FALSE,
                  trialsID = NULL,
                  mmsbm.control = list()){
  
  cl <- match.call(expand.dots = FALSE)
  
  ## The default monadic formula is created by this call. Left as it is, it would carry the
  ## environment of the call, with all the objects in it, wherever the fitted object goes
  if(missing(formula.monad)){
    environment(formula.monad) <- parent.frame()
  }
  
  ## Node families: a single one when every node can send and receive ties; senders (1)
  ## and receivers (2) in bipartite networks. Everything node-level is kept in lists
  ## with one element per family.
  if(!(isTRUE(bipartite) || isFALSE(bipartite))){
    stop("bipartite must be TRUE or FALSE.",
         if(is.list(bipartite)) paste(" A list was given: the arguments bipartite and trialsID come before",
                                      "mmsbm.control, so the list of controls must be passed by name (mmsbm.control = )."))
  }
  ## (a number computed in floating point, such as 0.1 * 3 * 10, can be a hair off a whole one)
  whole <- function(x){
    is.numeric(x) && (length(x) > 0L) && all(is.finite(x)) && all(round(x) >= 1) && all(abs(x - round(x)) < 1e-8)
  }
  if(!whole(n.blocks)){
    stop("n.blocks must be a whole number of groups, at least one", 
         if(bipartite) " (a single number, or one per family of nodes)", ".")
  }
  if(!(whole(n.hmmstates) && (length(n.hmmstates) == 1L))){
    stop("n.hmmstates must be a single whole number of hidden Markov states, at least one.")
  }
  if(is.double(n.blocks)) n.blocks <- round(n.blocks)
  if(is.double(n.hmmstates)) n.hmmstates <- round(n.hmmstates)
  n_fam <- if(bipartite) 2L else 1L
  fams <- seq_len(n_fam)
  rf <- n_fam                                             # family of receivers
  fam_of_role <- c(1L, rf)                                # family of a dyad's sender, receiver
  roles <- lapply(fams, function(f)which(fam_of_role == f)) # dyad roles filled by each family
  role_ID <- c(senderID, receiverID)
  
  if(is.data.frame(data.monad) && (n_fam > 1)){
    stop("data.monad must be a list with one data frame (or NULL) per family of nodes.")
  }
  if(!(length(n.blocks) %in% c(1L, n_fam))){
    stop("n.blocks must have one element, or one per family of nodes.")
  }
  formula.monad <- .perFamily(formula.monad, n_fam, "formula.monad")
  data.monad <- .perFamily(data.monad, n_fam, "data.monad")
  K <- rep_len(n.blocks, n_fam)
  if(bipartite && !directed){
    message("Bipartite networks are modeled as directed (senders to receivers); ignoring directed = FALSE.")
    directed <- TRUE
  }
  
  ## Form control list
  ctrl <- .mmsbmControl(mmsbm.control, K, n.hmmstates, directed, bipartite)
  set.seed(ctrl$seed)
  
  if(ctrl$verbose){
    cat("Pre-processing data...\n")
  }
  
  stopifnot(identical(class(formula.dyad), "formula"),
            is.data.frame(data.dyad))
  if(nrow(data.dyad) == 0L){
    stop("data.dyad has no rows.")
  }
  .checkVars(c(all.vars(formula.dyad[[length(formula.dyad)]]), senderID, receiverID, timeID, trialsID),
             data.dyad, "data.dyad")
  ## (the values of a time variable that holds a single period are not used)
  if(!is.null(timeID) && inherits(data.dyad[[timeID]], "POSIXt") && (length(unique(data.dyad[[timeID]])) > 1)){
    stop("timeID ('", timeID, "') holds date-times (class ", class(data.dyad[[timeID]])[1], "), which are not supported: ",
         "give the time periods as dates (as.Date()) or as numbers (as.numeric()), in data.dyad and in data.monad.")
  }
  if(!all(vapply(data.monad, is.null, TRUE)) && is.null(nodeID)){
    stop("nodeID must name the node identifier in data.monad.")
  }
  nodeID <- .perFamily(if(length(nodeID) > 1) as.list(nodeID) else nodeID, n_fam, "nodeID")
  for(f in fams){
    stopifnot(identical(class(formula.monad[[f]]), "formula"))
    if(!is.null(data.monad[[f]])){
      if(!is.data.frame(data.monad[[f]])){
        stop(.famLabel("data.monad", f, n_fam), " must be a data frame.")
      }
      if(is.null(nodeID[[f]])){
        stop("nodeID does not name the node identifier in ", .famLabel("data.monad", f, n_fam), ".")
      }
      if(nrow(data.monad[[f]]) == 0L){
        stop(.famLabel("data.monad", f, n_fam), " has no rows.")
      }
    }
    if(((length(formula.monad[[f]])>2) || (formula.monad[[f]][2] != "1()")) && is.null(data.monad[[f]])){
      stop("Monadic dataset not defined.")
    }
  }
  
  ## Add time variable if null or single period
  if(is.null(timeID) || (length(unique(data.dyad[[timeID]])) == 1)){
    timeID <- "tid"
    data.dyad[timeID] <- 1
    data.monad <- lapply(data.monad, function(d){
      if(!is.null(d)) {
        d[timeID] <- 1  
      }
      return(d)
    })
  }
  
  for(f in fams){
    if(!is.null(data.monad[[f]])){
      .checkVars(c(all.vars(formula.monad[[f]]), nodeID[[f]], timeID), data.monad[[f]],
                 .famLabel("data.monad", f, n_fam))
    }
  }
  
  ## Dyads without an edge value, a number of trials or an identifier are not in the model.
  ## Under the indicator method, those of them that also lack a value of a predictor are left
  ## out here, before the indicators of missing values are built: an indicator that marked only
  ## such dyads would take a single value among the dyads of the model. These are rows that
  ## listwise deletion drops at this point too. The other rows stay until model.frame(), as
  ## under listwise deletion, so that terms of the formula are evaluated on the same rows under
  ## either method, and data without missing predictors are passed on as they are.
  n_unobserved <- 0L
  pred_dyad <- all.vars(formula.dyad[[length(formula.dyad)]])
  pred_missing <- if(length(pred_dyad) > 0L) !stats::complete.cases(data.dyad[, pred_dyad, drop = FALSE]) else FALSE
  ## (data without missing values of a predictor have no such row, and are not looked at further)
  if(identical(ctrl$missing, "indicator method") && any(pred_missing)){
    ## (the edge value is the left-hand side as model.frame() evaluates it: it may use objects
    ## that are not columns of data.dyad, and may have a value where its variables have none)
    obs_form <- formula.dyad
    obs_form[[length(obs_form)]] <- 1
    obs_args <- list(formula = obs_form, data = data.dyad, na.action = stats::na.pass,
                     tid = as.name(timeID), sid = as.name(senderID), rid = as.name(receiverID))
    if(!is.null(trialsID)){
      obs_args$trialid <- as.name(trialsID)
    }
    ## (a left-hand side that cannot be evaluated while a predictor it uses has missing values,
    ## quantile() of it say, leaves all the rows in: the call then goes on as it would without
    ## this step, and an error of the left-hand side itself is raised where it was before)
    all_rows <- try(suppressWarnings(do.call(model.frame, obs_args)), silent = TRUE)
    unobserved <- if(inherits(all_rows, "try-error")) FALSE else pred_missing & !stats::complete.cases(all_rows)
    if(any(unobserved)){
      ## Rows are left out only if the left-hand side can be evaluated without them and gives
      ## the other dyads the values it gave them with all the rows. It may use objects outside
      ## the data: a table in which it looks the edges up must stay whole, while a vector with a
      ## value per dyad has to lose the same rows, for which it is taken into the data. The
      ## first is tried before the second, since an object with an entry per row of the data
      ## can be either. Otherwise (values held in a list, say) all the rows stay.
      values <- function(frame)unname(lapply(frame, as.vector))
      kept_values <- values(all_rows[!unobserved, , drop = FALSE])
      same_values <- function(dat){
        obs_args$data <- dat
        fewer_rows <- try(suppressWarnings(do.call(model.frame, obs_args)), silent = TRUE)
        !inherits(fewer_rows, "try-error") && identical(values(fewer_rows), kept_values)
      }
      observed <- data.dyad[!unobserved, , drop = FALSE]
      if(!same_values(observed)){
        observed <- NULL
        with_outside <- data.dyad
        if(length(formula.dyad) == 3L){
          for(v in setdiff(all.vars(formula.dyad[[2L]]), names(data.dyad))){
            outside <- get0(v, envir = if(is.environment(environment(formula.dyad))) environment(formula.dyad) else baseenv())
            if(is.atomic(outside) && !is.null(outside) && (nrow(data.dyad) > 1L) && (NROW(outside) == nrow(data.dyad))){
              with_outside[[v]] <- outside
            }
          }
        }
        if(ncol(with_outside) > ncol(data.dyad)){
          with_outside <- with_outside[!unobserved, , drop = FALSE]
          if(same_values(with_outside)){
            observed <- with_outside
          }
        }
      }
      if(!is.null(observed)){
        n_unobserved <- sum(unobserved)
        data.dyad <- observed
      }
    }
  }

  ## Address missing data 
  miss <- .missHandle(formula.dyad, data.dyad, ctrl$missing)
  miss_ind <- setdiff(names(miss$dat), names(data.dyad))   # indicators of missing values added here
  formula.dyad <- miss$form
  data.dyad <- miss$dat
  miss <- lapply(fams, function(f).missHandle(formula.monad[[f]], data.monad[[f]], ctrl$missing))
  formula.monad <- lapply(miss, function(x)x$form)
  data.monad <- lapply(miss, function(x)x$dat)
  if(identical(ctrl$missing, "listwise deletion")){
    ## Keep dyads whose nodes are still in the monadic data of their period
    d.keep <- lapply(unique(data.dyad[,timeID]), function(x){
      dd <- data.dyad[data.dyad[,timeID]==x,]
      keep <- rep(TRUE, nrow(dd))
      for(r in 1:2){
        dm <- data.monad[[fam_of_role[r]]]
        if(!is.null(dm)){
          keep <- keep & (dd[,role_ID[r]] %in% dm[dm[,timeID]==x, nodeID[[fam_of_role[r]]]])
        }
      }
      return(dd[keep,])
    })
    data.dyad <- do.call("rbind", d.keep)
  }
  
  ## Model frames. The number of trials enters the dyadic frame only if given
  mfd_args <- list(formula = formula.dyad,
                   data = data.dyad,
                   drop.unused.levels = TRUE,
                   tid = as.name(timeID),
                   sid = as.name(senderID),
                   rid = as.name(receiverID))
  if(!is.null(trialsID)){
    mfd_args$trialid <- as.name(trialsID)
  }
  mfd <- do.call(model.frame, mfd_args)
  if(nrow(mfd) < nrow(data.dyad) + n_unobserved){
    if(nrow(mfd) == 0L){
      stop("No dyad in data.dyad is free of missing values in the edge variable, the identifiers and the predictors.")
    }
    message(nrow(data.dyad) + n_unobserved - nrow(mfd), " of ", nrow(data.dyad) + n_unobserved, " dyads were left out of the model: they have missing values ",
            "in the edge variable", if(!is.null(trialsID)) ", the trials", ", an identifier or a term of formula.dyad that ",
            "cannot be computed for them.")
  }
  ## A categorical predictor with a single value has no contrasts: model.matrix() would stop
  pred_vars <- setdiff(names(mfd)[-1L], c("(tid)", "(sid)", "(rid)", "(trialid)"))
  one_level <- pred_vars[vapply(pred_vars, function(v){
    (is.factor(mfd[[v]]) || is.character(mfd[[v]])) && (length(unique(mfd[[v]])) < 2L)
  }, TRUE)]
  if(length(one_level) > 0){
    stop("Dyadic predictor", if(length(one_level) > 1) "s", " without variation: ", paste(one_level, collapse = ", "), 
         ". A predictor that takes a single value cannot be told from the blockmodel: remove it from formula.dyad.")
  }
  if(anyDuplicated(mfd[,c("(tid)","(sid)","(rid)")])){
    stop("timeID, senderID, and receiverID do not uniquely identify observations in data.dyad.")
  }
  if(!directed){
    ## Every row is one dyad: a pair of nodes listed in both orders is counted twice
    node_1 <- as.character(mfd[["(sid)"]])
    node_2 <- as.character(mfd[["(rid)"]])
    n_twice <- sum(duplicated(data.frame(pmin(node_1, node_2), pmax(node_1, node_2), mfd[["(tid)"]])))
    if(n_twice > 0){
      warning("directed = FALSE, but ", n_twice, " of the ", nrow(mfd), " rows of data.dyad repeat a dyad with its two nodes ",
              "exchanged. Every row is taken as a dyad of its own, so these dyads count twice, and standard errors are ",
              "too small: list each dyad of an undirected network once.", call. = FALSE)
    }
  }
  
  ## Time periods, in the order in which the Markov chain runs through them: increasing, unless
  ## they are labels without an order of their own (character strings, factors that are not
  ## ordered), which are taken in the order in which they first appear in the dyadic data
  ut <- .periodOrder(mfd[["(tid)"]])
  periods <- length(ut)
  if(periods > 1){
    ctrl$times <- periods
    if((n.hmmstates > 1) && is.null(mmsbm.control[["eta"]])){
      ctrl$eta <- periods/n.hmmstates 
    }
  }
  ## Controls of an initializer that this kind of model does not use
  refit_ctrl <- c("init_nstarts", "init_svi", "init_batch_size", "init_vi_iter", "init_conv_tol", "init_parallel")
  unused_ctrl <- intersect(names(mmsbm.control),
                           if(bipartite) c("spectral", "init_gibbs", "alpha", "permute", if(periods == 1) refit_ctrl) else refit_ctrl)
  if(length(unused_ctrl) > 0){
    warning("Ignoring controls that do not apply to ", 
            if(!bipartite) "one-mode networks" else if(periods == 1) "bipartite networks observed in a single time period" else "bipartite networks", 
            ": ", paste(unused_ctrl, collapse = ", "), ". ",
            "spectral, init_gibbs, alpha and permute set up the initial values of one-mode models; the controls that start ",
            "with init_ (other than init_gibbs), those of bipartite models observed over several time periods.", call. = FALSE)
  }
  if((periods == 1) && (n.hmmstates > 1)){
    warning("A single time period is observed, so the ", n.hmmstates, " hidden Markov states cannot be told apart: ",
            "they are given the same probability, and there are no transitions between periods to estimate. ",
            "Use n.hmmstates = 1 for a network observed once.", call. = FALSE)
  }
  dntid <- cbind(do.call(paste, c(mfd[c("(sid)","(tid)")], sep = "@")),
                 do.call(paste, c(mfd[c("(rid)","(tid)")], sep = "@")))
  colnames(dntid) <- c("(sid)","(rid)")
  for(f in fams){
    if(is.null(data.monad[[f]])){
      udnid <- unique(unlist(mfd[colnames(dntid)[roles[[f]]]]))
      data.monad[[f]] <- data.frame(nid = rep(udnid, periods))
      nodeID[[f]] <- "nid"
      data.monad[[f]][timeID] <- rep(ut, each = length(udnid))
    }
  }
  monad <- lapply(fams, function(f){
    .monadData(formula.monad[[f]], data.monad[[f]], timeID, nodeID[[f]], dntid[,roles[[f]]], ctrl$verbose,
               .famLabel("data.monad", f, n_fam))
  })
  mfm <- lapply(monad, function(x)x$mf)
  ntid <- lapply(monad, function(x)x$id)
  node_est <- lapply(fams, function(f){
    if(!is.null(ctrl$fixed_mm[[f]])){
      unknown <- setdiff(ctrl$fixed_mm[[f]], ntid[[f]])
      if(length(unknown) > 0){
        warning(.famLabel("fixed_mm", f, n_fam), " names ", length(unknown), " node", if(length(unknown) > 1) "s", 
                " that ", if(length(unknown) > 1) "are" else "is", " not in the model, and ", 
                if(length(unknown) > 1) "are" else "is", " ignored: ", 
                paste(utils::head(unknown, 5), collapse = ", "), if(length(unknown) > 5) ", ...", 
                ". Nodes are named \"nodeID@timeID\" (\"nodeID@1\" when a single time period is observed); e.g. \"", 
                ntid[[f]][1], "\".", call. = FALSE)
      }
      !(ntid[[f]] %in% ctrl$fixed_mm[[f]]) 
    } else{
      rep(1, length(ntid[[f]]))
    }
  })
  
  Y <- stats::model.response(mfd)
  if(!(is.numeric(Y) || is.logical(Y))){
    stop("The left-hand side of formula.dyad must be a numeric variable.")
  }
  if(is.null(trialsID)){
    if(any(Y < 0 | Y > 1)){
      stop("Edge values (the left-hand side of formula.dyad) must lie between zero and one. ",
           "To model numbers of successes, give the number of trials of every dyad in trialsID.")
    }
    trials <- rep(1, nrow(mfd))
    Y_prop <- Y
  } else {
    trials <- mfd[["(trialid)"]]
    if(!is.numeric(trials) || any(trials != round(trials)) || any(trials < 1)){
      stop("The numbers of trials in trialsID ('", trialsID, "') must be whole numbers, and at least one.")
    }
    if(any(Y != round(Y)) || any(Y < 0 | Y > trials)){
      stop("When trialsID is given, edge values (the left-hand side of formula.dyad) are numbers of successes: ",
           "they must be whole numbers between zero and the number of trials.")
    }
    Y_prop <- Y / trials
  }
  
  X <- lapply(mfm, .scaleVars)
  X_mean <- lapply(X, attr, "scaled:center")
  X_sd <- lapply(X, attr, "scaled:scale")
  
  Z <- .scaleVars(mfd, FALSE)
  Z_mean <- attr(Z, "scaled:center")
  Z_sd <- attr(Z, "scaled:scale")
  ## A term such as the logarithm of zero is not finite, and model.frame() keeps its dyad
  ## (the standardized values are examined: a scale beyond about 1e150 overflows in them)
  not_finite <- colnames(Z)[apply(Z, 2, function(z)!all(is.finite(z)))]
  if(length(not_finite) > 0){
    stop("Dyadic predictor", if(length(not_finite) > 1) "s", " with values that are not finite, or that cannot be standardized: ", 
         paste(not_finite, collapse = ", "), ". Check the terms of formula.dyad (the logarithm of zero, for example) and ",
         "the scale of the predictor.")
  }
  ## A dyadic predictor that takes a single value cannot be told from the blockmodel, which
  ## has an intercept for every pair of groups
  flat <- colnames(Z)[apply(Z, 2, function(z)all(z == z[1]))]
  if(length(flat) > 0){
    ## An indicator of missing values is not a term that the user wrote. It is zero on every
    ## dyad when the dyads it marks are not in the model (model.frame() dropped them above),
    ## and one on every dyad when the predictor has no value at all. Such a predictor is
    ## itself without variation, and reported, unless it enters through a term with another
    ## variable; then its indicator is.
    plain <- gsub("`", "", flat, fixed = TRUE)
    is_ind <- plain %in% miss_ind
    is_zero <- is_ind & (Z_mean[flat] == 0)
    flat_all <- flat[is_ind & !is_zero & !(sub("_missing$", "", plain) %in% plain[!is_ind])]
    flat_ind <- flat[is_zero]
    flat <- flat[!is_ind]
    flat_msg <- c(if(length(flat) > 0){
                    paste0("Dyadic predictor", if(length(flat) > 1) "s", " without variation: ", paste(flat, collapse = ", "), 
                           ". A predictor that takes a single value cannot be told from the blockmodel", 
                           if(ctrl$hessian) ", and standard errors cannot be computed: remove it from formula.dyad." 
                           else ": its coefficient is not an estimate. Remove it from formula.dyad.")
                  },
                  if(length(flat_ind) > 0){
                    paste0("Indicator", if(length(flat_ind) > 1) "s", " of missing values without variation: ", 
                           paste(flat_ind, collapse = ", "), ". The dyads with missing values of ", 
                           paste(sub("_missing$", "", gsub("`", "", flat_ind, fixed = TRUE)), collapse = ", "), 
                           " are not among those in the model, which leaves out the dyads it cannot use (those without an edge value or ",
                           "an identifier, or for which a term of formula.dyad cannot be computed), so the indicator that ", 
                           "missing = \"indicator method\" adds for them takes a single value", 
                           if(ctrl$hessian) ", and standard errors cannot be computed" else ": its coefficient is not an estimate", 
                           ". Remove those dyads from data.dyad, or use missing = \"listwise deletion\".")
                  },
                  if(length(flat_all) > 0){
                    paste0("Indicator", if(length(flat_all) > 1) "s", " of missing values without variation: ", 
                           paste(flat_all, collapse = ", "), ". No dyad in the model has a value of ", 
                           paste(sub("_missing$", "", gsub("`", "", flat_all, fixed = TRUE)), collapse = ", "), 
                           if(ctrl$hessian) ", and standard errors cannot be computed" else ": the coefficient is not an estimate", 
                           ". Remove ", if(length(flat_all) > 1) "them" else "it", " from formula.dyad.")
                  })
    if(ctrl$hessian && (length(flat_msg) > 0)){
      stop(paste(flat_msg, collapse = " "))
    }
    if(length(flat_msg) > 0){
      warning(paste(flat_msg, collapse = " "), call. = FALSE)
    }
  }
  
  ## Modify prior means and variances to match transformed model matrix
  ## (predictors without a value of their own get the default of the control)
  ## (the indicators of missing values keep the prior they have in 0.2.0.4: mean 0, variance 1)
  indicator_default <- c(mu_gamma = 0.0, var_gamma = 1.0, mu_beta = 0.0, var_beta = 1.0)
  for(nm in c("mu_gamma", "var_gamma")){
    ctrl[[nm]] <- .transf_muvar(ctrl[[nm]], ctrl$prior_default[[nm]], FALSE, Z, what = nm, default_missing = indicator_default[[nm]])
  }
  for(nm in c("mu_beta", "var_beta")){
    ctrl[[nm]] <- lapply(fams, function(f){
      .transf_muvar(ctrl[[nm]][[f]], ctrl$prior_default[[nm]], TRUE, X[[f]], K[f], n.hmmstates, .famLabel(nm, f, n_fam),
                    default_missing = indicator_default[[nm]])
    })
  }
  ## Initial dyadic coefficients given by the user are checked here, before the initial
  ## memberships are computed (which takes the fits of all periods in some models)
  if(!is.null(ctrl[["gamma_init"]])){
    ctrl$gamma_init <- .userGamma(ctrl$gamma_init, colnames(Z))
  }
  ## The blockmodel is handled with receiver blocks along rows, and transposed on return
  mu_block <- array(ctrl[["mu_block"]][2], c(K[rf], K[1]))
  diag(mu_block) <- ctrl[["mu_block"]][1]
  var_block <- array(ctrl[["var_block"]][2], c(K[rf], K[1]))
  diag(var_block) <- ctrl[["var_block"]][1]
  
  nt_id <- cbind(match(dntid[,1], ntid[[1]]) - 1, match(dntid[,2], ntid[[rf]]) - 1)
  t_id_d <- match(mfd[["(tid)"]], ut) - 1
  t_id_n <- lapply(mfm, function(x)match(x[["(tid)"]], ut) - 1)
  ## Nodes and dyads per period, in the order of the period indices above
  nodes_pp <- lapply(t_id_n, function(x)tabulate(x + 1, periods))
  dyads_pp <- tabulate(t_id_d + 1, periods)
  ## Nodes of each period, as zero-based positions: the batch sampler of stochastic VI
  ## uses them as they are
  node_id_period <- lapply(fams, function(f)split(seq_len(nrow(X[[f]])) - 1L, t_id_n[[f]]))
  
  ## Translate batch size to number of nodes
  batch_size <- lapply(fams, function(f){
    if(periods == 1){
      max(1, floor(ctrl$batch_size[[f]] * sum(nodes_pp[[f]])))
    } else {
      sapply(nodes_pp[[f]], function(x)max(1, floor(ctrl$batch_size[[f]] * x)))
    }
  })
  
  ## Create initial values
  if(ctrl$verbose){
    cat("Obtaining initial values...\n")
  }
  
  ##Initial HMM states
  if(is.null(ctrl[["kappa_init_t"]])){
    if((periods > 1) && (n.hmmstates > 1)){
      ## cbind() would keep the codes of a factor, not its levels
      tid <- mfd[,"(tid)"]
      td_id <- cbind(if(is.factor(tid)) as.character(tid) else tid,
                     paste(mfd[,"(sid)"],mfd[,"(rid)"], sep = "->"))
      dyad_time <- matrix(NA, periods, length(unique(td_id[,2])),
                          dimnames = list(ut,
                                          unique(td_id[,2])))
      dyad_time[td_id] <- Y_prop
      if(any(is.na(dyad_time))){
        dyad_time <- apply(dyad_time, 2, function(x){
          x[is.na(x)] <- rbinom(sum(is.na(x)), 1, mean(x, na.rm=TRUE))
          return(x)
        })
      }
      ## k-means needs more distinct periods than states; with fewer (e.g. two periods and
      ## two states), every distinct period starts in a state of its own
      period_key <- apply(dyad_time, 1, paste, collapse = " ")
      if(length(unique(period_key)) > n.hmmstates){
        state_init <- .clusterOrder(fitted(kmeans(x = dyad_time,
                                                  centers = n.hmmstates,
                                                  iter.max = 15,
                                                  nstart = 15), "classes"))
      } else {
        state_init <- match(period_key, unique(period_key))
      }
      kappa_internal <- model.matrix(~ factor(state_init, 1:n.hmmstates) - 1)
      kappa_internal <- .transf(kappa_internal)
      ctrl$kappa_init_t <- t(kappa_internal)
    } else {
      ## One state, or one period: every period starts in the first state (with several
      ## states and one period, .transf() makes the states equally likely)
      kappa_internal <- matrix(0, periods, n.hmmstates)
      kappa_internal[, 1] <- 1
      ctrl$kappa_init_t <- t(.transf(kappa_internal))
    }
  } else {
    if(!is.matrix(ctrl$kappa_init_t) || any(dim(ctrl$kappa_init_t) != c(n.hmmstates, periods))){
      stop("kappa_init_t must be a matrix with a row per hidden Markov state (", n.hmmstates, 
           ") and a column per time period (", periods, ").")
    }
    if(!isTRUE(all.equal(colSums(ctrl$kappa_init_t), rep(1.0, ncol(ctrl$kappa_init_t)), check.names = FALSE)) || any(ctrl$kappa_init_t < 0.0)){
      stop("Elements in kappa_init_t must be positive, and its columns must sum to one.")
    }
    ctrl$kappa_init_t <- t(.transf(t(ctrl$kappa_init_t)))
  } 
  
  ##Sociomatrix of each period: nodes of sender family along rows, of receiver family along columns
  by_period <- factor(mfd[, "(tid)"], levels = ut)
  dyads <- split.data.frame(dntid, by_period)
  edges <- split(Y_prop, by_period)
  soc_mats <- Map(function(dyad_mat, edge_vec){
    nodes <- lapply(fam_of_role, function(f)unique(c(dyad_mat[,roles[[f]]])))
    adj_mat <- matrix(NA,
                      length(nodes[[1]]),
                      length(nodes[[2]]),
                      dimnames = nodes)
    adj_mat[dyad_mat] <- edge_vec
    if(!directed){
      adj_mat[dyad_mat[,c(2,1)]] <- edge_vec
    }
    obs_prop <- mean(adj_mat, na.rm = TRUE)
    if(anyNA(adj_mat)){
      if(is.nan(obs_prop)){
        obs_prop <- 0.01
      }
      adj_mat[is.na(adj_mat)] <- rbinom(sum(is.na(adj_mat)), 1, obs_prop)
    }
    ## No self-ties when senders and receivers are the same nodes
    if(!bipartite){
      diag(adj_mat) <- 0
    }
    if(!directed){
      mat_ind <- which(upper.tri(adj_mat), arr.ind = TRUE)
      adj_mat[mat_ind[,c(2,1)]] <- adj_mat[upper.tri(adj_mat)]
    }
    return(adj_mat)
  }, dyads, edges)
  
  ## Static model of the i-th period from a given seed; initializes
  ## bipartite models observed over several periods. Its predictors are the columns of the full
  ## model's design matrices that vary within the period, and its priors those that the full
  ## model has for them (in its first hidden Markov state). Anything that the full model accepts
  ## is thus accepted here, e.g. a factor without some of its levels in a period.
  fit_period <- function(i, seed){
    period <- ut[i]
    in_dyad <- mfd[["(tid)"]] == period
    des_dyad <- .periodDesign(Z[in_dyad,,drop = FALSE], "z")
    des_monad <- lapply(fams, function(f){
      in_monad <- mfm[[f]][["(tid)"]] == period
      des <- .periodDesign(X[[f]][in_monad,,drop = FALSE], "x")
      des$data <- cbind(data.frame(nid = mfm[[f]][["(nid)"]][in_monad]), des$data)
      return(des)
    })
    ## The period fits start from a draw of the blockmodel from its prior, whatever `b_init_mm`
    ## is: the prior tells the main diagonal from the rest, which gives the blocks of every
    ## period the same labels; a blockmodel implied by each period's own initial partition does not.
    period_ctrl <- c(ctrl[c("mu_block", "var_block", "assortative", "opt_iter", "opt_restart",
                            "phi_shuffle", "beta_init_ols", "threads")],
                     .sviStep(mmsbm.control),
                     list(seed = seed,
                          b_init_mm = FALSE,
                          svi = ctrl$init_svi,
                          batch_size = ctrl$init_batch_size,
                          vi_iter = ctrl$init_vi_iter,
                          conv_tol = ctrl$init_conv_tol,
                          hessian = FALSE,
                          verbose = FALSE))
    for(nm in c("mu_beta", "var_beta")){
      period_ctrl[[nm]] <- lapply(fams, function(f){
        prior <- ctrl[[nm]][[f]][c("(Intercept)", des_monad[[f]]$cols),,1,drop = FALSE]
        rownames(prior) <- c("(Intercept)", names(des_monad[[f]]$data)[-1])
        return(prior)
      })
    }
    if(length(des_dyad$cols) > 0){
      for(nm in c("mu_gamma", "var_gamma")){
        period_ctrl[[nm]] <- as.vector(ctrl[[nm]][des_dyad$cols])
        names(period_ctrl[[nm]]) <- names(des_dyad$data)
      }
    }
    period_fit <- suppressWarnings(mmsbm(as.formula(paste("y ~", des_dyad$rhs)),
                                         lapply(des_monad, function(x)as.formula(paste("~", x$rhs))),
                                         senderID = "sid", receiverID = "rid", nodeID = rep(list("nid"), n_fam),
                                         data.dyad = cbind(data.frame(y = Y[in_dyad],
                                                                      sid = mfd[["(sid)"]][in_dyad],
                                                                      rid = mfd[["(rid)"]][in_dyad],
                                                                      trials = trials[in_dyad]),
                                                           des_dyad$data),
                                         data.monad = lapply(des_monad, function(x)x$data),
                                         n.blocks = K, n.hmmstates = 1, directed = directed,
                                         bipartite = bipartite, trialsID = if(!is.null(trialsID)) "trials",
                                         mmsbm.control = period_ctrl))
    ## Single-period fits label nodes as "node@1"
    mm <- lapply(fams, function(f){
      mm_f <- .fam(period_fit, "MixedMembership", f)
      colnames(mm_f) <- paste(sub("@[^@]*$", "", colnames(mm_f)), period, sep = "@")
      return(mm_f)
    })
    return(list(MixedMembership = mm,
                BlockModel = period_fit$BlockModel,
                LowerBound = period_fit$LowerBound,
                niter = period_fit$niter,
                converged = period_fit$converged,
                period = period))
  }
  
  ## Initialize mm: user-supplied values are used for the nodes they cover
  mm_user <- lapply(fams, function(f){
    .userMM(ctrl$mm_init_t[[f]], K[f], ntid[[f]], .famLabel("mm_init_t", f, n_fam))
  })
  mm_given <- vapply(fams, function(f){
    !is.null(mm_user[[f]]) && all(ntid[[f]] %in% colnames(mm_user[[f]]))
  }, TRUE)
  init_info <- NULL
  if(!all(mm_given)){
    mm_init_t <- .initPi(soc_mats,
                         dyads,
                         edges,
                         nodes_pp[[1]],
                         dyads_pp,
                         K, periods, directed, ctrl,
                         bipartite, fit_period)
    init_info <- attr(mm_init_t, "init")
    for(f in fams){
      if(mm_given[f]){
        mm_init_t[[f]] <- mm_user[[f]]
      } else if(!is.null(mm_user[[f]])) {
        ## Relabel blocks to agree with the supplied vectors before plugging them in
        known <- intersect(colnames(mm_user[[f]]), ntid[[f]])
        sum_mm <- mm_init_t[[f]][,known,drop = FALSE]
        loss.mat <- sum_mm %*% t(mm_user[[f]][,known,drop = FALSE])
        right.perm <- clue::solve_LSAP(t(loss.mat), TRUE)
        mm_init_t[[f]] <- mm_init_t[[f]][right.perm,,drop = FALSE]
        mm_init_t[[f]][,known] <- mm_user[[f]][,known]
      }
    }
  } else {
    mm_init_t <- mm_user
  }
  ## Initial values are matched to nodes by name
  mm_init_t <- lapply(fams, function(f)mm_init_t[[f]][,ntid[[f]],drop = FALSE])
  
  if(is.null(ctrl[["gamma_init"]])){
    if(ncol(Z) > 0){
      ctrl$gamma_init <- rnorm(length(ctrl$mu_gamma), ctrl$mu_gamma, sqrt(ctrl$var_gamma))
    } else {
      ctrl$gamma_init <- 0
    }
    names(ctrl$gamma_init) <- names(ctrl$mu_gamma)
  }
  if(ncol(Z) == 0)
    Z <- matrix(0, nrow = nrow(Z), ncol = 1)
  
  if(is.null(ctrl[["b_init_t"]])){
    ctrl$b_init_t <- if(ctrl$b_init_mm){
      .initBlock(Y, trials, nt_id, mm_init_t[c(1, rf)], directed)
    } else {
      array(rnorm(length(mu_block), mu_block, sqrt(var_block)), dim(mu_block))
    }
  } else if(!is.matrix(ctrl$b_init_t) || any(dim(ctrl$b_init_t) != dim(mu_block))){
    stop("b_init_t must be a matrix with a row per group of receivers (", K[rf], ") and a column per group of senders (",
         K[1], "): the transpose of the blockmodel that is returned.")
  }
  beta_init <- lapply(fams, function(f){
    if(is.null(ctrl$beta_init[[f]])){
      .initBeta(X[[f]], mm_init_t[[f]], ctrl$mu_beta[[f]], ctrl$var_beta[[f]], ctrl$beta_init_ols)
    } else {
      if(!identical(dim(ctrl$beta_init[[f]]), dim(ctrl$mu_beta[[f]]))){
        stop(.famLabel("beta_init", f, n_fam), " must be an array with a row per monadic predictor, intercept included (",
             ncol(X[[f]]), "), a column per group (", K[f], ") and a slice per hidden Markov state (", n.hmmstates, ").")
      }
      ctrl$beta_init[[f]]
    }
  })
  
  ## Estimate model
  if(ctrl$verbose){
    cat("Estimating model...\n");
  }
  X_t <- lapply(X, t)
  Z_t <- t(Z)
  fit <- mmsbm_fit(Z_t,
                   X_t,
                   Y,
                   trials,
                   t_id_d,
                   t_id_n,
                   nodes_pp,
                   nt_id,
                   node_id_period,
                   mu_block,
                   var_block,
                   ctrl$mu_beta,
                   ctrl$var_beta,
                   ctrl$mu_gamma,
                   ctrl$var_gamma,
                   mm_init_t,
                   ctrl$kappa_init_t,
                   ctrl$b_init_t,
                   beta_init,
                   ctrl$gamma_init,
                   c(ctrl[c("blocks", "states", "times", "directed", "opt_iter", "threads", "eta",
                            "forget_rate", "delay", "verbose", "vi_iter", "svi", "conv_tol",
                            "opt_restart", "phi_shuffle")],
                     list(batch_size = batch_size,
                          node_est = node_est)))
  if(!fit[["converged"]])
    warning(paste0("Model did not converge after ", fit[["niter"]] - 1, " iterations.",
                   if(ctrl$hessian) " Standard errors of a fit that did not converge should not be used.", "\n"))
  else if (ctrl$verbose){
    cat("done after", fit[["niter"]] - 1, "iterations.\n")
  }
  
  
  ##Return transposes 
  fit[["TransitionKernel"]] <- t(fit[["TransitionKernel"]])
  fit[["BlockModel"]] <- t(fit[["BlockModel"]])
  
  
  ## Rescale and name coefficients (those of the standardized predictors are kept for the
  ## computation of standard errors)
  theta_std <- list(block = fit[["BlockModel"]], dyad = c(fit[["DyadCoef"]])[seq_along(Z_sd)])
  fit[["DyadCoef"]] <- c(fit[["DyadCoef"]]) / Z_sd
  if(length(fit[["DyadCoef"]])){
    fit[["BlockModel"]] <- fit[["BlockModel"]] - c(Z_mean %*% fit[["DyadCoef"]])
    names(fit[["DyadCoef"]]) <- colnames(Z) 
  }
  beta_std <- fit[["MonadCoef"]]
  fit[["MonadCoef"]] <- lapply(fams, function(f){
    .transfBeta(fit[["MonadCoef"]][[f]], n.hmmstates, X_mean[[f]], X_sd[[f]], K[f], colnames(X[[f]]))
  })
  
  ## Add other names. Periods are named as they are in the names of nodes ("node@time")
  colnames(fit[["Kappa"]]) <- as.character(ut)
  block_names <- lapply(fams, function(f)paste(if(bipartite) paste(f, "Group") else "Group", 1:K[f]))
  dimnames(fit[["BlockModel"]]) <- block_names[fam_of_role]
  dimnames(fit[["TransitionKernel"]]) <- replicate(2,paste("State",1:n.hmmstates), simplify = FALSE)
  for(f in fams){
    colnames(fit[["MixedMembership"]][[f]]) <- ntid[[f]]
  }
  
  
  if(ctrl$hessian){
    if(ctrl$verbose){
      cat("Computing approximate vcov. matrices...\n")
    }
    ## Compute approximate standard errors
    ## for monadic coefficients of each family, from the expected number of times that its
    ## nodes instantiate each group over all dyads in which they take part, and the
    ## probabilities of the hidden Markov states: what the coefficients were fitted to
    .warnEmptyStates(fit[["Kappa"]])
    fit$vcov_monad <- lapply(fams, function(f){
      ## The design matrix and the priors are those of the standardized predictors, so the
      ## matrix is computed for their coefficients, and then expressed on the scale of the
      ## coefficients that are returned
      coefs <- beta_std[[f]]
      dimnames(coefs) <- dimnames(fit[["MonadCoef"]][[f]])
      vc <- .vcovBeta(fit[["CountMatrix"]][[f]], coefs, K[f],
                      n.hmmstates, fit[["TotNodes"]][[f]],
                      ctrl$mu_beta[[f]], ctrl$var_beta[[f]], fit[["Kappa"]], t_id_n[[f]], X_t[[f]],
                      paste0("the monadic coefficients", if(n_fam > 1L) paste(" of family", f)))
      .transfVcovBeta(vc, X_mean[[f]], X_sd[[f]], K[f], n.hmmstates)
    })
    
    ## and for blockmodel and dyadic coefficients, likewise
    dimnames(theta_std$block) <- dimnames(fit[["BlockModel"]])
    names(theta_std$dyad) <- names(fit[["DyadCoef"]])
    vcov_theta <- .vcovTheta(fit[["SenderPhi"]], fit[["ReceiverPhi"]],
                             theta_std$block, theta_std$dyad, Z, trials,
                             t(var_block), ctrl$var_gamma, directed,
                             ctrl$se_sim, ctrl$dyad_vcov_samp, Z_mean, Z_sd)
    fit$vcov_blockmodel <- vcov_theta$blockmodel
    fit$vcov_dyad <- vcov_theta$dyad
    
    if(ctrl$verbose){
      cat("done.\n")
    }
    
  }#end Hessian portion
  
  
  ## Node-level results are named after their family only if there are several
  fit <- .flattenFam(fit, c("MixedMembership", "CountMatrix", "TotNodes", "MonadCoef", "n_blocks", "vcov_monad"))
  one_or_all <- function(x){
    if(n_fam == 1L) x[[1]] else x
  }
  
  ## Variables of the formulas as they were evaluated: transformations that depend on the data
  ## (e.g. poly(), scale(), splines) with the constants computed from the data used here
  predvars <- function(mf){
    attr(stats::delete.response(terms(mf)), "predvars")
  }
  predvars.dyad <- predvars(mfd)
  predvars.monad <- lapply(mfm, predvars)
  
  ## Include used data 
  mfm <- lapply(mfm, function(x){
    attr(x, "terms") <- NULL
    return(x)
  })
  attr(mfd, "terms") <- NULL
  fit$monadic.data <- one_or_all(mfm)
  fit$dyadic.data <- mfd
  fit$Y <- Y
  
  ## Include node id's
  fit$NodeIndex <- nt_id
  
  ## Include a few formals needed by other methods. Formulas are stored as they were used:
  ## formula objects, with the indicators of missing values added to them
  fit$forms <- list(directed = directed,
                    senderID = senderID,
                    receiverID = receiverID,
                    timeID = timeID,
                    nodeID = one_or_all(nodeID),
                    t_id_d = t_id_d,
                    n.blocks = one_or_all(K),
                    hessian = ctrl$hessian,
                    formula.dyad = formula.dyad,
                    formula.monad = one_or_all(formula.monad),
                    predvars.dyad = predvars.dyad,
                    predvars.monad = one_or_all(predvars.monad))
  fit$forms$trialsID <- trialsID
  
  ## Include used seed
  fit$seed <- ctrl$seed
  
  fit$call <- cl
  
  fit$bipartite <- bipartite
  
  ## Period-by-period fits that produced the initial mixed-memberships, if any
  fit$init <- init_info
  
  ## What vcov() needs to know about the estimation besides the data and the estimates
  fit$control <- list(svi = isTRUE(as.logical(ctrl$svi)),
                      mu_beta = ctrl$mu_beta,
                      var_beta = ctrl$var_beta,
                      mu_gamma = ctrl$mu_gamma,
                      var_gamma = ctrl$var_gamma,
                      mu_block = ctrl$mu_block,
                      var_block = ctrl$var_block,
                      fixed_mm = lapply(node_est, function(x)which(!x)))
  
  ##Assign class for methods
  class(fit) <- "mmsbm"
  
  return(fit)
}


## Control list of mmsbm(): defaults, user values, and checks. Controls that can differ
## between families of nodes (`mu_beta`, `var_beta`, `batch_size`, `init_batch_size`,
## `mm_init_t`, `beta_init`, `fixed_mm`) are returned as lists with one element per family.
.mmsbmControl <- function(mmsbm.control, n.blocks, n.hmmstates, directed, bipartite){
  n_fam <- length(n.blocks)
  ctrl <- list(seed = sample(500, 1),
               svi = !bipartite,
               spectral = TRUE,
               init_gibbs = n.hmmstates > 1,
               threads = 1,
               alpha = 1.0,
               forget_rate = 0.75,
               delay = 1.0,
               batch_size = 0.05,
               missing="indicator method",
               vi_iter = 500,
               hessian = TRUE,
               se_sim = 10,
               dyad_vcov_samp = 100,
               opt_iter = 10e3,
               assortative = TRUE,
               mu_block = c(5.0, -5.0),
               var_block = c(5.0, 5.0),
               mu_beta = 0.0,
               mu_gamma = 0.0,
               var_beta = 5.0,
               var_gamma = 5.0,
               eta = 1.0,
               permute = TRUE,
               conv_tol = 1e-3,
               verbose = FALSE,
               opt_restart = FALSE,
               phi_shuffle = FALSE,
               beta_init_ols = bipartite,
               b_init_mm = bipartite,
               init_nstarts = c(5, 5),
               init_vi_iter = 1e4,
               init_conv_tol = 1e-2,
               init_svi = TRUE,
               init_parallel = TRUE)
  ## Priors of regression coefficients can be set for some predictors only; the others get these
  prior_default <- ctrl[c("mu_beta", "var_beta", "mu_gamma", "var_gamma")]
  ## Controls without a default value
  optional <- c("init_batch_size", "fixed_mm", "mm_init_t", "kappa_init_t", "b_init_t", "beta_init", "gamma_init")
  
  ## Names used by earlier bipartite versions of the package: one for the blockmodel,
  ## one per family of nodes for node-level controls
  alias <- list(b_init_t = "block_init_t",
                mm_init_t = c("mm_init_t1", "mm_init_t2"),
                beta_init = c("beta1_init", "beta2_init"),
                fixed_mm = c("fixed_mm1", "fixed_mm2"))
  for(nm in names(alias)){
    old <- alias[[nm]]
    if(any(old %in% names(mmsbm.control))){
      per_family <- length(old) > 1
      if(nm %in% names(mmsbm.control)){
        stop("Control '", nm, "' is given more than once: also as '", 
             paste(intersect(old, names(mmsbm.control)), collapse = "', '"), "'.")
      }
      if(per_family && (n_fam == 1) && (old[2] %in% names(mmsbm.control))){
        stop("Control '", old[2], "' is for the receivers of a bipartite network, a family of nodes that the model does not have.")
      }
      mmsbm.control[[nm]] <- if(per_family){
        lapply(old[seq_len(n_fam)], function(x)mmsbm.control[[x]])
      } else {
        mmsbm.control[[old]]
      }
      mmsbm.control[old] <- NULL
    }
  }
  ## Anything else is ignored
  unknown <- setdiff(names(mmsbm.control), c(names(ctrl), optional, ""))
  if(length(unknown) > 0){
    warning("Ignoring elements of mmsbm.control that are not control parameters: ", paste(unknown, collapse = ", "), ".")
  }
  mmsbm.control[unknown] <- NULL
  ctrl[names(mmsbm.control)] <- mmsbm.control
  
  ## Model dimensions are not user controls
  ctrl$blocks <- n.blocks
  ctrl$states <- n.hmmstates
  ctrl$times <- 1
  ctrl$directed <- directed
  ctrl$prior_default <- prior_default
  
  if(((ctrl$assortative == FALSE) & (diff(ctrl$mu_block) < 0.0)) | ((ctrl$assortative == TRUE) & (diff(ctrl$mu_block) > 0.0))){
    if(!is.null(mmsbm.control[["mu_block"]])){
      warning("Value of mu_block is not consistent with assortative argument. Switching signs.")
    }
    ctrl$mu_block <- ctrl$mu_block * -1
  } 
  
  ## Perform control checks
  if(ctrl$svi){
    if((ctrl$forget_rate <= 0.5) | (ctrl$forget_rate > 1.0)){
      stop("For stochastic VI, forget_rate must be in (0.5,1].")
    }
    if(ctrl$delay < 0.0){
      stop("For stochastic VI, delay must be non-negative.")
    }
  } else {
    ## Batches are for stochastic VI: a size given without it would be dropped silently
    if(!is.null(mmsbm.control[["batch_size"]]) && !isTRUE(all(unlist(mmsbm.control[["batch_size"]]) == 1))){
      warning("Ignoring batch_size, which is used by stochastic variational inference only: svi is FALSE",
              if(is.null(mmsbm.control[["svi"]])) " (its default for bipartite networks)", 
              ", so every iteration uses all nodes. Set svi = TRUE to estimate the model on batches of nodes.")
    }
    ctrl$forget_rate <- 0.0
    ctrl$batch_size <- 1.0
  }
  if(is.null(ctrl$init_batch_size)){
    ctrl$init_batch_size <- ctrl$batch_size
  }
  
  ## Controls set per family: values that can be shared by all families, and
  ## values that describe the nodes or the predictors of one of them
  for(nm in c("batch_size", "init_batch_size")){
    if(!is.list(ctrl[[nm]]) && (length(ctrl[[nm]]) == n_fam)){
      ctrl[[nm]] <- as.list(ctrl[[nm]])
    }
  }
  for(nm in c("mu_beta", "var_beta", "batch_size", "init_batch_size")){
    ctrl[nm] <- list(.perFamily(ctrl[[nm]], n_fam, nm))
  }
  for(nm in c("mm_init_t", "beta_init", "fixed_mm")){
    ctrl[nm] <- list(.perFamily(ctrl[[nm]], n_fam, nm, recycle = FALSE))
  }
  ## `init_batch_size` is checked by the initializer that uses it
  .checkBatchSize(ctrl$batch_size, "batch_size")
  return(ctrl)
}

## Checks the proportions of nodes sampled in each local step of stochastic VI (list, one
## element per family of nodes; `what` is how they are called in messages)
.checkBatchSize <- function(sizes, what){
  n_fam <- length(sizes)
  for(f in seq_len(n_fam)){
    size <- sizes[[f]]
    valid <- is.numeric(size) && (length(size) == 1L) && !is.na(size) && (size > 0.0) && (size <= 1.0)
    if(!valid){
      stop(.famLabel(what, f, n_fam), " must be a single proportion of nodes, greater than zero and at most one.")
    }
  }
}

## Step sizes of stochastic VI among the user's controls, if they are valid for it. The
## period-specific fits that initialize dynamic bipartite models use them; these can be
## stochastic when the model is not, in which case the user's values have not been checked.
.sviStep <- function(mmsbm.control){
  valid <- function(x, in_range){
    is.numeric(x) && (length(x) == 1L) && isTRUE(in_range(x))
  }
  ok <- c(forget_rate = valid(mmsbm.control[["forget_rate"]], function(x)(x > 0.5) && (x <= 1.0)),
          delay = valid(mmsbm.control[["delay"]], function(x)x >= 0.0))
  mmsbm.control[names(ok)[ok]]
}

## Initial dyadic coefficients supplied by the user, checked against the dyadic predictors of
## the model (`preds`, the columns of the design matrix): one finite value per predictor, taken
## in their order. Values for predictors that are not in the model (an indicator of missing
## values that the model does not have, say) would be returned as coefficients without a name.
## Names are not needed. When they are exactly the predictors in another order, the values are
## put in the order of the model; any other names are left alone, as before (a logical
## predictor z is in the model as zTRUE, and a value named after z is still its value).
## A model without dyadic predictors uses no such value: it takes none (the DyadCoef of an
## earlier fit of it) or a single one.
.userGamma <- function(gamma, preds){
  n_pred <- length(preds)
  right_length <- if(n_pred > 0L) length(gamma) == n_pred else length(gamma) <= 1L
  if(!is.numeric(gamma) || !right_length){
    unknown <- setdiff(names(gamma), c(preds, ""))
    stop("gamma_init must be a numeric vector with one value per dyadic predictor (", n_pred,
         ")", if(n_pred > 0L) paste0(", in the order of DyadCoef (", paste(preds, collapse = ", "), ")"),
         "; it ", if(is.numeric(gamma)) paste("has", length(gamma)) else "is not numeric",
         if(length(unknown) > 0L) paste0(", and is named after predictors that are not in the model: ", paste(unknown, collapse = ", ")),
         ".")
  }
  if(n_pred == 0L){
    return(0)
  }
  if(!all(is.finite(gamma))){
    stop("gamma_init must not have missing or infinite values.")
  }
  if((n_pred > 1L) && !is.null(names(gamma)) && !anyDuplicated(names(gamma)) && setequal(names(gamma), preds)){
    gamma <- gamma[preds]
  }
  gamma
}

## Stops if any of the variables `vars` is not a column of the data frame `dat` (`what` is
## how the data are called in the message)
.checkVars <- function(vars, dat, what){
  unknown <- setdiff(vars, names(dat))
  if(length(unknown) > 0){
    stop("Variable", if(length(unknown) > 1) "s", " not found in ", what, ": ", paste(unknown, collapse = ", "), ".")
  }
}
