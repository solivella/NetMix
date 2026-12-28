#' Choose the number of latent groups based on out-of-sample predictive performance
#'
#' The function estimates one model for each candidate number of latent groups on a
#' training set of dyads, predicts the edges of a test set of dyads, and reports the number
#' of groups that yields the largest area under the ROC curve (AUC) in the test set.
#'
#' @param formula.dyad A \code{formula} object. See \code{\link{mmsbm}}.
#' @param formula.monad An optional \code{formula} object or, for bipartite networks, list of two \code{formula}s. See \code{\link{mmsbm}}.
#' @param bipartite Boolean. See \code{\link{mmsbm}}.
#' @param k1 Vector of positive integer values. How many latent groups for Family 1 (or whole network, if \code{bipartite = FALSE}) should be considered in the search? 
#'           A value of 1 is a model in which all nodes are in a single group. Defaults to  \code{c(2,3)}.
#' @param k2 Vector of positive integer values. How many latent groups for Family 2 should be considered in the search? Only required if \code{bipartite = TRUE},
#'           in which case every combination of values in \code{k1} and \code{k2} is considered.
#' @param senderID Character string. See \code{\link{mmsbm}}.
#' @param receiverID Character string. See \code{\link{mmsbm}}.
#' @param nodeID Character string or, for bipartite networks, list of two character strings. See \code{\link{mmsbm}}.
#' @param timeID Optional character string. See \code{\link{mmsbm}}.
#' @param train.data.dyad Data frame. Dyadic data used to train the model. See \code{data.dyad} in \code{\link{mmsbm}}.
#' @param test.data.dyad Data frame. Dyadic data used to test the fit of the model. Must include the observed edges,
#'                       and the same identifiers and predictors as \code{train.data.dyad}.
#' @param train.data.monad Data frame or, for bipartite networks, list of two data frames used to train the model. See \code{data.monad} in \code{\link{mmsbm}}.
#' @param test.data.monad Optional data frame or, for bipartite networks, list of two data frames (or \code{NULL}s). If given, the mixed-memberships
#'                        of the nodes in the test dyads are predicted from these monadic data; otherwise the test dyads must be formed by nodes
#'                        (and time periods) in the training data, and their estimated mixed-memberships are used. See \code{new.data.monad}
#'                        in \code{\link{predict.mmsbm}}.
#' @param n.hmmstates Integer value. See \code{\link{mmsbm}}.
#' @param directed Boolean. See \code{\link{mmsbm}}.
#' @param trialsID Optional character string. See \code{\link{mmsbm}}. If given, the AUC compares the successes and the
#'                 failures in the trials of the test dyads.
#' @param mmsbm.control A named list of optional algorithm control parameters. See \code{\link{mmsbm}}. Include a
#'                      \code{seed} for reproducible results.
#'
#' @return List with named components:
#'     \describe{
#'       \item{bestk}{Row of \code{k} with the best combination of numbers of groups: a data frame with one row and column 
#'                    \code{k1} (and \code{k2}, for bipartite networks).}
#'       \item{k}{Data frame of all the numbers of groups (or, for bipartite networks, combinations of \code{k1} and \code{k2}) searched.}
#'       \item{train_models}{List of \code{mmsbm} objects, one per row of \code{k}.}
#'       \item{pred_response}{List of vectors of predicted edge probabilities for the test dyads, one per row of \code{k}.}
#'       \item{model_auc}{Vector of AUC values in the test set, one per row of \code{k}.}
#'     }
#'
#' @details The AUC is the probability that a test dyad with an edge has a larger predicted probability than one 
#'          without (ties counting one half); for binomial outcomes, successes and failures are compared in the same way. 
#'          It is missing (\code{NA}) if the test dyads have only edges or only non-edges, or if no test dyad can be predicted. 
#'          Each candidate model is estimated once, with the same \code{mmsbm.control} (and so from the same \code{seed}, 
#'          if one is given); estimates, and with them the AUC, vary with the seed. \code{bestk} is the candidate with the largest AUC, 
#'          however small its margin: look at \code{model_auc}, and prefer the smaller model when candidates are within about 0.01 of 
#'          each other. In simulations with two groups in every family, the larger candidates often won by less than that in bipartite 
#'          networks, where an extra group of senders was chosen in about half of the data sets.
#'          The variational lower bound of the fitted models (\code{LowerBound}) is not used: it is not comparable across 
#'          numbers of groups (see \code{\link{mmsbm}}).
#'          
#' @author Kosuke Imai, Adeline Lo, Santiago Olivella, Tyler Pratt
#'
#' @examples
#' library(NetMix)
#' ## Load datasets
#' data("lazega_dyadic")
#' data("lazega_monadic")
#'
#' ## Hold out a fifth of the dyads
#' set.seed(123)
#' test <- sample(nrow(lazega_dyadic), nrow(lazega_dyadic) %/% 5)
#'
#' ## Compare models with 2 and 3 groups
#' lazega_k <- chooseK(SocializeWith ~ Coworkers,
#'                     ~  Age,
#'                     k1 = c(2, 3),
#'                     senderID = "Lawyer1",
#'                     receiverID = "Lawyer2",
#'                     nodeID = "Lawyer",
#'                     train.data.dyad = lazega_dyadic[-test, ],
#'                     test.data.dyad = lazega_dyadic[test, ],
#'                     train.data.monad = lazega_monadic,
#'                     mmsbm.control = list(seed = 123,
#'                                          svi = FALSE,
#'                                          conv_tol = 1e-2,
#'                                          hessian = FALSE))
#' lazega_k$bestk
#' lazega_k$model_auc
#'
#' ## Bipartite network: donations from business elites (senders)
#' ## to presidential campaigns (receivers)
#' data("elite_bipartite")
#' set.seed(123)
#' test <- sample(nrow(elite_bipartite), 30)
#'
#' ## Compare models with 1 and 2 groups of elites, and 2 groups of campaigns
#' elite_k <- chooseK(Donated ~ 1,
#'                    bipartite = TRUE,
#'                    k1 = c(1, 2),
#'                    k2 = 2,
#'                    senderID = "Elite",
#'                    receiverID = "Campaign",
#'                    train.data.dyad = elite_bipartite[-test, ],
#'                    test.data.dyad = elite_bipartite[test, ],
#'                    mmsbm.control = list(seed = 123,
#'                                         hessian = FALSE))
#' cbind(elite_k$k, auc = elite_k$model_auc)
#'

chooseK <- function(formula.dyad,
                    formula.monad = ~1,
                    bipartite = FALSE,
                    k1 = c(2,3),
                    k2 = NULL,
                    senderID,
                    receiverID,
                    nodeID = NULL,
                    timeID = NULL,
                    train.data.dyad,
                    test.data.dyad,
                    train.data.monad = NULL,
                    test.data.monad = NULL,
                    n.hmmstates = 1,
                    directed = TRUE,
                    trialsID = NULL,
                    mmsbm.control = list()){
  ## The default monadic formula is created by this call, and kept by the models that are
  ## returned: it is not to carry the environment of the call along with it
  if(missing(formula.monad)){
    environment(formula.monad) <- parent.frame()
  }
  ## Numbers of groups that mmsbm() accepts: a single group is one of them
  valid_k <- function(k){
    is.numeric(k) && (length(k) > 0L) && !anyNA(k) && all(k >= 1) && all(k %% 1 == 0)
  }
  if(!valid_k(k1)){
    stop("All values in k1 must be positive integers.")
  }
  if(bipartite){
    if(!valid_k(k2)){
      stop("Bipartite networks need both k1 and k2, with positive integers as values.")
    }
    ktry <- expand.grid(k1 = k1, k2 = k2)
  } else {
    ktry <- data.frame(k1 = k1)
  }

  ## Observed successes and failures in the test dyads
  test.data.dyad <- as.data.frame(test.data.dyad)
  successes <- eval(formula.dyad[[2]], test.data.dyad, environment(formula.dyad))
  trials <- if(is.null(trialsID)) 1 else test.data.dyad[[trialsID]]

  train_models <- pred <- vector("list", nrow(ktry))
  model_auc <- rep(NA, nrow(ktry))
  for(i in seq_len(nrow(ktry))){
    train_models[[i]] <- mmsbm(formula.dyad = formula.dyad, formula.monad = formula.monad,
                               senderID = senderID, receiverID = receiverID,
                               nodeID = nodeID, timeID = timeID,
                               data.dyad = train.data.dyad, data.monad = train.data.monad,
                               n.blocks = unlist(ktry[i, ]),
                               n.hmmstates = n.hmmstates, directed = directed,
                               bipartite = bipartite, trialsID = trialsID,
                               mmsbm.control = mmsbm.control)
    pred[[i]] <- predict(train_models[[i]],
                         new.data.dyad = test.data.dyad,
                         new.data.monad = test.data.monad,
                         type = "response")
    model_auc[i] <- .auc(pred[[i]], successes, trials - successes)
  }

  return(list(bestk = ktry[which.max(model_auc), , drop = FALSE], k = ktry, train_models = train_models,
              pred_response = pred, model_auc = model_auc))
}

## Area under the ROC curve: probability that a success has a larger predicted value than a
## failure, counting ties as one half. `successes` and `failures` are the numbers of each
## observed with every prediction (zero or one for binary outcomes).
.auc <- function(pred, successes, failures){
  ok <- !(is.na(pred) | is.na(successes) | is.na(failures))
  if((sum(successes[ok]) == 0) || (sum(failures[ok]) == 0)){
    return(NA_real_)
  }
  val <- match(pred[ok], sort(unique(pred[ok])))
  s_val <- c(rowsum(successes[ok], val))
  f_val <- c(rowsum(failures[ok], val))
  f_below <- cumsum(f_val) - f_val
  sum(s_val * (f_below + f_val / 2)) / (sum(s_val) * sum(f_val))
}
