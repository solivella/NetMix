#' Compute difference of monadic coefficients across blocks
#'
#' The function computes, for a given monadic predictor name, the pair-wise
#' differences in coefficients associated with that predictor across blocks,
#' along with their approximate standard errors.
#'
#' @param model An object of class \code{mmsbm}, a result of a call to \code{mmsbm}
#'              with \code{hessian = TRUE}.
#' @param .var Character string with exact name of predictor. Must match
#'             one of the monadic predictor names reported by the \code{summary()}
#'             function (i.e. a row name of the matrix of monadic coefficients).
#' @param family For bipartite networks: equal to \code{1} for family 1 (senders),
#'               or equal to \code{2} for family 2 (receivers). Defaults to \code{1}.
#' @param hmm.state For dynamic models: integer value indicating the HMM state
#'                  used for selecting the coefficient matrix. Defaults to \code{1}.
#'
#' @return Matrix with one row per pair of groups (of the chosen family of nodes, for bipartite networks), and columns 
#'         for the difference between the coefficients of the predictor in the two groups, its standard error, the
#'         corresponding z statistic, and its two-sided p-value.
#'
#' @note Standard errors are computed from the variance-covariance matrix of the monadic coefficients, and share its 
#'       limitations: see the Note in \code{\link{mmsbm}}. When \code{\link{mmsbm}} could not compute that matrix for the 
#'       family of nodes (it is filled with \code{NA}, and a warning said so when the model was estimated), the function 
#'       stops with an error.
#'       
#' @author Santiago Olivella, Adeline Lo, Tyler Pratt, Kosuke Imai
#'
#' @examples
#' library(NetMix)
#' ## Load datasets
#' data("lazega_dyadic")
#' data("lazega_monadic")
#' ## Estimate model with 2 groups. se_sim, the number of draws behind
#' ## the standard errors of the blockmodel and of dyadic coefficients,
#' ## which coef_delta() does not use, is kept small to save time
#' lazega_mmsbm <- mmsbm(SocializeWith ~ Coworkers,
#'                       ~  Age,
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
#' ## Is the coefficient of age the same in both groups?
#' coef_delta(lazega_mmsbm, "Age")
#'
#' ## Bipartite network: donations from business elites (senders)
#' ## to presidential campaigns (receivers), with the party of each
#' ## campaign as a predictor of its group memberships
#' data("elite_bipartite")
#' campaigns <- data.frame(Campaign = c("Clinton", "Dodd", "Giuliani",
#'                                      "McCain", "Obama", "Romney"),
#'                         Republican = c(0, 0, 1, 1, 0, 1))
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
#'                                           se_sim = 2))
#'
#' ## Coefficient of party in the two groups of campaigns (family 2)
#' coef_delta(elite_mmsbm, "Republican", family = 2)
#'

coef_delta <- function(model, .var, family = 1, hmm.state = 1){
  coefs <- .fam(model, "MonadCoef", family)
  vc <- .fam(model, "vcov_monad", family)
  if(is.null(vc)){
    stop("Standard errors of differences require a model estimated with hessian = TRUE.")
  }
  .needVcovMonad(model, vc, family, "Standard errors of differences require")
  if(!((length(.var) == 1L) && (.var %in% rownames(coefs)))){
    stop("'.var' must be one of the monadic predictors: ", paste(rownames(coefs), collapse = ", "), ".")
  }
  n_pred <- nrow(coefs)
  n_blk <- ncol(coefs)
  if(n_blk < 2L){
    stop("Differences between groups need at least two latent groups; this family of nodes has one.")
  }
  if(!((length(hmm.state) == 1L) && (hmm.state %in% seq_len(dim(coefs)[3])))){
    stop("'hmm.state' must be a single value in 1:", dim(coefs)[3], ".")
  }
  ## The covariance matrix follows the order of the array of coefficients:
  ## predictors within groups within HMM states
  vc_idx <- match(.var, rownames(coefs)) + (seq_len(n_blk) - 1L) * n_pred + (hmm.state - 1L) * n_pred * n_blk
  vc_sub <- vc[vc_idx, vc_idx, drop = FALSE]
  est <- coefs[.var, , hmm.state]
  compare_idx <- which(lower.tri(vc_sub), arr.ind = TRUE)
  diffs <- est[compare_idx[, 1]] - est[compare_idx[, 2]]
  se_diffs <- sqrt(diag(vc_sub)[compare_idx[, 1]] + diag(vc_sub)[compare_idx[, 2]] - 2 * vc_sub[compare_idx])
  res <- cbind(diffs, se_diffs, diffs / se_diffs,
               stats::pnorm(abs(diffs / se_diffs), lower.tail = FALSE) * 2)
  dimnames(res) <- list(paste("Group", compare_idx[, 1], "vs. Group", compare_idx[, 2]),
                        c("Est. Difference", "Std. Error", "z value", "Pr(>|z|)"))
  return(res)
}
