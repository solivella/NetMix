#' Dyadic predictors in the Lazega friendship network (Lazega 2001)
#'
#' A dataset containing edges and dyad-level predictors in the network
#' of friendships among lawyers in a New England law firm. More 
#' details are available in Lazega (2001).
#'
#' @format A data frame with 5041 rows and 4 variables:
#' \describe{
#'   \item{Lawyer1, Lawyer2}{lawyer ID, corresponding to identifiers common
#'          to those in \code{lazega_monadic}; numeric}
#'   \item{SocializeWith}{value of edge in network; binary}
#'   \item{Coworkers}{are the corresponding lawyers in the same office? boolean}
#' }
#' @usage data(lazega_dyadic)
#' @source \url{https://github.com/Z-co/networkdata/blob/master/networkdata/data/lazega.rda}
#' @references Emmanuel Lazega, \emph{The Collegial Phenomenon: The Social Mechanisms of Cooperation Among Peers in a Corporate Law Partnership}, Oxford University Press (2001).
"lazega_dyadic"

#' Monadic predictors in the Lazega friendship network (Lazega 2001)
#'
#' A dataset containing vertex-level predictors in the network
#' of sought-after advice among lawyers in a New England law firm. More 
#' details are available in Lazega (2001).
#'
#' @format A data frame with 71 rows and 7 variables:
#' \describe{
#'   \item{Lawyer}{lawyer ID,corresponding to identifiers common
#'          to those in \code{lazega_dyadic}; numeric}
#'   \item{Age}{age, in years; numeric}
#'   \item{Gender}{1=man; 2=woman; factor}
#'   \item{School}{1=harvard, yale; 2=ucon; 3= other; factor}
#'   \item{Practice}{1=litigation; 2=corporate; factor}
#'   \item{Seniority}{time in the firm, in years; numeric}
#'   \item{Status}{1=partner; 2=associate; factor}
#' }
#' @usage data(lazega_monadic)
#' @source Emmanuel Lazega, \emph{The Collegial Phenomenon: The Social Mechanisms of Cooperation Among Peers in a Corporate Law Partnership}, Oxford University Press (2001).
#' @source \url{https://github.com/Z-co/networkdata/blob/master/networkdata/data/lazega.rda}
"lazega_monadic"

#' Bipartite network of U.S. business elites and their presidential campaign donations
#' 
#' A dataset containing edges of a network formed by U.S. presidential campaign donations made 
#' by 26 people who sat on two or more boards of economic policy-making groups. The data come from 
#' Domhoff 2016, via the \code{migraph} package, subset to only include presidential candidates during the 2008 election. 
#' 
#' The network is two-mode (bipartite). Its senders are the 26 members of the business elite and its 
#' receivers are the 6 presidential campaigns; an edge from an elite to a campaign is a donation. The data 
#' frame has one row for each of the 156 pairs of an elite and a campaign, 44 of which are donations, 
#' and no node-level or dyad-level predictors. To model it with \code{\link{mmsbm}}, use \code{bipartite = TRUE}, 
#' \code{senderID = "Elite"} and \code{receiverID = "Campaign"}.
#' 
#' @format A data frame with 156 rows and 3 variables:
#' \describe{
#'   \item{Donated}{value of edge in network: 1 if the elite donated to the campaign, 0 otherwise; numeric}
#'   \item{Campaign}{name of presidential campaign (Clinton, Dodd, Giuliani, McCain, Obama or Romney), 
#'         the receiver of the edge; character}
#'   \item{Elite}{name of business elite, the sender of the edge; character}
#' }
#' @usage data(elite_bipartite)
#' @source William Domhoff, 2016 \emph{"Who Rules America? Power Elite Database."}.
#' @source \url{https://CRAN.R-project.org/package=migraph}
#' @examples
#' library(NetMix)
#' data("elite_bipartite")
#' ## Estimate a bipartite model with 2 groups of elites (senders)
#' ## and 2 groups of campaigns (receivers)
#' elite_mmsbm <- mmsbm(Donated ~ 1,
#'                      senderID = "Elite",
#'                      receiverID = "Campaign",
#'                      data.dyad = elite_bipartite,
#'                      bipartite = TRUE,
#'                      n.blocks = c(2, 2),
#'                      mmsbm.control = list(seed = 123,
#'                                           hessian = FALSE))
#' 
#' ## Membership of the campaigns in each group of campaigns, in decreasing order
#' head(elite_mmsbm, family = 2)
#' 
#' ## Without predictors of their memberships, all elites get practically the
#' ## same mixed-membership vector (see the Note in ?mmsbm)
#' round(elite_mmsbm$MixedMembership1[, 1:4], 2)
"elite_bipartite"
