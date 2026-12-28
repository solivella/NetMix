#include "MMModelClass.h"

//' @name mmsbm_fit
//' @title Fitter Function for dynamic MMSBM Model
//'
//' @description This is the interface to the C++ fitter for the dynamic mixed-membership
//' stochastic blockmodel for network regression. Unipartite networks have a single family of nodes,
//' which act both as senders and as receivers; bipartite networks have two (senders first, receivers second).
//' Arguments described as "one per node family" are lists with one or two elements, accordingly.
//'
//' @param z_t Numeric matrix; transpose of dyadic design matrix.
//' @param x_t List of numeric matrices, one per node family; transposes of the monadic design matrices.
//' @param y Numeric vector; vector of edge values. Must have same number of elements as \code{ncol(z_t)}.
//' @param trials Numeric vector; number of binomial trials of each dyad. All ones for binary edges.
//' @param time_id_dyad Integer vector; zero-based time-period identifier for each dyad.
//' @param time_id_node List of integer vectors, one per node family; zero-based time-period identifier for each node.
//' @param nodes_per_period List of integer vectors, one per node family; total number of unique nodes observed in each time period.
//' @param node_id_dyad Integer matrix; zero-based sender and receiver identifier per dyad. The first column indexes
//'        nodes of the sender family, and the second column nodes of the receiver family.
//' @param node_id_period List, one element per node family; each element is a list of integer vectors with the
//'        zero-based identifiers of the nodes observed in each time period (every node of the period once; checked, 
//'        when there are several periods, before estimation starts).
//' @param mu_b Numeric matrix; matrix of prior means for elements in blockmodel matrix. Receiver blocks along rows.
//' @param var_b Numeric matrix; matrix of prior variances for elements in blockmodel matrix. Receiver blocks along rows.
//' @param mu_beta List of numeric arrays, one per node family; prior means of monadic coefficients (predictors by blocks by HMM states).
//' @param var_beta List of numeric arrays, one per node family; prior variances of monadic coefficients (predictors by blocks by HMM states).
//' @param mu_gamma Numeric vector; prior means of dyadic coefficients.
//' @param var_gamma Numeric vector; prior variances of dyadic coefficients.
//' @param pi_init List of numeric matrices, one per node family; matrices of initial mixed-memberships. Nodes along columns.
//' @param kappa_init_t Numeric matrix; matrix of initial marginal HMM state probabilities. Time-periods along columns.
//' @param b_init_t Numeric matrix; initial values of blockmodel. Receiver blocks along rows.
//' @param beta_init List of numeric arrays, one per node family; initial values of monadic coefficients (predictors by blocks by HMM states).
//' @param gamma_init Numeric vector; vector of initial values of dyadic coefficients.
//' @param control List; see the \code{mmsbm.control} argument of \code{\link{mmsbm}}. Elements \code{blocks},
//'        \code{batch_size} and \code{node_est} hold one value per node family.
//'
//' @return Unclassed list with named components; see \code{Value} of \code{\link{mmsbm}}. Node-level components
//'         (\code{MixedMembership}, \code{CountMatrix}, \code{TotNodes}, \code{MonadCoef}) are lists with one element per node family.
//' @section Warning:
//'          This function is for internal use only. End-users should always resort to \code{\link{mmsbm}}.
//'          In particular, that interface post-processes the return value of this internal in important ways.
//'
//' @author Santiago Olivella (olivella@@unc.edu), Adeline Lo (adelinel@@princeton.edu), Tyler Pratt (tyler.pratt@@yale.edu), Kosuke Imai (imai@@harvard.edu)
//' @keywords internal
// [[Rcpp::export]]
Rcpp::List mmsbm_fit(const arma::mat& z_t,
                     const Rcpp::List& x_t,
                     const arma::vec& y,
                     const arma::vec& trials,
                     const arma::uvec& time_id_dyad,
                     const Rcpp::List& time_id_node,
                     const Rcpp::List& nodes_per_period,
                     const arma::umat& node_id_dyad,
                     const Rcpp::List& node_id_period,
                     const arma::mat& mu_b,
                     const arma::mat& var_b,
                     const Rcpp::List& mu_beta,
                     const Rcpp::List& var_beta,
                     const arma::vec& mu_gamma,
                     const arma::vec& var_gamma,
                     const Rcpp::List& pi_init,
                     arma::mat& kappa_init_t,
                     arma::mat& b_init_t,
                     const Rcpp::List& beta_init,
                     arma::vec& gamma_init,
                     Rcpp::List& control)
{
  //Create model instance
  MMModel Model(z_t,
                x_t,
                y,
                trials,
                time_id_dyad,
                time_id_node,
                nodes_per_period,
                node_id_dyad,
                node_id_period,
                mu_b,
                var_b,
                mu_beta,
                var_beta,
                mu_gamma,
                var_gamma,
                pi_init,
                kappa_init_t,
                b_init_t,
                beta_init,
                gamma_init,
                control);

  // VARIATIONAL EM
  const arma::uword N_FAM = Model.nFamilies(),
    VI_ITER = Rcpp::as<arma::uword>(control["vi_iter"]),
    N_STATE = Rcpp::as<arma::uword>(control["states"]);
  arma::uword iter = 0;

  const bool verbose = Rcpp::as<bool>(control["verbose"]),
    svi = Rcpp::as<bool>(control["svi"]);
  bool conv = false;

  const double tol = Rcpp::as<double>(control["conv_tol"]);
  double newLL = 0.0;

  //Evaluating the bound brings alpha and theta in line with
  //the initial parameter values before the first E-step
  Model.LB();

  std::vector<arma::cube> beta_old(N_FAM);
  for(arma::uword f = 0; f < N_FAM; ++f){
    beta_old[f] = Model.getBeta(f);
  }
  arma::mat b_old = Model.getB();
  arma::vec gamma_old = Model.getGamma();
  std::vector<double> ll_vec;

  while(iter < VI_ITER && conv == false){
    Rcpp::checkUserInterrupt();

    // E-STEP
    Model.updatePhi();
    //The states are first updated once the coefficients of every state
    //have been fitted to their initial probabilities: before that, the
    //initial coefficients alone would decide the state of every period
    if((N_STATE > 1) && (iter > 0)){
      Model.updateKappa();
    }

    // M-STEP
    // Sample batch of dyads for stochastic optim
    if(svi){
      Model.sampleDyads(iter);
    }
    Model.optim_ours(true); //optimize alphaLB
    Model.optim_ours(false); //optimize thetaLB

    // Check convergence
    newLL = Model.LB();
    conv = Model.convCheck(beta_old, b_old, gamma_old, tol);
    ll_vec.push_back(newLL);
    for(arma::uword f = 0; f < N_FAM; ++f){
      beta_old[f] = Model.getBeta(f);
    }
    b_old = Model.getB();
    gamma_old = Model.getGamma();

    if(verbose){
      Rprintf("Iter: %i, LB: %f\r", static_cast<int>(iter + 1), newLL);
    }
    ++iter;
  }
  if(verbose){
    Rprintf("Final LB: %f.                     \n", newLL);
  }

  //The bound of the first iteration is not reported
  if(!ll_vec.empty()){
    ll_vec.erase(ll_vec.begin());
  }

  //Form return objects
  Rcpp::List postmm_res(N_FAM), C_res(N_FAM), tot_nodes(N_FAM), beta_res(N_FAM);
  Rcpp::NumericVector n_blocks(N_FAM);
  for(arma::uword f = 0; f < N_FAM; ++f){
    postmm_res[f] = Model.getPostMM(f);
    C_res[f] = Model.getC(f);
    tot_nodes[f] = Model.getN(f);
    beta_res[f] = Model.getBeta(f);
    n_blocks[f] = Model.getBeta(f).n_cols;
  }

  Rcpp::List res;
  res["MixedMembership"] = postmm_res;
  res["CountMatrix"] = C_res;
  res["SenderPhi"] = Model.getPhi(true);
  res["ReceiverPhi"] = Model.getPhi(false);
  res["TotNodes"] = tot_nodes;
  res["BlockModel"] = Model.getB();
  res["DyadCoef"] = Model.getGamma();
  res["TransitionKernel"] = Model.getWmn();
  res["MonadCoef"] = beta_res;
  res["Kappa"] = Model.getKappa();
  res["n_states"] = N_STATE;
  res["n_blocks"] = n_blocks;
  res["LowerBound"] = newLL;
  res["niter"] = iter + 1;
  res["converged"] = conv;
  res["LowerBound_full"] = Rcpp::wrap(ll_vec);

  return res;
}
