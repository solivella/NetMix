#ifndef MMMODEL_CLASS
#define MMMODEL_CLASS

#include <algorithm>
#include <vector>

#include <RcppArmadillo.h>
#include "AuxFuns.h"
#ifdef _OPENMP
#include <omp.h>
#endif


/**
 Node-level state of one node family.

 A unipartite network has a single family, whose nodes act both as senders
 and as receivers; a bipartite network has one family of senders and one of
 receivers. A "node" is a node-period unit throughout. Matrices carry
 units along columns (hence the "_t" suffixes).
 */
struct Family
{
  Family(const arma::mat& x_t,
         const arma::uvec& time_id_node,
         const arma::uvec& nodes_per_period,
         const arma::field<arma::uvec>& node_id_period,
         const arma::cube& mu_beta,
         const arma::cube& var_beta,
         const arma::cube& beta_init,
         const arma::uvec& batch_size,
         const arma::uvec& node_est,
         arma::uword n_blk,
         arma::uword n_state,
         arma::uword n_time);

  const arma::uword N_NODE,
  N_BLK,
  N_PRED,
  N_NODE_BATCH;

  const arma::mat x_t;         // N_PRED x N_NODE monadic design

  const arma::cube mu_beta,    // N_PRED x N_BLK x N_STATE
  var_beta,
  beta_init;

  const arma::uvec time_id_node,
  n_nodes_time,                // nodes per period
  n_nodes_batch,               // nodes sampled per period
  node_est;                    // 1 = estimate memberships, 0 = keep fixed

  const arma::field<arma::uvec> node_id_period;

  arma::cube beta,
  betaold,
  alpha;                       // N_BLK x N_NODE x N_STATE

  arma::mat alpha_term,        // N_STATE x N_TIME, enters the HMM update (computed over all nodes)
  e_c_t;                       // N_BLK x N_NODE expected block counts

  arma::uvec tot_nodes,        // dyad roles played by each node
  node_in_batch,
  node_batch;

  arma::vec batch_weight;      // N_TIME, weight of a period's batch nodes relative to N_NODE / N_NODE_BATCH

  std::vector<int> maskalpha;
};


class MMModel
{
public:
  MMModel(const arma::mat& z_t,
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
          const arma::mat& kappa_init_t,
          const arma::mat& b_init_t,
          const Rcpp::List& beta_init,
          const arma::vec& gamma_init,
          const Rcpp::List& control);

  void sampleDyads(arma::uword iter);
  void updatePhi();
  void updateKappa();
  void optim_ours(bool alpha);
  double LB();
  bool convCheck(const std::vector<arma::cube>& beta_old,
                 const arma::mat& b_old,
                 const arma::vec& gamma_old,
                 double tol) const;

  arma::uword nFamilies() const;
  arma::mat getPostMM(arma::uword f) const;
  arma::mat getC(arma::uword f) const;
  const arma::uvec& getN(arma::uword f) const;
  const arma::cube& getBeta(arma::uword f) const;
  const arma::mat& getPhi(bool send) const;
  const arma::mat& getB() const;
  const arma::vec& getGamma() const;
  const arma::mat& getKappa() const;
  arma::mat getWmn() const;

private:

  std::vector<Family> fam;

  // Family of the sender (role 0) and of the receiver (role 1) of a dyad.
  const arma::uword fam_of_role[2];

  const bool symmetric,        // blockmodel shares B(h, g) and B(g, h)
  opt_restart,                 // restart every M-step from the initial values
  phi_shuffle;                 // randomize which end of a dyad is updated first

  const arma::uword N_DYAD,
  N_BLK_S,                     // blocks of the sender family
  N_BLK_R,                     // blocks of the receiver family
  N_STATE,
  N_TIME,
  N_DYAD_PRED,
  N_B_PAR,
  OPT_ITER;

  const double eta,
  forget_rate,
  delay;

  const arma::vec var_gamma,
  mu_gamma,
  gamma_init;

  double reweightFactor,
  step_size;

  const arma::vec y,
  trials,
  log_choose;                  // log binomial coefficient of each dyad

  const arma::uvec time_id_dyad;

  arma::uvec dyad_in_batch,
  n_dyads_time;                // dyads per period

  arma::vec dyad_weight;       // N_TIME, weight of a period's batch dyads relative to reweightFactor

  std::vector<int> masktheta;

  arma::vec theta_par,         // blockmodel parameters followed by gamma
  thetaold,
  e_wm,
  gamma,
  phi_log;                     // unnormalized log phi of the indicator being updated

  const arma::umat node_id_dyad;
  arma::umat par_ind;          // position of B(h, g) in theta_par

  const arma::mat z_t,
  mu_b_t,
  var_b_t;

  arma::mat kappa_t,
  b_t,                         // N_BLK_R x N_BLK_S
  send_phi,
  rec_phi,
  e_wmn_t;

  arma::cube theta;            // N_BLK_R x N_BLK_S x N_DYAD edge probabilities

  // vmmin_ours() hands a single pointer to its callbacks; the monadic
  // objective also needs to know which family is being optimized.
  struct AlphaContext
  {
    MMModel* model;
    arma::uword family;
  };

  static std::vector<Family> makeFamilies(const Rcpp::List& x_t,
                                          const Rcpp::List& time_id_node,
                                          const Rcpp::List& nodes_per_period,
                                          const Rcpp::List& node_id_period,
                                          const Rcpp::List& mu_beta,
                                          const Rcpp::List& var_beta,
                                          const Rcpp::List& beta_init,
                                          const Rcpp::List& control);

  void computeAlpha(arma::uword f, bool all = false);
  void computeTheta(bool all = false);
  double alphaLB(arma::uword f, bool all = false);
  void alphaGr(arma::uword f, int N_PAR, double *gr);
  arma::mat batchWeight(const Family& fm) const;
  double thetaLB(bool entropy = false, bool all = false);
  void thetaGr(int N_PAR, double *gr);
  static double alphaLBW(int, double*, void*);
  static void alphaGrW(int, double*, double*, void*);
  static double thetaLBW(int, double*, void*);
  static void thetaGrW(int, double*, double*, void*);
  double hmmLB() const;

  void updatePhiInternal(arma::uword dyad, arma::uword role);
};

#endif //MMMODEL_CLASS
