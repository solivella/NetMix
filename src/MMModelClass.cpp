#include "MMModelClass.h"

/*
 Fits are reproducible to the last bit across package versions only as long
 as the floating-point expressions below keep their form (grouping, order,
 one statement per accumulation): compilers contract a product and a sum
 written in one expression into a fused multiply-add, so regrouping them
 changes rounding and, through the optimizers, the estimates.
 */


/**
 NODE FAMILY
 */

Family::Family(const arma::mat& x_t,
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
               arma::uword n_time)
  :
  N_NODE(arma::sum(nodes_per_period)),
  N_BLK(n_blk),
  N_PRED(x_t.n_rows),
  N_NODE_BATCH(arma::sum(batch_size)),
  x_t(x_t),
  mu_beta(mu_beta),
  var_beta(var_beta),
  beta_init(beta_init),
  time_id_node(time_id_node),
  n_nodes_time(nodes_per_period),
  n_nodes_batch(batch_size),
  node_est(node_est),
  node_id_period(node_id_period),
  beta(beta_init),
  betaold(beta_init),
  alpha(N_BLK, N_NODE, n_state, arma::fill::zeros),
  alpha_term(n_state, n_time, arma::fill::zeros),
  e_c_t(N_BLK, N_NODE, arma::fill::zeros),
  tot_nodes(N_NODE, arma::fill::zeros),
  node_in_batch(N_NODE, arma::fill::ones),
  node_batch(N_NODE_BATCH, arma::fill::zeros),
  batch_weight(n_time, arma::fill::ones),
  maskalpha(N_PRED * N_BLK * n_state, 1)
{
  //Each period samples its own number of nodes, so the share of nodes
  //sampled can differ by period: a batch node stands for n_t / b_t nodes
  //of its period. Kept relative to the overall N_NODE / N_NODE_BATCH,
  //so that it is exactly one when all periods are sampled at the same rate.
  if((n_time > 1) && (n_nodes_time.n_elem >= n_time) && (n_nodes_batch.n_elem >= n_time)){
    const double overall = (1. * N_NODE) / N_NODE_BATCH;
    for(arma::uword t = 0; t < n_time; ++t){
      if(n_nodes_batch[t] > 0){
        batch_weight[t] = ((1. * n_nodes_time[t]) / n_nodes_batch[t]) / overall;
      }
    }
  }
}


/**
 CONSTRUCTOR
 */

std::vector<Family> MMModel::makeFamilies(const Rcpp::List& x_t,
                                          const Rcpp::List& time_id_node,
                                          const Rcpp::List& nodes_per_period,
                                          const Rcpp::List& node_id_period,
                                          const Rcpp::List& mu_beta,
                                          const Rcpp::List& var_beta,
                                          const Rcpp::List& beta_init,
                                          const Rcpp::List& control)
{
  const arma::uword n_fam = static_cast<arma::uword>(x_t.size());
  const arma::uvec blocks = Rcpp::as<arma::uvec>(control["blocks"]);
  const Rcpp::List batch_size = control["batch_size"];
  const Rcpp::List node_est = control["node_est"];
  if((n_fam < 1) || (n_fam > 2)){
    Rcpp::stop("The model takes one or two node families.");
  }
  if(blocks.n_elem != n_fam){
    Rcpp::stop("Number of block counts and of node families differ.");
  }
  const Rcpp::List per_family[] = {time_id_node, nodes_per_period, node_id_period,
                                   mu_beta, var_beta, beta_init, batch_size, node_est};
  for(const Rcpp::List& arg : per_family){
    if(static_cast<arma::uword>(arg.size()) != n_fam){
      Rcpp::stop("Node-level inputs need one element per node family.");
    }
  }

  std::vector<Family> res;
  res.reserve(n_fam);
  for(arma::uword f = 0; f < n_fam; ++f){
    res.emplace_back(Rcpp::as<arma::mat>(x_t[f]),
                     Rcpp::as<arma::uvec>(time_id_node[f]),
                     Rcpp::as<arma::uvec>(nodes_per_period[f]),
                     Rcpp::as<arma::field<arma::uvec> >(node_id_period[f]),
                     Rcpp::as<arma::cube>(mu_beta[f]),
                     Rcpp::as<arma::cube>(var_beta[f]),
                     Rcpp::as<arma::cube>(beta_init[f]),
                     Rcpp::as<arma::uvec>(batch_size[f]),
                     Rcpp::as<arma::uvec>(node_est[f]),
                     blocks[f],
                     Rcpp::as<arma::uword>(control["states"]),
                     Rcpp::as<arma::uword>(control["times"]));
  }
  return res;
}

// Log binomial coefficient of every dyad. It is zero for Bernoulli dyads,
// which are not passed to lchoose() so that they need not be integer-valued.
static arma::vec logChoose(const arma::vec& trials, const arma::vec& y)
{
  if(trials.n_elem < y.n_elem){
    Rcpp::stop("Fewer numbers of trials than edge values.");
  }
  arma::vec res(y.n_elem, arma::fill::zeros);
  for(arma::uword d = 0; d < y.n_elem; ++d){
    if(trials[d] != 1.0){
      res[d] = R::lchoose(trials[d], y[d]);
    }
  }
  return res;
}

MMModel::MMModel(const arma::mat& z_t,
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
                 const Rcpp::List& control)
  :
  fam(makeFamilies(x_t, time_id_node, nodes_per_period, node_id_period,
                   mu_beta, var_beta, beta_init, control)),
  fam_of_role{0, static_cast<arma::uword>(fam.size() - 1)},
  symmetric((fam.size() == 1) && !Rcpp::as<bool>(control["directed"])),
  opt_restart(Rcpp::as<bool>(control["opt_restart"])),
  phi_shuffle(Rcpp::as<bool>(control["phi_shuffle"])),
  N_DYAD(y.n_elem),
  N_BLK_S(fam[fam_of_role[0]].N_BLK),
  N_BLK_R(fam[fam_of_role[1]].N_BLK),
  N_STATE(control["states"]),
  N_TIME(control["times"]),
  N_DYAD_PRED(arma::any(z_t.row(0)) ? z_t.n_rows : 0),
  N_B_PAR(symmetric ? N_BLK_S * (1 + N_BLK_S) / 2 : N_BLK_S * N_BLK_R),
  OPT_ITER(control["opt_iter"]),
  eta(Rcpp::as<double>(control["eta"])),
  forget_rate(Rcpp::as<double>(control["forget_rate"])),
  delay(Rcpp::as<double>(control["delay"])),
  var_gamma(var_gamma),
  mu_gamma(mu_gamma),
  gamma_init(gamma_init),
  reweightFactor(1.0),
  step_size(1.0),
  y(y),
  trials(trials),
  log_choose(logChoose(trials, y)),
  time_id_dyad(time_id_dyad),
  dyad_in_batch(N_DYAD, arma::fill::ones),
  n_dyads_time(N_TIME, arma::fill::zeros),
  dyad_weight(N_TIME, arma::fill::ones),
  masktheta(N_B_PAR + N_DYAD_PRED, 1),
  theta_par(N_B_PAR + N_DYAD_PRED, arma::fill::zeros),
  thetaold(N_B_PAR + N_DYAD_PRED, arma::fill::zeros),
  e_wm(N_STATE, arma::fill::zeros),
  gamma(gamma_init),
  phi_log(std::max(N_BLK_S, N_BLK_R), arma::fill::zeros),
  node_id_dyad(node_id_dyad),
  par_ind(N_BLK_R, N_BLK_S, arma::fill::zeros),
  z_t(z_t),
  mu_b_t(mu_b),
  var_b_t(var_b),
  kappa_t(kappa_init_t),
  b_t(b_init_t),
  send_phi(N_BLK_S, N_DYAD, arma::fill::zeros),
  rec_phi(N_BLK_R, N_DYAD, arma::fill::zeros),
  e_wmn_t(N_STATE, N_STATE, arma::fill::zeros),
  theta(N_BLK_R, N_BLK_S, N_DYAD, arma::fill::zeros)
{
#ifdef _OPENMP
  omp_set_num_threads(Rcpp::as<int>(control["threads"]));
#endif

  //Refuse inputs that would be read past their end: the
  //vectors below are indexed without bounds checking
  if(static_cast<arma::uword>(pi_init.size()) != fam.size()){
    Rcpp::stop("Node-level inputs need one element per node family.");
  }
  if(time_id_dyad.n_elem < N_DYAD){
    Rcpp::stop("Fewer time identifiers than dyads.");
  }
  for(arma::uword d = 0; d < N_DYAD; ++d){
    if(time_id_dyad[d] >= N_TIME){
      Rcpp::stop("A dyad refers to a time period that is not in the model.");
    }
    n_dyads_time[time_id_dyad[d]]++;
  }
  if((gamma_init.n_elem < N_DYAD_PRED) || (mu_gamma.n_elem < N_DYAD_PRED)
       || (var_gamma.n_elem < N_DYAD_PRED)){
    Rcpp::stop("Fewer dyadic coefficients than dyadic predictors.");
  }
  for(arma::uword f = 0; f < fam.size(); ++f){
    if((fam[f].time_id_node.n_elem < fam[f].N_NODE) || (fam[f].node_est.n_elem < fam[f].N_NODE)){
      Rcpp::stop("Fewer time identifiers or estimation flags than nodes.");
    }
  }

  //The batch sampler draws nodes by position, without checking what
  //it is given: with a single period, among all nodes; with several,
  //among those listed for each period, which must be the zero-based
  //positions of the nodes observed in it, every node once
  for(arma::uword f = 0; f < fam.size(); ++f){
    const Family& fm = fam[f];
    //The batch sizes also scale the M-step of the monadic coefficients (in
    //full-batch fits too), by their sum: one per period, none of them zero
    if(fm.n_nodes_batch.n_elem != ((N_TIME < 2) ? 1 : N_TIME)){
      Rcpp::stop("Node family %d needs one batch size per time period.", static_cast<int>(f + 1));
    }
    if(N_TIME < 2){
      if((fm.n_nodes_batch[0] < 1) || (fm.n_nodes_batch[0] > fm.N_NODE)){
        Rcpp::stop("The batch of node family %d is empty or larger than its number of nodes.", static_cast<int>(f + 1));
      }
      continue;
    }
    if((fm.n_nodes_time.n_elem < N_TIME) || (fm.node_id_period.n_elem < N_TIME)){
      Rcpp::stop("Batch sizes and node lists must cover every time period.");
    }
    arma::uvec listed(fm.N_NODE, arma::fill::zeros);
    for(arma::uword t = 0; t < N_TIME; ++t){
      const arma::uvec& ids = fm.node_id_period[t];
      if((fm.n_nodes_batch[t] > fm.n_nodes_time[t]) || ((fm.n_nodes_batch[t] < 1) && (fm.n_nodes_time[t] > 0))){
        Rcpp::stop("The batch of time period %d of node family %d is empty or larger than its number of nodes.",
                   static_cast<int>(t + 1), static_cast<int>(f + 1));
      }
      if(ids.n_elem != fm.n_nodes_time[t]){
        Rcpp::stop("'node_id_period' lists %d nodes for time period %d of node family %d, which has %d.",
                   static_cast<int>(ids.n_elem), static_cast<int>(t + 1), static_cast<int>(f + 1),
                   static_cast<int>(fm.n_nodes_time[t]));
      }
      for(arma::uword i = 0; i < ids.n_elem; ++i){
        if((ids[i] >= fm.N_NODE) || (fm.time_id_node[ids[i]] != t) || (listed[ids[i]] > 0)){
          Rcpp::stop("'node_id_period' must hold, for every time period, the zero-based positions of the nodes "
                     "observed in it, each of them once: element %d of time period %d of node family %d (%d) "
                     "is out of range, of another period, or repeated.",
                     static_cast<int>(i + 1), static_cast<int>(t + 1), static_cast<int>(f + 1),
                     static_cast<int>(ids[i]));
        }
        listed[ids[i]] = 1;
      }
    }
    if(arma::accu(listed) != fm.N_NODE){
      Rcpp::stop("'node_id_period' does not list every node of node family %d.", static_cast<int>(f + 1));
    }
  }

  //Assign initial values to W parameters
  for(arma::uword t = 1; t < N_TIME; ++t){
    for(arma::uword m = 0; m < N_STATE; ++m){
      e_wm[m] += kappa_t(m, t - 1);
      for(arma::uword n = 0; n < N_STATE; ++n){
        e_wmn_t(n, m) += kappa_t(m, t - 1) * kappa_t(n, t);
      }
    }
  }

  //Assign initial values to Phi and C. With a single family both
  //roles of a dyad add to the counts of the same set of nodes.
  Family& send_fam = fam[fam_of_role[0]];
  Family& rec_fam = fam[fam_of_role[1]];
  const arma::mat send_pi = Rcpp::as<arma::mat>(pi_init[fam_of_role[0]]);
  const arma::mat rec_pi = Rcpp::as<arma::mat>(pi_init[fam_of_role[1]]);
  arma::uword p, q;
  for(arma::uword d = 0; d < N_DYAD; ++d){
    p = node_id_dyad(d, 0);
    q = node_id_dyad(d, 1);
    if((p >= send_fam.N_NODE) || (q >= rec_fam.N_NODE)){
      Rcpp::stop("A dyad refers to a node that is not in its node family.");
    }
    send_fam.tot_nodes[p]++;
    rec_fam.tot_nodes[q]++;
    for(arma::uword g = 0; g < N_BLK_S; ++g){
      send_phi(g, d) = send_pi(g, p);
      send_fam.e_c_t(g, p) += send_phi(g, d);
    }
    for(arma::uword h = 0; h < N_BLK_R; ++h){
      rec_phi(h, d) = rec_pi(h, q);
      rec_fam.e_c_t(h, q) += rec_phi(h, d);
    }
  }

  //Create matrix of theta parameter indeces
  //(a symmetric blockmodel shares them across the diagonal)
  arma::uword ind = 0;
  for(arma::uword g = 0; g < N_BLK_S; ++g){
    for(arma::uword h = 0; h < N_BLK_R; ++h){
      if(!symmetric || (h >= g)){
        par_ind(h, g) = ind;
        ++ind;
      } else {
        par_ind(h, g) = par_ind(g, h);
      }
    }
  }

  //Assign theta pars (which include B and gamma pars)
  for(arma::uword g = 0; g < N_BLK_S; ++g){
    for(arma::uword h = 0; h < N_BLK_R; ++h){
      theta_par[par_ind(h, g)] = b_t(h, g);
    }
  }
  std::copy(gamma.begin(), gamma.begin() + N_DYAD_PRED, theta_par.begin() + N_B_PAR);

  //Assign initial values to alpha and theta
  for(arma::uword f = 0; f < fam.size(); ++f){
    computeAlpha(f);
  }
  computeTheta();
}


/**
 ALPHA LOWER BOUND
 */

double MMModel::alphaLB(arma::uword f, bool all)
{
  computeAlpha(f, all);
  const Family& fm = fam[f];
  //Under stochastic VI, the sum over the nodes in the batch stands for
  //the sum over all nodes of the family
  const double scale = all ? 1.0 : (1. * fm.N_NODE) / fm.N_NODE_BATCH;
  double res = 0.0, res_before = 0.0, res_int = 0.0, alpha_row = 0.0, alpha_val = 0.0;
  for(arma::uword m = 0; m < N_STATE; ++m){
    res_before = res;
#pragma omp parallel for firstprivate(alpha_val, alpha_row, res_int) reduction(+: res)
    for(arma::uword p = 0; p < fm.N_NODE; ++p){
      if((fm.node_in_batch[p] == 1) || all){
        alpha_row = 0.0;
        res_int = 0.0;
        for(arma::uword g = 0; g < fm.N_BLK; ++g){
          alpha_val = fm.alpha(g, p, m);
          alpha_row += alpha_val;
          res_int += lgammaDiff(alpha_val, fm.e_c_t(g, p));
        }
        res_int += -lgammaDiff(alpha_row, fm.tot_nodes[p]);
        //A batch node stands for the nodes of its period that were not sampled
        const arma::uword t = fm.time_id_node[p];
        const double kappa_w = all ? kappa_t(m, t) : kappa_t(m, t) * fm.batch_weight[t];
        res += res_int * kappa_w;
      }
    }
    //Only the node sum of this state is scaled: neither those of the
    //states before it nor their priors, which res already holds
    if(scale != 1.0){
      res = res_before + scale * (res - res_before);
    }

    //Prior for beta
    for(arma::uword g = 0; g < fm.N_BLK; ++g){
      for(arma::uword x = 0; x < fm.N_PRED; ++x){
        res -= 0.5 * pow(fm.beta(x, g, m) - fm.mu_beta(x, g, m), 2.0) / fm.var_beta(x, g, m);
      }
    }
  }

  return -res / fm.N_NODE;
}


/**
 ALPHA GRADIENT
 */

void MMModel::alphaGr(arma::uword f, int N_PAR, double *gr)
{
  const Family& fm = fam[f];
  double res = 0.0, alpha_row = 0.0, prior_gr = 0.0;
  for(arma::uword m = 0; m < N_STATE; ++m){
    for(arma::uword g = 0; g < fm.N_BLK; ++g){
      for(arma::uword x = 0; x < fm.N_PRED; ++x){
        res = 0.0;
#pragma omp parallel for firstprivate(alpha_row) reduction(+: res)
        for(arma::uword p = 0; p < fm.N_NODE; ++p){
          if(fm.node_in_batch[p] == 1){
            alpha_row = 0.0;
            for(arma::uword h = 0; h < fm.N_BLK; ++h){
              alpha_row += fm.alpha(h, p, m);
            }
            const arma::uword t = fm.time_id_node[p];
            const double kappa_w = kappa_t(m, t) * fm.batch_weight[t];
            if(alpha_row < LARGE_ALPHA){
              res += (R::digamma(alpha_row) - R::digamma(alpha_row + fm.tot_nodes[p])
                        + R::digamma(fm.alpha(g, p, m) + fm.e_c_t(g, p)) - R::digamma(fm.alpha(g, p, m)))
                * kappa_w * fm.alpha(g, p, m) * fm.x_t(x, p);
            } else {
              res += (digammaDiff(fm.alpha(g, p, m), fm.e_c_t(g, p)) - digammaDiff(alpha_row, fm.tot_nodes[p]))
                * kappa_w * fm.alpha(g, p, m) * fm.x_t(x, p);
            }
          }
        }
        res *= (1. * fm.N_NODE) / fm.N_NODE_BATCH;
        prior_gr = (fm.beta(x, g, m) - fm.mu_beta(x, g, m)) / fm.var_beta(x, g, m);
        gr[x + fm.N_PRED * (g + fm.N_BLK * m)] = -(res - prior_gr);
      }
    }
  }
  for(int i = 0; i < N_PAR; ++i){
    gr[i] /= fm.N_NODE;
  }
}


/**
 ALPHA COMPUTATION
 */

void MMModel::computeAlpha(arma::uword f, bool all)
{
  Family& fm = fam[f];
  //The node terms of the state update are read by updateKappa() only,
  //which asks for all nodes: the M-step, which evaluates alpha for
  //the batch at every step of its optimizer, does not need them
  if(all){
    fm.alpha_term.zeros();
  }
  double linpred, row_sum;
  for(arma::uword m = 0; m < N_STATE; ++m){
    for(arma::uword p = 0; p < fm.N_NODE; ++p){
      if((fm.node_in_batch[p] == 1) || all){
        row_sum = 0.0;
        for(arma::uword g = 0; g < fm.N_BLK; ++g){
          linpred = 0.0;
          for(arma::uword x = 0; x < fm.N_PRED; ++x){
            linpred += fm.x_t(x, p) * fm.beta(x, g, m);
          }
          linpred = exp(linpred);
          row_sum += linpred;
          fm.alpha(g, p, m) = linpred;
          if(all){
            fm.alpha_term(m, fm.time_id_node[p]) += lgammaDiff(linpred, fm.e_c_t(g, p));
          }
        }
        if(all){
          fm.alpha_term(m, fm.time_id_node[p]) += -lgammaDiff(row_sum, fm.tot_nodes[p]);
        }
      }
    }
  }
}


/**
 THETA LB
 */

double MMModel::thetaLB(bool entropy, bool all)
{
  computeTheta(all);

  double res = 0.0;
#pragma omp parallel for reduction(+: res)
  for(arma::uword d = 0; d < N_DYAD; ++d){
    if((dyad_in_batch[d] == 1) || all){
      //A batch dyad stands for the dyads of its period that were not sampled
      const double w = all ? 1.0 : dyad_weight[time_id_dyad[d]];
      for(arma::uword g = 0; g < N_BLK_S; ++g){
        if(entropy){
          //x log(x) is zero at x = 0, its limit: hard block assignments
          //(nodes with fixed memberships) must leave the bound finite
          const double sp = send_phi(g, d);
          const double rp = (g < N_BLK_R) ? rec_phi(g, d) : 0.0;
          if((sp > 0.0) && (rp > 0.0)){
            res -= sp * log(sp) + rp * log(rp);
          } else if(sp > 0.0){
            res -= sp * log(sp);
          } else if(rp > 0.0){
            res -= rp * log(rp);
          }
        }
        for(arma::uword h = 0; h < N_BLK_R; ++h){
          res += send_phi(g, d) * rec_phi(h, d)
            * (w * (y[d] * log(theta(h, g, d))
                      + (trials[d] - y[d]) * log(1.0 - theta(h, g, d))
                      + log_choose[d]));
        }
      }
      if(entropy){
        //Receiver blocks beyond the number of sender blocks
        for(arma::uword h = N_BLK_S; h < N_BLK_R; ++h){
          if(rec_phi(h, d) > 0.0){
            res -= rec_phi(h, d) * log(rec_phi(h, d));
          }
        }
      }
    }
  }
  res *= all ? 1.0 : reweightFactor;

  //Prior for gamma
  for(arma::uword z = 0; z < N_DYAD_PRED; ++z){
    res -= 0.5 * pow(gamma[z] - mu_gamma[z], 2.0) / var_gamma[z];
  }

  //Prior for B (one per parameter: a symmetric blockmodel
  //holds each off-diagonal parameter in two cells)
  for(arma::uword g = 0; g < N_BLK_S; ++g){
    for(arma::uword h = 0; h < N_BLK_R; ++h){
      if(symmetric && (h < g)){
        continue;
      }
      res -= 0.5 * (pow(b_t(h, g) - mu_b_t(h, g), 2.0) / var_b_t(h, g));
    }
  }

  return -res / N_DYAD;
}


/**
 GRADIENT FOR THETA
 */

void MMModel::thetaGr(int N_PAR, double *gr)
{
  double res_local, res = 0.0;
  for(int i = 0; i < N_PAR; ++i){
    gr[i] = 0.0;
  }

  arma::uword npar = 0;
  for(arma::uword d = 0; d < N_DYAD; ++d){
    if(dyad_in_batch[d] == 1){
      res = 0.0;
      const double w = dyad_weight[time_id_dyad[d]];
      for(arma::uword g = 0; g < N_BLK_S; ++g){
        for(arma::uword h = 0; h < N_BLK_R; ++h){
          res_local = send_phi(g, d) * rec_phi(h, d) * (w * (y[d] - trials[d] * theta(h, g, d)));
          res += res_local;
          //Both cells of a shared parameter add to its gradient
          npar = par_ind(h, g);
          gr[npar] -= res_local;
        }
      }
      for(arma::uword z = 0; z < N_DYAD_PRED; ++z){
        gr[N_B_PAR + z] -= res * z_t(z, d);
      }
    }
  }
  for(int i = 0; i < N_PAR; ++i){
    gr[i] *= reweightFactor; //for stochastic VI
  }
  for(arma::uword z = 0; z < N_DYAD_PRED; ++z){
    gr[N_B_PAR + z] += (gamma[z] - mu_gamma[z]) / var_gamma[z];
  }
  for(arma::uword g = 0; g < N_BLK_S; ++g){
    for(arma::uword h = 0; h < N_BLK_R; ++h){
      if(symmetric && (h < g)){
        continue;
      }
      npar = par_ind(h, g);
      gr[npar] += (b_t(h, g) - mu_b_t(h, g)) / var_b_t(h, g);
    }
  }
  for(int i = 0; i < N_PAR; ++i){
    gr[i] /= N_DYAD;
  }
}


/**
 COMPUTE THETA
 */

void MMModel::computeTheta(bool all)
{
  for(arma::uword g = 0; g < N_BLK_S; ++g){
    for(arma::uword h = 0; h < N_BLK_R; ++h){
      b_t(h, g) = theta_par[par_ind(h, g)];
    }
  }
  double linpred;
  for(arma::uword d = 0; d < N_DYAD; ++d){
    //Under stochastic VI the M-step needs the dyads in the batch only;
    //the lower bound and the E-step that follows it need them all
    if((dyad_in_batch[d] == 1) || all){
      linpred = 0.0;
      for(arma::uword z = 0; z < N_DYAD_PRED; ++z){
        gamma[z] = theta_par[N_B_PAR + z];
        linpred -= z_t(z, d) * gamma[z];
      }
      for(arma::uword g = 0; g < N_BLK_S; ++g){
        for(arma::uword h = 0; h < N_BLK_R; ++h){
          theta(h, g, d) = 1. / (1 + exp(linpred - b_t(h, g)));
        }
      }
    }
  }
}


/**
 OPTIMIZATION
 */

void MMModel::optim_ours(bool alpha)
{
  //Diagnostics reported by the optimizer; not used further
  double fmin = 0.0;
  int fncount = 0, grcount = 0, fail = 0;

  if(alpha){
    for(arma::uword f = 0; f < fam.size(); ++f){
      Family& fm = fam[f];
      const arma::uword npar = fm.N_PRED * fm.N_BLK * N_STATE;
      AlphaContext context = {this, f};
      fm.betaold = fm.beta;
      if(opt_restart){
        std::copy(fm.beta_init.begin(), fm.beta_init.end(), fm.beta.begin());
      }
      vmmin_ours(npar, &fm.beta[0], &fmin, alphaLBW, alphaGrW, OPT_ITER, 0,
                 &fm.maskalpha[0], -1.0e+35, 1.0e-6, 1, &context, &fncount, &grcount, &fail);

      for(arma::uword i = 0; i < npar; ++i){
        fm.beta[i] = (1.0 - step_size) * fm.betaold[i] + step_size * fm.beta[i];
      }
    }
  } else {
    const arma::uword npar = N_B_PAR + N_DYAD_PRED;
    thetaold = theta_par;
    if(opt_restart){
      //Only the dyadic coefficients restart; the blockmodel stays warm.
      //Without dyadic predictors gamma_init still holds a placeholder,
      //which has no slot in theta_par.
      std::copy(gamma_init.begin(), gamma_init.begin() + N_DYAD_PRED, theta_par.begin() + N_B_PAR);
    }
    vmmin_ours(npar, &theta_par[0], &fmin, thetaLBW, thetaGrW, OPT_ITER, 0,
               &masktheta[0], -1.0e+35, 1.0e-6, 1, this, &fncount, &grcount, &fail);

    for(arma::uword i = 0; i < npar; ++i){
      theta_par[i] = (1.0 - step_size) * thetaold[i] + step_size * theta_par[i];
    }
  }
}


/**
 WRAPPERS OF OPTIMIZATION FNs AND
 GRADIENTS

 The optimizer updates the parameters in place, so the
 parameter vector it passes along is not needed.
 */

double MMModel::thetaLBW(int, double*, void *ex)
{
  return(static_cast<MMModel*>(ex)->thetaLB());
}
void MMModel::thetaGrW(int n, double*, double *gr, void *ex)
{
  static_cast<MMModel*>(ex)->thetaGr(n, gr);
}
double MMModel::alphaLBW(int, double*, void *ex)
{
  AlphaContext* context = static_cast<AlphaContext*>(ex);
  return(context->model->alphaLB(context->family));
}
void MMModel::alphaGrW(int n, double*, double *gr, void *ex)
{
  AlphaContext* context = static_cast<AlphaContext*>(ex);
  context->model->alphaGr(context->family, n, gr);
}


/**
 LOWER BOUND

 Lower bound of the log of the joint density of the data and the
 parameters (their priors, up to the normalizing constants of the
 normal densities), with mixed memberships and transition probabilities
 integrated out:

   E_q[log p(Y, Z, S | B, gamma, beta)] + H(q) + log prior,
   q = prod_t q(s_t) prod_dyads q(z) q(w).

 The terms of the block counts are evaluated at the expected counts,
 which the convexity of the log gamma function makes a lower bound of
 their expectation; those of the Markov chain are exact.

 Besides returning the bound, evaluating it re-derives alpha, theta,
 the blockmodel and gamma from the current parameter vectors, which
 the next E-step and the getters rely on.
 */

double MMModel::LB()
{
  //The objectives of the M-steps are averages per dyad and per node,
  //with their signs reversed; the bound adds them up as sums
  double res = -thetaLB(true, true) * N_DYAD;
  for(arma::uword f = 0; f < fam.size(); ++f){
    res -= alphaLB(f, true) * fam[f].N_NODE;
  }
  res += hmmLB();
  return res;
}


// Terms of the Markov chain in the lower bound: expected log probability
// of the sequence of states, transition probabilities integrated out,
// plus the entropy of q(S). With U_m. the number of periods before the
// last spent in state m and U_mn the number of transitions from m to n,
//   log p(S) = -log(M) + sum_m [lgamma(M eta) - lgamma(M eta + U_m.)]
//              + sum_m sum_n [lgamma(eta + U_mn) - lgamma(eta)].
// Under q the states of different periods are independent, so U_m. is a
// sum of independent indicators and U_mn a sum of indicators that depend
// only on two consecutive periods: their distributions are obtained by
// recursion over the periods.
double MMModel::hmmLB() const
{
  if(N_STATE < 2){
    return 0.0;
  }
  const double n_state = N_STATE;
  double res = -log(n_state);
  for(arma::uword t = 0; t < N_TIME; ++t){
    for(arma::uword m = 0; m < N_STATE; ++m){
      if(kappa_t(m, t) > 0.0){
        res -= kappa_t(m, t) * log(kappa_t(m, t));
      }
    }
  }
  if(N_TIME < 2){
    return res;
  }

  //f0[c], f1[c]: probability of a count of c so far, with the current
  //period outside (f0) or inside (f1) state m
  std::vector<double> f0(N_TIME), f1(N_TIME), g0(N_TIME), g1(N_TIME);
  double km, kn;
  for(arma::uword m = 0; m < N_STATE; ++m){
    //U_m.
    std::fill(f0.begin(), f0.end(), 0.0);
    f0[0] = 1.0;
    for(arma::uword t = 0; t < N_TIME - 1; ++t){
      km = kappa_t(m, t);
      for(arma::uword c = t + 1; c > 0; --c){
        f0[c] = f0[c] * (1.0 - km) + f0[c - 1] * km;
      }
      f0[0] *= (1.0 - km);
    }
    res += lgamma(n_state * eta);
    for(arma::uword c = 0; c < N_TIME; ++c){
      res -= f0[c] * lgamma(n_state * eta + c);
    }

    //U_mn
    for(arma::uword n = 0; n < N_STATE; ++n){
      std::fill(f0.begin(), f0.end(), 0.0);
      std::fill(f1.begin(), f1.end(), 0.0);
      f0[0] = 1.0 - kappa_t(m, 0);
      f1[0] = kappa_t(m, 0);
      for(arma::uword t = 1; t < N_TIME; ++t){
        km = kappa_t(m, t);
        kn = kappa_t(n, t);
        for(arma::uword c = 0; c <= t; ++c){
          if(m == n){
            //a transition is counted when the state stays in m
            g1[c] = f0[c] * km + ((c > 0) ? f1[c - 1] * km : 0.0);
            g0[c] = (f0[c] + f1[c]) * (1.0 - km);
          } else {
            //a transition is counted when the state moves from m to n
            g1[c] = (f0[c] + f1[c]) * km;
            g0[c] = f0[c] * (1.0 - km) + f1[c] * (1.0 - km - kn)
              + ((c > 0) ? f1[c - 1] * kn : 0.0);
          }
        }
        std::copy(g0.begin(), g0.begin() + t + 1, f0.begin());
        std::copy(g1.begin(), g1.begin() + t + 1, f1.begin());
      }
      for(arma::uword c = 0; c < N_TIME; ++c){
        res += (f0[c] + f1[c]) * lgamma(eta + c);
      }
      res -= lgamma(eta);
    }
  }
  return res;
}


/**
 VARIATIONAL UPDATE FOR KAPPA
 */

void MMModel::updateKappa()
{
  Rcpp::checkUserInterrupt();
  //With a single period there are no transitions to learn from
  if(N_TIME < 2){
    return;
  }
  //The node terms of every state, at the block counts of the E-step just made
  for(arma::uword f = 0; f < fam.size(); ++f){
    computeAlpha(f, true);
  }
  arma::vec kappa_vec(N_STATE, arma::fill::zeros);
  double res, log_denom, alpha_sum, count, prev_m;
  bool has_prev, has_next;
  for(arma::uword t = 0; t < N_TIME; ++t){
    has_prev = (t > 0);
    has_next = (t < (N_TIME - 1));

    //Leave the transitions into and out of period t out of the expected
    //counts, for every state, before any state is evaluated
    for(arma::uword m = 0; m < N_STATE; ++m){
      if(has_next){
        e_wm[m] -= kappa_t(m, t);
        for(arma::uword n = 0; n < N_STATE; ++n){
          e_wmn_t(n, m) -= kappa_t(m, t) * kappa_t(n, t + 1);
        }
      }
      if(has_prev){
        for(arma::uword n = 0; n < N_STATE; ++n){
          e_wmn_t(m, n) -= kappa_t(m, t) * kappa_t(n, t - 1);
        }
      }
    }

    for(arma::uword m = 0; m < N_STATE; ++m){
      res = 0.0;
      prev_m = has_prev ? kappa_t(m, t - 1) : 0.0;
      if(has_next){
        //Transition out of m, to the state of the next period. A sequence
        //that enters m from m and leaves it for m counts one more.
        res -= log(double(N_STATE) * eta + std::max(e_wm[m], 0.0));
        for(arma::uword n = 0; n < N_STATE; ++n){
          count = eta + std::max(e_wmn_t(n, m), 0.0);
          if(n == m){
            res += kappa_t(n, t + 1) * (prev_m * log(count + 1.0) + (1.0 - prev_m) * log(count));
          } else {
            res += kappa_t(n, t + 1) * log(count);
          }
        }
      }
      if(has_prev){
        //Transition into m, from the state of the previous period
        for(arma::uword n = 0; n < N_STATE; ++n){
          res += kappa_t(n, t - 1) * log(eta + std::max(e_wmn_t(m, n), 0.0));
        }
      }
      //All families share the same Markov chain
      alpha_sum = fam[0].alpha_term(m, t);
      for(arma::uword f = 1; f < fam.size(); ++f){
        alpha_sum += fam[f].alpha_term(m, t);
      }
      res += alpha_sum;
      kappa_vec[m] = res;
    }

    log_denom = logSumExp(kappa_vec);
    for(arma::uword m = 0; m < N_STATE; ++m){
      kappa_t(m, t) = exp(kappa_vec[m] - log_denom);
      if(!std::isfinite(kappa_t(m, t))){
        Rcpp::stop("Kappa value became NaN.");
      }
    }
    for(arma::uword m = 0; m < N_STATE; ++m){
      if(has_next){
        e_wm[m] += kappa_t(m, t);
        for(arma::uword n = 0; n < N_STATE; ++n){
          e_wmn_t(n, m) += kappa_t(m, t) * kappa_t(n, t + 1);
        }
      }
      if(has_prev){
        for(arma::uword n = 0; n < N_STATE; ++n){
          e_wmn_t(m, n) += kappa_t(m, t) * kappa_t(n, t - 1);
        }
      }
    }
  }
}


/**
 VARIATIONAL UPDATE FOR PHI
 */

// Update the block indicator of the sender (role = 0) or of the receiver
// (role = 1) of a dyad, given the indicator of the other end.
void MMModel::updatePhiInternal(arma::uword dyad, arma::uword role)
{
  const bool receiver = (role == 1);
  Family& fm = fam[fam_of_role[role]];
  const arma::uword node = node_id_dyad(dyad, role);
  const arma::uword t = time_id_dyad[dyad];
  const arma::uword n_own = receiver ? N_BLK_R : N_BLK_S;
  const arma::uword n_other = receiver ? N_BLK_S : N_BLK_R;
  //theta(h, g, dyad) is stored with receiver blocks (h) along rows
  const arma::uword own_stride = receiver ? 1 : N_BLK_R;
  const arma::uword other_stride = receiver ? N_BLK_R : 1;
  const double *theta_dyad = theta.slice_memptr(dyad);
  double *phi = receiver ? rec_phi.colptr(dyad) : send_phi.colptr(dyad);
  const double *phi_o = receiver ? send_phi.colptr(dyad) : rec_phi.colptr(dyad);
  double *new_c = fm.e_c_t.colptr(node);
  const double edge = y[dyad];
  const double n_trials = trials[dyad];

  double total = 0.0, old_val, res, te;
  for(arma::uword g = 0; g < n_own; ++g){
    old_val = phi[g];
    //Leave the dyad out of the node's expected counts
    new_c[g] -= phi[g];
    res = 0.0;
    for(arma::uword m = 0; m < N_STATE; ++m){
      res += kappa_t(m, t) * log(fm.alpha(g, node, m) + std::max(new_c[g], 0.0));
    }

    for(arma::uword h = 0; h < n_other; ++h){
      te = theta_dyad[g * own_stride + h * other_stride];
      res += phi_o[h] * (edge * log(te) + (n_trials - edge) * log(1.0 - te));
    }
    phi_log[g] = res;
    phi[g] = exp(res);
    if(!std::isfinite(phi[g])){
      //Jitter the previous value rather than stopping the fit
      phi[g] = old_val + R::runif(0,1);
    }
    total += phi[g];
  }

  //With many binomial trials every block can underflow to zero;
  //the same values are then normalized relative to the largest
  if(total == 0.0){
    const double max_log = *std::max_element(phi_log.begin(), phi_log.begin() + n_own);
    for(arma::uword g = 0; g < n_own; ++g){
      phi[g] = exp(phi_log[g] - max_log);
      total += phi[g];
    }
  }

  //Normalize phi to sum to 1
  //and store new value in c
  for(arma::uword g = 0; g < n_own; ++g){
    phi[g] /= total;
    new_c[g] += phi[g];
  }
}


void MMModel::updatePhi()
{
  arma::uword first, role;
  for(arma::uword d = 0; d < N_DYAD; ++d){
    //The order is drawn for every dyad, whether or not both ends are updated
    first = (phi_shuffle && !(R::runif(0, 1) < 0.5)) ? 1 : 0;
    Rcpp::checkUserInterrupt();

    for(arma::uword k = 0; k < 2; ++k){
      role = (k == 0) ? first : 1 - first;
      if(fam[fam_of_role[role]].node_est[node_id_dyad(d, role)]){
        updatePhiInternal(d, role);
      }
    }
  }
}


/**
 BATCH SAMPLER FOR STOCHASTIC VI
 */

void MMModel::sampleDyads(arma::uword iter)
{
  // Sample nodes for stochastic variational update (batch sizes
  // and node lists were checked when the model was built)
  if(N_TIME < 2){
    for(arma::uword f = 0; f < fam.size(); ++f){
      fam[f].node_batch = arma::randperm(fam[f].N_NODE, fam[f].n_nodes_batch[0]);
    }
  } else { // N_TIME  >= 2
    arma::uvec node_batch_t;
    std::vector<arma::uword> ind(fam.size(), 0);
    for(arma::uword t = 0; t < N_TIME; ++t){
      for(arma::uword f = 0; f < fam.size(); ++f){
        Family& fm = fam[f];
        node_batch_t = arma::randperm(fm.n_nodes_time[t], fm.n_nodes_batch[t]);
        for(arma::uword p = 0; p < fm.n_nodes_batch[t]; ++p){
          fm.node_batch[ind[f]] = fm.node_id_period[t][node_batch_t[p]];
          ++ind[f];
        }
      }
    }
  }

  for(arma::uword f = 0; f < fam.size(); ++f){
    Family& fm = fam[f];
    fm.node_in_batch.zeros();
    for(arma::uword i = 0; i < fm.node_batch.n_elem; ++i){
      fm.node_in_batch[fm.node_batch[i]] = 1;
    }
  }

  const Family& send_fam = fam[fam_of_role[0]];
  const Family& rec_fam = fam[fam_of_role[1]];
  for(arma::uword d = 0; d < N_DYAD; ++d){
    dyad_in_batch[d] = ((send_fam.node_in_batch[node_id_dyad(d, 0)] == 1)
                          || (rec_fam.node_in_batch[node_id_dyad(d, 1)] == 1)) ? 1 : 0;
  }

  reweightFactor = (1. * N_DYAD) / arma::sum(dyad_in_batch);
  //Share of dyads in the batch, by period, relative to the overall share
  //(exactly one when the shares are equal)
  arma::uvec n_batch_time(N_TIME, arma::fill::zeros);
  for(arma::uword d = 0; d < N_DYAD; ++d){
    n_batch_time[time_id_dyad[d]] += dyad_in_batch[d];
  }
  for(arma::uword t = 0; t < N_TIME; ++t){
    dyad_weight[t] = (n_batch_time[t] > 0) ? ((1. * n_dyads_time[t]) / n_batch_time[t]) / reweightFactor : 1.0;
  }
  step_size = 1.0 / pow(delay + iter, forget_rate);
}


/**
 CONVERGENCE CHECKER

 Converged when no monadic coefficient, blockmodel entry or dyadic
 coefficient moved by more than the tolerance since the previous iteration.
 */

bool MMModel::convCheck(const std::vector<arma::cube>& beta_old,
                        const arma::mat& b_old,
                        const arma::vec& gamma_old,
                        double tol) const
{
  for(arma::uword f = 0; f < fam.size(); ++f){
    const arma::cube& beta_new = fam[f].beta;
    for(arma::uword i = 0; i < beta_new.n_elem; ++i){
      if(fabs(beta_new[i] - beta_old[f][i]) > tol){
        return false;
      }
    }
  }
  for(arma::uword i = 0; i < b_t.n_elem; ++i){
    if(fabs(b_t[i] - b_old[i]) > tol){
      return false;
    }
  }
  for(arma::uword i = 0; i < gamma.n_elem; ++i){
    if(fabs(gamma[i] - gamma_old[i]) > tol){
      return false;
    }
  }
  return true;
}


/**
 GETTER FUNCTIONS
 */

arma::uword MMModel::nFamilies() const
{
  return static_cast<arma::uword>(fam.size());
}

const arma::mat& MMModel::getB() const
{
  return b_t;
}

const arma::cube& MMModel::getBeta(arma::uword f) const
{
  return fam[f].beta;
}

// Posterior mean mixed-memberships of the nodes of a family; nodes
// with fixed memberships keep their (normalized) expected counts.
arma::mat MMModel::getPostMM(arma::uword f) const
{
  const Family& fm = fam[f];
  arma::mat res(fm.N_BLK, fm.N_NODE);
  arma::vec e_alpha(fm.N_BLK);
  double row_total;
  for(arma::uword p = 0; p < fm.N_NODE; ++p){
    if(fm.node_est[p]){
      e_alpha.zeros();
      row_total = 0.0;
      for(arma::uword g = 0; g < fm.N_BLK; ++g){
        for(arma::uword m = 0; m < N_STATE; ++m){
          e_alpha[g] += fm.alpha(g, p, m) * kappa_t(m, fm.time_id_node[p]);
        }
        row_total += e_alpha[g] + fm.e_c_t(g, p);
      }
      for(arma::uword g = 0; g < fm.N_BLK; ++g){
        res(g, p) = (e_alpha[g] + fm.e_c_t(g, p)) / row_total;
      }
    } else {
      res.col(p) = fm.e_c_t.col(p) / arma::sum(fm.e_c_t.col(p));
    }
  }
  return res;
}

arma::mat MMModel::getC(arma::uword f) const
{
  return fam[f].e_c_t.t();
}

const arma::mat& MMModel::getPhi(bool send) const
{
  return send ? send_phi : rec_phi;
}

const arma::uvec& MMModel::getN(arma::uword f) const
{
  return fam[f].tot_nodes;
}

const arma::vec& MMModel::getGamma() const
{
  return gamma;
}

const arma::mat& MMModel::getKappa() const
{
  return kappa_t;
}

// Transition kernel of the Markov chain (columns are origin
// states); all zeros when the model has no dynamics.
arma::mat MMModel::getWmn() const
{
  arma::mat res(N_STATE, N_STATE, arma::fill::zeros);
  if((N_TIME > 1) && (N_STATE > 1)){
    double row_total;
    for(arma::uword c = 0; c < N_STATE; ++c){
      row_total = 0.0;
      for(arma::uword r = 0; r < N_STATE; ++r){
        row_total += eta + e_wmn_t(r, c);
      }
      for(arma::uword r = 0; r < N_STATE; ++r){
        res(r, c) = (eta + e_wmn_t(r, c)) / row_total;
      }
    }
  }
  return res;
}
