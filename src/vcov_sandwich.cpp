#include <RcppArmadillo.h>
#include <vector>
#include <cmath>
#include <algorithm>

/*
 Compiled parts of the sandwich and profile covariance matrices of a fitted
 model (see .vcovSandwich() in R/vcov_sandwich.R): the E-step at given
 coefficients, started from given probabilities of the group indicators, and
 the sums over dyads behind the derivative of the M-step scores along the
 solution of the E-step. The estimation routine (MMModel) is not used and
 not changed.

 Notation. A dyad d has a sender s and a receiver r, nodes of the family of
 their role. phi (one value per group of the sender's family) and omega (per
 group of the receiver's family) are the probabilities of the two group
 indicators of the dyad, and c the counts of a node: the sum of the
 probabilities of all its indicators. The cell (g, h) of a dyad has
 linear predictor block(g, h) + lin_dyad[d], and log likelihood ell(g, h).
 The E-step of MMModel::updatePhiInternal() has the fixed point

   phi[g]   prop. to exp(lw_s(g, c_s[g] - phi[g])   + sum_h omega[h] ell(g, h))
   omega[h] prop. to exp(lw_r(h, c_r[h] - omega[h]) + sum_g phi[g]   ell(g, h))
   lw_p(g, c) = sum_m kappa(m, p) log(alpha(g, p, m) + c),

 with m the hidden Markov states and kappa their probabilities in the period
 of the node. Nodes with fixed memberships keep their probabilities.
 */

namespace {

// A family of nodes: senders and receivers of a one-mode network are the same family
struct Fam {
  arma::cube alpha;    // groups x nodes x states
  arma::mat kappa;     // states x nodes: state probabilities in the period of each node
  arma::uvec est;      // nodes: 0 for nodes with fixed memberships
  arma::mat x_t;       // predictors x nodes (derivatives only)
  arma::mat counts;    // groups x nodes
  arma::uword K, N, S;
};

std::vector<Fam> makeFams(const Rcpp::List& alpha, const Rcpp::List& kappa, const Rcpp::List& node_est)
{
  const arma::uword n_fam = static_cast<arma::uword>(alpha.size());
  if((n_fam < 1) || (n_fam > 2) || (static_cast<arma::uword>(kappa.size()) != n_fam)
       || (static_cast<arma::uword>(node_est.size()) != n_fam)){
    Rcpp::stop("Node-level inputs need one element per node family.");
  }
  std::vector<Fam> fam(n_fam);
  for(arma::uword f = 0; f < n_fam; ++f){
    fam[f].alpha = Rcpp::as<arma::cube>(alpha[f]);
    fam[f].kappa = Rcpp::as<arma::mat>(kappa[f]);
    fam[f].est = Rcpp::as<arma::uvec>(node_est[f]);
    fam[f].K = fam[f].alpha.n_rows;
    fam[f].N = fam[f].alpha.n_cols;
    fam[f].S = fam[f].alpha.n_slices;
    if((fam[f].kappa.n_rows != fam[f].S) || (fam[f].kappa.n_cols != fam[f].N) || (fam[f].est.n_elem != fam[f].N)){
      Rcpp::stop("State probabilities and estimation flags must match the nodes of their family.");
    }
    fam[f].counts.zeros(fam[f].K, fam[f].N);
  }
  return fam;
}

// Zero-based positions as they arrive from R, which must not be negative
arma::umat positions(const arma::imat& signed_pos)
{
  if((signed_pos.n_elem > 0) && (signed_pos.min() < 0)){
    Rcpp::stop("Positions of nodes and of blockmodel parameters must not be negative.");
  }
  return arma::conv_to<arma::umat>::from(signed_pos);
}

void checkDyads(const std::vector<Fam>& fam, const arma::mat& send_phi, const arma::mat& rec_phi,
                const arma::vec& y, const arma::vec& trials, const arma::vec& lin_dyad,
                const arma::mat& block, const arma::umat& node_id)
{
  const Fam& sf = fam.front();
  const Fam& rf = fam.back();
  const arma::uword n_dyad = y.n_elem;
  if((send_phi.n_cols != n_dyad) || (rec_phi.n_cols != n_dyad) || (trials.n_elem != n_dyad)
       || (lin_dyad.n_elem != n_dyad) || (node_id.n_rows != n_dyad) || (node_id.n_cols != 2)){
    Rcpp::stop("Dyad-level inputs must have one element per dyad.");
  }
  if((send_phi.n_rows != sf.K) || (rec_phi.n_rows != rf.K) || (block.n_rows != sf.K) || (block.n_cols != rf.K)){
    Rcpp::stop("Numbers of groups differ between inputs.");
  }
  for(arma::uword d = 0; d < n_dyad; ++d){
    if((node_id(d, 0) >= sf.N) || (node_id(d, 1) >= rf.N)){
      Rcpp::stop("A dyad refers to a node that is not in its node family.");
    }
  }
}

// Counts of every node: the sum of the probabilities of its indicators
void setCounts(std::vector<Fam>& fam, const arma::mat& send_phi, const arma::mat& rec_phi,
               const arma::umat& node_id)
{
  Fam& sf = fam.front();
  Fam& rf = fam.back();
  for(Fam& fm : fam){
    fm.counts.zeros();
  }
  for(arma::uword d = 0; d < send_phi.n_cols; ++d){
    double *cs = sf.counts.colptr(node_id(d, 0));
    for(arma::uword g = 0; g < sf.K; ++g){
      cs[g] += send_phi(g, d);
    }
    double *cr = rf.counts.colptr(node_id(d, 1));
    for(arma::uword h = 0; h < rf.K; ++h){
      cr[h] += rec_phi(h, d);
    }
  }
}

// Log likelihood of a dyad with `y` successes in `n` trials at linear predictor `eta`
inline double logLik(double y, double n, double eta)
{
  return y * eta - n * (std::max(eta, 0.0) + std::log1p(std::exp(-std::fabs(eta))));
}

// The update of the indicator of one end of a dyad. `p` holds its probabilities and `o`
// those of the other end; `c` the counts of its node, the dyad included; cell (g, h) of
// `ell` is at g * stride_own + h * stride_oth, with g the group of this end. The new
// probabilities are left in `work`. If `store`, they also replace `p`, and `c` follows.
// Returns the largest change of a probability.
double updateRole(const Fam& fm, arma::uword node, arma::uword n_oth, const double *ell,
                  arma::uword stride_own, arma::uword stride_oth,
                  double *p, const double *o, double *c, bool store, std::vector<double>& work)
{
  double res, c_left, top = 0.0, total = 0.0, change = 0.0;
  for(arma::uword g = 0; g < fm.K; ++g){
    //Leave the dyad out of the node's counts
    c_left = std::max(c[g] - p[g], 0.0);
    res = 0.0;
    for(arma::uword m = 0; m < fm.S; ++m){
      res += fm.kappa(m, node) * std::log(fm.alpha(g, node, m) + c_left);
    }
    for(arma::uword h = 0; h < n_oth; ++h){
      res += o[h] * ell[g * stride_own + h * stride_oth];
    }
    work[g] = res;
    if((g == 0) || (res > top)){
      top = res;
    }
  }
  for(arma::uword g = 0; g < fm.K; ++g){
    work[g] = std::exp(work[g] - top);
    total += work[g];
  }
  for(arma::uword g = 0; g < fm.K; ++g){
    work[g] /= total;
    change = std::max(change, std::fabs(work[g] - p[g]));
    if(store){
      c[g] = (c[g] - p[g]) + work[g];
      p[g] = work[g];
    }
  }
  return change;
}

// One pass over the dyads, sender first: with `store`, a sweep of the E-step in the
// order of MMModel::updatePhi(); without, the largest violation of its fixed-point
// equations at the given probabilities. `ell` holds the log likelihood of the cells of
// every dyad (sender groups first), one column per dyad.
double sweep(std::vector<Fam>& fam, arma::mat& send_phi, arma::mat& rec_phi, const arma::mat& ell,
             const arma::umat& node_id, bool store, std::vector<double>& work)
{
  Fam& sf = fam.front();
  Fam& rf = fam.back();
  double change = 0.0;
  for(arma::uword d = 0; d < send_phi.n_cols; ++d){
    const arma::uword s = node_id(d, 0), r = node_id(d, 1);
    if(sf.est[s]){
      change = std::max(change, updateRole(sf, s, rf.K, ell.colptr(d), 1, sf.K, send_phi.colptr(d),
                                           rec_phi.colptr(d), sf.counts.colptr(s), store, work));
    }
    if(rf.est[r]){
      change = std::max(change, updateRole(rf, r, sf.K, ell.colptr(d), sf.K, 1, rec_phi.colptr(d),
                                           send_phi.colptr(d), rf.counts.colptr(r), store, work));
    }
  }
  return change;
}

// Solves a x = b in place for the `n_rhs` right-hand sides in the columns of `b` (both
// row-major, `a` n by n): Gaussian elimination with partial pivoting. False if singular.
bool solveSmall(std::vector<double>& a, std::vector<double>& b, arma::uword n, arma::uword n_rhs)
{
  for(arma::uword k = 0; k < n; ++k){
    arma::uword piv = k;
    for(arma::uword i = k + 1; i < n; ++i){
      if(std::fabs(a[i * n + k]) > std::fabs(a[piv * n + k])){
        piv = i;
      }
    }
    if(!(std::fabs(a[piv * n + k]) > 0.0) || !std::isfinite(a[piv * n + k])){
      return false;
    }
    if(piv != k){
      std::swap_ranges(a.begin() + k * n, a.begin() + (k + 1) * n, a.begin() + piv * n);
      std::swap_ranges(b.begin() + k * n_rhs, b.begin() + (k + 1) * n_rhs, b.begin() + piv * n_rhs);
    }
    for(arma::uword i = k + 1; i < n; ++i){
      const double mult = a[i * n + k] / a[k * n + k];
      if(mult != 0.0){
        for(arma::uword j = k; j < n; ++j){
          a[i * n + j] -= mult * a[k * n + j];
        }
        for(arma::uword j = 0; j < n_rhs; ++j){
          b[i * n_rhs + j] -= mult * b[k * n_rhs + j];
        }
      }
    }
  }
  for(arma::uword k = n; k-- > 0;){
    for(arma::uword j = 0; j < n_rhs; ++j){
      double v = b[k * n_rhs + j];
      for(arma::uword i = k + 1; i < n; ++i){
        v -= a[k * n + i] * b[i * n_rhs + j];
      }
      b[k * n_rhs + j] = v / a[k * n + k];
    }
  }
  return true;
}

} // namespace


// E-step at given coefficients, from given probabilities of the group indicators:
// sweeps over the dyads until no probability changes by more than `tol` in a sweep, or
// `max_sweeps` of them. `block` has the groups of senders along rows; `lin_dyad` is the
// part of the linear predictor of each dyad that comes from its predictors; `node_pos`
// holds the zero-based positions of sender and receiver in their families. `alpha`,
// `kappa` and `node_est` are lists with one element per family of nodes (see Fam).
// [[Rcpp::export(name = ".estepSweeps", rng = false)]]
Rcpp::List estepSweeps(arma::mat send_phi, arma::mat rec_phi,
                       const arma::vec& y, const arma::vec& trials, const arma::vec& lin_dyad,
                       const arma::mat& block, const arma::imat& node_pos,
                       const Rcpp::List& alpha, const Rcpp::List& kappa, const Rcpp::List& node_est,
                       double tol, int max_sweeps)
{
  const arma::umat node_id = positions(node_pos);
  std::vector<Fam> fam = makeFams(alpha, kappa, node_est);
  checkDyads(fam, send_phi, rec_phi, y, trials, lin_dyad, block, node_id);
  const arma::uword n_dyad = y.n_elem, n_cell = block.n_elem;

  arma::mat ell(n_cell, n_dyad);
  for(arma::uword d = 0; d < n_dyad; ++d){
    for(arma::uword k = 0; k < n_cell; ++k){
      ell(k, d) = logLik(y[d], trials[d], block[k] + lin_dyad[d]);
    }
  }

  std::vector<double> work(std::max(block.n_rows, block.n_cols));
  setCounts(fam, send_phi, rec_phi, node_id);
  const double resid_before = sweep(fam, send_phi, rec_phi, ell, node_id, false, work);
  double change = resid_before;
  int n_sweeps = 0;
  while((n_sweeps < max_sweeps) && (change > tol)){
    Rcpp::checkUserInterrupt();
    change = sweep(fam, send_phi, rec_phi, ell, node_id, true, work);
    ++n_sweeps;
  }
  //Counts without the rounding accumulated over the sweeps
  setCounts(fam, send_phi, rec_phi, node_id);
  const double resid_after = sweep(fam, send_phi, rec_phi, ell, node_id, false, work);

  Rcpp::List counts(fam.size());
  for(arma::uword f = 0; f < fam.size(); ++f){
    counts[f] = fam[f].counts;
  }
  return Rcpp::List::create(Rcpp::Named("send_phi") = send_phi,
                            Rcpp::Named("rec_phi") = rec_phi,
                            Rcpp::Named("counts") = counts,
                            Rcpp::Named("sweeps") = n_sweeps,
                            Rcpp::Named("change") = change,
                            Rcpp::Named("resid_before") = resid_before,
                            Rcpp::Named("resid_after") = resid_after);
}


/*
 Sums over dyads for the derivative of the M-step scores along the solution of
 the E-step, at probabilities that solve it.

 Unknowns of the E-step: v_d = (phi_d, omega_d) for every dyad and the counts c
 of every node and group ("slots": families in order, group within node), tied
 by c = sum of the probabilities. Write (a, b) for the exponents of the two
 updates of a dyad, Sig for the Jacobian of its two softmax functions (zero for
 an end with fixed memberships), and q for the derivative of lw with respect
 to the count. Differentiating v = softmax(a, b),

   D dv = Sig (Qd dc + Jt dtheta),   D = I - Sig d(a, b)/dv,

 with Qd = diag(q) acting on the slots of the two nodes and Jt = d(a, b)/dtheta.
 With R = D^-1 Sig and P the placement of v_d on the slots of its nodes,

   (I - Mc) dc = G dtheta,   Mc = sum_d P' R Qd P,   G = sum_d P' R Jt.

 The score of the blockmodel and of the dyadic coefficients is a sum over dyads
 of U_d(v_d, theta), and dU_d/dv is the transpose of the columns of Jt for
 those parameters (Jt2), so its derivative along the solution is

   Hth + H2 + L (I - Mc)^-1 G,   H2 = sum_d Jt2' R Jt,   L = sum_d Jt2' R Qd P,

 with Hth its derivative at fixed probabilities (prior left out). The parameters
 are ordered: monadic coefficients (family, state, group, predictor), blockmodel
 (`par_pos` gives the zero-based parameter of each cell), dyadic coefficients.

 Returns I - Mc (`IMc`), G, H2, L, Hth, the sum over dyads of U_d (`score`)
 and of U_d U_d' (`Vth`), and the largest violation of the fixed-point
 equations (`resid`).
 */
// [[Rcpp::export(name = ".sandwichDyads", rng = false)]]
Rcpp::List sandwichDyads(const arma::mat& send_phi, const arma::mat& rec_phi,
                         const arma::vec& y, const arma::vec& trials, const arma::vec& lin_dyad,
                         const arma::mat& z_t, const arma::mat& block, const arma::imat& par_pos,
                         const arma::imat& node_pos,
                         const Rcpp::List& alpha, const Rcpp::List& kappa, const Rcpp::List& node_est,
                         const Rcpp::List& x_t)
{
  const arma::umat node_id = positions(node_pos), par_ind = positions(par_pos);
  std::vector<Fam> fam = makeFams(alpha, kappa, node_est);
  checkDyads(fam, send_phi, rec_phi, y, trials, lin_dyad, block, node_id);
  if(static_cast<arma::uword>(x_t.size()) != fam.size()){
    Rcpp::stop("Node-level inputs need one element per node family.");
  }
  const arma::uword n_dyad = y.n_elem, n_fam = fam.size();
  const arma::uword Ks = fam.front().K, Kr = fam.back().K, Kt = Ks + Kr, S = fam.front().S;
  const arma::uword Q = z_t.n_rows;
  if((par_ind.n_rows != Ks) || (par_ind.n_cols != Kr) || ((Q > 0) && (z_t.n_cols != n_dyad))){
    Rcpp::stop("Blockmodel parameters or dyadic predictors do not match the model.");
  }
  const arma::uword nB = par_ind.max() + 1;

  //Positions of the counts of each family among the slots, and of its coefficients
  std::vector<arma::uword> off_c(n_fam), off_b(n_fam);
  arma::uword nc = 0, nbeta = 0;
  for(arma::uword f = 0; f < n_fam; ++f){
    fam[f].x_t = Rcpp::as<arma::mat>(x_t[f]);
    if((fam[f].x_t.n_cols != fam[f].N) || (fam[f].S != S)){
      Rcpp::stop("Monadic predictors or states do not match the nodes of their family.");
    }
    off_c[f] = nc;
    off_b[f] = nbeta;
    nc += fam[f].N * fam[f].K;
    nbeta += fam[f].x_t.n_rows * fam[f].K * S;
  }
  const arma::uword fs = 0, fr = n_fam - 1;
  const Fam& sf = fam[fs];
  const Fam& rf = fam[fr];
  const arma::uword Ps = sf.x_t.n_rows, Pr = rf.x_t.n_rows;
  const arma::uword nth = nB + Q, np = nbeta + nth;
  //Local coordinates of the parameters that a dyad depends on: one per group and state
  //of each end (they stand for the monadic coefficients of that group and state, through
  //the predictors of the node), the blockmodel parameters, and one for all dyadic
  //coefficients (through the predictors of the dyad)
  const arma::uword nl_s = Ks * S, nl_b = (Ks + Kr) * S, nl = nl_b + nB + 1, nl2 = nB + 1;

  setCounts(fam, send_phi, rec_phi, node_id);

  arma::mat Mc(nc, nc, arma::fill::zeros), G(nc, np, arma::fill::zeros),
    H2(nth, np, arma::fill::zeros), L(nth, nc, arma::fill::zeros),
    Hth(nth, nth, arma::fill::zeros), Vth(nth, nth, arma::fill::zeros);
  arma::vec score(nth, arma::fill::zeros);
  double resid = 0.0;

  std::vector<double> ell(Ks * Kr), res(Ks * Kr), wt(Ks * Kr), q(Kt), sig(Kt * Kt), dmat(Kt * Kt),
    rmat(Kt * Kt), jloc(Kt * nl), rj(Kt * nl), jr(nl2 * Kt), h2loc(nl2 * nl), ws(nl_b),
    uloc(nl2), wloc(nB), work(std::max(Ks, Kr)), ptmp(std::max(Ks, Kr));
  std::vector<arma::uword> slot(Kt);
  const double *z = nullptr;

  //Adds v times the parameters behind local coordinate l to row `row` of `mat`
  //(columns: all parameters)
  arma::uword s = 0, r = 0;
  auto addCols = [&](arma::mat& mat, arma::uword row, arma::uword l, double v){
    if(v == 0.0){
      return;
    }
    if(l < nl_s){
      const arma::uword base = off_b[fs] + l * Ps;
      const double *x = sf.x_t.colptr(s);
      for(arma::uword k = 0; k < Ps; ++k){
        mat(row, base + k) += v * x[k];
      }
    } else if(l < nl_b){
      const arma::uword base = off_b[fr] + (l - nl_s) * Pr;
      const double *x = rf.x_t.colptr(r);
      for(arma::uword k = 0; k < Pr; ++k){
        mat(row, base + k) += v * x[k];
      }
    } else if(l < nl_b + nB){
      mat(row, nbeta + (l - nl_b)) += v;
    } else {
      for(arma::uword k = 0; k < Q; ++k){
        mat(row, nbeta + nB + k) += v * z[k];
      }
    }
  };

  for(arma::uword d = 0; d < n_dyad; ++d){
    if((d % 4096) == 0){
      Rcpp::checkUserInterrupt();
    }
    s = node_id(d, 0);
    r = node_id(d, 1);
    const double *phi = send_phi.colptr(d);
    const double *om = rec_phi.colptr(d);
    z = (Q > 0) ? z_t.colptr(d) : nullptr;
    const bool est_s = sf.est[s] != 0, est_r = rf.est[r] != 0;

    //Cells of the dyad: log likelihood, its derivative and minus its second derivative
    //with respect to the linear predictor
    for(arma::uword k = 0; k < Ks * Kr; ++k){
      const double eta = block[k] + lin_dyad[d];
      const double prob = 1.0 / (1.0 + std::exp(-eta));
      ell[k] = logLik(y[d], trials[d], eta);
      res[k] = y[d] - trials[d] * prob;
      wt[k] = trials[d] * prob * (1.0 - prob);
    }

    //Violation of the fixed-point equations
    if(est_s){
      std::copy(phi, phi + Ks, ptmp.begin());
      resid = std::max(resid, updateRole(sf, s, Kr, ell.data(), 1, Ks, ptmp.data(), om,
                                         fam[fs].counts.colptr(s), false, work));
    }
    if(est_r){
      std::copy(om, om + Kr, ptmp.begin());
      resid = std::max(resid, updateRole(rf, r, Ks, ell.data(), Ks, 1, ptmp.data(), phi,
                                         fam[fr].counts.colptr(r), false, work));
    }

    //Derivatives of the log weights of the two nodes: with respect to their counts (q)
    //and to the linear predictor of each group and state (ws)
    for(arma::uword i = 0; i < Kt; ++i){
      const bool send = i < Ks;
      const Fam& fm = send ? sf : rf;
      const arma::uword node = send ? s : r, g = send ? i : i - Ks;
      const double c_left = std::max(fm.counts(g, node) - (send ? phi[g] : om[g]), 0.0);
      slot[i] = (send ? off_c[fs] : off_c[fr]) + node * fm.K + g;
      q[i] = 0.0;
      for(arma::uword m = 0; m < S; ++m){
        const double a = fm.alpha(g, node, m), share = fm.kappa(m, node) / (a + c_left);
        q[i] += share;
        ws[(send ? 0 : nl_s) + m * fm.K + g] = share * a;
      }
    }

    //Sig, and D = I - Sig d(a, b)/dv
    std::fill(sig.begin(), sig.end(), 0.0);
    std::fill(dmat.begin(), dmat.end(), 0.0);
    for(arma::uword g = 0; g < Ks; ++g){
      for(arma::uword g2 = 0; g2 < Ks; ++g2){
        sig[g * Kt + g2] = est_s ? phi[g] * ((g == g2 ? 1.0 : 0.0) - phi[g2]) : 0.0;
      }
    }
    for(arma::uword h = 0; h < Kr; ++h){
      for(arma::uword h2 = 0; h2 < Kr; ++h2){
        sig[(Ks + h) * Kt + Ks + h2] = est_r ? om[h] * ((h == h2 ? 1.0 : 0.0) - om[h2]) : 0.0;
      }
    }
    for(arma::uword g = 0; g < Ks; ++g){
      for(arma::uword g2 = 0; g2 < Ks; ++g2){
        dmat[g * Kt + g2] = (g == g2 ? 1.0 : 0.0) + sig[g * Kt + g2] * q[g2];
      }
      for(arma::uword h = 0; h < Kr; ++h){
        double v = 0.0;
        for(arma::uword g2 = 0; g2 < Ks; ++g2){
          v += sig[g * Kt + g2] * ell[g2 + h * Ks];
        }
        dmat[g * Kt + Ks + h] = -v;
      }
    }
    for(arma::uword h = 0; h < Kr; ++h){
      for(arma::uword h2 = 0; h2 < Kr; ++h2){
        dmat[(Ks + h) * Kt + Ks + h2] = (h == h2 ? 1.0 : 0.0) + sig[(Ks + h) * Kt + Ks + h2] * q[Ks + h2];
      }
      for(arma::uword g = 0; g < Ks; ++g){
        double v = 0.0;
        for(arma::uword h2 = 0; h2 < Kr; ++h2){
          v += sig[(Ks + h) * Kt + Ks + h2] * ell[g + h2 * Ks];
        }
        dmat[(Ks + h) * Kt + g] = -v;
      }
    }
    //R = D^-1 Sig
    rmat = sig;
    if(!solveSmall(dmat, rmat, Kt, Kt)){
      Rcpp::stop("The equations of the E-step of dyad %d cannot be differentiated: their Jacobian is singular.",
                 static_cast<int>(d + 1));
    }

    //Jt in local coordinates (rows: phi, omega), and the blockmodel terms of the scores
    std::fill(jloc.begin(), jloc.end(), 0.0);
    std::fill(uloc.begin(), uloc.end(), 0.0);
    std::fill(wloc.begin(), wloc.end(), 0.0);
    double w_all = 0.0;
    for(arma::uword g = 0; g < Ks; ++g){
      for(arma::uword m = 0; m < S; ++m){
        jloc[g * nl + m * Ks + g] = ws[m * Ks + g];
      }
    }
    for(arma::uword h = 0; h < Kr; ++h){
      for(arma::uword m = 0; m < S; ++m){
        jloc[(Ks + h) * nl + nl_s + m * Kr + h] = ws[nl_s + m * Kr + h];
      }
    }
    for(arma::uword g = 0; g < Ks; ++g){
      for(arma::uword h = 0; h < Kr; ++h){
        const arma::uword cell = g + h * Ks, par = par_ind(g, h);
        const double to_send = om[h] * res[cell], to_rec = phi[g] * res[cell];
        jloc[g * nl + nl_b + par] += to_send;
        jloc[g * nl + nl_b + nB] += to_send;
        jloc[(Ks + h) * nl + nl_b + par] += to_rec;
        jloc[(Ks + h) * nl + nl_b + nB] += to_rec;
        uloc[par] += phi[g] * to_send;
        uloc[nB] += phi[g] * to_send;
        wloc[par] += phi[g] * om[h] * wt[cell];
        w_all += phi[g] * om[h] * wt[cell];
      }
    }

    //R Jt and Jt2' R, then Jt2' R Jt
    for(arma::uword i = 0; i < Kt; ++i){
      for(arma::uword l = 0; l < nl; ++l){
        double v = 0.0;
        for(arma::uword j = 0; j < Kt; ++j){
          v += rmat[i * Kt + j] * jloc[j * nl + l];
        }
        rj[i * nl + l] = v;
      }
    }
    for(arma::uword a = 0; a < nl2; ++a){
      for(arma::uword j = 0; j < Kt; ++j){
        double v = 0.0;
        for(arma::uword i = 0; i < Kt; ++i){
          v += jloc[i * nl + nl_b + a] * rmat[i * Kt + j];
        }
        jr[a * Kt + j] = v;
      }
      for(arma::uword l = 0; l < nl; ++l){
        double v = 0.0;
        for(arma::uword i = 0; i < Kt; ++i){
          v += jloc[i * nl + nl_b + a] * rj[i * nl + l];
        }
        h2loc[a * nl + l] = v;
      }
    }

    //Sums over dyads
    for(arma::uword i = 0; i < Kt; ++i){
      for(arma::uword j = 0; j < Kt; ++j){
        Mc(slot[i], slot[j]) += rmat[i * Kt + j] * q[j];
      }
      for(arma::uword l = 0; l < nl; ++l){
        addCols(G, slot[i], l, rj[i * nl + l]);
      }
    }
    for(arma::uword a = 0; a < nB; ++a){
      for(arma::uword l = 0; l < nl; ++l){
        addCols(H2, a, l, h2loc[a * nl + l]);
      }
      for(arma::uword j = 0; j < Kt; ++j){
        L(a, slot[j]) += jr[a * Kt + j] * q[j];
      }
      score[a] += uloc[a];
      Hth(a, a) -= wloc[a];
      for(arma::uword b = 0; b < nB; ++b){
        Vth(a, b) += uloc[a] * uloc[b];
      }
    }
    for(arma::uword k = 0; k < Q; ++k){
      const arma::uword row = nB + k;
      for(arma::uword l = 0; l < nl; ++l){
        addCols(H2, row, l, z[k] * h2loc[nB * nl + l]);
      }
      for(arma::uword j = 0; j < Kt; ++j){
        L(row, slot[j]) += z[k] * jr[nB * Kt + j] * q[j];
      }
      score[row] += z[k] * uloc[nB];
      for(arma::uword a = 0; a < nB; ++a){
        Hth(a, row) -= z[k] * wloc[a];
        Hth(row, a) -= z[k] * wloc[a];
        Vth(a, row) += z[k] * uloc[a] * uloc[nB];
        Vth(row, a) += z[k] * uloc[a] * uloc[nB];
      }
      for(arma::uword k2 = 0; k2 < Q; ++k2){
        Hth(row, nB + k2) -= z[k] * z[k2] * w_all;
        Vth(row, nB + k2) += z[k] * z[k2] * uloc[nB] * uloc[nB];
      }
    }
  }

  //The matrix of the count system, I - Mc, in place
  for(arma::uword j = 0; j < nc; ++j){
    for(arma::uword i = 0; i < nc; ++i){
      Mc(i, j) = ((i == j) ? 1.0 : 0.0) - Mc(i, j);
    }
  }

  return Rcpp::List::create(Rcpp::Named("IMc") = Mc,
                            Rcpp::Named("G") = G,
                            Rcpp::Named("H2") = H2,
                            Rcpp::Named("L") = L,
                            Rcpp::Named("Hth") = Hth,
                            Rcpp::Named("Vth") = Vth,
                            Rcpp::Named("score") = score,
                            Rcpp::Named("resid") = resid);
}
