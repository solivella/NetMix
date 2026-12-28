#include "AuxFuns.h"

double logSumExp(const arma::vec& invec)
{
  double offset = *std::max_element(invec.begin(), invec.end());
  double res = std::accumulate(invec.begin(), invec.end(),
                               0.0,
                               [&offset](double a, const double b){
                                 return a + exp(b - offset);
                               });
  return offset + log(res);
}

/**
 OBJECTIVE OF THE MONADIC COEFFICIENTS AND ITS GRADIENT
 */

arma::cube alphaFromBeta(const arma::mat& x_t, const arma::cube& beta)
{
  const arma::uword N_NODE = x_t.n_cols, N_PRED = x_t.n_rows,
    N_BLK = beta.n_cols, N_STATE = beta.n_slices;
  arma::cube alpha(N_BLK, N_NODE, N_STATE, arma::fill::zeros);
  double linpred;
  for(arma::uword m = 0; m < N_STATE; ++m){
    for(arma::uword p = 0; p < N_NODE; ++p){
      for(arma::uword g = 0; g < N_BLK; ++g){
        linpred = 0.0;
        for(arma::uword x = 0; x < N_PRED; ++x){
          linpred += x_t(x, p) * beta(x, g, m);
        }
        alpha(g, p, m) = exp(linpred);
      }
    }
  }
  return alpha;
}

double alphaObjective(const arma::cube& alpha, const arma::mat& c_t, const arma::uvec& tot_nodes,
                      const arma::uvec& t_id, const arma::mat& weight, const arma::uvec* in_batch, double scale,
                      const arma::cube& beta, const arma::cube& mu_beta, const arma::cube& var_beta)
{
  const arma::uword N_NODE = alpha.n_cols, N_BLK = alpha.n_rows,
    N_STATE = alpha.n_slices, N_PRED = beta.n_rows;
  double res = 0.0, res_before = 0.0, res_int = 0.0, alpha_row = 0.0, alpha_val = 0.0;
  for(arma::uword m = 0; m < N_STATE; ++m){
    res_before = res;
#pragma omp parallel for firstprivate(alpha_val, alpha_row, res_int) reduction(+: res)
    for(arma::uword p = 0; p < N_NODE; ++p){
      if(!in_batch || ((*in_batch)[p] == 1)){
        alpha_row = 0.0;
        res_int = 0.0;
        for(arma::uword g = 0; g < N_BLK; ++g){
          alpha_val = alpha(g, p, m);
          alpha_row += alpha_val;
          res_int += lgammaDiff(alpha_val, c_t(g, p));
        }
        res_int += -lgammaDiff(alpha_row, tot_nodes[p]);
        const double w = weight(m, t_id[p]);
        res += res_int * w;
      }
    }
    //Only the node sum of this state is scaled: neither those of the
    //states before it nor their priors, which res already holds
    if(scale != 1.0){
      res = res_before + scale * (res - res_before);
    }

    //Prior for beta
    for(arma::uword g = 0; g < N_BLK; ++g){
      for(arma::uword x = 0; x < N_PRED; ++x){
        res -= 0.5 * pow(beta(x, g, m) - mu_beta(x, g, m), 2.0) / var_beta(x, g, m);
      }
    }
  }
  return res;
}

void alphaGradient(double *gr, const arma::cube& alpha, const arma::mat& x_t, const arma::mat& c_t,
                   const arma::uvec& tot_nodes, const arma::uvec& t_id, const arma::mat& weight,
                   const arma::uvec* in_batch, double scale,
                   const arma::cube& beta, const arma::cube& mu_beta, const arma::cube& var_beta)
{
  const arma::uword N_NODE = alpha.n_cols, N_BLK = alpha.n_rows,
    N_STATE = alpha.n_slices, N_PRED = x_t.n_rows;
  double res = 0.0, alpha_row = 0.0, prior_gr = 0.0;
  for(arma::uword m = 0; m < N_STATE; ++m){
    for(arma::uword g = 0; g < N_BLK; ++g){
      for(arma::uword x = 0; x < N_PRED; ++x){
        res = 0.0;
#pragma omp parallel for firstprivate(alpha_row) reduction(+: res)
        for(arma::uword p = 0; p < N_NODE; ++p){
          if(!in_batch || ((*in_batch)[p] == 1)){
            alpha_row = 0.0;
            for(arma::uword h = 0; h < N_BLK; ++h){
              alpha_row += alpha(h, p, m);
            }
            const double w = weight(m, t_id[p]);
            if(alpha_row < LARGE_ALPHA){
              res += (R::digamma(alpha_row) - R::digamma(alpha_row + tot_nodes[p])
                        + R::digamma(alpha(g, p, m) + c_t(g, p)) - R::digamma(alpha(g, p, m)))
                * w * alpha(g, p, m) * x_t(x, p);
            } else {
              res += (digammaDiff(alpha(g, p, m), c_t(g, p)) - digammaDiff(alpha_row, tot_nodes[p]))
                * w * alpha(g, p, m) * x_t(x, p);
            }
          }
        }
        res *= scale;
        prior_gr = (beta(x, g, m) - mu_beta(x, g, m)) / var_beta(x, g, m);
        gr[x + N_PRED * (g + N_BLK * m)] = -(res - prior_gr);
      }
    }
  }
}

/*
 // Adaptation of vmmin in optim.c to
 // enable use in threaded call. The arguments are those of vmmin();
 // trace and nREPORT are kept for that reason and are not used:
 // nothing is printed.
 */
void vmmin_ours(int n0, double *b, double *Fmin, optimfn fminfn, optimgr fmingr,
                int maxit, int /* trace */, int *mask,
                double abstol, double reltol, int /* nREPORT */, void *ex,
                int *fncount, int *grcount, int *fail)
{
  bool accpoint, enough;
  int   count, funcount, gradcount;
  double f, gradproj;
  int   i, j, ilast, iter = 0;
  double s, steplength;
  double D1, D2;
  int   n;
  
  if (maxit <= 0) {
    *fail = 0;
    *Fmin = fminfn(n0, b, ex);
    *fncount = *grcount = 0;
    return;
  }
  
  std::vector<int> l(n0, 1);
  n = 0;
  for (i = 0; i < n0; i++) if (mask[i]) l[n++] = i;
  std::vector<double> g(n0, 0.0);
  std::vector<double> t(n, 0.0);
  std::vector<double> X(n, 0.0);
  std::vector<double> c(n, 0.0);
  std::vector< std::vector<double> > B(n, std::vector<double>(n));
  f = fminfn(n0, b, ex);
  if (!R_FINITE(f)){
    *fail = 1;
    return;
  }
  *Fmin = f;
  funcount = gradcount = 1;
  fmingr(n0, b, &g[0], ex);
  iter++;
  ilast = gradcount;
  do {
    Rcpp::checkUserInterrupt();
    if (ilast == gradcount) {
      for (i = 0; i < n; i++) {
        for (j = 0; j < i; j++) B[i][j] = 0.0;
        B[i][i] = 1.0;
      }
    }
    for (i = 0; i < n; i++) {
      X[i] = b[l[i]];
      c[i] = g[l[i]];
    }
    gradproj = 0.0;
    for (i = 0; i < n; i++) {
      s = 0.0;
      for (j = 0; j <= i; j++) s -= B[i][j] * g[l[j]];
      for (j = i + 1; j < n; j++) s -= B[j][i] * g[l[j]];
      t[i] = s;
      gradproj += s * g[l[i]];
    }
    
    if (gradproj < 0.0) {	/* search direction is downhill */
steplength = 1.0;
      accpoint = FALSE;
      do {
        count = 0;
        for (i = 0; i < n; i++) {
          b[l[i]] = X[i] + steplength * t[i];
          if (10.0 + X[i] == 10.0 + b[l[i]]) /* no change */
count++;
        }
        if (count < n) {
          f = fminfn(n0, b, ex);
          funcount++;
          accpoint = R_FINITE(f) &&
            (f <= *Fmin + gradproj * steplength * 0.0001);
          if (!accpoint) {
            steplength *= 0.2;
          }
        }
      } while (!(count == n || accpoint));
      enough = (f > abstol) &&
        fabs(f - *Fmin) > reltol * (fabs(*Fmin) + reltol);
      /* stop if value if small or if relative change is low */
      if (!enough) {
        count = n;
        *Fmin = f;
      }
      if (count < n) {/* making progress */
      *Fmin = f;
        fmingr(n0, b, &g[0], ex);
        gradcount++;
        iter++;
        D1 = 0.0;
        for (i = 0; i < n; i++) {
          t[i] = steplength * t[i];
          c[i] = g[l[i]] - c[i];
          D1 += t[i] * c[i];
        }
        if (D1 > 0) {
          D2 = 0.0;
          for (i = 0; i < n; i++) {
            s = 0.0;
            for (j = 0; j <= i; j++)
              s += B[i][j] * c[j];
            for (j = i + 1; j < n; j++)
              s += B[j][i] * c[j];
            X[i] = s;
            D2 += s * c[i];
          }
          D2 = 1.0 + D2 / D1;
          for (i = 0; i < n; i++) {
            for (j = 0; j <= i; j++)
              B[i][j] += (D2 * t[i] * t[j]
                            - X[i] * t[j] - t[i] * X[j]) / D1;
          }
        } else {	/* D1 < 0 */
      ilast = gradcount;
        }
      } else {	/* no progress */
      if (ilast < gradcount) {
        count = 0;
        ilast = gradcount;
      }
      }
    } else {		/* uphill search */
      count = 0;
      if (ilast == gradcount) count = n;
      else ilast = gradcount;
      /* Resets unless has just been reset */
    }
    if (iter >= maxit) break;
    if (gradcount - ilast > 2 * n)
      ilast = gradcount;	/* periodic restart */
  } while (count != n || ilast != gradcount);
  *fail = (iter < maxit) ? 0 : 1;
  *fncount = funcount;
  *grcount = gradcount;
}
