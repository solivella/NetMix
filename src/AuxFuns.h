#ifndef AUX_HPP
#define AUX_HPP

#include <vector>
#include <initializer_list>
#include <functional>
#include <numeric>
#include <RcppArmadillo.h>



double logSumExp(const arma::vec& invec);

/*
 lgamma(a + c) - lgamma(a) and digamma(a + c) - digamma(a), for c >= 0.

 For large a the two terms agree in all the digits a double can hold
 (lgamma of 1e16 is about 4e17, known to the nearest 64), so their
 difference is rounding noise, which the optimizer of the monadic
 coefficients would take for changes of its objective. From LARGE_ALPHA
 on, the differences are taken from the asymptotic series of the two
 functions, whose leading terms cancel in closed form (the terms left
 out are below 1e-20 of the result). Below it the plain differences
 are returned.
 */
const double LARGE_ALPHA = 1.0e6;

inline double lgammaDiff(double a, double c)
{
  if(a < LARGE_ALPHA){
    return lgamma(a + c) - lgamma(a);
  }
  const double b = a + c;
  return c * (log(a) - 1.0) + (b - 0.5) * log1p(c / a)
    - c / (12.0 * a * b);
}

inline double digammaDiff(double a, double c)
{
  if(a < LARGE_ALPHA){
    return R::digamma(a + c) - R::digamma(a);
  }
  const double b = a + c;
  return log1p(c / a) + 0.5 * c / (a * b)
    + c * (a + b) / (12.0 * a * a * b * b);
}

/*
 Objective of the monadic coefficients of one family of nodes, and its
 gradient: the terms of the lower bound that depend on them, their prior
 included, as a sum over nodes. The estimation routine (MMModel) and the
 functions exported to R for the computation of standard errors
 (alphaLBound, alphaGrad) all evaluate them here.

   alpha     N_BLK x N_NODE x N_STATE, exp(x' beta)
   c_t       N_BLK x N_NODE (expected or sampled) block counts
   weight    N_STATE x N_TIME weight of each state in each period
   in_batch  nodes to sum over (1 = in); all of them if null
   scale     factor applied to the sum over nodes of every state

 alphaObjective() returns the terms as they enter the bound (to be
 maximized); alphaGradient() fills `gr` with the gradient of their negative.
 */
arma::cube alphaFromBeta(const arma::mat& x_t, const arma::cube& beta);
double alphaObjective(const arma::cube& alpha, const arma::mat& c_t, const arma::uvec& tot_nodes,
                      const arma::uvec& t_id, const arma::mat& weight, const arma::uvec* in_batch, double scale,
                      const arma::cube& beta, const arma::cube& mu_beta, const arma::cube& var_beta);
void alphaGradient(double *gr, const arma::cube& alpha, const arma::mat& x_t, const arma::mat& c_t,
                   const arma::uvec& tot_nodes, const arma::uvec& t_id, const arma::mat& weight,
                   const arma::uvec* in_batch, double scale,
                   const arma::cube& beta, const arma::cube& mu_beta, const arma::cube& var_beta);

typedef double optimfn(int, double*, void*);
typedef void optimgr(int, double*, double*, void*);

void vmmin_ours(int,
		double*,
		double*,
		optimfn,
		optimgr,
		int,
		int,
		int*,
		double,
		double,
		int,
		void*,
		int*,
		int*,
		int*);

#endif // AUX_HPP
