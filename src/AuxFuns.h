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
