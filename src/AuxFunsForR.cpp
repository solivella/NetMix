#include "AuxFuns.h"

//' @rdname auxfuns
// [[Rcpp::export()]]
Rcpp::NumericMatrix approxB(Rcpp::NumericVector y,
                            Rcpp::IntegerMatrix d_id,
                            Rcpp::NumericMatrix pi_mat, 
                            bool directed = true)
{
  int N_BLK = pi_mat.nrow();
  int N_DYAD = d_id.nrow();
  Rcpp::NumericMatrix den(N_BLK, N_BLK), num(N_BLK, N_BLK), B_t(N_BLK, N_BLK);
  int s, r;
  double prob_temp;
  for(int d = 0; d < N_DYAD; ++d){
    s = d_id(d, 0);
    r = d_id(d, 1);
    for(int g = 0; g < N_BLK; ++g){
      for(int h = 0; h < N_BLK; ++h){
        prob_temp = pi_mat(g, s) * pi_mat(h, r);
        num(h, g) += y[d] * prob_temp;
        den(h, g) += prob_temp;
      }
    }
  }
  if(!directed){
    //A dyad counts for blocks g and h whichever of its two nodes is in g
    for(int g = 0; g < N_BLK; ++g){
      for(int h = g + 1; h < N_BLK; ++h){
        num(h, g) += num(g, h);
        num(g, h) = num(h, g);
        den(h, g) += den(g, h);
        den(g, h) = den(h, g);
      }
    }
  }
  std::transform(num.begin(), num.end(),
                 den.begin(),
                 B_t.begin(),
                 std::divides<double>());
  return B_t;
}

//Zero-based row of the group sampled with the probabilities in column `i` of `pi_mat`, or
//-1 when they are not finite and nothing is sampled. One uniform number is drawn in both
//cases. `cprob` is working space with an element per row.
static int sampleGroup(const Rcpp::NumericMatrix& pi_mat, int i, Rcpp::NumericVector& cprob)
{
  int NROW = pi_mat.nrow();
  int mflag, bloc; 
  double u, acc;
  u = R::runif(0, 1);
  acc = 0.0;
  for(int j = 0; j < NROW; ++j){
    acc += pi_mat(j, i);
    cprob[j] = acc;
  }
  if(!R_FINITE(acc)){
    return -1;
  }
  bloc = findInterval(&(cprob[0]), NROW, u, FALSE, FALSE, 0, &mflag);
  //A column that sums to less than one by rounding can leave the draw above its last
  //cumulative probability
  if(bloc >= NROW){
    bloc = NROW - 1;
  }
  return bloc;
}

//' @rdname auxfuns
//[[Rcpp::export()]]
Rcpp::IntegerMatrix getZ(Rcpp::NumericMatrix pi_mat)
{
  int NROW = pi_mat.nrow();
  int NCOL = pi_mat.ncol();
  int bloc; 
  Rcpp::NumericVector cprob(NROW); 
  Rcpp::IntegerMatrix res(NROW, NCOL);
  for(int i = 0; i < NCOL; ++i){
    bloc = sampleGroup(pi_mat, i, cprob);
    //Probabilities that are not finite have no draw: the column stays at zero
    if(bloc >= 0){
      res(bloc, i) = 1;
    }
  }
  return(res);
}

//The draws of getZ(), from the same random numbers, as the number of the group sampled in
//every column (zero for a column without a draw): one integer per column, where the
//indicators of getZ() take one per column and group.
//[[Rcpp::export(.getZGroup)]]
Rcpp::IntegerVector getZGroup(Rcpp::NumericMatrix pi_mat)
{
  int NROW = pi_mat.nrow();
  int NCOL = pi_mat.ncol();
  Rcpp::NumericVector cprob(NROW); 
  Rcpp::IntegerVector res(NCOL);
  for(int i = 0; i < NCOL; ++i){
    res[i] = sampleGroup(pi_mat, i, cprob) + 1;
  }
  return(res);
}

//' @rdname auxfuns
// [[Rcpp::export()]]
double alphaLBound(arma::vec par,
               arma::uvec tot_nodes,
               arma::mat c_t, 
               arma::mat x_t,
               arma::mat s_mat,
               arma::uvec t_id,
               arma::cube var_beta,
               arma::cube mu_beta)
{
  //Counts and state weights are real numbers, as in estimation (expected
  //counts, state probabilities): integer arguments would truncate them
  const arma::cube beta(par.memptr(), x_t.n_rows, c_t.n_rows, s_mat.n_rows, false, true);
  return -alphaObjective(alphaFromBeta(x_t, beta), c_t, tot_nodes, t_id,
                         s_mat, nullptr, 1.0, beta, mu_beta, var_beta);
}

//' @rdname auxfuns
// [[Rcpp::export()]]
arma::vec alphaGrad(arma::vec par,
               arma::uvec tot_nodes,
               arma::mat c_t, 
               arma::mat x_t,
               arma::mat s_mat,
               arma::uvec t_id,
               arma::cube var_beta,
               arma::cube mu_beta)
{
  const arma::cube beta(par.memptr(), x_t.n_rows, c_t.n_rows, s_mat.n_rows, false, true);
  arma::vec gr(par.n_elem, arma::fill::zeros);
  alphaGradient(gr.memptr(), alphaFromBeta(x_t, beta), x_t, c_t, tot_nodes, t_id,
                s_mat, nullptr, 1.0, beta, mu_beta, var_beta);
  return(gr);
}
