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

//' @rdname auxfuns
//[[Rcpp::export()]]
Rcpp::IntegerMatrix getZ(Rcpp::NumericMatrix pi_mat)
{
  int NROW = pi_mat.nrow();
  int NCOL = pi_mat.ncol();
  int mflag, bloc; 
  double u, acc;
  Rcpp::NumericVector cprob(NROW); 
  Rcpp::IntegerMatrix res(NROW, NCOL);
  for(int i = 0; i < NCOL; ++i){
    u = R::runif(0, 1);
    acc = 0.0;
    for(int j = 0; j < NROW; ++j){
      acc += pi_mat(j, i);
      cprob[j] = acc;
    }
    //Probabilities that are not finite have no draw: the column stays at zero
    if(!R_FINITE(acc)){
      continue;
    }
    bloc = findInterval(&(cprob[0]), NROW, u, FALSE, FALSE, 0, &mflag);
    //A column that sums to less than one by rounding can leave the draw above its last
    //cumulative probability
    if(bloc >= NROW){
      bloc = NROW - 1;
    }
    res(bloc, i) = 1;
  }
  return(res);
}

//' @rdname auxfuns
// [[Rcpp::export()]]
double alphaLBound(arma::vec par,
               arma::uvec tot_nodes,
               arma::umat c_t, 
               arma::mat x_t,
               arma::umat s_mat,
               arma::uvec t_id,
               arma::cube var_beta,
               arma::cube mu_beta)
{
  arma::uword N_NODE = x_t.n_cols, N_BLK = c_t.n_rows,
    N_MONAD_PRED = x_t.n_rows,  N_STATE = s_mat.n_rows;
  double linpred = 0.0, row_sum = 0.0, res = 0.0, res_int = 0.0;
  for(arma::uword m = 0; m < N_STATE; ++m){
    for(arma::uword p = 0; p < N_NODE; ++p){
      row_sum = 0.0;
      res_int = 0.0;
      for(arma::uword g = 0; g < N_BLK; ++g){
        linpred = 0.0;
        for(arma::uword x = 0; x < N_MONAD_PRED; ++x){
          linpred += x_t(x, p) * par[x + N_MONAD_PRED * (g + N_BLK * m)];
        }
        linpred = exp(linpred);
        row_sum += linpred;
        res_int += lgammaDiff(linpred, c_t(g, p));
      }
      res_int += -lgammaDiff(row_sum, tot_nodes[p]);
      res += res_int * s_mat(m, t_id[p]);
    }
  }
  
  // Prior for beta
  for(arma::uword m = 0; m < N_STATE; ++m){
    for(arma::uword g = 0; g < N_BLK; ++g){
      for(arma::uword x = 0; x < N_MONAD_PRED; ++x){
        res -= 0.5 * pow(par[x + N_MONAD_PRED * (g + N_BLK * m)] - mu_beta(x, g, m), 2.0) / var_beta(x, g, m);
      }
    } 
  }
  return -res;
}

//' @rdname auxfuns
// [[Rcpp::export()]]
arma::vec alphaGrad(arma::vec par,
               arma::uvec tot_nodes,
               arma::umat c_t, 
               arma::mat x_t,
               arma::umat s_mat,
               arma::uvec t_id,
               arma::cube var_beta,
               arma::cube mu_beta)
{
  arma::uword N_NODE = x_t.n_cols, N_BLK = c_t.n_rows,
    N_MONAD_PRED = x_t.n_rows,  N_STATE = s_mat.n_rows;
  double res=0.0, prior_gr=0.0, linpred = 0.0;
  arma::uword U_NPAR = par.n_elem;
  
  arma::vec gr(U_NPAR, arma::fill::zeros);
  
  arma::cube alpha (N_BLK, N_NODE, N_STATE, arma::fill::zeros);
  arma::mat alpha_row(N_NODE, N_STATE, arma::fill::zeros);
  
  for(arma::uword m = 0; m < N_STATE; ++m){
    for(arma::uword p = 0; p < N_NODE; ++p){
      for(arma::uword g = 0; g < N_BLK; ++g){
        linpred = 0.0;
        for(arma::uword x = 0; x < N_MONAD_PRED; ++x){
          linpred += x_t(x, p) * par[x + N_MONAD_PRED * (g + N_BLK * m)];
        }
        alpha(g, p, m) = exp(linpred);
        alpha_row(p, m) += alpha(g, p, m);
      }
    }
  }
  
  
  for(arma::uword m = 0; m < N_STATE; ++m){
    for(arma::uword g = 0; g < N_BLK; ++g){
      for(arma::uword x = 0; x < N_MONAD_PRED; ++x){
        res = 0.0;
#pragma omp parallel for reduction(+:res)
        for(arma::uword p = 0; p < N_NODE; ++p){
            if(alpha_row(p, m) < LARGE_ALPHA){
              res += (R::digamma(alpha_row(p, m)) - R::digamma(alpha_row(p,m) + tot_nodes[p])
                        + R::digamma(alpha(g, p, m) + c_t(g, p)) - R::digamma(alpha(g, p, m)))
                * s_mat(m, t_id[p]) * alpha(g, p, m) * x_t(x, p);
            } else {
              res += (digammaDiff(alpha(g, p, m), c_t(g, p)) - digammaDiff(alpha_row(p, m), tot_nodes[p]))
                * s_mat(m, t_id[p]) * alpha(g, p, m) * x_t(x, p);
            }
          }
        prior_gr = (par[x + N_MONAD_PRED * (g + N_BLK * m)] - mu_beta(x, g, m)) / var_beta(x, g, m);
        gr[x + N_MONAD_PRED * (g + N_BLK * m)] = -(res - prior_gr);
      }
    }
  }
  return(gr);
}



