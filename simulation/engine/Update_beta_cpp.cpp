// Update unit-specific regression coefficients without a slope penalty.

// [[Rcpp::plugins(cpp14)]]
// [[Rcpp::depends(RcppArmadillo)]]
#ifndef ARMA_WARN_LEVEL
#define ARMA_WARN_LEVEL 0
#endif
#include <RcppArmadillo.h>
#include "stable_newton.h"
using namespace Rcpp;
using namespace arma;

inline double exp_safe(double z) {
  if (z > 700.0) z = 700.0;
  if (z < -745.0) z = -745.0;
  return std::exp(z);
}

inline void muW_binomial(const double z, double& mu, double& W) {
  if (z >= 0) {
    const double ez = std::exp(-z);
    mu = 1.0 / (1.0 + ez);
  } else {
    const double ez = std::exp(z);
    mu = ez / (1.0 + ez);
  }
  const double e = std::exp(-std::abs(z));
  W = e / ((1. + e) * (1. + e));
}
inline void muW_poisson(const double z, double& mu, double& W) {
  mu = exp_safe(z);
  if (mu < 1e-12) mu = 1e-12;
  W = mu;
}
inline void muW_gaussian(const double z, double& mu, double& W) {
  mu = z;
  W = 1.0;
}

static arma::vec get_weights3(const Rcpp::NumericVector& weights) {
  if (weights.size() != 3) stop("weights must have length 3");
  arma::vec w(3);
  double s = 0.0;
  for (int m = 0; m < 3; ++m) {
    if (!R_finite(weights[m]) || weights[m] < 0.0)
      stop("weights must be finite and nonnegative");
    w(m) = weights[m];
    s += weights[m];
  }
  if (s <= 0.0) stop("at least one weight must be positive");
  return w;
}

static void update_one_source_beta(const cube& x, const mat& y, mat& beta, const mat& lambda_c,
                                   const mat& f_c, const uvec& g, const std::vector<mat>& F,
                                   const std::vector<mat>& L, const std::string& family,
                                   const double lambda_reg, const double lr,
                                   const double weight) {
  if (weight <= 0.0) return;

  const uword N = x.n_rows;
  const uword Tn = x.n_cols;
  const uword p = x.n_slices;
  const uword rc = f_c.n_cols;
  const int K = static_cast<int>(F.size());

  auto muW = [&](double z, double& mu, double& W) {
    if (family == "binomial")
      muW_binomial(z, mu, W);
    else if (family == "poisson")
      muW_poisson(z, mu, W);
    else
      muW_gaussian(z, mu, W);
  };

  for (uword i = 0; i < N; ++i) {
    const int gi = static_cast<int>(g(i)) - 1;
    if (gi < 0 || gi >= K) stop("g out of range");

    const mat& Fgi = F[gi];
    const mat& Lgi = L[gi];
    const uword rj = Fgi.n_cols;

    mat Hpos(p, p, fill::zeros);
    vec grad(p, fill::zeros);
    rowvec bi = beta.row(i);
    safe_newton::Observations line;

    for (uword t = 0; t < Tn; ++t) {
      if (!std::isfinite(y(i, t))) continue;  // Entire held-out cell is absent.
      vec x_it = x.tube(i, t);
      double z = dot(x_it, bi);
      if (rc > 0) z += dot(f_c.row(t), lambda_c.row(i));
      if (rj > 0) z += dot(Fgi.row(t), Lgi.row(i));

      double mu, W;
      muW(z, mu, W);

      Hpos += W * (x_it * x_it.t());
      grad += (y(i, t) - mu) * x_it;
      line.add(y(i, t), z, x_it, 1., family);
    }

    vec step = safe_newton::solve(Hpos, grad, lambda_reg);
    const double a = line.scale(step, lr);
    beta.row(i) += a * step.t();
  }
}

// [[Rcpp::export]]
Rcpp::List Update_beta_cpp(
    const arma::cube& x_1, const arma::cube& x_2, const arma::cube& x_3, const arma::mat& y_1,
    const arma::mat& y_2, const arma::mat& y_3, const Rcpp::List& params,
    std::string family_1 = "binomial", std::string family_2 = "binomial",
    std::string family_3 = "binomial", double lr = 0.3, double lambda_reg = 0.01,
    Rcpp::NumericVector weights = Rcpp::NumericVector::create(1.0 / 3, 1.0 / 3, 1.0 / 3)) {
  arma::vec w = get_weights3(weights);

  arma::uvec g = Rcpp::as<arma::uvec>(params["g"]);
  arma::mat beta_1 = Rcpp::as<arma::mat>(params["beta_1"]);
  arma::mat beta_2 = Rcpp::as<arma::mat>(params["beta_2"]);
  arma::mat beta_3 = Rcpp::as<arma::mat>(params["beta_3"]);
  arma::mat lambda_1c = Rcpp::as<arma::mat>(params["lambda_1c"]);
  arma::mat lambda_2c = Rcpp::as<arma::mat>(params["lambda_2c"]);
  arma::mat lambda_3c = Rcpp::as<arma::mat>(params["lambda_3c"]);
  arma::mat f_c = Rcpp::as<arma::mat>(params["f_c"]);
  Rcpp::List f_list = Rcpp::as<Rcpp::List>(params["f_list"]);
  Rcpp::List lambda_1_list = Rcpp::as<Rcpp::List>(params["lambda_1_list"]);
  Rcpp::List lambda_2_list = Rcpp::as<Rcpp::List>(params["lambda_2_list"]);
  Rcpp::List lambda_3_list = Rcpp::as<Rcpp::List>(params["lambda_3_list"]);

  const uword N = x_1.n_rows;
  const uword Tn = x_1.n_cols;
  if (x_2.n_rows != N || x_2.n_cols != Tn) stop("x_2 dims mismatch");
  if (x_3.n_rows != N || x_3.n_cols != Tn) stop("x_3 dims mismatch");
  if (y_1.n_rows != N || y_1.n_cols != Tn) stop("y_1 dims mismatch");
  if (y_2.n_rows != N || y_2.n_cols != Tn) stop("y_2 dims mismatch");
  if (y_3.n_rows != N || y_3.n_cols != Tn) stop("y_3 dims mismatch");
  if (beta_1.n_rows != N || beta_1.n_cols != x_1.n_slices) stop("beta_1 dims mismatch");
  if (beta_2.n_rows != N || beta_2.n_cols != x_2.n_slices) stop("beta_2 dims mismatch");
  if (beta_3.n_rows != N || beta_3.n_cols != x_3.n_slices) stop("beta_3 dims mismatch");
  if (lambda_1c.n_rows != N || lambda_2c.n_rows != N || lambda_3c.n_rows != N)
    stop("lambda_*c n_rows mismatch");
  if (lambda_1c.n_cols != f_c.n_cols || lambda_2c.n_cols != f_c.n_cols ||
      lambda_3c.n_cols != f_c.n_cols)
    stop("lambda_*c/f_c rc mismatch");

  const int K = f_list.size();
  if ((int)lambda_1_list.size() != K || (int)lambda_2_list.size() != K ||
      (int)lambda_3_list.size() != K)
    stop("f_list and lambda_*_list must have same length K");

  std::vector<mat> F(K), L1(K), L2(K), L3(K);
  for (int j = 0; j < K; ++j) {
    F[j] = Rcpp::as<arma::mat>(f_list[j]);
    L1[j] = Rcpp::as<arma::mat>(lambda_1_list[j]);
    L2[j] = Rcpp::as<arma::mat>(lambda_2_list[j]);
    L3[j] = Rcpp::as<arma::mat>(lambda_3_list[j]);
    if (F[j].n_rows != Tn) stop("f_list[[j]] must be T x rj");
    if (L1[j].n_rows != N || L2[j].n_rows != N || L3[j].n_rows != N)
      stop("lambda_*_list[[j]] must be N x rj");
    if (F[j].n_cols != L1[j].n_cols || F[j].n_cols != L2[j].n_cols ||
        F[j].n_cols != L3[j].n_cols)
      stop("r_j inconsistent among f_list/lambda_1_list/lambda_2_list/lambda_3_list");
  }

  update_one_source_beta(x_1, y_1, beta_1, lambda_1c, f_c, g, F, L1, family_1, lambda_reg, lr,
                         w(0));
  update_one_source_beta(x_2, y_2, beta_2, lambda_2c, f_c, g, F, L2, family_2, lambda_reg, lr,
                         w(1));
  update_one_source_beta(x_3, y_3, beta_3, lambda_3c, f_c, g, F, L3, family_3, lambda_reg, lr,
                         w(2));

  return Rcpp::List::create(
      _["g"] = g, _["beta_1"] = beta_1, _["beta_2"] = beta_2, _["beta_3"] = beta_3,
      _["lambda_1c"] = lambda_1c, _["lambda_2c"] = lambda_2c, _["lambda_3c"] = lambda_3c,
      _["f_c"] = f_c, _["f_list"] = f_list, _["lambda_1_list"] = lambda_1_list,
      _["lambda_2_list"] = lambda_2_list, _["lambda_3_list"] = lambda_3_list,
      _["r_list"] = params.containsElementNamed("r_list") ? params["r_list"] : R_NilValue);
}

// [[Rcpp::export]]
Rcpp::List solver_diagnostics_beta_cpp(bool reset = false) {
  return safe_newton::report(reset);
}
