// Update the common factors across the active sources.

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

struct MuWSelector {
  std::string fam;
  MuWSelector(const std::string& f) : fam(f) {}
  inline void operator()(double z, double& mu, double& W) const {
    if (fam == "binomial")
      muW_binomial(z, mu, W);
    else if (fam == "poisson")
      muW_poisson(z, mu, W);
    else
      muW_gaussian(z, mu, W);
  }
};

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

static arma::mat symm_sqrt(const arma::mat& A) {
  arma::vec d;
  arma::mat U;
  arma::mat As = 0.5 * (A + A.t());
  arma::eig_sym(d, U, As);
  for (uword i = 0; i < d.n_elem; ++i) d(i) = std::sqrt(std::max(d(i), 0.0));
  return U * arma::diagmat(d) * U.t();
}
static arma::mat symm_isqrt(const arma::mat& A, const double eps = 1e-8) {
  arma::vec d;
  arma::mat U;
  arma::mat As = 0.5 * (A + A.t());
  arma::eig_sym(d, U, As);
  for (uword i = 0; i < d.n_elem; ++i) {
    d(i) = (d(i) <= eps) ? 0.0 : 1.0 / std::sqrt(d(i));
  }
  return U * arma::diagmat(d) * U.t();
}

// [[Rcpp::export]]
Rcpp::List Update_fc_cpp(
    const arma::cube& x_1, const arma::cube& x_2, const arma::cube& x_3, const arma::mat& y_1,
    const arma::mat& y_2, const arma::mat& y_3, const Rcpp::List& params,
    std::string family_1 = "binomial", std::string family_2 = "binomial",
    std::string family_3 = "binomial", double ridge = 0.0,
    Rcpp::NumericVector weights = Rcpp::NumericVector::create(1.0 / 3, 1.0 / 3, 1.0 / 3),
    double latent_penalty = 0.0) {
  if (!std::isfinite(latent_penalty) || latent_penalty < 0.)
    Rcpp::stop("latent_penalty must be finite and nonnegative.");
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
  const uword p1 = x_1.n_slices;
  const uword p2 = x_2.n_slices;
  const uword p3 = x_3.n_slices;
  const uword rc = f_c.n_cols;

  if (x_2.n_rows != N || x_2.n_cols != Tn) stop("x_2 dims mismatch");
  if (x_3.n_rows != N || x_3.n_cols != Tn) stop("x_3 dims mismatch");
  if (y_1.n_rows != N || y_1.n_cols != Tn) stop("y_1 dims mismatch");
  if (y_2.n_rows != N || y_2.n_cols != Tn) stop("y_2 dims mismatch");
  if (y_3.n_rows != N || y_3.n_cols != Tn) stop("y_3 dims mismatch");
  if (beta_1.n_rows != N || beta_1.n_cols != p1) stop("beta_1 dims mismatch");
  if (beta_2.n_rows != N || beta_2.n_cols != p2) stop("beta_2 dims mismatch");
  if (beta_3.n_rows != N || beta_3.n_cols != p3) stop("beta_3 dims mismatch");

  if (rc == 0) {
    return Rcpp::List::create(
        _["g"] = g, _["beta_1"] = beta_1, _["beta_2"] = beta_2, _["beta_3"] = beta_3,
        _["lambda_1c"] = lambda_1c, _["lambda_2c"] = lambda_2c, _["lambda_3c"] = lambda_3c,
        _["f_c"] = f_c, _["f_list"] = f_list, _["lambda_1_list"] = lambda_1_list,
        _["lambda_2_list"] = lambda_2_list, _["lambda_3_list"] = lambda_3_list,
        _["r_list"] = params.containsElementNamed("r_list") ? params["r_list"] : R_NilValue);
  }

  const int K = f_list.size();
  if ((int)lambda_1_list.size() != K || (int)lambda_2_list.size() != K ||
      (int)lambda_3_list.size() != K)
    stop("f_list, lambda_1_list, lambda_2_list, lambda_3_list must have same K");

  std::vector<arma::mat> F(K), L1(K), L2(K), L3(K);
  for (int j = 0; j < K; ++j) {
    F[j] = Rcpp::as<arma::mat>(f_list[j]);
    L1[j] = Rcpp::as<arma::mat>(lambda_1_list[j]);
    L2[j] = Rcpp::as<arma::mat>(lambda_2_list[j]);
    L3[j] = Rcpp::as<arma::mat>(lambda_3_list[j]);
    if (F[j].n_rows != Tn) stop("f_list[[j]] must be T x r_j");
    if (L1[j].n_rows != N || L2[j].n_rows != N || L3[j].n_rows != N)
      stop("lambda_*_list[[j]] must be N x r_j");
    if (F[j].n_cols != L1[j].n_cols || F[j].n_cols != L2[j].n_cols ||
        F[j].n_cols != L3[j].n_cols)
      stop("r_j inconsistent among f_list/lambda_*_list");
  }

  MuWSelector muw1(family_1), muw2(family_2), muw3(family_3);

  for (uword t = 0; t < Tn; ++t) {
    arma::mat Hpos(rc, rc, fill::zeros);
    arma::vec grad(rc, fill::zeros);
    safe_newton::Observations line;

    for (uword i = 0; i < N; ++i) {
      if (!std::isfinite(y_1(i, t))) continue;  // Common mask across sources.
      const int gi = static_cast<int>(g(i)) - 1;
      if (gi < 0 || gi >= K) stop("g out of range");
      const arma::mat& Fgi = F[gi];
      const arma::mat& L1gi = L1[gi];
      const arma::mat& L2gi = L2[gi];
      const arma::mat& L3gi = L3[gi];
      const uword rj = Fgi.n_cols;

      if (w(0) > 0.0) {
        double z1 = 0.0;
        for (uword k = 0; k < p1; ++k) z1 += x_1(i, t, k) * beta_1(i, k);
        if (rj)
          for (uword r = 0; r < rj; ++r) z1 += Fgi(t, r) * L1gi(i, r);
        for (uword r = 0; r < rc; ++r) z1 += f_c(t, r) * lambda_1c(i, r);
        double mu1, W1;
        muw1(z1, mu1, W1);
        arma::vec v1 = lambda_1c.row(i).t();
        Hpos += w(0) * W1 * (v1 * v1.t());
        grad += w(0) * (y_1(i, t) - mu1) * v1;
        line.add(y_1(i, t), z1, v1, w(0), family_1);
      }

      if (w(1) > 0.0) {
        double z2 = 0.0;
        for (uword k = 0; k < p2; ++k) z2 += x_2(i, t, k) * beta_2(i, k);
        if (rj)
          for (uword r = 0; r < rj; ++r) z2 += Fgi(t, r) * L2gi(i, r);
        for (uword r = 0; r < rc; ++r) z2 += f_c(t, r) * lambda_2c(i, r);
        double mu2, W2;
        muw2(z2, mu2, W2);
        arma::vec v2 = lambda_2c.row(i).t();
        Hpos += w(1) * W2 * (v2 * v2.t());
        grad += w(1) * (y_2(i, t) - mu2) * v2;
        line.add(y_2(i, t), z2, v2, w(1), family_2);
      }

      if (w(2) > 0.0) {
        double z3 = 0.0;
        for (uword k = 0; k < p3; ++k) z3 += x_3(i, t, k) * beta_3(i, k);
        if (rj)
          for (uword r = 0; r < rj; ++r) z3 += Fgi(t, r) * L3gi(i, r);
        for (uword r = 0; r < rc; ++r) z3 += f_c(t, r) * lambda_3c(i, r);
        double mu3, W3;
        muw3(z3, mu3, W3);
        arma::vec v3 = lambda_3c.row(i).t();
        Hpos += w(2) * W3 * (v3 * v3.t());
        grad += w(2) * (y_3(i, t) - mu3) * v3;
        line.add(y_3(i, t), z3, v3, w(2), family_3);
      }
    }

    arma::vec current = f_c.row(t).t();
    Hpos.diag() += latent_penalty;
    grad -= latent_penalty * current;
    arma::vec step = safe_newton::solve(Hpos, grad, std::max(ridge, 1e-8));
    const double a = line.scale(step, 1., &current, latent_penalty);
    f_c.row(t) += a * step.t();
  }

  // Apply Appendix A identification after every Newton update, including
  // positive-penalty fits. This preserves fitted eta, not the latent L2 norm.
  // Prediction-invariant QR normalization; no inverse Gram truncation.
  std::vector<arma::mat*> active_loadings;
  if (w(0) > 0.)
    active_loadings.push_back(&lambda_1c);
  else
    lambda_1c.zeros();
  if (w(1) > 0.)
    active_loadings.push_back(&lambda_2c);
  else
    lambda_2c.zeros();
  if (w(2) > 0.)
    active_loadings.push_back(&lambda_3c);
  else
    lambda_3c.zeros();
  safe_newton::normalize_factors(f_c, active_loadings, double(N));

  return Rcpp::List::create(
      _["g"] = g, _["beta_1"] = beta_1, _["beta_2"] = beta_2, _["beta_3"] = beta_3,
      _["lambda_1c"] = lambda_1c, _["lambda_2c"] = lambda_2c, _["lambda_3c"] = lambda_3c,
      _["f_c"] = f_c, _["f_list"] = f_list, _["lambda_1_list"] = lambda_1_list,
      _["lambda_2_list"] = lambda_2_list, _["lambda_3_list"] = lambda_3_list,
      _["r_list"] = params.containsElementNamed("r_list") ? params["r_list"] : R_NilValue);
}

// [[Rcpp::export]]
Rcpp::List solver_diagnostics_fc_cpp(bool reset = false) {
  return safe_newton::report(reset);
}
