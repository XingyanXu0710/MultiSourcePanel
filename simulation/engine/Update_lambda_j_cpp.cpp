// Update group-specific loadings for members of each group.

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
inline double softplus(const double z) {
  if (z > 0) return z + std::log1p(std::exp(-z));
  return std::log1p(std::exp(z));
}
inline double point_ll(const double y, const double z, const std::string& fam) {
  if (fam == "binomial") return y * z - softplus(z);
  if (fam == "poisson") return y * z - exp_safe(z);
  return y * z - 0.5 * z * z;
}
struct MuW {
  std::string fam;
  MuW(const std::string& f) : fam(f) {}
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

static void update_lambda_j_one_source(const arma::cube& x, const arma::mat& y,
                                       const arma::mat& beta, const arma::mat& lambda_c,
                                       const arma::mat& f_c, Rcpp::List& lambda_list,
                                       const Rcpp::List& f_list, const std::string& family,
                                       const double weight, const double lambda_reg,
                                       const double ridge_max, const double step_min,
                                       const double latent_penalty) {
  const int K = f_list.size();
  const uword N = x.n_rows;
  const uword Tn = x.n_cols;
  const uword p = x.n_slices;
  const uword rc = f_c.n_cols;

  if (weight <= 0.0) {
    for (int j = 0; j < K; ++j) {
      arma::mat Lamj = Rcpp::as<arma::mat>(lambda_list[j]);
      Lamj.zeros();
      lambda_list[j] = Lamj;
    }
    return;
  }

  MuW muw(family);

  for (int j = 0; j < K; ++j) {
    arma::mat Fj = Rcpp::as<arma::mat>(f_list[j]);
    arma::mat Lamj = Rcpp::as<arma::mat>(lambda_list[j]);
    const uword rj = Fj.n_cols;
    if (rj == 0) continue;

    for (uword i = 0; i < N; ++i) {
      arma::mat Hpos(rj, rj, fill::zeros);
      arma::vec grad(rj, fill::zeros);
      safe_newton::Observations line;

      for (uword t = 0; t < Tn; ++t) {
        if (!std::isfinite(y(i, t))) continue;  // Entire held-out cell is absent.
        double z = 0.0;
        for (uword k = 0; k < p; ++k) z += x(i, t, k) * beta(i, k);
        for (uword r = 0; r < rc; ++r) z += f_c(t, r) * lambda_c(i, r);
        for (uword r = 0; r < rj; ++r) z += Fj(t, r) * Lamj(i, r);

        double mu, W;
        muw(z, mu, W);
        arma::vec v = Fj.row(t).t();
        Hpos += W * (v * v.t());
        grad += (y(i, t) - mu) * v;
        line.add(y(i, t), z, v, weight, family);
      }

      arma::vec current = Lamj.row(i).t();
      Hpos *= weight;
      grad *= weight;
      Hpos.diag() += latent_penalty;
      grad -= latent_penalty * current;
      arma::vec step = safe_newton::solve(Hpos, grad, lambda_reg);
      const double a = line.scale(step, 1., &current, latent_penalty);
      Lamj.row(i) += a * step.t();
    }

    lambda_list[j] = Lamj;
  }
}

// [[Rcpp::export]]
Rcpp::List Update_lambda_j_cpp(
    const arma::cube& x_1, const arma::cube& x_2, const arma::cube& x_3, const arma::mat& y_1,
    const arma::mat& y_2, const arma::mat& y_3, const Rcpp::List& params,
    std::string family_1 = "binomial", std::string family_2 = "binomial",
    std::string family_3 = "binomial", double lambda_reg = 1e-2, double ridge_max = 1e6,
    double step_min = 1e-6,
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
  Rcpp::List r_list = Rcpp::as<Rcpp::List>(params["r_list"]);

  const uword N = x_1.n_rows;
  const uword Tn = x_1.n_cols;
  if (y_1.n_rows != N || y_1.n_cols != Tn || y_2.n_rows != N || y_2.n_cols != Tn ||
      y_3.n_rows != N || y_3.n_cols != Tn)
    stop("y dims mismatch with x dims");
  if (x_2.n_rows != N || x_2.n_cols != Tn || x_3.n_rows != N || x_3.n_cols != Tn)
    stop("x_2/x_3 dims mismatch with x_1");

  update_lambda_j_one_source(x_1, y_1, beta_1, lambda_1c, f_c, lambda_1_list, f_list, family_1,
                             w(0), lambda_reg, ridge_max, step_min, latent_penalty);
  update_lambda_j_one_source(x_2, y_2, beta_2, lambda_2c, f_c, lambda_2_list, f_list, family_2,
                             w(1), lambda_reg, ridge_max, step_min, latent_penalty);
  update_lambda_j_one_source(x_3, y_3, beta_3, lambda_3c, f_c, lambda_3_list, f_list, family_3,
                             w(2), lambda_reg, ridge_max, step_min, latent_penalty);

  return Rcpp::List::create(
      _["g"] = g, _["beta_1"] = beta_1, _["beta_2"] = beta_2, _["beta_3"] = beta_3,
      _["lambda_1c"] = lambda_1c, _["lambda_2c"] = lambda_2c, _["lambda_3c"] = lambda_3c,
      _["f_c"] = f_c, _["f_list"] = f_list, _["lambda_1_list"] = lambda_1_list,
      _["lambda_2_list"] = lambda_2_list, _["lambda_3_list"] = lambda_3_list,
      _["r_list"] = r_list);
}

// [[Rcpp::export]]
Rcpp::List solver_diagnostics_lambda_j_cpp(bool reset = false) {
  return safe_newton::report(reset);
}
