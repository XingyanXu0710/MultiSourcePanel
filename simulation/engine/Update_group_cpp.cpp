// Compare group assignments using each unit's observed responses.

// [[Rcpp::plugins(cpp14)]]
// [[Rcpp::depends(RcppArmadillo)]]
#ifndef ARMA_WARN_LEVEL
#define ARMA_WARN_LEVEL 0
#endif
#include <RcppArmadillo.h>
using namespace Rcpp;
using namespace arma;

inline double softplus(const double z) {
  const double az = std::fabs(z);
  return (z > 0.0 ? z : 0.0) + std::log1p(std::exp(-az));
}

inline double ll_inc(double y, double z, const std::string& fam, bool include_const) {
  if (fam == "binomial") {
    // y*z - log(1+exp(z))
    return y * z - softplus(z);
  } else if (fam == "poisson") {
    // y*z - exp(z) - 1(y const) * log(y!)
    double zz = (z > 700.0) ? 700.0 : z;
    double val = y * z - std::exp(zz);
    if (include_const && y >= 0.0) {
      val -= std::lgamma(y + 1.0);
    }
    return val;
  } else {
    return y * z - 0.5 * z * z;
  }
}

inline double xb_dot(const cube& X, uword i, uword t, const rowvec& beta) {
  const uword p = X.n_slices;
  double s = 0.0;
  for (uword k = 0; k < p; ++k) s += X(i, t, k) * beta(k);
  return s;
}

// [[Rcpp::export]]
Rcpp::List Update_group_cpp(const arma::cube& x_1,  // N x T x p1
                            const arma::cube& x_2,  // N x T x p2
                            const arma::cube& x_3,  // N x T x p3
                            const arma::mat& y_1,   // N x T
                            const arma::mat& y_2,   // N x T
                            const arma::mat& y_3,   // N x T
                            const Rcpp::List& params, std::string family_1 = "binomial",
                            std::string family_2 = "poisson", std::string family_3 = "gaussian",
                            bool include_const = false,
                            Rcpp::NumericVector weights = Rcpp::NumericVector::create(1.0 / 3,
                                                                                      1.0 / 3,
                                                                                      1.0 / 3),
                            double latent_penalty = 0.0) {
  if (!std::isfinite(latent_penalty) || latent_penalty < 0.)
    Rcpp::stop("latent_penalty must be finite and nonnegative.");
  // Unpack the model parameters.
  arma::uvec g = Rcpp::as<arma::uvec>(params["g"]);                // N, 1..K
  arma::mat beta_1 = Rcpp::as<arma::mat>(params["beta_1"]);        // N x p1
  arma::mat beta_2 = Rcpp::as<arma::mat>(params["beta_2"]);        // N x p2
  arma::mat beta_3 = Rcpp::as<arma::mat>(params["beta_3"]);        // N x p3
  arma::mat lambda_1c = Rcpp::as<arma::mat>(params["lambda_1c"]);  // N x rc
  arma::mat lambda_2c = Rcpp::as<arma::mat>(params["lambda_2c"]);  // N x rc
  arma::mat lambda_3c = Rcpp::as<arma::mat>(params["lambda_3c"]);  // N x rc
  arma::mat f_c = Rcpp::as<arma::mat>(params["f_c"]);              // T x rc
  Rcpp::List f_list = Rcpp::as<Rcpp::List>(params["f_list"]);
  Rcpp::List lambda_1_list = Rcpp::as<Rcpp::List>(params["lambda_1_list"]);
  Rcpp::List lambda_2_list = Rcpp::as<Rcpp::List>(params["lambda_2_list"]);
  Rcpp::List lambda_3_list = Rcpp::as<Rcpp::List>(params["lambda_3_list"]);

  // Check the panel dimensions.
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
  if (lambda_1c.n_rows != N || lambda_1c.n_cols != rc) stop("lambda_1c dims mismatch");
  if (lambda_2c.n_rows != N || lambda_2c.n_cols != rc) stop("lambda_2c dims mismatch");
  if (lambda_3c.n_rows != N || lambda_3c.n_cols != rc) stop("lambda_3c dims mismatch");

  const int K = f_list.size();
  if ((int)lambda_1_list.size() != K || (int)lambda_2_list.size() != K ||
      (int)lambda_3_list.size() != K)
    stop("f_list and lambda_*_list must have the same length K.");

  std::vector<arma::mat> F(K), L1(K), L2(K), L3(K);
  for (int j = 0; j < K; ++j) {
    F[j] = Rcpp::as<arma::mat>(f_list[j]);          // T x rj
    L1[j] = Rcpp::as<arma::mat>(lambda_1_list[j]);  // N x rj
    L2[j] = Rcpp::as<arma::mat>(lambda_2_list[j]);  // N x rj
    L3[j] = Rcpp::as<arma::mat>(lambda_3_list[j]);  // N x rj
    if (F[j].n_rows != Tn) stop("f_list[[j]] must be T x rj");
    if (L1[j].n_rows != N || L2[j].n_rows != N || L3[j].n_rows != N)
      stop("lambda_*_list[[j]] must be N x rj");
    if (F[j].n_cols != L1[j].n_cols || F[j].n_cols != L2[j].n_cols ||
        F[j].n_cols != L3[j].n_cols)
      stop("r_j inconsistent among f_list and lambda_*_list");
  }

  if (weights.size() != 3) stop("weights must have length 3");
  const double w1 = weights[0];
  const double w2 = weights[1];
  const double w3 = weights[2];
  if (!R_finite(w1) || !R_finite(w2) || !R_finite(w3) || w1 < 0.0 || w2 < 0.0 || w3 < 0.0)
    stop("weights must be finite and nonnegative");
  if (w1 + w2 + w3 <= 0.0) stop("at least one weight must be positive");

  arma::vec loss(K, fill::zeros);

  for (uword i = 0; i < N; ++i) {
    loss.zeros();

    const rowvec b1 = beta_1.row(i);
    const rowvec b2 = beta_2.row(i);
    const rowvec b3 = beta_3.row(i);
    const rowvec l1c = lambda_1c.row(i);
    const rowvec l2c = lambda_2c.row(i);
    const rowvec l3c = lambda_3c.row(i);

    for (uword t = 0; t < Tn; ++t) {
      if (!std::isfinite(y_1(i, t))) continue;  // No held-out response enters membership loss.
      double z1_base = xb_dot(x_1, i, t, b1);
      double z2_base = xb_dot(x_2, i, t, b2);
      double z3_base = xb_dot(x_3, i, t, b3);

      for (uword r = 0; r < rc; ++r) {
        z1_base += f_c(t, r) * l1c(r);
        z2_base += f_c(t, r) * l2c(r);
        z3_base += f_c(t, r) * l3c(r);
      }

      const double y1 = y_1(i, t);
      const double y2 = y_2(i, t);
      const double y3 = y_3(i, t);

      for (int j = 0; j < K; ++j) {
        const uword rj = F[j].n_cols;

        double add1 = 0.0, add2 = 0.0, add3 = 0.0;
        if (rj) {
          for (uword r = 0; r < rj; ++r) {
            add1 += F[j](t, r) * L1[j](i, r);
            add2 += F[j](t, r) * L2[j](i, r);
            add3 += F[j](t, r) * L3[j](i, r);
          }
        }

        const double z1 = z1_base + add1;
        const double z2 = z2_base + add2;
        const double z3 = z3_base + add3;

        loss(j) += w1 * ll_inc(y1, z1, family_1, include_const) +
                   w2 * ll_inc(y2, z2, family_2, include_const) +
                   w3 * ll_inc(y3, z3, family_3, include_const);
      }
    }

    // Assignment uses the same latent penalty as parameter updates/start selection.
    if (latent_penalty > 0.)
      for (int j = 0; j < K; ++j) {
        double sq = 0.;
        if (w1 > 0.) sq += arma::dot(L1[j].row(i), L1[j].row(i));
        if (w2 > 0.) sq += arma::dot(L2[j].row(i), L2[j].row(i));
        if (w3 > 0.) sq += arma::dot(L3[j].row(i), L3[j].row(i));
        loss(j) -= .5 * latent_penalty * sq;
      }
    const uword jstar = loss.index_max();
    g(i) = static_cast<unsigned int>(jstar + 1);
  }

  return Rcpp::List::create(
      _["g"] = g, _["beta_1"] = beta_1, _["beta_2"] = beta_2, _["beta_3"] = beta_3,
      _["lambda_1c"] = lambda_1c, _["lambda_2c"] = lambda_2c, _["lambda_3c"] = lambda_3c,
      _["f_c"] = f_c, _["f_list"] = f_list, _["lambda_1_list"] = lambda_1_list,
      _["lambda_2_list"] = lambda_2_list, _["lambda_3_list"] = lambda_3_list,
      _["r_list"] = params.containsElementNamed("r_list") ? params["r_list"] : R_NilValue);
}
