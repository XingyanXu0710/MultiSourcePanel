// Update group factors and compensate the loadings for changes of basis.

// [[Rcpp::plugins(cpp14)]]
// [[Rcpp::depends(RcppArmadillo)]]
#ifndef ARMA_WARN_LEVEL
#define ARMA_WARN_LEVEL 0
#endif
#include <RcppArmadillo.h>
#include "stable_newton.h"
using namespace Rcpp;
using namespace arma;

// Stable exponential and logit operations.
inline double plogis_stable(double z) {
  if (z >= 0.0) {
    double e = std::exp(-z);
    return 1.0 / (1.0 + e);
  } else {
    double e = std::exp(z);
    return e / (1.0 + e);
  }
}
inline double exp_safe(double z) {
  const double zmax = 700.0;
  if (z > zmax) z = zmax;
  return std::exp(z);
}
inline double softplus_stable(double z) {
  return std::max(z, 0.0) + std::log1p(std::exp(-std::abs(z)));
}

// Compute matrix roots with diagonal stabilization.
static inline arma::mat psd_sqrtm(const arma::mat& Min, double eps = 1e-6) {
  arma::mat M = 0.5 * (Min + Min.t());
  M += eps * arma::eye(M.n_rows, M.n_cols);
  arma::vec d;
  arma::mat U;
  arma::eig_sym(d, U, M);
  for (arma::uword k = 0; k < d.n_elem; ++k) d(k) = std::sqrt(std::max(d(k), 0.0));
  return U * arma::diagmat(d) * U.t();
}
static inline arma::mat psd_invsqrtm(const arma::mat& Min, double eps = 1e-6) {
  arma::mat M = 0.5 * (Min + Min.t());
  M += eps * arma::eye(M.n_rows, M.n_cols);
  arma::vec d;
  arma::mat U;
  arma::eig_sym(d, U, M);
  for (arma::uword k = 0; k < d.n_elem; ++k) {
    if (d(k) <= eps)
      d(k) = 0.0;
    else
      d(k) = 1.0 / std::sqrt(d(k));
  }
  return U * arma::diagmat(d) * U.t();
}

inline void muW(const std::string& fam, double z, double& mu, double& W) {
  if (fam == "binomial") {
    mu = plogis_stable(z);
    const double e = std::exp(-std::abs(z));
    W = e / ((1. + e) * (1. + e));
  } else if (fam == "poisson") {
    mu = exp_safe(z);
    W = mu;
  } else {  // gaussian
    mu = z;
    W = 1.0;
  }
}

// Evaluate the canonical log likelihood up to a constant.
//  - binomial: y*z - softplus(z)
//  - poisson : y*z - exp(z)
inline double loglik_point_canon(double y, double z, const std::string& fam) {
  if (fam == "binomial") {
    return y * z - softplus_stable(z);
  } else if (fam == "poisson") {
    return y * z - exp_safe(z);
  } else {  // gaussian
    return y * z - 0.5 * z * z;
  }
}

// Evaluate the weighted objective for the fallback check.
static double total_loglik_fj_3src(
    const arma::cube& x_1, const arma::cube& x_2, const arma::cube& x_3, const arma::mat& y_1,
    const arma::mat& y_2, const arma::mat& y_3,
    const arma::uvec& g,  // 1..K
    const arma::mat& beta_1, const arma::mat& beta_2, const arma::mat& beta_3,
    const arma::mat& lambda_1c, const arma::mat& lambda_2c, const arma::mat& lambda_3c,
    const arma::mat& f_c, const std::vector<arma::mat>& F, const std::vector<arma::mat>& L1,
    const std::vector<arma::mat>& L2, const std::vector<arma::mat>& L3,
    const std::string& family_1, const std::string& family_2, const std::string& family_3,
    const arma::vec& weights) {
  const arma::uword N = x_1.n_rows;
  const arma::uword Tn = x_1.n_cols;
  const arma::uword p1 = x_1.n_slices;
  const arma::uword p2 = x_2.n_slices;
  const arma::uword p3 = x_3.n_slices;
  const arma::uword rc = f_c.n_cols;
  const int K = (int)F.size();

  double ll = 0.0;

  for (arma::uword i = 0; i < N; ++i) {
    int gi = (int)g(i) - 1;
    if (gi < 0 || gi >= K) continue;

    const arma::mat& Fj = F[gi];    // T x rj
    const arma::mat& L1j = L1[gi];  // N x rj
    const arma::mat& L2j = L2[gi];  // N x rj
    const arma::mat& L3j = L3[gi];  // N x rj
    const arma::uword rj = Fj.n_cols;

    for (arma::uword t = 0; t < Tn; ++t) {
      if (!std::isfinite(y_1(i, t))) continue;  // Mask the backtracking objective too.
      // z1
      double z1 = 0.0;
      for (arma::uword k = 0; k < p1; ++k) z1 += x_1(i, t, k) * beta_1(i, k);
      for (arma::uword r = 0; r < rc; ++r) z1 += f_c(t, r) * lambda_1c(i, r);
      for (arma::uword r = 0; r < rj; ++r) z1 += Fj(t, r) * L1j(i, r);

      // z2
      double z2 = 0.0;
      for (arma::uword k = 0; k < p2; ++k) z2 += x_2(i, t, k) * beta_2(i, k);
      for (arma::uword r = 0; r < rc; ++r) z2 += f_c(t, r) * lambda_2c(i, r);
      for (arma::uword r = 0; r < rj; ++r) z2 += Fj(t, r) * L2j(i, r);

      // z3
      double z3 = 0.0;
      for (arma::uword k = 0; k < p3; ++k) z3 += x_3(i, t, k) * beta_3(i, k);
      for (arma::uword r = 0; r < rc; ++r) z3 += f_c(t, r) * lambda_3c(i, r);
      for (arma::uword r = 0; r < rj; ++r) z3 += Fj(t, r) * L3j(i, r);

      if (weights(0) > 0.0) ll += weights(0) * loglik_point_canon(y_1(i, t), z1, family_1);
      if (weights(1) > 0.0) ll += weights(1) * loglik_point_canon(y_2(i, t), z2, family_2);
      if (weights(2) > 0.0) ll += weights(2) * loglik_point_canon(y_3(i, t), z3, family_3);
    }
  }

  return ll;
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

// [[Rcpp::export]]
Rcpp::List Update_fj_cpp(
    const arma::cube& x_1, const arma::cube& x_2, const arma::cube& x_3, const arma::mat& y_1,
    const arma::mat& y_2, const arma::mat& y_3, const Rcpp::List& params,
    std::string family_1 = "binomial", std::string family_2 = "binomial",
    std::string family_3 = "binomial", double lr = 1.0, double ridge = 0.0,
    Rcpp::NumericVector weights = Rcpp::NumericVector::create(1.0 / 3, 1.0 / 3, 1.0 / 3),
    double latent_penalty = 0.0) {
  if (!std::isfinite(latent_penalty) || latent_penalty < 0.)
    Rcpp::stop("latent_penalty must be finite and nonnegative.");
  const double jitter = 1e-6;
  arma::vec w = get_weights3(weights);

  // Unpack the model parameters.
  arma::uvec g = Rcpp::as<arma::uvec>(params["g"]);  // N (1..K)
  arma::mat beta_1 = Rcpp::as<arma::mat>(params["beta_1"]);
  arma::mat beta_2 = Rcpp::as<arma::mat>(params["beta_2"]);
  arma::mat beta_3 = Rcpp::as<arma::mat>(params["beta_3"]);
  arma::mat lambda_1c = Rcpp::as<arma::mat>(params["lambda_1c"]);
  arma::mat lambda_2c = Rcpp::as<arma::mat>(params["lambda_2c"]);
  arma::mat lambda_3c = Rcpp::as<arma::mat>(params["lambda_3c"]);
  arma::mat f_c = Rcpp::as<arma::mat>(params["f_c"]);
  Rcpp::List f_list = Rcpp::as<Rcpp::List>(params["f_list"]);  // K
  Rcpp::List lambda_1_list = Rcpp::as<Rcpp::List>(params["lambda_1_list"]);
  Rcpp::List lambda_2_list = Rcpp::as<Rcpp::List>(params["lambda_2_list"]);
  Rcpp::List lambda_3_list = Rcpp::as<Rcpp::List>(params["lambda_3_list"]);

  const uword N = x_1.n_rows;
  const uword Tn = x_1.n_cols;
  const uword p1 = x_1.n_slices;
  const uword p2 = x_2.n_slices;
  const uword p3 = x_3.n_slices;
  const uword rc = f_c.n_cols;

  // Check the panel dimensions.
  if (x_2.n_rows != N || x_2.n_cols != Tn) stop("x_2 dims mismatch");
  if (x_3.n_rows != N || x_3.n_cols != Tn) stop("x_3 dims mismatch");
  if (y_1.n_rows != N || y_1.n_cols != Tn) stop("y_1 dims mismatch");
  if (y_2.n_rows != N || y_2.n_cols != Tn) stop("y_2 dims mismatch");
  if (y_3.n_rows != N || y_3.n_cols != Tn) stop("y_3 dims mismatch");
  if (beta_1.n_rows != N || beta_1.n_cols != p1) stop("beta_1 dims mismatch");
  if (beta_2.n_rows != N || beta_2.n_cols != p2) stop("beta_2 dims mismatch");
  if (beta_3.n_rows != N || beta_3.n_cols != p3) stop("beta_3 dims mismatch");
  if (lambda_1c.n_rows != N || lambda_2c.n_rows != N || lambda_3c.n_rows != N)
    stop("lambda_*c N mismatch");
  if (lambda_1c.n_cols != rc || lambda_2c.n_cols != rc || lambda_3c.n_cols != rc)
    stop("lambda_*c rc mismatch");

  const int K = f_list.size();
  std::vector<arma::mat> F(K), L1(K), L2(K), L3(K);
  for (int j = 0; j < K; ++j) {
    F[j] = Rcpp::as<arma::mat>(f_list[j]);
    L1[j] = Rcpp::as<arma::mat>(lambda_1_list[j]);
    L2[j] = Rcpp::as<arma::mat>(lambda_2_list[j]);
    L3[j] = Rcpp::as<arma::mat>(lambda_3_list[j]);
    if (F[j].n_rows != Tn) stop("f_list[[j]] must be T×rj");
    if (L1[j].n_rows != N || L2[j].n_rows != N || L3[j].n_rows != N)
      stop("lambda_*_list[[j]] N mismatch");
    if (F[j].n_cols != L1[j].n_cols || F[j].n_cols != L2[j].n_cols ||
        F[j].n_cols != L3[j].n_cols)
      stop("r_j inconsistent across F/L1/L2/L3");
  }

  // Group unit indices once before looping over dates.
  std::vector<std::vector<arma::uword> > idxv(K);
  for (arma::uword i = 0; i < N; ++i) {
    int gi = (int)g(i) - 1;
    if (gi >= 0 && gi < K) idxv[gi].push_back(i);
  }

  // Save the pre-Newton group factors for the raw conditional-objective check.
  // All loadings remain fixed until the identification operations below.
  const std::vector<arma::mat> F_old = F;

  double ll_old = total_loglik_fj_3src(x_1, x_2, x_3, y_1, y_2, y_3, g, beta_1, beta_2, beta_3,
                                       lambda_1c, lambda_2c, lambda_3c, f_c, F, L1, L2, L3,
                                       family_1, family_2, family_3, w);

  if (latent_penalty > 0.)
    for (const auto& f : F_old) ll_old -= .5 * latent_penalty * arma::accu(arma::square(f));

  // Update each group and date using all active sources.
  for (uword t = 0; t < Tn; ++t) {
    for (int j = 0; j < K; ++j) {
      const uword rj = F[j].n_cols;
      if (rj == 0) continue;
      if (idxv[j].empty()) continue;

      arma::mat Hpos(rj, rj, fill::zeros);
      arma::vec grad(rj, fill::zeros);
      safe_newton::Observations line;

      arma::mat& Fj = F[j];          // T x rj
      const arma::mat& L1j = L1[j];  // N x rj
      const arma::mat& L2j = L2[j];
      const arma::mat& L3j = L3[j];

      for (arma::uword ii = 0; ii < idxv[j].size(); ++ii) {
        arma::uword i = idxv[j][ii];
        if (!std::isfinite(y_1(i, t))) continue;  // Common mask across sources.

        // ---- source 1 ----
        if (w(0) > 0.0) {
          double z1 = 0.0;
          for (uword k = 0; k < p1; ++k) z1 += x_1(i, t, k) * beta_1(i, k);
          for (uword r = 0; r < rc; ++r) z1 += f_c(t, r) * lambda_1c(i, r);
          for (uword r = 0; r < rj; ++r) z1 += Fj(t, r) * L1j(i, r);

          double mu1, W1;
          muW(family_1, z1, mu1, W1);
          line.add(y_1(i, t), z1, L1j.row(i).t(), w(0), family_1);
          for (uword a = 0; a < rj; ++a) {
            const double va = L1j(i, a);
            grad(a) += w(0) * (y_1(i, t) - mu1) * va;
            for (uword b = 0; b < rj; ++b) Hpos(a, b) += w(0) * W1 * va * L1j(i, b);
          }
        }

        // ---- source 2 ----
        if (w(1) > 0.0) {
          double z2 = 0.0;
          for (uword k = 0; k < p2; ++k) z2 += x_2(i, t, k) * beta_2(i, k);
          for (uword r = 0; r < rc; ++r) z2 += f_c(t, r) * lambda_2c(i, r);
          for (uword r = 0; r < rj; ++r) z2 += Fj(t, r) * L2j(i, r);

          double mu2, W2;
          muW(family_2, z2, mu2, W2);
          line.add(y_2(i, t), z2, L2j.row(i).t(), w(1), family_2);
          for (uword a = 0; a < rj; ++a) {
            const double va = L2j(i, a);
            grad(a) += w(1) * (y_2(i, t) - mu2) * va;
            for (uword b = 0; b < rj; ++b) Hpos(a, b) += w(1) * W2 * va * L2j(i, b);
          }
        }

        // ---- source 3 ----
        if (w(2) > 0.0) {
          double z3 = 0.0;
          for (uword k = 0; k < p3; ++k) z3 += x_3(i, t, k) * beta_3(i, k);
          for (uword r = 0; r < rc; ++r) z3 += f_c(t, r) * lambda_3c(i, r);
          for (uword r = 0; r < rj; ++r) z3 += Fj(t, r) * L3j(i, r);

          double mu3, W3;
          muW(family_3, z3, mu3, W3);
          line.add(y_3(i, t), z3, L3j.row(i).t(), w(2), family_3);
          for (uword a = 0; a < rj; ++a) {
            const double va = L3j(i, a);
            grad(a) += w(2) * (y_3(i, t) - mu3) * va;
            for (uword b = 0; b < rj; ++b) Hpos(a, b) += w(2) * W3 * va * L3j(i, b);
          }
        }
      }

      arma::vec current = Fj.row(t).t();
      Hpos.diag() += latent_penalty;
      grad -= latent_penalty * current;
      arma::vec step = safe_newton::solve(Hpos, grad, std::max(ridge, jitter));
      const double a = line.scale(step, lr, &current, latent_penalty);
      Fj.row(t) += a * step.t();
    }
  }

  // Accept or roll back the raw Newton update before identification. Only
  // F changed here, so its penalty is the only nonconstant penalty term.
  double ll_new = total_loglik_fj_3src(x_1, x_2, x_3, y_1, y_2, y_3, g, beta_1, beta_2, beta_3,
                                       lambda_1c, lambda_2c, lambda_3c, f_c, F, L1, L2, L3,
                                       family_1, family_2, family_3, w);

  if (latent_penalty > 0.)
    for (const auto& f : F) ll_new -= .5 * latent_penalty * arma::accu(arma::square(f));

  if (!arma::is_finite(ll_new) || !arma::is_finite(ll_old) ||
      (ll_new < ll_old - 1e-10 * std::max(1., std::abs(ll_old)))) {
    F = F_old;
  }

  // Always enforce Appendix A identification, even after a rejected raw step.
  // Projection plus common-loading compensation preserves fitted eta for the
  // current groups; its change in latent L2 norm must not undo identification.
  // Remove the common projection and adjust the common loadings.
  if (rc > 0) {
    for (int j = 0; j < K; ++j) {
      if (F[j].n_cols == 0) continue;
      if (idxv[j].empty()) continue;

      arma::mat& Fj = F[j];  // T x rj
      const uword rj = Fj.n_cols;

      // idx uvec
      arma::uvec idx(idxv[j].size());
      for (arma::uword k = 0; k < idxv[j].size(); ++k) idx(k) = idxv[j][k];

      // Update_fc_cpp has just enforced fc'fc = T I. Use the exact
      // projection in these coordinates, without a ridge in the projector.
      arma::mat C = (Fj.t() * f_c) / double(Tn);  // rj x rc

      if (w(0) > 0.0) lambda_1c.rows(idx) += L1[j].rows(idx) * C;
      if (w(1) > 0.0) lambda_2c.rows(idx) += L2[j].rows(idx) * C;
      if (w(2) > 0.0) lambda_3c.rows(idx) += L3[j].rows(idx) * C;

      arma::mat proj = f_c * C.t();
      Fj -= proj;
    }
  }

  // Rotate each group basis and compensate the group loadings.
  for (int j = 0; j < K; ++j) {
    const uword rj = F[j].n_cols;
    if (rj == 0) continue;
    if (idxv[j].empty()) continue;

    arma::mat& Fj = F[j];    // T x rj
    arma::mat& L1j = L1[j];  // N x rj
    arma::mat& L2j = L2[j];
    arma::mat& L3j = L3[j];

    // idx uvec
    arma::uvec idx(idxv[j].size());
    for (arma::uword k = 0; k < idxv[j].size(); ++k) idx(k) = idxv[j][k];

    arma::mat Lam1_sub = L1j.rows(idx), Lam2_sub = L2j.rows(idx), Lam3_sub = L3j.rows(idx);
    std::vector<arma::mat*> active_loadings;
    if (w(0) > 0.) active_loadings.push_back(&Lam1_sub);
    if (w(1) > 0.) active_loadings.push_back(&Lam2_sub);
    if (w(2) > 0.) active_loadings.push_back(&Lam3_sub);
    safe_newton::normalize_factors(Fj, active_loadings, double(idx.n_elem));
    if (w(0) > 0.)
      L1j.rows(idx) = Lam1_sub;
    else
      L1j.rows(idx).zeros();
    if (w(1) > 0.)
      L2j.rows(idx) = Lam2_sub;
    else
      L2j.rows(idx).zeros();
    if (w(2) > 0.)
      L3j.rows(idx) = Lam3_sub;
    else
      L3j.rows(idx).zeros();
  }

  if (w(0) <= 0.0) lambda_1c.zeros();
  if (w(1) <= 0.0) lambda_2c.zeros();
  if (w(2) <= 0.0) lambda_3c.zeros();

  // Write the updated matrices back to the parameter list.
  Rcpp::List f_list_out(K), lambda_1_list_out(K), lambda_2_list_out(K), lambda_3_list_out(K);
  for (int j = 0; j < K; ++j) {
    f_list_out[j] = F[j];
    lambda_1_list_out[j] = L1[j];
    lambda_2_list_out[j] = L2[j];
    lambda_3_list_out[j] = L3[j];
  }

  return Rcpp::List::create(
      _["g"] = g, _["beta_1"] = beta_1, _["beta_2"] = beta_2, _["beta_3"] = beta_3,
      _["lambda_1c"] = lambda_1c, _["lambda_2c"] = lambda_2c, _["lambda_3c"] = lambda_3c,
      _["f_c"] = f_c, _["f_list"] = f_list_out, _["lambda_1_list"] = lambda_1_list_out,
      _["lambda_2_list"] = lambda_2_list_out, _["lambda_3_list"] = lambda_3_list_out,
      _["r_list"] = params.containsElementNamed("r_list") ? params["r_list"] : R_NilValue);
}

// [[Rcpp::export]]
Rcpp::List solver_diagnostics_fj_cpp(bool reset = false) {
  return safe_newton::report(reset);
}
