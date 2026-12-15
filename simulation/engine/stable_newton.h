// Safeguard the Newton solves and track numerical diagnostics.

#ifndef GROUPED_STABLE_NEWTON_H
#define GROUPED_STABLE_NEWTON_H
#ifndef ARMA_WARN_LEVEL
#define ARMA_WARN_LEVEL 0
#endif
#include <RcppArmadillo.h>
#include <vector>
#include <cmath>

// Step safeguards impose no bound on final eta. Optional latent penalties
// enter the objective explicitly through the line-search penalty argument.
namespace safe_newton {
struct Diagnostics {
  double solves = 0, adaptive_damping = 0, step_limited = 0, backtracks = 0;
  double rejected_steps = 0, solver_failures = 0, max_accepted_delta_eta = 0;
};
static Diagnostics diagnostics;
static Rcpp::List report(bool reset = false) {
  Rcpp::List out = Rcpp::List::create(
      Rcpp::_["solves"] = diagnostics.solves,
      Rcpp::_["adaptive_damping"] = diagnostics.adaptive_damping,
      Rcpp::_["step_limited"] = diagnostics.step_limited,
      Rcpp::_["backtracks"] = diagnostics.backtracks,
      Rcpp::_["rejected_steps"] = diagnostics.rejected_steps,
      Rcpp::_["solver_failures"] = diagnostics.solver_failures,
      Rcpp::_["max_accepted_delta_eta"] = diagnostics.max_accepted_delta_eta);
  if (reset) diagnostics = Diagnostics();
  return out;
}
static arma::vec solve(const arma::mat& rawH, const arma::vec& grad, double minimum = 0.) {
  ++diagnostics.solves;
  if (!rawH.is_finite() || !grad.is_finite()) {
    ++diagnostics.solver_failures;
    Rcpp::stop("Nonfinite Newton information/gradient; initialization rejected.");
  }
  if (arma::norm(grad, "inf") == 0.) return arma::zeros<arma::vec>(grad.n_elem);
  arma::mat H = 0.5 * (rawH + rawH.t());
  const double scale = std::max(1., arma::abs(H.diag()).max());
  double damping = std::max(minimum, 1e-10 * scale);
  arma::vec step;
  for (int trial = 0; trial < 14; ++trial) {
    arma::mat A = H;
    A.diag() += damping;
    double cond = arma::rcond(A);
    if (std::isfinite(cond) && cond >= 1e-12 &&
        arma::solve(step, A, grad,
                    arma::solve_opts::likely_sympd + arma::solve_opts::no_approx) &&
        step.is_finite() && arma::dot(step, grad) > 0.)
      return step;
    ++diagnostics.adaptive_damping;
    damping *= 10.;
  }
  ++diagnostics.solver_failures;
  Rcpp::stop("Newton direction failed after adaptive damping; initialization rejected.");
  return step;
}
static int family_code(const std::string& fam) {
  return fam == "binomial" ? 1 : (fam == "poisson" ? 2 : 0);
}
static double nll(double y, double eta, int fam) {
  if (fam == 1)
    return (y == 1. ? std::max(-eta, 0.) : std::max(eta, 0.)) +
           std::log1p(std::exp(-std::abs(eta)));
  if (fam == 2) return std::exp(eta) - y * eta;
  double e = y - eta;
  return 0.5 * e * e;
}
struct Observations {
  std::vector<arma::vec> x;
  std::vector<double> y, eta, w;
  std::vector<int> fam;
  void add(double yy, double zz, const arma::vec& xx, double ww, const std::string& ff) {
    x.push_back(xx);
    y.push_back(yy);
    eta.push_back(zz);
    w.push_back(ww);
    fam.push_back(family_code(ff));
  }
  double scale(const arma::vec& step, double initial = 1., const arma::vec* theta = nullptr,
               double penalty = 0.) const {
    if (arma::norm(step, "inf") == 0.) return 0.;
    std::vector<double> de(x.size());
    double maximum = 0., old = 0.;
    for (size_t k = 0; k < x.size(); ++k) {
      de[k] = arma::dot(x[k], step);
      maximum = std::max(maximum, std::abs(de[k]));
      old += w[k] * nll(y[k], eta[k], fam[k]);
    }
    if (penalty > 0.) {
      if (theta == nullptr) Rcpp::stop("Penalty requires current parameters.");
      old += 0.5 * penalty * arma::dot(*theta, *theta);
    }
    if (!std::isfinite(maximum) || !std::isfinite(old)) {
      ++diagnostics.solver_failures;
      Rcpp::stop("Nonfinite Newton line search; initialization rejected.");
    }
    if (maximum == 0. && penalty == 0.) return 0.;
    double a = maximum > 0. ? std::min(initial, 4. / maximum) : initial;
    if (a < initial) ++diagnostics.step_limited;
    for (int trial = 0; trial < 40; ++trial) {
      double next = 0.;
      for (size_t k = 0; k < x.size(); ++k)
        next += w[k] * nll(y[k], eta[k] + a * de[k], fam[k]);
      if (penalty > 0.) {
        arma::vec candidate = (*theta) + a * step;
        next += 0.5 * penalty * arma::dot(candidate, candidate);
      }
      if (std::isfinite(next) && next <= old + 1e-12 * std::max(1., std::abs(old))) {
        diagnostics.max_accepted_delta_eta =
            std::max(diagnostics.max_accepted_delta_eta, a * maximum);
        return a;
      }
      ++diagnostics.backtracks;
      a *= 0.5;
    }
    ++diagnostics.rejected_steps;
    return 0.;
  }
};
// QR avoids squaring the condition number and dropping small Gram directions.
static arma::mat normalize_factors(arma::mat& F, std::vector<arma::mat*>& L, double n_units) {
  arma::mat Q, R;
  if (!F.is_finite() || !arma::qr_econ(Q, R, F)) Rcpp::stop("Factor QR failed.");
  double scale = std::sqrt(double(F.n_rows));
  F = Q * scale;
  for (auto ptr : L) *ptr = (*ptr) * R.t() / scale;
  arma::mat gram(F.n_cols, F.n_cols, arma::fill::zeros);
  for (auto ptr : L) gram += ptr->t() * (*ptr);
  gram /= n_units;
  arma::vec d;
  arma::mat U;
  if (!arma::eig_sym(d, U, 0.5 * (gram + gram.t()))) Rcpp::stop("Loading rotation failed.");
  F = F * U;
  for (auto ptr : L) *ptr = (*ptr) * U;
  return U;
}
}
#endif
