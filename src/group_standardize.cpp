// group_standardize.cpp
// glmb_Standardize_Model (rNormalGLM.cpp) for group_mode without the R-level
// overhead: the same Armadillo expressions in the same order, written into
// the returned matrices, with no as.vector call, no unused matrices and no
// result list.

#include "RcppArmadillo.h"
#include "simfuncs_groups_split.h"

#include <chrono>
#include <cmath>
#include <string>

namespace glmbayes {
namespace sim {
namespace group {

using Rcpp::NumericMatrix;
using Rcpp::NumericVector;

int group_std_method() {
  SEXP opt = Rf_GetOption1(Rf_install("glmbayesCore.group_std"));
  if (Rf_isNull(opt)) return STD_DIRECT;
  if (!Rf_isString(opt) || Rf_length(opt) != 1) {
    Rcpp::stop("options(glmbayesCore.group_std) must be \"legacy\", "
               "\"direct\" or \"compare\".");
  }
  const std::string s = CHAR(STRING_ELT(opt, 0));
  if (s == "legacy") return STD_LEGACY;
  if (s == "direct") return STD_DIRECT;
  if (s == "compare") return STD_COMPARE;
  Rcpp::stop("options(glmbayesCore.group_std) must be \"legacy\", "
             "\"direct\" or \"compare\".");
  return STD_LEGACY;
}

bool group_std_timing() {
  SEXP opt = Rf_GetOption1(Rf_install("glmbayesCore.group_std_timing"));
  return Rf_isLogical(opt) && Rf_length(opt) == 1 &&
         LOGICAL(opt)[0] == TRUE;
}

namespace {
// glmb_Standardize_Model's conditioning messages, same text and thresholds.
void hessian_condition_warning(double kappa_H) {
  if (!R_finite(kappa_H)) {
    Rcpp::Rcout <<
      "[glmb_Standardize_Model][WARNING] Posterior Hessian is not finite.\n"
      "  kappa(H) is NaN or Inf.\n"
      "  Standardization is likely to be numerically unstable.\n";
  } else if (kappa_H > 1e8) {
    Rcpp::Rcout <<
      "[glmb_Standardize_Model][WARNING] Posterior Hessian is effectively singular.\n"
      "  kappa(H) = " << kappa_H << "\n"
      "  Standardization may be unreliable; curvature is dominated by roundoff.\n";
  } else if (kappa_H > 1e6) {
    Rcpp::Rcout <<
      "[glmb_Standardize_Model][WARNING] Posterior Hessian is numerically dangerous.\n"
      "  kappa(H) = " << kappa_H << "\n"
      "  Curvature is extremely uneven; standardization may be unstable.\n";
  } else if (kappa_H > 1e5) {
    Rcpp::Rcout <<
      "[glmb_Standardize_Model][WARNING] Posterior Hessian is severely ill-conditioned.\n"
      "  kappa(H) = " << kappa_H << "\n"
      "  Expect sensitivity to rounding and potential instability.\n";
  }
}

// Largest |a - b| / (1 + |b|); `exact` cleared on any difference (NaN
// matches NaN).
double max_rel(const double* a, const double* b, R_xlen_t n, bool& exact) {
  double m = 0.0;
  for (R_xlen_t i = 0; i < n; ++i) {
    if (std::isnan(a[i]) && std::isnan(b[i])) continue;
    if (a[i] != b[i]) exact = false;
    const double d = std::fabs(a[i] - b[i]) / (1.0 + std::fabs(b[i]));
    if (!(d <= m)) m = d;
  }
  return m;
}

template <typename T>
double field_rel(const T& a, const T& b, bool& exact) {
  if (a.size() != b.size()) {
    exact = false;
    return R_PosInf;
  }
  return max_rel(a.begin(), b.begin(), a.size(), exact);
}
}  // namespace

StdOut group_standardize(const NumericMatrix& x, const NumericMatrix& P,
                         const NumericMatrix& bstar, const NumericMatrix& A1,
                         StdTiming* tm) {
  using clock = std::chrono::steady_clock;
  clock::time_point t_start, mark;
  if (tm) t_start = mark = clock::now();
  auto lap = [&](double StdTiming::*field) {
    if (!tm) return;
    const clock::time_point now = clock::now();
    tm->*field += std::chrono::duration<double>(now - mark).count();
    mark = now;
  };

  const int l1 = x.ncol();
  const int l2 = x.nrow();

  const arma::mat x2(const_cast<double*>(x.begin()), l2, l1, false, true);
  const arma::mat P2(const_cast<double*>(P.begin()), P.nrow(), P.ncol(),
                     false, true);
  const arma::mat b2(const_cast<double*>(bstar.begin()), bstar.nrow(),
                     bstar.ncol(), false, true);
  const arma::mat A1_b(const_cast<double*>(A1.begin()), l1, l1, false, true);

  StdOut out;
  out.bstar2 = NumericVector(l1);
  out.A = NumericMatrix(l1, l1);
  out.x2 = NumericMatrix(l2, l1);
  out.mu2 = NumericMatrix(l1, 1);
  out.P2 = NumericMatrix(l1, l1);
  out.L2Inv = NumericMatrix(l1, l1);
  out.L3Inv = NumericMatrix(l1, l1);

  arma::mat b4(out.bstar2.begin(), l1, 1, false, true);
  arma::mat A4(out.A.begin(), l1, l1, false, true);
  arma::mat x4(out.x2.begin(), l2, l1, false, true);
  arma::mat P5(out.P2.begin(), l1, l1, false, true);
  arma::mat L2Inv(out.L2Inv.begin(), l1, l1, false, true);
  arma::mat L3Inv(out.L3Inv.begin(), l1, l1, false, true);

  arma::vec eigval_1;
  arma::mat eigvec_1;
  arma::vec eigval_2;
  arma::mat eigvec_2;
  const arma::mat ident = arma::mat(l1, l1, arma::fill::eye);
  lap(&StdTiming::alloc);

  eig_sym(eigval_1, eigvec_1, A1_b);
  hessian_condition_warning(eigval_1.max() / eigval_1.min());
  lap(&StdTiming::eig_a1);

  const arma::mat D1 = arma::diagmat(eigval_1);
  const arma::mat L2 = arma::sqrt(D1) * trans(eigvec_1);
  lap(&StdTiming::other_prod);
  const arma::mat D1i = inv_sympd(D1);
  lap(&StdTiming::inv);
  L2Inv = eigvec_1 * sqrt(D1i);
  const arma::mat b3 = L2 * b2;
  lap(&StdTiming::other_prod);
  const arma::mat x3 = x2 * L2Inv;
  lap(&StdTiming::x_prod);
  const arma::mat P3 = trans(L2Inv) * P2 * L2Inv;

  const arma::mat P3Diag = arma::diagmat(arma::diagvec(P3));
  arma::mat epsilon = P3Diag;
  arma::mat P4 = P3Diag;
  lap(&StdTiming::other_prod);
  double scale = 1;
  int check = 0;
  while (check == 0) {
    epsilon = scale * P3Diag;
    P4 = P3 - epsilon;
    eig_sym(eigval_2, eigvec_2, P4);
    if (tm) tm->halving_iters += 1.0;
    if (arma::min(eigval_2) > 0) {
      check = 1;
    } else {
      scale = scale / 2;
    }
  }
  lap(&StdTiming::halving);

  const arma::mat A3 = ident - epsilon;
  lap(&StdTiming::other_prod);

  eig_sym(eigval_2, eigvec_2, epsilon);
  lap(&StdTiming::eig_eps);
  const arma::mat D2 = arma::diagmat(eigval_2);
  const arma::mat L3 = arma::sqrt(D2) * trans(eigvec_2);
  lap(&StdTiming::other_prod);
  const arma::mat D2i = inv_sympd(D2);
  lap(&StdTiming::inv);
  L3Inv = eigvec_2 * sqrt(D2i);
  b4 = L3 * b3;
  lap(&StdTiming::other_prod);
  x4 = x3 * L3Inv;
  lap(&StdTiming::x_prod);
  A4 = trans(L3Inv) * A3 * L3Inv;
  P5 = trans(L3Inv) * P4 * L3Inv;
  lap(&StdTiming::other_prod);

  if (tm) {
    tm->total += std::chrono::duration<double>(clock::now() - t_start).count();
    tm->calls += 1.0;
  }
  return out;
}

void std_compare_update(StdCompare& sc, const StdOut& legacy,
                        const StdOut& direct, double t_legacy,
                        double t_direct) {
  bool exact = true;
  double m = field_rel(direct.bstar2, legacy.bstar2, exact);
  m = std::fmax(m, field_rel(direct.A, legacy.A, exact));
  m = std::fmax(m, field_rel(direct.x2, legacy.x2, exact));
  m = std::fmax(m, field_rel(direct.mu2, legacy.mu2, exact));
  m = std::fmax(m, field_rel(direct.P2, legacy.P2, exact));
  m = std::fmax(m, field_rel(direct.L2Inv, legacy.L2Inv, exact));
  m = std::fmax(m, field_rel(direct.L3Inv, legacy.L3Inv, exact));
  sc.calls += 1.0;
  if (!exact) sc.exact_mismatch += 1.0;
  if (!(m <= 1e-12)) sc.flagged += 1.0;
  if (!(m <= sc.max_std)) sc.max_std = m;
  sc.t_legacy += t_legacy;
  sc.t_direct += t_direct;
}

}  // namespace group
}  // namespace sim
}  // namespace glmbayes
