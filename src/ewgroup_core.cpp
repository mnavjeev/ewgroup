// Compiled core of the adaptive grouped-heterogeneity estimator.
//
// Notation follows the "Estimation Procedure" section of the paper. For a
// target cell j and every cell k,
//
//   g_jk  = Omega_k (b_k - b_j) / sigma2,   Omega_k = gamma (I - gamma Sigma_k)^{-1}
//   w_jk  proportional to exp(-(b_k - b_j)' g_jk / 2), normalized over k
//   N_j   = sum_k w_jk (b_k - b_j)
//   Gamma_j = sum_k w_jk C_k,               C_k = gamma Sigma_k
//   s_j   = H_j N_j,                        H_j = (I - Gamma_j)^{-1}
//
// so that tilde_j = b_j + s_j. The Jacobian of tilde_j with respect to b_j is
// P_j = I + U_j with
//
//   U_j = H_j [ sum_k w_jk (b_k - b_j + C_k s_j)(g_jk - gbar_j)' - (1 - w_jj) I ],
//
// where gbar_j = sum_k w_jk g_jk. SURE needs only tr(Sigma_j U_j).
//
// Work is O(J^2 d^2) time and O(J d^2) memory unless the J x J weight matrix
// is requested. Target cells are independent, so they can be split across
// threads; each thread writes only its own cells and all reductions happen
// afterwards in a fixed order, so results do not depend on the thread count.

#include <Rcpp.h>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <exception>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <thread>
#include <vector>

namespace {

using Vec = std::vector<double>;

const char* kNonfinite =
  "Nonfinite numerical result; rescale beta_hat and its covariance.";

size_t checked_size(double a, double b) {
  const double n = a * b;
  if (!(a >= 1) || !(b >= 1) || n > static_cast<double>(R_XLEN_T_MAX) ||
      n > static_cast<double>(Vec().max_size())) {
    throw std::runtime_error("Requested estimator workspace is too large.");
  }
  return static_cast<size_t>(n);
}

// Inputs that do not depend on gamma.
struct Problem {
  int J = 0;
  int d = 0;
  bool diagonal = true;
  double sigma2 = 1;
  Vec B;            // J x d, row-major
  Vec Sigma;        // J blocks of d x d, row-major, symmetrized
  Vec trace_sigma;  // J
};

// Inputs that depend on gamma. Diagonal problems store only diagonals.
struct Tuning {
  double gamma = 0;
  Vec omega;   // Omega_k / sigma2
  Vec scaled;  // C_k = gamma Sigma_k
};

// Per-cell results. Pointers refer to R-owned storage (or are null).
struct Results {
  Vec adjustment;            // J x d, row-major: s_j
  Vec trace;                 // J: tr(Sigma_j U_j)
  double* weights = nullptr; // J x J, column-major
  double* jacobian = nullptr;// d x d x J, column-major blocks
};

struct Workspace {
  Vec diff, g, N, gbar, G, M, T, H, s, Q, U, cs, lu;
  Vec wbuf, gbuf;  // full-covariance path only
};

// Invert the n x n row-major matrix A (overwritten) into inv by Gauss-Jordan
// elimination with partial pivoting. Returns false if A is singular.
bool invert(double* A, int n, double* inv) {
  for (int i = 0; i < n * n; ++i) inv[i] = 0.0;
  for (int i = 0; i < n; ++i) inv[i * n + i] = 1.0;
  for (int col = 0; col < n; ++col) {
    int piv = col;
    double best = std::abs(A[col * n + col]);
    for (int r = col + 1; r < n; ++r) {
      const double v = std::abs(A[r * n + col]);
      if (v > best) {
        best = v;
        piv = r;
      }
    }
    if (!(best > 0) || !std::isfinite(best)) return false;
    if (piv != col) {
      for (int c = 0; c < n; ++c) {
        std::swap(A[col * n + c], A[piv * n + c]);
        std::swap(inv[col * n + c], inv[piv * n + c]);
      }
    }
    const double p = A[col * n + col];
    for (int c = 0; c < n; ++c) {
      A[col * n + c] /= p;
      inv[col * n + c] /= p;
    }
    for (int r = 0; r < n; ++r) {
      if (r == col) continue;
      const double f = A[r * n + col];
      if (f == 0.0) continue;
      for (int c = 0; c < n; ++c) {
        A[r * n + c] -= f * A[col * n + c];
        inv[r * n + c] -= f * inv[col * n + c];
      }
    }
  }
  return true;
}

// True if the symmetric n x n row-major matrix A is positive definite, judged
// by a Cholesky factorization. A is not changed; L is n x n scratch space.
bool positive_definite(const double* A, int n, double* L) {
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j <= i; ++j) {
      double s = A[i * n + j];
      for (int k = 0; k < j; ++k) s -= L[i * n + k] * L[j * n + k];
      if (i == j) {
        if (!(s > 0) || !std::isfinite(s)) return false;
        L[i * n + i] = std::sqrt(s);
      } else {
        L[i * n + j] = s / L[j * n + j];
      }
    }
  }
  return true;
}

Problem make_problem(const Rcpp::NumericMatrix& B,
                     const Rcpp::NumericVector& Sigma_hat,
                     const double sigma2) {
  if (!Sigma_hat.hasAttribute("dim")) {
    throw std::runtime_error("Sigma_hat must be a d by d by J array.");
  }
  Rcpp::IntegerVector dims = Sigma_hat.attr("dim");
  Problem P;
  P.J = B.nrow();
  P.d = B.ncol();
  const int J = P.J;
  const int d = P.d;
  if (dims.size() != 3 || dims[0] != d || dims[1] != d || dims[2] != J) {
    throw std::runtime_error("Sigma_hat must be a d by d by J array matching beta_hat.");
  }
  if (!std::isfinite(sigma2) || sigma2 <= 0) {
    throw std::runtime_error("sigma2 must be a positive finite scalar.");
  }
  P.sigma2 = sigma2;
  const size_t dd = checked_size(d, d);
  P.B.resize(checked_size(J, d));
  P.Sigma.resize(checked_size(static_cast<double>(J), static_cast<double>(dd)));
  P.trace_sigma.assign(J, 0.0);

  for (int r = 0; r < d; ++r) {
    double lo = std::numeric_limits<double>::infinity();
    double hi = -lo;
    for (int k = 0; k < J; ++k) {
      const double v = B(k, r);
      if (!std::isfinite(v)) throw std::runtime_error("beta_hat must contain only finite values.");
      P.B[static_cast<size_t>(k) * d + r] = v;
      lo = std::min(lo, v);
      hi = std::max(hi, v);
    }
    // Differences between cells must be representable.
    if (!std::isfinite(hi - lo)) throw std::runtime_error(kNonfinite);
  }
  for (int k = 0; k < J; ++k) {
    const size_t off = static_cast<size_t>(k) * dd;
    for (int r = 0; r < d; ++r) {
      for (int c = 0; c < d; ++c) {
        const double v = 0.5 * Sigma_hat[off + r + static_cast<size_t>(c) * d] +
                         0.5 * Sigma_hat[off + c + static_cast<size_t>(r) * d];
        if (!std::isfinite(v)) throw std::runtime_error("Sigma_hat must contain only finite values.");
        P.Sigma[off + static_cast<size_t>(r) * d + c] = v;
        if (r != c && v != 0.0) P.diagonal = false;
      }
      P.trace_sigma[k] += P.Sigma[off + static_cast<size_t>(r) * d + r];
    }
  }
  return P;
}

Tuning make_tuning(const Problem& P, const double gamma) {
  if (!std::isfinite(gamma) || gamma <= 0) {
    throw std::runtime_error("gamma must be a positive finite scalar.");
  }
  const int J = P.J;
  const int d = P.d;
  const size_t dd = static_cast<size_t>(d) * d;
  Tuning T;
  T.gamma = gamma;
  if (P.diagonal) {
    T.omega.resize(static_cast<size_t>(J) * d);
    T.scaled.resize(static_cast<size_t>(J) * d);
    for (int k = 0; k < J; ++k) {
      for (int r = 0; r < d; ++r) {
        const double c = gamma * P.Sigma[static_cast<size_t>(k) * dd + r * d + r];
        const double denom = 1.0 - c;
        if (!(denom > 0)) {
          throw std::runtime_error("gamma must satisfy gamma * max_j lambda_max(Sigma_hat[[j]]) < 1.");
        }
        const double om = gamma / denom / P.sigma2;
        if (!std::isfinite(om) || !std::isfinite(c)) throw std::runtime_error(kNonfinite);
        T.omega[static_cast<size_t>(k) * d + r] = om;
        T.scaled[static_cast<size_t>(k) * d + r] = c;
      }
    }
    return T;
  }
  T.omega.resize(static_cast<size_t>(J) * dd);
  T.scaled.resize(static_cast<size_t>(J) * dd);
  Vec A(dd), inv(dd), chol(dd);
  for (int k = 0; k < J; ++k) {
    const double* S = &P.Sigma[static_cast<size_t>(k) * dd];
    double* C = &T.scaled[static_cast<size_t>(k) * dd];
    for (size_t i = 0; i < dd; ++i) {
      C[i] = gamma * S[i];
      A[i] = -C[i];
      if (!std::isfinite(C[i])) throw std::runtime_error(kNonfinite);
    }
    for (int r = 0; r < d; ++r) A[r * d + r] += 1.0;
    // I - gamma Sigma_k must be positive definite, as in the diagonal case.
    if (!positive_definite(A.data(), d, chol.data())) {
      throw std::runtime_error("gamma must satisfy gamma * max_j lambda_max(Sigma_hat[[j]]) < 1.");
    }
    if (!invert(A.data(), d, inv.data())) {
      throw std::runtime_error("Non-invertible distance-scaling matrix; gamma is too large.");
    }
    double* O = &T.omega[static_cast<size_t>(k) * dd];
    for (size_t i = 0; i < dd; ++i) {
      O[i] = gamma * inv[i] / P.sigma2;
      if (!std::isfinite(O[i])) throw std::runtime_error(kNonfinite);
    }
  }
  return T;
}

void prepare_workspace(Workspace& w, const Problem& P) {
  const int d = P.d;
  const size_t dd = static_cast<size_t>(d) * d;
  // The buffers are tiny, and the workspaces of all threads are allocated one
  // after another, so without padding buffers of different threads can share
  // a 64-byte cache line. Writes from one thread then evict the line from the
  // other threads' caches (false sharing), and with d > 1 several threads can
  // be slower than one. One spare cache line (8 doubles) after every buffer
  // prevents this. The code reads and writes only the first d or d * d (or J,
  // J * d) entries; the padding is only ever zeroed by std::fill.
  const size_t pad = 8;
  w.diff.assign(d + pad, 0.0);
  w.g.assign(d + pad, 0.0);
  w.N.assign(d + pad, 0.0);
  w.gbar.assign(d + pad, 0.0);
  w.G.assign(dd + pad, 0.0);
  w.M.assign(dd + pad, 0.0);
  w.T.assign(dd + pad, 0.0);
  w.H.assign(dd + pad, 0.0);
  w.s.assign(d + pad, 0.0);
  w.Q.assign(dd + pad, 0.0);
  w.U.assign(dd + pad, 0.0);
  w.cs.assign(d + pad, 0.0);
  w.lu.assign(dd + pad, 0.0);
  if (!P.diagonal) {
    w.wbuf.assign(P.J + pad, 0.0);
    w.gbuf.assign(static_cast<size_t>(P.J) * d + pad, 0.0);
  }
}

void write_adjustment(const Problem& P, int j, const Workspace& w, Results& out) {
  for (int r = 0; r < P.d; ++r) {
    if (!std::isfinite(w.s[r])) throw std::runtime_error(kNonfinite);
    out.adjustment[static_cast<size_t>(j) * P.d + r] = w.s[r];
  }
}

// Diagonal covariances (including scalar estimates). All sums over k are
// accumulated in one pass: with C_k diagonal,
//   sum_k w (b_k - b_j + C_k s)(g_k - gbar)'
//     = [M - N gbar'] + diag(s) [T - diag(Gamma) 1 gbar'],
// where M = sum_k w (b_k - b_j) g_k' and T[r, c] = sum_k w C_k[r] g_k[c].
void cell_diagonal(const Problem& P, const Tuning& Tu, int j, bool want_jac,
                   Workspace& w, Results& out) {
  const int J = P.J;
  const int d = P.d;
  const size_t dd = static_cast<size_t>(d) * d;
  const double* bj = &P.B[static_cast<size_t>(j) * d];
  std::fill(w.N.begin(), w.N.end(), 0.0);
  std::fill(w.gbar.begin(), w.gbar.end(), 0.0);
  std::fill(w.G.begin(), w.G.begin() + d, 0.0);
  std::fill(w.M.begin(), w.M.end(), 0.0);
  std::fill(w.T.begin(), w.T.end(), 0.0);
  double others = 0.0;  // sum of unnormalized weights on k != j (w_jj = 1)

  for (int k = 0; k < J; ++k) {
    const double* bk = &P.B[static_cast<size_t>(k) * d];
    const double* om = &Tu.omega[static_cast<size_t>(k) * d];
    double q = 0.0;
    for (int r = 0; r < d; ++r) {
      w.diff[r] = bk[r] - bj[r];
      w.g[r] = om[r] * w.diff[r];
      q += w.diff[r] * w.g[r];
    }
    if (std::isnan(q)) throw std::runtime_error(kNonfinite);
    const double wk = std::exp(-0.5 * q);
    if (out.weights) out.weights[j + static_cast<size_t>(k) * J] = wk;
    if (wk == 0.0) continue;
    if (k != j) others += wk;
    const double* ck = &Tu.scaled[static_cast<size_t>(k) * d];
    for (int r = 0; r < d; ++r) {
      w.N[r] += wk * w.diff[r];
      w.gbar[r] += wk * w.g[r];
      w.G[r] += wk * ck[r];
    }
    if (want_jac) {
      for (int r = 0; r < d; ++r) {
        const double a = wk * w.diff[r];
        const double b = wk * ck[r];
        for (int c = 0; c < d; ++c) {
          w.M[r * d + c] += a * w.g[c];
          w.T[r * d + c] += b * w.g[c];
        }
      }
    } else {
      for (int r = 0; r < d; ++r) {
        w.M[r] += wk * w.diff[r] * w.g[r];
        w.T[r] += wk * ck[r] * w.g[r];
      }
    }
  }

  const double total = 1.0 + others;
  const double inv = 1.0 / total;
  const double not_self = others * inv;  // 1 - w_jj
  for (int r = 0; r < d; ++r) {
    w.N[r] *= inv;
    w.gbar[r] *= inv;
    w.G[r] *= inv;
    const double denom = 1.0 - w.G[r];
    if (!(denom > 0)) throw std::runtime_error("Non-positive debiasing matrix; gamma is too large.");
    w.H[r] = 1.0 / denom;
    w.s[r] = w.H[r] * w.N[r];
  }
  const double* Sj = &P.Sigma[static_cast<size_t>(j) * dd];
  double trace = 0.0;
  if (want_jac) {
    for (int r = 0; r < d; ++r) {
      for (int c = 0; c < d; ++c) {
        double q = inv * w.M[r * d + c] - w.N[r] * w.gbar[c] +
          w.s[r] * (inv * w.T[r * d + c] - w.G[r] * w.gbar[c]);
        if (r == c) q -= not_self;
        w.U[r * d + c] = w.H[r] * q;
      }
      trace += Sj[r * d + r] * w.U[r * d + r];
    }
    double* jac = out.jacobian + static_cast<size_t>(j) * dd;
    for (int r = 0; r < d; ++r) {
      for (int c = 0; c < d; ++c) {
        jac[r + static_cast<size_t>(c) * d] = w.U[r * d + c] + (r == c ? 1.0 : 0.0);
      }
    }
  } else {
    for (int r = 0; r < d; ++r) {
      const double q = inv * w.M[r] - w.N[r] * w.gbar[r] +
        w.s[r] * (inv * w.T[r] - w.G[r] * w.gbar[r]) - not_self;
      trace += Sj[r * d + r] * w.H[r] * q;
    }
  }
  if (!std::isfinite(trace)) throw std::runtime_error(kNonfinite);
  out.trace[j] = trace;
  write_adjustment(P, j, w, out);
  if (out.weights) {
    for (int k = 0; k < J; ++k) out.weights[j + static_cast<size_t>(k) * J] *= inv;
  }
}

// Scalar estimates when neither the Jacobian nor the weights are wanted: the
// same calculation as cell_diagonal() with d = 1, in the same order, but as a
// tight loop. This is the common case and dominates the cost of the SURE grid.
void cell_scalar(const Problem& P, const Tuning& Tu, int j, Results& out) {
  const int J = P.J;
  const double* b = P.B.data();
  const double* om = Tu.omega.data();
  const double* cs = Tu.scaled.data();
  const double bj = b[j];
  double others = 0.0, N = 0.0, gbar = 0.0, G = 0.0, M = 0.0, T = 0.0;
  for (int k = 0; k < J; ++k) {
    const double diff = b[k] - bj;
    const double g = om[k] * diff;
    const double q = diff * g;
    if (std::isnan(q)) throw std::runtime_error(kNonfinite);
    const double wk = std::exp(-0.5 * q);
    if (wk == 0.0) continue;
    if (k != j) others += wk;
    N += wk * diff;
    gbar += wk * g;
    G += wk * cs[k];
    M += wk * diff * g;
    T += wk * cs[k] * g;
  }
  const double inv = 1.0 / (1.0 + others);
  const double not_self = others * inv;
  N *= inv;
  gbar *= inv;
  G *= inv;
  const double denom = 1.0 - G;
  if (!(denom > 0)) throw std::runtime_error("Non-positive debiasing matrix; gamma is too large.");
  const double H = 1.0 / denom;
  const double s = H * N;
  const double q = inv * M - N * gbar + s * (inv * T - G * gbar) - not_self;
  const double trace = P.Sigma[j] * H * q;
  if (!std::isfinite(trace) || !std::isfinite(s)) throw std::runtime_error(kNonfinite);
  out.trace[j] = trace;
  out.adjustment[j] = s;
}

// Full covariance matrices. The first pass forms the weights, N, gbar and
// Gamma; the second pass, which needs s, forms U. Accumulating U in one pass
// would cost O(d^3) per pair of cells instead of O(d^2).
void cell_full(const Problem& P, const Tuning& Tu, int j, bool want_jac,
               Workspace& w, Results& out) {
  const int J = P.J;
  const int d = P.d;
  const size_t dd = static_cast<size_t>(d) * d;
  const double* bj = &P.B[static_cast<size_t>(j) * d];
  std::fill(w.N.begin(), w.N.end(), 0.0);
  std::fill(w.gbar.begin(), w.gbar.end(), 0.0);
  std::fill(w.G.begin(), w.G.end(), 0.0);
  double others = 0.0;

  for (int k = 0; k < J; ++k) {
    const double* bk = &P.B[static_cast<size_t>(k) * d];
    const double* om = &Tu.omega[static_cast<size_t>(k) * dd];
    for (int r = 0; r < d; ++r) w.diff[r] = bk[r] - bj[r];
    double q = 0.0;
    double* gk = &w.gbuf[static_cast<size_t>(k) * d];
    for (int r = 0; r < d; ++r) {
      double v = 0.0;
      for (int c = 0; c < d; ++c) v += om[r * d + c] * w.diff[c];
      gk[r] = v;
      q += w.diff[r] * v;
    }
    if (std::isnan(q)) throw std::runtime_error(kNonfinite);
    const double wk = std::exp(-0.5 * q);
    w.wbuf[k] = wk;
    if (out.weights) out.weights[j + static_cast<size_t>(k) * J] = wk;
    if (wk == 0.0) continue;
    if (k != j) others += wk;
    const double* ck = &Tu.scaled[static_cast<size_t>(k) * dd];
    for (int r = 0; r < d; ++r) {
      w.N[r] += wk * w.diff[r];
      w.gbar[r] += wk * gk[r];
    }
    for (size_t i = 0; i < dd; ++i) w.G[i] += wk * ck[i];
  }

  const double total = 1.0 + others;
  const double inv = 1.0 / total;
  const double not_self = others * inv;
  for (int r = 0; r < d; ++r) {
    w.N[r] *= inv;
    w.gbar[r] *= inv;
  }
  for (size_t i = 0; i < dd; ++i) w.lu[i] = -inv * w.G[i];
  for (int r = 0; r < d; ++r) w.lu[r * d + r] += 1.0;
  // w.M is not otherwise used for full covariances, so it serves as scratch.
  if (!positive_definite(w.lu.data(), d, w.M.data())) {
    throw std::runtime_error("Non-positive debiasing matrix; gamma is too large.");
  }
  if (!invert(w.lu.data(), d, w.H.data())) {
    throw std::runtime_error("Non-invertible debiasing matrix; gamma is too large.");
  }
  for (int r = 0; r < d; ++r) {
    double v = 0.0;
    for (int c = 0; c < d; ++c) v += w.H[r * d + c] * w.N[c];
    w.s[r] = v;
  }

  std::fill(w.Q.begin(), w.Q.end(), 0.0);
  for (int k = 0; k < J; ++k) {
    const double wk = w.wbuf[k];
    if (wk == 0.0) continue;
    const double* bk = &P.B[static_cast<size_t>(k) * d];
    const double* ck = &Tu.scaled[static_cast<size_t>(k) * dd];
    const double* gk = &w.gbuf[static_cast<size_t>(k) * d];
    for (int r = 0; r < d; ++r) {
      double v = 0.0;
      for (int c = 0; c < d; ++c) v += ck[r * d + c] * w.s[c];
      w.cs[r] = wk * (bk[r] - bj[r] + v);
    }
    for (int c = 0; c < d; ++c) w.g[c] = gk[c] - w.gbar[c];
    for (int r = 0; r < d; ++r) {
      const double a = w.cs[r];
      for (int c = 0; c < d; ++c) w.Q[r * d + c] += a * w.g[c];
    }
  }
  for (size_t i = 0; i < dd; ++i) w.Q[i] *= inv;
  for (int r = 0; r < d; ++r) w.Q[r * d + r] -= not_self;
  for (int r = 0; r < d; ++r) {
    for (int c = 0; c < d; ++c) {
      double v = 0.0;
      for (int m = 0; m < d; ++m) v += w.H[r * d + m] * w.Q[m * d + c];
      w.U[r * d + c] = v;
    }
  }
  const double* Sj = &P.Sigma[static_cast<size_t>(j) * dd];
  double trace = 0.0;
  for (int r = 0; r < d; ++r) {
    for (int c = 0; c < d; ++c) trace += Sj[r * d + c] * w.U[c * d + r];
  }
  if (!std::isfinite(trace)) throw std::runtime_error(kNonfinite);
  out.trace[j] = trace;
  if (want_jac) {
    double* jac = out.jacobian + static_cast<size_t>(j) * dd;
    for (int r = 0; r < d; ++r) {
      for (int c = 0; c < d; ++c) {
        jac[r + static_cast<size_t>(c) * d] = w.U[r * d + c] + (r == c ? 1.0 : 0.0);
      }
    }
  }
  write_adjustment(P, j, w, out);
  if (out.weights) {
    for (int k = 0; k < J; ++k) out.weights[j + static_cast<size_t>(k) * J] *= inv;
  }
}

// Run body(j, workspace) for j = 0, ..., n - 1 on `threads` threads. The
// calling thread takes part and is the only one that talks to R: it checks for
// user interrupts and rethrows the first error raised by any thread.
template <class Body>
void for_each_cell(const Problem& P, int threads, Body body) {
  const int n = P.J;
  threads = std::max(1, std::min(threads, n));
  std::vector<Workspace> spaces(threads);
  for (auto& w : spaces) prepare_workspace(w, P);
  // Check for interrupts roughly every few million pair evaluations.
  const double per_cell = static_cast<double>(n) * P.d * P.d;
  const int check_every = static_cast<int>(std::max(1.0, std::min(1e6, 4e6 / per_cell)));

  if (threads == 1) {
    for (int j = 0; j < n; ++j) {
      if (j % check_every == 0) Rcpp::checkUserInterrupt();
      body(j, spaces[0]);
    }
    return;
  }

  std::atomic<int> next(0);
  std::atomic<bool> stop(false);
  std::exception_ptr error = nullptr;
  std::mutex error_mutex;
  auto record = [&](std::exception_ptr e) {
    std::lock_guard<std::mutex> lock(error_mutex);
    if (!error) error = e;
    stop = true;
  };
  auto worker = [&](int t) {
    try {
      while (!stop) {
        const int j = next.fetch_add(1);
        if (j >= n) break;
        body(j, spaces[t]);
      }
    } catch (...) {
      record(std::current_exception());
    }
  };
  std::vector<std::thread> pool;
  pool.reserve(threads - 1);
  try {
    for (int t = 1; t < threads; ++t) pool.emplace_back(worker, t);
  } catch (...) {
    stop = true;
    for (auto& th : pool) th.join();
    throw;
  }
  int done = 0;
  try {
    while (!stop) {
      const int j = next.fetch_add(1);
      if (j >= n) break;
      body(j, spaces[0]);
      if (++done % check_every == 0) Rcpp::checkUserInterrupt();
    }
  } catch (...) {
    stop = true;
    for (auto& th : pool) th.join();
    throw;
  }
  for (auto& th : pool) th.join();
  if (error) std::rethrow_exception(error);
  Rcpp::checkUserInterrupt();
}

void run(const Problem& P, const Tuning& Tu, bool want_jac, int threads, Results& out) {
  out.adjustment.assign(static_cast<size_t>(P.J) * P.d, 0.0);
  out.trace.assign(P.J, 0.0);
  const bool scalar = P.d == 1 && !want_jac && out.weights == nullptr;
  for_each_cell(P, threads, [&](int j, Workspace& w) {
    if (scalar) {
      cell_scalar(P, Tu, j, out);
    } else if (P.diagonal) {
      cell_diagonal(P, Tu, j, want_jac, w, out);
    } else {
      cell_full(P, Tu, j, want_jac, w, out);
    }
  });
}

// SURE for the blend b + alpha s:  r(alpha) = alpha^2 A + 2 alpha D + R0, with
// A = sum_j ||s_j||^2, D = sigma2 sum_j tr(Sigma_j U_j), R0 = sigma2 sum_j
// tr(Sigma_j). Ratios are formed on the log scale so that changing the units
// of b (and Sigma) cannot underflow or overflow the decision.
struct Mix {
  double alpha = 0, alpha_unconstrained = 0, sure_A = 0, sure_D = 0;
  double naive_risk = 0, risk_ratio = NA_REAL;
};

Mix mix(const Problem& P, const Results& R) {
  Mix m;
  double scale = 0.0;
  for (double v : R.adjustment) scale = std::max(scale, std::abs(v));
  double norm_sum = 0.0;
  if (scale > 0) {
    for (double v : R.adjustment) {
      const double z = v / scale;
      norm_sum += z * z;
    }
  }
  double trace_sum = 0.0;
  for (double v : R.trace) trace_sum += v;
  double sigma_sum = 0.0;
  for (double v : P.trace_sigma) sigma_sum += v;
  if (!std::isfinite(trace_sum) || !std::isfinite(scale) || !std::isfinite(sigma_sum)) {
    throw std::runtime_error(kNonfinite);
  }
  const double log_A = scale > 0 ? 2.0 * std::log(scale) + std::log(norm_sum) : 0.0;
  m.sure_A = scale > 0 ? std::exp(log_A) : 0.0;
  m.sure_D = P.sigma2 * trace_sum;
  m.naive_risk = P.sigma2 * sigma_sum;
  if (scale > 0 && trace_sum != 0) {
    const double log_ratio = std::log(P.sigma2) + std::log(std::abs(trace_sum)) - log_A;
    m.alpha_unconstrained = -std::copysign(std::exp(log_ratio), trace_sum);
  }
  m.alpha = std::min(1.0, std::max(0.0, m.alpha_unconstrained));
  if (sigma_sum > 0) {
    const double a_ratio = scale > 0 ?
      std::exp(log_A - std::log(P.sigma2) - std::log(sigma_sum)) : 0.0;
    const double d_ratio = trace_sum / sigma_sum;
    m.risk_ratio = 1.0 + m.alpha * (m.alpha * a_ratio + 2.0 * d_ratio);
  }
  return m;
}

Rcpp::NumericMatrix row_major_to_R(const Vec& x, int rows, int cols) {
  Rcpp::NumericMatrix out(rows, cols);
  for (int i = 0; i < rows; ++i) {
    for (int c = 0; c < cols; ++c) out(i, c) = x[static_cast<size_t>(i) * cols + c];
  }
  return out;
}

Rcpp::NumericMatrix tilde_matrix(const Problem& P, const Vec& adjustment) {
  Rcpp::NumericMatrix out(P.J, P.d);
  for (int i = 0; i < P.J; ++i) {
    for (int c = 0; c < P.d; ++c) {
      const size_t at = static_cast<size_t>(i) * P.d + c;
      out(i, c) = P.B[at] + adjustment[at];
      if (!std::isfinite(out(i, c))) throw std::runtime_error(kNonfinite);
    }
  }
  return out;
}

Rcpp::NumericVector derivative_trace(const Problem& P, const Vec& trace) {
  Rcpp::NumericVector out(P.J);
  for (int j = 0; j < P.J; ++j) out[j] = P.trace_sigma[j] + trace[j];
  return out;
}

int check_threads(const int threads) {
  if (threads < 1 || threads == NA_INTEGER) {
    throw std::runtime_error("threads must be a positive integer.");
  }
  return threads;
}

} // namespace

// Fit the estimator for one value of gamma. The signature and returned names
// are kept stable because the paper's simulation code calls this function
// directly through Rcpp::sourceCpp().
// [[Rcpp::export]]
Rcpp::List ewgroup_core_cpp(const Rcpp::NumericMatrix& B,
                            const Rcpp::NumericVector& Sigma_hat,
                            const double sigma2,
                            const double gamma,
                            const bool return_jacobian = true,
                            const bool return_weights = true,
                            const int threads = 1) {
  const Problem P = make_problem(B, Sigma_hat, sigma2);
  const Tuning Tu = make_tuning(P, gamma);
  Results R;
  Rcpp::NumericMatrix weights_out;
  Rcpp::NumericVector jacobian_out;
  if (return_weights) {
    checked_size(P.J, P.J);
    weights_out = Rcpp::NumericMatrix(P.J, P.J);
    R.weights = weights_out.begin();
  }
  if (return_jacobian) {
    jacobian_out = Rcpp::NumericVector(checked_size(P.J, static_cast<double>(P.d) * P.d));
    R.jacobian = jacobian_out.begin();
  }
  run(P, Tu, return_jacobian, check_threads(threads), R);
  const Mix m = mix(P, R);

  Rcpp::List jacobian(return_jacobian ? P.J : 0);
  if (return_jacobian) {
    const size_t dd = static_cast<size_t>(P.d) * P.d;
    for (int j = 0; j < P.J; ++j) {
      Rcpp::NumericMatrix Pj(P.d, P.d);
      std::copy(jacobian_out.begin() + j * dd, jacobian_out.begin() + (j + 1) * dd, Pj.begin());
      jacobian[j] = Pj;
    }
  }
  Rcpp::RObject weights_return = R_NilValue;
  if (return_weights) weights_return = weights_out;
  return Rcpp::List::create(
    Rcpp::Named("tilde") = tilde_matrix(P, R.adjustment),
    Rcpp::Named("adjustment") = row_major_to_R(R.adjustment, P.J, P.d),
    Rcpp::Named("alpha") = m.alpha,
    Rcpp::Named("alpha_unconstrained") = m.alpha_unconstrained,
    Rcpp::Named("sure_A") = m.sure_A,
    Rcpp::Named("sure_D") = m.sure_D,
    Rcpp::Named("weights") = weights_return,
    Rcpp::Named("jacobian") = jacobian,
    Rcpp::Named("derivative_trace") = derivative_trace(P, R.trace),
    Rcpp::Named("naive_risk") = m.naive_risk,
    Rcpp::Named("risk_ratio") = m.risk_ratio
  );
}

namespace {

// Per-cell contributions to the SURE risk ratio: out[j] sums over j to
// risk_ratio - 1. Formed from scaled pieces, like mix(). Returns false if they
// are not finite (or the ratio is undefined because every Sigma_j is zero).
bool ratio_terms(const Problem& P, const Results& R, double alpha, double* out) {
  double sigma_sum = 0.0;
  for (double v : P.trace_sigma) sigma_sum += v;
  if (!(sigma_sum > 0)) return false;
  double scale = 0.0;
  for (double v : R.adjustment) scale = std::max(scale, std::abs(v));
  const double a = scale > 0 ?
    std::exp(2.0 * std::log(scale) - std::log(P.sigma2) - std::log(sigma_sum)) : 0.0;
  for (int j = 0; j < P.J; ++j) {
    double norm = 0.0;
    if (scale > 0) {
      for (int c = 0; c < P.d; ++c) {
        const double z = R.adjustment[static_cast<size_t>(j) * P.d + c] / scale;
        norm += z * z;
      }
    }
    out[j] = alpha * (alpha * a * norm + 2.0 * R.trace[j] / sigma_sum);
    if (!std::isfinite(out[j])) return false;
  }
  return true;
}

} // namespace

// Evaluate SURE on a grid of gamma values. The minimizer of the estimated risk
// is found first (the smallest gamma if several tie). With one_se = true the
// returned fit is instead the smallest gamma whose estimated risk ratio is
// within one standard error of the minimum, where the standard error of the
// difference from the minimum is sqrt(J) times the standard deviation of the
// per-cell differences. Smaller gamma means wider pooling, so this is the usual
// one-standard-error rule in favour of the simpler fit.
// [[Rcpp::export]]
Rcpp::List ewgroup_path_cpp(const Rcpp::NumericMatrix& B,
                            const Rcpp::NumericVector& Sigma_hat,
                            const double sigma2,
                            const Rcpp::NumericVector& gammas,
                            const int threads = 1,
                            const bool one_se = true) {
  const Problem P = make_problem(B, Sigma_hat, sigma2);
  const int G = gammas.size();
  if (G < 1) throw std::runtime_error("The gamma grid is empty.");
  const int nthreads = check_threads(threads);
  Rcpp::NumericVector alpha(G), alpha_u(G), sure_A(G), sure_D(G), ratio(G);
  Rcpp::NumericVector se(G, NA_REAL);
  Vec terms;
  bool terms_ok = one_se && P.J > 1;
  if (terms_ok) terms.assign(checked_size(P.J, G), 0.0);
  Results best, current;
  int best_index = -1;
  double best_risk = R_PosInf;
  double naive_risk = 0.0;
  for (int g = 0; g < G; ++g) {
    const Tuning Tu = make_tuning(P, gammas[g]);
    run(P, Tu, false, nthreads, current);
    const Mix m = mix(P, current);
    alpha[g] = m.alpha;
    alpha_u[g] = m.alpha_unconstrained;
    sure_A[g] = m.sure_A;
    sure_D[g] = m.sure_D;
    ratio[g] = m.risk_ratio;
    naive_risk = m.naive_risk;
    if (terms_ok) {
      terms_ok = R_finite(m.risk_ratio) &&
        ratio_terms(P, current, m.alpha, terms.data() + static_cast<size_t>(g) * P.J);
    }
    // Compare on the scale-free ratio when it exists.
    const double crit = R_finite(m.risk_ratio) ? m.risk_ratio :
      m.alpha * (m.alpha * m.sure_A + 2.0 * m.sure_D);
    if (crit < best_risk) {
      best_risk = crit;
      best_index = g;
      std::swap(best, current);
    }
  }
  if (best_index < 0) throw std::runtime_error(kNonfinite);

  int chosen = best_index;
  if (terms_ok) {
    const double* tb = terms.data() + static_cast<size_t>(best_index) * P.J;
    for (int g = 0; g < G; ++g) {
      const double* tg = terms.data() + static_cast<size_t>(g) * P.J;
      double mean = 0.0;
      for (int j = 0; j < P.J; ++j) mean += tg[j] - tb[j];
      mean /= P.J;
      double ss = 0.0;
      for (int j = 0; j < P.J; ++j) {
        const double e = tg[j] - tb[j] - mean;
        ss += e * e;
      }
      se[g] = std::sqrt(P.J * ss / (P.J - 1));
      if (ratio[g] <= ratio[best_index] + se[g] && gammas[g] < gammas[chosen]) chosen = g;
    }
  }
  if (chosen != best_index) {
    run(P, make_tuning(P, gammas[chosen]), false, nthreads, best);
  }
  const Mix m = mix(P, best);
  return Rcpp::List::create(
    Rcpp::Named("gamma") = gammas,
    Rcpp::Named("alpha") = alpha,
    Rcpp::Named("alpha_unconstrained") = alpha_u,
    Rcpp::Named("sure_A") = sure_A,
    Rcpp::Named("sure_D") = sure_D,
    Rcpp::Named("risk_ratio") = ratio,
    Rcpp::Named("se") = se,
    Rcpp::Named("best") = chosen + 1,
    Rcpp::Named("min_index") = best_index + 1,
    Rcpp::Named("naive_risk") = naive_risk,
    Rcpp::Named("fit") = Rcpp::List::create(
      Rcpp::Named("tilde") = tilde_matrix(P, best.adjustment),
      Rcpp::Named("adjustment") = row_major_to_R(best.adjustment, P.J, P.d),
      Rcpp::Named("alpha") = m.alpha,
      Rcpp::Named("alpha_unconstrained") = m.alpha_unconstrained,
      Rcpp::Named("sure_A") = m.sure_A,
      Rcpp::Named("sure_D") = m.sure_D,
      Rcpp::Named("weights") = R_NilValue,
      Rcpp::Named("jacobian") = Rcpp::List(0),
      Rcpp::Named("derivative_trace") = derivative_trace(P, best.trace),
      Rcpp::Named("naive_risk") = m.naive_risk,
      Rcpp::Named("risk_ratio") = m.risk_ratio
    )
  );
}
