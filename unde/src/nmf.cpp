// unde - NMF engine for source apportionment.
//
// Port of the LS-NMF and WS-NMF update algorithms of the EPA Environmental Source
// Apportionment Toolkit (ESAT, https://github.com/quanted/esat, Apache License 2.0).
// Modifications with respect to the original (see NOTICE):
//  * double precision instead of float32;
//  * optional "true" robust fitting (re-weighting of outliers during the fit, as in
//    PMF5/ME-2); in ESAT the robust loss is only reported, never used in the updates.
//
// Matrix conventions (same as ESAT): V, U, We are m x n (samples x species),
// W is m x k (contributions), H is k x n (profiles).

// [[Rcpp::depends(RcppArmadillo)]]
#define ARMA_WARN_LEVEL 1
#include <RcppArmadillo.h>
#include <deque>

using namespace arma;

static const double ESAT_EPSILON = 1e-12;
#ifndef LM_DOWN
#define LM_DOWN 0.5
#endif
#ifndef LM_UP
#define LM_UP 3.0
#endif

// ------------------------------------------------------------------ loss functions

// [[Rcpp::export(.q_true_cpp)]]
double q_true_cpp(const arma::mat& V, const arma::mat& U, const arma::mat& W, const arma::mat& H) {
  mat r = (V - W * H) / U;
  return accu(r % r);
}

// Robust loss, port of esat.metrics.qr_loss. Returns Q(robust) and the robust
// uncertainty matrix (U with outlier uncertainties inflated).
static double q_robust_impl(const arma::mat& V, const arma::mat& U, const arma::mat& W, const arma::mat& H,
                            double alpha, mat* U_robust) {
  mat res = V - W * H;
  mat scaled = abs(res / U);
  mat ru = sqrt(scaled / alpha) % U;
  ru.elem(find(ru <= 0.0)).fill(ESAT_EPSILON);
  mat rres = abs(res / ru);
  uvec out = find(scaled > alpha);
  scaled.elem(out) = rres.elem(out);
  if (U_robust != nullptr) {
    *U_robust = U;
    // ESAT re-evaluates the mask on the merged residuals; for x > alpha the robust
    // residual sqrt(alpha * x) is also > alpha, so the mask is unchanged.
    uvec out2 = find(scaled > alpha);
    U_robust->elem(out2) = ru.elem(out2);
  }
  return accu(scaled % scaled);
}

// [[Rcpp::export(.q_robust_cpp)]]
Rcpp::List q_robust_cpp(const arma::mat& V, const arma::mat& U, const arma::mat& W, const arma::mat& H, double alpha) {
  mat Ur;
  double q = q_robust_impl(V, U, W, H, alpha, &Ur);
  return Rcpp::List::create(Rcpp::Named("q") = q, Rcpp::Named("U_robust") = Ur);
}

// ------------------------------------------------------------------ update steps

// LS-NMF multiplicative update (Wang et al. 2006), port of esat.model.ls_nmf / Rust ls_nmf_update_cpu.
static void ls_nmf_step(const arma::mat& WeV, const arma::mat& We, arma::mat& W, arma::mat& H, bool update_h) {
  if (update_h) {
    mat WH = W * H;
    mat num = W.t() * WeV;
    mat den = W.t() * (We % WH);
    H = H % (num / den);
  }
  mat WH = W * H;
  mat num = WeV * H.t();
  mat den = (We % WH) * H.t();
  W = W % (num / den);
}

// Weighted semi-NMF update, port of esat.model.ws_nmf / Rust ws_nmf_update_cpu.
// W rows: weighted least squares (unconstrained in sign); H columns: multiplicative.
static void ws_nmf_step(const arma::mat& WeV, const arma::mat& We, arma::mat& W, arma::mat& H, bool update_h) {
  const uword m = We.n_rows, n = We.n_cols, k = H.n_rows;
  for (uword i = 0; i < m; ++i) {
    rowvec wei = We.row(i);
    vec w_n = H * WeV.row(i).t();                    // k
    mat w_d = H * (H.t().eval().each_col() % wei.t()); // k x k  = H diag(we_i) H'
    mat w_d_inv;
    bool ok = inv(w_d_inv, w_d);
    if (!ok) w_d_inv = pinv(w_d, ESAT_EPSILON);
    W.row(i) = (w_n.t() * w_d_inv);
  }
  if (!update_h) return;
  mat Wn = (abs(W) - W) / 2.0;
  mat Wp = (abs(W) + W) / 2.0;
  for (uword j = 0; j < n; ++j) {
    vec wej = We.col(j);
    vec uvj = WeV.col(j);
    rowvec n1 = uvj.t() * Wp;
    rowvec d1 = uvj.t() * Wn;
    mat n2b = Wn.t() * (Wn.each_col() % wej);
    mat d2b = Wp.t() * (Wp.each_col() % wej);
    rowvec hj = H.col(j).t();
    rowvec num = n1 + hj * n2b + ESAT_EPSILON;
    rowvec den = d1 + hj * d2b + ESAT_EPSILON;
    H.col(j) = (hj % sqrt(num / den)).t();
  }
  (void)k;
}


// ------------------------------------------------------------------ ALS-NNLS (extension)
//
// Alternating weighted non-negative least squares: every row of W and every column of
// H is the exact solution of a small weighted NNLS problem (Lawson-Hanson active set on
// the k x k normal equations, warm-started from the current values). Converges in far
// fewer iterations than multiplicative updates; used for PMF5-style DISP re-fits and
// available as method "als-nnls". Not part of ESAT.

// min 0.5 x'Gx - b'x, x >= 0  (G symmetric positive semi-definite)
static vec nnls_gram(const mat& G, const vec& b, const vec& x0) {
  const uword k = b.n_elem;
  const double tol = 1e-12 * std::max(1.0, abs(b).max());
  vec x = clamp(x0, 0.0, datum::inf);
  std::vector<bool> P(k);
  for (uword i = 0; i < k; ++i) P[i] = x[i] > 0;
  auto solve_P = [&](vec& s) {
    std::vector<uword> idx;
    for (uword i = 0; i < k; ++i) if (P[i]) idx.push_back(i);
    s.zeros(k);
    if (idx.empty()) return;
    uvec ui(idx);
    vec sp;
    mat Gpp = G.submat(ui, ui);
    if (!solve(sp, Gpp, b.elem(ui), solve_opts::no_approx + solve_opts::likely_sympd))
      sp = pinv(Gpp) * b.elem(ui);
    s.elem(ui) = sp;
  };
  // feasibility loop for the warm start
  auto inner = [&]() {
    for (int guard = 0; guard < 3 * (int)k + 10; ++guard) {
      vec s; solve_P(s);
      bool feasible = true;
      for (uword i = 0; i < k; ++i) if (P[i] && s[i] <= 0) { feasible = false; break; }
      if (feasible) { x = s; return; }
      double alpha = 1.0;
      for (uword i = 0; i < k; ++i)
        if (P[i] && s[i] <= 0) {
          double a = x[i] / (x[i] - s[i]);
          if (a < alpha) alpha = a;
        }
      x = x + alpha * (s - x);
      for (uword i = 0; i < k; ++i) if (P[i] && x[i] <= tol) { P[i] = false; x[i] = 0; }
    }
  };
  inner();
  for (int outer = 0; outer < 3 * (int)k + 10; ++outer) {
    vec w = b - G * x;
    double wmax = 0; int t = -1;
    for (uword i = 0; i < k; ++i) if (!P[i] && w[i] > wmax) { wmax = w[i]; t = i; }
    if (t < 0 || wmax <= tol) break;
    P[t] = true;
    inner();
  }
  return x;
}

static void als_step(const mat& V, const mat& We, mat& W, mat& H, bool nonneg_w, bool update_h,
                     const umat& fixed_mask, const mat& fixed_val, bool has_fixed) {
  const uword m = V.n_rows, n = V.n_cols, k = H.n_rows;
  // W rows
  for (uword i = 0; i < m; ++i) {
    rowvec wei = We.row(i);
    mat Hw = H.each_row() % wei;                 // k x n
    mat G = Hw * H.t();
    vec b = Hw * V.row(i).t();
    if (nonneg_w) W.row(i) = nnls_gram(G, b, W.row(i).t()).t();
    else {
      vec x;
      if (!solve(x, G, b, solve_opts::no_approx)) x = pinv(G) * b;
      W.row(i) = x.t();
    }
  }
  if (!update_h) return;
  for (uword j = 0; j < n; ++j) {
    vec wej = We.col(j);
    mat Ww = W.each_col() % wej;                 // m x k
    mat G = Ww.t() * W;
    vec b = Ww.t() * V.col(j);
    if (has_fixed && any(fixed_mask.col(j))) {
      std::vector<uword> fr, fx;
      for (uword f = 0; f < k; ++f) (fixed_mask(f, j) ? fx : fr).push_back(f);
      uvec ufr(fr), ufx(fx);
      vec hfx = fixed_val.col(j);
      hfx = hfx.elem(ufx);
      H.submat(ufx, uvec{j}) = hfx;
      if (!fr.empty()) {
        vec bb = b.elem(ufr) - G.submat(ufr, ufx) * hfx;
        vec hc = H.col(j);
        vec x = nnls_gram(G.submat(ufr, ufr), bb, hc.elem(ufr));
        for (uword a = 0; a < fr.size(); ++a) H(fr[a], j) = x[a];
      }
    } else {
      H.col(j) = nnls_gram(G, b, H.col(j));
    }
  }
}


// ------------------------------------------------------------------ twice cross-validation (extension)
// Second step of the twice (double) cross-validation, adapted to weighted non-negative
// factorization: for every held-out sample i and every species s, the contributions of
// sample i are estimated from the OTHER species by weighted NNLS with the training
// profiles H, and x_is is predicted. Returns the scaled prediction errors
// (x_is - prediction) / u_is (held-out samples x species).
// [[Rcpp::export(.cv_predict_cpp)]]
arma::mat cv_predict_cpp(const arma::mat& V, const arma::mat& U, const arma::mat& H, bool nonneg) {
  const uword m = V.n_rows, n = V.n_cols, k = H.n_rows;
  mat Uc = U; Uc.elem(find(Uc < ESAT_EPSILON)).fill(ESAT_EPSILON);
  const mat We = 1.0 / (Uc % Uc);
  mat E(m, n);
  for (uword i = 0; i < m; ++i) {
    rowvec wei = We.row(i);
    mat G = (H.each_row() % wei) * H.t();          // sum_j we_ij h_j h_j'
    vec b = H * (wei % V.row(i)).t();               // sum_j we_ij v_ij h_j
    vec w0(k, fill::ones);
    for (uword s = 0; s < n; ++s) {
      vec hs = H.col(s);
      mat Gs = G - wei[s] * (hs * hs.t());           // leave species s out (rank-one downdate)
      vec bs = b - wei[s] * V(i, s) * hs;
      vec w;
      if (nonneg) w = nnls_gram(Gs, bs, w0);
      else if (!solve(w, Gs, bs, solve_opts::no_approx)) w = pinv(Gs) * bs;
      E(i, s) = (V(i, s) - dot(w, hs)) / Uc(i, s);
    }
  }
  return E;
}

// [[Rcpp::export(.nmf_step_cpp)]]
Rcpp::List nmf_step_cpp(const arma::mat& V, const arma::mat& We, arma::mat W, arma::mat H,
                        std::string method, bool hold_h) {
  mat WeV = We % V;
  if (method == "als-nnls" || method == "ws-als")
    als_step(V, We, W, H, method == "als-nnls", !hold_h, umat(), mat(), false);
  else if (method == "ls-nmf") ls_nmf_step(WeV, We, W, H, !hold_h);
  else ws_nmf_step(WeV, We, W, H, !hold_h);
  return Rcpp::List::create(Rcpp::Named("W") = W, Rcpp::Named("H") = H);
}

// ------------------------------------------------------------------ training loop

// Port of the Rust training loop (ls_nmf_update_cpu / ws_nmf_update_cpu), including
// its convergence rule: a sliding window of the last `converge_n` Q values; the model
// has converged when Q(first) - Q(last) < converge_delta.
//
// robust_fit (extension, not in ESAT): after `robust_n` iterations the weights are
// recomputed at every iteration from the robust uncertainty (PMF5-like robust mode),
// and convergence is evaluated on Q(robust).
// [[Rcpp::export(.nmf_fit_cpp)]]
Rcpp::List nmf_fit_cpp(const arma::mat& V, const arma::mat& U, arma::mat W, arma::mat H,
                       std::string method, int max_iter, double converge_delta,
                       int converge_n, double robust_alpha, bool hold_h, int delay_h,
                       bool robust_fit, int robust_n, bool verbose,
                       const arma::mat& H_fixed) {
  // H_fixed: same shape as H, NaN = free element, finite = element held at that value
  // (extension used by DISP and constrained runs). A 0x0 matrix means no fixed elements.
  uvec fix_idx;
  vec fix_val;
  if (H_fixed.n_elem == H.n_elem) {
    fix_idx = find_finite(H_fixed);
    fix_val = H_fixed.elem(fix_idx);
    H.elem(fix_idx) = fix_val;
  }
  const bool has_fixed = fix_idx.n_elem > 0;
  umat fixed_mask;
  mat fixed_val;
  if (has_fixed) {
    fixed_mask = conv_to<umat>::from(H_fixed == H_fixed);   // NaN != NaN
    fixed_val = H_fixed;
    fixed_val.replace(datum::nan, 0.0);
  }
  mat Uc = U;
  Uc.elem(find(Uc < ESAT_EPSILON)).fill(ESAT_EPSILON);
  mat We = 1.0 / (Uc % Uc);
  mat WeV = We % V;
  const bool ls = (method == "ls-nmf");
  const bool als = (method == "als-nnls" || method == "ws-als");
  const bool als_nonneg_w = (method == "als-nnls");

  std::deque<double> window;
  std::vector<double> q_list;
  q_list.reserve(max_iter);
  bool converged = false;
  int converge_i = 0;
  double q = 0.0;
  bool robust_active = false;

  for (int i = 0; i < max_iter; ++i) {
    bool update_h = !hold_h || (delay_h > 0 && i > delay_h);
    if (als) als_step(V, We, W, H, als_nonneg_w, update_h, fixed_mask, fixed_val, has_fixed);
    else if (ls) ls_nmf_step(WeV, We, W, H, update_h);
    else ws_nmf_step(WeV, We, W, H, update_h);
    // The multiplicative H update is separable by element, so re-imposing the fixed
    // elements after the update keeps the monotone decrease of Q.
    if (has_fixed) H.elem(fix_idx) = fix_val;

    if (robust_fit && i + 1 >= robust_n) {
      if (!robust_active) { window.clear(); robust_active = true; }
      mat Ur;
      q = q_robust_impl(V, Uc, W, H, robust_alpha, &Ur);
      We = 1.0 / (Ur % Ur);
      WeV = We % V;
    } else {
      q = q_true_cpp(V, Uc, W, H);
    }
    q_list.push_back(q);
    window.push_back(q);
    converge_i = i;

    if (!std::isfinite(q)) {
      Rcpp::warning("Q is not finite at iteration %d; stopping.", i + 1);
      break;
    }
    if ((int)window.size() >= converge_n) {
      if (window.front() - window.back() < converge_delta) converged = true;
      window.pop_front();
    }
    if (verbose && (i % 1000 == 0)) Rcpp::Rcout << "iter " << i + 1 << "  Q = " << q << "\n";
    if ((i & 255) == 0) Rcpp::checkUserInterrupt();
    if (converged) break;
  }

  return Rcpp::List::create(
    Rcpp::Named("W") = W, Rcpp::Named("H") = H, Rcpp::Named("q") = q,
    Rcpp::Named("converged") = converged, Rcpp::Named("converge_i") = converge_i,
    Rcpp::Named("q_list") = Rcpp::NumericVector(q_list.begin(), q_list.end()));
}


// ------------------------------------------------------------------ Levenberg-Marquardt (extension)
//
// Projected Levenberg-Marquardt on all elements of W (= G, contributions) and H (= F,
// profiles) jointly, Gauss-Newton approximation, in the spirit of Paatero's PMF2/ME-2.
// Not part of ESAT.
//
//  * The W part of the normal matrix is block-diagonal (one k x k block per sample) and
//    is eliminated exactly (Schur complement): only a (k*n) x (k*n) system is solved.
//    The coupling term sum_i C_i' A_i^-1 C_i has blocks
//      (j,l) = we_ij we_il (h_j' A_i^-1 h_l) w_i w_i'
//    and is accumulated with a single matrix product.
//  * Scale: as in EPA PMF (Paatero et al. 2014, Sect. 3.9) every column of W is kept at
//    mean 1. For the factor `norm_factor` (the one with a held element in DISP) this is
//    an equality constraint handled with a Lagrange multiplier in each step; the other
//    factors are simply rescaled after each accepted step (Q is invariant).
//  * Non-negativity by an active set (variables at 0 whose descent direction points
//    outside are held for the step) followed by projection. Elements of H given in
//    H_fixed (finite values) never move.
// [[Rcpp::export(.lm_fit_cpp)]]
Rcpp::List lm_fit_cpp(const arma::mat& V, const arma::mat& U, arma::mat W, arma::mat H,
                      const arma::mat& H_fixed, int norm_factor, bool nonneg_w,
                      int max_iter, double tol_abs, double tol_rel) {
  const uword m = V.n_rows, n = V.n_cols, k = H.n_rows, nk = n * k;
  mat Uc = U; Uc.elem(find(Uc < ESAT_EPSILON)).fill(ESAT_EPSILON);
  const mat We = 1.0 / (Uc % Uc);
  umat hfix(k, n, fill::zeros);
  if (H_fixed.n_elem == H.n_elem) {
    hfix = conv_to<umat>::from(H_fixed == H_fixed);
    uvec fi = find(hfix);
    H.elem(fi) = H_fixed.elem(fi);
  }
  const uvec fix_idx = find(hfix);
  const bool constrained = norm_factor >= 0 && norm_factor < (int)k;

  auto gauge = [&](mat& Wx, mat& Hx) {          // mean(W[,g]) = 1 for the free factors
    for (uword g = 0; g < k; ++g) {
      if (constrained && (int)g == norm_factor) continue;
      double s = mean(Wx.col(g));
      if (s > 0) { Wx.col(g) /= s; Hx.row(g) *= s; }
    }
  };
  if (constrained) {
    double s = mean(W.col(norm_factor));
    if (s > 0) W.col(norm_factor) /= s;          // feasible start (H held as given)
  }
  gauge(W, H);
  auto Qf = [&](const mat& Wx, const mat& Hx) { mat r = V - Wx * Hx; return accu(We % r % r); };
  double Q = Qf(W, H);
  double lambda = 1e-3;
  int it = 0, n_small = 0;
  bool converged = false;
  std::vector<double> q_list;

  for (it = 0; it < max_iter; ++it) {
    const mat R = We % (V - W * H);
    const mat bW = R * H.t();                     // -grad_W / 2
    const mat bH = W.t() * R;                     // -grad_H / 2
    umat freeW(m, k, fill::ones), freeH(k, n, fill::ones);
    if (nonneg_w) freeW.elem(find(W <= 0 && bW <= 0)).zeros();
    freeH.elem(find(H <= 0 && bH <= 0)).zeros();
    freeH.elem(fix_idx).zeros();
    // undamped diagonal blocks
    std::vector<mat> Aw(m);
    for (uword i = 0; i < m; ++i) Aw[i] = (H.each_row() % We.row(i)) * H.t();
    std::vector<mat> Ah(n);
    for (uword j = 0; j < n; ++j) Ah[j] = W.t() * (W.each_col() % We.col(j));
    // U-matrix rows vec(w_i w_i')
    mat Umat(m, k * k);
    for (uword i = 0; i < m; ++i) Umat.row(i) = vectorise(W.row(i).t() * W.row(i)).t();

    bool accepted = false;
    for (int tries = 0; tries < 40 && !accepted; ++tries) {
      // damped, masked inverses of the W blocks
      std::vector<mat> Ai(m);
      mat Tmat(n * n, m);
      for (uword i = 0; i < m; ++i) {
        mat A = Aw[i];
        A.diag() += lambda * A.diag() + 1e-12;
        uvec fr = find(freeW.row(i).t());
        mat Inv(k, k, fill::zeros);
        if (fr.n_elem) {
          mat Af = A.submat(fr, fr), If;
          if (!inv_sympd(If, Af)) If = pinv(Af);
          Inv.submat(fr, fr) = If;
        }
        Ai[i] = Inv;
        mat T = H.t() * Inv * H;                  // n x n
        rowvec wei = We.row(i);
        T.each_col() %= wei.t();
        T.each_row() %= wei;
        Tmat.col(i) = vectorise(T);
      }
      mat P = Tmat * Umat;                        // (n*n) x (k*k)
      mat S(nk, nk, fill::zeros);
      for (uword j = 0; j < n; ++j) {
        mat A = Ah[j];
        A.diag() += lambda * A.diag() + 1e-12;
        S.submat(j * k, j * k, j * k + k - 1, j * k + k - 1) = A;
      }
      for (uword l = 0; l < n; ++l) for (uword j = 0; j < n; ++j) {
        rowvec pr = P.row(j + l * n);
        for (uword b = 0; b < k; ++b) for (uword a = 0; a < k; ++a)
          S(j * k + a, l * k + b) -= pr[a + b * k];
      }
      for (uword j = 0; j < n; ++j) for (uword a = 0; a < k; ++a) if (!freeH(a, j)) {
        uword p = j * k + a;
        S.row(p).zeros(); S.col(p).zeros(); S(p, p) = 1.0;
      }
      S = symmatu(S);
      mat L;
      bool chol_ok = chol(L, S, "lower");
      // generic solver for right-hand sides (rW: m x k, rH: k x n)
      auto solve_sys = [&](const mat& rW, const mat& rH, mat& dW, mat& dH) {
        mat Y(m, k);                              // A_i^-1 rW_i
        for (uword i = 0; i < m; ++i) Y.row(i) = (Ai[i] * rW.row(i).t()).t();
        mat Sm = We % (Y * H);                    // m x n: we_ij h_j' y_i
        mat r = rH - W.t() * Sm;                  // k x n
        r.elem(find(freeH == 0)).zeros();
        vec rv = vectorise(r), dh;
        if (chol_ok) dh = solve(trimatu(L.t()), solve(trimatl(L), rv));
        else if (!solve(dh, S, rv, solve_opts::no_approx)) dh = pinv(S) * rv;
        dH = reshape(dh, k, n);
        dH.elem(find(freeH == 0)).zeros();
        dW.set_size(m, k);
        for (uword i = 0; i < m; ++i) {
          vec s = dH.t() * W.row(i).t();          // n: w_i' dh_j
          vec c = H * (We.row(i).t() % s);        // C_i dh
          dW.row(i) = (Ai[i] * (rW.row(i).t() - c)).t();
        }
      };
      mat dW, dH;
      solve_sys(bW, bH, dW, dH);
      if (constrained) {
        mat eW(m, k, fill::zeros), dW2, dH2;
        eW.col(norm_factor).ones();
        eW.elem(find(freeW == 0)).zeros();
        solve_sys(eW, mat(k, n, fill::zeros), dW2, dH2);
        double a1 = accu(dW.col(norm_factor)), a2 = accu(dW2.col(norm_factor));
        double c = (double)m - accu(W.col(norm_factor));
        if (std::abs(a2) > 1e-300) {
          double mu = (a1 - c) / a2;
          dW -= mu * dW2; dH -= mu * dH2;
        }
      }
      mat Wn = W + dW, Hn = H + dH;
      if (nonneg_w) Wn.elem(find(Wn < 0)).zeros();
      Hn.elem(find(Hn < 0)).zeros();
      if (fix_idx.n_elem) Hn.elem(fix_idx) = H.elem(fix_idx);
      if (constrained) {
        double s = mean(Wn.col(norm_factor));
        if (s > 0) Wn.col(norm_factor) /= s;
      }
      double Qn = Qf(Wn, Hn);
      if (std::isfinite(Qn) && Qn <= Q) {
        double dq = Q - Qn;
        W = Wn; H = Hn; Q = Qn;
        gauge(W, H);
        lambda = std::max(lambda / 4.0, 1e-10);
        accepted = true;
        q_list.push_back(Q);
        if (dq <= tol_abs || dq <= tol_rel * Q) { if (++n_small >= 2) converged = true; }
        else n_small = 0;
      } else {
        lambda *= 5.0;
      }
    }
    if (!accepted) { converged = true; break; }
    if (converged) break;
    Rcpp::checkUserInterrupt();
  }
  return Rcpp::List::create(Rcpp::Named("W") = W, Rcpp::Named("H") = H, Rcpp::Named("q") = Q,
                            Rcpp::Named("converged") = converged,
                            Rcpp::Named("converge_i") = it,
                            Rcpp::Named("q_list") = Rcpp::NumericVector(q_list.begin(), q_list.end()));
}


// ------------------------------------------------------------------ general constrained LM (extension)
//
// Minimizes  Q_main(W,H) + sum_c w_c (a_c . x - b_c)^2 + sum_l c_l . x
// over x = (W, H) subject to
//   * element bounds lo <= x <= hi (an element is held when lo == hi),
//   * exact linear normalization constraints  e_r . x = t_r  (mean of a G column = 1,
//     or a weighted sum of an F row = t), via Lagrange multipliers in every step,
// with a projected Levenberg-Marquardt method. The structured part of the normal
// matrix (Q_main) is solved through the Schur complement on H; the auxiliary
// quadratic equations (pulls, expressions, Fpeak) are low-rank updates handled with
// the Woodbury identity, so they can couple any elements of W and H.
// Equations, linear terms and normalization constraints are given as dense m x k / k x n
// coefficient pairs packed in matrices: aW (m*k x n_eq), aH (k*n x n_eq).
// [[Rcpp::export(.lm_general_cpp)]]
Rcpp::List lm_general_cpp(const arma::mat& V, const arma::mat& U, arma::mat W, arma::mat H,
                          const arma::mat& W_lo, const arma::mat& W_hi,
                          const arma::mat& H_lo, const arma::mat& H_hi,
                          const arma::mat& eqW, const arma::mat& eqH, const arma::vec& eq_b,
                          const arma::vec& eq_w,
                          const arma::mat& linW, const arma::mat& linH,
                          const arma::mat& ncW, const arma::mat& ncH, const arma::vec& nc_t,
                          int max_iter, double tol_abs, double gtol) {
  const uword m = V.n_rows, n = V.n_cols, k = H.n_rows, nk = n * k;
  mat Uc = U; Uc.elem(find(Uc < ESAT_EPSILON)).fill(ESAT_EPSILON);
  const mat We = 1.0 / (Uc % Uc);
  const uword neq = eq_b.n_elem, nnc = nc_t.n_elem;
  auto clampx = [&](mat& Wx, mat& Hx) {
    Wx = clamp(Wx, -datum::inf, datum::inf);
    Wx = arma::max(Wx, W_lo); Wx = arma::min(Wx, W_hi);
    Hx = arma::max(Hx, H_lo); Hx = arma::min(Hx, H_hi);
  };
  auto qmain = [&](const mat& Wx, const mat& Hx) { mat r = V - Wx * Hx; return accu(We % r % r); };
  auto eqres = [&](const mat& Wx, const mat& Hx) {
    vec r(neq);
    vec xw = vectorise(Wx), xh = vectorise(Hx);
    for (uword c = 0; c < neq; ++c) r[c] = dot(eqW.col(c), xw) + dot(eqH.col(c), xh) - eq_b[c];
    return r;
  };
  auto qaux = [&](const mat& Wx, const mat& Hx) {
    double q = 0;
    if (neq) { vec r = eqres(Wx, Hx); q += accu(eq_w % r % r); }
    if (linW.n_elem) q += accu(linW % Wx);
    if (linH.n_elem) q += accu(linH % Hx);
    return q;
  };
  // feasible start for the normalization constraints: rescale the involved column/row
  auto renorm = [&](mat& Wx, mat& Hx) {
    for (uword r = 0; r < nnc; ++r) {
      mat aW = reshape(ncW.col(r), m, k), aH = reshape(ncH.col(r), k, n);
      double cur = accu(aW % Wx) + accu(aH % Hx);
      if (cur <= 0) continue;
      double sc = nc_t[r] / cur;
      uvec cw = find(any(aW != 0, 0).t());   // W columns involved
      uvec rh = find(any(aH != 0, 1));        // H rows involved
      for (uword c : cw) Wx.col(c) *= sc;
      for (uword rr : rh) Hx.row(rr) *= sc;
    }
  };
  clampx(W, H);
  renorm(W, H);
  double Qm = qmain(W, H), Qa = qaux(W, H), Q = Qm + Qa;
  double lambda = 1e-3;
  int it = 0, n_small = 0;
  bool converged = false;
  std::vector<double> q_list;
  // gradient scale for the stationarity test
  const double gscale = std::max(abs((We % V) * H.t()).max(), abs(W.t() * (We % V)).max());
  double pgrad = datum::inf;
  long n_tries = 0;
  for (it = 0; it < max_iter; ++it) {
    const mat R = We % (V - W * H);
    mat bW = R * H.t(), bH = W.t() * R;      // -grad/2 of Q_main
    if (neq) {
      vec r = eqres(W, H);
      vec gw = eqW * (eq_w % r), gh = eqH * (eq_w % r);
      bW -= reshape(gw, m, k); bH -= reshape(gh, k, n);
    }
    if (linW.n_elem) bW -= 0.5 * linW;
    if (linH.n_elem) bH -= 0.5 * linH;
    umat freeW(m, k, fill::ones), freeH(k, n, fill::ones);
    freeW.elem(find((W <= W_lo && bW <= 0) || (W >= W_hi && bW >= 0) || (W_lo >= W_hi))).zeros();
    freeH.elem(find((H <= H_lo && bH <= 0) || (H >= H_hi && bH >= 0) || (H_lo >= H_hi))).zeros();
    {
      // projected gradient: free variables, minus its components along the
      // normalization constraints (balanced at the optimum by their multipliers)
      vec g = join_cols(vectorise(bW % freeW), vectorise(bH % freeH));
      if (nnc) {
        mat N = join_cols(ncW, ncH);
        for (uword r = 0; r < nnc; ++r) {
          vec nr = N.col(r);
          nr.head(m * k) %= vectorise(conv_to<mat>::from(freeW));
          nr.tail(k * n) %= vectorise(conv_to<mat>::from(freeH));
          N.col(r) = nr;
        }
        mat NtN = N.t() * N;
        vec c;
        if (solve(c, NtN, N.t() * g, solve_opts::no_approx)) g -= N * c;
      }
      pgrad = abs(g).max() / std::max(gscale, 1e-300);
    }
    std::vector<mat> Aw(m), Ah(n);
    for (uword i = 0; i < m; ++i) Aw[i] = (H.each_row() % We.row(i)) * H.t();
    for (uword j = 0; j < n; ++j) Ah[j] = W.t() * (W.each_col() % We.col(j));
    mat Umat(m, k * k);
    for (uword i = 0; i < m; ++i) Umat.row(i) = vectorise(W.row(i).t() * W.row(i)).t();
    bool accepted = false;
    for (int tries = 0; tries < 40 && !accepted; ++tries) {
      ++n_tries;
      mat dW, dH;
      // variables at a bound that the step would push outside are held for this step
      // and the step is recomputed (instead of clipping, which distorts the step)
      for (int pass = 0; pass < 4; ++pass) {
        std::vector<mat> Ai(m);
        mat Tmat(n * n, m);
        for (uword i = 0; i < m; ++i) {
          mat A = Aw[i];
          A.diag() += lambda * A.diag() + 1e-12;
          uvec fr = find(freeW.row(i).t());
          mat Inv(k, k, fill::zeros);
          if (fr.n_elem) {
            mat Af = A.submat(fr, fr), If;
            if (!inv_sympd(If, Af)) If = pinv(Af);
            Inv.submat(fr, fr) = If;
          }
          Ai[i] = Inv;
          mat T = H.t() * Inv * H;
          rowvec wei = We.row(i);
          T.each_col() %= wei.t(); T.each_row() %= wei;
          Tmat.col(i) = vectorise(T);
        }
        mat P = Tmat * Umat;
        mat S(nk, nk, fill::zeros);
        for (uword j = 0; j < n; ++j) {
          mat A = Ah[j];
          A.diag() += lambda * A.diag() + 1e-12;
          S.submat(j * k, j * k, j * k + k - 1, j * k + k - 1) = A;
        }
        for (uword l = 0; l < n; ++l) for (uword j = 0; j < n; ++j) {
          rowvec pr = P.row(j + l * n);
          for (uword b = 0; b < k; ++b) for (uword a = 0; a < k; ++a)
            S(j * k + a, l * k + b) -= pr[a + b * k];
        }
        for (uword j = 0; j < n; ++j) for (uword a = 0; a < k; ++a) if (!freeH(a, j)) {
          uword p = j * k + a; S.row(p).zeros(); S.col(p).zeros(); S(p, p) = 1.0;
        }
        S = symmatu(S);
        mat L; bool chol_ok = chol(L, S, "lower");
        // K^-1 for the Q_main part (structured)
        auto Kinv = [&](const mat& rW0, const mat& rH0, mat& dW, mat& dH) {
          mat rW = rW0, rH = rH0;
          rW.elem(find(freeW == 0)).zeros(); rH.elem(find(freeH == 0)).zeros();
          mat Y(m, k);
          for (uword i = 0; i < m; ++i) Y.row(i) = (Ai[i] * rW.row(i).t()).t();
          mat Sm = We % (Y * H);
          mat r = rH - W.t() * Sm;
          r.elem(find(freeH == 0)).zeros();
          vec rv = vectorise(r), dh;
          if (chol_ok) dh = solve(trimatu(L.t()), solve(trimatl(L), rv));
          else if (!solve(dh, S, rv, solve_opts::no_approx)) dh = pinv(S) * rv;
          dH = reshape(dh, k, n); dH.elem(find(freeH == 0)).zeros();
          dW.set_size(m, k);
          for (uword i = 0; i < m; ++i) {
            vec sv = dH.t() * W.row(i).t();
            vec c = H * (We.row(i).t() % sv);
            dW.row(i) = (Ai[i] * (rW.row(i).t() - c)).t();
          }
          dW.elem(find(freeW == 0)).zeros();
        };
        // Woodbury for the auxiliary equations: (K + A diag(w~) A')^-1, w~ damped like K
        mat KiAW, KiAH;                         // K^-1 a_c, packed (m*k x neq), (k*n x neq)
        mat Cm;                                 // (diag(1/w~) + A' K^-1 A)
        mat AWm_, AHm_;                         // masked equation coefficients
        if (neq) {
          KiAW.set_size(m * k, neq); KiAH.set_size(k * n, neq);
          for (uword c = 0; c < neq; ++c) {
            mat dW, dH;
            Kinv(reshape(eqW.col(c), m, k), reshape(eqH.col(c), k, n), dW, dH);
            KiAW.col(c) = vectorise(dW); KiAH.col(c) = vectorise(dH);
          }
          mat AW = eqW, AH = eqH;
          for (uword c = 0; c < neq; ++c) {   // masked a (held variables do not move)
            mat aw = reshape(AW.col(c), m, k), ah = reshape(AH.col(c), k, n);
            aw.elem(find(freeW == 0)).zeros(); ah.elem(find(freeH == 0)).zeros();
            AW.col(c) = vectorise(aw); AH.col(c) = vectorise(ah);
          }
          Cm = AW.t() * KiAW + AH.t() * KiAH;
          for (uword c = 0; c < neq; ++c) Cm(c, c) += 1.0 / (eq_w[c] * (1.0 + lambda));
          Cm = symmatu(Cm);
          AWm_ = AW; AHm_ = AH;
        }
        auto Mi = [&](const mat& rW, const mat& rH, mat& dW, mat& dH) {
          Kinv(rW, rH, dW, dH);
          if (neq) {
            vec y = AWm_.t() * vectorise(dW) + AHm_.t() * vectorise(dH);
            vec z;
            if (!solve(z, Cm, y, solve_opts::no_approx)) z = pinv(Cm) * y;
            dW -= reshape(KiAW * z, m, k);
            dH -= reshape(KiAH * z, k, n);
          }
        };
        Mi(bW, bH, dW, dH);
        if (nnc) {
          mat Xw(m * k, nnc), Xh(k * n, nnc);
          for (uword r = 0; r < nnc; ++r) {
            mat a, b;
            Mi(reshape(ncW.col(r), m, k), reshape(ncH.col(r), k, n), a, b);
            Xw.col(r) = vectorise(a); Xh.col(r) = vectorise(b);
          }
          // masked constraint vectors
          mat NW = ncW, NH = ncH;
          for (uword r = 0; r < nnc; ++r) {
            mat aw = reshape(NW.col(r), m, k), ah = reshape(NH.col(r), k, n);
            aw.elem(find(freeW == 0)).zeros(); ah.elem(find(freeH == 0)).zeros();
            NW.col(r) = vectorise(aw); NH.col(r) = vectorise(ah);
          }
          mat G2 = ncW.t() * Xw + ncH.t() * Xh;              // nnc x nnc
          vec cur(nnc);
          for (uword r = 0; r < nnc; ++r) cur[r] = dot(ncW.col(r), vectorise(W)) + dot(ncH.col(r), vectorise(H));
          vec gap = ncW.t() * vectorise(dW) + ncH.t() * vectorise(dH) - (nc_t - cur);
          vec mu;
          if (!solve(mu, G2, gap, solve_opts::no_approx)) mu = pinv(G2) * gap;
          dW -= reshape(Xw * mu, m, k); dH -= reshape(Xh * mu, k, n);
        }
        uvec outW = find(freeW == 1 && W <= W_lo && dW < 0), outW2 = find(freeW == 1 && W >= W_hi && dW > 0);
        uvec outH = find(freeH == 1 && H <= H_lo && dH < 0), outH2 = find(freeH == 1 && H >= H_hi && dH > 0);
        if (outW.n_elem + outW2.n_elem + outH.n_elem + outH2.n_elem == 0 || pass == 3) break;
        freeW.elem(outW).zeros(); freeW.elem(outW2).zeros();
        freeH.elem(outH).zeros(); freeH.elem(outH2).zeros();
      }
      // projected trial points: full step, then shorter steps along the projection arc
      mat Wn, Hn; double Qmn = 0, Qan = 0, Qn = datum::inf;
      for (double alpha : {1.0, 0.5, 0.25}) {
        Wn = W + alpha * dW; Hn = H + alpha * dH;
        clampx(Wn, Hn);
        renorm(Wn, Hn);
        clampx(Wn, Hn);
        Qmn = qmain(Wn, Hn); Qan = qaux(Wn, Hn); Qn = Qmn + Qan;
        if (std::isfinite(Qn) && Qn <= Q) break;
      }
      if (std::isfinite(Qn) && Qn <= Q) {
        double dq = Q - Qn;
        W = Wn; H = Hn; Q = Qn; Qm = Qmn; Qa = Qan;
        lambda = std::max(lambda * LM_DOWN, 1e-10);
        accepted = true;
        q_list.push_back(Q);
        if (dq <= tol_abs) { if (++n_small >= 2 && pgrad <= gtol) converged = true; } else n_small = 0;
        // stagnation: Q decreased by less than 100 * tol_abs over the last 100 steps
        const size_t nq = q_list.size();
        if (nq > 100 && q_list[nq - 101] - Q < 100.0 * tol_abs) converged = true;
      } else lambda *= LM_UP;
    }
    if (!accepted) { converged = true; break; }
    if (converged) break;
    Rcpp::checkUserInterrupt();
  }
  vec res = neq ? eqres(W, H) : vec();
  return Rcpp::List::create(Rcpp::Named("W") = W, Rcpp::Named("H") = H,
                            Rcpp::Named("Q") = Q, Rcpp::Named("Qmain") = Qm, Rcpp::Named("Qaux") = Qa,
                            Rcpp::Named("eq_residuals") = res,
                            Rcpp::Named("converged") = converged, Rcpp::Named("iterations") = it,
                            Rcpp::Named("pgrad") = pgrad, Rcpp::Named("tries") = (double)n_tries,
                            Rcpp::Named("q_list") = Rcpp::NumericVector(q_list.begin(), q_list.end()));
}

// [[Rcpp::export(.q_factor_cpp)]]
Rcpp::NumericVector q_factor_cpp(const arma::mat& V, const arma::mat& U, const arma::mat& W, const arma::mat& H) {
  mat WH = W * H;
  WH.elem(find(WH <= 0.0)).fill(ESAT_EPSILON);
  mat r = (V - WH) / U;
  mat r2 = r % r;
  Rcpp::NumericVector out(H.n_rows);
  for (uword f = 0; f < H.n_rows; ++f) {
    mat vf = W.col(f) * H.row(f);
    out[f] = accu(r2 % (vf / WH));
  }
  return out;
}
