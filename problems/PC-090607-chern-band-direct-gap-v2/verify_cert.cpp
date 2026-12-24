// Standalone Directed-Rounding Certificate Verifier for PC-90607 (Guo's Conjecture 1)
// Zero branch-and-bound discovery; independently verifies:
//   (a) IEEE-754 FE_UPWARD directed rounding + iv_sincos self-test + #4485 benchmark enclosure;
//   (b) Strict Stage 1 contiguity over BOTH h and p0 = h^2 on [h_min, h_max] and full independent
//       re-verification of every kind=0 (cubic Weyl cone), kind=1 (Order-P Taylor C4-sector cone),
//       and kind=2 (shifted C4-sector Order-P) slice using zero trust in stored bounds;
//   (c) Strict Stage 2 binary-split-tree partition coverage of [p0_min,p0_max] x [-0.5,0]^2 x [0,PI_HI]
//       with zero gaps, zero vacuous skips (explicit interval coverage cov), exact EOF check,
//       and full independent FE_UPWARD re-verification of every tag=2 (16-corner 4D Affine) and
//       tag=3 (exact 2D-Schur with outside-in Sylvester LDL^* inertia) leaf.
//
// Compile:
//   g++ -O2 -frounding-math -fno-fast-math -fopenmp -std=c++20 verify_cert.cpp -o verify_cert
// Usage:
//   ./verify_cert <cert_dir> [threads]

#include <cfenv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <array>
#include <algorithm>
#include <atomic>
#include <chrono>
#include <string>
#include <functional>
#include <omp.h>

// ===================== STRICT FE_UPWARD INTERVAL ARITHMETIC =====================
static inline double vbarrier(double x) { volatile double t = x; return t; }
static inline double up_add(double a, double b) { return vbarrier(a) + vbarrier(b); }
static inline double dn_add(double a, double b) { return -(vbarrier(-a) + vbarrier(-b)); }
static inline double up_sub(double a, double b) { return vbarrier(a) - vbarrier(b); }
static inline double dn_sub(double a, double b) { return -(vbarrier(-a) - vbarrier(-b)); }
static inline double up_mul(double a, double b) { return vbarrier(a) * vbarrier(b); }
static inline double dn_mul(double a, double b) { return -(vbarrier(-a) * vbarrier(b)); }
static inline double up_div(double a, double b) { return vbarrier(a) / vbarrier(b); }
static inline double dn_div(double a, double b) { return -(vbarrier(-a) / vbarrier(b)); }
static inline double up_sqrt(double a) { return (a <= 0.0) ? 0.0 : std::sqrt(vbarrier(a)); }
static inline double dn_sqrt(double a) {
    if (a <= 0.0) return 0.0;
    double u = std::sqrt(vbarrier(a));
    return (u <= 0.0) ? 0.0 : dn_div(a, u);
}

struct Iv {
    double lo, hi;
    Iv() : lo(0.0), hi(0.0) {}
    explicit Iv(double x) : lo(x), hi(x) {}
    Iv(double l, double h) : lo(l), hi(h) {}
};
static inline Iv iv_add(Iv a, Iv b) { return Iv(-((-a.lo) + (-b.lo)), a.hi + b.hi); }
static inline Iv iv_sub(Iv a, Iv b) { return Iv(-((-a.lo) + b.hi), a.hi + (-b.lo)); }
static inline Iv iv_neg(Iv a) { return Iv(-a.hi, -a.lo); }
static inline Iv iv_mul(Iv a, Iv b) {
    double u1 = a.lo * b.lo, u2 = a.lo * b.hi, u3 = a.hi * b.lo, u4 = a.hi * b.hi;
    double l1 = -((-a.lo) * b.lo), l2 = -((-a.lo) * b.hi), l3 = -((-a.hi) * b.lo), l4 = -((-a.hi) * b.hi);
    return Iv(std::min({l1, l2, l3, l4}), std::max({u1, u2, u3, u4}));
}
static inline Iv iv_sqr(Iv a) {
    if (a.lo >= 0.0) return Iv(-((-a.lo) * a.lo), a.hi * a.hi);
    if (a.hi <= 0.0) return Iv(-((-a.hi) * a.hi), a.lo * a.lo);
    double m = std::max(-a.lo, a.hi);
    return Iv(0.0, m * m);
}
static inline Iv iv_div(Iv a, Iv b) {
    if (b.lo > 0.0) {
        double lo = (a.lo >= 0.0) ? -((-a.lo) / b.hi) : -((-a.lo) / b.lo);
        double hi = (a.hi >= 0.0) ? (a.hi / b.lo) : (a.hi / b.hi);
        return Iv(lo, hi);
    }
    if (b.hi < 0.0) return iv_div(iv_neg(a), iv_neg(b));
    fprintf(stderr, "FATAL: interval division by zero-containing interval [%.3e, %.3e]\n", b.lo, b.hi);
    abort();
}
static inline double iv_abs_hi(Iv a) { return std::max(-a.lo, a.hi); }

static constexpr double PI_LO = 3.141592653589793115997963468544185161590576171875;
static constexpr double PI_HI = 3.141592653589793560087173318606801331043243408203125;
static const Iv IV_PI(PI_LO, PI_HI);
static const Iv IV_HALF_PI(0.5 * PI_LO, 0.5 * PI_HI);

static void iv_sincos_small(Iv x, Iv& s_out, Iv& c_out) {
    Iv x2 = iv_sqr(x);
    double ax = iv_abs_hi(x);
    Iv c(1.0), s(1.0);
    for (int k = 10; k >= 1; --k) {
        c = iv_sub(Iv(1.0), iv_div(iv_mul(x2, c), Iv((double)(2 * k) * (2 * k - 1))));
        s = iv_sub(Iv(1.0), iv_div(iv_mul(x2, s), Iv((double)(2 * k + 1) * (2 * k))));
    }
    s = iv_mul(x, s);
    double r_c = 1.0;
    for (int k = 1; k <= 22; ++k) r_c = (r_c * ax) / (double)k;
    double r_s = (r_c * ax) / 23.0;
    c_out = Iv(std::max(-1.0, -((-c.lo) + r_c)), std::min(1.0, c.hi + r_c));
    s_out = Iv(std::max(-1.0, -((-s.lo) + r_s)), std::min(1.0, s.hi + r_s));
}

static void iv_sincos(Iv x, Iv& s_out, Iv& c_out) {
    double mid = 0.5 * (x.lo + x.hi);
    long long q = llround(mid / (0.5 * PI_LO));
    Iv r = iv_sub(x, iv_mul(Iv((double)q), IV_HALF_PI));
    if (iv_abs_hi(r) > 2.0) { s_out = Iv(-1.0, 1.0); c_out = Iv(-1.0, 1.0); return; }
    Iv sr, cr; iv_sincos_small(r, sr, cr);
    int m4 = (int)((q % 4 + 4) % 4);
    if (m4 == 0) { s_out = sr; c_out = cr; }
    else if (m4 == 1) { s_out = cr; c_out = iv_neg(sr); }
    else if (m4 == 2) { s_out = iv_neg(sr); c_out = iv_neg(cr); }
    else { s_out = iv_neg(cr); c_out = sr; }
}

// Exact operator-norm bound: ||T(B)||_op <= 2*cos(B/4) for all B in [0, pi].
// Proof: U_x U_y = e^{iB} U_y U_x implies (S_x + S_y)^2 <= (2 + 2 cos(B/2)) I = 4 cos^2(B/4) I.
static inline double t_norm_ub_from_dhi(double d_hi) {
    Iv B_lo = iv_sub(IV_PI, Iv(std::min(PI_HI, std::max(0.0, d_hi))));
    if (B_lo.lo < 0.0) B_lo.lo = 0.0;
    Iv sv, cv;
    iv_sincos(iv_mul(Iv(0.25), B_lo), sv, cv);
    return std::min(2.0, up_mul(2.0, cv.hi));
}

static void verify_rounding_mode() {
    fesetround(FE_UPWARD);
    if (fegetround() != FE_UPWARD) { fprintf(stderr, "FATAL: FE_UPWARD not active!\n"); exit(2); }
    double up = vbarrier(1.0) / vbarrier(3.0);
    double dn = -(vbarrier(-1.0) / vbarrier(3.0));
    if (!(dn < up && up - dn > 0.0 && up - dn < 1e-15)) {
        fprintf(stderr, "FATAL: Directed rounding FE_UPWARD self-test FAILED!\n"); exit(2);
    }
    Iv x = iv_div(Iv(1.0), Iv(3.0));
    if (!(x.lo < x.hi && x.hi - x.lo > 0.0 && x.hi - x.lo < 1e-15)) {
        fprintf(stderr, "FATAL: Non-volatile FE_UPWARD self-test FAILED!\n"); exit(2);
    }
    Iv s, c; iv_sincos(Iv(0.25 * PI_LO, 0.25 * PI_HI), s, c);
    double sq2 = std::sqrt(0.5);
    if (!(s.lo <= sq2 && sq2 <= s.hi && c.lo <= sq2 && sq2 <= c.hi && s.hi - s.lo < 1e-13)) {
        fprintf(stderr, "FATAL: iv_sincos self-test FAILED!\n"); exit(2);
    }
}

// ===================== COMPLEX & MATRIX HELPERS =====================
struct Cpx {
    double r, i;
    Cpx(double r_ = 0.0, double i_ = 0.0) : r(r_), i(i_) {}
    Cpx operator+(Cpx o) const { return {r + o.r, i + o.i}; }
    Cpx operator-(Cpx o) const { return {r - o.r, i - o.i}; }
    Cpx operator*(Cpx o) const { return {r * o.r - i * o.i, r * o.i + i * o.r}; }
    Cpx operator*(double s) const { return {r * s, i * s}; }
    Cpx conj() const { return {r, -i}; }
    double norm2() const { return r * r + i * i; }
};
struct CIv {
    Iv r, i;
    CIv() : r(0.0), i(0.0) {}
    CIv(Iv r_, Iv i_) : r(r_), i(i_) {}
    CIv(double r_, double i_) : r(r_), i(i_) {}
};
static inline CIv civ_add(CIv a, CIv b) { return {iv_add(a.r, b.r), iv_add(a.i, b.i)}; }
static inline CIv civ_sub(CIv a, CIv b) { return {iv_sub(a.r, b.r), iv_sub(a.i, b.i)}; }
static inline CIv civ_mul(CIv a, CIv b) {
    return {iv_sub(iv_mul(a.r, b.r), iv_mul(a.i, b.i)), iv_add(iv_mul(a.r, b.i), iv_mul(a.i, b.r))};
}
static inline CIv civ_conj(CIv a) { return {a.r, iv_neg(a.i)}; }
static inline bool civ_is_zero(CIv a) { return a.r.lo == 0.0 && a.r.hi == 0.0 && a.i.lo == 0.0 && a.i.hi == 0.0; }

struct SparseH { int N; std::vector<int> row_ptr, col_idx; std::vector<CIv> val; std::vector<Cpx> mid; };

static inline void mapQ1(int x2, int y2, int& a, int& b, int& r) {
    if (x2 > 0 && y2 > 0) { a = (x2 - 1) / 2; b = (y2 - 1) / 2; r = 0; }
    else if (x2 < 0 && y2 > 0) { a = (y2 - 1) / 2; b = (-x2 - 1) / 2; r = 1; }
    else if (x2 < 0 && y2 < 0) { a = (-x2 - 1) / 2; b = (-y2 - 1) / 2; r = 2; }
    else { a = (-y2 - 1) / 2; b = (x2 - 1) / 2; r = 3; }
}
static inline CIv mul_omega_r(CIv z, int r, int q) {
    int r4 = ((r * q) % 4 + 4) % 4;
    if (r4 == 0) return z;
    if (r4 == 1) return {iv_neg(z.i), z.r};
    if (r4 == 2) return {iv_neg(z.r), iv_neg(z.i)};
    return {z.i, iv_neg(z.r)};
}
static inline Cpx mul_omega_rc(Cpx z, int r, int q) {
    int r4 = ((r * q) % 4 + 4) % 4;
    if (r4 == 0) return z;
    if (r4 == 1) return {-z.i, z.r};
    if (r4 == 2) return {-z.r, -z.i};
    return {z.i, -z.r};
}

static bool untrusted_chol_inv(int N, const std::vector<Cpx>& B, std::vector<Cpx>& Z) {
    fesetround(FE_TONEAREST);
    std::vector<Cpx> L((size_t)N * N, Cpx(0, 0));
    for (int j = 0; j < N; ++j) {
        double sum = 0.0;
        for (int k = 0; k < j; ++k) sum += L[(size_t)j * N + k].norm2();
        double diag = B[(size_t)j * N + j].r - sum;
        if (!(diag > 1e-14)) { fesetround(FE_UPWARD); return false; }
        double ljj = std::sqrt(diag), inv = 1.0 / ljj;
        L[(size_t)j * N + j] = Cpx(ljj, 0.0);
        for (int i = j + 1; i < N; ++i) {
            Cpx s = B[(size_t)i * N + j];
            for (int k = 0; k < j; ++k) s = s - L[(size_t)i * N + k] * L[(size_t)j * N + k].conj();
            L[(size_t)i * N + j] = s * inv;
        }
    }
    Z.assign((size_t)N * N, Cpx(0, 0));
    for (int j = 0; j < N; ++j) {
        Z[(size_t)j * N + j] = Cpx(1.0 / L[(size_t)j * N + j].r, 0.0);
        for (int i = j + 1; i < N; ++i) {
            Cpx s(0, 0);
            for (int k = j; k < i; ++k) s = s - L[(size_t)i * N + k] * Z[(size_t)k * N + j];
            Z[(size_t)i * N + j] = s * (1.0 / L[(size_t)i * N + i].r);
        }
    }
    fesetround(FE_UPWARD);
    return true;
}

static bool certify_spd_congruence(const SparseH& S, double tau, const std::vector<Cpx>& v1) {
    int N = S.N;
    std::vector<Cpx> Bmid((size_t)N * N, Cpx(0, 0));
    for (int i = 0; i < N; ++i)
        for (int p = S.row_ptr[i]; p < S.row_ptr[i + 1]; ++p)
            Bmid[(size_t)i * N + S.col_idx[p]] = Bmid[(size_t)i * N + S.col_idx[p]] + S.mid[p];
    if (tau > 0.0 && !v1.empty())
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j)
                Bmid[(size_t)i * N + j] = Bmid[(size_t)i * N + j] + (v1[i] * tau) * v1[j].conj();
    std::vector<Cpx> Z;
    if (!untrusted_chol_inv(N, Bmid, Z)) return false;
    std::vector<CIv> u_row(N);
    if (tau > 0.0 && !v1.empty()) {
        for (int j = 0; j < N; ++j) {
            CIv acc(0, 0);
            for (int k = 0; k <= j; ++k)
                acc = civ_add(acc, civ_mul({v1[k].r, -v1[k].i}, {Z[(size_t)j * N + k].r, -Z[(size_t)j * N + k].i}));
            u_row[j] = {iv_mul(Iv(tau), acc.r), iv_mul(Iv(tau), acc.i)};
        }
    }
    std::vector<double> Wrl((size_t)N * N), Wrh((size_t)N * N), Wil((size_t)N * N), Wih((size_t)N * N);
    for (int k = 0; k < N; ++k) {
        int p0 = S.row_ptr[k], p1 = S.row_ptr[k + 1];
        CIv vk(v1.empty() ? 0 : v1[k].r, v1.empty() ? 0 : v1[k].i);
        for (int j = 0; j < N; ++j) {
            CIv acc(0, 0);
            for (int p = p0; p < p1; ++p) {
                int c = S.col_idx[p];
                if (c <= j) acc = civ_add(acc, civ_mul(S.val[p], {Z[(size_t)j * N + c].r, -Z[(size_t)j * N + c].i}));
            }
            if (tau > 0.0 && !v1.empty()) acc = civ_add(acc, civ_mul(vk, u_row[j]));
            Wrl[(size_t)j * N + k] = acc.r.lo; Wrh[(size_t)j * N + k] = acc.r.hi;
            Wil[(size_t)j * N + k] = acc.i.lo; Wih[(size_t)j * N + k] = acc.i.hi;
        }
    }
    for (int i = 0; i < N; ++i) {
        double rs = 0.0; const Cpx* Zi = &Z[(size_t)i * N];
        for (int j = 0; j < N; ++j) {
            double reh = (i == j) ? 1.0 : 0.0, renl = (i == j) ? -1.0 : 0.0, imh = 0.0, imnl = 0.0;
            const double *wrl = &Wrl[(size_t)j * N], *wrh = &Wrh[(size_t)j * N];
            const double *wil = &Wil[(size_t)j * N], *wih = &Wih[(size_t)j * N];
            for (int k = 0; k <= i; ++k) {
                double zr = Zi[k].r, zi = Zi[k].i, a = -zr, b = zi, c = -zr, d = -zi;
                reh  += (a >= 0 ? a * wrh[k] : a * wrl[k]) + (b >= 0 ? b * wih[k] : b * wil[k]);
                renl += (a >= 0 ? (-a) * wrl[k] : (-a) * wrh[k]) + (b >= 0 ? (-b) * wil[k] : (-b) * wih[k]);
                imh  += (c >= 0 ? c * wih[k] : c * wil[k]) + (d >= 0 ? d * wrh[k] : d * wrl[k]);
                imnl += (c >= 0 ? (-c) * wil[k] : (-c) * wih[k]) + (d >= 0 ? (-d) * wrl[k] : (-d) * wrh[k]);
            }
            double ar = std::max(reh, renl), ai = std::max(imh, imnl);
            rs += std::sqrt(ar * ar + ai * ai);
            if (rs >= 1.0) return false;
        }
    }
    return true;
}


static constexpr double RU48 = 3.552713678800501e-15;  // 2^{-48}
static constexpr double RU49 = 1.7763568394002505e-15; // 2^{-49}
static constexpr double RU50 = 8.881784197001252e-16;  // 2^{-50}
static constexpr double RU51 = 4.440892098500626e-16;  // 2^{-51}
static constexpr double RETA = 1e-290;

// Zero-interval-division Rump-Weyl-Sylvester banded LDL^* residual inertia check (strict FE_UPWARD):
// Factor untrusted float64 L D L^* ~ (B_mid - eps*I) with #{d_j < 0} <= max_neg.
// Verify ||E||_inf < eps where E = L D L^* - (B - eps*I) (same bandwidth bw) using Higham error bounds.
// Then Gershgorin gives E < eps*I => B = L D L^* + (eps*I - E) > L D L^* => neg(B) <= #{d_j < 0} <= max_neg.
static bool certify_banded_ldl_rump_inertia(int Ns, int bw, const std::vector<Iv>& D_iv,
                                            const std::vector<CIv>& L_iv, int max_neg, int& neg_out,
                                            double eps = 1e-9) {
    neg_out = 0;
    size_t sz = (size_t)Ns * bw;
    fesetround(FE_TONEAREST);
    thread_local std::vector<double> Dd, Lr, Li, row_sum, D_abs, L_l1;
    Dd.assign(Ns, 0.0); Lr.assign(sz, 0.0); Li.assign(sz, 0.0);
    for (int j = 0; j < Ns; ++j) Dd[j] = 0.5 * (D_iv[j].lo + D_iv[j].hi) - eps;
    for (size_t idx = 0; idx < sz; ++idx) {
        Lr[idx] = 0.5 * (L_iv[idx].r.lo + L_iv[idx].r.hi);
        Li[idx] = 0.5 * (L_iv[idx].i.lo + L_iv[idx].i.hi);
    }
    int neg_f = 0;
    for (int j = 0; j < Ns; ++j) {
        double dj = Dd[j];
        int ks = std::max(0, j - bw);
        for (int k = ks; k < j; ++k) {
            size_t kj = (size_t)k * bw + (j - k - 1);
            dj -= Dd[k] * (Lr[kj] * Lr[kj] + Li[kj] * Li[kj]);
        }
        if (!std::isfinite(dj) || std::abs(dj) < 1e-12) { fesetround(FE_UPWARD); return false; }
        if (dj < 0.0 && ++neg_f > max_neg) { fesetround(FE_UPWARD); return false; }
        Dd[j] = dj;
        double inv = 1.0 / dj;
        int ie = std::min(Ns - 1, j + bw);
        for (int i = j + 1; i <= ie; ++i) {
            size_t jidx = (size_t)j * bw + (i - j - 1);
            double sr = Lr[jidx], si = Li[jidx];
            int k_s = std::max(0, i - bw);
            for (int k = k_s; k < j; ++k) {
                size_t ki = (size_t)k * bw + (i - k - 1);
                size_t kj = (size_t)k * bw + (j - k - 1);
                double dk = Dd[k];
                double lir = Lr[ki], lii = Li[ki], ljr = Lr[kj], lji = Li[kj];
                sr -= dk * (lir * ljr + lii * lji);
                si -= dk * (lii * ljr - lir * lji);
            }
            Lr[jidx] = sr * inv;
            Li[jidx] = si * inv;
            if (!std::isfinite(Lr[jidx]) || !std::isfinite(Li[jidx])) { fesetround(FE_UPWARD); return false; }
        }
    }
    fesetround(FE_UPWARD);
    row_sum.assign(Ns, 0.0); D_abs.resize(Ns); L_l1.resize(sz);
    for (int k = 0; k < Ns; ++k) D_abs[k] = std::abs(Dd[k]);
    for (size_t idx = 0; idx < sz; ++idx) L_l1[idx] = std::abs(Lr[idx]) + std::abs(Li[idx]);
    // Higham running-sum error coefficient (conservative factor 2 covers both real+imag + sqrt(2))
    double gam = up_mul(2.0, up_add(RU48, up_mul((double)(bw + 8), RU50)));
    double eta_tot = up_mul(32.0 * (double)(bw + 8), RETA);
    if (!(gam < 1e-10)) return false;
    for (int j = 0; j < Ns; ++j) {
        {
            double b0 = 0.5 * (D_iv[j].lo + D_iv[j].hi);
            double br0 = std::max(D_iv[j].hi - b0, b0 - D_iv[j].lo);
            double bm = b0 - eps;
            double br = br0 + (std::abs(b0) + eps + std::abs(bm)) * RU50 + 2.0 * RETA;
            double sr = Dd[j] - bm;
            double mag_acc = std::abs(Dd[j]) + std::abs(bm);
            int ks = std::max(0, j - bw);
            for (int k = ks; k < j; ++k) {
                size_t kj = (size_t)k * bw + (j - k - 1);
                double lr = Lr[kj], li = Li[kj];
                double n2 = lr * lr + li * li;
                sr = sr + Dd[k] * n2;
                mag_acc = mag_acc + D_abs[k] * n2;
            }
            double mag = std::abs(sr) + br + mag_acc * gam + eta_tot;
            row_sum[j] = row_sum[j] + mag;
            if (!(row_sum[j] < eps)) return false;
        }
        int ie = std::min(Ns - 1, j + bw);
        for (int i = j + 1; i <= ie; ++i) {
            size_t jidx = (size_t)j * bw + (i - j - 1);
            const CIv& B = L_iv[jidx];
            double br_m = 0.5 * (B.r.lo + B.r.hi), bi_m = 0.5 * (B.i.lo + B.i.hi);
            double br_r = std::max(B.r.hi - br_m, br_m - B.r.lo);
            double bi_r = std::max(B.i.hi - bi_m, bi_m - B.i.lo);
            double sr = Lr[jidx] * Dd[j] - br_m;
            double si = Li[jidx] * Dd[j] - bi_m;
            double mag_acc = L_l1[jidx] * D_abs[j] + std::abs(br_m) + std::abs(bi_m);
            int k_s = std::max(0, i - bw);
            for (int k = k_s; k < j; ++k) {
                size_t ki = (size_t)k * bw + (i - k - 1);
                size_t kj = (size_t)k * bw + (j - k - 1);
                double dk = Dd[k];
                double lir = Lr[ki], lii = Li[ki], ljr = Lr[kj], lji = Li[kj];
                sr = sr + dk * (lir * ljr + lii * lji);
                si = si + dk * (lii * ljr - lir * lji);
                mag_acc = mag_acc + D_abs[k] * L_l1[ki] * L_l1[kj];
            }
            double mag = std::abs(sr) + std::abs(si) + (br_r + bi_r) + mag_acc * gam + eta_tot;
            row_sum[i] = row_sum[i] + mag;
            row_sum[j] = row_sum[j] + mag;
            if (!(row_sum[i] < eps && row_sum[j] < eps)) return false;
        }
    }
    neg_out = neg_f;
    return true;
}

static bool certify_banded_ldl_packed(int Ns, int bw, std::vector<Iv>& D, std::vector<CIv>& Lmat) {
    for (int j = 0; j < Ns; ++j) {
        Iv dj = D[j];
        int ks = std::max(0, j - bw);
        for (int k = ks; k < j; ++k) {
            CIv ljk = Lmat[(size_t)k * bw + (j - k - 1)];
            if (civ_is_zero(ljk)) continue;
            dj = iv_sub(dj, iv_mul(D[k], iv_add(iv_sqr(ljk.r), iv_sqr(ljk.i))));
        }
        if (!(dj.lo > 0.0)) return false;
        D[j] = dj;
        int ie = std::min(Ns - 1, j + bw);
        for (int i = j + 1; i <= ie; ++i) {
            CIv s = Lmat[(size_t)j * bw + (i - j - 1)];
            int k_s = std::max(0, i - bw);
            for (int k = k_s; k < j; ++k) {
                CIv ljk = Lmat[(size_t)k * bw + (j - k - 1)];
                if (civ_is_zero(ljk)) continue;
                CIv lik = Lmat[(size_t)k * bw + (i - k - 1)];
                if (civ_is_zero(lik)) continue;
                CIv prod = civ_mul(lik, civ_conj(ljk));
                s = civ_sub(s, {iv_mul(D[k], prod.r), iv_mul(D[k], prod.i)});
            }
            if (!civ_is_zero(s))
                Lmat[(size_t)j * bw + (i - j - 1)] = {iv_div(s.r, dj), iv_div(s.i, dj)};
        }
    }
    return true;
}

static bool certify_banded_ldl_inertia(int Ns, int bw, std::vector<Iv>& D, std::vector<CIv>& Lmat, int max_neg, int& neg_out) {
    neg_out = 0;
    for (int j = 0; j < Ns; ++j) {
        Iv dj = D[j];
        int ks = std::max(0, j - bw);
        for (int k = ks; k < j; ++k) {
            CIv ljk = Lmat[(size_t)k * bw + (j - k - 1)];
            if (civ_is_zero(ljk)) continue;
            dj = iv_sub(dj, iv_mul(D[k], iv_add(iv_sqr(ljk.r), iv_sqr(ljk.i))));
        }
        if (dj.hi < 0.0) { if (++neg_out > max_neg) return false; }
        else if (!(dj.lo > 0.0)) return false;
        D[j] = dj;
        int ie = std::min(Ns - 1, j + bw);
        for (int i = j + 1; i <= ie; ++i) {
            CIv s = Lmat[(size_t)j * bw + (i - j - 1)];
            int k_s = std::max(0, i - bw);
            for (int k = k_s; k < j; ++k) {
                CIv ljk = Lmat[(size_t)k * bw + (j - k - 1)];
                if (civ_is_zero(ljk)) continue;
                CIv lik = Lmat[(size_t)k * bw + (i - k - 1)];
                if (civ_is_zero(lik)) continue;
                CIv p = civ_mul(lik, civ_conj(ljk));
                s = civ_sub(s, {iv_mul(D[k], p.r), iv_mul(D[k], p.i)});
            }
            if (!civ_is_zero(s))
                Lmat[(size_t)j * bw + (i - j - 1)] = {iv_div(s.r, dj), iv_div(s.i, dj)};
        }
    }
    return true;
}

static void tridiag_ql(int K, std::vector<double>& d, std::vector<double>& e, std::vector<double>& Z) {
    e.resize(K); e[K - 1] = 0.0;
    Z.assign((size_t)K * K, 0.0);
    for (int i = 0; i < K; ++i) Z[(size_t)i * K + i] = 1.0;
    for (int l = 0; l < K; ++l) {
        int iter = 0;
        while (true) {
            int m = l;
            for (; m < K - 1; ++m)
                if (std::abs(e[m]) <= 1e-15 * (std::abs(d[m]) + std::abs(d[m + 1]))) break;
            if (m == l || ++iter > 50) break;
            double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            double r = std::hypot(g, 1.0);
            g = d[m] - d[l] + e[l] / (g + std::copysign(r, g));
            double s = 1.0, c = 1.0, p = 0.0;
            for (int i = m - 1; i >= l; --i) {
                double f = s * e[i], b = c * e[i];
                r = std::hypot(f, g); e[i + 1] = r;
                if (r == 0.0) { d[i + 1] -= p; e[m] = 0.0; break; }
                s = f / r; c = g / r; g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0 * c * b;
                p = s * r; d[i + 1] = g + p; g = c * r - b;
                for (int k = 0; k < K; ++k) {
                    double zk1 = Z[(size_t)k * K + (i + 1)], zk0 = Z[(size_t)k * K + i];
                    Z[(size_t)k * K + (i + 1)] = s * zk0 + c * zk1;
                    Z[(size_t)k * K + i]       = c * zk0 - s * zk1;
                }
            }
            d[l] -= p; e[l] = g; e[m] = 0.0;
        }
    }
}

static void untrusted_lowest2(const SparseH& S, double& lam1, double& lam2, std::vector<Cpx>& v1, int max_lan = 80) {
    fesetround(FE_TONEAREST);
    int N = S.N, m = std::min(N, max_lan);
    std::vector<std::vector<Cpx>> Q(m, std::vector<Cpx>(N));
    std::vector<double> al(m, 0.0), be(m, 0.0);
    double n2 = 0.0;
    for (int i = 0; i < N; ++i) {
        Q[0][i] = Cpx(1.0 / (1.0 + 0.07 * ((i * 37) % 19)), 0.13 / (1.0 + 0.11 * ((i * 53) % 23)));
        n2 += Q[0][i].norm2();
    }
    double inv_n = 1.0 / std::sqrt(n2);
    for (int i = 0; i < N; ++i) Q[0][i] = Q[0][i] * inv_n;
    std::vector<Cpx> w(N); int am = m;
    for (int j = 0; j < m; ++j) {
        for (int i = 0; i < N; ++i) {
            Cpx s(0, 0);
            for (int p = S.row_ptr[i]; p < S.row_ptr[i + 1]; ++p) s = s + S.mid[p] * Q[j][S.col_idx[p]];
            w[i] = s;
        }
        double a = 0.0; for (int i = 0; i < N; ++i) a += (Q[j][i].conj() * w[i]).r; al[j] = a;
        if (j + 1 == m) break;
        for (int i = 0; i < N; ++i) { w[i] = w[i] - Q[j][i] * a; if (j > 0) w[i] = w[i] - Q[j - 1][i] * be[j - 1]; }
        for (int pass = 0; pass < 2; ++pass) for (int k = 0; k <= j; ++k) {
            Cpx d(0, 0); for (int i = 0; i < N; ++i) d = d + Q[k][i].conj() * w[i];
            for (int i = 0; i < N; ++i) w[i] = w[i] - Q[k][i] * d;
        }
        double b2 = 0.0; for (int i = 0; i < N; ++i) b2 += w[i].norm2();
        double b = std::sqrt(b2); if (b < 1e-14) { am = j + 1; break; } be[j] = b;
        double ib = 1.0 / b; for (int i = 0; i < N; ++i) Q[j + 1][i] = w[i] * ib;
    }
    std::vector<double> d(al.begin(), al.begin() + am), e(be.begin(), be.begin() + am), V;
    tridiag_ql(am, d, e, V);
    std::vector<int> ord(am); for (int i = 0; i < am; ++i) ord[i] = i;
    std::sort(ord.begin(), ord.end(), [&](int a, int b) { return d[a] < d[b]; });
    lam1 = d[ord[0]]; lam2 = (am > 1) ? d[ord[1]] : lam1 + 1.0;
    v1.assign(N, Cpx(0, 0));
    for (int j = 0; j < am; ++j)
        for (int i = 0; i < N; ++i) v1[i] = v1[i] + Q[j][i] * V[(size_t)j * am + ord[0]];
    double vn = 0.0; for (int i = 0; i < N; ++i) vn += v1[i].norm2();
    vn = 1.0 / std::sqrt(vn); for (int i = 0; i < N; ++i) v1[i] = v1[i] * vn;
    fesetround(FE_UPWARD);
}

static void untrusted_lowest2_banded_si(const SparseH& S, int bw, double sigma,
                                        double& lam1, double& lam2, std::vector<Cpx>& v1) {
    fesetround(FE_TONEAREST);
    int N = S.N;
    std::vector<double> D(N, 0.0); std::vector<Cpx> Lm((size_t)N * bw, Cpx(0, 0));
    for (int i = 0; i < N; ++i) for (int p = S.row_ptr[i]; p < S.row_ptr[i + 1]; ++p) {
        int j = S.col_idx[p];
        if (j == i) D[i] = S.mid[p].r - sigma;
        else if (j < i && i - j <= bw) Lm[(size_t)j * bw + (i - j - 1)] = S.mid[p];
    }
    bool ok = true;
    for (int j = 0; j < N; ++j) {
        double dj = D[j];
        for (int k = std::max(0, j - bw); k < j; ++k) dj -= D[k] * Lm[(size_t)k * bw + (j - k - 1)].norm2();
        if (!(dj > 1e-14)) { ok = false; break; }
        D[j] = dj; double inv = 1.0 / dj;
        for (int i = j + 1; i <= std::min(N - 1, j + bw); ++i) {
            Cpx s = Lm[(size_t)j * bw + (i - j - 1)];
            for (int k = std::max(0, i - bw); k < j; ++k)
                s = s - Lm[(size_t)k * bw + (i - k - 1)] * Lm[(size_t)k * bw + (j - k - 1)].conj() * D[k];
            Lm[(size_t)j * bw + (i - j - 1)] = s * inv;
        }
    }
    if (!ok) { untrusted_lowest2(S, lam1, lam2, v1, 64); return; }
    auto solve = [&](const std::vector<Cpx>& rhs, std::vector<Cpx>& out) {
        out = rhs;
        for (int j = 0; j < N; ++j) for (int i = j + 1; i <= std::min(N - 1, j + bw); ++i)
            out[i] = out[i] - Lm[(size_t)j * bw + (i - j - 1)] * out[j];
        for (int j = 0; j < N; ++j) out[j] = out[j] * (1.0 / D[j]);
        for (int j = N - 1; j >= 0; --j) {
            Cpx s = out[j];
            for (int i = j + 1; i <= std::min(N - 1, j + bw); ++i) s = s - Lm[(size_t)j * bw + (i - j - 1)].conj() * out[i];
            out[j] = s;
        }
    };
    int m = std::min(N, 30);
    std::vector<std::vector<Cpx>> Q(m, std::vector<Cpx>(N));
    std::vector<double> al(m, 0.0), be(m, 0.0);
    double n2 = 0.0;
    for (int i = 0; i < N; ++i) {
        Q[0][i] = Cpx(1.0 / (1.0 + 0.07 * ((i * 37) % 19)), 0.13 / (1.0 + 0.11 * ((i * 53) % 23)));
        n2 += Q[0][i].norm2();
    }
    double inv_n = 1.0 / std::sqrt(n2);
    for (int i = 0; i < N; ++i) Q[0][i] = Q[0][i] * inv_n;
    std::vector<Cpx> w(N); int am = m;
    for (int j = 0; j < m; ++j) {
        solve(Q[j], w);
        double a = 0.0; for (int i = 0; i < N; ++i) a += (Q[j][i].conj() * w[i]).r; al[j] = a;
        if (j + 1 == m) break;
        for (int i = 0; i < N; ++i) { w[i] = w[i] - Q[j][i] * a; if (j > 0) w[i] = w[i] - Q[j - 1][i] * be[j - 1]; }
        for (int pass = 0; pass < 2; ++pass) for (int k = 0; k <= j; ++k) {
            Cpx d(0, 0); for (int i = 0; i < N; ++i) d = d + Q[k][i].conj() * w[i];
            for (int i = 0; i < N; ++i) w[i] = w[i] - Q[k][i] * d;
        }
        double b2 = 0.0; for (int i = 0; i < N; ++i) b2 += w[i].norm2();
        double b = std::sqrt(b2); if (b < 1e-13) { am = j + 1; break; } be[j] = b;
        double ib = 1.0 / b; for (int i = 0; i < N; ++i) Q[j + 1][i] = w[i] * ib;
    }
    std::vector<double> d(al.begin(), al.begin() + am), e(be.begin(), be.begin() + am), V;
    tridiag_ql(am, d, e, V);
    std::vector<int> ord(am); for (int i = 0; i < am; ++i) ord[i] = i;
    std::sort(ord.begin(), ord.end(), [&](int a, int b) { return d[a] > d[b]; });
    lam1 = sigma + 1.0 / d[ord[0]];
    lam2 = (am > 1 && d[ord[1]] > 0.0) ? (sigma + 1.0 / d[ord[1]]) : (lam1 + 1.0);
    v1.assign(N, Cpx(0, 0));
    for (int j = 0; j < am; ++j)
        for (int i = 0; i < N; ++i) v1[i] = v1[i] + Q[j][i] * V[(size_t)j * am + ord[0]];
    double vn = 0.0; for (int i = 0; i < N; ++i) vn += v1[i].norm2();
    vn = 1.0 / std::sqrt(vn); for (int i = 0; i < N; ++i) v1[i] = v1[i] * vn;
    fesetround(FE_UPWARD);
}

// ===================== STAGE 1: Q1 SECTOR RE-VERIFICATION =====================
struct ConeSlice {
    uint8_t kind, M, Ph, Pd;
    double ha, hb, p0a, p0b, d_lo, d_hi, rk;
    double v_lo, b_lo, gamma3_lo, c_cone_lo;
};

static void build_c4_sector_pi(double h0, int M, int q, double Lambda, bool add_pen, SparseH& S) {
    int N = M * M; S.N = N; S.row_ptr.assign(N + 1, 0); S.col_idx.clear(); S.val.clear(); S.mid.clear();
    double mu_O_lo = dn_sub(dn_mul(dn_mul(h0, h0), (M + 0.5) * (M + 0.5) + 0.25), 2.0);
    double inv_g = add_pen ? up_div(1.0, dn_sub(mu_O_lo, Lambda)) : 0.0;
    Iv h0_2 = iv_sqr(Iv(h0));
    std::vector<std::vector<std::pair<int, CIv>>> rows(N);
    for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
        int i = a * M + b, x2 = 2 * a + 1, y2 = 2 * b + 1; double x = a + 0.5, y = b + 0.5;
        Iv dg = iv_sub(iv_mul(h0_2, iv_add(iv_sqr(Iv(x)), iv_sqr(Iv(y)))), Iv(Lambda));
        if (add_pen) { int ext = (a == M - 1 ? 1 : 0) + (b == M - 1 ? 1 : 0); if (ext > 0) dg = iv_sub(dg, Iv(up_mul(0.25 * ext, inv_g))); }
        rows[i].push_back({i, {dg, Iv(0)}});
        struct Nb { int nx2, ny2; double pc; };
        Nb nbs[4] = {{x2 + 2, y2, 0.5 * y}, {x2 - 2, y2, -0.5 * y}, {x2, y2 + 2, -0.5 * x}, {x2, y2 - 2, 0.5 * x}};
        for (auto& nb : nbs) {
            int na, nb2, r; mapQ1(nb.nx2, nb.ny2, na, nb2, r);
            if (na < M && nb2 < M) {
                Iv s, c; iv_sincos(iv_mul(Iv(nb.pc), IV_PI), s, c);
                rows[na * M + nb2].push_back({i, mul_omega_r({iv_mul(Iv(-0.5), c), iv_mul(Iv(-0.5), s)}, r, q)});
            }
        }
    }
    for (int i = 0; i < N; ++i) {
        std::sort(rows[i].begin(), rows[i].end(), [](auto& A, auto& B) { return A.first < B.first; });
        S.row_ptr[i] = (int)S.col_idx.size();
        for (size_t idx = 0; idx < rows[i].size();) {
            int col = rows[i][idx].first; CIv sum = rows[i][idx].second; ++idx;
            while (idx < rows[i].size() && rows[i][idx].first == col) { sum = civ_add(sum, rows[i][idx].second); ++idx; }
            S.col_idx.push_back(col); S.val.push_back(sum);
            S.mid.push_back({0.5 * (sum.r.lo + sum.r.hi), 0.5 * (sum.i.lo + sum.i.hi)});
        }
    }
    S.row_ptr[N] = (int)S.col_idx.size();
}

static bool certify_q_lam_ldl(double p0a, double p0b, double d0, double rd, int M, int q,
                              double lam_target, bool shifted) {
    int N = M * M;
    double t_ub = t_norm_ub_from_dhi(up_add(d0, rd));
    double mu_O_lo = dn_sub(dn_mul(p0a, (M + 0.5) * (M + 0.5) + 0.25), t_ub);
    if (!(mu_O_lo > lam_target + 1e-4)) return false;
    double inv_g = up_div(1.0, dn_sub(mu_O_lo, lam_target));
    double rd2_8 = up_div(up_mul(rd, rd), 8.0);
    Iv B0 = iv_sub(IV_PI, Iv(d0));
    std::vector<int> perm(N), invp(N); for (int i = 0; i < N; ++i) perm[i] = i;
    std::sort(perm.begin(), perm.end(), [&](int u, int v) {
        int ua = u / M, ub = u % M, va = v / M, vb = v % M;
        int mu = std::max(ua, ub), mv = std::max(va, vb);
        if (mu != mv) return mu > mv;
        if (ua + ub != va + vb) return ua + ub > va + vb;
        return ua < va;
    });
    for (int ni = 0; ni < N; ++ni) invp[perm[ni]] = ni;
    int bw = 0;
    struct Bd { int i, j; CIv t0, q0; };
    std::vector<Bd> bonds; bonds.reserve(4 * N);
    for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
        int i = a * M + b, x2 = 2 * a + 1, y2 = 2 * b + 1; double x = a + 0.5, y = b + 0.5;
        struct Nb { int nx2, ny2; double pc; };
        Nb nbs[4] = {{x2 + 2, y2, 0.5 * y}, {x2 - 2, y2, -0.5 * y}, {x2, y2 + 2, -0.5 * x}, {x2, y2 - 2, 0.5 * x}};
        for (auto& nb : nbs) {
            int na, nb2, r; mapQ1(nb.nx2, nb.ny2, na, nb2, r);
            if (na < M && nb2 < M) {
                int j = na * M + nb2;
                bw = std::max(bw, std::abs(invp[i] - invp[j]));
                Iv s, c; iv_sincos(iv_mul(Iv(nb.pc), B0), s, c);
                CIv t0_ = mul_omega_r({iv_mul(Iv(-0.5), c), iv_mul(Iv(-0.5), s)}, r, q);
                CIv q0_ = {iv_mul(Iv(nb.pc), t0_.i), iv_mul(Iv(-nb.pc), t0_.r)};
                bonds.push_back({i, j, t0_, q0_});
            }
        }
    }
    double p0v[2] = {p0a, p0b};
    double dv[2] = {shifted ? dn_sub(d0, rd) : 0.0, up_add(d0, rd)};
    std::vector<Iv> D(N); std::vector<CIv> Lm((size_t)N * bw);
    for (int id = 0; id < 2; ++id) {
        Iv dd_c = iv_sub(Iv(dv[id]), Iv(d0));
        for (int ip = 0; ip < 2; ++ip) {
            Iv p0_eff = iv_sub(Iv(p0v[ip]), Iv(rd2_8));
            std::fill(Lm.begin(), Lm.end(), CIv(0, 0));
            for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
                int i = invp[a * M + b]; double x = a + 0.5, y = b + 0.5;
                int ext = (a == M - 1 ? 1 : 0) + (b == M - 1 ? 1 : 0);
                Iv dg = iv_sub(iv_mul(p0_eff, iv_add(iv_sqr(Iv(x)), iv_sqr(Iv(y)))), Iv(lam_target));
                if (ext > 0) dg = iv_sub(dg, Iv(up_mul(0.25 * ext, inv_g)));
                D[i] = dg;
            }
            for (auto& bd : bonds) {
                int ci = invp[bd.j], cj = invp[bd.i];
                CIv v = civ_add(bd.t0, {iv_mul(dd_c, bd.q0.r), iv_mul(dd_c, bd.q0.i)});
                if (ci == cj) D[ci] = iv_add(D[ci], v.r);
                else if (ci > cj) Lm[(size_t)cj * bw + (ci - cj - 1)] = civ_add(Lm[(size_t)cj * bw + (ci - cj - 1)], v);
            }
            int neg = 0, max_neg = (q == 0 || (shifted && q == 1)) ? 1 : 0;
            if (!certify_banded_ldl_rump_inertia(N, bw, D, Lm, max_neg, neg, 1e-9) && !certify_banded_ldl_inertia(N, bw, D, Lm, max_neg, neg)) return false;
        }
    }
    return true;
}

static void lanczos_q1(const std::vector<std::vector<std::pair<int, Cpx>>>& adj, int N,
                       double& l1, double& l2, std::vector<Cpx>& v0) {
    fesetround(FE_TONEAREST);
    int m = std::min(N, 120);
    std::vector<std::vector<Cpx>> Q(m, std::vector<Cpx>(N));
    std::vector<double> al(m, 0), be(m, 0);
    double n2 = 0;
    for (int i = 0; i < N; ++i) { Q[0][i] = Cpx(1.0 / (1 + 0.07 * ((i * 37) % 19)), 0.13 / (1 + 0.11 * ((i * 53) % 23))); n2 += Q[0][i].norm2(); }
    double invn = 1.0 / std::sqrt(n2); for (int i = 0; i < N; ++i) Q[0][i] = Q[0][i] * invn;
    std::vector<Cpx> w(N); int am = m;
    for (int j = 0; j < m; ++j) {
        for (int i = 0; i < N; ++i) { Cpx s(0, 0); for (auto& pr : adj[i]) s = s + pr.second * Q[j][pr.first]; w[i] = s; }
        double a = 0; for (int i = 0; i < N; ++i) a += (Q[j][i].conj() * w[i]).r; al[j] = a;
        if (j + 1 == m) break;
        for (int i = 0; i < N; ++i) { w[i] = w[i] - Q[j][i] * a; if (j > 0) w[i] = w[i] - Q[j - 1][i] * be[j - 1]; }
        for (int p = 0; p < 2; ++p) for (int k = 0; k <= j; ++k) {
            Cpx d(0, 0); for (int i = 0; i < N; ++i) d = d + Q[k][i].conj() * w[i];
            for (int i = 0; i < N; ++i) w[i] = w[i] - Q[k][i] * d;
        }
        double b2 = 0; for (int i = 0; i < N; ++i) b2 += w[i].norm2();
        double b = std::sqrt(b2); if (b < 1e-14) { am = j + 1; break; } be[j] = b;
        double ib = 1.0 / b; for (int i = 0; i < N; ++i) Q[j + 1][i] = w[i] * ib;
    }
    std::vector<double> d(al.begin(), al.begin() + am), e(be.begin(), be.begin() + am), V;
    tridiag_ql(am, d, e, V);
    std::vector<int> ord(am); for (int i = 0; i < am; ++i) ord[i] = i;
    std::sort(ord.begin(), ord.end(), [&](int a, int b) { return d[a] < d[b]; });
    l1 = d[ord[0]]; l2 = d[ord[1]];
    v0.assign(N, Cpx(0, 0));
    for (int j = 0; j < am; ++j) for (int i = 0; i < N; ++i) v0[i] = v0[i] + Q[j][i] * V[(size_t)j * am + ord[0]];
    double vn = 0; for (int i = 0; i < N; ++i) vn += v0[i].norm2();
    vn = 1.0 / std::sqrt(vn); for (int i = 0; i < N; ++i) v0[i] = v0[i] * vn;
    fesetround(FE_UPWARD);
}

static bool verify_slice_cubic(const ConeSlice& sl, ConeSlice& re) {
    int M = sl.M, N = M * M;
    double ha = sl.ha, hb = sl.hb, h0 = 0.5 * (ha + hb);
    if (!(dn_mul(ha, ha) <= sl.p0a && up_mul(hb, hb) >= sl.p0b)) return false;
    double eta0 = std::max(up_sub(up_mul(hb, hb), dn_mul(h0, h0)), up_sub(up_mul(h0, h0), dn_mul(ha, ha)));
    SparseH H0_q0, H0_q1, H0_q2;
    build_c4_sector_pi(h0, M, 0, 0.0, false, H0_q0);
    build_c4_sector_pi(h0, M, 1, 0.0, false, H0_q1);
    build_c4_sector_pi(h0, M, 2, 0.0, false, H0_q2);
    double l00, l01, l10, l11, l20, l21; std::vector<Cpx> v0, v1, v2;
    untrusted_lowest2(H0_q0, l00, l01, v0, 120);
    untrusted_lowest2(H0_q1, l10, l11, v1, 120);
    untrusted_lowest2(H0_q2, l20, l21, v2, 120);
    auto eval_res = [&](const SparseH& H, const std::vector<Cpx>& v, Iv& n2, Iv& Et, double& res) {
        n2 = Iv(0.0); Iv rq(0.0); std::vector<CIv> Hv(N);
        for (int i = 0; i < N; ++i) {
            n2 = iv_add(n2, iv_add(iv_sqr(Iv(v[i].r)), iv_sqr(Iv(v[i].i))));
            CIv acc(0, 0);
            for (int p = H.row_ptr[i]; p < H.row_ptr[i + 1]; ++p) acc = civ_add(acc, civ_mul(H.val[p], {v[H.col_idx[p]].r, v[H.col_idx[p]].i}));
            Hv[i] = acc; rq = iv_add(rq, civ_mul({v[i].r, -v[i].i}, acc).r);
        }
        Et = iv_div(rq, n2); double Em = 0.5 * (Et.lo + Et.hi), r2 = 0.0;
        for (int i = 0; i < N; ++i) {
            CIv df = civ_sub(Hv[i], {iv_mul(Iv(Em), Iv(v[i].r)), iv_mul(Iv(Em), Iv(v[i].i))});
            double ar = iv_abs_hi(df.r), ai = iv_abs_hi(df.i);
            r2 = up_add(r2, up_add(up_mul(ar, ar), up_mul(ai, ai)));
        }
        for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
            int ext = (a == M - 1 ? 1 : 0) + (b == M - 1 ? 1 : 0);
            if (ext > 0) { int i = a * M + b; r2 = up_add(r2, up_mul(0.25 * ext, up_add(up_mul(v[i].r, v[i].r), up_mul(v[i].i, v[i].i)))); }
        }
        res = up_sqrt(up_div(r2, n2.lo));
    };
    Iv n2, E0_t, n2_1, E1_t; double r0, r1;
    eval_res(H0_q0, v0, n2, E0_t, r0); eval_res(H0_q1, v1, n2_1, E1_t, r1);
    double E0_mid = 0.5 * (E0_t.lo + E0_t.hi);
    double lam3_lo = E0_mid + 0.90 * (std::min(l01, l20) - E0_mid);
    SparseH B0, B2;
    build_c4_sector_pi(h0, M, 0, lam3_lo, true, B0);
    build_c4_sector_pi(h0, M, 2, lam3_lo, true, B2);
    if (!certify_spd_congruence(B0, 2.0 * (lam3_lo - E0_mid) + 0.5, v0)) return false;
    if (!certify_spd_congruence(B2, 0.0, {})) return false;
    double gap_t = dn_sub(lam3_lo, E0_t.hi), gap1 = dn_sub(lam3_lo, E1_t.hi);
    if (!(gap_t > 2.0 * r0 && gap1 > 2.0 * r1)) return false;
    double E0_lo = dn_sub(E0_t.lo, up_div(up_mul(r0, r0), gap_t)), E0_hi = E0_t.hi;
    double g3_lo = dn_sub(lam3_lo, E0_hi);
    double eps_psi = up_mul(up_sqrt(2.0), up_div(r0, gap_t));
    double eps_psi1 = up_mul(up_sqrt(2.0), up_div(r1, gap1));
    double Eabs = up_add(std::max(std::abs(E0_lo), std::abs(E0_hi)), 2.0);
    double eps_R2 = up_div(up_add(up_add(r0, up_div(up_mul(r0, r0), gap_t)), up_mul(Eabs, eps_psi)), dn_mul(h0, h0));
    double eps_R1 = up_sqrt(up_mul(eps_psi, eps_R2));

    Iv mu_R2_num(0.0), R2sq_num(0.0); CIv K1_ip(0, 0);
    for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
        int i = a * M + b; double x = a + 0.5, y = b + 0.5;
        Iv r2 = iv_add(iv_sqr(Iv(x)), iv_sqr(Iv(y)));
        Iv vi2 = iv_add(iv_sqr(Iv(v0[i].r)), iv_sqr(Iv(v0[i].i)));
        mu_R2_num = iv_add(mu_R2_num, iv_mul(r2, vi2));
        R2sq_num = iv_add(R2sq_num, iv_mul(iv_sqr(r2), vi2));
        K1_ip = civ_add(K1_ip, civ_mul({v1[i].r, -v1[i].i}, civ_mul({x, -y}, {v0[i].r, v0[i].i})));
    }
    Iv mu_R2_t = iv_div(mu_R2_num, n2);
    double norm_R2_t = up_sqrt(up_div(R2sq_num.hi, n2.lo)), norm_R1_t = up_sqrt(mu_R2_t.hi);
    Iv h0_sq(dn_mul(h0, h0), up_mul(h0, h0));
    Iv K1_sc = iv_div(h0_sq, {dn_sqrt(iv_mul(n2, n2_1).lo), up_sqrt(iv_mul(n2, n2_1).hi)});
    CIv K1_v = {iv_mul(K1_sc, K1_ip.r), iv_mul(K1_sc, K1_ip.i)};
    double kr = K1_v.r.lo > 0 ? K1_v.r.lo : (K1_v.r.hi < 0 ? -K1_v.r.hi : 0);
    double ki = K1_v.i.lo > 0 ? K1_v.i.lo : (K1_v.i.hi < 0 ? -K1_v.i.hi : 0);
    double v_t_lo = dn_sqrt(dn_add(dn_mul(kr, kr), dn_mul(ki, ki)));
    double v_t_hi = up_sqrt(up_add(up_mul(iv_abs_hi(K1_v.r), iv_abs_hi(K1_v.r)), up_mul(iv_abs_hi(K1_v.i), iv_abs_hi(K1_v.i))));
    double v_err = up_add(up_mul(eps_psi1, up_mul(up_mul(up_sqrt(2.0), up_mul(h0, h0)), norm_R1_t)), up_mul(up_mul(2.0, up_mul(h0, h0)), eps_R1));
    double v_lo = dn_sub(v_t_lo, v_err), v_hi = up_add(v_t_hi, v_err);
    if (!(v_lo > 0.0)) return false;

    std::vector<CIv> dHv0(N, CIv(0, 0)); double spill2 = 0.0;
    for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
        int i = a * M + b, x2 = 2 * a + 1, y2 = 2 * b + 1; double x = a + 0.5, y = b + 0.5;
        CIv vi(v0[i].r, v0[i].i);
        struct Nb { int nx2, ny2; double pc; };
        Nb nbs[4] = {{x2 + 2, y2, 0.5 * y}, {x2 - 2, y2, -0.5 * y}, {x2, y2 + 2, -0.5 * x}, {x2, y2 - 2, 0.5 * x}};
        for (auto& nb : nbs) {
            int na, nb2, r; mapQ1(nb.nx2, nb.ny2, na, nb2, r);
            if (na < M && nb2 < M) {
                Iv s, c; iv_sincos(iv_mul(Iv(nb.pc), IV_PI), s, c);
                dHv0[na * M + nb2] = civ_add(dHv0[na * M + nb2], civ_mul({iv_mul(Iv(0.5 * nb.pc), s), iv_mul(Iv(-0.5 * nb.pc), c)}, vi));
            } else {
                spill2 = up_add(spill2, up_mul(0.25 * nb.pc * nb.pc, up_add(up_mul(v0[i].r, v0[i].r), up_mul(v0[i].i, v0[i].i))));
            }
        }
    }
    Iv b_num(0.0); double int2 = 0.0;
    for (int i = 0; i < N; ++i) {
        b_num = iv_add(b_num, civ_mul({v0[i].r, -v0[i].i}, dHv0[i]).r);
        double ar = iv_abs_hi(dHv0[i].r), ai = iv_abs_hi(dHv0[i].i);
        int2 = up_add(int2, up_add(up_mul(ar, ar), up_mul(ai, ai)));
    }
    Iv b_t = iv_div(b_num, n2);
    double nQ_t = up_sqrt(up_div(up_add(int2, spill2), n2.lo));
    double err_Qd = up_div(eps_R1, dn_sqrt(2.0));
    double b_err = up_add(up_mul(eps_psi, nQ_t), err_Qd);
    double b_lo = dn_sub(b_t.lo, b_err), b_hi = up_add(b_t.hi, b_err);
    if (!(b_lo > 0.0)) return false;

    double mu_R2_hi = up_add(mu_R2_t.hi, up_add(up_mul(eps_psi, norm_R2_t), eps_R2));
    double norm_R2_hi = up_add(norm_R2_t, eps_R2);
    double mu_R2_lo = std::max(0.0, dn_sub(mu_R2_t.lo, up_add(up_mul(eps_psi, norm_R2_t), eps_R2)));
    double nR2_perp = up_sqrt(std::max(0.0, up_sub(up_mul(norm_R2_hi, norm_R2_hi), dn_mul(mu_R2_lo, mu_R2_lo))));
    double nK_perp = up_sqrt(std::max(0.0, up_sub(up_mul(up_mul(2.0, up_mul(up_mul(h0, h0), up_mul(h0, h0))), mu_R2_hi), dn_mul(v_lo, v_lo))));
    double nQ_full = up_add(nQ_t, err_Qd);
    double nQ_perp = up_sqrt(std::max(0.0, up_sub(up_mul(nQ_full, nQ_full), dn_mul(b_lo, b_lo))));
    double v_min = dn_mul(dn_div(dn_mul(ha, ha), up_mul(h0, h0)), v_lo);
    double v_max = up_mul(up_div(up_mul(hb, hb), dn_mul(h0, h0)), v_hi);
    double K_c = up_mul(up_div(up_mul(hb, hb), dn_mul(h0, h0)), nK_perp);
    double c_nl = up_mul(up_div(up_sqrt(2.0), 8.0), norm_R2_hi);
    double eta_r = up_div(eta0, dn_mul(h0, h0)); if (eta_r >= 0.25) return false;
    double lam3_eta = dn_sub(dn_mul(dn_sub(1.0, eta_r), lam3_lo), up_mul(2.0, eta_r));

    double rk = sl.rk, rB = sl.d_hi;
    if (!(rk > 0.0 && rB > 0.0 && sl.d_lo == 0.0)) return false;
    double rk_e = up_mul(up_sqrt(2.0), rk);
    double cone_max = up_sqrt(up_add(up_mul(up_mul(v_max, v_max), up_mul(rk_e, rk_e)), up_mul(up_mul(b_hi, b_hi), up_mul(rB, rB))));
    double E2_hi = up_add(up_add(E0_hi, up_mul(eta0, mu_R2_hi)), up_add(cone_max, up_mul(up_div(up_mul(rB, rB), 8.0), mu_R2_hi)));
    double g_eta = dn_sub(lam3_eta, E2_hi); if (!(g_eta > 0.15 * g3_lo)) return false;
    double C_lin = up_div(up_sqrt(up_add(1.0, up_div(std::max(0.0, up_add(E2_hi, 2.0)), g_eta))), dn_mul(ha, dn_sqrt(g_eta)));
    double thV = up_mul(C_lin, up_add(up_mul(up_mul(2.0, up_mul(hb, hb)), rk_e), up_div(rB, dn_sqrt(2.0))));
    if (!(thV < 0.55)) return false;
    double Q_c = up_add(nQ_perp, up_mul(c_nl, rB));
    double W_max = up_add(up_mul(eta0, nR2_perp), up_add(up_mul(K_c, rk_e), up_mul(Q_c, rB)));
    double a_d_A = up_mul(up_div(up_mul(rB, rB), 48.0), up_mul(up_sqrt(mu_R2_hi), norm_R2_hi));
    double B_pref = up_div(up_mul(2.0, up_mul(eta0, nR2_perp)), g_eta);
    double c_rB2 = up_mul(c_nl, up_mul(rB, rB));
    double g_perp = dn_mul(dn_sub(1.0, thV), g_eta), D_base = up_div(C_lin, g_perp);
    double P_d = up_add(up_mul(eta0, nR2_perp), up_mul(Q_c, rB)), U_k = up_mul(K_c, rk_e);
    double B1_k = up_mul(2.0, up_mul(hb, hb)), B2_d = up_div(1.0, dn_sqrt(2.0));
    double a_k = up_add(up_mul(B_pref, K_c), up_add(up_div(up_mul(2.0, up_mul(c_rB2, K_c)), g_eta),
                        up_mul(D_base, up_add(up_mul(up_mul(W_max, W_max), B1_k), up_mul(up_mul(up_add(up_mul(2.0, P_d), U_k), K_c), up_mul(B2_d, rB))))));
    double a_d = up_add(a_d_A, up_add(up_mul(B_pref, Q_c), up_add(up_div(up_mul(c_rB2, up_add(up_mul(2.0, nQ_perp), up_mul(c_nl, rB))), g_eta),
                        up_mul(D_base, up_mul(up_mul(P_d, P_d), B2_d)))));
    double tot_k = up_div(a_k, v_min), tot_d = up_div(a_d, b_lo);
    double rho = up_sqrt(up_add(up_mul(tot_k, tot_k), up_mul(tot_d, tot_d)));
    if (!(rho < 0.72)) return false;
    double M_S = up_add(1.0, up_div(up_mul(W_max, W_max), dn_mul(g_perp, g_perp)));
    double ccone = dn_div(dn_mul(2.0, dn_sub(1.0, rho)), M_S);
    re = sl; re.p0a = dn_mul(ha, ha); re.p0b = up_mul(hb, hb);
    re.v_lo = v_min; re.b_lo = b_lo; re.gamma3_lo = g3_lo; re.c_cone_lo = ccone;
    return (v_min > 0.0 && b_lo > 0.0 && g3_lo > 0.0 && ccone > 0.0);
}

static void solve_cg_q1(const std::vector<std::vector<std::pair<int, Cpx>>>& adj,
                        const std::vector<Cpx>& phi0, double e0, int N,
                        const std::vector<Cpx>& rhs, std::vector<Cpx>& x, int max_it = 800) {
    fesetround(FE_TONEAREST);
    auto proj = [&](std::vector<Cpx>& v) {
        Cpx c(0, 0); for (int i = 0; i < N; ++i) c = c + phi0[i].conj() * v[i];
        for (int i = 0; i < N; ++i) v[i] = v[i] - phi0[i] * c;
    };
    std::vector<Cpx> b = rhs; proj(b); x.assign(N, Cpx(0, 0));
    std::vector<Cpx> r = b, p = r, Ap(N);
    double rr = 0; for (int i = 0; i < N; ++i) rr += r[i].norm2();
    for (int it = 0; it < max_it && rr > 1e-30; ++it) {
        for (int i = 0; i < N; ++i) { Cpx s(0, 0); for (auto& pr : adj[i]) s = s + pr.second * p[pr.first]; Ap[i] = s - p[i] * e0; }
        proj(Ap);
        double pAp = 0; for (int i = 0; i < N; ++i) pAp += (p[i].conj() * Ap[i]).r;
        if (!(pAp > 1e-30)) break;
        double al = rr / pAp; for (int i = 0; i < N; ++i) { x[i] = x[i] + p[i] * al; r[i] = r[i] - Ap[i] * al; }
        double rr2 = 0; for (int i = 0; i < N; ++i) rr2 += r[i].norm2();
        double bt = rr2 / rr; rr = rr2; for (int i = 0; i < N; ++i) p[i] = r[i] + p[i] * bt;
    }
    proj(x); fesetround(FE_UPWARD);
}

static bool verify_slice_taylor(const ConeSlice& sl, ConeSlice& re) {
    int M = sl.M, Ph = sl.Ph, Pd = sl.Pd, N = M * M;
    double ha = sl.ha, hb = sl.hb, rB = sl.d_hi, rk = sl.rk;
    if (!(rB > 0.0 && rk > 0.0 && sl.d_lo == 0.0)) return false;
    double p0a = dn_mul(ha, ha), p0b = up_mul(hb, hb);
    if (!(p0a <= sl.p0a && p0b >= sl.p0b)) return false;
    double t0 = 0.5 * (p0a + p0b), eta0 = std::max(up_sub(p0b, t0), up_sub(t0, p0a));
    std::vector<std::vector<std::pair<int, Cpx>>> adj0, adj2;
    auto build_mid = [&](int q, std::vector<std::vector<std::pair<int, Cpx>>>& adj) {
        fesetround(FE_TONEAREST); adj.assign(N, {});
        for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
            int i = a * M + b, x2 = 2 * a + 1, y2 = 2 * b + 1; double x = a + 0.5, y = b + 0.5;
            adj[i].push_back({i, Cpx(t0 * (x * x + y * y), 0.0)});
            struct Nb { int nx2, ny2; double pc; };
            Nb nbs[4] = {{x2 + 2, y2, 0.5 * y}, {x2 - 2, y2, -0.5 * y}, {x2, y2 + 2, -0.5 * x}, {x2, y2 - 2, 0.5 * x}};
            for (auto& nb : nbs) {
                int na, nb2, r; mapQ1(nb.nx2, nb.ny2, na, nb2, r);
                if (na < M && nb2 < M) adj[na * M + nb2].push_back({i, mul_omega_rc(Cpx(-0.5 * cos(nb.pc * M_PI), -0.5 * sin(nb.pc * M_PI)), r, q)});
            }
        }
        fesetround(FE_UPWARD);
    };
    build_mid(0, adj0); build_mid(2, adj2);
    double l00, l01, l20, l21; std::vector<Cpx> v0_0, v2_0;
    lanczos_q1(adj0, N, l00, l01, v0_0); lanczos_q1(adj2, N, l20, l21, v2_0);
    double lam3_lo = l00 + 0.50 * (std::min(l01, l20) - l00);
    if (!certify_q_lam_ldl(p0a, p0b, 0.0, rB, M, 0, lam3_lo, false)) return false;
    if (!certify_q_lam_ldl(p0a, p0b, 0.0, rB, M, 2, lam3_lo, false)) return false;

    struct Mode { int j, k; };
    std::vector<Mode> modes;
    for (int s = 0; s <= Ph + Pd; ++s)
        for (int j = 0; j <= Ph; ++j) { int k = s - j; if (k >= 0 && k <= Pd && j * Pd + k * Ph <= Ph * Pd) modes.push_back({j, k}); }
    int NM = (int)modes.size(); const int MT = 12;
    std::vector<std::vector<int>> midx(Ph + 1, std::vector<int>(Pd + 1, -1));
    for (int m = 0; m < NM; ++m) midx[modes[m].j][modes[m].k] = m;
    std::vector<std::vector<Cpx>> phi(NM, std::vector<Cpx>(N, Cpx(0, 0)));
    std::vector<double> emode(NM, 0.0); phi[0] = v0_0; emode[0] = l00;
    struct Bd64 { int i, j; double pc; Cpx tpi; }; struct BdIv { int i, j; double pc; CIv tpi; };
    std::vector<Bd64> b64; std::vector<BdIv> bIv;
    for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
        int i = a * M + b, x2 = 2 * a + 1, y2 = 2 * b + 1; double x = a + 0.5, y = b + 0.5;
        struct Nb { int nx2, ny2; double pc; };
        Nb nbs[4] = {{x2 + 2, y2, 0.5 * y}, {x2 - 2, y2, -0.5 * y}, {x2, y2 + 2, -0.5 * x}, {x2, y2 - 2, 0.5 * x}};
        for (auto& nb : nbs) {
            int na, nb2, r; mapQ1(nb.nx2, nb.ny2, na, nb2, r);
            if (na < M && nb2 < M) {
                b64.push_back({i, na * M + nb2, nb.pc, Cpx(-0.5 * cos(nb.pc * M_PI), -0.5 * sin(nb.pc * M_PI))});
                Iv s, c; iv_sincos(iv_mul(Iv(nb.pc), IV_PI), s, c);
                bIv.push_back({i, na * M + nb2, nb.pc, {iv_mul(Iv(-0.5), c), iv_mul(Iv(-0.5), s)}});
            }
        }
    }
    auto apply_Tm64 = [&](int m, const std::vector<Cpx>& u, std::vector<Cpx>& out) {
        out.assign(N, Cpx(0, 0)); double invf = 1.0; for (int q = 1; q <= m; ++q) invf *= rB / q;
        Cpx im = (m % 4 == 0) ? Cpx(1, 0) : (m % 4 == 1) ? Cpx(0, -1) : (m % 4 == 2) ? Cpx(-1, 0) : Cpx(0, 1);
        for (auto& bd : b64) { double pm = invf; for (int q = 0; q < m; ++q) pm *= bd.pc; out[bd.j] = out[bd.j] + (bd.tpi * im * pm) * u[bd.i]; }
    };
    fesetround(FE_TONEAREST); std::vector<Cpx> tmp;
    for (int m = 1; m < NM; ++m) {
        int j = modes[m].j, k = modes[m].k; std::vector<Cpx> rhs(N, Cpx(0, 0));
        if (j > 0 && midx[j - 1][k] >= 0) {
            const auto& u = phi[midx[j - 1][k]];
            for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) { int i = a * M + b; double x = a + 0.5, y = b + 0.5; rhs[i] = rhs[i] - u[i] * (eta0 * (x * x + y * y)); }
        }
        for (int s = 1; s <= std::min(k, MT); ++s) if (midx[j][k - s] >= 0) { apply_Tm64(s, phi[midx[j][k - s]], tmp); for (int i = 0; i < N; ++i) rhs[i] = rhs[i] - tmp[i]; }
        for (int m2 = 1; m2 < m; ++m2) {
            int j2 = modes[m2].j, k2 = modes[m2].k;
            if (j2 <= j && k2 <= k && midx[j - j2][k - k2] >= 0) { const auto& u = phi[midx[j - j2][k - k2]]; for (int i = 0; i < N; ++i) rhs[i] = rhs[i] + u[i] * emode[m2]; }
        }
        Cpx ip(0, 0); for (int i = 0; i < N; ++i) ip = ip + phi[0][i].conj() * rhs[i];
        emode[m] = -ip.r; for (int i = 0; i < N; ++i) rhs[i] = rhs[i] + phi[0][i] * emode[m];
        solve_cg_q1(adj0, phi[0], emode[0], N, rhs, phi[m], 800);
        fesetround(FE_TONEAREST);
    }
    fesetround(FE_UPWARD);

    auto apply_TmIv = [&](int m, const std::vector<Cpx>& u, std::vector<CIv>& out_v) {
        Iv fac(1.0); for (int q = 1; q <= m; ++q) fac = iv_div(iv_mul(fac, Iv(rB)), Iv((double)q));
        for (auto& bd : bIv) {
            Iv pm = fac; for (int q = 0; q < m; ++q) pm = iv_mul(pm, Iv(bd.pc));
            int m4 = m % 4;
            CIv w = (m4 == 0) ? bd.tpi : (m4 == 1) ? CIv(bd.tpi.i, iv_neg(bd.tpi.r)) : (m4 == 2) ? CIv(iv_neg(bd.tpi.r), iv_neg(bd.tpi.i)) : CIv(iv_neg(bd.tpi.i), bd.tpi.r);
            w = {iv_mul(w.r, pm), iv_mul(w.i, pm)};
            out_v[bd.j] = civ_add(out_v[bd.j], civ_mul(w, {u[bd.i].r, u[bd.i].i}));
        }
    };
    int AR = Ph + 1, BR = Pd + MT;
    std::vector<std::vector<std::vector<CIv>>> rcoef(AR + 1, std::vector<std::vector<CIv>>(BR + 1));
    auto get_r = [&](int a, int b) -> std::vector<CIv>& { if (rcoef[a][b].empty()) rcoef[a][b].assign(N, CIv(0, 0)); return rcoef[a][b]; };
    for (int m = 0; m < NM; ++m) {
        int j = modes[m].j, k = modes[m].k; const auto& u = phi[m];
        { auto& dst = get_r(j, k);
          for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) { int i = a * M + b; double x = a + 0.5, y = b + 0.5;
              Iv t0r2 = iv_mul(Iv(t0), iv_add(iv_sqr(Iv(x)), iv_sqr(Iv(y))));
              dst[i] = civ_add(dst[i], {iv_mul(t0r2, Iv(u[i].r)), iv_mul(t0r2, Iv(u[i].i))}); }
          apply_TmIv(0, u, dst); }
        { auto& dst = get_r(j + 1, k);
          for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) { int i = a * M + b; double x = a + 0.5, y = b + 0.5;
              Iv w = iv_mul(Iv(eta0), iv_add(iv_sqr(Iv(x)), iv_sqr(Iv(y))));
              dst[i] = civ_add(dst[i], {iv_mul(w, Iv(u[i].r)), iv_mul(w, Iv(u[i].i))}); } }
        for (int s = 1; s <= MT; ++s) apply_TmIv(s, u, get_r(j, k + s));
        for (int m2 = 0; m2 < NM; ++m2) {
            int ja = j + modes[m2].j, kb = k + modes[m2].k;
            if (ja <= AR && kb <= BR) { auto& dst = get_r(ja, kb); Iv em(emode[m2]);
                for (int i = 0; i < N; ++i) dst[i] = civ_sub(dst[i], {iv_mul(em, Iv(u[i].r)), iv_mul(em, Iv(u[i].i))}); }
        }
    }
    double r_max = 0.0;
    for (int a = 0; a <= AR; ++a) for (int b = 0; b <= BR; ++b) {
        if (rcoef[a][b].empty()) continue;
        double s2 = 0.0; for (int i = 0; i < N; ++i) { double ar = iv_abs_hi(rcoef[a][b][i].r), ai = iv_abs_hi(rcoef[a][b][i].i); s2 = up_add(s2, up_add(up_mul(ar, ar), up_mul(ai, ai))); }
        r_max = up_add(r_max, up_sqrt(s2));
    }
    double inv_f1 = 1.0, inv_f0 = 1.0; for (int q = 1; q <= MT; ++q) inv_f0 = up_div(inv_f0, (double)q); inv_f1 = up_div(inv_f0, (double)(MT + 1));
    double rB_MT = 1.0; for (int q = 0; q < MT; ++q) rB_MT = up_mul(rB_MT, rB); double rB_MT1 = up_mul(rB_MT, rB);
    double pc_g = up_mul(0.5, up_add(M + 0.5, 1.0));
    double grT = up_div(up_mul(pc_g, rB), (double)(MT + 2)), grQ = up_div(up_mul(pc_g, rB), (double)(MT + 1));
    if (!(grT < 0.5 && grQ < 0.5)) return false;
    double tail_T_c = up_mul(up_mul(0.5, up_mul(rB_MT1, inv_f1)), up_div(1.0, dn_sub(1.0, grT)));
    double tail_Q_c = up_mul(up_mul(0.5, up_mul(rB_MT, inv_f0)), up_div(1.0, dn_sub(1.0, grQ)));
    double sum_R2 = 0.0, sum_Q = 0.0, sp_tot = 0.0, tT_tot = 0.0, tQ_tot = 0.0;
    for (int m = 0; m < NM; ++m) {
        const auto& u = phi[m]; double sp2 = 0, t2 = 0, r4 = 0, q2 = 0;
        for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
            int i = a * M + b; double u2 = up_add(up_mul(u[i].r, u[i].r), up_mul(u[i].i, u[i].i));
            double x = a + 0.5, y = b + 0.5, r2 = x * x + y * y;
            r4 = up_add(r4, up_mul(up_mul(r2, r2), u2));
            int ext = (a == M - 1 ? 1 : 0) + (b == M - 1 ? 1 : 0); if (ext > 0) sp2 = up_add(sp2, up_mul(0.25 * ext, u2));
            double pc_h = up_mul(0.5, up_add(std::max(x, y), 1.5)), pcp = 1.0; for (int q = 0; q <= MT; ++q) pcp = up_mul(pcp, pc_h);
            double Di = up_mul(4.0, pcp); t2 = up_add(t2, up_mul(up_mul(Di, Di), u2)); q2 = up_add(q2, up_mul(0.5 * r2, u2));
        }
        sum_R2 = up_add(sum_R2, up_sqrt(r4)); sum_Q = up_add(sum_Q, up_sqrt(q2)); sp_tot = up_add(sp_tot, up_sqrt(sp2));
        tT_tot = up_add(tT_tot, up_mul(tail_T_c, up_sqrt(t2))); tQ_tot = up_add(tQ_tot, up_mul(tail_Q_c, up_sqrt(t2)));
    }
    r_max = up_add(r_max, up_add(sp_tot, tT_tot));
    int GD = 2 * Ph, GK = 2 * Pd, QK = 2 * Pd + MT - 1;
    std::vector<std::vector<Iv>> gcoef(GD + 1, std::vector<Iv>(GK + 1, Iv(0.0)));
    std::vector<std::vector<Iv>> qcoef(GD + 1, std::vector<Iv>(QK + 1, Iv(0.0)));
    std::vector<std::vector<CIv>> kcoef(GD + 1, std::vector<CIv>(GK + 1, CIv(0, 0)));
    for (int m1 = 0; m1 < NM; ++m1) {
        int j1 = modes[m1].j, k1 = modes[m1].k; const auto& u1 = phi[m1];
        for (int s = 1; s <= MT; ++s) {
            std::vector<CIv> Tu(N, CIv(0, 0)); apply_TmIv(s, u1, Tu); Iv sc = iv_div(Iv((double)s), Iv(rB));
            for (int m2 = 0; m2 < NM; ++m2) {
                int j2 = modes[m2].j, k2 = modes[m2].k; const auto& u2 = phi[m2]; CIv acc(0, 0);
                for (int i = 0; i < N; ++i) acc = civ_add(acc, civ_mul({Iv(u2[i].r), iv_neg(Iv(u2[i].i))}, Tu[i]));
                qcoef[j1 + j2][k1 + k2 + s - 1] = iv_add(qcoef[j1 + j2][k1 + k2 + s - 1], iv_neg(iv_mul(sc, acc.r)));
            }
        }
        double sgn = (k1 % 2 == 0) ? 1.0 : -1.0;
        for (int m2 = 0; m2 < NM; ++m2) {
            int j2 = modes[m2].j, k2 = modes[m2].k; const auto& u2 = phi[m2]; Iv gn(0.0); CIv kn(0, 0);
            for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
                int i = a * M + b; CIv u1c(u1[i].r, u1[i].i), u2c(u2[i].r, u2[i].i);
                gn = iv_add(gn, civ_mul(civ_conj(u1c), u2c).r);
                double x = a + 0.5, y = b + 0.5; Iv sp, cp; iv_sincos(iv_mul(Iv(-((x + 1.0) * y)), IV_PI), sp, cp);
                kn = civ_add(kn, civ_mul(civ_mul({cp, sp}, CIv(sgn * u1[i].r, sgn * u1[i].i)), civ_mul({Iv(x), Iv(-y)}, u2c)));
            }
            gcoef[j1 + j2][k1 + k2] = iv_add(gcoef[j1 + j2][k1 + k2], gn);
            kcoef[j1 + j2][k1 + k2] = civ_add(kcoef[j1 + j2][k1 + k2], kn);
        }
    }
    double n_lo = gcoef[0][0].lo, E_lo_p = emode[0], E_hi_p = emode[0];
    for (int a = 0; a <= GD; ++a) for (int b = 0; b <= GK; ++b) if (a > 0 || b > 0) n_lo = dn_sub(n_lo, iv_abs_hi(gcoef[a][b]));
    for (int m = 1; m < NM; ++m) { E_lo_p = dn_sub(E_lo_p, std::abs(emode[m])); E_hi_p = up_add(E_hi_p, std::abs(emode[m])); }
    if (!(n_lo > 0.5)) return false;
    double gap_t = dn_sub(lam3_lo, E_hi_p), r_norm = up_div(r_max, dn_sqrt(n_lo));
    if (!(gap_t > 2.0 * r_norm)) return false;
    double E0_lo = dn_sub(E_lo_p, up_div(up_mul(r_norm, r_norm), gap_t)), E0_hi = up_add(E_hi_p, r_norm);
    double g3_lo = dn_sub(lam3_lo, E0_hi), eps_psi = up_mul(up_sqrt(2.0), up_div(r_norm, gap_t));
    double eps_R2 = up_div(up_add(up_add(r_norm, up_div(up_mul(r_norm, r_norm), gap_t)), up_mul(up_add(std::max(std::abs(E0_lo), std::abs(E0_hi)), 2.0), eps_psi)), p0a);
    double eps_R1 = up_sqrt(up_mul(eps_psi, eps_R2));

    auto eval_poly = [](const std::vector<std::vector<Iv>>& c, Iv x, Iv y, bool ev, bool od) -> Iv {
        Iv xp[36], yp[36]; int na = (int)c.size(), nb = (int)c[0].size();
        xp[0] = Iv(1.0); for (int a = 1; a < na; ++a) xp[a] = iv_mul(xp[a - 1], x);
        yp[0] = Iv(1.0); for (int b = 1; b < nb; ++b) yp[b] = iv_mul(yp[b - 1], y);
        Iv sum(0.0);
        for (int a = 0; a < na; ++a) for (int b = 0; b < nb; ++b) {
            if ((ev && (b & 1)) || (od && !(b & 1)) || (c[a][b].lo == 0.0 && c[a][b].hi == 0.0)) continue;
            sum = iv_add(sum, iv_mul(c[a][b], iv_mul(xp[a], yp[b])));
        }
        return sum;
    };
    double b_t_lo = 1e99, v_t_lo = 1e99, v_t_hi = 0.0;
    for (int ix = 0; ix < 16; ++ix) {
        Iv x(dn_add(-1.0, dn_mul(2.0, dn_div((double)ix, 16.0))), up_add(-1.0, up_mul(2.0, up_div((double)(ix + 1), 16.0))));
        for (int iy = 0; iy < 4; ++iy) {
            Iv y(dn_div((double)iy, 4.0), up_div((double)(iy + 1), 4.0));
            Iv Nev = eval_poly(qcoef, x, y, true, false), Nod = eval_poly(qcoef, x, y, false, true);
            Iv Dev = eval_poly(gcoef, x, y, true, false), Dod = eval_poly(gcoef, x, y, false, true);
            Iv Dp = iv_add(Dev, Dod), Dm = iv_sub(Dev, Dod); if (!(Dp.lo > 0.0 && Dm.lo > 0.0)) return false;
            b_t_lo = std::min(b_t_lo, iv_div(iv_sub(iv_mul(Nev, Dev), iv_mul(Nod, Dod)), iv_mul(Dp, Dm)).lo);
            for (int sy = 0; sy < 2; ++sy) {
                Iv ys = (sy == 0) ? y : iv_neg(y); CIv K(0, 0);
                Iv xp[36], yp[36]; xp[0] = Iv(1); yp[0] = Iv(1);
                for (int a = 1; a <= GD; ++a) xp[a] = iv_mul(xp[a - 1], x);
                for (int b = 1; b <= GK; ++b) yp[b] = iv_mul(yp[b - 1], ys);
                for (int a = 0; a <= GD; ++a) for (int b = 0; b <= GK; ++b) {
                    if (civ_is_zero(kcoef[a][b])) continue;
                    Iv xy = iv_mul(xp[a], yp[b]); K = civ_add(K, {iv_mul(kcoef[a][b].r, xy), iv_mul(kcoef[a][b].i, xy)});
                }
                Iv Dp_ = eval_poly(gcoef, x, ys, false, false), Dm_ = eval_poly(gcoef, x, iv_neg(ys), false, false);
                Iv sc = iv_div(Iv(p0a, p0b), {dn_sqrt(iv_mul(Dp_, Dm_).lo), up_sqrt(iv_mul(Dp_, Dm_).hi)});
                Iv Kr = iv_mul(sc, K.r), Ki = iv_mul(sc, K.i);
                double krl = Kr.lo > 0 ? Kr.lo : (Kr.hi < 0 ? -Kr.hi : 0), kil = Ki.lo > 0 ? Ki.lo : (Ki.hi < 0 ? -Ki.hi : 0);
                v_t_lo = std::min(v_t_lo, dn_sqrt(dn_add(dn_mul(krl, krl), dn_mul(kil, kil))));
                v_t_hi = std::max(v_t_hi, up_sqrt(up_add(up_mul(iv_abs_hi(Kr), iv_abs_hi(Kr)), up_mul(iv_abs_hi(Ki), iv_abs_hi(Ki)))));
            }
        }
    }
    double nQ_t = up_div(sum_Q, dn_sqrt(n_lo)), nR2_t = up_div(sum_R2, dn_sqrt(n_lo));
    double b_err = up_add(up_add(up_mul(up_mul(2.0, eps_psi), nQ_t), up_div(up_mul(eps_psi, eps_R1), dn_sqrt(2.0))), up_div(tQ_tot, dn_sqrt(n_lo)));
    double v_err = up_add(up_mul(up_mul(2.0, eps_psi), up_mul(up_mul(up_sqrt(2.0), p0b), nR2_t)), up_mul(up_mul(2.0, p0b), up_mul(eps_psi, eps_R1)));
    double b_lo = dn_sub(b_t_lo, b_err), v_lo = dn_sub(v_t_lo, v_err), v_hi = up_add(v_t_hi, v_err);
    if (!(b_lo > 0.0 && v_lo > 0.0)) return false;

    double norm_R2_hi = up_add(nR2_t, eps_R2), t_ub1 = t_norm_ub_from_dhi(rB);
    double E2p2 = std::max(0.0, up_add(up_add(E0_hi, 0.05), t_ub1));
    double rk_e = up_mul(up_sqrt(2.0), rk), g_eta = dn_sub(lam3_lo, up_add(E0_hi, up_mul(v_hi, rk_e)));
    if (!(g_eta > 0.3 * g3_lo)) return false;
    double C_lin = up_div(up_sqrt(up_add(1.0, up_div(E2p2, g_eta))), dn_mul(ha, dn_sqrt(g_eta)));
    double thK = up_mul(C_lin, up_mul(up_mul(2.0, p0b), rk_e)); if (!(thK < 0.62)) return false;
    double C2 = up_div(up_mul(up_mul(2.0, up_mul(p0b, p0b)), norm_R2_hi), g_eta);
    double ak = up_mul(up_div(thK, dn_sub(1.0, thK)), up_mul(C2, rk_e)); if (!(ak < 0.65 * v_lo)) return false;
    double v_eff = dn_sub(v_lo, ak);
    double kr = dn_div(dn_mul(v_eff, dn_sqrt(dn_div(dn_mul(0.5, b_lo), up_mul(C2, rB)))), b_lo);
    double cfac = std::min(0.5, dn_div(kr, up_sqrt(2.0)));
    double gperp = dn_mul(dn_sub(1.0, thK), g_eta);
    double M_S = up_add(1.0, up_div(up_mul(up_mul(2.0, up_mul(p0b, p0b)), norm_R2_hi), dn_mul(gperp, gperp)));
    double ccone = dn_mul(dn_div(2.0, M_S), dn_mul(cfac, dn_div(v_eff, v_lo)));
    re = sl; re.p0a = p0a; re.p0b = p0b; re.v_lo = v_lo; re.b_lo = b_lo; re.gamma3_lo = g3_lo; re.c_cone_lo = ccone;
    return (v_lo > 0.0 && b_lo > 0.0 && g3_lo > 0.0 && ccone > 0.0);
}

static bool verify_slice_shifted_c4(const ConeSlice& sl, ConeSlice& re) {
    int M = sl.M, Ph = sl.Ph, Pd = sl.Pd, N = M * M;
    double ha = sl.ha, hb = sl.hb, d_lo = sl.d_lo, d_hi = sl.d_hi, rk = sl.rk;
    if (!(d_lo > 0.0 && d_hi > d_lo && rk > 0.0)) return false;
    double p0a = dn_mul(ha, ha), p0b = up_mul(hb, hb);
    if (!(p0a <= sl.p0a && p0b >= sl.p0b)) return false;
    double t0 = 0.5 * (p0a + p0b), eta0 = std::max(up_sub(p0b, t0), up_sub(t0, p0a));
    double d0 = 0.5 * (d_lo + d_hi), rd = std::max(up_sub(d_hi, d0), up_sub(d0, d_lo));
    Iv B0 = iv_sub(IV_PI, Iv(d0)); double B0m = 0.0; const int MT = 10;
    std::vector<std::vector<std::pair<int, Cpx>>> adj[4];
    double l1[4], l2[4]; std::vector<Cpx> v0q[4];
    for (int q = 0; q < 4; ++q) {
        fesetround(FE_TONEAREST); B0m = M_PI - d0; adj[q].assign(N, {});
        for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
            int i = a * M + b, x2 = 2 * a + 1, y2 = 2 * b + 1; double x = a + 0.5, y = b + 0.5;
            adj[q][i].push_back({i, Cpx(t0 * (x * x + y * y), 0.0)});
            struct Nb { int nx2, ny2; double pc; };
            Nb nbs[4] = {{x2 + 2, y2, 0.5 * y}, {x2 - 2, y2, -0.5 * y}, {x2, y2 + 2, -0.5 * x}, {x2, y2 - 2, 0.5 * x}};
            for (auto& nb : nbs) {
                int na, nb2, r; mapQ1(nb.nx2, nb.ny2, na, nb2, r);
                if (na < M && nb2 < M) adj[q][na * M + nb2].push_back({i, mul_omega_rc(Cpx(-0.5 * cos(nb.pc * B0m), -0.5 * sin(nb.pc * B0m)), r, q)});
            }
        }
        fesetround(FE_UPWARD);
        lanczos_q1(adj[q], N, l1[q], l2[q], v0q[q]);
    }
    double lam3_lo = l1[1] + 0.50 * (std::min({l2[0], l2[1], l1[2], l1[3]}) - l1[1]);
    for (int q = 0; q < 4; ++q) if (!certify_q_lam_ldl(p0a, p0b, d0, rd, M, q, lam3_lo, true)) return false;

    struct Mode { int j, k; };
    std::vector<Mode> modes;
    for (int s = 0; s <= Ph + Pd; ++s)
        for (int j = 0; j <= Ph; ++j) { int k = s - j; if (k >= 0 && k <= Pd && j * Pd + k * Ph <= Ph * Pd) modes.push_back({j, k}); }
    int NM = (int)modes.size();
    std::vector<std::vector<int>> midx(Ph + 1, std::vector<int>(Pd + 1, -1));
    for (int m = 0; m < NM; ++m) midx[modes[m].j][modes[m].k] = m;
    double pc_g = up_mul(0.5, up_add(M + 0.5, 1.0)), grT = up_div(up_mul(pc_g, rd), (double)(MT + 2));
    if (!(grT < 0.5)) return false;
    double inv_f1 = 1.0, rd_MT1 = 1.0; for (int q = 1; q <= MT + 1; ++q) { inv_f1 = up_div(inv_f1, (double)q); rd_MT1 = up_mul(rd_MT1, rd); }
    double tail_T_c = up_mul(up_mul(0.5, up_mul(rd_MT1, inv_f1)), up_div(1.0, dn_sub(1.0, grT)));

    std::vector<std::vector<Cpx>> phi_q[2]; std::vector<double> em_q[2];
    double r_norm_q[2], sq_n_hi_q[2], E_lo_q[2], E_hi_q[2], nR2_hi_q[2];
    for (int q = 0; q < 2; ++q) {
        phi_q[q].assign(NM, std::vector<Cpx>(N, Cpx(0, 0))); em_q[q].assign(NM, 0.0);
        phi_q[q][0] = v0q[q]; em_q[q][0] = l1[q];
        struct Bd64 { int i, j; double pc; Cpx tb; }; struct BdIv { int i, j; double pc; CIv tb; };
        std::vector<Bd64> b64; std::vector<BdIv> bIv;
        for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
            int i = a * M + b, x2 = 2 * a + 1, y2 = 2 * b + 1; double x = a + 0.5, y = b + 0.5;
            struct Nb { int nx2, ny2; double pc; };
            Nb nbs[4] = {{x2 + 2, y2, 0.5 * y}, {x2 - 2, y2, -0.5 * y}, {x2, y2 + 2, -0.5 * x}, {x2, y2 - 2, 0.5 * x}};
            for (auto& nb : nbs) {
                int na, nb2, r; mapQ1(nb.nx2, nb.ny2, na, nb2, r);
                if (na < M && nb2 < M) {
                    fesetround(FE_TONEAREST);
                    b64.push_back({i, na * M + nb2, nb.pc, mul_omega_rc(Cpx(-0.5 * cos(nb.pc * B0m), -0.5 * sin(nb.pc * B0m)), r, q)});
                    fesetround(FE_UPWARD);
                    Iv s, c; iv_sincos(iv_mul(Iv(nb.pc), B0), s, c);
                    bIv.push_back({i, na * M + nb2, nb.pc, mul_omega_r({iv_mul(Iv(-0.5), c), iv_mul(Iv(-0.5), s)}, r, q)});
                }
            }
        }
        auto apply_Tm64 = [&](int m, const std::vector<Cpx>& u, std::vector<Cpx>& out_v) {
            out_v.assign(N, Cpx(0, 0)); double invf = 1.0; for (int s = 1; s <= m; ++s) invf *= rd / s;
            Cpx im = (m % 4 == 0) ? Cpx(1, 0) : (m % 4 == 1) ? Cpx(0, -1) : (m % 4 == 2) ? Cpx(-1, 0) : Cpx(0, 1);
            for (auto& bd : b64) { double pm = invf; for (int s = 0; s < m; ++s) pm *= bd.pc; out_v[bd.j] = out_v[bd.j] + (bd.tb * im * pm) * u[bd.i]; }
        };
        fesetround(FE_TONEAREST); std::vector<Cpx> tmp;
        for (int m = 1; m < NM; ++m) {
            int j = modes[m].j, k = modes[m].k; std::vector<Cpx> rhs(N, Cpx(0, 0));
            if (j > 0 && midx[j - 1][k] >= 0) {
                const auto& u = phi_q[q][midx[j - 1][k]];
                for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) { int i = a * M + b; double x = a + 0.5, y = b + 0.5; rhs[i] = rhs[i] - u[i] * (eta0 * (x * x + y * y)); }
            }
            for (int s = 1; s <= std::min(k, MT); ++s) if (midx[j][k - s] >= 0) { apply_Tm64(s, phi_q[q][midx[j][k - s]], tmp); for (int i = 0; i < N; ++i) rhs[i] = rhs[i] - tmp[i]; }
            for (int m2 = 1; m2 < m; ++m2) {
                int j2 = modes[m2].j, k2 = modes[m2].k;
                if (j2 <= j && k2 <= k && midx[j - j2][k - k2] >= 0) { const auto& u = phi_q[q][midx[j - j2][k - k2]]; for (int i = 0; i < N; ++i) rhs[i] = rhs[i] + u[i] * em_q[q][m2]; }
            }
            Cpx ip(0, 0); for (int i = 0; i < N; ++i) ip = ip + phi_q[q][0][i].conj() * rhs[i];
            em_q[q][m] = -ip.r; for (int i = 0; i < N; ++i) rhs[i] = rhs[i] + phi_q[q][0][i] * em_q[q][m];
            solve_cg_q1(adj[q], phi_q[q][0], em_q[q][0], N, rhs, phi_q[q][m], 700);
            fesetround(FE_TONEAREST);
        }
        fesetround(FE_UPWARD);
        auto apply_TmIv = [&](int m, const std::vector<Cpx>& u, std::vector<CIv>& out_v) {
            Iv fac(1.0); for (int s = 1; s <= m; ++s) fac = iv_div(iv_mul(fac, Iv(rd)), Iv((double)s));
            for (auto& bd : bIv) {
                Iv pm = fac; for (int s = 0; s < m; ++s) pm = iv_mul(pm, Iv(bd.pc));
                int m4 = m % 4;
                CIv w = (m4 == 0) ? bd.tb : (m4 == 1) ? CIv(bd.tb.i, iv_neg(bd.tb.r)) : (m4 == 2) ? CIv(iv_neg(bd.tb.r), iv_neg(bd.tb.i)) : CIv(iv_neg(bd.tb.i), bd.tb.r);
                w = {iv_mul(w.r, pm), iv_mul(w.i, pm)};
                out_v[bd.j] = civ_add(out_v[bd.j], civ_mul(w, {u[bd.i].r, u[bd.i].i}));
            }
        };
        int AR = Ph + 1, BR = Pd + MT;
        std::vector<std::vector<std::vector<CIv>>> rcoef(AR + 1, std::vector<std::vector<CIv>>(BR + 1));
        auto get_r = [&](int a, int b) -> std::vector<CIv>& { if (rcoef[a][b].empty()) rcoef[a][b].assign(N, CIv(0, 0)); return rcoef[a][b]; };
        for (int m = 0; m < NM; ++m) {
            int j = modes[m].j, k = modes[m].k; const auto& u = phi_q[q][m];
            { auto& dst = get_r(j, k);
              for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) { int i = a * M + b; double x = a + 0.5, y = b + 0.5;
                  Iv t0r2 = iv_mul(Iv(t0), iv_add(iv_sqr(Iv(x)), iv_sqr(Iv(y))));
                  dst[i] = civ_add(dst[i], {iv_mul(t0r2, Iv(u[i].r)), iv_mul(t0r2, Iv(u[i].i))}); }
              apply_TmIv(0, u, dst); }
            { auto& dst = get_r(j + 1, k);
              for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) { int i = a * M + b; double x = a + 0.5, y = b + 0.5;
                  Iv w = iv_mul(Iv(eta0), iv_add(iv_sqr(Iv(x)), iv_sqr(Iv(y))));
                  dst[i] = civ_add(dst[i], {iv_mul(w, Iv(u[i].r)), iv_mul(w, Iv(u[i].i))}); } }
            for (int s = 1; s <= MT; ++s) apply_TmIv(s, u, get_r(j, k + s));
            for (int m2 = 0; m2 < NM; ++m2) {
                int ja = j + modes[m2].j, kb = k + modes[m2].k;
                if (ja <= AR && kb <= BR) { auto& dst = get_r(ja, kb); Iv em(em_q[q][m2]);
                    for (int i = 0; i < N; ++i) dst[i] = civ_sub(dst[i], {iv_mul(em, Iv(u[i].r)), iv_mul(em, Iv(u[i].i))}); }
            }
        }
        double r_max = 0.0, sum_r4 = 0.0, sp_tot = 0.0, tT_tot = 0.0;
        for (int a = 0; a <= AR; ++a) for (int b = 0; b <= BR; ++b) {
            if (rcoef[a][b].empty()) continue;
            double s2 = 0; for (int i = 0; i < N; ++i) { double ar = iv_abs_hi(rcoef[a][b][i].r), ai = iv_abs_hi(rcoef[a][b][i].i); s2 = up_add(s2, up_add(up_mul(ar, ar), up_mul(ai, ai))); }
            r_max = up_add(r_max, up_sqrt(s2));
        }
        for (int m = 0; m < NM; ++m) {
            const auto& u = phi_q[q][m]; double r4 = 0, sp2 = 0, tT2 = 0;
            for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
                int i = a * M + b; double u2 = up_add(up_mul(u[i].r, u[i].r), up_mul(u[i].i, u[i].i));
                double x = a + 0.5, y = b + 0.5, r2 = x * x + y * y;
                r4 = up_add(r4, up_mul(up_mul(r2, r2), u2));
                int ext = (a == M - 1 ? 1 : 0) + (b == M - 1 ? 1 : 0); if (ext > 0) sp2 = up_add(sp2, up_mul(0.25 * ext, u2));
                double pc_h = up_mul(0.5, up_add(std::max(x, y), 1.5)), pcp = 1.0; for (int s = 0; s <= MT; ++s) pcp = up_mul(pcp, pc_h);
                double Di = up_mul(4.0, pcp); tT2 = up_add(tT2, up_mul(up_mul(Di, Di), u2));
            }
            sum_r4 = up_add(sum_r4, up_sqrt(r4)); sp_tot = up_add(sp_tot, up_sqrt(sp2)); tT_tot = up_add(tT_tot, up_mul(tail_T_c, up_sqrt(tT2)));
        }
        r_max = up_add(r_max, up_add(sp_tot, tT_tot));
        double n00 = 0, n00h = 0, sum_o = 0;
        for (int i = 0; i < N; ++i) {
            n00 = dn_add(n00, dn_add(dn_mul(phi_q[q][0][i].r, phi_q[q][0][i].r), dn_mul(phi_q[q][0][i].i, phi_q[q][0][i].i)));
            n00h = up_add(n00h, up_add(up_mul(phi_q[q][0][i].r, phi_q[q][0][i].r), up_mul(phi_q[q][0][i].i, phi_q[q][0][i].i)));
        }
        for (int m = 1; m < NM; ++m) { double s2 = 0; for (int i = 0; i < N; ++i) s2 = up_add(s2, up_add(up_mul(phi_q[q][m][i].r, phi_q[q][m][i].r), up_mul(phi_q[q][m][i].i, phi_q[q][m][i].i))); sum_o = up_add(sum_o, up_sqrt(s2)); }
        double sq_lo = dn_sub(dn_sqrt(n00), sum_o), sq_hi = up_add(up_sqrt(n00h), sum_o);
        if (!(sq_lo > 0.5)) return false;
        sq_n_hi_q[q] = sq_hi; r_norm_q[q] = up_div(r_max, sq_lo);
        E_lo_q[q] = em_q[q][0]; E_hi_q[q] = em_q[q][0];
        for (int m = 1; m < NM; ++m) { E_lo_q[q] = dn_sub(E_lo_q[q], std::abs(em_q[q][m])); E_hi_q[q] = up_add(E_hi_q[q], std::abs(em_q[q][m])); }
        nR2_hi_q[q] = up_div(sum_r4, sq_lo);
    }
    double gap_t = 1e99;
    for (int ix = 0; ix < 16; ++ix) {
        Iv x(dn_add(-1.0, dn_mul(2.0, dn_div((double)ix, 16.0))), up_add(-1.0, up_mul(2.0, up_div((double)(ix + 1), 16.0))));
        Iv xp[20]; xp[0] = Iv(1.0); for (int a = 1; a <= Ph; ++a) xp[a] = iv_mul(xp[a - 1], x);
        for (int iy = 0; iy < 8; ++iy) {
            Iv y(dn_add(-1.0, dn_mul(2.0, dn_div((double)iy, 8.0))), up_add(-1.0, up_mul(2.0, up_div((double)(iy + 1), 8.0))));
            Iv yp[20]; yp[0] = Iv(1.0); for (int b = 1; b <= Pd; ++b) yp[b] = iv_mul(yp[b - 1], y);
            Iv diff(0.0); for (int m = 0; m < NM; ++m) diff = iv_add(diff, iv_mul(Iv(em_q[1][m] - em_q[0][m]), iv_mul(xp[modes[m].j], yp[modes[m].k])));
            gap_t = std::min(gap_t, diff.lo);
        }
    }
    double g0_lo = dn_sub(gap_t, up_add(r_norm_q[0], r_norm_q[1]));
    double g3_lo = dn_sub(lam3_lo, up_add(std::max(E_hi_q[0], E_hi_q[1]), std::max(r_norm_q[0], r_norm_q[1])));
    if (!(g0_lo > 0.0 && g3_lo > 0.02)) return false;
    double eps_p0 = up_mul(up_sqrt(2.0), up_div(r_norm_q[0], g3_lo)), eps_p1 = up_mul(up_sqrt(2.0), up_div(r_norm_q[1], g3_lo));
    double eps_pm = std::max(eps_p0, eps_p1), nR2_hi = std::max(nR2_hi_q[0], nR2_hi_q[1]);
    double Eabs = up_add(std::max(std::abs(E_lo_q[0]), std::abs(E_hi_q[1])) + 0.2, t_norm_ub_from_dhi(d_hi));
    double eps_R2 = up_div(up_add(up_mul(2.0, std::max(r_norm_q[0], r_norm_q[1])), up_mul(Eabs, eps_pm)), p0a);
    double eps_R1 = up_sqrt(up_mul(eps_pm, eps_R2));
    auto mode_K1 = [&](int m1, int m2) -> CIv {
        CIv acc(0, 0); const auto& u1 = phi_q[1][m1]; const auto& u2 = phi_q[0][m2];
        for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
            int i = a * M + b; acc = civ_add(acc, civ_mul({u1[i].r, -u1[i].i}, civ_mul({a + 0.5, -(b + 0.5)}, {u2[i].r, u2[i].i})));
        }
        return acc;
    };
    CIv K00 = mode_K1(0, 0); double K_rem = 0.0;
    for (int m1 = 0; m1 < NM; ++m1) for (int m2 = 0; m2 < NM; ++m2) if (m1 > 0 || m2 > 0) {
        CIv Km = mode_K1(m1, m2); K_rem = up_add(K_rem, up_sqrt(up_add(up_mul(iv_abs_hi(Km.r), iv_abs_hi(Km.r)), up_mul(iv_abs_hi(Km.i), iv_abs_hi(Km.i)))));
    }
    double kr0 = K00.r.lo > 0 ? K00.r.lo : (K00.r.hi < 0 ? -K00.r.hi : 0);
    double ki0 = K00.i.lo > 0 ? K00.i.lo : (K00.i.hi < 0 ? -K00.i.hi : 0);
    double v_raw = dn_sub(dn_sqrt(dn_add(dn_mul(kr0, kr0), dn_mul(ki0, ki0))), K_rem);
    double v_err = up_add(up_mul(up_mul(2.0, eps_pm), up_mul(up_mul(up_sqrt(2.0), p0b), nR2_hi)), up_mul(up_mul(2.0, p0b), up_mul(eps_pm, eps_R1)));
    double v_lo = dn_sub(dn_mul(dn_div(p0a, up_mul(sq_n_hi_q[0], sq_n_hi_q[1])), std::max(0.0, v_raw)), v_err);
    double v_hi = up_add(up_mul(p0b, up_mul(up_sqrt(2.0), nR2_hi)), v_err);
    if (!(v_lo > 0.0)) return false;

    double E1_hi = up_add(E_hi_q[1], r_norm_q[1]), t_ub2 = t_norm_ub_from_dhi(d_hi);
    double E2p2 = std::max(0.0, up_add(E1_hi + 0.05, t_ub2));
    double rk_e = up_mul(up_sqrt(2.0), rk), g_eta = dn_sub(lam3_lo, up_add(E1_hi, up_mul(v_hi, rk_e)));
    if (!(g_eta > 0.3 * g3_lo)) return false;
    double C_lin = up_div(up_sqrt(up_add(1.0, up_div(E2p2, g_eta))), dn_mul(ha, dn_sqrt(g_eta)));
    double thK = up_mul(C_lin, up_mul(up_mul(2.0, p0b), rk_e)); if (!(thK < 0.62)) return false;
    double C2 = up_div(up_mul(up_mul(2.0, up_mul(p0b, p0b)), up_add(nR2_hi, eps_R2)), g_eta);
    double ak = up_mul(up_div(thK, dn_sub(1.0, thK)), up_mul(C2, rk_e)); if (!(ak < 0.65 * v_lo)) return false;
    double v_eff = dn_sub(v_lo, ak), gperp = dn_mul(dn_sub(1.0, thK), g_eta);
    double M_S = up_add(1.0, up_div(up_mul(up_mul(2.0, up_mul(p0b, p0b)), up_add(nR2_hi, eps_R2)), dn_mul(gperp, gperp)));
    double g_min = std::min(dn_mul(0.25, g0_lo), dn_mul(v_eff, dn_sqrt(dn_div(dn_mul(0.25, g0_lo), C2))));
    double gcert = dn_mul(dn_div(2.0, M_S), g_min);
    re = sl; re.p0a = p0a; re.p0b = p0b; re.v_lo = v_lo; re.b_lo = g0_lo; re.gamma3_lo = g3_lo; re.c_cone_lo = gcert;
    return (gcert > 0.0 && g0_lo > 0.0 && v_lo > 0.0);
}

// ===================== STAGE 2: LEAF VERIFIERS =====================
struct BoxP { double p0a, p0b, p1a, p1b, p2a, p2b, da, db; };
struct BoxK { double p0a, p0b, k1a, k1b, k2a, k2b, da, db; };
static inline BoxP boxk_to_boxp(const BoxK& bk) {
    return {bk.p0a, bk.p0b, dn_mul(bk.p0b, bk.k1a), up_mul(bk.p0a, bk.k1b),
            dn_mul(bk.p0b, bk.k2a), up_mul(bk.p0a, bk.k2b), bk.da, bk.db};
}

static bool verify_box_affine(const BoxP& bx, int M, bool use_cong, int32_t drop_idx, double g) {
    if (!(g > 0.0)) return false;
    int L = 2 * M, N = L * L;
    double p0m = 0.5 * (bx.p0a + bx.p0b), p1m = 0.5 * (bx.p1a + bx.p1b), p2m = 0.5 * (bx.p2a + bx.p2b);
    double d0 = 0.5 * (bx.da + bx.db), dd = std::max(up_sub(bx.db, d0), up_sub(d0, bx.da));
    double dd2_8 = up_div(up_mul(dd, dd), 8.0); Iv B0 = iv_sub(IV_PI, Iv(d0));
    double kmax = up_div(std::max({std::abs(bx.p1a), std::abs(bx.p1b), std::abs(bx.p2a), std::abs(bx.p2b)}), bx.p0a);
    double ext_dist = dn_sub(M + 0.5, kmax); if (!(ext_dist > 0.5)) return false;
    double ext_r2 = dn_sub(dn_mul(ext_dist, ext_dist), up_mul(2.0, up_mul(kmax, kmax))); if (!(ext_r2 > 0.0)) return false;
    double mu_O_min = dn_sub(dn_mul(bx.p0a, ext_r2), 2.0);

    std::vector<CIv> T_h(N), Q_h(N), T_v(N), Q_v(N); std::vector<double> Xv(N), Yv(N), R2v(N);
    for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
        double x = (ix - M) + 0.5, y = (iy - M) + 0.5; int i = ix * L + iy;
        Xv[i] = x; Yv[i] = y; R2v[i] = x * x + y * y;
        if (ix + 1 < L) { Iv s, c; iv_sincos(iv_mul(Iv(-0.5 * y), B0), s, c); T_h[i] = {iv_mul(Iv(-0.5), c), iv_mul(Iv(-0.5), s)}; Q_h[i] = {iv_mul(Iv(-0.5 * y), T_h[i].i), iv_mul(Iv(0.5 * y), T_h[i].r)}; }
        if (iy + 1 < L) { Iv s, c; iv_sincos(iv_mul(Iv(0.5 * x), B0), s, c); T_v[i] = {iv_mul(Iv(-0.5), c), iv_mul(Iv(-0.5), s)}; Q_v[i] = {iv_mul(Iv(0.5 * x), T_v[i].i), iv_mul(Iv(-0.5 * x), T_v[i].r)}; }
    }
    SparseH A; A.N = N; A.row_ptr.assign(N + 1, 0); A.col_idx.reserve(5 * N); A.mid.reserve(5 * N);
    for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
        int i = ix * L + iy; A.row_ptr[i] = (int)A.col_idx.size();
        auto pm = [&](int c, Cpx v) { A.col_idx.push_back(c); A.mid.push_back(v); };
        if (ix > 0) { CIv t = T_h[i - L]; pm(i - L, {0.5 * (t.r.lo + t.r.hi), -0.5 * (t.i.lo + t.i.hi)}); }
        if (iy > 0) { CIv t = T_v[i - 1]; pm(i - 1, {0.5 * (t.r.lo + t.r.hi), -0.5 * (t.i.lo + t.i.hi)}); }
        pm(i, {p0m * R2v[i] - 2.0 * p1m * Xv[i] - 2.0 * p2m * Yv[i], 0.0});
        if (iy + 1 < L) { CIv t = T_v[i]; pm(i + 1, {0.5 * (t.r.lo + t.r.hi), 0.5 * (t.i.lo + t.i.hi)}); }
        if (ix + 1 < L) { CIv t = T_h[i]; pm(i + L, {0.5 * (t.r.lo + t.r.hi), 0.5 * (t.i.lo + t.i.hi)}); }
    }
    A.row_ptr[N] = (int)A.col_idx.size();
    double lam1_m, lam2_m; std::vector<Cpx> v1;
    untrusted_lowest2_banded_si(A, L, -2.1 - (p1m * p1m + p2m * p2m) / p0m, lam1_m, lam2_m, v1);

    Iv n2(0), sR2(0), sX(0), sY(0), sT0(0), sQ0(0);
    for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
        int i = ix * L + iy; Iv v2 = iv_add(iv_sqr(Iv(v1[i].r)), iv_sqr(Iv(v1[i].i)));
        n2 = iv_add(n2, v2); sR2 = iv_add(sR2, iv_mul(Iv(R2v[i]), v2)); sX = iv_add(sX, iv_mul(Iv(Xv[i]), v2)); sY = iv_add(sY, iv_mul(Iv(Yv[i]), v2));
        CIv vc(v1[i].r, -v1[i].i);
        if (ix + 1 < L) { CIv ip = civ_mul(vc, {v1[i + L].r, v1[i + L].i}); sT0 = iv_add(sT0, iv_mul(Iv(2.0), civ_mul(T_h[i], ip).r)); sQ0 = iv_add(sQ0, iv_mul(Iv(2.0), civ_mul(Q_h[i], ip).r)); }
        if (iy + 1 < L) { CIv ip = civ_mul(vc, {v1[i + 1].r, v1[i + 1].i}); sT0 = iv_add(sT0, iv_mul(Iv(2.0), civ_mul(T_v[i], ip).r)); sQ0 = iv_add(sQ0, iv_mul(Iv(2.0), civ_mul(Q_v[i], ip).r)); }
    }
    Iv cR2 = iv_div(sR2, n2), cX = iv_div(iv_mul(Iv(-2.0), sX), n2), cY = iv_div(iv_mul(Iv(-2.0), sY), n2);
    Iv cT0 = iv_add(iv_div(sT0, n2), iv_mul(Iv(dd2_8), cR2)), cQ0 = iv_div(sQ0, n2);
    double up0 = 0.5 * (cR2.lo + cR2.hi), up1 = 0.5 * (cX.lo + cX.hi), up2 = 0.5 * (cY.lo + cY.hi), ud = 0.5 * (cQ0.lo + cQ0.hi), u0m = 0.5 * (cT0.lo + cT0.hi);
    double eps = up_add(std::max(up_sub(cT0.hi, u0m), up_sub(u0m, cT0.lo)), up_add(
        up_add(up_mul(std::max(up_sub(cR2.hi, up0), up_sub(up0, cR2.lo)), bx.p0b),
               up_mul(std::max(up_sub(cX.hi, up1), up_sub(up1, cX.lo)), std::max(std::abs(bx.p1a), std::abs(bx.p1b)))),
        up_add(up_mul(std::max(up_sub(cY.hi, up2), up_sub(up2, cY.lo)), std::max(std::abs(bx.p2a), std::abs(bx.p2b))),
               up_mul(std::max(up_sub(cQ0.hi, ud), up_sub(ud, cQ0.lo)), dd))));
    double u0 = up_add(u0m, eps);
    double p0v[2] = {bx.p0a, bx.p0b}, p1v[2] = {bx.p1a, bx.p1b}, p2v[2] = {bx.p2a, bx.p2b}, dv[2] = {bx.da, bx.db};
    double L0_max = -1e99; Iv L0_c[16];
    for (int c = 0; c < 16; ++c) {
        Iv dd_c = iv_sub(Iv(dv[(c >> 3) & 1]), Iv(d0));
        L0_c[c] = iv_add(Iv(u0), iv_add(iv_add(iv_mul(Iv(up0), Iv(p0v[(c >> 0) & 1])), iv_mul(Iv(up1), Iv(p1v[(c >> 1) & 1]))),
                                        iv_add(iv_mul(Iv(up2), Iv(p2v[(c >> 2) & 1])), iv_mul(Iv(ud), dd_c))));
        L0_max = std::max(L0_max, L0_c[c].hi);
    }
    double Lam_max = up_add(L0_max, g); if (!(Lam_max < mu_O_min - 1e-4)) return false;
    double gpen = up_div(1.0, dn_sub(mu_O_min, Lam_max));

    if (!use_cong) {
        if (drop_idx < 0 || drop_idx >= N) return false;
        int Ns = N - 1; std::vector<Iv> D(Ns); std::vector<CIv> Lb((size_t)Ns * L);
        auto mi = [&](int o) { return (o == drop_idx) ? -1 : ((o > drop_idx) ? o - 1 : o); };
        for (int id = 0; id < 2; ++id) {
            Iv dd_c = iv_sub(Iv(dv[id]), Iv(d0)); std::vector<CIv> oh(N), ov(N);
            for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
                int i = ix * L + iy;
                if (ix + 1 < L) oh[i] = civ_add(T_h[i], {iv_mul(dd_c, Q_h[i].r), iv_mul(dd_c, Q_h[i].i)});
                if (iy + 1 < L) ov[i] = civ_add(T_v[i], {iv_mul(dd_c, Q_v[i].r), iv_mul(dd_c, Q_v[i].i)});
            }
            for (int ip = 0; ip < 8; ++ip) {
                int c = ip | (id << 3); double p0 = p0v[ip & 1], p1 = p1v[(ip >> 1) & 1], p2 = p2v[(ip >> 2) & 1];
                Iv Lam_c = iv_add(L0_c[c], Iv(g)), p0_e = iv_sub(Iv(p0), Iv(dd2_8));
                std::fill(Lb.begin(), Lb.end(), CIv(0, 0));
                for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
                    int o = ix * L + iy, i = mi(o); if (i < 0) continue;
                    int ext = (ix == 0 || ix == L - 1 ? 1 : 0) + (iy == 0 || iy == L - 1 ? 1 : 0);
                    Iv dg = iv_sub(iv_sub(iv_sub(iv_mul(p0_e, Iv(R2v[o])), iv_mul(Iv(2.0 * p1), Iv(Xv[o]))), iv_mul(Iv(2.0 * p2), Iv(Yv[o]))), Lam_c);
                    if (ext > 0) dg = iv_sub(dg, Iv(up_mul(0.25 * ext, gpen)));
                    D[i] = dg;
                    if (ix > 0) { int j = mi(o - L); if (j >= 0) Lb[(size_t)j * L + (i - j - 1)] = civ_conj(oh[o - L]); }
                    if (iy > 0) { int j = mi(o - 1); if (j >= 0) Lb[(size_t)j * L + (i - j - 1)] = civ_conj(ov[o - 1]); }
                }
                int nb_ = 0; if (!certify_banded_ldl_rump_inertia(Ns, L, D, Lb, 0, nb_, 1e-9) && !certify_banded_ldl_rump_inertia(Ns, L, D, Lb, 0, nb_, 1e-10) && !certify_banded_ldl_packed(Ns, L, D, Lb)) return false;
            }
        }
        return true;
    } else {
        double tau = std::max(0.05, 4.0 * std::max(1e-6, lam2_m - lam1_m));
        for (int id = 0; id < 2; ++id) {
            Iv dd_c = iv_sub(Iv(dv[id]), Iv(d0)); std::vector<CIv> oh(N), ov(N);
            for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
                int i = ix * L + iy;
                if (ix + 1 < L) oh[i] = civ_add(T_h[i], {iv_mul(dd_c, Q_h[i].r), iv_mul(dd_c, Q_h[i].i)});
                if (iy + 1 < L) ov[i] = civ_add(T_v[i], {iv_mul(dd_c, Q_v[i].r), iv_mul(dd_c, Q_v[i].i)});
            }
            for (int ip = 0; ip < 8; ++ip) {
                int c = ip | (id << 3); double p0 = p0v[ip & 1], p1 = p1v[(ip >> 1) & 1], p2 = p2v[(ip >> 2) & 1];
                Iv Lam_c = iv_add(L0_c[c], Iv(g)), p0_e = iv_sub(Iv(p0), Iv(dd2_8));
                SparseH Sc; Sc.N = N; Sc.row_ptr.assign(N + 1, 0); Sc.col_idx.reserve(5 * N); Sc.val.reserve(5 * N); Sc.mid.reserve(5 * N);
                for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
                    int i = ix * L + iy; Sc.row_ptr[i] = (int)Sc.col_idx.size();
                    auto pc = [&](int col, CIv v) { Sc.col_idx.push_back(col); Sc.val.push_back(v); Sc.mid.push_back({0.5 * (v.r.lo + v.r.hi), 0.5 * (v.i.lo + v.i.hi)}); };
                    if (ix > 0) pc(i - L, civ_conj(oh[i - L]));
                    if (iy > 0) pc(i - 1, civ_conj(ov[i - 1]));
                    int ext = (ix == 0 || ix == L - 1 ? 1 : 0) + (iy == 0 || iy == L - 1 ? 1 : 0);
                    Iv dg = iv_sub(iv_sub(iv_sub(iv_mul(p0_e, Iv(R2v[i])), iv_mul(Iv(2.0 * p1), Iv(Xv[i]))), iv_mul(Iv(2.0 * p2), Iv(Yv[i]))), Lam_c);
                    if (ext > 0) dg = iv_sub(dg, Iv(up_mul(0.25 * ext, gpen)));
                    pc(i, {dg, Iv(0)}); if (iy + 1 < L) pc(i + 1, ov[i]); if (ix + 1 < L) pc(i + L, oh[i]);
                }
                Sc.row_ptr[N] = (int)Sc.col_idx.size();
                if (!certify_spd_congruence(Sc, tau, v1)) return false;
            }
        }
        return true;
    }
}

static bool verify_2dschur(const BoxK& bx, int M, double lam3_lo, double& gap_lo_out) {
    int L = 2 * M, N = L * L;
    double t0 = 0.5 * (bx.p0a + bx.p0b), eta0 = std::max(up_sub(bx.p0b, t0), up_sub(t0, bx.p0a));
    double k10 = 0.5 * (bx.k1a + bx.k1b), rk1 = std::max(up_sub(bx.k1b, k10), up_sub(k10, bx.k1a));
    double k20 = 0.5 * (bx.k2a + bx.k2b), rk2 = std::max(up_sub(bx.k2b, k20), up_sub(k20, bx.k2a));
    double d0 = 0.5 * (bx.da + bx.db), rd = std::max(up_sub(bx.db, d0), up_sub(d0, bx.da));
    double k0_abs = up_sqrt(up_add(up_mul(k10, k10), up_mul(k20, k20)));
    double rk_e = up_sqrt(up_add(up_mul(rk1, rk1), up_mul(rk2, rk2)));
    double umax[4] = {eta0, up_mul(up_mul(2.0, bx.p0b), rk1), up_mul(up_mul(2.0, bx.p0b), rk2), rd};
    Iv B0 = iv_sub(IV_PI, Iv(d0));
    std::vector<CIv> th(N), tv(N), qh(N), qv(N), t2h(N), t2v(N);
    std::vector<Cpx> thm(N), tvm(N); std::vector<double> diagm(N);
    for (int ix = 0; ix < L; ++ix) {
        double xo = (ix - M) + 0.5, x = xo - k10;
        for (int iy = 0; iy < L; ++iy) {
            double yo = (iy - M) + 0.5, y = yo - k20; int i = ix * L + iy;
            diagm[i] = t0 * (x * x + y * y);
            if (ix + 1 < L) { double pc = -0.5 * yo; Iv s, c; iv_sincos(iv_mul(Iv(pc), B0), s, c);
                th[i] = {iv_mul(Iv(-0.5), c), iv_mul(Iv(-0.5), s)}; qh[i] = {iv_mul(Iv(pc), th[i].i), iv_mul(Iv(-pc), th[i].r)};
                t2h[i] = {iv_mul(Iv(-pc * pc), th[i].r), iv_mul(Iv(-pc * pc), th[i].i)}; thm[i] = {0.5 * (th[i].r.lo + th[i].r.hi), 0.5 * (th[i].i.lo + th[i].i.hi)}; }
            if (iy + 1 < L) { double pc = 0.5 * xo; Iv s, c; iv_sincos(iv_mul(Iv(pc), B0), s, c);
                tv[i] = {iv_mul(Iv(-0.5), c), iv_mul(Iv(-0.5), s)}; qv[i] = {iv_mul(Iv(pc), tv[i].i), iv_mul(Iv(-pc), tv[i].r)};
                t2v[i] = {iv_mul(Iv(-pc * pc), tv[i].r), iv_mul(Iv(-pc * pc), tv[i].i)}; tvm[i] = {0.5 * (tv[i].r.lo + tv[i].r.hi), 0.5 * (tv[i].i.lo + tv[i].i.hi)}; }
        }
    }
    // Verify lambda_3(H0) >= lam3_lo via outside-in Sylvester LDL^* inertia (single stored lam3_lo!).
    double ext_dist = dn_sub(M + 0.5, k0_abs); if (!(ext_dist > 0.5)) return false;
    double t_ub_mid = t_norm_ub_from_dhi(d0);
    double mu_O_lo = dn_sub(dn_mul(t0, dn_mul(ext_dist, ext_dist)), t_ub_mid);
    if (!(mu_O_lo > lam3_lo + 1e-3)) return false;
    std::vector<int> perm(N), invp(N); for (int i = 0; i < N; ++i) perm[i] = i;
    std::sort(perm.begin(), perm.end(), [&](int a, int b) {
        int ax = a / L, ay = a % L, bx_ = b / L, by = b % L;
        double dx = std::abs((ax - M) + 0.5), dbx = std::abs((bx_ - M) + 0.5); if (dx != dbx) return dx > dbx;
        double dy = std::abs((ay - M) + 0.5), dby = std::abs((by - M) + 0.5); if (dy != dby) return dy > dby;
        return ax != bx_ ? ax < bx_ : ay < by;
    });
    for (int ni = 0; ni < N; ++ni) invp[perm[ni]] = ni;
    int bw = 0;
    for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
        int i = ix * L + iy, ni = invp[i];
        if (ix + 1 < L) bw = std::max(bw, std::abs(ni - invp[i + L]));
        if (iy + 1 < L) bw = std::max(bw, std::abs(ni - invp[i + 1]));
    }
    double inv_gO = up_div(1.0, dn_sub(mu_O_lo, lam3_lo));
    std::vector<Iv> D(N); std::vector<CIv> Lm((size_t)N * bw, CIv(0, 0));
    for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
        int old = ix * L + iy, i = invp[old]; double xo = (ix - M) + 0.5, yo = (iy - M) + 0.5;
        Iv dg = iv_sub(iv_mul(Iv(t0), iv_add(iv_sqr(iv_sub(Iv(xo), Iv(k10))), iv_sqr(iv_sub(Iv(yo), Iv(k20))))), Iv(lam3_lo));
        int ext = (ix == 0 || ix == L - 1 ? 1 : 0) + (iy == 0 || iy == L - 1 ? 1 : 0);
        if (ext > 0) dg = iv_sub(dg, Iv(up_mul(0.25 * ext, inv_gO)));
        D[i] = dg;
        if (ix + 1 < L) { int j = invp[old + L]; if (i > j) Lm[(size_t)j * bw + (i - j - 1)] = civ_conj(th[old]); else Lm[(size_t)i * bw + (j - i - 1)] = th[old]; }
        if (iy + 1 < L) { int j = invp[old + 1]; if (i > j) Lm[(size_t)j * bw + (i - j - 1)] = civ_conj(tv[old]); else Lm[(size_t)i * bw + (j - i - 1)] = tv[old]; }
    }
    int neg = 0;
    if (!certify_banded_ldl_rump_inertia(N, bw, D, Lm, 2, neg, 1e-9) && !certify_banded_ldl_inertia(N, bw, D, Lm, 2, neg)) return false;

    // Adaptive Lanczos (try 50 steps first, retry 120 if Gram/residual not tight!)
    auto run_lan = [&](int max_lan, std::vector<Cpx> v[2]) {
        fesetround(FE_TONEAREST); int m = std::min(N, max_lan);
        std::vector<std::vector<Cpx>> Q(m, std::vector<Cpx>(N)); std::vector<double> al(m, 0), be(m, 0);
        double n2 = 0; for (int i = 0; i < N; ++i) { Q[0][i] = Cpx(1.0 / (1 + 0.07 * ((i * 37) % 19)), 0.13 / (1 + 0.11 * ((i * 53) % 23))); n2 += Q[0][i].norm2(); }
        double invn = 1.0 / std::sqrt(n2); for (int i = 0; i < N; ++i) Q[0][i] = Q[0][i] * invn;
        std::vector<Cpx> w(N); int am = m;
        for (int j = 0; j < m; ++j) {
            for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
                int i = ix * L + iy; Cpx s = Q[j][i] * diagm[i];
                if (ix > 0) s = s + thm[i - L].conj() * Q[j][i - L];
                if (ix + 1 < L) s = s + thm[i] * Q[j][i + L];
                if (iy > 0) s = s + tvm[i - 1].conj() * Q[j][i - 1];
                if (iy + 1 < L) s = s + tvm[i] * Q[j][i + 1];
                w[i] = s;
            }
            double a = 0; for (int i = 0; i < N; ++i) a += (Q[j][i].conj() * w[i]).r; al[j] = a;
            if (j + 1 == m) break;
            for (int i = 0; i < N; ++i) { w[i] = w[i] - Q[j][i] * a; if (j > 0) w[i] = w[i] - Q[j - 1][i] * be[j - 1]; }
            for (int p = 0; p < 2; ++p) for (int k = 0; k <= j; ++k) {
                Cpx d(0, 0); for (int i = 0; i < N; ++i) d = d + Q[k][i].conj() * w[i];
                for (int i = 0; i < N; ++i) w[i] = w[i] - Q[k][i] * d;
            }
            double b2 = 0; for (int i = 0; i < N; ++i) b2 += w[i].norm2();
            double b = std::sqrt(b2); if (b < 1e-14) { am = j + 1; break; } be[j] = b;
            double ib = 1.0 / b; for (int i = 0; i < N; ++i) Q[j + 1][i] = w[i] * ib;
        }
        std::vector<double> d(al.begin(), al.begin() + am), e(be.begin(), be.begin() + am), V;
        tridiag_ql(am, d, e, V);
        std::vector<int> ord(am); for (int i = 0; i < am; ++i) ord[i] = i;
        std::sort(ord.begin(), ord.end(), [&](int a, int b) { return d[a] < d[b]; });
        for (int a = 0; a < 2; ++a) { v[a].assign(N, Cpx(0, 0)); for (int j = 0; j < am; ++j) for (int i = 0; i < N; ++i) v[a][i] = v[a][i] + Q[j][i] * V[(size_t)j * am + ord[a]]; }
        double vn = 0; for (int i = 0; i < N; ++i) vn += v[0][i].norm2(); vn = 1.0 / std::sqrt(vn); for (int i = 0; i < N; ++i) v[0][i] = v[0][i] * vn;
        Cpx ov(0, 0); for (int i = 0; i < N; ++i) ov = ov + v[0][i].conj() * v[1][i]; for (int i = 0; i < N; ++i) v[1][i] = v[1][i] - v[0][i] * ov;
        vn = 0; for (int i = 0; i < N; ++i) vn += v[1][i].norm2(); vn = 1.0 / std::sqrt(vn); for (int i = 0; i < N; ++i) v[1][i] = v[1][i] * vn;
        fesetround(FE_UPWARD);
    };

    auto eval_basis = [&](const std::vector<Cpx> v[2], double& eps_G, double& eps_V, double& eps_R1, double& eps_R2,
                          double& E_mid, double& g3_mid, double& RV, CIv& H00, CIv& H11, CIv& H01, std::vector<CIv> Hv[2]) -> bool {
        auto ip = [&](const std::vector<Cpx>& a, const std::vector<Cpx>& b) {
            CIv s(0, 0); for (int i = 0; i < N; ++i) s = civ_add(s, civ_mul({a[i].r, -a[i].i}, {b[i].r, b[i].i})); return s;
        };
        CIv G00 = ip(v[0], v[0]), G11 = ip(v[1], v[1]), G01 = ip(v[0], v[1]);
        double g_e = std::max(std::max(std::abs(G00.r.lo - 1), std::abs(G00.r.hi - 1)), std::max(std::abs(G11.r.lo - 1), std::abs(G11.r.hi - 1)));
        eps_G = up_add(g_e, up_sqrt(up_add(up_mul(iv_abs_hi(G01.r), iv_abs_hi(G01.r)), up_mul(iv_abs_hi(G01.i), iv_abs_hi(G01.i)))));
        if (!(eps_G < 1e-10)) return false;
        double spill_v2 = 0.0;
        for (int a = 0; a < 2; ++a) {
            Hv[a].assign(N, CIv(0, 0));
            for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
                int i = ix * L + iy; double xo = (ix - M) + 0.5, yo = (iy - M) + 0.5;
                Iv di = iv_mul(Iv(t0), iv_add(iv_sqr(iv_sub(Iv(xo), Iv(k10))), iv_sqr(iv_sub(Iv(yo), Iv(k20)))));
                CIv s(iv_mul(di, Iv(v[a][i].r)), iv_mul(di, Iv(v[a][i].i)));
                if (ix > 0) s = civ_add(s, civ_mul(civ_conj(th[i - L]), {v[a][i - L].r, v[a][i - L].i}));
                if (ix + 1 < L) s = civ_add(s, civ_mul(th[i], {v[a][i + L].r, v[a][i + L].i}));
                if (iy > 0) s = civ_add(s, civ_mul(civ_conj(tv[i - 1]), {v[a][i - 1].r, v[a][i - 1].i}));
                if (iy + 1 < L) s = civ_add(s, civ_mul(tv[i], {v[a][i + 1].r, v[a][i + 1].i}));
                Hv[a][i] = s;
                int ext = (ix == 0 || ix == L - 1 ? 1 : 0) + (iy == 0 || iy == L - 1 ? 1 : 0);
                if (ext > 0) spill_v2 = up_add(spill_v2, up_mul(0.25 * ext, up_add(up_mul(v[a][i].r, v[a][i].r), up_mul(v[a][i].i, v[a][i].i))));
            }
        }
        H00 = CIv(0, 0); H11 = CIv(0, 0); H01 = CIv(0, 0);
        for (int i = 0; i < N; ++i) {
            H00 = civ_add(H00, civ_mul({v[0][i].r, -v[0][i].i}, Hv[0][i]));
            H11 = civ_add(H11, civ_mul({v[1][i].r, -v[1][i].i}, Hv[1][i]));
            H01 = civ_add(H01, civ_mul({v[0][i].r, -v[0][i].i}, Hv[1][i]));
        }
        E_mid = 0.5 * (0.5 * (H00.r.lo + H00.r.hi) + 0.5 * (H11.r.lo + H11.r.hi));
        double RV2 = spill_v2;
        for (int a = 0; a < 2; ++a) for (int i = 0; i < N; ++i) {
            CIv h0v = (a == 0) ? H00 : H01, h1v = (a == 0) ? civ_conj(H01) : H11;
            CIv df = civ_sub(Hv[a][i], civ_add(civ_mul({v[0][i].r, v[0][i].i}, h0v), civ_mul({v[1][i].r, v[1][i].i}, h1v)));
            double ar = iv_abs_hi(df.r), ai = iv_abs_hi(df.i); RV2 = up_add(RV2, up_add(up_mul(ar, ar), up_mul(ai, ai)));
        }
        RV = up_sqrt(RV2); double E1_hi = up_add(std::max(H00.r.hi, H11.r.hi) + iv_abs_hi(H01.r) + iv_abs_hi(H01.i), RV);
        g3_mid = dn_sub(lam3_lo, E_mid);
        if (!(g3_mid > 0.01 && dn_sub(lam3_lo, E1_hi) > 4.0 * RV)) return false;
        eps_V = up_add(up_mul(up_sqrt(2.0), up_div(RV, dn_sub(lam3_lo, E1_hi))), eps_G);
        eps_R2 = up_div(up_add(RV, up_mul(up_add(std::abs(E_mid) + 0.5, t_ub_mid), eps_V)), t0);
        eps_R1 = up_sqrt(up_mul(eps_V, eps_R2));
        return true;
    };

    auto verify_with_basis = [&](const std::vector<Cpx> v[2], double eps_V, double eps_R1, double eps_R2,
                                 double E_mid, double g3_mid, double RV, CIv H00, CIv H11, CIv H01) -> bool {
        std::vector<CIv> Av[4][2]; double spill_Q2 = 0.0;
        for (int m = 0; m < 4; ++m) for (int a = 0; a < 2; ++a) Av[m][a].assign(N, CIv(0, 0));
        for (int a = 0; a < 2; ++a) for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
            int i = ix * L + iy; double xo = (ix - M) + 0.5, yo = (iy - M) + 0.5;
            Iv x0 = iv_sub(Iv(xo), Iv(k10)), y0 = iv_sub(Iv(yo), Iv(k20)), r02 = iv_add(iv_sqr(x0), iv_sqr(y0));
            CIv va(v[a][i].r, v[a][i].i);
            Av[0][a][i] = {iv_mul(r02, va.r), iv_mul(r02, va.i)};
            Av[1][a][i] = {iv_mul(x0, va.r), iv_mul(x0, va.i)};
            Av[2][a][i] = {iv_mul(y0, va.r), iv_mul(y0, va.i)};
            CIv q(0, 0);
            if (ix > 0) q = civ_add(q, civ_mul(civ_conj(qh[i - L]), {v[a][i - L].r, v[a][i - L].i}));
            if (ix + 1 < L) q = civ_add(q, civ_mul(qh[i], {v[a][i + L].r, v[a][i + L].i}));
            if (iy > 0) q = civ_add(q, civ_mul(civ_conj(qv[i - 1]), {v[a][i - 1].r, v[a][i - 1].i}));
            if (iy + 1 < L) q = civ_add(q, civ_mul(qv[i], {v[a][i + 1].r, v[a][i + 1].i}));
            Av[3][a][i] = q;
            double v2 = up_add(up_mul(v[a][i].r, v[a][i].r), up_mul(v[a][i].i, v[a][i].i));
            if (ix == 0 || ix == L - 1) spill_Q2 = up_add(spill_Q2, up_mul(0.0625 * yo * yo, v2));
            if (iy == 0 || iy == L - 1) spill_Q2 = up_add(spill_Q2, up_mul(0.0625 * xo * xo, v2));
        }
        auto to_pauli = [](CIv m00, CIv m01, CIv m10, CIv m11, Iv& ax, Iv& ay, Iv& az, Iv& sc) {
            sc = iv_mul(Iv(0.5), iv_add(m00.r, m11.r)); az = iv_mul(Iv(0.5), iv_sub(m00.r, m11.r));
            ax = iv_mul(Iv(0.5), iv_add(m01.r, m10.r)); ay = iv_neg(iv_mul(Iv(0.5), iv_sub(m01.i, m10.i)));
        };
        std::vector<Cpx> Z[4][2]; double rho_Z[4][2], nrm_PA[4][2], nrm_Z[4][2];
        for (int m = 0; m < 4; ++m) for (int a = 0; a < 2; ++a) {
            std::vector<Cpx> b(N); for (int i = 0; i < N; ++i) b[i] = {0.5 * (Av[m][a][i].r.lo + Av[m][a][i].r.hi), 0.5 * (Av[m][a][i].i.lo + Av[m][a][i].i.hi)};
            fesetround(FE_TONEAREST);
            auto proj = [&](std::vector<Cpx>& u) {
                Cpx c0(0, 0), c1(0, 0); for (int i = 0; i < N; ++i) { c0 = c0 + v[0][i].conj() * u[i]; c1 = c1 + v[1][i].conj() * u[i]; }
                for (int i = 0; i < N; ++i) u[i] = u[i] - v[0][i] * c0 - v[1][i] * c1;
            };
            proj(b); std::vector<Cpx> x(N, Cpx(0, 0)), r = b, p = r, Ap(N);
            double rr = 0; for (int i = 0; i < N; ++i) rr += r[i].norm2();
            for (int it = 0; it < 280 && rr > 1e-26; ++it) {
                std::vector<Cpx> pp = p; proj(pp);
                for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
                    int i = ix * L + iy; Cpx s = pp[i] * (diagm[i] - E_mid);
                    if (ix > 0) s = s + thm[i - L].conj() * pp[i - L];
                    if (ix + 1 < L) s = s + thm[i] * pp[i + L];
                    if (iy > 0) s = s + tvm[i - 1].conj() * pp[i - 1];
                    if (iy + 1 < L) s = s + tvm[i] * pp[i + 1];
                    Ap[i] = s;
                }
                proj(Ap); double pAp = 0; for (int i = 0; i < N; ++i) pAp += (p[i].conj() * Ap[i]).r; if (!(pAp > 1e-30)) break;
                double al = rr / pAp; for (int i = 0; i < N; ++i) { x[i] = x[i] + p[i] * al; r[i] = r[i] - Ap[i] * al; }
                double rr2 = 0; for (int i = 0; i < N; ++i) rr2 += r[i].norm2(); double bt = rr2 / rr; rr = rr2;
                for (int i = 0; i < N; ++i) p[i] = r[i] + p[i] * bt;
            }
            proj(x); Z[m][a] = x; fesetround(FE_UPWARD);
            std::vector<CIv> res(N); double sp_z2 = 0.0, zn2 = 0.0; CIv c0h(0, 0), c1h(0, 0);
            for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
                int i = ix * L + iy; double xo = (ix - M) + 0.5, yo = (iy - M) + 0.5;
                Iv di = iv_sub(iv_mul(Iv(t0), iv_add(iv_sqr(iv_sub(Iv(xo), Iv(k10))), iv_sqr(iv_sub(Iv(yo), Iv(k20))))), Iv(E_mid));
                CIv s(iv_mul(di, Iv(x[i].r)), iv_mul(di, Iv(x[i].i)));
                if (ix > 0) s = civ_add(s, civ_mul(civ_conj(th[i - L]), {x[i - L].r, x[i - L].i}));
                if (ix + 1 < L) s = civ_add(s, civ_mul(th[i], {x[i + L].r, x[i + L].i}));
                if (iy > 0) s = civ_add(s, civ_mul(civ_conj(tv[i - 1]), {x[i - 1].r, x[i - 1].i}));
                if (iy + 1 < L) s = civ_add(s, civ_mul(tv[i], {x[i + 1].r, x[i + 1].i}));
                res[i] = civ_sub(s, Av[m][a][i]);
                c0h = civ_add(c0h, civ_mul({v[0][i].r, -v[0][i].i}, res[i]));
                c1h = civ_add(c1h, civ_mul({v[1][i].r, -v[1][i].i}, res[i]));
                double x2 = up_add(up_mul(x[i].r, x[i].r), up_mul(x[i].i, x[i].i)); zn2 = up_add(zn2, x2);
                int ext = (ix == 0 || ix == L - 1 ? 1 : 0) + (iy == 0 || iy == L - 1 ? 1 : 0);
                if (ext > 0) sp_z2 = up_add(sp_z2, up_mul(0.25 * ext, x2));
            }
            double r2s = sp_z2, an2 = (m == 3) ? spill_Q2 : 0.0;
            for (int i = 0; i < N; ++i) {
                CIv df = civ_sub(res[i], civ_add(civ_mul({v[0][i].r, v[0][i].i}, c0h), civ_mul({v[1][i].r, v[1][i].i}, c1h)));
                double ar = iv_abs_hi(df.r), ai = iv_abs_hi(df.i); r2s = up_add(r2s, up_add(up_mul(ar, ar), up_mul(ai, ai)));
                double qr = iv_abs_hi(Av[m][a][i].r), qi = iv_abs_hi(Av[m][a][i].i); an2 = up_add(an2, up_add(up_mul(qr, qr), up_mul(qi, qi)));
            }
            if (m == 3) r2s = up_add(r2s, spill_Q2);
            rho_Z[m][a] = up_sqrt(r2s); nrm_PA[m][a] = up_sqrt(an2); nrm_Z[m][a] = up_sqrt(zn2);
        }
        Iv c0x, c0y, c0z, c0s; to_pauli(civ_sub(H00, {E_mid, 0}), H01, civ_conj(H01), civ_sub(H11, {E_mid, 0}), c0x, c0y, c0z, c0s);
        double eps_lin = up_add(up_div(up_mul(RV, RV), g3_mid), up_mul(up_mul(eps_V, eps_V), up_add(std::abs(H00.r.hi - E_mid), 0.1)));
        Iv Lx[4], Ly[4], Lz[4], Ls[4];
        for (int m = 0; m < 4; ++m) {
            CIv M00(0, 0), M01(0, 0), M10(0, 0), M11(0, 0);
            for (int i = 0; i < N; ++i) {
                CIv v0c(v[0][i].r, -v[0][i].i), v1c(v[1][i].r, -v[1][i].i);
                M00 = civ_add(M00, civ_mul(v0c, Av[m][0][i])); M01 = civ_add(M01, civ_mul(v0c, Av[m][1][i]));
                M10 = civ_add(M10, civ_mul(v1c, Av[m][0][i])); M11 = civ_add(M11, civ_mul(v1c, Av[m][1][i]));
            }
            to_pauli(M00, M01, M10, M11, Lx[m], Ly[m], Lz[m], Ls[m]);
            eps_lin = up_add(eps_lin, up_mul(umax[m], up_add(up_mul(up_mul(2.0, eps_V), std::max(nrm_PA[m][0], nrm_PA[m][1])), (m == 0) ? eps_R2 : eps_R1)));
        }
        auto cvec = [](Iv x, Iv y, Iv z) { return std::array<double, 3>{0.5 * (x.lo + x.hi), 0.5 * (y.lo + y.hi), 0.5 * (z.lo + z.hi)}; };
        auto c0 = cvec(c0x, c0y, c0z);
        double c0n = std::sqrt(c0[0] * c0[0] + c0[1] * c0[1] + c0[2] * c0[2]);
        double c0_rad = up_sqrt(up_add(up_add(iv_sqr(Iv(0.5 * (c0x.hi - c0x.lo))).hi, iv_sqr(Iv(0.5 * (c0y.hi - c0y.lo))).hi), iv_sqr(Iv(0.5 * (c0z.hi - c0z.lo))).hi));
        double min_lin = dn_sub(c0n, c0_rad), sum_L = 0.0, sum_Ls = 0.0;
        for (int m = 0; m < 4; ++m) {
            auto lm = cvec(Lx[m], Ly[m], Lz[m]);
            double ln = up_sqrt(up_add(up_add(up_mul(lm[0], lm[0]), up_mul(lm[1], lm[1])), up_mul(lm[2], lm[2])));
            double lr = up_add(iv_abs_hi(iv_sub(Lx[m], Iv(lm[0]))), up_add(iv_abs_hi(iv_sub(Ly[m], Iv(lm[1]))), iv_abs_hi(iv_sub(Lz[m], Iv(lm[2])))));
            sum_L = up_add(sum_L, up_mul(umax[m], up_add(ln, lr)));
            sum_Ls = up_add(sum_Ls, up_mul(umax[m], iv_abs_hi(Ls[m])));
        }
        double err_Z[4], Z_l2 = 0.0;
        for (int m = 0; m < 4; ++m) {
            err_Z[m] = up_div(up_add(std::max(rho_Z[m][0], rho_Z[m][1]), (m == 0) ? eps_R2 : eps_R1), g3_mid);
            Z_l2 = up_add(Z_l2, up_mul(umax[m], up_add(std::max(nrm_Z[m][0], nrm_Z[m][1]), err_Z[m])));
        }
        double eps_quad = 0.0, Wz_hi = 0.0;
        for (int m = 0; m < 4; ++m) for (int n = m; n < 4; ++n) {
            double uprod = up_mul(umax[m], umax[n]); if (uprod == 0.0) continue;
            double mult = (m == n) ? 1.0 : 2.0; CIv Mq[2][2];
            for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b) {
                CIv s1(0, 0), s2(0, 0);
                for (int i = 0; i < N; ++i) {
                    s1 = civ_add(s1, civ_mul(civ_conj(Av[m][a][i]), {Z[n][b][i].r, Z[n][b][i].i}));
                    if (m != n) s2 = civ_add(s2, civ_mul(civ_conj(Av[n][a][i]), {Z[m][b][i].r, Z[m][b][i].i}));
                }
                Mq[a][b] = (m == n) ? s1 : CIv(iv_mul(Iv(0.5), iv_add(s1.r, s2.r)), iv_mul(Iv(0.5), iv_add(s1.i, s2.i)));
            }
            Iv ax, ay, az, sc; to_pauli(Mq[0][0], Mq[0][1], Mq[1][0], Mq[1][1], ax, ay, az, sc);
            double trl = up_sqrt(up_add(up_add(up_mul(iv_abs_hi(ax), iv_abs_hi(ax)), up_mul(iv_abs_hi(ay), iv_abs_hi(ay))), up_mul(iv_abs_hi(az), iv_abs_hi(az))));
            double nm = std::max(nrm_PA[m][0], nrm_PA[m][1]), nn = std::max(nrm_PA[n][0], nrm_PA[n][1]);
            double em = (m == 0) ? eps_R2 : eps_R1, en = (n == 0) ? eps_R2 : eps_R1;
            double e_mn = up_add(up_mul(nm, up_div(std::max(rho_Z[n][0], rho_Z[n][1]), g3_mid)), up_add(up_mul(em, std::max(nrm_Z[n][0], nrm_Z[n][1])), up_mul(nm, up_div(en, g3_mid))));
            if (m != n) e_mn = up_add(e_mn, up_add(up_mul(nn, up_div(std::max(rho_Z[m][0], rho_Z[m][1]), g3_mid)), up_add(up_mul(en, std::max(nrm_Z[m][0], nrm_Z[m][1])), up_mul(nn, up_div(em, g3_mid)))));
            eps_quad = up_add(eps_quad, up_mul(up_mul(mult, uprod), up_add(trl, e_mn)));
            if (m == n) Wz_hi = up_add(Wz_hi, up_mul(umax[m], up_sqrt(up_add(iv_abs_hi(sc), up_add(trl, e_mn)))));
        }
        double t2n_max = 0.0, u32_2 = up_mul(0.5, up_mul(rd, rd)); std::vector<CIv> T2v[2];
        {
            CIv M2[2][2];
            for (int a = 0; a < 2; ++a) {
                T2v[a].assign(N, CIv(0, 0)); double s2 = 0, sp_a = 0;
                for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
                    int i = ix * L + iy; double xo = (ix - M) + 0.5, yo = (iy - M) + 0.5; CIv q(0, 0);
                    if (ix > 0) q = civ_add(q, civ_mul(civ_conj(t2h[i - L]), {v[a][i - L].r, v[a][i - L].i}));
                    if (ix + 1 < L) q = civ_add(q, civ_mul(t2h[i], {v[a][i + L].r, v[a][i + L].i}));
                    if (iy > 0) q = civ_add(q, civ_mul(civ_conj(t2v[i - 1]), {v[a][i - 1].r, v[a][i - 1].i}));
                    if (iy + 1 < L) q = civ_add(q, civ_mul(t2v[i], {v[a][i + 1].r, v[a][i + 1].i}));
                    T2v[a][i] = q; double ar = iv_abs_hi(q.r), ai = iv_abs_hi(q.i); s2 = up_add(s2, up_add(up_mul(ar, ar), up_mul(ai, ai)));
                    double v2 = up_add(up_mul(v[a][i].r, v[a][i].r), up_mul(v[a][i].i, v[a][i].i));
                    if (ix == 0 || ix == L - 1) sp_a = up_add(sp_a, up_mul(0.25 * 0.0625 * yo * yo * yo * yo, v2));
                    if (iy == 0 || iy == L - 1) sp_a = up_add(sp_a, up_mul(0.25 * 0.0625 * xo * xo * xo * xo, v2));
                }
                t2n_max = std::max(t2n_max, up_sqrt(up_add(s2, sp_a)));
                for (int b = 0; b < 2; ++b) { CIv s(0, 0); for (int i = 0; i < N; ++i) s = civ_add(s, civ_mul({v[b][i].r, -v[b][i].i}, T2v[a][i])); M2[b][a] = s; }
            }
            Iv ax, ay, az, sc; to_pauli(M2[0][0], M2[0][1], M2[1][0], M2[1][1], ax, ay, az, sc);
            double trl = up_sqrt(up_add(up_add(up_mul(iv_abs_hi(ax), iv_abs_hi(ax)), up_mul(iv_abs_hi(ay), iv_abs_hi(ay))), up_mul(iv_abs_hi(az), iv_abs_hi(az))));
            eps_quad = up_add(eps_quad, up_mul(u32_2, up_add(trl, up_add(up_mul(up_mul(2.0, eps_V), t2n_max), up_mul(0.25, up_add(eps_R2, up_mul(up_mul(2.0, k0_abs * k0_abs), eps_V)))))));
        }
        double r3_v = 0.0;
        for (int a = 0; a < 2; ++a) {
            double s3 = 0;
            for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
                int i = ix * L + iy; double xo = (ix - M) + 0.5, yo = (iy - M) + 0.5;
                double v2 = up_add(up_mul(v[a][i].r, v[a][i].r), up_mul(v[a][i].i, v[a][i].i));
                double pch = up_mul(0.5, up_add(std::max(std::abs(xo), std::abs(yo)), 1.5)), d3 = up_mul(2.0, up_mul(pch, up_mul(pch, pch)));
                s3 = up_add(s3, up_mul(up_mul(d3, d3), v2));
            }
            r3_v = std::max(r3_v, up_mul(up_div(up_mul(rd, up_mul(rd, rd)), 6.0), up_sqrt(s3)));
        }
        double r3_tot = up_add(r3_v, up_mul(u32_2, up_mul(0.25, up_add(eps_R2, up_mul(up_mul(2.0, k0_abs * k0_abs), eps_V)))));
        double r2_tot = up_add(up_mul(u32_2, t2n_max), r3_tot);
        double eps_WT2 = 0.0;
        for (int m = 0; m < 4; ++m) {
            if (umax[m] == 0.0) continue;
            CIv MW[2][2];
            for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b) {
                CIv s1(0, 0), s2(0, 0);
                for (int i = 0; i < N; ++i) { s1 = civ_add(s1, civ_mul({Z[m][a][i].r, -Z[m][a][i].i}, T2v[b][i])); s2 = civ_add(s2, civ_mul(civ_conj(T2v[a][i]), {Z[m][b][i].r, Z[m][b][i].i})); }
                MW[a][b] = {iv_mul(Iv(0.5), iv_add(s1.r, s2.r)), iv_mul(Iv(0.5), iv_add(s1.i, s2.i))};
            }
            Iv ax, ay, az, sc; to_pauli(MW[0][0], MW[0][1], MW[1][0], MW[1][1], ax, ay, az, sc);
            double trl = up_sqrt(up_add(up_add(up_mul(iv_abs_hi(ax), iv_abs_hi(ax)), up_mul(iv_abs_hi(ay), iv_abs_hi(ay))), up_mul(iv_abs_hi(az), iv_abs_hi(az))));
            double ewt = up_mul(2.0, up_add(up_mul(err_Z[m], t2n_max), up_mul(std::max(nrm_Z[m][0], nrm_Z[m][1]), up_mul(0.25, up_add(eps_R2, up_mul(up_mul(2.0, k0_abs * k0_abs), eps_V))))));
            eps_WT2 = up_add(eps_WT2, up_mul(up_mul(2.0, up_mul(umax[m], u32_2)), up_add(trl, ewt)));
        }
        double eps_W1R3 = up_mul(2.0, up_mul(Z_l2, r3_tot));
        // Non-circular min-max upper bound U0 on E_2(u) - E_mid!
        double U0 = up_add(up_add(up_add(iv_abs_hi(c0s), sum_Ls), up_add(c0n + c0_rad, sum_L)),
                           up_add(eps_lin, up_add(up_mul(u32_2, t2n_max), r3_tot)));
        double C_R = up_sqrt(up_div(up_add(1.0, up_div(std::max(0.0, up_add(E_mid, t_ub_mid)), g3_mid)), t0));
        double C_Rlat = up_add(C_R, up_div(k0_abs, dn_sqrt(g3_mid)));
        double theta_W = up_add(up_add(up_mul(eta0, up_mul(C_R, C_R)), up_mul(up_mul(up_mul(2.0, bx.p0b), rk_e), up_div(C_R, dn_sqrt(g3_mid)))),
                                up_add(up_mul(up_div(rd, dn_sqrt(2.0)), up_div(C_Rlat, dn_sqrt(g3_mid))), up_div(U0, g3_mid)));
        if (!(theta_W < 0.96)) return false;
        double r2_z_hi = up_div(r2_tot, dn_sqrt(g3_mid)), Wz_full = up_add(Wz_hi, r2_z_hi);
        double z_shift_max = up_add(U0, up_div(up_mul(Wz_full, Wz_full), dn_sub(1.0, theta_W)));

        double err_ApZ[4][4];
        for (int p = 0; p < 4; ++p) for (int n = 0; n < 4; ++n) {
            double rn = up_add(std::max(rho_Z[n][0], rho_Z[n][1]), (n == 0 ? eps_R2 : eps_R1));
            double eR2z = up_div(up_add(rn, up_mul(up_add(std::abs(E_mid) + 0.5, t_ub_mid), err_Z[n])), t0);
            err_ApZ[p][n] = (p == 0) ? eR2z : (p < 3) ? up_sqrt(up_mul(err_Z[n], eR2z)) : up_div(up_add(up_sqrt(up_mul(err_Z[n], eR2z)), up_mul(k0_abs, err_Z[n])), dn_sqrt(2.0));
        }
        double Rlat2_z = 0.0;
        for (int n = 0; n < 4; ++n) {
            if (umax[n] == 0.0) continue;
            double mx = 0.0;
            for (int b = 0; b < 2; ++b) {
                double s2 = 0.0;
                for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
                    int i = ix * L + iy; double xo = (ix - M) + 0.5, yo = (iy - M) + 0.5, rl2 = xo * xo + yo * yo;
                    s2 = up_add(s2, up_mul(up_mul(rl2, rl2), up_add(up_mul(Z[n][b][i].r, Z[n][b][i].r), up_mul(Z[n][b][i].i, Z[n][b][i].i))));
                }
                mx = std::max(mx, up_sqrt(s2));
            }
            Rlat2_z = up_add(Rlat2_z, up_mul(umax[n], up_add(mx, up_mul(2.0, up_add(err_ApZ[0][n], up_mul(k0_abs * k0_abs, err_Z[n]))))));
        }
        double Wpz_hi = up_add(up_mul(z_shift_max, Z_l2), up_mul(up_div(up_mul(rd, rd), 8.0), Rlat2_z)), eps_t3 = 0.0;
        for (int p = 0; p < 4; ++p) {
            if (umax[p] == 0.0) continue;
            std::vector<CIv> Az[4][2]; double Az_n[4] = {0, 0, 0, 0};
            for (int n = 0; n < 4; ++n) {
                if (umax[n] == 0.0) continue;
                for (int b = 0; b < 2; ++b) {
                    Az[n][b].assign(N, CIv(0, 0)); double sp2 = 0.0;
                    for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
                        int i = ix * L + iy; double xo = (ix - M) + 0.5, yo = (iy - M) + 0.5;
                        Iv x0 = iv_sub(Iv(xo), Iv(k10)), y0 = iv_sub(Iv(yo), Iv(k20)); CIv uc(Z[n][b][i].r, Z[n][b][i].i);
                        if (p == 0) { Iv r02 = iv_add(iv_sqr(x0), iv_sqr(y0)); Az[n][b][i] = {iv_mul(r02, uc.r), iv_mul(r02, uc.i)}; }
                        else if (p == 1) Az[n][b][i] = {iv_mul(x0, uc.r), iv_mul(x0, uc.i)};
                        else if (p == 2) Az[n][b][i] = {iv_mul(y0, uc.r), iv_mul(y0, uc.i)};
                        else {
                            CIv q(0, 0);
                            if (ix > 0) q = civ_add(q, civ_mul(civ_conj(qh[i - L]), {Z[n][b][i - L].r, Z[n][b][i - L].i}));
                            if (ix + 1 < L) q = civ_add(q, civ_mul(qh[i], {Z[n][b][i + L].r, Z[n][b][i + L].i}));
                            if (iy > 0) q = civ_add(q, civ_mul(civ_conj(qv[i - 1]), {Z[n][b][i - 1].r, Z[n][b][i - 1].i}));
                            if (iy + 1 < L) q = civ_add(q, civ_mul(qv[i], {Z[n][b][i + 1].r, Z[n][b][i + 1].i}));
                            Az[n][b][i] = q; double u2 = up_add(up_mul(uc.r.hi, uc.r.hi), up_mul(uc.i.hi, uc.i.hi));
                            if (ix == 0 || ix == L - 1) sp2 = up_add(sp2, up_mul(0.0625 * yo * yo, u2));
                            if (iy == 0 || iy == L - 1) sp2 = up_add(sp2, up_mul(0.0625 * xo * xo, u2));
                        }
                    }
                    double s2 = sp2; for (int i = 0; i < N; ++i) { double ar = iv_abs_hi(Az[n][b][i].r), ai = iv_abs_hi(Az[n][b][i].i); s2 = up_add(s2, up_add(up_mul(ar, ar), up_mul(ai, ai))); }
                    Az_n[n] = std::max(Az_n[n], up_add(up_sqrt(s2), err_ApZ[p][n]));
                }
                Wpz_hi = up_add(Wpz_hi, up_mul(umax[p], up_mul(umax[n], Az_n[n])));
            }
            for (int m = 0; m < 4; ++m) if (umax[m] != 0.0) for (int n = m; n < 4; ++n) if (umax[n] != 0.0) {
                double up3 = up_mul(umax[p], up_mul(umax[m], umax[n])), mult = (m == n) ? 1.0 : 2.0; CIv M3[2][2];
                for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b) {
                    CIv s1(0, 0), s2(0, 0);
                    for (int i = 0; i < N; ++i) {
                        s1 = civ_add(s1, civ_mul({Z[m][a][i].r, -Z[m][a][i].i}, Az[n][b][i]));
                        if (m != n) s2 = civ_add(s2, civ_mul({Z[n][a][i].r, -Z[n][a][i].i}, Az[m][b][i]));
                    }
                    M3[a][b] = (m == n) ? s1 : CIv(iv_mul(Iv(0.5), iv_add(s1.r, s2.r)), iv_mul(Iv(0.5), iv_add(s1.i, s2.i)));
                }
                Iv ax, ay, az, sc; to_pauli(M3[0][0], M3[0][1], M3[1][0], M3[1][1], ax, ay, az, sc);
                double trl = up_sqrt(up_add(up_add(up_mul(iv_abs_hi(ax), iv_abs_hi(ax)), up_mul(iv_abs_hi(ay), iv_abs_hi(ay))), up_mul(iv_abs_hi(az), iv_abs_hi(az))));
                double e3 = up_add(up_mul(err_Z[m], Az_n[n]), up_mul(std::max(nrm_Z[m][0], nrm_Z[m][1]), err_ApZ[p][n]));
                if (m != n) e3 = up_add(e3, up_add(up_mul(err_Z[n], Az_n[m]), up_mul(std::max(nrm_Z[n][0], nrm_Z[n][1]), err_ApZ[p][m])));
                eps_t3 = up_add(eps_t3, up_mul(up_mul(mult, up3), up_add(trl, e3)));
            }
        }
        double eps_zsh3 = up_mul(z_shift_max, up_mul(Z_l2, Z_l2));
        double g_perp = dn_mul(dn_sub(1.0, theta_W), g3_mid);
        double quartic = up_div(up_mul(Wpz_hi, Wpz_hi), g_perp);
        double eps_cubic = up_add(up_add(r3_tot, up_add(eps_WT2, eps_W1R3)), up_add(up_add(eps_t3, eps_zsh3), up_add(up_mul(r2_z_hi, r2_z_hi), quartic)));
        double margin = dn_sub(dn_sub(min_lin, sum_L), up_add(eps_lin, up_add(eps_quad, eps_cubic)));
        if (!(margin > 0.0)) return false;
        double M_S = up_add(1.0, up_div(up_mul(Wz_full, Wz_full), dn_mul(dn_sub(1.0, theta_W), g_perp)));
        gap_lo_out = dn_div(dn_mul(2.0, margin), M_S);
        return (gap_lo_out > 0.0);
    };


    auto run_si_2 = [&](std::vector<Cpx> v[2]) -> bool {
        fesetround(FE_TONEAREST);
        double sigma = -t_ub_mid - 0.15;
        std::vector<double> Dd(N, 0.0); std::vector<Cpx> Lm_d((size_t)N * L, Cpx(0, 0));
        for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
            int i = ix * L + iy; Dd[i] = diagm[i] - sigma;
            if (ix + 1 < L) Lm_d[(size_t)i * L + (L - 1)] = thm[i].conj();
            if (iy + 1 < L) Lm_d[(size_t)i * L + 0] = tvm[i].conj();
        }
        for (int j = 0; j < N; ++j) {
            double dj = Dd[j];
            for (int k = std::max(0, j - L); k < j; ++k) dj -= Dd[k] * Lm_d[(size_t)k * L + (j - k - 1)].norm2();
            if (!(dj > 1e-14)) { fesetround(FE_UPWARD); return false; }
            Dd[j] = dj; double inv = 1.0 / dj;
            for (int i = j + 1; i <= std::min(N - 1, j + L); ++i) {
                Cpx sm = Lm_d[(size_t)j * L + (i - j - 1)];
                for (int k = std::max(0, i - L); k < j; ++k)
                    sm = sm - Lm_d[(size_t)k * L + (i - k - 1)] * Lm_d[(size_t)k * L + (j - k - 1)].conj() * Dd[k];
                Lm_d[(size_t)j * L + (i - j - 1)] = sm * inv;
            }
        }
        auto solve = [&](const std::vector<Cpx>& rhs, std::vector<Cpx>& out) {
            out = rhs;
            for (int j = 0; j < N; ++j) for (int i = j + 1; i <= std::min(N - 1, j + L); ++i)
                out[i] = out[i] - Lm_d[(size_t)j * L + (i - j - 1)] * out[j];
            for (int j = 0; j < N; ++j) out[j] = out[j] * (1.0 / Dd[j]);
            for (int j = N - 1; j >= 0; --j) {
                Cpx sm = out[j];
                for (int i = j + 1; i <= std::min(N - 1, j + L); ++i) sm = sm - Lm_d[(size_t)j * L + (i - j - 1)].conj() * out[i];
                out[j] = sm;
            }
        };
        int m = std::min(N, 26);
        std::vector<std::vector<Cpx>> Q(m, std::vector<Cpx>(N)); std::vector<double> al(m, 0), be(m, 0);
        double n2 = 0; for (int i = 0; i < N; ++i) { Q[0][i] = Cpx(1.0 / (1 + 0.07 * ((i * 37) % 19)), 0.13 / (1 + 0.11 * ((i * 53) % 23))); n2 += Q[0][i].norm2(); }
        double invn = 1.0 / std::sqrt(n2); for (int i = 0; i < N; ++i) Q[0][i] = Q[0][i] * invn;
        std::vector<Cpx> w(N); int am = m;
        for (int j = 0; j < m; ++j) {
            solve(Q[j], w);
            double a = 0; for (int i = 0; i < N; ++i) a += (Q[j][i].conj() * w[i]).r; al[j] = a;
            if (j + 1 == m) break;
            for (int i = 0; i < N; ++i) { w[i] = w[i] - Q[j][i] * a; if (j > 0) w[i] = w[i] - Q[j - 1][i] * be[j - 1]; }
            for (int p = 0; p < 2; ++p) for (int k = 0; k <= j; ++k) {
                Cpx d(0, 0); for (int i = 0; i < N; ++i) d = d + Q[k][i].conj() * w[i];
                for (int i = 0; i < N; ++i) w[i] = w[i] - Q[k][i] * d;
            }
            double b2 = 0; for (int i = 0; i < N; ++i) b2 += w[i].norm2();
            double b = std::sqrt(b2); if (b < 1e-13) { am = j + 1; break; } be[j] = b;
            double ib = 1.0 / b; for (int i = 0; i < N; ++i) Q[j + 1][i] = w[i] * ib;
        }
        std::vector<double> d(al.begin(), al.begin() + am), e(be.begin(), be.begin() + am), V;
        tridiag_ql(am, d, e, V);
        std::vector<int> ord(am); for (int i = 0; i < am; ++i) ord[i] = i;
        std::sort(ord.begin(), ord.end(), [&](int a, int b) { return d[a] > d[b]; });
        if (am < 2) { fesetround(FE_UPWARD); return false; }
        for (int a = 0; a < 2; ++a) { v[a].assign(N, Cpx(0, 0)); for (int j = 0; j < am; ++j) for (int i = 0; i < N; ++i) v[a][i] = v[a][i] + Q[j][i] * V[(size_t)j * am + ord[a]]; }
        double vn = 0; for (int i = 0; i < N; ++i) vn += v[0][i].norm2(); vn = 1.0 / std::sqrt(vn); for (int i = 0; i < N; ++i) v[0][i] = v[0][i] * vn;
        Cpx ov(0, 0); for (int i = 0; i < N; ++i) ov = ov + v[0][i].conj() * v[1][i]; for (int i = 0; i < N; ++i) v[1][i] = v[1][i] - v[0][i] * ov;
        vn = 0; for (int i = 0; i < N; ++i) vn += v[1][i].norm2(); vn = 1.0 / std::sqrt(vn); for (int i = 0; i < N; ++i) v[1][i] = v[1][i] * vn;
        fesetround(FE_UPWARD);
        return true;
    };
    {
        std::vector<Cpx> v[2];
        if (run_si_2(v)) {
            double eps_G, eps_V, eps_R1, eps_R2, E_mid, g3_mid, RV; CIv H00, H11, H01; std::vector<CIv> Hv[2];
            if (eval_basis(v, eps_G, eps_V, eps_R1, eps_R2, E_mid, g3_mid, RV, H00, H11, H01, Hv) &&
                verify_with_basis(v, eps_V, eps_R1, eps_R2, E_mid, g3_mid, RV, H00, H11, H01)) return true;
        }
    }
    for (int max_lan : {45, 120}) { /* fallback */
        std::vector<Cpx> v[2]; run_lan(max_lan, v);
        double eps_G, eps_V, eps_R1, eps_R2, E_mid, g3_mid, RV; CIv H00, H11, H01; std::vector<CIv> Hv[2];
        if (!eval_basis(v, eps_G, eps_V, eps_R1, eps_R2, E_mid, g3_mid, RV, H00, H11, H01, Hv)) continue;
        if (verify_with_basis(v, eps_V, eps_R1, eps_R2, E_mid, g3_mid, RV, H00, H11, H01)) return true;
    }
    return false;
}

static bool verify_benchmark_point() {
    Iv h_iv = iv_div(Iv(3.0), Iv(10.0)), h2_iv = iv_sqr(h_iv), B_iv = iv_mul(Iv(0.5), IV_PI);
    const int M = 12, N = M * M;
    auto build_q = [&](int q, double Lam, bool pen, SparseH& S) {
        S.N = N; S.row_ptr.assign(N + 1, 0); S.col_idx.clear(); S.val.clear(); S.mid.clear();
        double mu_O_lo = dn_sub(dn_mul(h2_iv.lo, (M + 0.5) * (M + 0.5) + 0.25), 2.0);
        double inv_g = pen ? up_div(1.0, dn_sub(mu_O_lo, Lam)) : 0.0;
        std::vector<std::vector<std::pair<int, CIv>>> rows(N);
        for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
            int i = a * M + b, x2 = 2 * a + 1, y2 = 2 * b + 1; double x = a + 0.5, y = b + 0.5;
            Iv dg = iv_sub(iv_mul(h2_iv, iv_add(iv_sqr(Iv(x)), iv_sqr(Iv(y)))), Iv(Lam));
            if (pen) { int ext = (a == M - 1 ? 1 : 0) + (b == M - 1 ? 1 : 0); if (ext > 0) dg = iv_sub(dg, Iv(up_mul(0.25 * ext, inv_g))); }
            rows[i].push_back({i, {dg, Iv(0)}});
            struct Nb { int nx2, ny2; double pc; };
            Nb nbs[4] = {{x2 + 2, y2, 0.5 * y}, {x2 - 2, y2, -0.5 * y}, {x2, y2 + 2, -0.5 * x}, {x2, y2 - 2, 0.5 * x}};
            for (auto& nb : nbs) {
                int na, nb2, r; mapQ1(nb.nx2, nb.ny2, na, nb2, r);
                if (na < M && nb2 < M) { Iv s, c; iv_sincos(iv_mul(Iv(nb.pc), B_iv), s, c); rows[na * M + nb2].push_back({i, mul_omega_r({iv_mul(Iv(-0.5), c), iv_mul(Iv(-0.5), s)}, r, q)}); }
            }
        }
        for (int i = 0; i < N; ++i) {
            std::sort(rows[i].begin(), rows[i].end(), [](auto& a, auto& b) { return a.first < b.first; });
            S.row_ptr[i] = (int)S.col_idx.size();
            for (auto& pr : rows[i]) {
                if ((int)S.col_idx.size() > S.row_ptr[i] && S.col_idx.back() == pr.first) {
                    S.val.back() = civ_add(S.val.back(), pr.second);
                    S.mid.back() = {0.5 * (S.val.back().r.lo + S.val.back().r.hi), 0.5 * (S.val.back().i.lo + S.val.back().i.hi)};
                } else { S.col_idx.push_back(pr.first); S.val.push_back(pr.second); S.mid.push_back({0.5 * (pr.second.r.lo + pr.second.r.hi), 0.5 * (pr.second.i.lo + pr.second.i.hi)}); }
            }
        }
        S.row_ptr[N] = (int)S.col_idx.size();
    };
    double E_lo[4], E_hi[4], l1[4], l2[4]; std::vector<Cpx> vecs[4]; SparseH Hq[4];
    for (int q = 0; q < 4; ++q) { build_q(q, 0.0, false, Hq[q]); untrusted_lowest2(Hq[q], l1[q], l2[q], vecs[q], 100); }
    double lam_fl = 0.5 * (l1[1] + std::min({l2[0], l2[1], l1[2], l1[3]}));
    for (int q = 0; q < 4; ++q) {
        Iv n2(0), rq(0); std::vector<CIv> Hv(N);
        for (int i = 0; i < N; ++i) {
            n2 = iv_add(n2, iv_add(iv_sqr(Iv(vecs[q][i].r)), iv_sqr(Iv(vecs[q][i].i))));
            CIv acc(0, 0); for (int p = Hq[q].row_ptr[i]; p < Hq[q].row_ptr[i + 1]; ++p) acc = civ_add(acc, civ_mul(Hq[q].val[p], {vecs[q][Hq[q].col_idx[p]].r, vecs[q][Hq[q].col_idx[p]].i}));
            Hv[i] = acc; rq = iv_add(rq, civ_mul({vecs[q][i].r, -vecs[q][i].i}, acc).r);
        }
        Iv Et = iv_div(rq, n2); double Em = 0.5 * (Et.lo + Et.hi), r2 = 0.0;
        for (int i = 0; i < N; ++i) { CIv df = civ_sub(Hv[i], {iv_mul(Iv(Em), Iv(vecs[q][i].r)), iv_mul(Iv(Em), Iv(vecs[q][i].i))}); double ar = iv_abs_hi(df.r), ai = iv_abs_hi(df.i); r2 = up_add(r2, up_add(up_mul(ar, ar), up_mul(ai, ai))); }
        for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) { int ext = (a == M - 1 ? 1 : 0) + (b == M - 1 ? 1 : 0); if (ext > 0) { int i = a * M + b; r2 = up_add(r2, up_mul(0.25 * ext, up_add(up_mul(vecs[q][i].r, vecs[q][i].r), up_mul(vecs[q][i].i, vecs[q][i].i)))); } }
        double res = up_sqrt(up_div(r2, n2.lo)); E_hi[q] = Et.hi; SparseH Bq; build_q(q, lam_fl, true, Bq);
        if (q < 2) { if (!certify_spd_congruence(Bq, 2.0 * (lam_fl - Em) + 0.5, vecs[q])) return false; double gp = dn_sub(lam_fl, Et.hi); if (!(gp > 2.0 * res)) return false; E_lo[q] = dn_sub(Et.lo, up_div(up_mul(res, res), gp)); }
        else { if (!certify_spd_congruence(Bq, 0.0, {})) return false; E_lo[q] = lam_fl; }
    }
    if (!(E_hi[0] < E_lo[1] && E_hi[1] < lam_fl)) return false;
    double gl = dn_sub(E_lo[1], E_hi[0]), gh = up_sub(E_hi[1], E_lo[0]);
    bool ok = (gl > 0.09765253 && gh < 0.09765256);
    fesetround(FE_DOWNWARD); printf("[BENCHMARK PASS=%d] h=3/10, B=pi/2, k=(1/2,1/2): E2-E1 in [%.12f, ", ok ? 1 : 0, gl);
    fesetround(FE_UPWARD); printf("%.12f] (subset of (0.09765253, 0.09765256))\n", gh); fflush(stdout);
    return ok;
}

struct LeafJob {
    uint8_t tag, M, flags;
    int32_t drop_idx;
    double val;
    BoxK bx;
};

static void must_read(void* dst, size_t sz, size_t n, FILE* f, const char* msg) {
    if (fread(dst, sz, n, f) != n) { fprintf(stderr, "FATAL: truncated certificate (%s)\n", msg); exit(1); }
}

int main(int argc, char** argv) {
    if (argc < 2) { fprintf(stderr, "Usage: %s <cert_dir> [threads]\n", argv[0]); return 1; }
    std::string dir = argv[1];
    int threads = (argc > 2) ? atoi(argv[2]) : 4;
    omp_set_num_threads(threads);
    auto t0 = std::chrono::steady_clock::now();
    verify_rounding_mode();
    { // Quick 2x2 self-test of Rump-Weyl-Sylvester inertia check (1 neg, 1 pos -> max_neg=1 passes, max_neg=0 fails!)
      std::vector<Iv> Dt = {Iv(-1.0), Iv(2.0)}; std::vector<CIv> Lt(2, CIv(0,0)); Lt[0]=CIv(0.1,0.0);
      int ng = 0; if (!certify_banded_ldl_rump_inertia(2, 1, Dt, Lt, 1, ng, 1e-9) || ng != 1) { fprintf(stderr, "FATAL: Rump self-test 1 FAILED!\n"); return 2; }
      if (certify_banded_ldl_rump_inertia(2, 1, Dt, Lt, 0, ng, 1e-9)) { fprintf(stderr, "FATAL: Rump self-test 2 FAILED!\n"); return 2; }
      printf("[SELFTEST PASS=1] FE_UPWARD + iv_sincos + Rump-Weyl-Sylvester 2x2 inertia verified\n");
    }
    if (!verify_benchmark_point()) { fprintf(stderr, "FATAL: Benchmark verification failed!\n"); return 1; }

    // ---- Load & verify Stage 1 slices (PC91) ----
    FILE* f1 = fopen((dir + "/stage1_slices.bin").c_str(), "rb");
    if (!f1) { fprintf(stderr, "FATAL: cannot open stage1_slices.bin\n"); return 1; }
    uint32_t magic1 = 0, nsl = 0; double h_min, h_max, p0_min, p0_max;
    must_read(&magic1, 4, 1, f1, "magic1");
    if (magic1 != 0x50433931) { fprintf(stderr, "FATAL: bad stage1 magic\n"); return 1; }
    must_read(&h_min, 8, 1, f1, "h_min"); must_read(&h_max, 8, 1, f1, "h_max");
    must_read(&p0_min, 8, 1, f1, "p0_min"); must_read(&p0_max, 8, 1, f1, "p0_max");
    must_read(&nsl, 4, 1, f1, "nsl");
    if (!(h_min > 0.0 && h_max > h_min && p0_min <= dn_mul(h_min, h_min) && p0_max >= up_mul(h_max, h_max))) {
        fprintf(stderr, "FATAL: invalid stage1 domain bounds\n"); return 1;
    }
    std::vector<ConeSlice> raw(nsl);
    for (uint32_t i = 0; i < nsl; ++i) {
        ConeSlice& sl = raw[i];
        must_read(&sl.kind, 1, 1, f1, "kind"); must_read(&sl.M, 1, 1, f1, "M");
        must_read(&sl.Ph, 1, 1, f1, "Ph"); must_read(&sl.Pd, 1, 1, f1, "Pd");
        must_read(&sl.ha, 8, 1, f1, "ha"); must_read(&sl.hb, 8, 1, f1, "hb");
        must_read(&sl.p0a, 8, 1, f1, "p0a"); must_read(&sl.p0b, 8, 1, f1, "p0b");
        must_read(&sl.d_lo, 8, 1, f1, "d_lo"); must_read(&sl.d_hi, 8, 1, f1, "d_hi");
        must_read(&sl.rk, 8, 1, f1, "rk"); must_read(&sl.v_lo, 8, 1, f1, "v_lo");
        must_read(&sl.b_lo, 8, 1, f1, "b_lo"); must_read(&sl.gamma3_lo, 8, 1, f1, "g3");
        must_read(&sl.c_cone_lo, 8, 1, f1, "cc");
    }
    if (fgetc(f1) != EOF) { fprintf(stderr, "FATAL: trailing bytes in stage1_slices.bin\n"); return 1; }
    fclose(f1);

    std::vector<ConeSlice> verified(nsl);
    std::atomic<int> s1_bad(0);
    #pragma omp parallel
    {
        fesetround(FE_UPWARD);
        #pragma omp for schedule(dynamic, 1)
        for (uint32_t i = 0; i < nsl; ++i) {
            bool ok = false;
            if (raw[i].kind == 0) ok = verify_slice_cubic(raw[i], verified[i]);
            else if (raw[i].kind == 1) ok = verify_slice_taylor(raw[i], verified[i]);
            else if (raw[i].kind == 2) ok = verify_slice_shifted_c4(raw[i], verified[i]);
            if (!ok) {
                s1_bad.fetch_add(1);
                fprintf(stderr, "FATAL: Stage 1 slice %u (kind=%u h=[%.5f,%.5f] d=[%.3f,%.3f]) FAILED!\n",
                        i, raw[i].kind, raw[i].ha, raw[i].hb, raw[i].d_lo, raw[i].d_hi);
            }
        }
    }
    if (s1_bad.load() > 0) return 1;

    std::vector<ConeSlice> slices, slices2;
    int n_taylor = 0, n_cubic = 0;
    double min_v = 1e99, min_b = 1e99, min_g3 = 1e99, min_cc = 1e99, min_rk = 1e99, min_rB = 1e99;
    for (const auto& s : verified) {
        if (s.kind == 2) { slices2.push_back(s); }
        else {
            slices.push_back(s);
            if (s.kind == 1) ++n_taylor; else ++n_cubic;
            min_v = std::min(min_v, s.v_lo); min_b = std::min(min_b, s.b_lo);
            min_g3 = std::min(min_g3, s.gamma3_lo); min_cc = std::min(min_cc, s.c_cone_lo);
            min_rk = std::min(min_rk, s.rk); min_rB = std::min(min_rB, s.d_hi);
        }
    }
    std::sort(slices.begin(), slices.end(), [](const ConeSlice& a, const ConeSlice& b) { return a.ha < b.ha; });
    if (slices.empty() || slices.front().ha > h_min || slices.back().hb < h_max ||
        slices.front().p0a > p0_min || slices.back().p0b < p0_max) {
        fprintf(stderr, "FATAL: Stage 1 endpoint coverage gap!\n"); return 1;
    }
    for (size_t i = 0; i + 1 < slices.size(); ++i) {
        if (slices[i].hb < slices[i + 1].ha || slices[i].p0b < slices[i + 1].p0a) {
            fprintf(stderr, "FATAL: Stage 1 internal gap between slices %zu and %zu!\n", i, i + 1); return 1;
        }
    }
    auto t1 = std::chrono::steady_clock::now();
    {
        fesetround(FE_TONEAREST);
        printf("[STAGE 1 VERIFIED] %zu cone slices (%d Taylor, %d Cubic) + %zu shifted C4 slices in %.2fs!\n",
               slices.size(), n_taylor, n_cubic, slices2.size(), std::chrono::duration<double>(t1 - t0).count());
        fesetround(FE_DOWNWARD);
        printf("  v_lo >= %.6e, b_lo >= %.6e, gamma3_lo >= %.6e, c_cone >= %.6e\n", min_v, min_b, min_g3, min_cc);
        double v15=1e99, b15=1e99, g15=1e99;
        for (const auto& sc : slices) if (sc.hb > 0.20) { v15=std::min(v15,sc.v_lo); b15=std::min(b15,sc.b_lo); g15=std::min(g15,sc.gamma3_lo); }
        printf("  min rk = %.4e, min rB = %.4e (strict h & p0 contiguity verified!)\n", min_rk, min_rB);
        if (h_max >= 0.20 && h_min <= 0.20)
            printf("  On [1/5, 4]: v_lo >= %.6e, b_lo >= %.6e, gamma3_lo >= %.6e\n", v15, b15, g15);
        fflush(stdout); fesetround(FE_UPWARD);
    }

    // Explicit non-vacuous interval coverage check (kind=0,1 and union with kind=2)
    auto inside_cone_K = [&](const BoxK& bx) -> bool {
        if (!(bx.k1b <= 0.0 && bx.k2b <= 0.0 && bx.da >= 0.0)) return false;
        double km = std::max(std::abs(bx.k1a), std::abs(bx.k2a));
        double cov = bx.p0a;
        auto it = std::lower_bound(slices.begin(), slices.end(), bx.p0a, [](const ConeSlice& s, double val) { return s.p0b < val; });
        while (it != slices.end() && it->p0a <= cov && cov < bx.p0b) {
            if (it->p0b > cov) { if (km > it->rk || bx.db > it->d_hi) break; cov = it->p0b; }
            ++it;
        }
        if (cov >= bx.p0b) return true;
        if (slices2.empty()) return false;
        double cov_p = bx.p0a;
        auto it2 = std::lower_bound(slices.begin(), slices.end(), bx.p0a, [](const ConeSlice& s, double val) { return s.p0b < val; });
        while (it2 != slices.end() && it2->p0a <= cov_p && cov_p < bx.p0b) {
            if (it2->p0b > cov_p) {
                std::vector<std::pair<double, double>> dsegs;
                if (km <= it2->rk) dsegs.push_back({it2->d_lo, it2->d_hi});
                for (const auto& s2 : slices2)
                    if (s2.p0a <= it2->p0a && s2.p0b >= it2->p0b && km <= s2.rk) dsegs.push_back({s2.d_lo, s2.d_hi});
                std::sort(dsegs.begin(), dsegs.end());
                double cov_d = bx.da;
                for (auto& seg : dsegs) if (seg.first <= cov_d && seg.second > cov_d) cov_d = seg.second;
                if (cov_d < bx.db) return false;
                cov_p = it2->p0b;
            }
            ++it2;
        }
        return (cov_p >= bx.p0b);
    };

    // ---- Load & verify Stage 2 partition tree (PC92) ----
    FILE* f2 = fopen((dir + "/stage2_tree.bin").c_str(), "rb");
    if (!f2) { fprintf(stderr, "FATAL: cannot open stage2_tree.bin\n"); return 1; }
    uint32_t magic2 = 0, np = 0, nd = 0, nk = 0; double h2_min, h2_max;
    must_read(&magic2, 4, 1, f2, "magic2");
    if (magic2 != 0x50433932) { fprintf(stderr, "FATAL: bad stage2 magic\n"); return 1; }
    must_read(&h2_min, 8, 1, f2, "h2_min"); must_read(&h2_max, 8, 1, f2, "h2_max");
    if (h2_min != h_min || h2_max != h_max) { fprintf(stderr, "FATAL: stage1/stage2 domain mismatch!\n"); return 1; }
    must_read(&np, 4, 1, f2, "np"); std::vector<double> p0g(np); must_read(p0g.data(), 8, np, f2, "p0g");
    must_read(&nd, 4, 1, f2, "nd"); std::vector<double> dc(nd); must_read(dc.data(), 8, nd, f2, "dc");
    must_read(&nk, 4, 1, f2, "nk"); std::vector<double> kc(nk); must_read(kc.data(), 8, nk, f2, "kc");
    if (np < 2 || nd < 2 || nk < 2 || p0g.front() > p0_min || p0g.back() < p0_max ||
        dc.front() > 0.0 || dc.back() < PI_HI || kc.front() > -0.5 || kc.back() < 0.0) {
        fprintf(stderr, "FATAL: Stage 2 root grid does not cover full domain!\n"); return 1;
    }
    for (uint32_t i = 0; i + 1 < np; ++i) if (!(p0g[i] < p0g[i + 1])) { fprintf(stderr, "FATAL: p0 grid not monotone\n"); return 1; }
    for (uint32_t i = 0; i + 1 < nd; ++i) if (!(dc[i] < dc[i + 1])) { fprintf(stderr, "FATAL: d grid not monotone\n"); return 1; }
    for (uint32_t i = 0; i + 1 < nk; ++i) if (!(kc[i] < kc[i + 1])) { fprintf(stderr, "FATAL: k grid not monotone\n"); return 1; }

    long long cnt_prune = 0, cnt_skip = 0, cnt_aff = 0, cnt_s2 = 0;
    int max_depth = 0;
    std::vector<LeafJob> jobs;
    std::function<void(const BoxK&, int)> parse_tree = [&](const BoxK& bx, int dep) {
        max_depth = std::max(max_depth, dep);
        uint8_t tag = 0; must_read(&tag, 1, 1, f2, "tag");
        if (tag & 0x10) {
            uint8_t ax = tag & 0x0F; BoxK b1 = bx, b2 = bx;
            if (ax == 0) { double m = 0.5 * (bx.p0a + bx.p0b); b1.p0b = m; b2.p0a = m; }
            else if (ax == 1) { double m = 0.5 * (bx.k1a + bx.k1b); b1.k1b = m; b2.k1a = m; }
            else if (ax == 2) { double m = 0.5 * (bx.k2a + bx.k2b); b1.k2b = m; b2.k2a = m; }
            else if (ax == 3) { double m = 0.5 * (bx.da + bx.db); b1.db = m; b2.da = m; }
            else { fprintf(stderr, "FATAL: invalid split axis %u\n", ax); exit(1); }
            parse_tree(b1, dep + 1); parse_tree(b2, dep + 1);
        } else if (tag == 0) {
            if (!(bx.k2a > bx.k1b)) { fprintf(stderr, "FATAL: invalid prune leaf!\n"); exit(1); }
            ++cnt_prune;
        } else if (tag == 1) {
            if (!inside_cone_K(bx)) { fprintf(stderr, "FATAL: invalid cone-skip leaf!\n"); exit(1); }
            ++cnt_skip;
        } else if (tag == 2) {
            LeafJob jb; jb.tag = 2; jb.bx = bx;
            must_read(&jb.M, 1, 1, f2, "aff.M"); must_read(&jb.flags, 1, 1, f2, "aff.flags");
            must_read(&jb.drop_idx, 4, 1, f2, "aff.drop"); must_read(&jb.val, 8, 1, f2, "aff.g");
            jobs.push_back(jb); ++cnt_aff;
        } else if (tag == 3) {
            LeafJob jb; jb.tag = 3; jb.bx = bx; jb.flags = 0; jb.drop_idx = -1;
            must_read(&jb.M, 1, 1, f2, "s2.M"); must_read(&jb.val, 8, 1, f2, "s2.lam3");
            jobs.push_back(jb); ++cnt_s2;
        } else {
            fprintf(stderr, "FATAL: invalid tree tag 0x%02x\n", tag); exit(1);
        }
    };
    for (uint32_t ip = 0; ip + 1 < np; ++ip)
        for (uint32_t id = 0; id + 1 < nd; ++id)
            for (uint32_t i1 = 0; i1 + 1 < nk; ++i1)
                for (uint32_t i2 = 0; i2 + 1 < nk; ++i2)
                    parse_tree({p0g[ip], p0g[ip + 1], kc[i1], kc[i1 + 1], kc[i2], kc[i2 + 1], dc[id], dc[id + 1]}, 0);
    if (fgetc(f2) != EOF) { fprintf(stderr, "FATAL: trailing bytes in stage2_tree.bin!\n"); return 1; }
    fclose(f2);

    std::atomic<long long> fail(0); std::atomic<double> t_aff(0), t_s2(0);
    double min_rat_all = 1e99, min_rat_ge1_6 = 1e99, min_rat_ge1_5 = 1e99, min_rat_ge1 = 1e99;
    double p0_1_5 = dn_div(1.0, 25.0), p0_1_6 = dn_div(1.0, 36.0);
    #pragma omp parallel reduction(min:min_rat_all, min_rat_ge1_6, min_rat_ge1_5, min_rat_ge1)
    {
        fesetround(FE_UPWARD);
        #pragma omp for schedule(dynamic, 8)
        for (size_t i = 0; i < jobs.size(); ++i) {
            const LeafJob& jb = jobs[i];
            double gap_lo = 0.0; bool ok = false;
            auto tl0 = std::chrono::steady_clock::now();
            if (jb.tag == 2) {
                ok = verify_box_affine(boxk_to_boxp(jb.bx), jb.M, (jb.flags & 1) != 0, jb.drop_idx, jb.val);
                gap_lo = jb.val;
            } else {
                ok = verify_2dschur(jb.bx, jb.M, jb.val, gap_lo);
            }
            double dtl = std::chrono::duration<double>(std::chrono::steady_clock::now() - tl0).count();
            if (jb.tag == 2) t_aff.fetch_add(dtl); else t_s2.fetch_add(dtl);
            if (!ok) {
                fail.fetch_add(1);
                fprintf(stderr, "FATAL: leaf %zu (tag=%u M=%u) FAILED!\n", i, jb.tag, jb.M);
            } else {
                double cos_ub = std::min(1.0, up_mul(0.5, jb.bx.db));
                if (cos_ub > 0.0) {
                    double rat = dn_div(gap_lo, cos_ub);
                    if (rat < min_rat_all) min_rat_all = rat;
                    if (jb.bx.p0b > p0_1_6 && rat < min_rat_ge1_6) min_rat_ge1_6 = rat;
                    if (jb.bx.p0b > p0_1_5 && rat < min_rat_ge1_5) min_rat_ge1_5 = rat;
                    if (jb.bx.p0b > 1.0 && rat < min_rat_ge1) min_rat_ge1 = rat;
                }
            }
        }
    }
    for (const auto& s : slices) {
        double rat = dn_mul(2.0, dn_mul(s.c_cone_lo, s.b_lo));
        min_rat_all = std::min(min_rat_all, rat);
        if (s.p0b > p0_1_6) min_rat_ge1_6 = std::min(min_rat_ge1_6, rat);
        if (s.p0b > p0_1_5) min_rat_ge1_5 = std::min(min_rat_ge1_5, rat);
        if (s.p0b > 1.0) min_rat_ge1 = std::min(min_rat_ge1, rat);
    }
    for (const auto& s2 : slices2) {
        double cos_ub = std::min(1.0, up_mul(0.5, s2.d_hi));
        if (cos_ub > 0.0) {
            double rat = dn_div(s2.c_cone_lo, cos_ub);
            min_rat_all = std::min(min_rat_all, rat);
            if (s2.p0b > p0_1_6) min_rat_ge1_6 = std::min(min_rat_ge1_6, rat);
            if (s2.p0b > p0_1_5) min_rat_ge1_5 = std::min(min_rat_ge1_5, rat);
            if (s2.p0b > 1.0) min_rat_ge1 = std::min(min_rat_ge1, rat);
        }
    }
    if (fegetround() != FE_UPWARD) { fprintf(stderr, "FATAL: FE_UPWARD corrupted at exit!\n"); return 1; }
    auto t2 = std::chrono::steady_clock::now();
    {
        fesetround(FE_TONEAREST);
        printf("[STAGE 2 %s] time=%.2fs (total=%.2fs, threads=%d)\n",
               fail.load() == 0 ? "VERIFIED" : "FAILED",
               std::chrono::duration<double>(t2 - t1).count(),
               std::chrono::duration<double>(t2 - t0).count(), threads);
        printf("  Leaves verified (4D Affine):  %lld\n", cnt_aff);
        printf("  Leaves verified (2D Schur):   %lld\n", cnt_s2);
        printf("  Leaves skipped (inside cone): %lld\n", cnt_skip);
        printf("  Leaves pruned (outside fund): %lld\n", cnt_prune);
        printf("  CPU-time: aff=%.2fs (%.3fms/leaf), s2=%.2fs (%.3fms/leaf)\n", t_aff.load(), 1000*t_aff.load()/std::max(1LL,cnt_aff), t_s2.load(), 1000*t_s2.load()/std::max(1LL,cnt_s2));
        printf("  Failed leaves:                %lld\n", fail.load());
        printf("  Max subdivision depth:        %d\n", max_depth);
        fesetround(FE_DOWNWARD);
        printf("  Certified domain: h in [%.16g, %.16g], B in [0, pi], k in [0, 1)^2\n", h_min, h_max);
        printf("  Certified min (E2-E1)/cos(B/2) on [%.4f, %.4f]: %.6e\n", h_min, h_max, min_rat_all);
        if (h_max >= 1.0/6.0 && h_min <= 1.0/6.0)
            printf("  Certified min (E2-E1)/cos(B/2) on [1/6, %.4f]:    %.6e\n", h_max, min_rat_ge1_6);
        if (h_max >= 0.20 && h_min <= 0.20)
            printf("  Certified min (E2-E1)/cos(B/2) on [1/5, %.4f]:    %.6e\n", h_max, min_rat_ge1_5);
        if (h_max >= 1.0 && h_min <= 1.0)
            printf("  Certified min (E2-E1)/cos(B/2) on [1.0000, %.4f]: %.6e\n", h_max, min_rat_ge1);
        fesetround(FE_UPWARD);
    }
    return (fail.load() == 0) ? 0 : 1;
}
