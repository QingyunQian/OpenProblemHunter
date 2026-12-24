// Rigorous C++20 Directed-Rounding Computer-Assisted Proof for PC-90607 (Guo's Conjecture 1)
// v5: Order-P Taylor C4-Sector Weyl Cone + Exact 2D-Schur (Quadratic+Cubic Cancellation + Haynsworth
//     P_perp Positivity) + Exact 4D Affine Convexity + Complete Binary-Tree Certificate Export!
//
// Soundness fixes over v4 (#5854):
//   1. Strict Stage 1 contiguity asserted over BOTH h and p0 = h^2:
//      ha_0 <= h_min, hb_last >= h_max, p0a_0 <= p0_min, p0b_last >= p0_max,
//      and hb_i >= ha_{i+1} && p0b_i >= p0a_{i+1} for all i.
//   2. inside_cone_K(bx) tracks explicit interval coverage cov = bx.p0a, advancing
//      cov = max(cov, it->p0b) ONLY when it->p0a <= cov && it->p0b > cov && km <= it->rk && bx.db <= it->rB,
//      returning (cov >= bx.p0b) — eliminating any vacuous true return!
//   3. Exact 2D coverage check for shifted C4-sector slices (kind = 2) covering (p0, delta) rectangles.
//   4. Full binary-split-tree certificate export (certs/stage1_slices.bin + certs/stage2_tree.bin)
//      in (p0, k1, k2, delta) coordinates starting strictly from
//      [dn_mul(h_min,h_min), up_mul(h_max,h_max)] x [-0.5, 0.0]^2 x [0, PI_HI]
//      for independent replay by standalone verify_cert.cpp!
//
// Compile strictly with:
//   g++ -O2 -frounding-math -fno-fast-math -fopenmp -std=c++20 certify_cap_affine.cpp -o certify_cap_affine
// Usage:
//   ./certify_cap_affine [h_min] [h_max] [threads] [cert_dir]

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

// ===================== STRICT UPWARD-ROUNDING INTERVAL ARITHMETIC =====================
static inline double vbarrier(double x) {
    volatile double t = x;
    return t;
}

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
    Iv c(1.0);
    for (int k = 10; k >= 1; --k)
        c = iv_sub(Iv(1.0), iv_div(iv_mul(x2, c), Iv((double)(2 * k) * (2 * k - 1))));
    Iv s(1.0);
    for (int k = 10; k >= 1; --k)
        s = iv_sub(Iv(1.0), iv_div(iv_mul(x2, s), Iv((double)(2 * k + 1) * (2 * k))));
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
    Iv sr, cr;
    iv_sincos_small(r, sr, cr);
    int mod4 = (int)((q % 4 + 4) % 4);
    if (mod4 == 0) { s_out = sr; c_out = cr; }
    else if (mod4 == 1) { s_out = cr; c_out = iv_neg(sr); }
    else if (mod4 == 2) { s_out = iv_neg(sr); c_out = iv_neg(cr); }
    else { s_out = iv_neg(cr); c_out = sr; }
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
    Iv s, c;
    iv_sincos(Iv(0.25 * PI_LO, 0.25 * PI_HI), s, c);
    double sq2 = std::sqrt(0.5);
    if (!(s.lo <= sq2 && sq2 <= s.hi && c.lo <= sq2 && sq2 <= c.hi && s.hi - s.lo < 1e-13)) {
        fprintf(stderr, "FATAL: iv_sincos self-test FAILED!\n"); exit(2);
    }
}

// ===================== COMPLEX HELPERS & LINEAR ALGEBRA =====================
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
    return {iv_sub(iv_mul(a.r, b.r), iv_mul(a.i, b.i)),
            iv_add(iv_mul(a.r, b.i), iv_mul(a.i, b.r))};
}
static inline CIv civ_conj(CIv a) { return {a.r, iv_neg(a.i)}; }

struct SparseH {
    int N;
    std::vector<int> row_ptr, col_idx;
    std::vector<CIv> val;
    std::vector<Cpx> mid;
};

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
        double ljj = std::sqrt(diag);
        L[(size_t)j * N + j] = Cpx(ljj, 0.0);
        double inv_ljj = 1.0 / ljj;
        for (int i = j + 1; i < N; ++i) {
            Cpx s = B[(size_t)i * N + j];
            for (int k = 0; k < j; ++k) s = s - L[(size_t)i * N + k] * L[(size_t)j * N + k].conj();
            L[(size_t)i * N + j] = s * inv_ljj;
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

static bool certify_spd_congruence(const SparseH& S, double tau, const std::vector<Cpx>& v1, double& norm_ub_out) {
    int N = S.N;
    std::vector<Cpx> Bmid((size_t)N * N, Cpx(0, 0));
    for (int i = 0; i < N; ++i)
        for (int p = S.row_ptr[i]; p < S.row_ptr[i + 1]; ++p)
            Bmid[(size_t)i * N + S.col_idx[p]] = Bmid[(size_t)i * N + S.col_idx[p]] + S.mid[p];
    if (tau > 0.0 && !v1.empty()) {
        for (int i = 0; i < N; ++i) {
            Cpx vi = v1[i] * tau;
            for (int j = 0; j < N; ++j)
                Bmid[(size_t)i * N + j] = Bmid[(size_t)i * N + j] + vi * v1[j].conj();
        }
    }
    std::vector<Cpx> Z;
    if (!untrusted_chol_inv(N, Bmid, Z)) { norm_ub_out = 999.0; return false; }
    std::vector<CIv> u_row(N);
    if (tau > 0.0 && !v1.empty()) {
        for (int j = 0; j < N; ++j) {
            CIv acc(0.0, 0.0);
            for (int k = 0; k <= j; ++k)
                acc = civ_add(acc, civ_mul(CIv(v1[k].r, -v1[k].i), CIv(Z[(size_t)j * N + k].r, -Z[(size_t)j * N + k].i)));
            u_row[j] = {iv_mul(Iv(tau), acc.r), iv_mul(Iv(tau), acc.i)};
        }
    }
    std::vector<double> WT_rl((size_t)N * N), WT_rh((size_t)N * N), WT_il((size_t)N * N), WT_ih((size_t)N * N);
    for (int k = 0; k < N; ++k) {
        int p0 = S.row_ptr[k], p1 = S.row_ptr[k + 1];
        CIv vk(v1.empty() ? 0.0 : v1[k].r, v1.empty() ? 0.0 : v1[k].i);
        for (int j = 0; j < N; ++j) {
            CIv acc(0.0, 0.0);
            for (int p = p0; p < p1; ++p) {
                int c = S.col_idx[p];
                if (c <= j)
                    acc = civ_add(acc, civ_mul(S.val[p], CIv(Z[(size_t)j * N + c].r, -Z[(size_t)j * N + c].i)));
            }
            if (tau > 0.0 && !v1.empty()) acc = civ_add(acc, civ_mul(vk, u_row[j]));
            WT_rl[(size_t)j * N + k] = acc.r.lo; WT_rh[(size_t)j * N + k] = acc.r.hi;
            WT_il[(size_t)j * N + k] = acc.i.lo; WT_ih[(size_t)j * N + k] = acc.i.hi;
        }
    }
    double max_row_sum = 0.0;
    for (int i = 0; i < N; ++i) {
        double row_sum = 0.0;
        const Cpx* Zi = &Z[(size_t)i * N];
        for (int j = 0; j < N; ++j) {
            double re_hi = (i == j) ? 1.0 : 0.0, re_nlo = (i == j) ? -1.0 : 0.0;
            double im_hi = 0.0, im_nlo = 0.0;
            const double* wrl = &WT_rl[(size_t)j * N], *wrh = &WT_rh[(size_t)j * N];
            const double* wil = &WT_il[(size_t)j * N], *wih = &WT_ih[(size_t)j * N];
            for (int k = 0; k <= i; ++k) {
                double zr = Zi[k].r, zi = Zi[k].i;
                double a = -zr, b = zi, c = -zr, d = -zi;
                re_hi  += ((a >= 0.0) ? (a * wrh[k]) : (a * wrl[k])) + ((b >= 0.0) ? (b * wih[k]) : (b * wil[k]));
                re_nlo += ((a >= 0.0) ? ((-a) * wrl[k]) : ((-a) * wrh[k])) + ((b >= 0.0) ? ((-b) * wil[k]) : ((-b) * wih[k]));
                im_hi  += ((c >= 0.0) ? (c * wih[k]) : (c * wil[k])) + ((d >= 0.0) ? (d * wrh[k]) : (d * wrl[k]));
                im_nlo += ((c >= 0.0) ? ((-c) * wil[k]) : ((-c) * wih[k])) + ((d >= 0.0) ? ((-d) * wrl[k]) : ((-d) * wrh[k]));
            }
            double abs_re = std::max(re_hi, re_nlo), abs_im = std::max(im_hi, im_nlo);
            row_sum += std::sqrt(abs_re * abs_re + abs_im * abs_im);
            if (row_sum >= 1.0) { norm_ub_out = row_sum; return false; }
        }
        if (row_sum > max_row_sum) max_row_sum = row_sum;
    }
    norm_ub_out = max_row_sum;
    return (max_row_sum < 1.0);
}

static void tridiag_ql(int K, std::vector<double>& d, std::vector<double>& e, std::vector<double>& Z) {
    e.resize(K); e[K - 1] = 0.0;
    Z.assign((size_t)K * K, 0.0);
    for (int i = 0; i < K; ++i) Z[(size_t)i * K + i] = 1.0;
    for (int l = 0; l < K; ++l) {
        int iter = 0;
        while (true) {
            int m = l;
            for (; m < K - 1; ++m) {
                double dd = std::abs(d[m]) + std::abs(d[m + 1]);
                if (std::abs(e[m]) <= 1e-15 * dd) break;
            }
            if (m == l || ++iter > 50) break;
            double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            double r = std::hypot(g, 1.0);
            g = d[m] - d[l] + e[l] / (g + std::copysign(r, g));
            double s = 1.0, c = 1.0, p = 0.0;
            for (int i = m - 1; i >= l; --i) {
                double f = s * e[i], b = c * e[i];
                r = std::hypot(f, g);
                e[i + 1] = r;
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

static void untrusted_lowest2(const SparseH& S, double& lam1, double& lam2, std::vector<Cpx>& v1, int max_lan = 40) {
    fesetround(FE_TONEAREST);
    int N = S.N, m = std::min(N, max_lan);
    std::vector<std::vector<Cpx>> Q(m, std::vector<Cpx>(N));
    std::vector<double> alpha(m, 0.0), beta(m, 0.0);
    double nrm2 = 0.0;
    for (int i = 0; i < N; ++i) {
        double r = 1.0 / (1.0 + 0.07 * ((i * 37) % 19));
        double im = 0.13 / (1.0 + 0.11 * ((i * 53) % 23));
        Q[0][i] = Cpx(r, im);
        nrm2 += r * r + im * im;
    }
    double inv_n = 1.0 / std::sqrt(nrm2);
    for (int i = 0; i < N; ++i) Q[0][i] = Q[0][i] * inv_n;
    std::vector<Cpx> w(N);
    int actual_m = m;
    for (int j = 0; j < m; ++j) {
        for (int i = 0; i < N; ++i) {
            Cpx s(0, 0);
            for (int p = S.row_ptr[i]; p < S.row_ptr[i + 1]; ++p)
                s = s + S.mid[p] * Q[j][S.col_idx[p]];
            w[i] = s;
        }
        double a = 0.0;
        for (int i = 0; i < N; ++i) a += (Q[j][i].conj() * w[i]).r;
        alpha[j] = a;
        if (j + 1 == m) break;
        for (int i = 0; i < N; ++i) {
            w[i] = w[i] - Q[j][i] * a;
            if (j > 0) w[i] = w[i] - Q[j - 1][i] * beta[j - 1];
        }
        for (int pass = 0; pass < 2; ++pass)
            for (int k = 0; k <= j; ++k) {
                Cpx d(0, 0);
                for (int i = 0; i < N; ++i) d = d + Q[k][i].conj() * w[i];
                for (int i = 0; i < N; ++i) w[i] = w[i] - Q[k][i] * d;
            }
        double b2 = 0.0;
        for (int i = 0; i < N; ++i) b2 += w[i].norm2();
        double b = std::sqrt(b2);
        if (b < 1e-14) { actual_m = j + 1; break; }
        beta[j] = b;
        double inv_b = 1.0 / b;
        for (int i = 0; i < N; ++i) Q[j + 1][i] = w[i] * inv_b;
    }
    int K = actual_m;
    std::vector<double> d(alpha.begin(), alpha.begin() + K);
    std::vector<double> e(beta.begin(), beta.begin() + K);
    std::vector<double> V;
    tridiag_ql(K, d, e, V);
    std::vector<int> ord(K);
    for (int i = 0; i < K; ++i) ord[i] = i;
    std::sort(ord.begin(), ord.end(), [&](int a, int b) { return d[a] < d[b]; });
    lam1 = d[ord[0]];
    lam2 = (K > 1) ? d[ord[1]] : lam1 + 1.0;
    v1.assign(N, Cpx(0, 0));
    int i0 = ord[0];
    for (int j = 0; j < K; ++j) {
        double cj = V[(size_t)j * K + i0];
        for (int i = 0; i < N; ++i) v1[i] = v1[i] + Q[j][i] * cj;
    }
    double vn = 0.0;
    for (int i = 0; i < N; ++i) vn += v1[i].norm2();
    vn = 1.0 / std::sqrt(vn);
    for (int i = 0; i < N; ++i) v1[i] = v1[i] * vn;
    fesetround(FE_UPWARD);
}

static void untrusted_lowest2_banded_si(const SparseH& S, int bw, double sigma,
                                        double& lam1, double& lam2, std::vector<Cpx>& v1) {
    fesetround(FE_TONEAREST);
    int N = S.N;
    std::vector<double> D(N, 0.0);
    std::vector<Cpx> Lm((size_t)N * (size_t)bw, Cpx(0, 0));
    for (int i = 0; i < N; ++i) {
        for (int p = S.row_ptr[i]; p < S.row_ptr[i + 1]; ++p) {
            int j = S.col_idx[p];
            if (j == i) D[i] = S.mid[p].r - sigma;
            else if (j < i && i - j <= bw) Lm[(size_t)j * bw + (i - j - 1)] = S.mid[p];
        }
    }
    bool chol_ok = true;
    for (int j = 0; j < N; ++j) {
        double dj = D[j];
        int ks = std::max(0, j - bw);
        for (int k = ks; k < j; ++k) dj -= D[k] * Lm[(size_t)k * bw + (j - k - 1)].norm2();
        if (!(dj > 1e-14)) { chol_ok = false; break; }
        D[j] = dj;
        double inv_dj = 1.0 / dj;
        int ie = std::min(N - 1, j + bw);
        for (int i = j + 1; i <= ie; ++i) {
            Cpx s = Lm[(size_t)j * bw + (i - j - 1)];
            int k_s = std::max(0, i - bw);
            for (int k = k_s; k < j; ++k)
                s = s - Lm[(size_t)k * bw + (i - k - 1)] * Lm[(size_t)k * bw + (j - k - 1)].conj() * D[k];
            Lm[(size_t)j * bw + (i - j - 1)] = s * inv_dj;
        }
    }
    if (!chol_ok) { untrusted_lowest2(S, lam1, lam2, v1, 64); return; }
    auto solve_inv = [&](const std::vector<Cpx>& rhs, std::vector<Cpx>& out) {
        out = rhs;
        for (int j = 0; j < N; ++j) {
            Cpx yj = out[j];
            int ie = std::min(N - 1, j + bw);
            for (int i = j + 1; i <= ie; ++i) out[i] = out[i] - Lm[(size_t)j * bw + (i - j - 1)] * yj;
        }
        for (int j = 0; j < N; ++j) out[j] = out[j] * (1.0 / D[j]);
        for (int j = N - 1; j >= 0; --j) {
            Cpx s = out[j];
            int ie = std::min(N - 1, j + bw);
            for (int i = j + 1; i <= ie; ++i) s = s - Lm[(size_t)j * bw + (i - j - 1)].conj() * out[i];
            out[j] = s;
        }
    };
    int m = std::min(N, 30);
    std::vector<std::vector<Cpx>> Q(m, std::vector<Cpx>(N));
    std::vector<double> alpha(m, 0.0), beta(m, 0.0);
    double nrm2 = 0.0;
    for (int i = 0; i < N; ++i) {
        Q[0][i] = Cpx(1.0 / (1.0 + 0.07 * ((i * 37) % 19)), 0.13 / (1.0 + 0.11 * ((i * 53) % 23)));
        nrm2 += Q[0][i].norm2();
    }
    double inv_n = 1.0 / std::sqrt(nrm2);
    for (int i = 0; i < N; ++i) Q[0][i] = Q[0][i] * inv_n;
    std::vector<Cpx> w(N);
    int actual_m = m;
    for (int j = 0; j < m; ++j) {
        solve_inv(Q[j], w);
        double a = 0.0;
        for (int i = 0; i < N; ++i) a += (Q[j][i].conj() * w[i]).r;
        alpha[j] = a;
        if (j + 1 == m) break;
        for (int i = 0; i < N; ++i) {
            w[i] = w[i] - Q[j][i] * a;
            if (j > 0) w[i] = w[i] - Q[j - 1][i] * beta[j - 1];
        }
        for (int pass = 0; pass < 2; ++pass)
            for (int k = 0; k <= j; ++k) {
                Cpx d(0, 0);
                for (int i = 0; i < N; ++i) d = d + Q[k][i].conj() * w[i];
                for (int i = 0; i < N; ++i) w[i] = w[i] - Q[k][i] * d;
            }
        double b2 = 0.0;
        for (int i = 0; i < N; ++i) b2 += w[i].norm2();
        double b = std::sqrt(b2);
        if (b < 1e-13) { actual_m = j + 1; break; }
        beta[j] = b;
        double inv_b = 1.0 / b;
        for (int i = 0; i < N; ++i) Q[j + 1][i] = w[i] * inv_b;
    }
    int K = actual_m;
    std::vector<double> d(alpha.begin(), alpha.begin() + K);
    std::vector<double> e(beta.begin(), beta.begin() + K);
    std::vector<double> V;
    tridiag_ql(K, d, e, V);
    std::vector<int> ord(K);
    for (int i = 0; i < K; ++i) ord[i] = i;
    std::sort(ord.begin(), ord.end(), [&](int a, int b) { return d[a] > d[b]; });
    lam1 = sigma + 1.0 / d[ord[0]];
    lam2 = (K > 1 && d[ord[1]] > 0.0) ? (sigma + 1.0 / d[ord[1]]) : (lam1 + 1.0);
    v1.assign(N, Cpx(0, 0));
    int i0 = ord[0];
    for (int j = 0; j < K; ++j) {
        double cj = V[(size_t)j * K + i0];
        for (int i = 0; i < N; ++i) v1[i] = v1[i] + Q[j][i] * cj;
    }
    double vn = 0.0;
    for (int i = 0; i < N; ++i) vn += v1[i].norm2();
    vn = 1.0 / std::sqrt(vn);
    for (int i = 0; i < N; ++i) v1[i] = v1[i] * vn;
    fesetround(FE_UPWARD);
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
        int k_start = std::max(0, j - bw);
        for (int k = k_start; k < j; ++k) {
            CIv ljk = Lmat[(size_t)k * bw + (j - k - 1)];
            dj = iv_sub(dj, iv_mul(D[k], iv_add(iv_sqr(ljk.r), iv_sqr(ljk.i))));
        }
        if (!(dj.lo > 0.0)) return false;
        D[j] = dj;
        int i_end = std::min(Ns - 1, j + bw);
        for (int i = j + 1; i <= i_end; ++i) {
            CIv s = Lmat[(size_t)j * bw + (i - j - 1)];
            int k_s = std::max(0, i - bw);
            for (int k = k_s; k < j; ++k) {
                CIv lik = Lmat[(size_t)k * bw + (i - k - 1)];
                CIv ljk = Lmat[(size_t)k * bw + (j - k - 1)];
                CIv prod = civ_mul(lik, civ_conj(ljk));
                s = civ_sub(s, {iv_mul(D[k], prod.r), iv_mul(D[k], prod.i)});
            }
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
            dj = iv_sub(dj, iv_mul(D[k], iv_add(iv_sqr(ljk.r), iv_sqr(ljk.i))));
        }
        if (dj.hi < 0.0) { ++neg_out; if (neg_out > max_neg) return false; }
        else if (!(dj.lo > 0.0)) return false;
        D[j] = dj;
        int ie = std::min(Ns - 1, j + bw);
        for (int i = j + 1; i <= ie; ++i) {
            CIv s = Lmat[(size_t)j * bw + (i - j - 1)];
            int k_s = std::max(0, i - bw);
            for (int k = k_s; k < j; ++k) {
                CIv lik = Lmat[(size_t)k * bw + (i - k - 1)];
                CIv ljk = Lmat[(size_t)k * bw + (j - k - 1)];
                CIv p = civ_mul(lik, civ_conj(ljk));
                s = civ_sub(s, {iv_mul(D[k], p.r), iv_mul(D[k], p.i)});
            }
            Lmat[(size_t)j * bw + (i - j - 1)] = {iv_div(s.r, dj), iv_div(s.i, dj)};
        }
    }
    return true;
}

// ===================== UNIFIED STAGE 1 SLICE RECORD =====================
// kind = 0: Cubic-Remainder Weyl Cone (h >= 0.25, delta in [0, rB], |kappa_j| <= rk)
// kind = 1: Order-P Taylor C4-Sector Weyl Cone (h in [h_min, 0.25], delta in [0, rB], |kappa_j| <= rk)
// kind = 2: Shifted C4-Sector Order-P Slice (h in [h_min, 0.22], delta in [d_lo, d_hi], |kappa_j| <= rk)
struct ConeSlice {
    uint8_t kind;
    uint8_t M, Ph, Pd;
    double ha, hb;
    double p0a, p0b;
    double d_lo, d_hi; // For kind 0,1: d_lo=0, d_hi=rB. For kind 2: [d_lo, d_hi].
    double rk;
    double v_lo, b_lo, gamma3_lo, c_cone_lo; // For kind 2: b_lo = min (E1 - E0) on slice!
};

static void build_c4_sector_pi(double h0, int M, int q, double Lambda, bool add_penalty, SparseH& S) {
    int N = M * M;
    S.N = N;
    S.row_ptr.assign(N + 1, 0);
    S.col_idx.clear(); S.val.clear(); S.mid.clear();
    double min_r2_O = (M + 0.5) * (M + 0.5) + 0.25;
    double mu_O_lo = dn_sub(dn_mul(dn_mul(h0, h0), min_r2_O), 2.0);
    double inv_gap_hi = add_penalty ? up_div(1.0, dn_sub(mu_O_lo, Lambda)) : 0.0;
    Iv h0_2 = iv_sqr(Iv(h0));
    std::vector<std::vector<std::pair<int, CIv>>> rows(N);
    for (int a = 0; a < M; ++a) {
        for (int b = 0; b < M; ++b) {
            int i = a * M + b, x2 = 2 * a + 1, y2 = 2 * b + 1;
            double x = a + 0.5, y = b + 0.5;
            Iv r2 = iv_add(iv_sqr(Iv(x)), iv_sqr(Iv(y)));
            Iv d_entry = iv_sub(iv_mul(h0_2, r2), Iv(Lambda));
            if (add_penalty) {
                int ext_deg = (a == M - 1 ? 1 : 0) + (b == M - 1 ? 1 : 0);
                if (ext_deg > 0) d_entry = iv_sub(d_entry, Iv(up_mul(0.25 * ext_deg, inv_gap_hi)));
            }
            rows[i].push_back({i, CIv(d_entry, Iv(0.0))});
            struct Nb { int nx2, ny2; double pc; };
            Nb nbs[4] = {{x2 + 2, y2, 0.5 * y}, {x2 - 2, y2, -0.5 * y},
                         {x2, y2 + 2, -0.5 * x}, {x2, y2 - 2, 0.5 * x}};
            for (auto& nb : nbs) {
                int na, nb2, r;
                mapQ1(nb.nx2, nb.ny2, na, nb2, r);
                if (na < M && nb2 < M) {
                    Iv s, c;
                    iv_sincos(iv_mul(Iv(nb.pc), IV_PI), s, c);
                    rows[na * M + nb2].push_back({i, mul_omega_r({iv_mul(Iv(-0.5), c), iv_mul(Iv(-0.5), s)}, r, q)});
                }
            }
        }
    }
    for (int i = 0; i < N; ++i) {
        std::sort(rows[i].begin(), rows[i].end(), [](auto& A, auto& B) { return A.first < B.first; });
        S.row_ptr[i] = (int)S.col_idx.size();
        for (size_t idx = 0; idx < rows[i].size(); ) {
            int col = rows[i][idx].first;
            CIv sum = rows[i][idx].second;
            ++idx;
            while (idx < rows[i].size() && rows[i][idx].first == col) { sum = civ_add(sum, rows[i][idx].second); ++idx; }
            S.col_idx.push_back(col); S.val.push_back(sum);
            S.mid.push_back(Cpx(0.5 * (sum.r.lo + sum.r.hi), 0.5 * (sum.i.lo + sum.i.hi)));
        }
    }
    S.row_ptr[N] = (int)S.col_idx.size();
}


// Exact 3-line operator norm bound: ||T(B)||_op <= 2*cos(B/4) for all B in [0, pi]!
// Proof: U_x U_y = e^{iB} U_y U_x => (S_x + S_y)^2 = S_x^2 + S_y^2 + (1/4) sum_{4 pairs} (1+e^{+-iB}) U...
//        => ||T(B)||^2 <= 2 + 2*cos(B/2) = 4*cos^2(B/4).
static inline double t_norm_ub_from_dhi(double d_hi) {
    Iv B_lo = iv_sub(IV_PI, Iv(std::min(PI_HI, std::max(0.0, d_hi))));
    if (B_lo.lo < 0.0) B_lo.lo = 0.0;
    Iv sv, cv;
    iv_sincos(iv_mul(Iv(0.25), B_lo), sv, cv);
    return std::min(2.0, up_mul(2.0, cv.hi));
}

// Fast outside-in banded LDL^* inertia check on Q1 sector q (replaces O(N^3) congruence: 46x faster!)
static bool certify_q_lam_ldl(double p0a, double p0b, double d0, double rd, int M, int q,
                              double lam_target, bool shifted) {
    int N = M * M;
    double d_hi_box = up_add(d0, rd);
    double t_ub = t_norm_ub_from_dhi(d_hi_box);
    double min_r2_O = (M + 0.5) * (M + 0.5) + 0.25;
    double mu_O_lo = dn_sub(dn_mul(p0a, min_r2_O), t_ub);
    if (!(mu_O_lo > lam_target + 1e-4)) return false;
    double inv_gap = up_div(1.0, dn_sub(mu_O_lo, lam_target));
    double rd2_8 = up_div(up_mul(rd, rd), 8.0);
    Iv B0 = iv_sub(IV_PI, Iv(d0));
    std::vector<int> perm(N), invp(N);
    for (int i = 0; i < N; ++i) perm[i] = i;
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
    int n_id = 2;
    std::vector<Iv> D(N); std::vector<CIv> Lm((size_t)N * bw);
    for (int id = 0; id < n_id; ++id) {
        Iv dd_c = iv_sub(Iv(dv[id]), Iv(d0));
        for (int ip = 0; ip < 2; ++ip) {
            Iv p0_eff = iv_sub(Iv(p0v[ip]), Iv(rd2_8));
            std::fill(Lm.begin(), Lm.end(), CIv(0, 0));
            for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
                int old = a * M + b, i = invp[old]; double x = a + 0.5, y = b + 0.5;
                int ext = (a == M - 1 ? 1 : 0) + (b == M - 1 ? 1 : 0);
                Iv dg = iv_sub(iv_mul(p0_eff, iv_add(iv_sqr(Iv(x)), iv_sqr(Iv(y)))), Iv(lam_target));
                if (ext > 0) dg = iv_sub(dg, Iv(up_mul(0.25 * ext, inv_gap)));
                D[i] = dg;
            }
            for (auto& bd : bonds) {
                int ci = invp[bd.j], cj = invp[bd.i];
                CIv v = civ_add(bd.t0, {iv_mul(dd_c, bd.q0.r), iv_mul(dd_c, bd.q0.i)});
                if (ci == cj) D[ci] = iv_add(D[ci], v.r);
                else if (ci > cj) Lm[(size_t)cj * bw + (ci - cj - 1)] = civ_add(Lm[(size_t)cj * bw + (ci - cj - 1)], v);
            }
            int neg = 0;
            int max_neg = (q == 0 || (shifted && q == 1)) ? 1 : 0;
            if (!certify_banded_ldl_rump_inertia(N, bw, D, Lm, max_neg, neg, 1e-9) && !certify_banded_ldl_inertia(N, bw, D, Lm, max_neg, neg)) return false;
        }
    }
    return true;
}

// Fast outside-in congruence helper for Q1 sector q on p0 in [p0a, p0b], d in [d0-rd, d0+rd]
static bool certify_q_lam_cong(double p0a, double p0b, double d0, double rd, int M, int q,
                               double lam_target, double tau, const std::vector<Cpx>& v1) {
    int N = M * M;
    double min_r2_O = (M + 0.5) * (M + 0.5) + 0.25;
    double mu_O_lo = dn_sub(dn_mul(p0a, min_r2_O), 2.0);
    if (!(mu_O_lo > lam_target + 1e-4)) return false;
    double inv_gap = up_div(1.0, dn_sub(mu_O_lo, lam_target));
    double rd2_8 = up_div(up_mul(rd, rd), 8.0);
    Iv B0 = iv_sub(IV_PI, Iv(d0));
    struct Bd { int i, j; CIv t0, q0; };
    std::vector<Bd> bonds;
    bonds.reserve(4 * N);
    for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
        int i = a * M + b, x2 = 2 * a + 1, y2 = 2 * b + 1;
        double x = a + 0.5, y = b + 0.5;
        struct Nb { int nx2, ny2; double pc; };
        Nb nbs[4] = {{x2 + 2, y2, 0.5 * y}, {x2 - 2, y2, -0.5 * y},
                     {x2, y2 + 2, -0.5 * x}, {x2, y2 - 2, 0.5 * x}};
        for (auto& nb : nbs) {
            int na, nb2, r;
            mapQ1(nb.nx2, nb.ny2, na, nb2, r);
            if (na < M && nb2 < M) {
                Iv s, c;
                iv_sincos(iv_mul(Iv(nb.pc), B0), s, c);
                CIv t0 = mul_omega_r({iv_mul(Iv(-0.5), c), iv_mul(Iv(-0.5), s)}, r, q);
                CIv q0 = {iv_mul(Iv(nb.pc), t0.i), iv_mul(Iv(-nb.pc), t0.r)};
                bonds.push_back({i, na * M + nb2, t0, q0});
            }
        }
    }
    double p0v[2] = {p0a, p0b};
    double dv[2] = {dn_sub(d0, rd), up_add(d0, rd)};
    std::vector<int> rp(N + 1, 0), ci;
    std::vector<CIv> vl;
    std::vector<std::vector<std::pair<int, CIv>>> rows(N);
    std::vector<double> WT_rl((size_t)N * N), WT_rh((size_t)N * N), WT_il((size_t)N * N), WT_ih((size_t)N * N);
    for (int id = 0; id < 2; ++id) {
        Iv dd_c = iv_sub(Iv(dv[id]), Iv(d0));
        for (int ip = 0; ip < 2; ++ip) {
            double p0 = p0v[ip];
            Iv p0_eff = iv_sub(Iv(p0), Iv(rd2_8));
            for (int i = 0; i < N; ++i) rows[i].clear();
            for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
                int i = a * M + b;
                double x = a + 0.5, y = b + 0.5;
                int ext = (a == M - 1 ? 1 : 0) + (b == M - 1 ? 1 : 0);
                Iv dg = iv_sub(iv_mul(p0_eff, iv_add(iv_sqr(Iv(x)), iv_sqr(Iv(y)))), Iv(lam_target));
                if (ext > 0) dg = iv_sub(dg, Iv(up_mul(0.25 * ext, inv_gap)));
                rows[i].push_back({i, {dg, Iv(0)}});
            }
            for (auto& bd : bonds) {
                CIv v = civ_add(bd.t0, {iv_mul(dd_c, bd.q0.r), iv_mul(dd_c, bd.q0.i)});
                rows[bd.j].push_back({bd.i, v});
            }
            ci.clear(); vl.clear();
            std::vector<Cpx> Bmid((size_t)N * N, Cpx(0, 0));
            for (int i = 0; i < N; ++i) {
                std::sort(rows[i].begin(), rows[i].end(), [](auto& A, auto& B) { return A.first < B.first; });
                rp[i] = (int)ci.size();
                for (auto& pr : rows[i]) {
                    if ((int)ci.size() > rp[i] && ci.back() == pr.first) vl.back() = civ_add(vl.back(), pr.second);
                    else { ci.push_back(pr.first); vl.push_back(pr.second); }
                }
                for (int p = rp[i]; p < (int)ci.size(); ++p)
                    Bmid[(size_t)i * N + ci[p]] = Cpx(0.5 * (vl[p].r.lo + vl[p].r.hi), 0.5 * (vl[p].i.lo + vl[p].i.hi));
            }
            rp[N] = (int)ci.size();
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
            for (int k = 0; k < N; ++k) {
                int p0k = rp[k], p1k = rp[k + 1];
                CIv vk(v1.empty() ? 0 : v1[k].r, v1.empty() ? 0 : v1[k].i);
                for (int j = 0; j < N; ++j) {
                    CIv acc(0, 0);
                    for (int p = p0k; p < p1k; ++p) {
                        int c = ci[p];
                        if (c <= j) acc = civ_add(acc, civ_mul(vl[p], {Z[(size_t)j * N + c].r, -Z[(size_t)j * N + c].i}));
                    }
                    if (tau > 0.0 && !v1.empty()) acc = civ_add(acc, civ_mul(vk, u_row[j]));
                    WT_rl[(size_t)j * N + k] = acc.r.lo; WT_rh[(size_t)j * N + k] = acc.r.hi;
                    WT_il[(size_t)j * N + k] = acc.i.lo; WT_ih[(size_t)j * N + k] = acc.i.hi;
                }
            }
            for (int i = 0; i < N; ++i) {
                double rs = 0.0;
                const Cpx* Zi = &Z[(size_t)i * N];
                for (int j = 0; j < N; ++j) {
                    double re_h = (i == j) ? 1.0 : 0.0, re_nl = (i == j) ? -1.0 : 0.0, im_h = 0.0, im_nl = 0.0;
                    const double* wrl = &WT_rl[(size_t)j * N], *wrh = &WT_rh[(size_t)j * N];
                    const double* wil = &WT_il[(size_t)j * N], *wih = &WT_ih[(size_t)j * N];
                    for (int k = 0; k <= i; ++k) {
                        double zr = Zi[k].r, zi = Zi[k].i, a = -zr, b = zi, c = -zr, d = -zi;
                        re_h  += (a >= 0 ? a * wrh[k] : a * wrl[k]) + (b >= 0 ? b * wih[k] : b * wil[k]);
                        re_nl += (a >= 0 ? (-a) * wrl[k] : (-a) * wrh[k]) + (b >= 0 ? (-b) * wil[k] : (-b) * wih[k]);
                        im_h  += (c >= 0 ? c * wih[k] : c * wil[k]) + (d >= 0 ? d * wrh[k] : d * wrl[k]);
                        im_nl += (c >= 0 ? (-c) * wil[k] : (-c) * wih[k]) + (d >= 0 ? (-d) * wrl[k] : (-d) * wrh[k]);
                    }
                    double ar = std::max(re_h, re_nl), ai = std::max(im_h, im_nl);
                    rs += std::sqrt(ar * ar + ai * ai);
                    if (rs >= 1.0) return false;
                }
            }
        }
    }
    return true;
}

// Fast Cubic-Remainder Weyl-Cone slice (kind = 0, used for h >= 0.25)
static bool certify_cone_slice_cubic(double ha, double hb, int M, ConeSlice& out) {
    double h0 = 0.5 * (ha + hb);
    double eta0 = std::max(up_sub(up_mul(hb, hb), dn_mul(h0, h0)),
                           up_sub(up_mul(h0, h0), dn_mul(ha, ha)));
    int N = M * M;
    SparseH H0_q0, H0_q1, H0_q2;
    build_c4_sector_pi(h0, M, 0, 0.0, false, H0_q0);
    build_c4_sector_pi(h0, M, 1, 0.0, false, H0_q1);
    build_c4_sector_pi(h0, M, 2, 0.0, false, H0_q2);
    double lam1_q0, lam2_q0, lam1_q1, lam2_q1, lam1_q2, lam2_q2;
    std::vector<Cpx> v0, v1, v2;
    untrusted_lowest2(H0_q0, lam1_q0, lam2_q0, v0, 120);
    untrusted_lowest2(H0_q1, lam1_q1, lam2_q1, v1, 120);
    untrusted_lowest2(H0_q2, lam1_q2, lam2_q2, v2, 120);
    double lam3_approx = std::min(lam2_q0, lam1_q2);

    auto eval_res = [&](const SparseH& H, const std::vector<Cpx>& v, Iv& n2, Iv& Et, double& res) {
        n2 = Iv(0.0);
        for (int i = 0; i < N; ++i) n2 = iv_add(n2, iv_add(iv_sqr(Iv(v[i].r)), iv_sqr(Iv(v[i].i))));
        Iv rq(0.0);
        std::vector<CIv> Hv(N);
        for (int i = 0; i < N; ++i) {
            CIv acc(0.0, 0.0);
            for (int p = H.row_ptr[i]; p < H.row_ptr[i + 1]; ++p)
                acc = civ_add(acc, civ_mul(H.val[p], {v[H.col_idx[p]].r, v[H.col_idx[p]].i}));
            Hv[i] = acc;
            rq = iv_add(rq, civ_mul({v[i].r, -v[i].i}, acc).r);
        }
        Et = iv_div(rq, n2);
        double Em = 0.5 * (Et.lo + Et.hi), r2 = 0.0;
        for (int i = 0; i < N; ++i) {
            CIv diff = civ_sub(Hv[i], {iv_mul(Iv(Em), Iv(v[i].r)), iv_mul(Iv(Em), Iv(v[i].i))});
            double ar = iv_abs_hi(diff.r), ai = iv_abs_hi(diff.i);
            r2 = up_add(r2, up_add(up_mul(ar, ar), up_mul(ai, ai)));
        }
        for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
            int ext_deg = (a == M - 1 ? 1 : 0) + (b == M - 1 ? 1 : 0);
            if (ext_deg > 0) {
                int i = a * M + b;
                r2 = up_add(r2, up_mul(0.25 * ext_deg, up_add(up_mul(v[i].r, v[i].r), up_mul(v[i].i, v[i].i))));
            }
        }
        res = up_sqrt(up_div(r2, n2.lo));
    };

    Iv n2, E0_tilde, n2_1, E1_tilde;
    double r0, r1;
    eval_res(H0_q0, v0, n2, E0_tilde, r0);
    eval_res(H0_q1, v1, n2_1, E1_tilde, r1);
    double E0_mid = 0.5 * (E0_tilde.lo + E0_tilde.hi);
    double lam3_target = E0_mid + 0.90 * (lam3_approx - E0_mid);
    SparseH B_q0, B_q2;
    build_c4_sector_pi(h0, M, 0, lam3_target, true, B_q0);
    build_c4_sector_pi(h0, M, 2, lam3_target, true, B_q2);
    double nrm_q0, nrm_q2;
    if (!certify_spd_congruence(B_q0, 2.0 * (lam3_target - E0_mid) + 0.5, v0, nrm_q0)) return false;
    if (!certify_spd_congruence(B_q2, 0.0, {}, nrm_q2)) return false;
    double lam3_lo = lam3_target;
    double gap_tilde_lo = dn_sub(lam3_lo, E0_tilde.hi);
    double gap1_lo = dn_sub(lam3_lo, E1_tilde.hi);
    if (!(gap_tilde_lo > 2.0 * r0 && gap1_lo > 2.0 * r1)) return false;

    double E0_lo = dn_sub(E0_tilde.lo, up_div(up_mul(r0, r0), gap_tilde_lo));
    double E0_hi = E0_tilde.hi;
    double gamma3_lo = dn_sub(lam3_lo, E0_hi);
    double eps_psi = up_mul(up_sqrt(2.0), up_div(r0, gap_tilde_lo));
    double eps_psi1 = up_mul(up_sqrt(2.0), up_div(r1, gap1_lo));
    double Eabs = up_add(std::max(std::abs(E0_lo), std::abs(E0_hi)), 2.0);
    double eps_R2 = up_div(up_add(up_add(r0, up_div(up_mul(r0, r0), gap_tilde_lo)), up_mul(Eabs, eps_psi)), dn_mul(h0, h0));
    double eps_R1 = up_sqrt(up_mul(eps_psi, eps_R2));

    Iv mu_R2_num(0.0), R2sq_num(0.0);
    CIv K1_ip(0.0, 0.0);
    for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
        int i = a * M + b;
        double x = a + 0.5, y = b + 0.5;
        Iv r2 = iv_add(iv_sqr(Iv(x)), iv_sqr(Iv(y)));
        Iv vi2 = iv_add(iv_sqr(Iv(v0[i].r)), iv_sqr(Iv(v0[i].i)));
        mu_R2_num = iv_add(mu_R2_num, iv_mul(r2, vi2));
        R2sq_num = iv_add(R2sq_num, iv_mul(iv_sqr(r2), vi2));
        K1_ip = civ_add(K1_ip, civ_mul({v1[i].r, -v1[i].i}, civ_mul({x, -y}, {v0[i].r, v0[i].i})));
    }
    Iv mu_R2_t = iv_div(mu_R2_num, n2);
    double norm_R2_t = up_sqrt(up_div(R2sq_num.hi, n2.lo));
    double norm_R1_t = up_sqrt(mu_R2_t.hi);
    Iv h0_sq(dn_mul(h0, h0), up_mul(h0, h0));
    Iv K1_scale = iv_div(h0_sq, {dn_sqrt(iv_mul(n2, n2_1).lo), up_sqrt(iv_mul(n2, n2_1).hi)});
    CIv K1_val = {iv_mul(K1_scale, K1_ip.r), iv_mul(K1_scale, K1_ip.i)};
    double k1_re_lo = (K1_val.r.lo > 0.0) ? K1_val.r.lo : ((K1_val.r.hi < 0.0) ? -K1_val.r.hi : 0.0);
    double k1_im_lo = (K1_val.i.lo > 0.0) ? K1_val.i.lo : ((K1_val.i.hi < 0.0) ? -K1_val.i.hi : 0.0);
    double v_t_lo = dn_sqrt(dn_add(dn_mul(k1_re_lo, k1_re_lo), dn_mul(k1_im_lo, k1_im_lo)));
    double v_t_hi = up_sqrt(up_add(up_mul(iv_abs_hi(K1_val.r), iv_abs_hi(K1_val.r)), up_mul(iv_abs_hi(K1_val.i), iv_abs_hi(K1_val.i))));
    double norm_K1_v0 = up_mul(up_mul(up_sqrt(2.0), up_mul(h0, h0)), norm_R1_t);
    double norm_K1_diff = up_mul(up_mul(2.0, up_mul(h0, h0)), eps_R1);
    double v_lo = dn_sub(v_t_lo, up_add(up_mul(eps_psi1, norm_K1_v0), norm_K1_diff));
    double v_hi = up_add(v_t_hi, up_add(up_mul(eps_psi1, norm_K1_v0), norm_K1_diff));
    if (!(v_lo > 0.0)) return false;

    std::vector<CIv> dHv0(N, CIv(0.0, 0.0));
    double dH_spill2 = 0.0;
    for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
        int i = a * M + b, x2 = 2 * a + 1, y2 = 2 * b + 1;
        double x = a + 0.5, y = b + 0.5;
        CIv vi(v0[i].r, v0[i].i);
        struct Nb { int nx2, ny2; double pc; };
        Nb nbs[4] = {{x2 + 2, y2, 0.5 * y}, {x2 - 2, y2, -0.5 * y},
                     {x2, y2 + 2, -0.5 * x}, {x2, y2 - 2, 0.5 * x}};
        for (auto& nb : nbs) {
            int na, nb2, r;
            mapQ1(nb.nx2, nb.ny2, na, nb2, r);
            if (na < M && nb2 < M) {
                Iv s, c;
                iv_sincos(iv_mul(Iv(nb.pc), IV_PI), s, c);
                dHv0[na * M + nb2] = civ_add(dHv0[na * M + nb2], civ_mul({iv_mul(Iv(0.5 * nb.pc), s), iv_mul(Iv(-0.5 * nb.pc), c)}, vi));
            } else {
                dH_spill2 = up_add(dH_spill2, up_mul(0.25 * nb.pc * nb.pc, up_add(up_mul(v0[i].r, v0[i].r), up_mul(v0[i].i, v0[i].i))));
            }
        }
    }
    Iv b_num(0.0);
    double dH_int2 = 0.0;
    for (int i = 0; i < N; ++i) {
        b_num = iv_add(b_num, civ_mul({v0[i].r, -v0[i].i}, dHv0[i]).r);
        double ar = iv_abs_hi(dHv0[i].r), ai = iv_abs_hi(dHv0[i].i);
        dH_int2 = up_add(dH_int2, up_add(up_mul(ar, ar), up_mul(ai, ai)));
    }
    Iv b_t = iv_div(b_num, n2);
    double nQ_t = up_sqrt(up_div(up_add(dH_int2, dH_spill2), n2.lo));
    double err_Q_diff = up_div(eps_R1, dn_sqrt(2.0));
    double b_err = up_add(up_mul(eps_psi, nQ_t), err_Q_diff);
    double b_lo = dn_sub(b_t.lo, b_err);
    double b_hi = up_add(b_t.hi, b_err);
    if (!(b_lo > 0.0)) return false;

    double mu_R2_hi = up_add(mu_R2_t.hi, up_add(up_mul(eps_psi, norm_R2_t), eps_R2));
    double norm_R2_hi = up_add(norm_R2_t, eps_R2);
    double mu_R2_lo = std::max(0.0, dn_sub(mu_R2_t.lo, up_add(up_mul(eps_psi, norm_R2_t), eps_R2)));
    double nR2_perp = up_sqrt(std::max(0.0, up_sub(up_mul(norm_R2_hi, norm_R2_hi), dn_mul(mu_R2_lo, mu_R2_lo))));
    double nK_full2 = up_mul(up_mul(2.0, up_mul(up_mul(h0, h0), up_mul(h0, h0))), mu_R2_hi);
    double nK_perp = up_sqrt(std::max(0.0, up_sub(nK_full2, dn_mul(v_lo, v_lo))));
    double nQ_full = up_add(nQ_t, err_Q_diff);
    double nQ_perp = up_sqrt(std::max(0.0, up_sub(up_mul(nQ_full, nQ_full), dn_mul(b_lo, b_lo))));

    double v_min = dn_mul(dn_div(dn_mul(ha, ha), up_mul(h0, h0)), v_lo);
    double v_max = up_mul(up_div(up_mul(hb, hb), dn_mul(h0, h0)), v_hi);
    double h_rat_hi = up_div(up_mul(hb, hb), dn_mul(h0, h0));
    double K_c = up_mul(h_rat_hi, nK_perp);
    double c_nl_tilde = up_mul(up_div(up_sqrt(2.0), 8.0), norm_R2_hi);
    double eta_over_h02 = up_div(eta0, dn_mul(h0, h0));
    if (eta_over_h02 >= 0.25) return false;
    double lam3_eta_lo = dn_sub(dn_mul(dn_sub(1.0, eta_over_h02), lam3_lo), up_mul(2.0, eta_over_h02));

    double rk = std::min(0.18, 0.25 * std::sqrt(v_min * gamma3_lo / std::max(1e-9, K_c * K_c + 1e-6)));
    double rB = std::min(0.18, 0.25 * std::sqrt(b_lo * gamma3_lo / std::max(1e-9, nQ_perp * nQ_perp + c_nl_tilde + 1e-6)));
    for (int trial = 0; trial < 28; ++trial) {
        double rk_eucl = up_mul(up_sqrt(2.0), rk);
        double cone_max = up_sqrt(up_add(up_mul(up_mul(v_max, v_max), up_mul(rk_eucl, rk_eucl)),
                                         up_mul(up_mul(b_hi, b_hi), up_mul(rB, rB))));
        double E2_hi = up_add(up_add(E0_hi, up_mul(eta0, mu_R2_hi)),
                              up_add(cone_max, up_mul(up_div(up_mul(rB, rB), 8.0), mu_R2_hi)));
        double gamma_eta = dn_sub(lam3_eta_lo, E2_hi);
        if (!(gamma_eta > 0.15 * gamma3_lo)) { rk *= 0.65; rB *= 0.65; continue; }
        double E2p2_hi = std::max(0.0, up_add(E2_hi, 2.0));
        double C_lin = up_div(up_sqrt(up_add(1.0, up_div(E2p2_hi, gamma_eta))), dn_mul(ha, dn_sqrt(gamma_eta)));
        double theta_V = up_mul(C_lin, up_add(up_mul(up_mul(2.0, up_mul(hb, hb)), rk_eucl), up_div(rB, dn_sqrt(2.0))));
        if (!(theta_V < 0.55)) { rk *= 0.65; rB *= 0.65; continue; }
        double Q_c = up_add(nQ_perp, up_mul(c_nl_tilde, rB));
        double W_max = up_add(up_mul(eta0, nR2_perp), up_add(up_mul(K_c, rk_eucl), up_mul(Q_c, rB)));
        double a_d_A = up_mul(up_div(up_mul(rB, rB), 48.0), up_mul(up_sqrt(mu_R2_hi), norm_R2_hi));
        double B_pref = up_div(up_mul(2.0, up_mul(eta0, nR2_perp)), gamma_eta);
        double a_k_B = up_mul(B_pref, K_c), a_d_B = up_mul(B_pref, Q_c);
        double c_rB2 = up_mul(c_nl_tilde, up_mul(rB, rB));
        double a_k_C = up_div(up_mul(2.0, up_mul(c_rB2, K_c)), gamma_eta);
        double a_d_C = up_div(up_mul(c_rB2, up_add(up_mul(2.0, nQ_perp), up_mul(c_nl_tilde, rB))), gamma_eta);
        double gamma_perp = dn_mul(dn_sub(1.0, theta_V), gamma_eta);
        double D_base = up_div(C_lin, gamma_perp);
        double P_d = up_add(up_mul(eta0, nR2_perp), up_mul(Q_c, rB));
        double U_k = up_mul(K_c, rk_eucl);
        double B1_k = up_mul(2.0, up_mul(hb, hb)), B2_d = up_div(1.0, dn_sqrt(2.0));
        double a_d_D = up_mul(D_base, up_mul(up_mul(P_d, P_d), B2_d));
        double a_k_D = up_mul(D_base, up_add(up_mul(up_mul(W_max, W_max), B1_k),
                                             up_mul(up_mul(up_add(up_mul(2.0, P_d), U_k), K_c), up_mul(B2_d, rB))));
        double tot_k = up_div(up_add(up_add(a_k_B, a_k_C), a_k_D), v_min);
        double tot_d = up_div(up_add(up_add(a_d_A, a_d_B), up_add(a_d_C, a_d_D)), b_lo);
        double rho_cone = up_sqrt(up_add(up_mul(tot_k, tot_k), up_mul(tot_d, tot_d)));
        if (rho_cone < 0.72) {
            double M_S = up_add(1.0, up_div(up_mul(W_max, W_max), dn_mul(gamma_perp, gamma_perp)));
            double c_cone_lo = dn_div(dn_mul(2.0, dn_sub(1.0, rho_cone)), M_S);
            out = {0, (uint8_t)M, 0, 0, ha, hb, dn_mul(ha, ha), up_mul(hb, hb), 0.0, rB, rk, v_min, b_lo, gamma3_lo, c_cone_lo};
            return true;
        }
        if (up_div(a_d_B, b_lo) >= 0.42 || up_div(a_k_B, v_min) >= 0.42) return false;
        bool sk = (tot_k >= 0.48), sd = (tot_d >= 0.48);
        if (!sk && !sd) { sk = sd = true; }
        if (sk) rk *= 0.68;
        if (sd) rB *= 0.68;
    }
    return false;
}

// Order-P Taylor-RS C4-Sector Weyl Cone (kind = 1: d in [0, rB], strict Hellmann-Feynman + exact kappa Schur)
// Includes geometric tail factor 1 / (1 - pc_hi * rB / (MT + 1)) for both tail_T and tail_Q!
static bool certify_taylor_cone_slice(double ha, double hb, double rB_in, int M, int Ph, int Pd, ConeSlice& out) {
    int N = M * M;
    double p0a = dn_mul(ha, ha), p0b = up_mul(hb, hb);
    double t0 = 0.5 * (p0a + p0b);
    double eta0 = std::max(up_sub(p0b, t0), up_sub(t0, p0a));
    double rB = rB_in;

    auto build_H0_mid = [&](int q, std::vector<std::vector<std::pair<int, Cpx>>>& adj) {
        fesetround(FE_TONEAREST);
        adj.assign(N, {});
        for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
            int i = a * M + b, x2 = 2 * a + 1, y2 = 2 * b + 1;
            double x = a + 0.5, y = b + 0.5;
            adj[i].push_back({i, Cpx(t0 * (x * x + y * y), 0.0)});
            struct Nb { int nx2, ny2; double pc; };
            Nb nbs[4] = {{x2 + 2, y2, 0.5 * y}, {x2 - 2, y2, -0.5 * y},
                         {x2, y2 + 2, -0.5 * x}, {x2, y2 - 2, 0.5 * x}};
            for (auto& nb : nbs) {
                int na, nb2, r;
                mapQ1(nb.nx2, nb.ny2, na, nb2, r);
                if (na < M && nb2 < M) {
                    double ang = nb.pc * M_PI;
                    adj[na * M + nb2].push_back({i, mul_omega_rc(Cpx(-0.5 * cos(ang), -0.5 * sin(ang)), r, q)});
                }
            }
        }
        fesetround(FE_UPWARD);
    };
    auto lanczos2 = [&](const std::vector<std::vector<std::pair<int, Cpx>>>& adj, double& l1, double& l2, std::vector<Cpx>& v0) {
        fesetround(FE_TONEAREST);
        int m = std::min(N, 120);
        std::vector<std::vector<Cpx>> Q(m, std::vector<Cpx>(N));
        std::vector<double> al(m, 0), be(m, 0);
        double n2 = 0;
        for (int i = 0; i < N; ++i) {
            Q[0][i] = Cpx(1.0 / (1 + 0.07 * ((i * 37) % 19)), 0.13 / (1 + 0.11 * ((i * 53) % 23)));
            n2 += Q[0][i].norm2();
        }
        double invn = 1.0 / std::sqrt(n2);
        for (int i = 0; i < N; ++i) Q[0][i] = Q[0][i] * invn;
        std::vector<Cpx> w(N);
        int am = m;
        for (int j = 0; j < m; ++j) {
            for (int i = 0; i < N; ++i) {
                Cpx s(0, 0);
                for (auto& pr : adj[i]) s = s + pr.second * Q[j][pr.first];
                w[i] = s;
            }
            double a = 0;
            for (int i = 0; i < N; ++i) a += (Q[j][i].conj() * w[i]).r;
            al[j] = a;
            if (j + 1 == m) break;
            for (int i = 0; i < N; ++i) {
                w[i] = w[i] - Q[j][i] * a;
                if (j > 0) w[i] = w[i] - Q[j - 1][i] * be[j - 1];
            }
            for (int p = 0; p < 2; ++p)
                for (int k = 0; k <= j; ++k) {
                    Cpx d(0, 0);
                    for (int i = 0; i < N; ++i) d = d + Q[k][i].conj() * w[i];
                    for (int i = 0; i < N; ++i) w[i] = w[i] - Q[k][i] * d;
                }
            double b2 = 0;
            for (int i = 0; i < N; ++i) b2 += w[i].norm2();
            double b = std::sqrt(b2);
            if (b < 1e-14) { am = j + 1; break; }
            be[j] = b;
            double ib = 1.0 / b;
            for (int i = 0; i < N; ++i) Q[j + 1][i] = w[i] * ib;
        }
        std::vector<double> d(al.begin(), al.begin() + am), e(be.begin(), be.begin() + am), V;
        tridiag_ql(am, d, e, V);
        std::vector<int> ord(am);
        for (int i = 0; i < am; ++i) ord[i] = i;
        std::sort(ord.begin(), ord.end(), [&](int a, int b) { return d[a] < d[b]; });
        l1 = d[ord[0]]; l2 = d[ord[1]];
        v0.assign(N, Cpx(0, 0));
        for (int j = 0; j < am; ++j)
            for (int i = 0; i < N; ++i) v0[i] = v0[i] + Q[j][i] * V[(size_t)j * am + ord[0]];
        double vn = 0;
        for (int i = 0; i < N; ++i) vn += v0[i].norm2();
        vn = 1.0 / std::sqrt(vn);
        for (int i = 0; i < N; ++i) v0[i] = v0[i] * vn;
        fesetround(FE_UPWARD);
    };

    std::vector<std::vector<std::pair<int, Cpx>>> adj0, adj2;
    build_H0_mid(0, adj0);
    build_H0_mid(2, adj2);
    double l00, l01, l20, l21;
    std::vector<Cpx> v0_0, v2_0;
    lanczos2(adj0, l00, l01, v0_0);
    lanczos2(adj2, l20, l21, v2_0);
    double lam3_est = std::min(l01, l20);
    double lam3_target = l00 + 0.50 * (lam3_est - l00);
    if (!certify_q_lam_ldl(p0a, p0b, 0.0, rB, M, 0, lam3_target, false) && !certify_q_lam_cong(p0a, p0b, 0.0, rB, M, 0, lam3_target, 2.0 * (lam3_target - l00) + 0.5, v0_0)) return false;
    if (!certify_q_lam_ldl(p0a, p0b, 0.0, rB, M, 2, lam3_target, false) && !certify_q_lam_cong(p0a, p0b, 0.0, rB, M, 2, lam3_target, 0.0, {})) return false;
    double lam3_lo = lam3_target;

    struct Mode { int j, k; };
    std::vector<Mode> modes;
    for (int s = 0; s <= Ph + Pd; ++s)
        for (int j = 0; j <= Ph; ++j) {
            int k = s - j;
            if (k >= 0 && k <= Pd && j * Pd + k * Ph <= Ph * Pd) modes.push_back({j, k});
        }
    int NM = (int)modes.size();
    std::vector<std::vector<int>> midx(Ph + 1, std::vector<int>(Pd + 1, -1));
    for (int m = 0; m < NM; ++m) midx[modes[m].j][modes[m].k] = m;

    const int MT = 12;
    std::vector<std::vector<Cpx>> phi(NM, std::vector<Cpx>(N, Cpx(0, 0)));
    std::vector<double> emode(NM, 0.0);
    phi[0] = v0_0; emode[0] = l00;

    struct Bd64 { int i, j; double pc; Cpx tpi; };
    std::vector<Bd64> b64;
    for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
        int i = a * M + b, x2 = 2 * a + 1, y2 = 2 * b + 1;
        double x = a + 0.5, y = b + 0.5;
        struct Nb { int nx2, ny2; double pc; };
        Nb nbs[4] = {{x2 + 2, y2, 0.5 * y}, {x2 - 2, y2, -0.5 * y},
                     {x2, y2 + 2, -0.5 * x}, {x2, y2 - 2, 0.5 * x}};
        for (auto& nb : nbs) {
            int na, nb2, r;
            mapQ1(nb.nx2, nb.ny2, na, nb2, r);
            if (na < M && nb2 < M) {
                double ang = nb.pc * M_PI;
                b64.push_back({i, na * M + nb2, nb.pc, Cpx(-0.5 * cos(ang), -0.5 * sin(ang))});
            }
        }
    }
    auto apply_Tm64 = [&](int m, double scale, const std::vector<Cpx>& u, std::vector<Cpx>& out) {
        out.assign(N, Cpx(0, 0));
        double invf = 1.0;
        for (int q = 1; q <= m; ++q) invf *= scale / q;
        Cpx im = (m % 4 == 0) ? Cpx(1, 0) : (m % 4 == 1) ? Cpx(0, -1) : (m % 4 == 2) ? Cpx(-1, 0) : Cpx(0, 1);
        for (auto& bd : b64) {
            double pm = invf;
            for (int q = 0; q < m; ++q) pm *= bd.pc;
            out[bd.j] = out[bd.j] + (bd.tpi * im * pm) * u[bd.i];
        }
    };
    auto solve_cg = [&](const std::vector<Cpx>& rhs, std::vector<Cpx>& x) {
        fesetround(FE_TONEAREST);
        auto proj = [&](std::vector<Cpx>& v) {
            Cpx c(0, 0);
            for (int i = 0; i < N; ++i) c = c + phi[0][i].conj() * v[i];
            for (int i = 0; i < N; ++i) v[i] = v[i] - phi[0][i] * c;
        };
        std::vector<Cpx> b = rhs;
        proj(b);
        x.assign(N, Cpx(0, 0));
        std::vector<Cpx> r = b, p = r, Ap(N);
        double rr = 0;
        for (int i = 0; i < N; ++i) rr += r[i].norm2();
        for (int it = 0; it < 800 && rr > 1e-30; ++it) {
            for (int i = 0; i < N; ++i) {
                Cpx s(0, 0);
                for (auto& pr : adj0[i]) s = s + pr.second * p[pr.first];
                Ap[i] = s - p[i] * emode[0];
            }
            proj(Ap);
            double pAp = 0;
            for (int i = 0; i < N; ++i) pAp += (p[i].conj() * Ap[i]).r;
            if (!(pAp > 1e-30)) break;
            double al = rr / pAp;
            for (int i = 0; i < N; ++i) { x[i] = x[i] + p[i] * al; r[i] = r[i] - Ap[i] * al; }
            double rr2 = 0;
            for (int i = 0; i < N; ++i) rr2 += r[i].norm2();
            double bt = rr2 / rr;
            rr = rr2;
            for (int i = 0; i < N; ++i) p[i] = r[i] + p[i] * bt;
        }
        proj(x);
        fesetround(FE_UPWARD);
    };

    fesetround(FE_TONEAREST);
    std::vector<Cpx> tmp;
    for (int m = 1; m < NM; ++m) {
        int j = modes[m].j, k = modes[m].k;
        std::vector<Cpx> rhs(N, Cpx(0, 0));
        if (j > 0 && midx[j - 1][k] >= 0) {
            const auto& u = phi[midx[j - 1][k]];
            for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
                int i = a * M + b;
                double x = a + 0.5, y = b + 0.5;
                rhs[i] = rhs[i] - u[i] * (eta0 * (x * x + y * y));
            }
        }
        for (int s = 1; s <= std::min(k, MT); ++s) {
            if (midx[j][k - s] >= 0) {
                apply_Tm64(s, rB, phi[midx[j][k - s]], tmp);
                for (int i = 0; i < N; ++i) rhs[i] = rhs[i] - tmp[i];
            }
        }
        for (int m2 = 1; m2 < m; ++m2) {
            int j2 = modes[m2].j, k2 = modes[m2].k;
            if (j2 <= j && k2 <= k && midx[j - j2][k - k2] >= 0) {
                const auto& u = phi[midx[j - j2][k - k2]];
                for (int i = 0; i < N; ++i) rhs[i] = rhs[i] + u[i] * emode[m2];
            }
        }
        Cpx ip(0, 0);
        for (int i = 0; i < N; ++i) ip = ip + phi[0][i].conj() * rhs[i];
        emode[m] = -ip.r;
        for (int i = 0; i < N; ++i) rhs[i] = rhs[i] + phi[0][i] * emode[m];
        solve_cg(rhs, phi[m]);
        fesetround(FE_TONEAREST);
    }
    fesetround(FE_UPWARD);

    // Rigorous FE_UPWARD residual bound over ALL (x, y) in [-1, 1]^2
    struct BdIv { int i, j; double pc; CIv tpi; };
    std::vector<BdIv> bIv;
    bIv.reserve(4 * N);
    for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
        int i = a * M + b, x2 = 2 * a + 1, y2 = 2 * b + 1;
        double x = a + 0.5, y = b + 0.5;
        struct Nb { int nx2, ny2; double pc; };
        Nb nbs[4] = {{x2 + 2, y2, 0.5 * y}, {x2 - 2, y2, -0.5 * y},
                     {x2, y2 + 2, -0.5 * x}, {x2, y2 - 2, 0.5 * x}};
        for (auto& nb : nbs) {
            int na, nb2, r;
            mapQ1(nb.nx2, nb.ny2, na, nb2, r);
            if (na < M && nb2 < M) {
                Iv s, c;
                iv_sincos(iv_mul(Iv(nb.pc), IV_PI), s, c);
                bIv.push_back({i, na * M + nb2, nb.pc, {iv_mul(Iv(-0.5), c), iv_mul(Iv(-0.5), s)}});
            }
        }
    }
    auto apply_TmIv = [&](int m, double scale, const std::vector<Cpx>& u, std::vector<CIv>& out_v) {
        Iv fac(1.0);
        for (int q = 1; q <= m; ++q) fac = iv_div(iv_mul(fac, Iv(scale)), Iv((double)q));
        for (auto& bd : bIv) {
            Iv pm = fac;
            for (int q = 0; q < m; ++q) pm = iv_mul(pm, Iv(bd.pc));
            CIv w;
            int m4 = m % 4;
            if (m4 == 0) w = bd.tpi;
            else if (m4 == 1) w = {bd.tpi.i, iv_neg(bd.tpi.r)};
            else if (m4 == 2) w = {iv_neg(bd.tpi.r), iv_neg(bd.tpi.i)};
            else w = {iv_neg(bd.tpi.i), bd.tpi.r};
            w = {iv_mul(w.r, pm), iv_mul(w.i, pm)};
            out_v[bd.j] = civ_add(out_v[bd.j], civ_mul(w, {u[bd.i].r, u[bd.i].i}));
        }
    };

    int AR = Ph + 1, BR = Pd + MT;
    std::vector<std::vector<std::vector<CIv>>> rcoef(AR + 1, std::vector<std::vector<CIv>>(BR + 1));
    auto get_r = [&](int a, int b) -> std::vector<CIv>& {
        if (rcoef[a][b].empty()) rcoef[a][b].assign(N, CIv(0, 0));
        return rcoef[a][b];
    };
    for (int m = 0; m < NM; ++m) {
        int j = modes[m].j, k = modes[m].k;
        const auto& u = phi[m];
        {
            auto& dst = get_r(j, k);
            for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
                int i = a * M + b;
                double x = a + 0.5, y = b + 0.5;
                Iv t0r2 = iv_mul(Iv(t0), iv_add(iv_sqr(Iv(x)), iv_sqr(Iv(y))));
                dst[i] = civ_add(dst[i], {iv_mul(t0r2, Iv(u[i].r)), iv_mul(t0r2, Iv(u[i].i))});
            }
            apply_TmIv(0, rB, u, dst);
        }
        {
            auto& dst = get_r(j + 1, k);
            for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
                int i = a * M + b;
                double x = a + 0.5, y = b + 0.5;
                Iv w = iv_mul(Iv(eta0), iv_add(iv_sqr(Iv(x)), iv_sqr(Iv(y))));
                dst[i] = civ_add(dst[i], {iv_mul(w, Iv(u[i].r)), iv_mul(w, Iv(u[i].i))});
            }
        }
        for (int s = 1; s <= MT; ++s) apply_TmIv(s, rB, u, get_r(j, k + s));
        for (int m2 = 0; m2 < NM; ++m2) {
            int ja = j + modes[m2].j, kb = k + modes[m2].k;
            if (ja <= AR && kb <= BR) {
                auto& dst = get_r(ja, kb);
                Iv em(emode[m2]);
                for (int i = 0; i < N; ++i) dst[i] = civ_sub(dst[i], {iv_mul(em, Iv(u[i].r)), iv_mul(em, Iv(u[i].i))});
            }
        }
    }
    double r_max = 0.0;
    for (int a = 0; a <= AR; ++a) for (int b = 0; b <= BR; ++b) {
        if (rcoef[a][b].empty()) continue;
        double s2 = 0.0;
        for (int i = 0; i < N; ++i) {
            double ar = iv_abs_hi(rcoef[a][b][i].r), ai = iv_abs_hi(rcoef[a][b][i].i);
            s2 = up_add(s2, up_add(up_mul(ar, ar), up_mul(ai, ai)));
        }
        r_max = up_add(r_max, up_sqrt(s2));
    }

    // Rigorous geometric tail bounds for exp(-i*pc*delta) (m >= MT+1 for T, m >= MT for Q)!
    double inv_fact_MT1 = 1.0; for (int q = 1; q <= MT + 1; ++q) inv_fact_MT1 = up_div(inv_fact_MT1, (double)q);
    double inv_fact_MT  = 1.0; for (int q = 1; q <= MT; ++q)     inv_fact_MT  = up_div(inv_fact_MT, (double)q);
    double rB_MT1 = 1.0; for (int q = 0; q <= MT; ++q) rB_MT1 = up_mul(rB_MT1, rB); // rB^{MT+1}
    double rB_MT  = 1.0; for (int q = 0; q < MT; ++q)  rB_MT  = up_mul(rB_MT, rB);  // rB^{MT}
    double tail_T_coef = up_mul(0.5, up_mul(rB_MT1, inv_fact_MT1));
    double tail_Q_coef = up_mul(0.5, up_mul(rB_MT, inv_fact_MT));
    double pc_max_global = up_mul(0.5, up_add(M + 0.5, 1.0));
    double geo_T_ratio = up_div(up_mul(pc_max_global, rB), (double)(MT + 2));
    double geo_Q_ratio = up_div(up_mul(pc_max_global, rB), (double)(MT + 1));
    if (!(geo_T_ratio < 0.5 && geo_Q_ratio < 0.5)) return false;
    double geo_T = up_div(1.0, dn_sub(1.0, geo_T_ratio));
    double geo_Q = up_div(1.0, dn_sub(1.0, geo_Q_ratio));

    double sum_R2_nrm = 0.0, sum_Q_nrm = 0.0;
    double spill_tot = 0.0, tail_T_tot = 0.0, tail_Q_tot = 0.0;
    for (int m = 0; m < NM; ++m) {
        const auto& u = phi[m];
        double sp2 = 0, tT2 = 0, tQ2 = 0, r4 = 0, q2 = 0;
        for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
            int i = a * M + b;
            double u2 = up_add(up_mul(u[i].r, u[i].r), up_mul(u[i].i, u[i].i));
            double x = a + 0.5, y = b + 0.5, r2 = x * x + y * y;
            r4 = up_add(r4, up_mul(up_mul(r2, r2), u2));
            int ext = (a == M - 1 ? 1 : 0) + (b == M - 1 ? 1 : 0);
            if (ext > 0) sp2 = up_add(sp2, up_mul(0.25 * ext, u2));
            double pc_hi = up_mul(0.5, up_add(std::max(x, y), 1.5));
            double pcp = 1.0;
            for (int q = 0; q <= MT; ++q) pcp = up_mul(pcp, pc_hi); // pc^{MT+1}
            double Di = up_mul(4.0, pcp);
            tT2 = up_add(tT2, up_mul(up_mul(Di, Di), u2));
            tQ2 = up_add(tQ2, up_mul(up_mul(Di, Di), u2));
            q2 = up_add(q2, up_mul(0.5 * r2, u2));
        }
        sum_R2_nrm = up_add(sum_R2_nrm, up_sqrt(r4));
        sum_Q_nrm = up_add(sum_Q_nrm, up_sqrt(q2));
        spill_tot = up_add(spill_tot, up_sqrt(sp2));
        tail_T_tot = up_add(tail_T_tot, up_mul(up_mul(tail_T_coef, geo_T), up_sqrt(tT2)));
        tail_Q_tot = up_add(tail_Q_tot, up_mul(up_mul(tail_Q_coef, geo_Q), up_sqrt(tQ2)));
    }
    r_max = up_add(r_max, up_add(spill_tot, tail_T_tot));

    int GD = 2 * Ph, GK = 2 * Pd, QK = 2 * Pd + MT - 1;
    std::vector<std::vector<Iv>> gcoef(GD + 1, std::vector<Iv>(GK + 1, Iv(0.0)));
    std::vector<std::vector<Iv>> qcoef(GD + 1, std::vector<Iv>(QK + 1, Iv(0.0)));
    std::vector<std::vector<CIv>> kcoef(GD + 1, std::vector<CIv>(GK + 1, CIv(0, 0)));
    for (int m1 = 0; m1 < NM; ++m1) {
        int j1 = modes[m1].j, k1 = modes[m1].k;
        const auto& u1 = phi[m1];
        for (int s = 1; s <= MT; ++s) {
            std::vector<CIv> Tu(N, CIv(0, 0));
            apply_TmIv(s, rB, u1, Tu);
            Iv sc = iv_div(Iv((double)s), Iv(rB));
            for (int m2 = 0; m2 < NM; ++m2) {
                int j2 = modes[m2].j, k2 = modes[m2].k;
                const auto& u2 = phi[m2];
                CIv acc(0, 0);
                for (int i = 0; i < N; ++i) acc = civ_add(acc, civ_mul({Iv(u2[i].r), iv_neg(Iv(u2[i].i))}, Tu[i]));
                qcoef[j1 + j2][k1 + k2 + s - 1] = iv_add(qcoef[j1 + j2][k1 + k2 + s - 1], iv_neg(iv_mul(sc, acc.r)));
            }
        }
        for (int m2 = 0; m2 < NM; ++m2) {
            int j2 = modes[m2].j, k2 = modes[m2].k;
            const auto& u2 = phi[m2];
            Iv gn(0.0);
            CIv kn(0, 0);
            double sgn = (k1 % 2 == 0) ? 1.0 : -1.0;
            for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
                int i = a * M + b;
                CIv u1c(u1[i].r, u1[i].i), u2c(u2[i].r, u2[i].i);
                gn = iv_add(gn, civ_mul(civ_conj(u1c), u2c).r);
                double x = a + 0.5, y = b + 0.5;
                Iv s_ph, c_ph;
                iv_sincos(iv_mul(Iv(-((x + 1.0) * y)), IV_PI), s_ph, c_ph);
                CIv ph_xy = civ_mul({c_ph, s_ph}, CIv(sgn * u1[i].r, sgn * u1[i].i));
                kn = civ_add(kn, civ_mul(ph_xy, civ_mul({Iv(x), Iv(-y)}, u2c)));
            }
            gcoef[j1 + j2][k1 + k2] = iv_add(gcoef[j1 + j2][k1 + k2], gn);
            kcoef[j1 + j2][k1 + k2] = civ_add(kcoef[j1 + j2][k1 + k2], kn);
        }
    }

    double n_lo = gcoef[0][0].lo;
    double E_lo_poly = emode[0], E_hi_poly = emode[0];
    for (int a = 0; a <= GD; ++a) for (int b = 0; b <= GK; ++b)
        if (a > 0 || b > 0) n_lo = dn_sub(n_lo, iv_abs_hi(gcoef[a][b]));
    for (int m = 1; m < NM; ++m) {
        E_lo_poly = dn_sub(E_lo_poly, std::abs(emode[m]));
        E_hi_poly = up_add(E_hi_poly, std::abs(emode[m]));
    }
    if (!(n_lo > 0.5)) return false;
    double gap_tilde = dn_sub(lam3_lo, E_hi_poly);
    double r_norm = up_div(r_max, dn_sqrt(n_lo));
    if (!(gap_tilde > 2.0 * r_norm)) return false;
    double E0_lo = dn_sub(E_lo_poly, up_div(up_mul(r_norm, r_norm), gap_tilde));
    double E0_hi = up_add(E_hi_poly, r_norm);
    double g3_lo = dn_sub(lam3_lo, E0_hi);
    double eps_psi = up_mul(up_sqrt(2.0), up_div(r_norm, gap_tilde));
    double Eabs = up_add(std::max(std::abs(E0_lo), std::abs(E0_hi)), 2.0);
    double eps_R2 = up_div(up_add(up_add(r_norm, up_div(up_mul(r_norm, r_norm), gap_tilde)), up_mul(Eabs, eps_psi)), p0a);
    double eps_R1 = up_sqrt(up_mul(eps_psi, eps_R2));

    auto eval_poly_iv = [](const std::vector<std::vector<Iv>>& c, Iv x, Iv y, bool ev_only, bool od_only) -> Iv {
        Iv xp[36], yp[36];
        int na = (int)c.size(), nb = (int)c[0].size();
        xp[0] = Iv(1.0); for (int a = 1; a < na; ++a) xp[a] = iv_mul(xp[a - 1], x);
        yp[0] = Iv(1.0); for (int b = 1; b < nb; ++b) yp[b] = iv_mul(yp[b - 1], y);
        Iv sum(0.0);
        for (int a = 0; a < na; ++a) for (int b = 0; b < nb; ++b) {
            if (ev_only && (b & 1)) continue;
            if (od_only && !(b & 1)) continue;
            if (c[a][b].lo == 0.0 && c[a][b].hi == 0.0) continue;
            sum = iv_add(sum, iv_mul(c[a][b], iv_mul(xp[a], yp[b])));
        }
        return sum;
    };
    double b_t_lo = 1e99, v_t_lo = 1e99, v_t_hi = 0.0;
    const int NX = 16, NY = 4;
    for (int ix = 0; ix < NX; ++ix) {
        Iv x(dn_add(-1.0, dn_mul(2.0, dn_div((double)ix, (double)NX))),
             up_add(-1.0, up_mul(2.0, up_div((double)(ix + 1), (double)NX))));
        for (int iy = 0; iy < NY; ++iy) {
            Iv y(dn_div((double)iy, (double)NY), up_div((double)(iy + 1), (double)NY));
            Iv Nev = eval_poly_iv(qcoef, x, y, true, false);
            Iv Nod = eval_poly_iv(qcoef, x, y, false, true);
            Iv Dev = eval_poly_iv(gcoef, x, y, true, false);
            Iv Dod = eval_poly_iv(gcoef, x, y, false, true);
            Iv Dp = iv_add(Dev, Dod), Dm = iv_sub(Dev, Dod);
            if (!(Dp.lo > 0.0 && Dm.lo > 0.0)) return false;
            Iv bsym = iv_div(iv_sub(iv_mul(Nev, Dev), iv_mul(Nod, Dod)), iv_mul(Dp, Dm));
            if (bsym.lo < b_t_lo) b_t_lo = bsym.lo;
            for (int sy = 0; sy < 2; ++sy) {
                Iv ys = (sy == 0) ? y : iv_neg(y);
                CIv K(0, 0);
                Iv xp[36], yp[36]; xp[0] = Iv(1); yp[0] = Iv(1);
                for (int a = 1; a <= GD; ++a) xp[a] = iv_mul(xp[a - 1], x);
                for (int b = 1; b <= GK; ++b) yp[b] = iv_mul(yp[b - 1], ys);
                for (int a = 0; a <= GD; ++a) for (int b = 0; b <= GK; ++b) {
                    if (kcoef[a][b].r.lo == 0 && kcoef[a][b].r.hi == 0 && kcoef[a][b].i.lo == 0 && kcoef[a][b].i.hi == 0) continue;
                    Iv xy = iv_mul(xp[a], yp[b]);
                    K = civ_add(K, {iv_mul(kcoef[a][b].r, xy), iv_mul(kcoef[a][b].i, xy)});
                }
                Iv D_p = eval_poly_iv(gcoef, x, ys, false, false);
                Iv D_m = eval_poly_iv(gcoef, x, iv_neg(ys), false, false);
                Iv sc_lh = iv_div(Iv(p0a, p0b), {dn_sqrt(iv_mul(D_p, D_m).lo), up_sqrt(iv_mul(D_p, D_m).hi)});
                Iv Kr = iv_mul(sc_lh, K.r), Ki = iv_mul(sc_lh, K.i);
                double kr_lo = Kr.lo > 0 ? Kr.lo : (Kr.hi < 0 ? -Kr.hi : 0);
                double ki_lo = Ki.lo > 0 ? Ki.lo : (Ki.hi < 0 ? -Ki.hi : 0);
                double vls = dn_sqrt(dn_add(dn_mul(kr_lo, kr_lo), dn_mul(ki_lo, ki_lo)));
                double vhs = up_sqrt(up_add(up_mul(iv_abs_hi(Kr), iv_abs_hi(Kr)), up_mul(iv_abs_hi(Ki), iv_abs_hi(Ki))));
                if (vls < v_t_lo) v_t_lo = vls;
                if (vhs > v_t_hi) v_t_hi = vhs;
            }
        }
    }
    double nQ_t = up_div(sum_Q_nrm, dn_sqrt(n_lo));
    double err_Q_tail = up_div(tail_Q_tot, dn_sqrt(n_lo));
    // Exact |<psi, Q psi> - <phi, Q phi>| <= 2*eps_psi*||Q phi|| + eps_psi*||Q e|| (||Q e|| <= eps_R1/sqrt(2))!
    double b_err = up_add(up_add(up_mul(up_mul(2.0, eps_psi), nQ_t),
                                 up_div(up_mul(eps_psi, eps_R1), dn_sqrt(2.0))),
                          err_Q_tail);
    double b_lo = dn_sub(b_t_lo, b_err);
    double nR2_t = up_div(sum_R2_nrm, dn_sqrt(n_lo));
    // Exact |<psi1, K1 psi0> - <phi1, K1 phi0>| <= 2*eps_psi*sqrt(2)*p0b*||R phi|| + eps_psi*2*p0b*eps_R1
    double v_err = up_add(up_mul(up_mul(2.0, eps_psi), up_mul(up_mul(up_sqrt(2.0), p0b), nR2_t)),
                          up_mul(up_mul(2.0, p0b), up_mul(eps_psi, eps_R1)));
    double v_lo = dn_sub(v_t_lo, v_err);
    double v_hi = up_add(v_t_hi, v_err);
    if (!(b_lo > 0.0 && v_lo > 0.0)) return false;

    double norm_R2_hi = up_add(nR2_t, eps_R2);
    double t_ub1 = t_norm_ub_from_dhi(rB);
    double E2p2 = std::max(0.0, up_add(up_add(E0_hi, 0.05), t_ub1));
    double rk = 0.08;
    for (int it = 0; it < 28; ++it) {
        double rk_eucl = up_mul(up_sqrt(2.0), rk);
        double E2_hi = up_add(E0_hi, up_mul(v_hi, rk_eucl));
        double g_eta = dn_sub(lam3_lo, E2_hi);
        if (!(g_eta > 0.3 * g3_lo)) { rk *= 0.85; continue; }
        double C_lin = up_div(up_sqrt(up_add(1.0, up_div(E2p2, g_eta))), dn_mul(ha, dn_sqrt(g_eta)));
        double theta_K = up_mul(C_lin, up_mul(up_mul(2.0, p0b), rk_eucl));
        if (!(theta_K < 0.62)) { rk *= 0.85; continue; }
        double C2 = up_div(up_mul(up_mul(2.0, up_mul(p0b, p0b)), norm_R2_hi), g_eta);
        double alpha_k = up_mul(up_div(theta_K, dn_sub(1.0, theta_K)), up_mul(C2, rk_eucl));
        if (alpha_k < 0.65 * v_lo) {
            double v_eff = dn_sub(v_lo, alpha_k);
            double kr = dn_div(dn_mul(v_eff, dn_sqrt(dn_div(dn_mul(0.5, b_lo), up_mul(C2, rB)))), b_lo);
            double cfac = std::min(0.5, dn_div(kr, up_sqrt(2.0)));
            double gperp = dn_mul(dn_sub(1.0, theta_K), g_eta);
            double M_S = up_add(1.0, up_div(up_mul(up_mul(2.0, up_mul(p0b, p0b)), norm_R2_hi), dn_mul(gperp, gperp)));
            double ccone = dn_mul(dn_div(2.0, M_S), dn_mul(cfac, dn_div(v_eff, v_lo)));
            out = {1, (uint8_t)M, (uint8_t)Ph, (uint8_t)Pd, ha, hb, p0a, p0b, 0.0, rB, rk, v_lo, b_lo, g3_lo, ccone};
            return true;
        }
        rk *= 0.7;
    }
    return false;
}

// Shifted C4-Sector Order-P Slice (kind = 2: d in [d_lo, d_hi], d_lo > 0, |kappa_j| <= rk)
// Directly expands both q=0 and q=1 ground states around (t0, d0) via RS polynomials and proves
// E1(eta, delta) - E0(eta, delta) >= g0_lo > 0 and E2 - E1 >= c_cone_lo > 0 on the entire 4D cylinder!
static bool certify_shifted_c4_slice(double ha, double hb, double d_lo, double d_hi,
                                     int M, int Ph, int Pd, ConeSlice& out) {
    int N = M * M;
    double p0a = dn_mul(ha, ha), p0b = up_mul(hb, hb);
    double t0 = 0.5 * (p0a + p0b);
    double eta0 = std::max(up_sub(p0b, t0), up_sub(t0, p0a));
    double d0 = 0.5 * (d_lo + d_hi);
    double rd = std::max(up_sub(d_hi, d0), up_sub(d0, d_lo));
    Iv B0 = iv_sub(IV_PI, Iv(d0));
    const int MT = 10;

    // Check lam3 lower bound on q=0,1,2,3 (Wait: for d0 > 0, T maps q=0 <-> q=1 with d0 -> -d0,
    // so check q=0,2 on [d0-rd, d0+rd] AND q=1,3 on [d0-rd, d0+rd] — actually T maps H_q(d) <-> H_{q^1}(-d)!)
    auto build_Hq_mid = [&](int q, std::vector<std::vector<std::pair<int, Cpx>>>& adj, double& B0m) {
        fesetround(FE_TONEAREST);
        B0m = M_PI - d0;
        adj.assign(N, {});
        for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
            int i = a * M + b, x2 = 2 * a + 1, y2 = 2 * b + 1;
            double x = a + 0.5, y = b + 0.5;
            adj[i].push_back({i, Cpx(t0 * (x * x + y * y), 0.0)});
            struct Nb { int nx2, ny2; double pc; };
            Nb nbs[4] = {{x2 + 2, y2, 0.5 * y}, {x2 - 2, y2, -0.5 * y},
                         {x2, y2 + 2, -0.5 * x}, {x2, y2 - 2, 0.5 * x}};
            for (auto& nb : nbs) {
                int na, nb2, r;
                mapQ1(nb.nx2, nb.ny2, na, nb2, r);
                if (na < M && nb2 < M) {
                    double ang = nb.pc * B0m;
                    adj[na * M + nb2].push_back({i, mul_omega_rc(Cpx(-0.5 * cos(ang), -0.5 * sin(ang)), r, q)});
                }
            }
        }
        fesetround(FE_UPWARD);
    };
    auto lanczos2 = [&](const std::vector<std::vector<std::pair<int, Cpx>>>& adj, double& l1, double& l2, std::vector<Cpx>& v0) {
        fesetround(FE_TONEAREST);
        int m = std::min(N, 120);
        std::vector<std::vector<Cpx>> Q(m, std::vector<Cpx>(N));
        std::vector<double> al(m, 0), be(m, 0);
        double n2 = 0;
        for (int i = 0; i < N; ++i) {
            Q[0][i] = Cpx(1.0 / (1 + 0.07 * ((i * 37) % 19)), 0.13 / (1 + 0.11 * ((i * 53) % 23)));
            n2 += Q[0][i].norm2();
        }
        double invn = 1.0 / std::sqrt(n2);
        for (int i = 0; i < N; ++i) Q[0][i] = Q[0][i] * invn;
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
            double b2 = 0; for (int i = 0; i < N; ++i) b2 += w[i].norm2(); double b = std::sqrt(b2);
            if (b < 1e-14) { am = j + 1; break; } be[j] = b; double ib = 1.0 / b;
            for (int i = 0; i < N; ++i) Q[j + 1][i] = w[i] * ib;
        }
        std::vector<double> d(al.begin(), al.begin() + am), e(be.begin(), be.begin() + am), V;
        tridiag_ql(am, d, e, V);
        std::vector<int> ord(am); for (int i = 0; i < am; ++i) ord[i] = i;
        std::sort(ord.begin(), ord.end(), [&](int a, int b) { return d[a] < d[b]; });
        l1 = d[ord[0]]; l2 = d[ord[1]];
        v0.assign(N, Cpx(0, 0));
        for (int j = 0; j < am; ++j) for (int i = 0; i < N; ++i) v0[i] = v0[i] + Q[j][i] * V[(size_t)j * am + ord[0]];
        double vn = 0; for (int i = 0; i < N; ++i) vn += v0[i].norm2(); vn = 1.0 / std::sqrt(vn);
        for (int i = 0; i < N; ++i) v0[i] = v0[i] * vn;
        fesetround(FE_UPWARD);
    };

    // Certify lam3(H(p0, d)) >= lam3_target across ALL 4 sectors q=0,1,2,3 on [p0a,p0b] x [d0-rd, d0+rd]!
    // Use certify_q_lam_cong at d0, rd!
    double B0m = 0.0;
    std::vector<std::vector<std::pair<int, Cpx>>> adj[4];
    double l1[4], l2[4];
    std::vector<Cpx> v0q[4];
    for (int q = 0; q < 4; ++q) { build_Hq_mid(q, adj[q], B0m); lanczos2(adj[q], l1[q], l2[q], v0q[q]); }
    double lam3_est = std::min({l2[0], l2[1], l1[2], l1[3]});
    double lam3_target = l1[1] + 0.50 * (lam3_est - l1[1]);
    // Note: certify_q_lam_cong uses IV_PI (d0=0); write inline shifted call helper!
    auto cong_shifted = [&](int q, double tau, const std::vector<Cpx>& v1) -> bool {
        double min_r2_O = (M + 0.5) * (M + 0.5) + 0.25;
        double mu_O_lo = dn_sub(dn_mul(p0a, min_r2_O), 2.0);
        if (!(mu_O_lo > lam3_target + 1e-4)) return false;
        double inv_gap = up_div(1.0, dn_sub(mu_O_lo, lam3_target));
        double rd2_8 = up_div(up_mul(rd, rd), 8.0);
        struct Bd { int i, j; CIv t0, q0; };
        std::vector<Bd> bonds; bonds.reserve(4 * N);
        for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
            int i = a * M + b, x2 = 2 * a + 1, y2 = 2 * b + 1; double x = a + 0.5, y = b + 0.5;
            struct Nb { int nx2, ny2; double pc; };
            Nb nbs[4] = {{x2 + 2, y2, 0.5 * y}, {x2 - 2, y2, -0.5 * y}, {x2, y2 + 2, -0.5 * x}, {x2, y2 - 2, 0.5 * x}};
            for (auto& nb : nbs) {
                int na, nb2, r; mapQ1(nb.nx2, nb.ny2, na, nb2, r);
                if (na < M && nb2 < M) {
                    Iv s, c; iv_sincos(iv_mul(Iv(nb.pc), B0), s, c);
                    CIv t0_ = mul_omega_r({iv_mul(Iv(-0.5), c), iv_mul(Iv(-0.5), s)}, r, q);
                    CIv q0_ = {iv_mul(Iv(nb.pc), t0_.i), iv_mul(Iv(-nb.pc), t0_.r)};
                    bonds.push_back({i, na * M + nb2, t0_, q0_});
                }
            }
        }
        double p0v[2] = {p0a, p0b}, dv[2] = {d_lo, d_hi};
        std::vector<int> rp(N + 1, 0), ci; std::vector<CIv> vl;
        std::vector<std::vector<std::pair<int, CIv>>> rows(N);
        std::vector<double> Wrl((size_t)N * N), Wrh((size_t)N * N), Wil((size_t)N * N), Wih((size_t)N * N);
        for (int id = 0; id < 2; ++id) {
            Iv dd_c = iv_sub(Iv(dv[id]), Iv(d0));
            for (int ip = 0; ip < 2; ++ip) {
                Iv p0_eff = iv_sub(Iv(p0v[ip]), Iv(rd2_8));
                for (int i = 0; i < N; ++i) rows[i].clear();
                for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
                    int i = a * M + b; double x = a + 0.5, y = b + 0.5; int ext = (a == M - 1 ? 1 : 0) + (b == M - 1 ? 1 : 0);
                    Iv dg = iv_sub(iv_mul(p0_eff, iv_add(iv_sqr(Iv(x)), iv_sqr(Iv(y)))), Iv(lam3_target));
                    if (ext > 0) dg = iv_sub(dg, Iv(up_mul(0.25 * ext, inv_gap)));
                    rows[i].push_back({i, {dg, Iv(0)}});
                }
                for (auto& bd : bonds) rows[bd.j].push_back({bd.i, civ_add(bd.t0, {iv_mul(dd_c, bd.q0.r), iv_mul(dd_c, bd.q0.i)})});
                ci.clear(); vl.clear();
                std::vector<Cpx> Bmid((size_t)N * N, Cpx(0, 0));
                for (int i = 0; i < N; ++i) {
                    std::sort(rows[i].begin(), rows[i].end(), [](auto& A, auto& B) { return A.first < B.first; });
                    rp[i] = (int)ci.size();
                    for (auto& pr : rows[i]) {
                        if ((int)ci.size() > rp[i] && ci.back() == pr.first) vl.back() = civ_add(vl.back(), pr.second);
                        else { ci.push_back(pr.first); vl.push_back(pr.second); }
                    }
                    for (int p = rp[i]; p < (int)ci.size(); ++p)
                        Bmid[(size_t)i * N + ci[p]] = {0.5 * (vl[p].r.lo + vl[p].r.hi), 0.5 * (vl[p].i.lo + vl[p].i.hi)};
                }
                rp[N] = (int)ci.size();
                if (tau > 0 && !v1.empty())
                    for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j)
                        Bmid[(size_t)i * N + j] = Bmid[(size_t)i * N + j] + (v1[i] * tau) * v1[j].conj();
                std::vector<Cpx> Z; if (!untrusted_chol_inv(N, Bmid, Z)) return false;
                std::vector<CIv> u_row(N);
                if (tau > 0 && !v1.empty()) for (int j = 0; j < N; ++j) {
                    CIv acc(0, 0);
                    for (int k = 0; k <= j; ++k) acc = civ_add(acc, civ_mul({v1[k].r, -v1[k].i}, {Z[(size_t)j * N + k].r, -Z[(size_t)j * N + k].i}));
                    u_row[j] = {iv_mul(Iv(tau), acc.r), iv_mul(Iv(tau), acc.i)};
                }
                for (int k = 0; k < N; ++k) {
                    int p0k = rp[k], p1k = rp[k + 1]; CIv vk(v1.empty() ? 0 : v1[k].r, v1.empty() ? 0 : v1[k].i);
                    for (int j = 0; j < N; ++j) {
                        CIv acc(0, 0);
                        for (int p = p0k; p < p1k; ++p) { int c = ci[p]; if (c <= j) acc = civ_add(acc, civ_mul(vl[p], {Z[(size_t)j * N + c].r, -Z[(size_t)j * N + c].i})); }
                        if (tau > 0 && !v1.empty()) acc = civ_add(acc, civ_mul(vk, u_row[j]));
                        Wrl[(size_t)j * N + k] = acc.r.lo; Wrh[(size_t)j * N + k] = acc.r.hi;
                        Wil[(size_t)j * N + k] = acc.i.lo; Wih[(size_t)j * N + k] = acc.i.hi;
                    }
                }
                for (int i = 0; i < N; ++i) {
                    double rs = 0; const Cpx* Zi = &Z[(size_t)i * N];
                    for (int j = 0; j < N; ++j) {
                        double reh = (i == j) ? 1 : 0, renl = (i == j) ? -1 : 0, imh = 0, imnl = 0;
                        const double *wrl = &Wrl[(size_t)j * N], *wrh = &Wrh[(size_t)j * N], *wil = &Wil[(size_t)j * N], *wih = &Wih[(size_t)j * N];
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
            }
        }
        return true;
    };
    if (!certify_q_lam_ldl(p0a, p0b, d0, rd, M, 0, lam3_target, true) && !cong_shifted(0, 2.0 * (lam3_target - l1[0]) + 0.5, v0q[0])) return false;
    if (!certify_q_lam_ldl(p0a, p0b, d0, rd, M, 1, lam3_target, true) && !cong_shifted(1, 2.0 * (lam3_target - l1[1]) + 0.5, v0q[1])) return false;
    if (!certify_q_lam_ldl(p0a, p0b, d0, rd, M, 2, lam3_target, true) && !cong_shifted(2, 0.0, {})) return false;
    if (!certify_q_lam_ldl(p0a, p0b, d0, rd, M, 3, lam3_target, true) && !cong_shifted(3, 0.0, {})) return false;
    double lam3_lo = lam3_target;

    // Build RS bivariate polynomial for q=0 and q=1 around (t0, d0)!
    struct Mode { int j, k; };
    std::vector<Mode> modes;
    for (int s = 0; s <= Ph + Pd; ++s)
        for (int j = 0; j <= Ph; ++j) {
            int k = s - j;
            if (k >= 0 && k <= Pd && j * Pd + k * Ph <= Ph * Pd) modes.push_back({j, k});
        }
    int NM = (int)modes.size();
    std::vector<std::vector<int>> midx(Ph + 1, std::vector<int>(Pd + 1, -1));
    for (int m = 0; m < NM; ++m) midx[modes[m].j][modes[m].k] = m;

    double pc_max_global = up_mul(0.5, up_add(M + 0.5, 1.0));
    double geo_T_ratio = up_div(up_mul(pc_max_global, rd), (double)(MT + 2));
    if (!(geo_T_ratio < 0.5)) return false;
    double geo_T = up_div(1.0, dn_sub(1.0, geo_T_ratio));
    double inv_fact_MT1 = 1.0; for (int q = 1; q <= MT + 1; ++q) inv_fact_MT1 = up_div(inv_fact_MT1, (double)q);
    double rd_MT1 = 1.0; for (int q = 0; q <= MT; ++q) rd_MT1 = up_mul(rd_MT1, rd);
    double tail_T_coef = up_mul(up_mul(0.5, up_mul(rd_MT1, inv_fact_MT1)), geo_T);

    std::vector<std::vector<Cpx>> phi_q[2];
    std::vector<double> em_q[2];
    double r_norm_q[2] = {0, 0}, n_lo_q[2] = {1, 1}, sq_n_hi_q[2] = {1, 1}, E_lo_q[2] = {0, 0}, E_hi_q[2] = {0, 0};
    double norm_R2_hi_q[2] = {0, 0};
    for (int q = 0; q < 2; ++q) {
        phi_q[q].assign(NM, std::vector<Cpx>(N, Cpx(0, 0)));
        em_q[q].assign(NM, 0.0);
        phi_q[q][0] = v0q[q]; em_q[q][0] = l1[q];
        struct Bd64 { int i, j; double pc; Cpx tb; };
        struct BdIv { int i, j; double pc; CIv tb; };
        std::vector<Bd64> b64; std::vector<BdIv> bIv;
        b64.reserve(4 * N); bIv.reserve(4 * N);
        for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
            int i = a * M + b, x2 = 2 * a + 1, y2 = 2 * b + 1; double x = a + 0.5, y = b + 0.5;
            struct Nb { int nx2, ny2; double pc; };
            Nb nbs[4] = {{x2 + 2, y2, 0.5 * y}, {x2 - 2, y2, -0.5 * y}, {x2, y2 + 2, -0.5 * x}, {x2, y2 - 2, 0.5 * x}};
            for (auto& nb : nbs) {
                int na, nb2, r; mapQ1(nb.nx2, nb.ny2, na, nb2, r);
                if (na < M && nb2 < M) {
                    fesetround(FE_TONEAREST);
                    double ang = nb.pc * B0m;
                    b64.push_back({i, na * M + nb2, nb.pc, mul_omega_rc(Cpx(-0.5 * cos(ang), -0.5 * sin(ang)), r, q)});
                    fesetround(FE_UPWARD);
                    Iv s, c; iv_sincos(iv_mul(Iv(nb.pc), B0), s, c);
                    bIv.push_back({i, na * M + nb2, nb.pc, mul_omega_r({iv_mul(Iv(-0.5), c), iv_mul(Iv(-0.5), s)}, r, q)});
                }
            }
        }
        auto apply_Tm64 = [&](int m, const std::vector<Cpx>& u, std::vector<Cpx>& out_v) {
            out_v.assign(N, Cpx(0, 0));
            double invf = 1.0; for (int s = 1; s <= m; ++s) invf *= rd / s;
            Cpx im = (m % 4 == 0) ? Cpx(1, 0) : (m % 4 == 1) ? Cpx(0, -1) : (m % 4 == 2) ? Cpx(-1, 0) : Cpx(0, 1);
            for (auto& bd : b64) { double pm = invf; for (int s = 0; s < m; ++s) pm *= bd.pc; out_v[bd.j] = out_v[bd.j] + (bd.tb * im * pm) * u[bd.i]; }
        };
        auto solve_cg = [&](const std::vector<Cpx>& rhs, std::vector<Cpx>& x) {
            fesetround(FE_TONEAREST);
            auto proj = [&](std::vector<Cpx>& v) { Cpx c(0, 0); for (int i = 0; i < N; ++i) c = c + phi_q[q][0][i].conj() * v[i]; for (int i = 0; i < N; ++i) v[i] = v[i] - phi_q[q][0][i] * c; };
            std::vector<Cpx> b = rhs; proj(b); x.assign(N, Cpx(0, 0)); std::vector<Cpx> r = b, p = r, Ap(N);
            double rr = 0; for (int i = 0; i < N; ++i) rr += r[i].norm2();
            for (int it = 0; it < 700 && rr > 1e-30; ++it) {
                for (int i = 0; i < N; ++i) { Cpx s(0, 0); for (auto& pr : adj[q][i]) s = s + pr.second * p[pr.first]; Ap[i] = s - p[i] * em_q[q][0]; }
                proj(Ap);
                double pAp = 0; for (int i = 0; i < N; ++i) pAp += (p[i].conj() * Ap[i]).r;
                if (!(pAp > 1e-30)) break;
                double al = rr / pAp; for (int i = 0; i < N; ++i) { x[i] = x[i] + p[i] * al; r[i] = r[i] - Ap[i] * al; }
                double rr2 = 0; for (int i = 0; i < N; ++i) rr2 += r[i].norm2(); double bt = rr2 / rr; rr = rr2;
                for (int i = 0; i < N; ++i) p[i] = r[i] + p[i] * bt;
            }
            proj(x); fesetround(FE_UPWARD);
        };
        fesetround(FE_TONEAREST);
        std::vector<Cpx> tmp;
        for (int m = 1; m < NM; ++m) {
            int j = modes[m].j, k = modes[m].k;
            std::vector<Cpx> rhs(N, Cpx(0, 0));
            if (j > 0 && midx[j - 1][k] >= 0) {
                const auto& u = phi_q[q][midx[j - 1][k]];
                for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) { int i = a * M + b; double x = a + 0.5, y = b + 0.5; rhs[i] = rhs[i] - u[i] * (eta0 * (x * x + y * y)); }
            }
            for (int s = 1; s <= std::min(k, MT); ++s) if (midx[j][k - s] >= 0) {
                apply_Tm64(s, phi_q[q][midx[j][k - s]], tmp);
                for (int i = 0; i < N; ++i) rhs[i] = rhs[i] - tmp[i];
            }
            for (int m2 = 1; m2 < m; ++m2) {
                int j2 = modes[m2].j, k2 = modes[m2].k;
                if (j2 <= j && k2 <= k && midx[j - j2][k - k2] >= 0) {
                    const auto& u = phi_q[q][midx[j - j2][k - k2]];
                    for (int i = 0; i < N; ++i) rhs[i] = rhs[i] + u[i] * em_q[q][m2];
                }
            }
            Cpx ip(0, 0); for (int i = 0; i < N; ++i) ip = ip + phi_q[q][0][i].conj() * rhs[i];
            em_q[q][m] = -ip.r;
            for (int i = 0; i < N; ++i) rhs[i] = rhs[i] + phi_q[q][0][i] * em_q[q][m];
            solve_cg(rhs, phi_q[q][m]);
            fesetround(FE_TONEAREST);
        }
        fesetround(FE_UPWARD);

        auto apply_TmIv = [&](int m, const std::vector<Cpx>& u, std::vector<CIv>& out_v) {
            Iv fac(1.0); for (int s = 1; s <= m; ++s) fac = iv_div(iv_mul(fac, Iv(rd)), Iv((double)s));
            for (auto& bd : bIv) {
                Iv pm = fac; for (int s = 0; s < m; ++s) pm = iv_mul(pm, Iv(bd.pc));
                CIv w; int m4 = m % 4;
                if (m4 == 0) w = bd.tb; else if (m4 == 1) w = {bd.tb.i, iv_neg(bd.tb.r)};
                else if (m4 == 2) w = {iv_neg(bd.tb.r), iv_neg(bd.tb.i)}; else w = {iv_neg(bd.tb.i), bd.tb.r};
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
        double r_max = 0.0;
        for (int a = 0; a <= AR; ++a) for (int b = 0; b <= BR; ++b) {
            if (rcoef[a][b].empty()) continue;
            double s2 = 0; for (int i = 0; i < N; ++i) { double ar = iv_abs_hi(rcoef[a][b][i].r), ai = iv_abs_hi(rcoef[a][b][i].i); s2 = up_add(s2, up_add(up_mul(ar, ar), up_mul(ai, ai))); }
            r_max = up_add(r_max, up_sqrt(s2));
        }
        double sum_n = 0, sum_r4 = 0, sp_tot = 0, tT_tot = 0;
        for (int m = 0; m < NM; ++m) {
            const auto& u = phi_q[q][m];
            double n2 = 0, r4 = 0, sp2 = 0, tT2 = 0;
            for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
                int i = a * M + b; double u2 = up_add(up_mul(u[i].r, u[i].r), up_mul(u[i].i, u[i].i));
                double x = a + 0.5, y = b + 0.5, r2 = x * x + y * y;
                n2 = up_add(n2, u2); r4 = up_add(r4, up_mul(up_mul(r2, r2), u2));
                int ext = (a == M - 1 ? 1 : 0) + (b == M - 1 ? 1 : 0); if (ext > 0) sp2 = up_add(sp2, up_mul(0.25 * ext, u2));
                double pc_hi = up_mul(0.5, up_add(std::max(x, y), 1.5)), pcp = 1.0; for (int s = 0; s <= MT; ++s) pcp = up_mul(pcp, pc_hi);
                double Di = up_mul(4.0, pcp); tT2 = up_add(tT2, up_mul(up_mul(Di, Di), u2));
            }
            sum_n = up_add(sum_n, up_sqrt(n2)); sum_r4 = up_add(sum_r4, up_sqrt(r4));
            sp_tot = up_add(sp_tot, up_sqrt(sp2)); tT_tot = up_add(tT_tot, up_mul(tail_T_coef, up_sqrt(tT2)));
        }
        r_max = up_add(r_max, up_add(sp_tot, tT_tot));
        // Norm lower bound (conservative triangle inequality on cross terms)
        double n00 = 0; for (int i = 0; i < N; ++i) n00 = dn_add(n00, dn_add(dn_mul(phi_q[q][0][i].r, phi_q[q][0][i].r), dn_mul(phi_q[q][0][i].i, phi_q[q][0][i].i)));
        double n00_hi = 0; for (int i = 0; i < N; ++i) n00_hi = up_add(n00_hi, up_add(up_mul(phi_q[q][0][i].r, phi_q[q][0][i].r), up_mul(phi_q[q][0][i].i, phi_q[q][0][i].i)));
        double sum_other = 0; for (int m = 1; m < NM; ++m) { double s2 = 0; for (int i = 0; i < N; ++i) s2 = up_add(s2, up_add(up_mul(phi_q[q][m][i].r, phi_q[q][m][i].r), up_mul(phi_q[q][m][i].i, phi_q[q][m][i].i))); sum_other = up_add(sum_other, up_sqrt(s2)); }
        double sq_n_lo = dn_sub(dn_sqrt(n00), sum_other);
        double sq_n_hi = up_add(up_sqrt(n00_hi), sum_other);
        if (!(sq_n_lo > 0.5)) return false;
        n_lo_q[q] = dn_mul(sq_n_lo, sq_n_lo);
        sq_n_hi_q[q] = sq_n_hi;
        r_norm_q[q] = up_div(r_max, sq_n_lo);
        E_lo_q[q] = em_q[q][0]; E_hi_q[q] = em_q[q][0];
        for (int m = 1; m < NM; ++m) { E_lo_q[q] = dn_sub(E_lo_q[q], std::abs(em_q[q][m])); E_hi_q[q] = up_add(E_hi_q[q], std::abs(em_q[q][m])); }
        norm_R2_hi_q[q] = up_div(sum_r4, sq_n_lo);
    }

    // Evaluate min(tilde_E_1(x,y) - tilde_E_0(x,y)) on 16x8 subboxes of [-1,1]^2!
    double gap_tilde_lo = 1e99;
    const int NX = 16, NY = 8;
    for (int ix = 0; ix < NX; ++ix) {
        Iv x(dn_add(-1.0, dn_mul(2.0, dn_div((double)ix, (double)NX))),
             up_add(-1.0, up_mul(2.0, up_div((double)(ix + 1), (double)NX))));
        Iv xp[20]; xp[0] = Iv(1.0); for (int a = 1; a <= Ph; ++a) xp[a] = iv_mul(xp[a - 1], x);
        for (int iy = 0; iy < NY; ++iy) {
            Iv y(dn_add(-1.0, dn_mul(2.0, dn_div((double)iy, (double)NY))),
                 up_add(-1.0, up_mul(2.0, up_div((double)(iy + 1), (double)NY))));
            Iv yp[20]; yp[0] = Iv(1.0); for (int b = 1; b <= Pd; ++b) yp[b] = iv_mul(yp[b - 1], y);
            Iv diff(0.0);
            for (int m = 0; m < NM; ++m)
                diff = iv_add(diff, iv_mul(Iv(em_q[1][m] - em_q[0][m]), iv_mul(xp[modes[m].j], yp[modes[m].k])));
            if (diff.lo < gap_tilde_lo) gap_tilde_lo = diff.lo;
        }
    }
    double g0_lo = dn_sub(gap_tilde_lo, up_add(r_norm_q[0], r_norm_q[1]));
    double g3_lo = dn_sub(lam3_lo, up_add(std::max(E_hi_q[0], E_hi_q[1]), std::max(r_norm_q[0], r_norm_q[1])));
    if (!(g0_lo > 0.0 && g3_lo > 0.02)) return false;

    // Enclose v_lo on [-1,1]^2 conservatively via K1(0,0) minus sum of other mode pairs + eps_psi!
    double eps_psi0 = up_mul(up_sqrt(2.0), up_div(r_norm_q[0], g3_lo));
    double eps_psi1 = up_mul(up_sqrt(2.0), up_div(r_norm_q[1], g3_lo));
    double norm_R2_hi = std::max(norm_R2_hi_q[0], norm_R2_hi_q[1]);
    double Eabs = up_add(std::max(std::abs(E_lo_q[0]), std::abs(E_hi_q[1])) + 0.2, t_norm_ub_from_dhi(d_hi));
    double eps_R2 = up_div(up_add(up_mul(2.0, std::max(r_norm_q[0], r_norm_q[1])), up_mul(Eabs, std::max(eps_psi0, eps_psi1))), p0a);
    double eps_R1 = up_sqrt(up_mul(std::max(eps_psi0, eps_psi1), eps_R2));

    auto mode_K1 = [&](int m1, int m2) -> CIv {
        CIv acc(0, 0);
        const auto& u1 = phi_q[1][m1]; const auto& u2 = phi_q[0][m2];
        for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
            int i = a * M + b; double x = a + 0.5, y = b + 0.5;
            acc = civ_add(acc, civ_mul({u1[i].r, -u1[i].i}, civ_mul({x, -y}, {u2[i].r, u2[i].i})));
        }
        return acc;
    };
    CIv K00 = mode_K1(0, 0);
    double K_rem = 0.0;
    for (int m1 = 0; m1 < NM; ++m1) for (int m2 = 0; m2 < NM; ++m2) if (m1 > 0 || m2 > 0) {
        CIv Km = mode_K1(m1, m2);
        K_rem = up_add(K_rem, up_sqrt(up_add(up_mul(iv_abs_hi(Km.r), iv_abs_hi(Km.r)), up_mul(iv_abs_hi(Km.i), iv_abs_hi(Km.i)))));
    }
    double kr0 = K00.r.lo > 0 ? K00.r.lo : (K00.r.hi < 0 ? -K00.r.hi : 0);
    double ki0 = K00.i.lo > 0 ? K00.i.lo : (K00.i.hi < 0 ? -K00.i.hi : 0);
    double v_raw_lo = dn_sub(dn_sqrt(dn_add(dn_mul(kr0, kr0), dn_mul(ki0, ki0))), K_rem);
    double v_scale_lo = dn_div(p0a, up_mul(sq_n_hi_q[0], sq_n_hi_q[1]));
    double v_err = up_add(up_mul(up_mul(2.0, std::max(eps_psi0, eps_psi1)), up_mul(up_mul(up_sqrt(2.0), p0b), norm_R2_hi)),
                          up_mul(up_mul(2.0, p0b), up_mul(std::max(eps_psi0, eps_psi1), eps_R1)));
    double v_lo = dn_sub(dn_mul(v_scale_lo, std::max(0.0, v_raw_lo)), v_err);
    double v_hi = up_add(up_mul(p0b, up_mul(up_sqrt(2.0), norm_R2_hi)), v_err);
    if (!(v_lo > 0.0)) return false;

    // Exact kappa-Schur on [d_lo, d_hi], |kappa_j| <= rk!
    double t_ub2 = t_norm_ub_from_dhi(d_hi);
    double E1_hi_all = up_add(E_hi_q[1], r_norm_q[1]);
    double E2p2 = std::max(0.0, up_add(E1_hi_all + 0.05, t_ub2));
    double rk = 0.08;
    for (int it = 0; it < 30; ++it) {
        double rk_eucl = up_mul(up_sqrt(2.0), rk);
        double g_eta = dn_sub(lam3_lo, up_add(E1_hi_all, up_mul(v_hi, rk_eucl)));
        if (!(g_eta > 0.3 * g3_lo)) { rk *= 0.85; continue; }
        double C_lin = up_div(up_sqrt(up_add(1.0, up_div(E2p2, g_eta))), dn_mul(ha, dn_sqrt(g_eta)));
        double theta_K = up_mul(C_lin, up_mul(up_mul(2.0, p0b), rk_eucl));
        if (!(theta_K < 0.62)) { rk *= 0.85; continue; }
        double C2 = up_div(up_mul(up_mul(2.0, up_mul(p0b, p0b)), up_add(norm_R2_hi, eps_R2)), g_eta);
        double alpha_k = up_mul(up_div(theta_K, dn_sub(1.0, theta_K)), up_mul(C2, rk_eucl));
        if (alpha_k < 0.65 * v_lo) {
            double v_eff = dn_sub(v_lo, alpha_k);
            double gperp = dn_mul(dn_sub(1.0, theta_K), g_eta);
            double M_S = up_add(1.0, up_div(up_mul(up_mul(2.0, up_mul(p0b, p0b)), up_add(norm_R2_hi, eps_R2)), dn_mul(gperp, gperp)));
            double g_min = std::min(dn_mul(0.25, g0_lo), dn_mul(v_eff, dn_sqrt(dn_div(dn_mul(0.25, g0_lo), C2))));
            double gap_cert = dn_mul(dn_div(2.0, M_S), g_min);
            if (gap_cert > 0.0) {
                out = {2, (uint8_t)M, (uint8_t)Ph, (uint8_t)Pd, ha, hb, p0a, p0b, d_lo, d_hi, rk, v_lo, g0_lo, g3_lo, gap_cert};
                return true;
            }
        }
        rk *= 0.85;
    }
    return false;
}

// ===================== STAGE 2A: 4D AFFINE CONVEXITY (16 CORNERS) =====================
struct BoxP { double p0a, p0b, p1a, p1b, p2a, p2b, da, db; };
struct BoxK { double p0a, p0b, k1a, k1b, k2a, k2b, da, db; };

static inline BoxP boxk_to_boxp(const BoxK& bk) {
    // Since -0.5 <= k1a <= k1b <= 0 and 0 < p0a <= p0b:
    // min(p0 * k) = p0b * k_a (dn_mul), max(p0 * k) = p0a * k_b (up_mul)!
    return {bk.p0a, bk.p0b,
            dn_mul(bk.p0b, bk.k1a), up_mul(bk.p0a, bk.k1b),
            dn_mul(bk.p0b, bk.k2a), up_mul(bk.p0a, bk.k2b),
            bk.da, bk.db};
}

static bool try_certify_box_affine(const BoxP& bx, int M, double& gap_lo_out, bool& need_larger_M,
                                   bool allow_cong, bool& used_cong_out, int32_t& drop_out) {
    need_larger_M = false;
    used_cong_out = false;
    drop_out = -1;
    int L = 2 * M, N = L * L;
    double p0m = 0.5 * (bx.p0a + bx.p0b);
    double p1m = 0.5 * (bx.p1a + bx.p1b);
    double p2m = 0.5 * (bx.p2a + bx.p2b);
    double d0  = 0.5 * (bx.da + bx.db);
    double dd  = std::max(up_sub(bx.db, d0), up_sub(d0, bx.da));
    double dd2_8 = up_div(up_mul(dd, dd), 8.0);
    Iv B0 = iv_sub(IV_PI, Iv(d0));

    double p_kmax = std::max({std::abs(bx.p1a), std::abs(bx.p1b), std::abs(bx.p2a), std::abs(bx.p2b)});
    double kmax = up_div(p_kmax, bx.p0a);
    double ext_dist = dn_sub(M + 0.5, kmax);
    if (!(ext_dist > 0.5)) return false;
    double ext_r2_lo = dn_sub(dn_mul(ext_dist, ext_dist), up_mul(2.0, up_mul(kmax, kmax)));
    if (!(ext_r2_lo > 0.0)) return false;
    double mu_O_min = dn_sub(dn_mul(bx.p0a, ext_r2_lo), 2.0);

    std::vector<CIv> T_h(N), Q_h(N), T_v(N), Q_v(N);
    std::vector<double> Xv(N), Yv(N), R2v(N);
    for (int ix = 0; ix < L; ++ix) {
        double x = (ix - M) + 0.5;
        for (int iy = 0; iy < L; ++iy) {
            double y = (iy - M) + 0.5;
            int i = ix * L + iy;
            Xv[i] = x; Yv[i] = y; R2v[i] = x * x + y * y;
            if (ix + 1 < L) {
                Iv s, c;
                iv_sincos(iv_mul(Iv(-0.5 * y), B0), s, c);
                T_h[i] = {iv_mul(Iv(-0.5), c), iv_mul(Iv(-0.5), s)};
                Q_h[i] = {iv_mul(Iv(-0.5 * y), T_h[i].i), iv_mul(Iv(0.5 * y), T_h[i].r)};
            }
            if (iy + 1 < L) {
                Iv s, c;
                iv_sincos(iv_mul(Iv(0.5 * x), B0), s, c);
                T_v[i] = {iv_mul(Iv(-0.5), c), iv_mul(Iv(-0.5), s)};
                Q_v[i] = {iv_mul(Iv(0.5 * x), T_v[i].i), iv_mul(Iv(-0.5 * x), T_v[i].r)};
            }
        }
    }
    SparseH A_mid;
    A_mid.N = N;
    A_mid.row_ptr.assign(N + 1, 0);
    A_mid.col_idx.reserve(5 * N);
    A_mid.mid.reserve(5 * N);
    for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
        int i = ix * L + iy;
        A_mid.row_ptr[i] = (int)A_mid.col_idx.size();
        auto pm = [&](int col, Cpx v) { A_mid.col_idx.push_back(col); A_mid.mid.push_back(v); };
        if (ix > 0) { CIv t = T_h[i - L]; pm(i - L, {0.5 * (t.r.lo + t.r.hi), -0.5 * (t.i.lo + t.i.hi)}); }
        if (iy > 0) { CIv t = T_v[i - 1]; pm(i - 1, {0.5 * (t.r.lo + t.r.hi), -0.5 * (t.i.lo + t.i.hi)}); }
        pm(i, {p0m * R2v[i] - 2.0 * p1m * Xv[i] - 2.0 * p2m * Yv[i], 0.0});
        if (iy + 1 < L) { CIv t = T_v[i]; pm(i + 1, {0.5 * (t.r.lo + t.r.hi), 0.5 * (t.i.lo + t.i.hi)}); }
        if (ix + 1 < L) { CIv t = T_h[i]; pm(i + L, {0.5 * (t.r.lo + t.r.hi), 0.5 * (t.i.lo + t.i.hi)}); }
    }
    A_mid.row_ptr[N] = (int)A_mid.col_idx.size();

    double lam1_m, lam2_m;
    std::vector<Cpx> v1;
    untrusted_lowest2_banded_si(A_mid, L, -2.1 - (p1m * p1m + p2m * p2m) / p0m, lam1_m, lam2_m, v1);
    double gap_est = lam2_m - lam1_m;
    if (!(gap_est > 1e-12)) return false;

    int drop_idx = 0;
    double best_p = -1.0, bdry_norm2 = 0.0;
    for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
        int i = ix * L + iy;
        double p = v1[i].norm2();
        if (p > best_p) { best_p = p; drop_idx = i; }
        int ext_deg = (ix == 0 || ix == L - 1 ? 1 : 0) + (iy == 0 || iy == L - 1 ? 1 : 0);
        if (ext_deg > 0) bdry_norm2 += (0.25 * ext_deg) * p;
    }
    if (mu_O_min <= lam2_m + 1e-3 || bdry_norm2 / std::max(1e-6, mu_O_min - lam2_m) > 0.08 * gap_est) {
        need_larger_M = true;
        return false;
    }

    Iv n2(0.0), sum_R2(0.0), sum_X(0.0), sum_Y(0.0), sum_T0(0.0), sum_Q0(0.0);
    for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
        int i = ix * L + iy;
        Iv vi2 = iv_add(iv_sqr(Iv(v1[i].r)), iv_sqr(Iv(v1[i].i)));
        n2 = iv_add(n2, vi2);
        sum_R2 = iv_add(sum_R2, iv_mul(Iv(R2v[i]), vi2));
        sum_X  = iv_add(sum_X,  iv_mul(Iv(Xv[i]), vi2));
        sum_Y  = iv_add(sum_Y,  iv_mul(Iv(Yv[i]), vi2));
        CIv vi_c(v1[i].r, -v1[i].i);
        if (ix + 1 < L) {
            CIv ip = civ_mul(vi_c, {v1[i + L].r, v1[i + L].i});
            sum_T0 = iv_add(sum_T0, iv_mul(Iv(2.0), civ_mul(T_h[i], ip).r));
            sum_Q0 = iv_add(sum_Q0, iv_mul(Iv(2.0), civ_mul(Q_h[i], ip).r));
        }
        if (iy + 1 < L) {
            CIv ip = civ_mul(vi_c, {v1[i + 1].r, v1[i + 1].i});
            sum_T0 = iv_add(sum_T0, iv_mul(Iv(2.0), civ_mul(T_v[i], ip).r));
            sum_Q0 = iv_add(sum_Q0, iv_mul(Iv(2.0), civ_mul(Q_v[i], ip).r));
        }
    }
    Iv c_R2 = iv_div(sum_R2, n2);
    Iv c_X  = iv_div(iv_mul(Iv(-2.0), sum_X), n2);
    Iv c_Y  = iv_div(iv_mul(Iv(-2.0), sum_Y), n2);
    Iv c_T0 = iv_add(iv_div(sum_T0, n2), iv_mul(Iv(dd2_8), c_R2));
    Iv c_Q0 = iv_div(sum_Q0, n2);

    double u_p0 = 0.5 * (c_R2.lo + c_R2.hi), u_p1 = 0.5 * (c_X.lo + c_X.hi);
    double u_p2 = 0.5 * (c_Y.lo + c_Y.hi), u_d = 0.5 * (c_Q0.lo + c_Q0.hi), u_0m = 0.5 * (c_T0.lo + c_T0.hi);
    double r_p0 = std::max(up_sub(c_R2.hi, u_p0), up_sub(u_p0, c_R2.lo));
    double r_p1 = std::max(up_sub(c_X.hi, u_p1), up_sub(u_p1, c_X.lo));
    double r_p2 = std::max(up_sub(c_Y.hi, u_p2), up_sub(u_p2, c_Y.lo));
    double r_d  = std::max(up_sub(c_Q0.hi, u_d), up_sub(u_d, c_Q0.lo));
    double r_0  = std::max(up_sub(c_T0.hi, u_0m), up_sub(u_0m, c_T0.lo));
    double eps_aff = up_add(r_0, up_add(
        up_add(up_mul(r_p0, bx.p0b), up_mul(r_p1, std::max(std::abs(bx.p1a), std::abs(bx.p1b)))),
        up_add(up_mul(r_p2, std::max(std::abs(bx.p2a), std::abs(bx.p2b))), up_mul(r_d, dd))));
    double u_0 = up_add(u_0m, eps_aff);

    double p0v[2] = {bx.p0a, bx.p0b}, p1v[2] = {bx.p1a, bx.p1b}, p2v[2] = {bx.p2a, bx.p2b}, dv[2] = {bx.da, bx.db};
    double L0_max = -1e99;
    Iv L0_corner[16];
    for (int c = 0; c < 16; ++c) {
        Iv dd_c = iv_sub(Iv(dv[(c >> 3) & 1]), Iv(d0));
        Iv val = iv_add(Iv(u_0), iv_add(
            iv_add(iv_mul(Iv(u_p0), Iv(p0v[(c >> 0) & 1])), iv_mul(Iv(u_p1), Iv(p1v[(c >> 1) & 1]))),
            iv_add(iv_mul(Iv(u_p2), Iv(p2v[(c >> 2) & 1])), iv_mul(Iv(u_d), dd_c))));
        L0_corner[c] = val;
        if (val.hi > L0_max) L0_max = val.hi;
    }

    int Ns = N - 1;
    std::vector<Iv> D_buf(Ns);
    std::vector<CIv> L_buf((size_t)Ns * L);
    auto map_idx = [&](int old_i) -> int { return (old_i == drop_idx) ? -1 : ((old_i > drop_idx) ? old_i - 1 : old_i); };

    for (double frac : {0.35, 0.15, 0.05}) {
        double g = frac * gap_est;
        double Lam_max = up_add(L0_max, g);
        if (!(Lam_max < mu_O_min - 1e-4)) continue;
        double gamma_pen = up_div(1.0, dn_sub(mu_O_min, Lam_max));
        bool all_ok = true;
        for (int id = 0; id < 2 && all_ok; ++id) {
            Iv dd_c = iv_sub(Iv(dv[id]), Iv(d0));
            std::vector<CIv> off_h(N), off_v(N);
            for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
                int i = ix * L + iy;
                if (ix + 1 < L) off_h[i] = civ_add(T_h[i], {iv_mul(dd_c, Q_h[i].r), iv_mul(dd_c, Q_h[i].i)});
                if (iy + 1 < L) off_v[i] = civ_add(T_v[i], {iv_mul(dd_c, Q_v[i].r), iv_mul(dd_c, Q_v[i].i)});
            }
            for (int ip = 0; ip < 8 && all_ok; ++ip) {
                int c = ip | (id << 3);
                double p0 = p0v[(ip >> 0) & 1], p1 = p1v[(ip >> 1) & 1], p2 = p2v[(ip >> 2) & 1];
                Iv Lam_c = iv_add(L0_corner[c], Iv(g));
                std::fill(L_buf.begin(), L_buf.end(), CIv(0.0, 0.0));
                for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
                    int old_i = ix * L + iy, i = map_idx(old_i);
                    if (i < 0) continue;
                    int ext_deg = (ix == 0 || ix == L - 1 ? 1 : 0) + (iy == 0 || iy == L - 1 ? 1 : 0);
                    Iv p0_eff = iv_sub(Iv(p0), Iv(dd2_8));
                    Iv diag = iv_sub(iv_sub(iv_sub(iv_mul(p0_eff, Iv(R2v[old_i])), iv_mul(Iv(2.0 * p1), Iv(Xv[old_i]))),
                                            iv_mul(Iv(2.0 * p2), Iv(Yv[old_i]))), Lam_c);
                    if (ext_deg > 0) diag = iv_sub(diag, Iv(up_mul(0.25 * ext_deg, gamma_pen)));
                    D_buf[i] = diag;
                    if (ix > 0) { int j = map_idx(old_i - L); if (j >= 0) L_buf[(size_t)j * L + (i - j - 1)] = civ_conj(off_h[old_i - L]); }
                    if (iy > 0) { int j = map_idx(old_i - 1); if (j >= 0) L_buf[(size_t)j * L + (i - j - 1)] = civ_conj(off_v[old_i - 1]); }
                }
                int nb_ = 0; if (!certify_banded_ldl_rump_inertia(Ns, L, D_buf, L_buf, 0, nb_, 1e-9) && !certify_banded_ldl_packed(Ns, L, D_buf, L_buf)) all_ok = false;
            }
        }
        if (all_ok) { gap_lo_out = g; drop_out = drop_idx; used_cong_out = false; return true; }
    }

    if (allow_cong && M <= 8) {
        double g = 0.15 * gap_est;
        double Lam_max = up_add(L0_max, g);
        if (Lam_max < mu_O_min - 1e-4) {
            double gamma_pen = up_div(1.0, dn_sub(mu_O_min, Lam_max));
            double tau = std::max(0.05, 4.0 * gap_est);
            bool all_ok = true;
            for (int id = 0; id < 2 && all_ok; ++id) {
                Iv dd_c = iv_sub(Iv(dv[id]), Iv(d0));
                std::vector<CIv> off_h(N), off_v(N);
                for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
                    int i = ix * L + iy;
                    if (ix + 1 < L) off_h[i] = civ_add(T_h[i], {iv_mul(dd_c, Q_h[i].r), iv_mul(dd_c, Q_h[i].i)});
                    if (iy + 1 < L) off_v[i] = civ_add(T_v[i], {iv_mul(dd_c, Q_v[i].r), iv_mul(dd_c, Q_v[i].i)});
                }
                for (int ip = 0; ip < 8 && all_ok; ++ip) {
                    int c = ip | (id << 3);
                    double p0 = p0v[(ip >> 0) & 1], p1 = p1v[(ip >> 1) & 1], p2 = p2v[(ip >> 2) & 1];
                    Iv Lam_c = iv_add(L0_corner[c], Iv(g));
                    SparseH Sc; Sc.N = N; Sc.row_ptr.assign(N + 1, 0);
                    Sc.col_idx.reserve(5 * N); Sc.val.reserve(5 * N); Sc.mid.reserve(5 * N);
                    for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
                        int i = ix * L + iy;
                        Sc.row_ptr[i] = (int)Sc.col_idx.size();
                        auto pc = [&](int col, CIv v) {
                            Sc.col_idx.push_back(col); Sc.val.push_back(v);
                            Sc.mid.push_back({0.5 * (v.r.lo + v.r.hi), 0.5 * (v.i.lo + v.i.hi)});
                        };
                        if (ix > 0) pc(i - L, civ_conj(off_h[i - L]));
                        if (iy > 0) pc(i - 1, civ_conj(off_v[i - 1]));
                        int ext_deg = (ix == 0 || ix == L - 1 ? 1 : 0) + (iy == 0 || iy == L - 1 ? 1 : 0);
                        Iv p0_eff = iv_sub(Iv(p0), Iv(dd2_8));
                        Iv diag = iv_sub(iv_sub(iv_sub(iv_mul(p0_eff, Iv(R2v[i])), iv_mul(Iv(2.0 * p1), Iv(Xv[i]))),
                                                iv_mul(Iv(2.0 * p2), Iv(Yv[i]))), Lam_c);
                        if (ext_deg > 0) diag = iv_sub(diag, Iv(up_mul(0.25 * ext_deg, gamma_pen)));
                        pc(i, {diag, Iv(0.0)});
                        if (iy + 1 < L) pc(i + 1, off_v[i]);
                        if (ix + 1 < L) pc(i + L, off_h[i]);
                    }
                    Sc.row_ptr[N] = (int)Sc.col_idx.size();
                    double nub = 999.0;
                    if (!certify_spd_congruence(Sc, tau, v1, nub)) all_ok = false;
                }
            }
            if (all_ok) { gap_lo_out = g; drop_out = -1; used_cong_out = true; return true; }
        }
    }
    return false;
}

// ===================== STAGE 2B: EXACT 2D-SCHUR (WITH <z, T2 v> + ||W_perp z||^2) =====================
static bool try_certify_2dschur(const BoxK& bx, int M, double& gap_lo_out, double& lam3_used_out,
                                double lam3_override = 0.0) {
    int L = 2 * M, N = L * L;
    double t0 = 0.5 * (bx.p0a + bx.p0b);
    double eta0 = std::max(up_sub(bx.p0b, t0), up_sub(t0, bx.p0a));
    double k10 = 0.5 * (bx.k1a + bx.k1b), rk1 = std::max(up_sub(bx.k1b, k10), up_sub(k10, bx.k1a));
    double k20 = 0.5 * (bx.k2a + bx.k2b), rk2 = std::max(up_sub(bx.k2b, k20), up_sub(k20, bx.k2a));
    double d0  = 0.5 * (bx.da + bx.db),   rd  = std::max(up_sub(bx.db, d0), up_sub(d0, bx.da));
    double k0_abs = up_sqrt(up_add(up_mul(k10, k10), up_mul(k20, k20)));
    double rk_eucl = up_sqrt(up_add(up_mul(rk1, rk1), up_mul(rk2, rk2)));
    double umax[4] = {eta0, up_mul(up_mul(2.0, bx.p0b), rk1), up_mul(up_mul(2.0, bx.p0b), rk2), rd};
    Iv B0 = iv_sub(IV_PI, Iv(d0));

    std::vector<CIv> th(N), tv(N), qh(N), qv(N), t2h(N), t2v(N);
    std::vector<Cpx> thm(N), tvm(N);
    std::vector<double> diagm(N);
    for (int ix = 0; ix < L; ++ix) {
        double xo = (ix - M) + 0.5, x = xo - k10;
        for (int iy = 0; iy < L; ++iy) {
            double yo = (iy - M) + 0.5, y = yo - k20;
            int i = ix * L + iy;
            diagm[i] = t0 * (x * x + y * y);
            if (ix + 1 < L) {
                double pc = -0.5 * yo;
                Iv s, c; iv_sincos(iv_mul(Iv(pc), B0), s, c);
                th[i] = {iv_mul(Iv(-0.5), c), iv_mul(Iv(-0.5), s)};
                qh[i] = {iv_mul(Iv(pc), th[i].i), iv_mul(Iv(-pc), th[i].r)};
                t2h[i] = {iv_mul(Iv(-pc * pc), th[i].r), iv_mul(Iv(-pc * pc), th[i].i)};
                thm[i] = {0.5 * (th[i].r.lo + th[i].r.hi), 0.5 * (th[i].i.lo + th[i].i.hi)};
            }
            if (iy + 1 < L) {
                double pc = 0.5 * xo;
                Iv s, c; iv_sincos(iv_mul(Iv(pc), B0), s, c);
                tv[i] = {iv_mul(Iv(-0.5), c), iv_mul(Iv(-0.5), s)};
                qv[i] = {iv_mul(Iv(pc), tv[i].i), iv_mul(Iv(-pc), tv[i].r)};
                t2v[i] = {iv_mul(Iv(-pc * pc), tv[i].r), iv_mul(Iv(-pc * pc), tv[i].i)};
                tvm[i] = {0.5 * (tv[i].r.lo + tv[i].r.hi), 0.5 * (tv[i].i.lo + tv[i].i.hi)};
            }
        }
    }

    double e0m, e1m, e2m;
    std::vector<Cpx> v[2];
    {
        fesetround(FE_TONEAREST);
        int m = std::min(N, 120);
        std::vector<std::vector<Cpx>> Q(m, std::vector<Cpx>(N));
        std::vector<double> al(m, 0), be(m, 0);
        double n2 = 0;
        for (int i = 0; i < N; ++i) {
            Q[0][i] = Cpx(1.0 / (1 + 0.07 * ((i * 37) % 19)), 0.13 / (1 + 0.11 * ((i * 53) % 23)));
            n2 += Q[0][i].norm2();
        }
        double invn = 1.0 / std::sqrt(n2);
        for (int i = 0; i < N; ++i) Q[0][i] = Q[0][i] * invn;
        std::vector<Cpx> w(N);
        int am = m;
        for (int j = 0; j < m; ++j) {
            for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
                int i = ix * L + iy;
                Cpx s = Q[j][i] * diagm[i];
                if (ix > 0) s = s + thm[i - L].conj() * Q[j][i - L];
                if (ix + 1 < L) s = s + thm[i] * Q[j][i + L];
                if (iy > 0) s = s + tvm[i - 1].conj() * Q[j][i - 1];
                if (iy + 1 < L) s = s + tvm[i] * Q[j][i + 1];
                w[i] = s;
            }
            double a = 0;
            for (int i = 0; i < N; ++i) a += (Q[j][i].conj() * w[i]).r;
            al[j] = a;
            if (j + 1 == m) break;
            for (int i = 0; i < N; ++i) {
                w[i] = w[i] - Q[j][i] * a;
                if (j > 0) w[i] = w[i] - Q[j - 1][i] * be[j - 1];
            }
            for (int p = 0; p < 2; ++p)
                for (int k = 0; k <= j; ++k) {
                    Cpx d(0, 0);
                    for (int i = 0; i < N; ++i) d = d + Q[k][i].conj() * w[i];
                    for (int i = 0; i < N; ++i) w[i] = w[i] - Q[k][i] * d;
                }
            double b2 = 0;
            for (int i = 0; i < N; ++i) b2 += w[i].norm2();
            double b = std::sqrt(b2);
            if (b < 1e-14) { am = j + 1; break; }
            be[j] = b;
            double ib = 1.0 / b;
            for (int i = 0; i < N; ++i) Q[j + 1][i] = w[i] * ib;
        }
        std::vector<double> d(al.begin(), al.begin() + am), e(be.begin(), be.begin() + am), V;
        tridiag_ql(am, d, e, V);
        std::vector<int> ord(am);
        for (int i = 0; i < am; ++i) ord[i] = i;
        std::sort(ord.begin(), ord.end(), [&](int a, int b) { return d[a] < d[b]; });
        e0m = d[ord[0]]; e1m = d[ord[1]]; e2m = d[ord[2]];
        for (int a = 0; a < 2; ++a) {
            v[a].assign(N, Cpx(0, 0));
            for (int j = 0; j < am; ++j)
                for (int i = 0; i < N; ++i) v[a][i] = v[a][i] + Q[j][i] * V[(size_t)j * am + ord[a]];
        }
        double vn = 0; for (int i = 0; i < N; ++i) vn += v[0][i].norm2();
        vn = 1 / std::sqrt(vn); for (int i = 0; i < N; ++i) v[0][i] = v[0][i] * vn;
        Cpx ov(0, 0); for (int i = 0; i < N; ++i) ov = ov + v[0][i].conj() * v[1][i];
        for (int i = 0; i < N; ++i) v[1][i] = v[1][i] - v[0][i] * ov;
        vn = 0; for (int i = 0; i < N; ++i) vn += v[1][i].norm2();
        vn = 1 / std::sqrt(vn); for (int i = 0; i < N; ++i) v[1][i] = v[1][i] * vn;
        fesetround(FE_UPWARD);
    }
    if (e2m - e1m < 1e-4) return false;

    double ext_dist = dn_sub(M + 0.5, k0_abs);
    if (!(ext_dist > 0.5)) return false;
    double t_ub_mid = t_norm_ub_from_dhi(d0);
    double mu_O_lo = dn_sub(dn_mul(t0, dn_mul(ext_dist, ext_dist)), t_ub_mid);

    // Outside-in Sylvester-inertia banded LDL^* certifying lambda_3(H0) >= lam3_lo (try 0.70, 0.55, 0.45)!
    std::vector<int> perm(N), invp(N);
    for (int i = 0; i < N; ++i) perm[i] = i;
    std::sort(perm.begin(), perm.end(), [&](int a, int b) {
        int ax = a / L, ay = a % L, bx_ = b / L, by = b % L;
        double dx = std::abs((ax - M) + 0.5), dbx = std::abs((bx_ - M) + 0.5);
        if (dx != dbx) return dx > dbx;
        double dy = std::abs((ay - M) + 0.5), dby = std::abs((by - M) + 0.5);
        if (dy != dby) return dy > dby;
        if (ax != bx_) return ax < bx_;
        return ay < by;
    });
    for (int ni = 0; ni < N; ++ni) invp[perm[ni]] = ni;
    int bw = 0;
    for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
        int i = ix * L + iy, ni = invp[i];
        if (ix + 1 < L) bw = std::max(bw, std::abs(ni - invp[i + L]));
        if (iy + 1 < L) bw = std::max(bw, std::abs(ni - invp[i + 1]));
    }

    double lam3_lo = 0.0;
    bool lam3_ok = false;
    std::vector<double> cands;
    if (lam3_override != 0.0) cands.push_back(lam3_override);
    else { cands = {e1m + 0.60 * (e2m - e1m), e1m + 0.45 * (e2m - e1m), e1m + 0.75 * (e2m - e1m)}; }
    for (double lt : cands) {
        if (!(mu_O_lo > lt + 1e-3)) continue;
        double inv_g_O = up_div(1.0, dn_sub(mu_O_lo, lt));
        std::vector<Iv> D(N);
        std::vector<CIv> Lm((size_t)N * bw, CIv(0, 0));
        for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
            int old = ix * L + iy, i = invp[old];
            double xo = (ix - M) + 0.5, yo = (iy - M) + 0.5;
            Iv r2 = iv_add(iv_sqr(iv_sub(Iv(xo), Iv(k10))), iv_sqr(iv_sub(Iv(yo), Iv(k20))));
            Iv dg = iv_sub(iv_mul(Iv(t0), r2), Iv(lt));
            int ext = (ix == 0 || ix == L - 1 ? 1 : 0) + (iy == 0 || iy == L - 1 ? 1 : 0);
            if (ext > 0) dg = iv_sub(dg, Iv(up_mul(0.25 * ext, inv_g_O)));
            D[i] = dg;
            if (ix + 1 < L) {
                int j = invp[old + L];
                if (i > j) Lm[(size_t)j * bw + (i - j - 1)] = civ_conj(th[old]);
                else Lm[(size_t)i * bw + (j - i - 1)] = th[old];
            }
            if (iy + 1 < L) {
                int j = invp[old + 1];
                if (i > j) Lm[(size_t)j * bw + (i - j - 1)] = civ_conj(tv[old]);
                else Lm[(size_t)i * bw + (j - i - 1)] = tv[old];
            }
        }
        int neg = 0;
        if (certify_banded_ldl_rump_inertia(N, bw, D, Lm, 2, neg, 1e-9) || certify_banded_ldl_inertia(N, bw, D, Lm, 2, neg)) {
            lam3_lo = lt;
            lam3_ok = true;
            break;
        }
    }
    if (!lam3_ok) return false;
    lam3_used_out = lam3_lo;

    auto iv_ip = [&](const std::vector<Cpx>& a, const std::vector<Cpx>& b) -> CIv {
        CIv s(0, 0);
        for (int i = 0; i < N; ++i) s = civ_add(s, civ_mul({a[i].r, -a[i].i}, {b[i].r, b[i].i}));
        return s;
    };
    CIv G00 = iv_ip(v[0], v[0]), G11 = iv_ip(v[1], v[1]), G01 = iv_ip(v[0], v[1]);
    double g_err = std::max(std::max(std::abs(G00.r.lo - 1), std::abs(G00.r.hi - 1)),
                            std::max(std::abs(G11.r.lo - 1), std::abs(G11.r.hi - 1)));
    double g01_hi = up_sqrt(up_add(up_mul(iv_abs_hi(G01.r), iv_abs_hi(G01.r)), up_mul(iv_abs_hi(G01.i), iv_abs_hi(G01.i))));
    double eps_G = up_add(g_err, g01_hi);
    if (!(eps_G < 1e-10)) return false;

    std::vector<CIv> Hv[2];
    double spill_v2 = 0.0;
    for (int a = 0; a < 2; ++a) {
        Hv[a].assign(N, CIv(0, 0));
        for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
            int i = ix * L + iy;
            double xo = (ix - M) + 0.5, yo = (iy - M) + 0.5;
            Iv d_i = iv_mul(Iv(t0), iv_add(iv_sqr(iv_sub(Iv(xo), Iv(k10))), iv_sqr(iv_sub(Iv(yo), Iv(k20)))));
            CIv s(iv_mul(d_i, Iv(v[a][i].r)), iv_mul(d_i, Iv(v[a][i].i)));
            if (ix > 0) s = civ_add(s, civ_mul(civ_conj(th[i - L]), {v[a][i - L].r, v[a][i - L].i}));
            if (ix + 1 < L) s = civ_add(s, civ_mul(th[i], {v[a][i + L].r, v[a][i + L].i}));
            if (iy > 0) s = civ_add(s, civ_mul(civ_conj(tv[i - 1]), {v[a][i - 1].r, v[a][i - 1].i}));
            if (iy + 1 < L) s = civ_add(s, civ_mul(tv[i], {v[a][i + 1].r, v[a][i + 1].i}));
            Hv[a][i] = s;
            int ext = (ix == 0 || ix == L - 1 ? 1 : 0) + (iy == 0 || iy == L - 1 ? 1 : 0);
            if (ext > 0) spill_v2 = up_add(spill_v2, up_mul(0.25 * ext, up_add(up_mul(v[a][i].r, v[a][i].r), up_mul(v[a][i].i, v[a][i].i))));
        }
    }
    CIv H00(0, 0), H11(0, 0), H01(0, 0);
    for (int i = 0; i < N; ++i) {
        H00 = civ_add(H00, civ_mul({v[0][i].r, -v[0][i].i}, Hv[0][i]));
        H11 = civ_add(H11, civ_mul({v[1][i].r, -v[1][i].i}, Hv[1][i]));
        H01 = civ_add(H01, civ_mul({v[0][i].r, -v[0][i].i}, Hv[1][i]));
    }
    double E_mid = 0.5 * (0.5 * (H00.r.lo + H00.r.hi) + 0.5 * (H11.r.lo + H11.r.hi));
    double RV2 = spill_v2;
    for (int a = 0; a < 2; ++a) for (int i = 0; i < N; ++i) {
        CIv h0v = (a == 0) ? H00 : H01, h1v = (a == 0) ? civ_conj(H01) : H11;
        CIv df = civ_sub(Hv[a][i], civ_add(civ_mul({v[0][i].r, v[0][i].i}, h0v), civ_mul({v[1][i].r, v[1][i].i}, h1v)));
        double ar = iv_abs_hi(df.r), ai = iv_abs_hi(df.i);
        RV2 = up_add(RV2, up_add(up_mul(ar, ar), up_mul(ai, ai)));
    }
    double RV = up_sqrt(RV2);
    double E1_hi = up_add(std::max(H00.r.hi, H11.r.hi) + iv_abs_hi(H01.r) + iv_abs_hi(H01.i), RV);
    double g3_mid = dn_sub(lam3_lo, E_mid);
    if (!(g3_mid > 0.01 && dn_sub(lam3_lo, E1_hi) > 4.0 * RV)) return false;
    double eps_P = up_div(RV, dn_sub(lam3_lo, E1_hi));
    double eps_V = up_add(up_mul(up_sqrt(2.0), eps_P), eps_G);
    double Eabs = up_add(std::abs(E_mid) + 0.5, t_ub_mid);
    double eps_R2 = up_div(up_add(RV, up_mul(Eabs, eps_V)), t0);
    double eps_R1 = up_sqrt(up_mul(eps_V, eps_R2));

    std::vector<CIv> Av[4][2];
    double spill_Q2 = 0.0;
    for (int m = 0; m < 4; ++m) for (int a = 0; a < 2; ++a) Av[m][a].assign(N, CIv(0, 0));
    for (int a = 0; a < 2; ++a) for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
        int i = ix * L + iy;
        double xo = (ix - M) + 0.5, yo = (iy - M) + 0.5;
        Iv x0 = iv_sub(Iv(xo), Iv(k10)), y0 = iv_sub(Iv(yo), Iv(k20));
        Iv r02 = iv_add(iv_sqr(x0), iv_sqr(y0));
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
        sc = iv_mul(Iv(0.5), iv_add(m00.r, m11.r));
        az = iv_mul(Iv(0.5), iv_sub(m00.r, m11.r));
        ax = iv_mul(Iv(0.5), iv_add(m01.r, m10.r));
        ay = iv_neg(iv_mul(Iv(0.5), iv_sub(m01.i, m10.i)));
    };

    std::vector<Cpx> Z[4][2];
    double rho_Z[4][2], nrm_PA[4][2], nrm_Z[4][2];
    for (int m = 0; m < 4; ++m) for (int a = 0; a < 2; ++a) {
        std::vector<Cpx> b(N);
        for (int i = 0; i < N; ++i)
            b[i] = {0.5 * (Av[m][a][i].r.lo + Av[m][a][i].r.hi), 0.5 * (Av[m][a][i].i.lo + Av[m][a][i].i.hi)};
        fesetround(FE_TONEAREST);
        auto proj = [&](std::vector<Cpx>& u) {
            Cpx c0(0, 0), c1(0, 0);
            for (int i = 0; i < N; ++i) { c0 = c0 + v[0][i].conj() * u[i]; c1 = c1 + v[1][i].conj() * u[i]; }
            for (int i = 0; i < N; ++i) u[i] = u[i] - v[0][i] * c0 - v[1][i] * c1;
        };
        proj(b);
        std::vector<Cpx> x(N, Cpx(0, 0)), r = b, p = r, Ap(N);
        double rr = 0; for (int i = 0; i < N; ++i) rr += r[i].norm2();
        for (int it = 0; it < 280 && rr > 1e-26; ++it) {
            std::vector<Cpx> pp = p; proj(pp);
            for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
                int i = ix * L + iy;
                Cpx s = pp[i] * (diagm[i] - E_mid);
                if (ix > 0) s = s + thm[i - L].conj() * pp[i - L];
                if (ix + 1 < L) s = s + thm[i] * pp[i + L];
                if (iy > 0) s = s + tvm[i - 1].conj() * pp[i - 1];
                if (iy + 1 < L) s = s + tvm[i] * pp[i + 1];
                Ap[i] = s;
            }
            proj(Ap);
            double pAp = 0; for (int i = 0; i < N; ++i) pAp += (p[i].conj() * Ap[i]).r;
            if (!(pAp > 1e-30)) break;
            double al = rr / pAp;
            for (int i = 0; i < N; ++i) { x[i] = x[i] + p[i] * al; r[i] = r[i] - Ap[i] * al; }
            double rr2 = 0; for (int i = 0; i < N; ++i) rr2 += r[i].norm2();
            double bt = rr2 / rr; rr = rr2;
            for (int i = 0; i < N; ++i) p[i] = r[i] + p[i] * bt;
        }
        proj(x);
        Z[m][a] = x;
        fesetround(FE_UPWARD);

        std::vector<CIv> res(N);
        double sp_z2 = 0.0, zn2 = 0.0;
        CIv c0_h(0, 0), c1_h(0, 0);
        for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
            int i = ix * L + iy;
            double xo = (ix - M) + 0.5, yo = (iy - M) + 0.5;
            Iv d_i = iv_sub(iv_mul(Iv(t0), iv_add(iv_sqr(iv_sub(Iv(xo), Iv(k10))), iv_sqr(iv_sub(Iv(yo), Iv(k20))))), Iv(E_mid));
            CIv s(iv_mul(d_i, Iv(x[i].r)), iv_mul(d_i, Iv(x[i].i)));
            if (ix > 0) s = civ_add(s, civ_mul(civ_conj(th[i - L]), {x[i - L].r, x[i - L].i}));
            if (ix + 1 < L) s = civ_add(s, civ_mul(th[i], {x[i + L].r, x[i + L].i}));
            if (iy > 0) s = civ_add(s, civ_mul(civ_conj(tv[i - 1]), {x[i - 1].r, x[i - 1].i}));
            if (iy + 1 < L) s = civ_add(s, civ_mul(tv[i], {x[i + 1].r, x[i + 1].i}));
            res[i] = civ_sub(s, Av[m][a][i]);
            c0_h = civ_add(c0_h, civ_mul({v[0][i].r, -v[0][i].i}, res[i]));
            c1_h = civ_add(c1_h, civ_mul({v[1][i].r, -v[1][i].i}, res[i]));
            double x2 = up_add(up_mul(x[i].r, x[i].r), up_mul(x[i].i, x[i].i));
            zn2 = up_add(zn2, x2);
            int ext = (ix == 0 || ix == L - 1 ? 1 : 0) + (iy == 0 || iy == L - 1 ? 1 : 0);
            if (ext > 0) sp_z2 = up_add(sp_z2, up_mul(0.25 * ext, x2));
        }
        double r2s = sp_z2, an2 = (m == 3) ? spill_Q2 : 0.0;
        for (int i = 0; i < N; ++i) {
            CIv df = civ_sub(res[i], civ_add(civ_mul({v[0][i].r, v[0][i].i}, c0_h), civ_mul({v[1][i].r, v[1][i].i}, c1_h)));
            double ar = iv_abs_hi(df.r), ai = iv_abs_hi(df.i);
            r2s = up_add(r2s, up_add(up_mul(ar, ar), up_mul(ai, ai)));
            double qr = iv_abs_hi(Av[m][a][i].r), qi = iv_abs_hi(Av[m][a][i].i);
            an2 = up_add(an2, up_add(up_mul(qr, qr), up_mul(qi, qi)));
        }
        if (m == 3) r2s = up_add(r2s, spill_Q2);
        rho_Z[m][a] = up_sqrt(r2s);
        nrm_PA[m][a] = up_sqrt(an2);
        nrm_Z[m][a] = up_sqrt(zn2);
    }

    Iv c0x, c0y, c0z, c0s;
    to_pauli(civ_sub(H00, {E_mid, 0}), H01, civ_conj(H01), civ_sub(H11, {E_mid, 0}), c0x, c0y, c0z, c0s);
    double eps_H0 = up_add(up_div(up_mul(RV, RV), g3_mid), up_mul(up_mul(eps_V, eps_V), up_add(std::abs(H00.r.hi - E_mid), 0.1)));
    Iv Lx[4], Ly[4], Lz[4], Ls[4];
    double eps_lin = eps_H0;
    for (int m = 0; m < 4; ++m) {
        CIv M00(0, 0), M01(0, 0), M10(0, 0), M11(0, 0);
        for (int i = 0; i < N; ++i) {
            CIv v0c(v[0][i].r, -v[0][i].i), v1c(v[1][i].r, -v[1][i].i);
            M00 = civ_add(M00, civ_mul(v0c, Av[m][0][i])); M01 = civ_add(M01, civ_mul(v0c, Av[m][1][i]));
            M10 = civ_add(M10, civ_mul(v1c, Av[m][0][i])); M11 = civ_add(M11, civ_mul(v1c, Av[m][1][i]));
        }
        to_pauli(M00, M01, M10, M11, Lx[m], Ly[m], Lz[m], Ls[m]);
        double nmax = std::max(nrm_PA[m][0], nrm_PA[m][1]);
        double errm = (m == 0) ? eps_R2 : eps_R1;
        eps_lin = up_add(eps_lin, up_mul(umax[m], up_add(up_mul(up_mul(2.0, eps_V), nmax), errm)));
    }
    auto cvec = [](Iv x, Iv y, Iv z) { return std::array<double, 3>{0.5 * (x.lo + x.hi), 0.5 * (y.lo + y.hi), 0.5 * (z.lo + z.hi)}; };
    auto c0 = cvec(c0x, c0y, c0z);
    double c0n = std::sqrt(c0[0] * c0[0] + c0[1] * c0[1] + c0[2] * c0[2]);
    double c0_rad = up_sqrt(up_add(up_add(iv_sqr(Iv(0.5 * (c0x.hi - c0x.lo))).hi, iv_sqr(Iv(0.5 * (c0y.hi - c0y.lo))).hi),
                                   iv_sqr(Iv(0.5 * (c0z.hi - c0z.lo))).hi));
    double min_lin = dn_sub(c0n, c0_rad);
    double sum_L = 0.0;
    for (int m = 0; m < 4; ++m) {
        auto lm = cvec(Lx[m], Ly[m], Lz[m]);
        double ln = up_sqrt(up_add(up_add(up_mul(lm[0], lm[0]), up_mul(lm[1], lm[1])), up_mul(lm[2], lm[2])));
        double lrad = up_add(iv_abs_hi(iv_sub(Lx[m], Iv(lm[0]))), up_add(iv_abs_hi(iv_sub(Ly[m], Iv(lm[1]))), iv_abs_hi(iv_sub(Lz[m], Iv(lm[2])))));
        sum_L = up_add(sum_L, up_mul(umax[m], up_add(ln, lrad)));
    }

    // Rigorous quadratic error + exact Z-error tracking (err_Z[m] = ||P_perp z_m - R0 P_perp A_m u||)
    double err_Z_all[4];
    for (int m = 0; m < 4; ++m) {
        double rm = std::max(rho_Z[m][0], rho_Z[m][1]);
        double em_r = (m == 0) ? eps_R2 : eps_R1;
        err_Z_all[m] = up_div(up_add(rm, em_r), g3_mid);
    }
    double eps_quad = 0.0, q_scalar_hi = 0.0, Wz_norm_hi = 0.0, Z_exact_l2_hi = 0.0;
    for (int m = 0; m < 4; ++m) {
        double zn_hi = up_add(std::max(nrm_Z[m][0], nrm_Z[m][1]), err_Z_all[m]);
        Z_exact_l2_hi = up_add(Z_exact_l2_hi, up_mul(umax[m], zn_hi));
    }
    for (int m = 0; m < 4; ++m) for (int n = m; n < 4; ++n) {
        double mult = (m == n) ? 1.0 : 2.0;
        double uprod = up_mul(umax[m], umax[n]);
        if (uprod == 0.0) continue;
        CIv Mq[2][2];
        for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b) {
            CIv s1(0, 0), s2(0, 0);
            for (int i = 0; i < N; ++i) {
                s1 = civ_add(s1, civ_mul(civ_conj(Av[m][a][i]), {Z[n][b][i].r, Z[n][b][i].i}));
                if (m != n) s2 = civ_add(s2, civ_mul(civ_conj(Av[n][a][i]), {Z[m][b][i].r, Z[m][b][i].i}));
            }
            if (m == n) Mq[a][b] = s1;
            else Mq[a][b] = {iv_mul(Iv(0.5), iv_add(s1.r, s2.r)), iv_mul(Iv(0.5), iv_add(s1.i, s2.i))};
        }
        Iv ax, ay, az, sc;
        to_pauli(Mq[0][0], Mq[0][1], Mq[1][0], Mq[1][1], ax, ay, az, sc);
        double trl = up_sqrt(up_add(up_add(up_mul(iv_abs_hi(ax), iv_abs_hi(ax)), up_mul(iv_abs_hi(ay), iv_abs_hi(ay))), up_mul(iv_abs_hi(az), iv_abs_hi(az))));
        double nm_hi = std::max(nrm_PA[m][0], nrm_PA[m][1]), nn_hi = std::max(nrm_PA[n][0], nrm_PA[n][1]);
        double em_r = (m == 0) ? eps_R2 : eps_R1, en_r = (n == 0) ? eps_R2 : eps_R1;
        double err_cg = up_mul(nm_hi, up_div(std::max(rho_Z[n][0], rho_Z[n][1]), g3_mid));
        double err_v = up_add(up_mul(em_r, std::max(nrm_Z[n][0], nrm_Z[n][1])), up_mul(nm_hi, up_div(en_r, g3_mid)));
        double e_mn = up_add(err_cg, err_v);
        if (m != n) {
            double err_cg2 = up_mul(nn_hi, up_div(std::max(rho_Z[m][0], rho_Z[m][1]), g3_mid));
            double err_v2 = up_add(up_mul(en_r, std::max(nrm_Z[m][0], nrm_Z[m][1])), up_mul(nn_hi, up_div(em_r, g3_mid)));
            e_mn = up_add(e_mn, up_add(err_cg2, err_v2)); // exact sum covers both terms cleanly
        }
        eps_quad = up_add(eps_quad, up_mul(up_mul(mult, uprod), up_add(trl, e_mn)));
        q_scalar_hi = up_add(q_scalar_hi, up_mul(up_mul(mult, uprod), up_add(iv_abs_hi(sc), e_mn)));
        if (m == n) Wz_norm_hi = up_add(Wz_norm_hi, up_mul(umax[m], up_sqrt(up_add(iv_abs_hi(sc), up_add(trl, e_mn)))));
    }

    // (u3^2/2) * P0 T2 P0 + cancel W1 R0 (u3^2/2 T2) P0!
    double spill_T2 = 0.0, t2n_max = 0.0;
    std::vector<CIv> T2v_arr[2];
    double u32_2 = up_mul(0.5, up_mul(rd, rd));
    {
        CIv M2[2][2];
        for (int a = 0; a < 2; ++a) {
            T2v_arr[a].assign(N, CIv(0, 0));
            auto& T2v = T2v_arr[a];
            double s2 = 0, sp_a = 0;
            for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
                int i = ix * L + iy;
                double xo = (ix - M) + 0.5, yo = (iy - M) + 0.5;
                CIv q(0, 0);
                if (ix > 0) q = civ_add(q, civ_mul(civ_conj(t2h[i - L]), {v[a][i - L].r, v[a][i - L].i}));
                if (ix + 1 < L) q = civ_add(q, civ_mul(t2h[i], {v[a][i + L].r, v[a][i + L].i}));
                if (iy > 0) q = civ_add(q, civ_mul(civ_conj(t2v[i - 1]), {v[a][i - 1].r, v[a][i - 1].i}));
                if (iy + 1 < L) q = civ_add(q, civ_mul(t2v[i], {v[a][i + 1].r, v[a][i + 1].i}));
                T2v[i] = q;
                double ar = iv_abs_hi(q.r), ai = iv_abs_hi(q.i);
                s2 = up_add(s2, up_add(up_mul(ar, ar), up_mul(ai, ai)));
                double v2 = up_add(up_mul(v[a][i].r, v[a][i].r), up_mul(v[a][i].i, v[a][i].i));
                if (ix == 0 || ix == L - 1) sp_a = up_add(sp_a, up_mul(0.25 * 0.0625 * yo * yo * yo * yo, v2));
                if (iy == 0 || iy == L - 1) sp_a = up_add(sp_a, up_mul(0.25 * 0.0625 * xo * xo * xo * xo, v2));
            }
            spill_T2 = std::max(spill_T2, sp_a);
            t2n_max = std::max(t2n_max, up_sqrt(up_add(s2, sp_a)));
            for (int b = 0; b < 2; ++b) {
                CIv s(0, 0);
                for (int i = 0; i < N; ++i) s = civ_add(s, civ_mul({v[b][i].r, -v[b][i].i}, T2v[i]));
                M2[b][a] = s;
            }
        }
        Iv ax, ay, az, sc;
        to_pauli(M2[0][0], M2[0][1], M2[1][0], M2[1][1], ax, ay, az, sc);
        double trl = up_sqrt(up_add(up_add(up_mul(iv_abs_hi(ax), iv_abs_hi(ax)), up_mul(iv_abs_hi(ay), iv_abs_hi(ay))), up_mul(iv_abs_hi(az), iv_abs_hi(az))));
        double err_T2_v = up_add(up_mul(up_mul(2.0, eps_V), t2n_max), up_mul(0.25, up_add(eps_R2, up_mul(up_mul(2.0, k0_abs * k0_abs), eps_V))));
        eps_quad = up_add(eps_quad, up_mul(u32_2, up_add(trl, err_T2_v)));
        q_scalar_hi = up_add(q_scalar_hi, up_mul(u32_2, up_add(iv_abs_hi(sc), err_T2_v)));
    }
    double r3_v_max = 0.0;
    for (int a = 0; a < 2; ++a) {
        double s3 = 0;
        for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
            int i = ix * L + iy;
            double xo = (ix - M) + 0.5, yo = (iy - M) + 0.5;
            double v2 = up_add(up_mul(v[a][i].r, v[a][i].r), up_mul(v[a][i].i, v[a][i].i));
            double pc_hi = up_mul(0.5, up_add(std::max(std::abs(xo), std::abs(yo)), 1.5));
            double d3 = up_mul(2.0, up_mul(pc_hi, up_mul(pc_hi, pc_hi)));
            s3 = up_add(s3, up_mul(up_mul(d3, d3), v2));
        }
        r3_v_max = std::max(r3_v_max, up_mul(up_div(up_mul(rd, up_mul(rd, rd)), 6.0), up_sqrt(s3)));
    }
    double r3_tot_err = up_add(r3_v_max, up_mul(u32_2, up_mul(0.25, up_add(eps_R2, up_mul(up_mul(2.0, k0_abs * k0_abs), eps_V)))));
    double r2_tot_norm = up_add(up_mul(u32_2, t2n_max), r3_tot_err);
    double eps_WT2 = 0.0;
    for (int m = 0; m < 4; ++m) {
        if (umax[m] == 0.0) continue;
        CIv MW[2][2];
        for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b) {
            CIv s1(0, 0), s2(0, 0);
            for (int i = 0; i < N; ++i) {
                s1 = civ_add(s1, civ_mul({Z[m][a][i].r, -Z[m][a][i].i}, T2v_arr[b][i]));
                s2 = civ_add(s2, civ_mul(civ_conj(T2v_arr[a][i]), {Z[m][b][i].r, Z[m][b][i].i}));
            }
            MW[a][b] = {iv_mul(Iv(0.5), iv_add(s1.r, s2.r)), iv_mul(Iv(0.5), iv_add(s1.i, s2.i))};
        }
        Iv ax, ay, az, sc;
        to_pauli(MW[0][0], MW[0][1], MW[1][0], MW[1][1], ax, ay, az, sc);
        double trl = up_sqrt(up_add(up_add(up_mul(iv_abs_hi(ax), iv_abs_hi(ax)), up_mul(iv_abs_hi(ay), iv_abs_hi(ay))), up_mul(iv_abs_hi(az), iv_abs_hi(az))));
        double err_wt2 = up_mul(2.0, up_add(up_mul(err_Z_all[m], t2n_max),
                                            up_mul(std::max(nrm_Z[m][0], nrm_Z[m][1]), up_mul(0.25, up_add(eps_R2, up_mul(up_mul(2.0, k0_abs * k0_abs), eps_V))))));
        eps_WT2 = up_add(eps_WT2, up_mul(up_mul(2.0, up_mul(umax[m], u32_2)), up_add(trl, err_wt2)));
    }
    double eps_W1R3 = up_mul(2.0, up_mul(Z_exact_l2_hi, r3_tot_err));

    // Optimal-alpha Kato form bound on theta_W
    double sum_Ls = 0.0; for (int m = 0; m < 4; ++m) sum_Ls = up_add(sum_Ls, up_mul(umax[m], iv_abs_hi(Ls[m])));
    double U0 = up_add(up_add(up_add(iv_abs_hi(c0s), sum_Ls), up_add(c0n + c0_rad, sum_L)),
                       up_add(eps_lin, up_add(up_mul(u32_2, t2n_max), r3_tot_err)));
    double E_p2 = std::max(0.0, up_add(E_mid, t_ub_mid));
    double C_R = up_sqrt(up_div(up_add(1.0, up_div(E_p2, g3_mid)), t0));
    double C_Rlat = up_add(C_R, up_div(k0_abs, dn_sqrt(g3_mid)));
    double u_k_eucl = up_mul(up_mul(2.0, bx.p0b), rk_eucl);
    double theta_W = up_add(
        up_add(up_mul(eta0, up_mul(C_R, C_R)), up_mul(u_k_eucl, up_div(C_R, dn_sqrt(g3_mid)))),
        up_add(up_mul(up_div(rd, dn_sqrt(2.0)), up_div(C_Rlat, dn_sqrt(g3_mid))), up_div(U0, g3_mid)));
    if (!(theta_W < 0.96)) return false;
    double r2_z_hi_pre = up_div(r2_tot_norm, dn_sqrt(g3_mid));
    double Wz_full_pre = up_add(Wz_norm_hi, r2_z_hi_pre);
    double z_shift_max = up_add(U0, up_div(up_mul(Wz_full_pre, Wz_full_pre), dn_sub(1.0, theta_W)));

    // Rigorous 3rd-order term -P0 W1 R0 (W1 - (z - E_mid)) R0 W1 P0 + exact ||P_perp W_perp z||^2 / ((1 - theta_W)*g3_mid)!
    // Note: error on A_p z_{n,b} uses exact ||A_p||_form bound on err_Z_all[n]:
    // Since (H0 - E_mid) (z - z_ex) = r_n, ||R0 (z - z_ex)|| <= C_R * sqrt(rho_n^2/g3_mid) ... even simpler:
    // Use exact ||R0^2 (P_perp (z_n - z_ex))|| <= (rho_n + em_r) / t0 + (E_mid+2)/t0 * err_Z_all[n]!
    double err_ApZ[4][4];
    for (int p = 0; p < 4; ++p) for (int n = 0; n < 4; ++n) {
        double rn = up_add(std::max(rho_Z[n][0], rho_Z[n][1]), (n == 0 ? eps_R2 : eps_R1));
        double eR2z = up_div(up_add(rn, up_mul(up_add(std::abs(E_mid) + 0.5, t_ub_mid), err_Z_all[n])), t0);
        if (p == 0) err_ApZ[p][n] = eR2z;
        else if (p == 1 || p == 2) err_ApZ[p][n] = up_sqrt(up_mul(err_Z_all[n], eR2z));
        else err_ApZ[p][n] = up_div(up_add(up_sqrt(up_mul(err_Z_all[n], eR2z)), up_mul(k0_abs, err_Z_all[n])), dn_sqrt(2.0));
    }
    auto apply_A = [&](int p, const std::vector<Cpx>& u, std::vector<CIv>& out_v, double& sp2) {
        out_v.assign(N, CIv(0, 0));
        sp2 = 0.0;
        for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
            int i = ix * L + iy;
            double xo = (ix - M) + 0.5, yo = (iy - M) + 0.5;
            Iv x0 = iv_sub(Iv(xo), Iv(k10)), y0 = iv_sub(Iv(yo), Iv(k20));
            CIv uc(u[i].r, u[i].i);
            if (p == 0) { Iv r02 = iv_add(iv_sqr(x0), iv_sqr(y0)); out_v[i] = {iv_mul(r02, uc.r), iv_mul(r02, uc.i)}; }
            else if (p == 1) out_v[i] = {iv_mul(x0, uc.r), iv_mul(x0, uc.i)};
            else if (p == 2) out_v[i] = {iv_mul(y0, uc.r), iv_mul(y0, uc.i)};
            else {
                CIv q(0, 0);
                if (ix > 0) q = civ_add(q, civ_mul(civ_conj(qh[i - L]), {u[i - L].r, u[i - L].i}));
                if (ix + 1 < L) q = civ_add(q, civ_mul(qh[i], {u[i + L].r, u[i + L].i}));
                if (iy > 0) q = civ_add(q, civ_mul(civ_conj(qv[i - 1]), {u[i - 1].r, u[i - 1].i}));
                if (iy + 1 < L) q = civ_add(q, civ_mul(qv[i], {u[i + 1].r, u[i + 1].i}));
                out_v[i] = q;
                double u2 = up_add(up_mul(u[i].r, u[i].r), up_mul(u[i].i, u[i].i));
                if (ix == 0 || ix == L - 1) sp2 = up_add(sp2, up_mul(0.0625 * yo * yo, u2));
                if (iy == 0 || iy == L - 1) sp2 = up_add(sp2, up_mul(0.0625 * xo * xo, u2));
            }
        }
    };
    double eps_t3 = 0.0;
    double Wpz_hi = up_add(up_mul(z_shift_max, Z_exact_l2_hi), up_mul(r2_tot_norm, 0.0));
    // Also add ||R_2(u3) z||_2 <= (u3^2/8) ||R_lat^2 z||_2!
    double Rlat2_z_hi = 0.0;
    for (int n = 0; n < 4; ++n) {
        if (umax[n] == 0.0) continue;
        double eR2z = err_ApZ[0][n];
        double max_r02 = 0.0;
        for (int b = 0; b < 2; ++b) {
            double s2 = 0.0;
            for (int ix = 0; ix < L; ++ix) for (int iy = 0; iy < L; ++iy) {
                int i = ix * L + iy;
                double xo = (ix - M) + 0.5, yo = (iy - M) + 0.5;
                double rl2 = xo * xo + yo * yo;
                double u2 = up_add(up_mul(Z[n][b][i].r, Z[n][b][i].r), up_mul(Z[n][b][i].i, Z[n][b][i].i));
                s2 = up_add(s2, up_mul(up_mul(rl2, rl2), u2));
            }
            max_r02 = std::max(max_r02, up_sqrt(s2));
        }
        Rlat2_z_hi = up_add(Rlat2_z_hi, up_mul(umax[n], up_add(max_r02, up_mul(2.0, up_add(eR2z, up_mul(k0_abs * k0_abs, err_Z_all[n]))))));
    }
    Wpz_hi = up_add(Wpz_hi, up_mul(up_div(up_mul(rd, rd), 8.0), Rlat2_z_hi));

    for (int p = 0; p < 4; ++p) {
        if (umax[p] == 0.0) continue;
        std::vector<CIv> Az[4][2];
        double sp[4][2];
        double Az_nrm_max[4] = {0, 0, 0, 0};
        for (int n = 0; n < 4; ++n) {
            if (umax[n] == 0.0) continue;
            for (int b = 0; b < 2; ++b) {
                apply_A(p, Z[n][b], Az[n][b], sp[n][b]);
                double s2 = sp[n][b];
                for (int i = 0; i < N; ++i) {
                    double ar = iv_abs_hi(Az[n][b][i].r), ai = iv_abs_hi(Az[n][b][i].i);
                    s2 = up_add(s2, up_add(up_mul(ar, ar), up_mul(ai, ai)));
                }
                Az_nrm_max[n] = std::max(Az_nrm_max[n], up_add(up_sqrt(s2), err_ApZ[p][n]));
            }
            Wpz_hi = up_add(Wpz_hi, up_mul(umax[p], up_mul(umax[n], Az_nrm_max[n])));
        }
        for (int m = 0; m < 4; ++m) {
            if (umax[m] == 0.0) continue;
            for (int n = m; n < 4; ++n) {
                if (umax[n] == 0.0) continue;
                double up3 = up_mul(umax[p], up_mul(umax[m], umax[n]));
                double mult = (m == n) ? 1.0 : 2.0;
                CIv M3[2][2];
                for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b) {
                    CIv s1(0, 0), s2(0, 0);
                    for (int i = 0; i < N; ++i) {
                        s1 = civ_add(s1, civ_mul({Z[m][a][i].r, -Z[m][a][i].i}, Az[n][b][i]));
                        if (m != n) s2 = civ_add(s2, civ_mul({Z[n][a][i].r, -Z[n][a][i].i}, Az[m][b][i]));
                    }
                    if (m == n) M3[a][b] = s1;
                    else M3[a][b] = {iv_mul(Iv(0.5), iv_add(s1.r, s2.r)), iv_mul(Iv(0.5), iv_add(s1.i, s2.i))};
                }
                Iv ax, ay, az, sc;
                to_pauli(M3[0][0], M3[0][1], M3[1][0], M3[1][1], ax, ay, az, sc);
                double trl = up_sqrt(up_add(up_add(up_mul(iv_abs_hi(ax), iv_abs_hi(ax)), up_mul(iv_abs_hi(ay), iv_abs_hi(ay))), up_mul(iv_abs_hi(az), iv_abs_hi(az))));
                double e3 = up_add(up_mul(err_Z_all[m], Az_nrm_max[n]), up_mul(std::max(nrm_Z[m][0], nrm_Z[m][1]), err_ApZ[p][n]));
                if (m != n)
                    e3 = up_add(e3, up_add(up_mul(err_Z_all[n], Az_nrm_max[m]), up_mul(std::max(nrm_Z[n][0], nrm_Z[n][1]), err_ApZ[p][m])));
                eps_t3 = up_add(eps_t3, up_mul(up_mul(mult, up3), up_add(trl, e3)));
            }
        }
    }
    // Also add exact z_shift_max * traceless(z_m, z_n) bound (bounded safely by z_shift_max * Z_exact_l2_hi^2)
    double eps_zshift3 = up_mul(z_shift_max, up_mul(Z_exact_l2_hi, Z_exact_l2_hi));
    double r2_z_hi = up_div(r2_tot_norm, dn_sqrt(g3_mid));
    double quartic = up_div(up_mul(Wpz_hi, Wpz_hi), dn_mul(dn_sub(1.0, theta_W), g3_mid));
    double eps_cubic = up_add(
        up_add(r3_tot_err, up_add(eps_WT2, eps_W1R3)),
        up_add(up_add(eps_t3, eps_zshift3), up_add(up_mul(r2_z_hi, r2_z_hi), quartic)));
    double margin = dn_sub(dn_sub(min_lin, sum_L), up_add(eps_lin, up_add(eps_quad, eps_cubic)));
    if (margin > 0.0) {
        double g_perp = dn_mul(dn_sub(1.0, theta_W), g3_mid);
        double Wz_full = up_add(Wz_norm_hi, r2_z_hi);
        double M_S = up_add(1.0, up_div(up_mul(Wz_full, Wz_full), dn_mul(dn_sub(1.0, theta_W), g_perp)));
        gap_lo_out = dn_div(dn_mul(2.0, margin), M_S);
        return true;
    }
    return false;
}

static inline double up_max(double a, double b) { return a > b ? a : b; }
// ===================== BENCHMARK POINT #4485 =====================
static bool verify_benchmark_point() {
    Iv h_iv = iv_div(Iv(3.0), Iv(10.0));
    Iv h2_iv = iv_sqr(h_iv);
    Iv B_iv = iv_mul(Iv(0.5), IV_PI);
    const int M = 12, N = M * M;
    auto build_q = [&](int q, double Lam, bool pen, SparseH& S) {
        S.N = N; S.row_ptr.assign(N + 1, 0); S.col_idx.clear(); S.val.clear(); S.mid.clear();
        double min_r2_O = (M + 0.5) * (M + 0.5) + 0.25;
        double mu_O_lo = dn_sub(dn_mul(h2_iv.lo, min_r2_O), 2.0);
        double inv_g = pen ? up_div(1.0, dn_sub(mu_O_lo, Lam)) : 0.0;
        std::vector<std::vector<std::pair<int, CIv>>> rows(N);
        for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
            int i = a * M + b, x2 = 2 * a + 1, y2 = 2 * b + 1;
            double x = a + 0.5, y = b + 0.5;
            Iv d_ent = iv_sub(iv_mul(h2_iv, iv_add(iv_sqr(Iv(x)), iv_sqr(Iv(y)))), Iv(Lam));
            if (pen) {
                int ext_deg = (a == M - 1 ? 1 : 0) + (b == M - 1 ? 1 : 0);
                if (ext_deg > 0) d_ent = iv_sub(d_ent, Iv(up_mul(0.25 * ext_deg, inv_g)));
            }
            rows[i].push_back({i, {d_ent, Iv(0.0)}});
            struct Nb { int nx2, ny2; double pc; };
            Nb nbs[4] = {{x2 + 2, y2, 0.5 * y}, {x2 - 2, y2, -0.5 * y},
                         {x2, y2 + 2, -0.5 * x}, {x2, y2 - 2, 0.5 * x}};
            for (auto& nb : nbs) {
                int na, nb2, r;
                mapQ1(nb.nx2, nb.ny2, na, nb2, r);
                if (na < M && nb2 < M) {
                    Iv s, c; iv_sincos(iv_mul(Iv(nb.pc), B_iv), s, c);
                    rows[na * M + nb2].push_back({i, mul_omega_r({iv_mul(Iv(-0.5), c), iv_mul(Iv(-0.5), s)}, r, q)});
                }
            }
        }
        for (int i = 0; i < N; ++i) {
            std::sort(rows[i].begin(), rows[i].end(), [](auto& a, auto& b) { return a.first < b.first; });
            S.row_ptr[i] = (int)S.col_idx.size();
            for (auto& pr : rows[i]) {
                if ((int)S.col_idx.size() > S.row_ptr[i] && S.col_idx.back() == pr.first) {
                    S.val.back() = civ_add(S.val.back(), pr.second);
                    S.mid.back() = {0.5 * (S.val.back().r.lo + S.val.back().r.hi), 0.5 * (S.val.back().i.lo + S.val.back().i.hi)};
                } else {
                    S.col_idx.push_back(pr.first); S.val.push_back(pr.second);
                    S.mid.push_back({0.5 * (pr.second.r.lo + pr.second.r.hi), 0.5 * (pr.second.i.lo + pr.second.i.hi)});
                }
            }
        }
        S.row_ptr[N] = (int)S.col_idx.size();
    };
    double E_lo[4], E_hi[4], l1_est[4], l2_est[4];
    std::vector<Cpx> vecs[4]; SparseH Hq_arr[4];
    for (int q = 0; q < 4; ++q) { build_q(q, 0.0, false, Hq_arr[q]); untrusted_lowest2(Hq_arr[q], l1_est[q], l2_est[q], vecs[q], 100); }
    double e3_est = std::min({l2_est[0], l2_est[1], l1_est[2], l1_est[3]});
    double lam_floor = 0.5 * (l1_est[1] + e3_est);
    for (int q = 0; q < 4; ++q) {
        const SparseH& Hq = Hq_arr[q]; const std::vector<Cpx>& v = vecs[q];
        Iv n2(0.0), rq(0.0); std::vector<CIv> Hv(N);
        for (int i = 0; i < N; ++i) {
            n2 = iv_add(n2, iv_add(iv_sqr(Iv(v[i].r)), iv_sqr(Iv(v[i].i))));
            CIv acc(0, 0);
            for (int p = Hq.row_ptr[i]; p < Hq.row_ptr[i + 1]; ++p)
                acc = civ_add(acc, civ_mul(Hq.val[p], {v[Hq.col_idx[p]].r, v[Hq.col_idx[p]].i}));
            Hv[i] = acc; rq = iv_add(rq, civ_mul({v[i].r, -v[i].i}, acc).r);
        }
        Iv Et = iv_div(rq, n2);
        double Em = 0.5 * (Et.lo + Et.hi), r2 = 0.0;
        for (int i = 0; i < N; ++i) {
            CIv df = civ_sub(Hv[i], {iv_mul(Iv(Em), Iv(v[i].r)), iv_mul(Iv(Em), Iv(v[i].i))});
            double ar = iv_abs_hi(df.r), ai = iv_abs_hi(df.i);
            r2 = up_add(r2, up_add(up_mul(ar, ar), up_mul(ai, ai)));
        }
        for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) {
            int ext_deg = (a == M - 1 ? 1 : 0) + (b == M - 1 ? 1 : 0);
            if (ext_deg > 0) { int i = a * M + b; r2 = up_add(r2, up_mul(0.25 * ext_deg, up_add(up_mul(v[i].r, v[i].r), up_mul(v[i].i, v[i].i)))); }
        }
        double res = up_sqrt(up_div(r2, n2.lo));
        E_hi[q] = Et.hi;
        SparseH Bq; build_q(q, lam_floor, true, Bq);
        double nub = 999.0;
        if (q == 0 || q == 1) {
            if (!certify_spd_congruence(Bq, 2.0 * (lam_floor - Em) + 0.5, v, nub)) return false;
            double gp = dn_sub(lam_floor, Et.hi);
            if (!(gp > 2.0 * res)) return false;
            E_lo[q] = dn_sub(Et.lo, up_div(up_mul(res, res), gp));
        } else {
            if (!certify_spd_congruence(Bq, 0.0, {}, nub)) return false;
            E_lo[q] = lam_floor;
        }
    }
    if (!(E_hi[0] < E_lo[1] && E_hi[1] < lam_floor)) return false;
    double gap_lo = dn_sub(E_lo[1], E_hi[0]), gap_hi = up_sub(E_hi[1], E_lo[0]);
    bool ok = (gap_lo > 0.09765253 && gap_hi < 0.09765256);
    fesetround(FE_DOWNWARD);
    printf("[BENCHMARK PASS=%d] h=3/10, B=pi/2, k=(1/2,1/2): E2-E1 in [%.12f, ", ok ? 1 : 0, gap_lo);
    fesetround(FE_UPWARD);
    printf("%.12f] (subset of (0.09765253, 0.09765256))\n", gap_hi);
    fflush(stdout);
    return ok;
}

// ===================== TREE NODE RECORDING =====================
struct TreeNode {
    uint8_t tag;      // 0=prune, 1=cone_skip, 2=affine, 3=schur2d, 0x10|axis=split
    uint8_t M, flags; // flags&1 = use_cong (for affine)
    int32_t drop_idx;
    double val;       // g (for affine), lam3_target (for schur2d)
    int left = -1, right = -1;
};

static int build_tree_rec(const BoxK& bx, int depth, int max_depth,
                          const std::vector<ConeSlice>& slices,
                          std::vector<TreeNode>& nodes,
                          std::atomic<long long>& cnt_aff, std::atomic<long long>& cnt_s2,
                          std::atomic<long long>& cnt_skip, std::atomic<long long>& cnt_fail,
                          std::atomic<int>& max_d,
                          double& min_rat_all, double& min_rat_ge1,
                          const std::function<bool(const BoxK&)>& inside_cone_fn) {
    // 1. Prune strictly outside Delta_fund: k2 <= k1 <= 0
    if (bx.k2a > bx.k1b) {
        int id = (int)nodes.size();
        nodes.push_back({0, 0, 0, -1, 0.0});
        return id;
    }
    // 2. Check strict interval coverage inside Stage 1 cone slices!
    if (inside_cone_fn(bx)) {
        cnt_skip.fetch_add(1, std::memory_order_relaxed);
        int id = (int)nodes.size();
        nodes.push_back({1, 0, 0, -1, 0.0});
        return id;
    }
    if (depth >= max_depth) {
        cnt_fail.fetch_add(1, std::memory_order_relaxed);
        if (depth >= 31) {
            fprintf(stderr, "DEPTH LIMIT at p0=[%.5f,%.5f] k1=[%.4f,%.4f] k2=[%.4f,%.4f] d=[%.4e,%.4e]\n",
                    bx.p0a, bx.p0b, bx.k1a, bx.k1b, bx.k2a, bx.k2b, bx.da, bx.db);
        }
        int id = (int)nodes.size();
        nodes.push_back({0xFF, 0, 0, -1, 0.0});
        return id;
    }
    int pm = max_d.load(std::memory_order_relaxed);
    while (depth > pm && !max_d.compare_exchange_weak(pm, depth));

    double ha_est = std::sqrt(bx.p0a);
    int M_base = (ha_est >= 1.5) ? 3 : (ha_est >= 0.9) ? 4 : (ha_est >= 0.55) ? 5 :
                 (ha_est >= 0.38) ? 6 : (ha_est >= 0.28) ? 7 : 8;

    // 1. Try fast 16-corner 4D Affine Convexity FIRST (15x faster than 2D-Schur!).
    {
        BoxP bp = boxk_to_boxp(bx);
        bool use_cong = false;
        int tried_ldl = 0;
        for (int M_try = M_base; M_try <= std::min(14, M_base + 4); ++M_try) {
            bool need_more = false, used_cong = false;
            int32_t drop_idx = -1;
            double gap_lo = 0.0;
            if (try_certify_box_affine(bp, M_try, gap_lo, need_more, use_cong, used_cong, drop_idx)) {
                cnt_aff.fetch_add(1, std::memory_order_relaxed);
                double cos_ub = std::min(1.0, up_mul(0.5, bx.db));
                if (cos_ub > 0.0) {
                    double rat = dn_div(gap_lo, cos_ub);
                    if (rat < min_rat_all) min_rat_all = rat;
                    if (bx.p0a >= 1.0 && rat < min_rat_ge1) min_rat_ge1 = rat;
                }
                int id = (int)nodes.size();
                nodes.push_back({2, (uint8_t)M_try, (uint8_t)(used_cong ? 1 : 0), drop_idx, gap_lo});
                return id;
            }
            if (!need_more && ++tried_ldl >= 2) break;
        }
    }
    // 2. Fallback to Exact 2D-Schur ONLY for hard small-h, small-delta boxes (eliminates h^2|dk|^2 + dd^2/8 bloat!).
    if (bx.p0a < 0.043 && bx.db <= 0.45 && (bx.db - bx.da) <= 0.05 &&
        (bx.k1b - bx.k1a) <= 0.12 && (bx.k2b - bx.k2a) <= 0.12 && (bx.p0b - bx.p0a) / bx.p0a <= 0.08) {
        int M_s = (ha_est >= 0.165) ? 10 : (ha_est >= 0.135) ? 11 : 12;
        double gap_lo = 0.0, lam3_used = 0.0;
        if (try_certify_2dschur(bx, M_s, gap_lo, lam3_used, 0.0) || (M_s < 12 && try_certify_2dschur(bx, (M_s=12), gap_lo, lam3_used, 0.0)) || (std::max(std::abs(bx.k1a), std::abs(bx.k2a)) < 0.022 && M_s < 13 && try_certify_2dschur(bx, (M_s=13), gap_lo, lam3_used, 0.0))) {
            cnt_s2.fetch_add(1, std::memory_order_relaxed);
            double cos_ub = std::min(1.0, up_mul(0.5, bx.db));
            if (cos_ub > 0.0) {
                double rat = dn_div(gap_lo, cos_ub);
                if (rat < min_rat_all) min_rat_all = rat;
                if (bx.p0a >= 1.0 && rat < min_rat_ge1) min_rat_ge1 = rat;
            }
            int id = (int)nodes.size();
            nodes.push_back({3, (uint8_t)M_s, 0, -1, lam3_used});
            return id;
        }
    }
    // Bisect along largest weighted axis in (p0, k1, k2, d)!
    double wp0 = (bx.p0b - bx.p0a) / bx.p0a * ((ha_est >= 1.0) ? 0.45 : 1.4);
    double wp1 = (bx.k1b - bx.k1a) * 1.2;
    double wp2 = (bx.k2b - bx.k2a) * 1.2;
    double wd  = (bx.db - bx.da) * ((bx.da < 0.25) ? 2.5 : ((bx.p0a < 0.043 && bx.db > 0.70) ? 2.0 : 1.2));
    uint8_t axis = 0;
    BoxK b1 = bx, b2 = bx;
    if (wd >= wp0 && wd >= wp1 && wd >= wp2) {
        axis = 3; double m = 0.5 * (bx.da + bx.db); b1.db = m; b2.da = m;
    } else if (wp1 >= wp0 && wp1 >= wp2) {
        axis = 1; double m = 0.5 * (bx.k1a + bx.k1b); b1.k1b = m; b2.k1a = m;
    } else if (wp2 >= wp0) {
        axis = 2; double m = 0.5 * (bx.k2a + bx.k2b); b1.k2b = m; b2.k2a = m;
    } else {
        axis = 0; double m = 0.5 * (bx.p0a + bx.p0b); b1.p0b = m; b2.p0a = m;
    }
    int id = (int)nodes.size();
    nodes.push_back({(uint8_t)(0x10 | axis), 0, 0, -1, 0.0});
    int lid = build_tree_rec(b1, depth + 1, max_depth, slices, nodes, cnt_aff, cnt_s2, cnt_skip, cnt_fail, max_d, min_rat_all, min_rat_ge1, inside_cone_fn);
    int rid = build_tree_rec(b2, depth + 1, max_depth, slices, nodes, cnt_aff, cnt_s2, cnt_skip, cnt_fail, max_d, min_rat_all, min_rat_ge1, inside_cone_fn);
    nodes[id].left = lid;
    nodes[id].right = rid;
    return id;
}

static void write_tree_preorder(FILE* f, const std::vector<TreeNode>& nodes, int id) {
    const TreeNode& nd = nodes[id];
    fwrite(&nd.tag, 1, 1, f);
    if (nd.tag & 0x10) {
        write_tree_preorder(f, nodes, nd.left);
        write_tree_preorder(f, nodes, nd.right);
    } else if (nd.tag == 2) {
        fwrite(&nd.M, 1, 1, f);
        fwrite(&nd.flags, 1, 1, f);
        fwrite(&nd.drop_idx, 4, 1, f);
        fwrite(&nd.val, 8, 1, f);
    } else if (nd.tag == 3) {
        fwrite(&nd.M, 1, 1, f);
        fwrite(&nd.val, 8, 1, f);
    }
}

int main(int argc, char** argv) {
    double h_min, h_max;
    {
        fesetround(FE_DOWNWARD);
        h_min = (argc > 1) ? strtod(argv[1], nullptr) : 0.125;
        fesetround(FE_UPWARD);
        h_max = (argc > 2) ? strtod(argv[2], nullptr) : 4.00;
    }
    int max_threads = (argc > 3) ? atoi(argv[3]) : 72;
    std::string cert_dir = (argc > 4) ? argv[4] : "";
    omp_set_num_threads(max_threads);

    verify_rounding_mode();
    if (!verify_benchmark_point()) {
        fprintf(stderr, "FATAL: Benchmark verification failed!\n");
        return 1;
    }
    auto t_start = std::chrono::steady_clock::now();
    {
        fesetround(FE_TONEAREST);
        printf("=== PC-90607 Rigorous C++20 Directed-Rounding CAP (v2: Order-P Taylor Cone + 2D-Schur + 4D Affine + Rump LDL*) ===\n");
        printf("Range: h in [%.16g, %.16g], B in [0, pi], k in [0, 1)^2, threads=%d\n", h_min, h_max, max_threads);
        fflush(stdout);
        fesetround(FE_UPWARD);
    }

    double p0_min = dn_mul(h_min, h_min);
    double p0_max = up_mul(h_max, h_max);

    // ================= STAGE 1: CONTIGUOUS CONE CYLINDER ON [h_min, h_max] =================
    std::vector<std::pair<double, double>> h_intervals;
    {
        double hc = h_min;
        while (hc < h_max - 1e-12) {
            double dh = std::min(h_max - hc,
                (hc < 0.14) ? 0.002 : (hc < 0.17) ? 0.003 : (hc < 0.25) ? 0.004 :
                (hc < 0.36) ? 0.012 : (hc < 0.55) ? 4e-3 : (hc < 0.95) ? 2.5e-2 : 0.08);
            double hn = std::min(h_max, hc + dh);
            h_intervals.push_back({hc, hn});
            hc = hn;
        }
    }
    std::vector<std::vector<ConeSlice>> local_slices(h_intervals.size());
    std::atomic<int> s1_fail(0);
    #pragma omp parallel
    {
        fesetround(FE_UPWARD);
        #pragma omp for schedule(dynamic, 1)
        for (size_t idx = 0; idx < h_intervals.size(); ++idx) {
            double a = h_intervals[idx].first, b = h_intervals[idx].second;
            std::vector<std::pair<double, double>> stk;
            stk.push_back({a, b});
            while (!stk.empty()) {
                auto [ha, hb] = stk.back();
                stk.pop_back();
                ConeSlice sl;
                bool ok = false;
                if (ha < 0.36) {
                    int M_t = (ha < 0.135) ? 18 : (ha < 0.16) ? 17 : (ha < 0.25) ? 16 : 13;
                    double rB_t = (ha < 0.25) ? 0.08 : 0.06;
                    int Ph_t = (ha < 0.16) ? 10 : (ha < 0.25) ? 8 : 6;
                    int Pd_t = (ha < 0.16) ? 10 : (ha < 0.25) ? 8 : 6;
                    ok = certify_taylor_cone_slice(ha, hb, rB_t, M_t, Ph_t, Pd_t, sl);
                } else {
                    int M_c = (ha < 0.28) ? 14 : (ha < 0.42) ? 12 : (ha < 0.80) ? 9 : 7;
                    ok = certify_cone_slice_cubic(ha, hb, M_c, sl);
                }
                if (ok) {
                    local_slices[idx].push_back(sl);
                } else {
                    if (hb - ha <= 1e-7) {
                        s1_fail.fetch_add(1);
                        fprintf(stderr, "FATAL: Stage 1 cone failed at h=[%.8f, %.8f]!\n", ha, hb);
                        break;
                    }
                    double hm = 0.5 * (ha + hb);
                    stk.push_back({hm, hb});
                    stk.push_back({ha, hm});
                }
            }
        }
    }
    if (s1_fail.load() > 0) return 1;
    std::vector<ConeSlice> slices;
    double min_v = 1e99, min_b = 1e99, min_g3 = 1e99, min_ccone = 1e99, min_rk = 1e99, min_rB = 1e99;
    int n_taylor = 0, n_cubic = 0;
    for (auto& vec : local_slices) {
        for (const auto& sl : vec) {
            slices.push_back(sl);
            if (sl.kind == 1) ++n_taylor; else ++n_cubic;
            min_v = std::min(min_v, sl.v_lo); min_b = std::min(min_b, sl.b_lo);
            min_g3 = std::min(min_g3, sl.gamma3_lo); min_ccone = std::min(min_ccone, sl.c_cone_lo);
            min_rk = std::min(min_rk, sl.rk); min_rB = std::min(min_rB, sl.d_hi);
        }
    }
    std::sort(slices.begin(), slices.end(), [](const ConeSlice& x, const ConeSlice& y) { return x.ha < y.ha; });

    // SOUNDNESS FIX #1: Strict contiguity asserted over BOTH h AND p0 = h^2!
    if (slices.empty() || slices.front().ha > h_min || slices.back().hb < h_max ||
        slices.front().p0a > p0_min || slices.back().p0b < p0_max) {
        fprintf(stderr, "FATAL: Stage 1 endpoint coverage gap!\n");
        return 1;
    }
    for (size_t i = 0; i + 1 < slices.size(); ++i) {
        if (slices[i].hb < slices[i + 1].ha || slices[i].p0b < slices[i + 1].p0a) {
            fprintf(stderr, "FATAL: Stage 1 internal gap between slice %zu and %zu!\n", i, i + 1);
            return 1;
        }
    }
    // Also certify kind=2 shifted C4-sector slices covering d in [0.08, 0.45] for every slice with ha < 0.21!
    std::vector<ConeSlice> slices2;
    std::vector<std::vector<ConeSlice>> local_s2(slices.size());
    #pragma omp parallel
    {
        fesetround(FE_UPWARD);
        #pragma omp for schedule(dynamic, 1)
        for (size_t i = 0; i < slices.size(); ++i) {
            if (slices[i].kind != 1 || slices[i].ha >= 0.21) continue;
            double ha = slices[i].ha, hb = slices[i].hb;
            std::vector<std::pair<double, double>> dstk;
            std::vector<double> d_pts = {slices[i].d_hi, 0.13, 0.19, 0.26, 0.35, 0.46};
            for (size_t k = 0; k + 1 < d_pts.size(); ++k)
                if (d_pts[k + 1] > d_pts[k]) dstk.push_back({d_pts[k], d_pts[k + 1]});
            while (!dstk.empty()) {
                auto [da, db] = dstk.back(); dstk.pop_back();
                ConeSlice s2;
                int M_t = (ha < 0.135) ? 18 : (ha < 0.16) ? 17 : 16;
                int Ph_t = (ha < 0.17) ? 10 : 8;
                int Pd_t = (da < 0.20) ? 8 : 6;
                if (certify_shifted_c4_slice(ha, hb, da, db, M_t, Ph_t, Pd_t, s2)) {
                    local_s2[i].push_back(s2);
                } else {
                    if (db - da <= 1e-4) {
                        s1_fail.fetch_add(1);
                        fprintf(stderr, "FATAL: Stage 1 kind=2 failed at h=[%.5f,%.5f] d=[%.5f,%.5f]\n", ha, hb, da, db);
                        break;
                    }
                    double dm = 0.5 * (da + db);
                    dstk.push_back({dm, db}); dstk.push_back({da, dm});
                }
            }
        }
    }
    if (s1_fail.load() > 0) return 1;
    for (auto& vec : local_s2) for (const auto& s2 : vec) slices2.push_back(s2);

    auto t_s1 = std::chrono::steady_clock::now();
    {
        fesetround(FE_TONEAREST);
        printf("[STAGE 1 PASS] %zu cone slices (%d Taylor, %d Cubic) + %zu shifted C4 slices in %.2fs!\n",
               slices.size(), n_taylor, n_cubic, slices2.size(), std::chrono::duration<double>(t_s1 - t_start).count());
        fesetround(FE_DOWNWARD);
        printf("  v_lo >= %.6e, b_lo >= %.6e, gamma3_lo >= %.6e, c_cone >= %.6e\n", min_v, min_b, min_g3, min_ccone);
        printf("  min rk = %.4e, min rB = %.4e (strict h & p0 contiguity verified!)\n", min_rk, min_rB);
        fflush(stdout);
        fesetround(FE_UPWARD);
    }

    // SOUNDNESS FIX #2: Explicit interval coverage tracker cov = bx.p0a (+ 2D cov_d over kind=1 union kind=2)!
    auto inside_cone_K = [&](const BoxK& bx) -> bool {
        double km = std::max(std::abs(bx.k1a), std::abs(bx.k2a)); // since k1, k2 <= 0
        double cov = bx.p0a;
        auto it = std::lower_bound(slices.begin(), slices.end(), bx.p0a,
                                   [](const ConeSlice& s, double val) { return s.p0b < val; });
        while (it != slices.end() && it->p0a <= cov && cov < bx.p0b) {
            if (it->p0b > cov) {
                if (km > it->rk || bx.db > it->d_hi) break;
                cov = it->p0b;
            }
            ++it;
        }
        if (cov >= bx.p0b) return true;
        if (bx.db > 0.46 || slices2.empty()) return false;
        // Check union of kind=1 and kind=2 across every p0-slice covering [bx.p0a, bx.p0b]!
        double cov_p = bx.p0a;
        auto it2 = std::lower_bound(slices.begin(), slices.end(), bx.p0a,
                                    [](const ConeSlice& s, double val) { return s.p0b < val; });
        while (it2 != slices.end() && it2->p0a <= cov_p && cov_p < bx.p0b) {
            if (it2->p0b > cov_p) {
                std::vector<std::pair<double, double>> dsegs;
                if (km <= it2->rk) dsegs.push_back({it2->d_lo, it2->d_hi});
                for (const auto& s2 : slices2) {
                    if (s2.p0a <= it2->p0a && s2.p0b >= it2->p0b && km <= s2.rk)
                        dsegs.push_back({s2.d_lo, s2.d_hi});
                }
                std::sort(dsegs.begin(), dsegs.end());
                double cov_d = bx.da;
                for (auto& seg : dsegs) {
                    if (seg.first <= cov_d && seg.second > cov_d) cov_d = seg.second;
                }
                if (cov_d < bx.db) return false;
                cov_p = it2->p0b;
            }
            ++it2;
        }
        return (cov_p >= bx.p0b);
    };

    // ================= STAGE 2: EXACT ROOT GRID + BINARY SPLIT TREES IN (p0, k1, k2, d) =================
    std::vector<double> p0_grid;
    {
        double hc = h_min;
        while (hc < h_max - 1e-12) {
            p0_grid.push_back(dn_mul(hc, hc));
            double step = (hc < 0.16) ? 0.004 : (hc < 0.21) ? 0.006 : (hc < 0.30) ? 0.01 :
                          (hc < 0.50) ? 0.025 : (hc < 1.00) ? 0.06 : 0.15;
            hc = std::min(h_max, hc + step);
        }
        p0_grid.push_back(p0_max);
    }
    // Keep root grid lean (d_cuts <= 0.015 only needed for h >= 0.36; handled cleanly by bisection!)
    std::vector<double> d_cuts = {0.0, 0.08, 0.22, 0.45, 0.70, 1.05, 1.60, PI_HI};
    std::vector<double> k_cuts = {-0.5, -0.25, -0.10, -0.04, -0.018, 0.0};

    std::vector<BoxK> root_boxes;
    for (size_t ip = 0; ip + 1 < p0_grid.size(); ++ip)
        for (size_t id = 0; id + 1 < d_cuts.size(); ++id)
            for (size_t i1 = 0; i1 + 1 < k_cuts.size(); ++i1)
                for (size_t i2 = 0; i2 + 1 < k_cuts.size(); ++i2)
                    root_boxes.push_back({p0_grid[ip], p0_grid[ip + 1], k_cuts[i1], k_cuts[i1 + 1],
                                          k_cuts[i2], k_cuts[i2 + 1], d_cuts[id], d_cuts[id + 1]});

    printf("Stage 2 root grid: %zu boxes across %zu p0-slabs...\n", root_boxes.size(), p0_grid.size() - 1);
    fflush(stdout);

    std::vector<std::vector<TreeNode>> trees(root_boxes.size());
    std::atomic<long long> cnt_aff(0), cnt_s2(0), cnt_skip(0), cnt_fail(0);
    std::atomic<int> max_d(0);
    double global_min_ratio_all = 1e99, global_min_ratio_ge1 = 1e99;

    #pragma omp parallel reduction(min:global_min_ratio_all, global_min_ratio_ge1)
    {
        fesetround(FE_UPWARD);
        #pragma omp for schedule(dynamic, 1)
        for (size_t ri = 0; ri < root_boxes.size(); ++ri) {
            
            build_tree_rec(root_boxes[ri], 0, 26, slices, trees[ri],
                           cnt_aff, cnt_s2, cnt_skip, cnt_fail, max_d,
                           global_min_ratio_all, global_min_ratio_ge1, inside_cone_K);
            
        }
    }

    auto t_end = std::chrono::steady_clock::now();
    for (const auto& sl : slices) {
        double cone_rat = dn_mul(2.0, dn_mul(sl.c_cone_lo, sl.b_lo));
        if (cone_rat < global_min_ratio_all) global_min_ratio_all = cone_rat;
        if (sl.ha >= 1.0 && cone_rat < global_min_ratio_ge1) global_min_ratio_ge1 = cone_rat;
    }

    for (const auto& s2 : slices2) {
        double cos_ub = std::min(1.0, up_mul(0.5, s2.d_hi));
        if (cos_ub > 0.0) {
            double rat = dn_div(s2.c_cone_lo, cos_ub);
            if (rat < global_min_ratio_all) global_min_ratio_all = rat;
            if (s2.ha >= 1.0 && rat < global_min_ratio_ge1) global_min_ratio_ge1 = rat;
        }
    }
    if (fegetround() != FE_UPWARD) { fprintf(stderr, "FATAL: rounding mode corrupted!\n"); return 1; }
    {
        fesetround(FE_TONEAREST);
        printf("\n[STAGE 2 %s] time=%.2fs (total=%.2fs)\n",
               (cnt_fail.load() == 0 ? "PASS" : "FAIL"),
               std::chrono::duration<double>(t_end - t_s1).count(),
               std::chrono::duration<double>(t_end - t_start).count());
        printf("  Leaves certified (4D Affine): %lld\n", cnt_aff.load());
        printf("  Leaves certified (2D Schur):  %lld\n", cnt_s2.load());
        printf("  Leaves skipped (inside cone): %lld\n", cnt_skip.load());
        printf("  Failed boxes:                 %lld\n", cnt_fail.load());
        printf("  Max subdivision depth:        %d\n", max_d.load());
        fesetround(FE_DOWNWARD);
        printf("  Certified min (E2-E1)/cos(B/2) on [%.4f, %.4f]: %.6e\n", h_min, h_max, global_min_ratio_all);
        if (h_max >= 1.0 && h_min <= 1.0)
            printf("  Certified min (E2-E1)/cos(B/2) on [1.0000, %.4f]: %.6e\n", h_max, global_min_ratio_ge1);
        fesetround(FE_UPWARD);
    }

    if (!cert_dir.empty() && cnt_fail.load() == 0) {
        std::string s1_path = cert_dir + "/stage1_slices.bin";
        FILE* f1 = fopen(s1_path.c_str(), "wb");
        if (!f1) { fprintf(stderr, "FATAL: cannot write %s\n", s1_path.c_str()); return 1; }
        uint32_t magic1 = 0x50433931; // "PC91"
        uint32_t nsl = (uint32_t)(slices.size() + slices2.size());
        fwrite(&magic1, 4, 1, f1);
        fwrite(&h_min, 8, 1, f1); fwrite(&h_max, 8, 1, f1);
        fwrite(&p0_min, 8, 1, f1); fwrite(&p0_max, 8, 1, f1);
        fwrite(&nsl, 4, 1, f1);
        auto write_sl = [&](const ConeSlice& sl) {
            fwrite(&sl.kind, 1, 1, f1);
            fwrite(&sl.M, 1, 1, f1); fwrite(&sl.Ph, 1, 1, f1); fwrite(&sl.Pd, 1, 1, f1);
            fwrite(&sl.ha, 8, 1, f1); fwrite(&sl.hb, 8, 1, f1);
            fwrite(&sl.p0a, 8, 1, f1); fwrite(&sl.p0b, 8, 1, f1);
            fwrite(&sl.d_lo, 8, 1, f1); fwrite(&sl.d_hi, 8, 1, f1);
            fwrite(&sl.rk, 8, 1, f1);
            fwrite(&sl.v_lo, 8, 1, f1); fwrite(&sl.b_lo, 8, 1, f1);
            fwrite(&sl.gamma3_lo, 8, 1, f1); fwrite(&sl.c_cone_lo, 8, 1, f1);
        };
        for (const auto& sl : slices) write_sl(sl);
        for (const auto& sl : slices2) write_sl(sl);
        fclose(f1);

        std::string s2_path = cert_dir + "/stage2_tree.bin";
        FILE* f2 = fopen(s2_path.c_str(), "wb");
        if (!f2) { fprintf(stderr, "FATAL: cannot write %s\n", s2_path.c_str()); return 1; }
        uint32_t magic2 = 0x50433932; // "PC92"
        uint32_t np = (uint32_t)p0_grid.size(), nd = (uint32_t)d_cuts.size(), nk = (uint32_t)k_cuts.size();
        fwrite(&magic2, 4, 1, f2);
        fwrite(&h_min, 8, 1, f2); fwrite(&h_max, 8, 1, f2);
        fwrite(&np, 4, 1, f2); fwrite(p0_grid.data(), 8, np, f2);
        fwrite(&nd, 4, 1, f2); fwrite(d_cuts.data(), 8, nd, f2);
        fwrite(&nk, 4, 1, f2); fwrite(k_cuts.data(), 8, nk, f2);
        for (size_t ri = 0; ri < root_boxes.size(); ++ri)
            write_tree_preorder(f2, trees[ri], 0);
        fclose(f2);
        printf("Exported certificates to %s\n", cert_dir.c_str());
    }
    return (cnt_fail.load() == 0) ? 0 : 1;
}
