#pragma once
#include <cfenv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <array>
#include <algorithm>

// Strict IEEE-754 Outward-Rounded Interval Arithmetic (FE_UPWARD mode)
// Compile with: g++ -O2 -std=c++20 -frounding-math -fno-fast-math -ffp-contract=off -fopenmp

inline void init_rounding_upward() {
    if (std::fesetround(FE_UPWARD) != 0) { std::fprintf(stderr, "FATAL: fesetround failed\n"); std::abort(); }
}

inline double add_up(double a, double b) { return a + b; }
inline double add_dn(double a, double b) { return -((-a) + (-b)); }
inline double sub_up(double a, double b) { return a - b; }
inline double sub_dn(double a, double b) { return -(b - a); }
inline double mul_up(double a, double b) { return a * b; }
inline double mul_dn(double a, double b) { return -((-a) * b); }
inline double div_up(double a, double b) { return a / b; }
inline double div_dn(double a, double b) { return -((-a) / b); }

inline double sqrt_up(double a) {
    if (a <= 0.0) return 0.0;
    double r = std::sqrt(a);
    while (mul_dn(r, r) < a) r = std::nextafter(r, INFINITY);
    return r;
}
inline double sqrt_dn(double a) {
    if (a <= 0.0) return 0.0;
    double r = std::sqrt(a);
    while (mul_up(r, r) > a) r = std::nextafter(r, 0.0);
    return r;
}

struct Ival {
    double lo, hi;
    constexpr Ival() : lo(0.0), hi(0.0) {}
    constexpr Ival(double x) : lo(x), hi(x) {}
    constexpr Ival(double l, double h) : lo(l), hi(h) {}
    double mid() const {
        double m = 0.5 * (lo + hi);
        if (m < lo) m = lo;
        if (m > hi) m = hi;
        return m;
    }
    double rad() const { double m = mid(); return std::max(sub_up(hi, m), sub_up(m, lo)); }
    double diam() const { return sub_up(hi, lo); }
    double abs_max() const { return std::max(std::abs(lo), std::abs(hi)); }
    bool contains_strict(const Ival& o) const { return lo < o.lo && o.hi < hi; }
    bool is_zero() const { return lo == 0.0 && hi == 0.0; }
};

inline Ival operator-(const Ival& a) { return Ival(-a.hi, -a.lo); }
inline Ival operator+(const Ival& a, const Ival& b) { return Ival(add_dn(a.lo, b.lo), add_up(a.hi, b.hi)); }
inline Ival operator-(const Ival& a, const Ival& b) { return Ival(sub_dn(a.lo, b.hi), sub_up(a.hi, b.lo)); }
inline Ival operator*(const Ival& a, const Ival& b) {
    double p1 = mul_dn(a.lo, b.lo), p2 = mul_dn(a.lo, b.hi), p3 = mul_dn(a.hi, b.lo), p4 = mul_dn(a.hi, b.hi);
    double q1 = mul_up(a.lo, b.lo), q2 = mul_up(a.lo, b.hi), q3 = mul_up(a.hi, b.lo), q4 = mul_up(a.hi, b.hi);
    return Ival(std::min({p1, p2, p3, p4}), std::max({q1, q2, q3, q4}));
}
inline Ival operator/(const Ival& a, const Ival& b) {
    if (b.lo <= 0.0 && b.hi >= 0.0) { std::fprintf(stderr, "FATAL: div0\n"); std::abort(); }
    double p1 = div_dn(a.lo, b.lo), p2 = div_dn(a.lo, b.hi), p3 = div_dn(a.hi, b.lo), p4 = div_dn(a.hi, b.hi);
    double q1 = div_up(a.lo, b.lo), q2 = div_up(a.lo, b.hi), q3 = div_up(a.hi, b.lo), q4 = div_up(a.hi, b.hi);
    return Ival(std::min({p1, p2, p3, p4}), std::max({q1, q2, q3, q4}));
}
inline Ival& operator+=(Ival& a, const Ival& b) { a = a + b; return a; }
inline Ival& operator-=(Ival& a, const Ival& b) { a = a - b; return a; }
inline Ival& operator*=(Ival& a, const Ival& b) { a = a * b; return a; }
inline Ival hull(const Ival& a, const Ival& b) { return Ival(std::min(a.lo, b.lo), std::max(a.hi, b.hi)); }
inline Ival sqr(const Ival& a) {
    if (a.lo >= 0.0) return Ival(mul_dn(a.lo, a.lo), mul_up(a.hi, a.hi));
    if (a.hi <= 0.0) return Ival(mul_dn(a.hi, a.hi), mul_up(a.lo, a.lo));
    double mx = std::max(-a.lo, a.hi);
    return Ival(0.0, mul_up(mx, mx));
}
// Fast scalar-interval product (avoids 4-way min/max!)
inline Ival smul(double c, const Ival& a) {
    if (c >= 0.0) return Ival(mul_dn(c, a.lo), mul_up(c, a.hi));
    return Ival(mul_dn(c, a.hi), mul_up(c, a.lo));
}

static constexpr Ival IV_PI(0x1.921fb54442d18p+1, 0x1.921fb54442d19p+1);
static constexpr Ival IV_LN2(0x1.62e42fefa39efp-1, 0x1.62e42fefa39f0p-1);

inline Ival exp_pt(double x) {
    if (x < -700.0) return Ival(0.0, 1e-300);
    if (x > 700.0) { std::fprintf(stderr, "FATAL: exp overflow\n"); std::abort(); }
    int k = (int)std::lrint(x / 0.6931471805599453);
    Ival r = Ival(x) - Ival((double)k) * IV_LN2;
    Ival sum(1.0), term(1.0);
    double fact = 1.0;
    for (int n = 1; n <= 17; ++n) { term = term * r / Ival((double)n); sum += term; fact *= n; }
    double rabs = r.abs_max(), rpow = 1.0;
    for (int n = 0; n < 18; ++n) rpow = mul_up(rpow, rabs);
    double rem = mul_up(div_up(rpow, mul_dn(fact, 18.0)), 1.6);
    sum += Ival(-rem, rem);
    return Ival(std::ldexp(std::max(0.0, sum.lo), k), std::ldexp(sum.hi, k));
}
inline Ival iexp(const Ival& a) { return Ival(exp_pt(a.lo).lo, exp_pt(a.hi).hi); }

inline void isincos_pt(double x, Ival& s_out, Ival& c_out) {
    Ival half_pi = IV_PI * Ival(0.5);
    long long q = (long long)std::llround(x / 1.5707963267948966);
    Ival r = Ival(x) - Ival((double)q) * half_pi;
    Ival r2 = sqr(r), cs(1.0), c_term(1.0), sn = r, s_term = r;
    for (int n = 1; n <= 9; ++n) {
        c_term = -(c_term * r2) / Ival((double)((2*n-1)*(2*n))); cs += c_term;
        s_term = -(s_term * r2) / Ival((double)((2*n)*(2*n+1))); sn += s_term;
    }
    double rabs = r.abs_max(), r20 = 1.0;
    for (int i = 0; i < 20; ++i) r20 = mul_up(r20, rabs);
    double rem_c = div_up(r20, 2.43290200817664e18);
    double rem_s = div_up(mul_up(r20, rabs), 5.109094217170944e19);
    cs = Ival(std::max(-1.0, sub_dn(cs.lo, rem_c)), std::min(1.0, add_up(cs.hi, rem_c)));
    sn = Ival(std::max(-1.0, sub_dn(sn.lo, rem_s)), std::min(1.0, add_up(sn.hi, rem_s)));
    int m = (int)((q % 4 + 4) % 4);
    if (m == 0)      { s_out =  sn; c_out =  cs; }
    else if (m == 1) { s_out =  cs; c_out = -sn; }
    else if (m == 2) { s_out = -sn; c_out = -cs; }
    else             { s_out = -cs; c_out =  sn; }
}
inline void isincos(const Ival& a, Ival& s_out, Ival& c_out) {
    double m = a.mid(), r = a.rad();
    Ival sm, cm; isincos_pt(m, sm, cm);
    s_out = Ival(std::max(-1.0, sub_dn(sm.lo, r)), std::min(1.0, add_up(sm.hi, r)));
    c_out = Ival(std::max(-1.0, sub_dn(cm.lo, r)), std::min(1.0, add_up(cm.hi, r)));
}

inline void verify_rounding_mode() {
    init_rounding_upward();
    volatile double one = 1.0, eps = 1e-16;
    if (!(add_up(one, eps) > 1.0 && add_dn(one, eps) == 1.0)) std::abort();
    volatile double x = 1.0 + 1e-15;
    if (!(mul_dn(x, x) < mul_up(x, x))) std::abort();
}

template<int M, int P>
struct RigorousKS {
    static constexpr int N = 2 * M;
    using VecI = std::array<Ival, N>;
    using VecD = std::array<double, N>;
    using MatI = std::array<std::array<Ival, N>, N>;
    using MatD = std::array<std::array<double, N>, N>;

    double nu;
    Ival q;
    std::array<Ival, M+2> lam;
    std::array<Ival, M+1> half_kq;
    std::array<Ival, M+1> kq_iv;
    std::array<double, 3*M+4> nu_pow_up, nu_inv_up;
    double tail_gain_up;

    explicit RigorousKS(double nu_ = 1.6) : nu(nu_) {
        q = IV_PI / Ival(11.0);
        for (int k = 1; k <= M + 1; ++k) {
            Ival kq = Ival((double)k) * q, kq2 = sqr(kq);
            lam[k] = kq2 - sqr(kq2);
            if (k <= M) { half_kq[k] = Ival(0.5 * k) * q; kq_iv[k] = kq; }
        }
        nu_pow_up[0] = 1.0; nu_inv_up[0] = 1.0;
        double nu_inv = div_up(1.0, nu);
        for (int k = 1; k <= 3*M + 3; ++k) {
            nu_pow_up[k] = mul_up(nu_pow_up[k-1], nu);
            nu_inv_up[k] = mul_up(nu_inv_up[k-1], nu_inv);
        }
        Ival g = (Ival((double)(M + 1)) * q) / (Ival(2.0) * (-lam[M + 1]));
        tail_gain_up = g.hi;
    }

    void nonlin(const VecI& y, VecI& out) const {
        for (int k = 1; k <= M; ++k) {
            Ival sr(0.0), si(0.0);
            for (int j = 1; j < k; ++j) {
                const Ival& ar = y[2*(j-1)], &ai = y[2*(j-1)+1];
                const Ival& br = y[2*(k-j-1)], &bi = y[2*(k-j-1)+1];
                sr += ar * br - ai * bi;
                si += ar * bi + ai * br;
            }
            for (int j = 1; j <= M - k; ++j) {
                const Ival& ar = y[2*(k+j-1)], &ai = y[2*(k+j-1)+1];
                const Ival& br = y[2*(j-1)], &bi = y[2*(j-1)+1];
                sr += smul(2.0, ar * br + ai * bi);
                si += smul(2.0, ai * br - ar * bi);
            }
            out[2*(k-1)]   =  half_kq[k] * si;
            out[2*(k-1)+1] = -half_kq[k] * sr;
        }
    }

    void jacobian(const VecI& y, MatI& J, bool include_lin = true) const {
        for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) J[i][j] = Ival(0.0);
        for (int k = 1; k <= M; ++k) {
            int kr = 2*(k-1), ki = kr + 1;
            if (include_lin) { J[kr][kr] = lam[k]; J[ki][ki] = lam[k]; }
            const Ival& f2 = kq_iv[k];
            for (int j = 1; j < k; ++j) {
                int jr = 2*(j-1), ji = jr + 1;
                const Ival& br = y[2*(k-j-1)], &bi = y[2*(k-j-1)+1];
                J[kr][jr] += f2 * bi;  J[kr][ji] += f2 * br;
                J[ki][jr] += -f2 * br; J[ki][ji] += f2 * bi;
            }
            for (int j = 1; j <= M - k; ++j) {
                int ar_i = 2*(k+j-1), ai_i = ar_i + 1, br_i = 2*(j-1), bi_i = br_i + 1;
                const Ival& ar = y[ar_i], &ai = y[ai_i], &br = y[br_i], &bi = y[bi_i];
                J[kr][ar_i] += -f2 * bi; J[kr][ai_i] += f2 * br;
                J[ki][ar_i] += -f2 * br; J[ki][ai_i] += -f2 * bi;
                J[kr][br_i] += f2 * ai;  J[kr][bi_i] += -f2 * ar;
                J[ki][br_i] += -f2 * ar; J[ki][bi_i] += -f2 * ai;
            }
        }
    }

    static double c_abs_up(const Ival& re, const Ival& im) {
        double r = re.abs_max(), i = im.abs_max();
        return sqrt_up(add_up(mul_up(r, r), mul_up(i, i)));
    }

    double bound_B_tail(const VecI& Y, double R) const {
        double B_ff = 0.0;
        for (int k = M + 1; k <= 2 * M; ++k) {
            Ival sr(0.0), si(0.0);
            for (int j = k - M; j <= M; ++j) {
                const Ival& ar = Y[2*(j-1)], &ai = Y[2*(j-1)+1];
                const Ival& br = Y[2*(k-j-1)], &bi = Y[2*(k-j-1)+1];
                sr += ar * br - ai * bi;
                si += ar * bi + ai * br;
            }
            B_ff = add_up(B_ff, mul_up(mul_up(2.0, c_abs_up(sr, si)), nu_pow_up[k]));
        }
        double Y_nu = 0.0;
        for (int k = 1; k <= M; ++k)
            Y_nu = add_up(Y_nu, mul_up(mul_up(2.0, c_abs_up(Y[2*(k-1)], Y[2*(k-1)+1])), nu_pow_up[k]));
        return add_up(add_up(B_ff, mul_up(mul_up(2.0, Y_nu), R)), mul_up(R, R));
    }

    void bound_tau(const VecI& Y, double R, std::array<double, M+1>& tau_bar) const {
        std::array<double, M+1> abs_c;
        for (int k = 1; k <= M; ++k) abs_c[k] = c_abs_up(Y[2*(k-1)], Y[2*(k-1)+1]);
        double R2_half = mul_up(0.5, mul_up(R, R));
        for (int k = 1; k <= M; ++k) {
            double mx = 0.0;
            for (int j = M + 1; j <= M + k; ++j) {
                double val = mul_up(abs_c[j - k], nu_inv_up[j]);
                if (val > mx) mx = val;
            }
            tau_bar[k] = mul_up(half_kq[k].hi, add_up(mul_up(R, mx), mul_up(R2_half, nu_inv_up[2*M + 2 + k])));
        }
    }

    void taylor_jet(const VecI& z0, std::array<VecI, P+1>& jet) const {
        jet[0] = z0;
        for (int r = 0; r < P; ++r) {
            Ival inv_rp1 = Ival(1.0) / Ival((double)(r + 1));
            for (int k = 1; k <= M; ++k) {
                Ival sr(0.0), si(0.0);
                for (int p = 0; p <= r; ++p) {
                    const auto& A = jet[p]; const auto& B = jet[r - p];
                    for (int j = 1; j < k; ++j) {
                        sr += A[2*(j-1)] * B[2*(k-j-1)] - A[2*(j-1)+1] * B[2*(k-j-1)+1];
                        si += A[2*(j-1)] * B[2*(k-j-1)+1] + A[2*(j-1)+1] * B[2*(k-j-1)];
                    }
                    for (int j = 1; j <= M - k; ++j) {
                        const Ival& ar = A[2*(k+j-1)], &ai = A[2*(k+j-1)+1];
                        const Ival& br = B[2*(j-1)],   &bi = B[2*(j-1)+1];
                        sr += smul(2.0, ar * br + ai * bi);
                        si += smul(2.0, ai * br - ar * bi);
                    }
                }
                jet[r + 1][2*(k-1)]   = (lam[k] * jet[r][2*(k-1)]   + half_kq[k] * si) * inv_rp1;
                jet[r + 1][2*(k-1)+1] = (lam[k] * jet[r][2*(k-1)+1] - half_kq[k] * sr) * inv_rp1;
            }
        }
    }

    // Rigorous inverse of an approximately orthogonal matrix Q (using Pinv = Q^T, Neumann series on I - Q^T Q)!
    struct OrthoInv {
        MatD QT;
        double factor;
        bool ok;
        explicit OrthoInv(const MatD& Q) : ok(false) {
            for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) QT[i][j] = Q[j][i];
            double alpha = 0.0;
            for (int i = 0; i < N; ++i) {
                double rsum = 0.0;
                for (int j = 0; j < N; ++j) {
                    Ival e = (i == j) ? Ival(1.0) : Ival(0.0);
                    for (int k = 0; k < N; ++k) e -= smul(QT[i][k], Ival(Q[k][j]));
                    rsum = add_up(rsum, e.abs_max());
                }
                if (rsum > alpha) alpha = rsum;
            }
            if (!(alpha < 0.1)) return;
            factor = div_up(alpha, sub_dn(1.0, alpha));
            ok = true;
        }
        VecI apply(const VecI& v) const {
            VecI w; double winf = 0.0;
            for (int i = 0; i < N; ++i) {
                Ival s(0.0);
                for (int j = 0; j < N; ++j) s += smul(QT[i][j], v[j]);
                w[i] = s; winf = std::max(winf, s.abs_max());
            }
            double err = mul_up(factor, winf);
            Ival eiv(-err, err);
            for (int i = 0; i < N; ++i) w[i] += eiv;
            return w;
        }
        MatI apply_mat(const MatI& M_iv) const {
            MatI W;
            for (int j = 0; j < N; ++j) {
                double winf = 0.0;
                for (int i = 0; i < N; ++i) {
                    Ival s(0.0);
                    for (int k = 0; k < N; ++k) s += smul(QT[i][k], M_iv[k][j]);
                    W[i][j] = s; winf = std::max(winf, s.abs_max());
                }
                double err = mul_up(factor, winf);
                Ival eiv(-err, err);
                for (int i = 0; i < N; ++i) W[i][j] += eiv;
            }
            return W;
        }
    };

    static void ortho_MGS(const MatD& A, MatD& Q) {
        std::array<int, N> perm; VecD nrm;
        for (int j = 0; j < N; ++j) {
            perm[j] = j; double s = 0.0; for (int i = 0; i < N; ++i) s += A[i][j]*A[i][j]; nrm[j] = s;
        }
        std::sort(perm.begin(), perm.end(), [&](int a, int b){ return nrm[a] > nrm[b]; });
        for (int col = 0; col < N; ++col) {
            int j = perm[col]; VecD v;
            for (int i = 0; i < N; ++i) v[i] = A[i][j];
            for (int k = 0; k < col; ++k) {
                double dot = 0.0; for (int i = 0; i < N; ++i) dot += v[i] * Q[i][k];
                for (int i = 0; i < N; ++i) v[i] -= dot * Q[i][k];
            }
            // Second pass of MGS for near-machine-epsilon orthogonality!
            for (int k = 0; k < col; ++k) {
                double dot = 0.0; for (int i = 0; i < N; ++i) dot += v[i] * Q[i][k];
                for (int i = 0; i < N; ++i) v[i] -= dot * Q[i][k];
            }
            double vn = 0.0; for (int i = 0; i < N; ++i) vn += v[i]*v[i]; vn = std::sqrt(vn);
            if (vn < 1e-13) {
                for (int e = 0; e < N; ++e) {
                    v.fill(0.0); v[e] = 1.0;
                    for (int k = 0; k < col; ++k) {
                        double dot = 0.0; for (int i = 0; i < N; ++i) dot += v[i] * Q[i][k];
                        for (int i = 0; i < N; ++i) v[i] -= dot * Q[i][k];
                    }
                    vn = 0.0; for (int i = 0; i < N; ++i) vn += v[i]*v[i]; vn = std::sqrt(vn);
                    if (vn > 1e-6) break;
                }
            }
            for (int i = 0; i < N; ++i) Q[i][col] = v[i] / vn;
        }
    }

    struct State {
        VecD x;
        MatD C;
        VecI r0;
        MatD Q;
        VecI r;
        double R_tail;

        VecI box() const {
            VecI out;
            for (int i = 0; i < N; ++i) {
                Ival s(x[i]);
                for (int j = 0; j < N; ++j) {
                    s += smul(C[i][j], r0[j]);
                    s += smul(Q[i][j], r[j]);
                }
                out[i] = s;
            }
            return out;
        }
    };

    bool step(State& st, double h, VecI* Y_rough_out = nullptr, double* R_encl_out = nullptr) const {
        auto Y0 = st.box();
        double R0 = st.R_tail;

        // 1) Rough enclosure (Y, R_encl)
        VecI Y = Y0;
        double R_encl = add_up(mul_up(R0, 1.5), 1e-10);
        std::array<double, M+1> e_min;
        for (int k = 4; k <= M; ++k) e_min[k] = iexp(lam[k] * Ival(h)).lo;
        Ival e_tail = iexp(lam[M + 1] * Ival(h));

        bool rough_ok = false;
        std::array<double, M+1> tau_bar;
        double B_tail_val = 0.0;
        for (int it = 0; it < 25; ++it) {
            B_tail_val = bound_B_tail(Y, R_encl);
            double R_rhs = add_up(R0, mul_up(tail_gain_up, B_tail_val));
            bound_tau(Y, R_encl, tau_bar);
            VecI nl; nonlin(Y, nl);
            VecI Y_next;
            bool ok = (R_rhs < R_encl);
            for (int k = 1; k <= 3; ++k) {
                for (int comp = 0; comp < 2; ++comp) {
                    int idx = 2*(k-1) + comp;
                    Ival f_tot = lam[k] * Y[idx] + nl[idx] + Ival(-tau_bar[k], tau_bar[k]);
                    Y_next[idx] = Y0[idx] + Ival(0.0, h) * f_tot;
                    if (!Y[idx].contains_strict(Y_next[idx])) ok = false;
                }
            }
            for (int k = 4; k <= M; ++k) {
                Ival inv_nl = Ival(1.0) / (-lam[k]);
                Ival a0(e_min[k]), one_m_a0 = Ival(1.0) - a0;
                for (int comp = 0; comp < 2; ++comp) {
                    int idx = 2*(k-1) + comp;
                    Ival B_iv = (nl[idx] + Ival(-tau_bar[k], tau_bar[k])) * inv_nl;
                    Y_next[idx] = hull(Y0[idx], a0 * Y0[idx] + one_m_a0 * B_iv);
                    if (!Y[idx].contains_strict(Y_next[idx])) ok = false;
                }
            }
            if (ok) { rough_ok = true; break; }
            double inf = (it < 5) ? 1.15 : 1.5;
            for (int i = 0; i < N; ++i) {
                double m = Y_next[i].mid(), r = add_up(mul_up(Y_next[i].rad(), inf), 1e-14);
                Y[i] = Ival(sub_dn(m, r), add_up(m, r));
            }
            if (R_rhs >= R_encl) R_encl = add_up(mul_up(R_rhs, 1.3), 1e-11);
        }
        if (!rough_ok) return false;
        if (Y_rough_out) *Y_rough_out = Y;
        if (R_encl_out) *R_encl_out = R_encl;

        // 2) Componentwise Duhamel tail-perturbation bound E_bar
        VecD phi_up;
        for (int k = 1; k <= M; ++k) {
            Ival ph = (iexp(lam[k] * Ival(h)) - Ival(1.0)) / lam[k];
            phi_up[2*(k-1)] = phi_up[2*(k-1)+1] = ph.hi;
        }
        MatI J_Y; jacobian(Y, J_Y, false);
        MatD A_bar;
        for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) A_bar[i][j] = J_Y[i][j].abs_max();
        VecD E_bar;
        for (int i = 0; i < N; ++i) E_bar[i] = add_up(mul_up(1.2, mul_up(phi_up[i], tau_bar[i/2 + 1])), 1e-16);
        bool e_ok = false;
        for (int it = 0; it < 15; ++it) {
            VecD rhs_e; bool ok = true;
            for (int i = 0; i < N; ++i) {
                double s = tau_bar[i/2 + 1];
                for (int j = 0; j < N; ++j) s = add_up(s, mul_up(A_bar[i][j], E_bar[j]));
                rhs_e[i] = mul_up(phi_up[i], s);
                if (!(rhs_e[i] < E_bar[i])) ok = false;
            }
            if (ok) { e_ok = true; break; }
            for (int i = 0; i < N; ++i) E_bar[i] = add_up(mul_up(1.15, rhs_e[i]), 1e-16);
        }
        if (!e_ok) return false;

        // 3) Pure Galerkin Taylor jets
        VecI x_iv; for (int i = 0; i < N; ++i) x_iv[i] = Ival(st.x[i]);
        std::array<VecI, P+1> jet_x, jet_Y, jet_Y0;
        taylor_jet(x_iv, jet_x);
        taylor_jet(Y, jet_Y);
        taylor_jet(Y0, jet_Y0);

        Ival h_iv(h);
        VecI phi_x, rem_tot;
        Ival hP(1.0); for (int r = 0; r < P; ++r) hP *= h_iv;
        for (int i = 0; i < N; ++i) {
            Ival s = jet_x[P - 1][i];
            for (int r = P - 2; r >= 0; --r) s = s * h_iv + jet_x[r][i];
            phi_x[i] = s;
            rem_tot[i] = hP * jet_Y[P][i] + Ival(-E_bar[i], E_bar[i]);
        }

        // 4) Fast variational matrix A_mat = DT_{P-1}(Y0) with hoisted loop & zero-skipping!
        std::array<MatI, P> J0;
        for (int p = 0; p < P - 1; ++p) jacobian(jet_Y0[p], J0[p], p == 0);
        std::vector<MatI> V(P);
        for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) V[0][i][j] = (i == j) ? Ival(1.0) : Ival(0.0);
        for (int r = 0; r < P - 1; ++r) {
            for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) V[r + 1][i][j] = Ival(0.0);
            for (int p = 0; p <= r; ++p) {
                const auto& Jp = J0[p];
                const auto& Vr = V[r - p];
                for (int i = 0; i < N; ++i) {
                    for (int l = 0; l < N; ++l) {
                        const Ival& c = Jp[i][l];
                        if (c.is_zero()) continue;
                        for (int j = 0; j < N; ++j) {
                            if (!Vr[l][j].is_zero()) V[r + 1][i][j] += c * Vr[l][j];
                        }
                    }
                }
            }
            Ival inv_rp1 = Ival(1.0) / Ival((double)(r + 1));
            for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) V[r + 1][i][j] *= inv_rp1;
        }
        MatI A_mat;
        for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) {
            Ival s = V[P - 1][i][j];
            for (int r = P - 2; r >= 0; --r) s = s * h_iv + V[r][i][j];
            A_mat[i][j] = s;
        }

        // 5) Lohner QR update with exact orthogonal Q_new & rigorous recentering!
        std::fesetround(FE_TONEAREST);
        VecD x_new;
        for (int i = 0; i < N; ++i) x_new[i] = 0.5 * (phi_x[i].lo + phi_x[i].hi);
        MatD A_mid, C_new, AQ_mid, Q_new;
        for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) A_mid[i][j] = 0.5 * (A_mat[i][j].lo + A_mat[i][j].hi);
        for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) {
            double sc = 0.0, sq = 0.0;
            for (int l = 0; l < N; ++l) { sc += A_mid[i][l] * st.C[l][j]; sq += A_mid[i][l] * st.Q[l][j]; }
            C_new[i][j] = sc; AQ_mid[i][j] = sq;
        }
        MatD AQ_sc;
        for (int j = 0; j < N; ++j) {
            double sc = std::max(std::max(std::abs(st.r[j].lo), std::abs(st.r[j].hi)), 1e-25);
            for (int i = 0; i < N; ++i) AQ_sc[i][j] = AQ_mid[i][j] * sc;
        }
        ortho_MGS(AQ_sc, Q_new);
        init_rounding_upward();

        OrthoInv Qinv(Q_new);
        if (!Qinv.ok) return false;

        VecI z_err;
        for (int i = 0; i < N; ++i) {
            Ival s = (phi_x[i] - Ival(x_new[i])) + rem_tot[i];
            for (int j = 0; j < N; ++j) {
                if (st.r0[j].is_zero()) continue;
                Ival ac(0.0);
                for (int l = 0; l < N; ++l) ac += smul(st.C[l][j], A_mat[i][l]);
                s += (ac - Ival(C_new[i][j])) * st.r0[j];
            }
            z_err[i] = s;
        }
        MatI M_AQ;
        for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) {
            Ival s(0.0);
            for (int l = 0; l < N; ++l) s += smul(st.Q[l][j], A_mat[i][l]);
            M_AQ[i][j] = s;
        }
        MatI G = Qinv.apply_mat(M_AQ);
        VecI r_new = Qinv.apply(z_err);
        for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) r_new[i] += G[i][j] * st.r[j];

        // Rigorous recentering of r_new around 0!
        VecD rm;
        for (int j = 0; j < N; ++j) rm[j] = r_new[j].mid();
        VecI x_shifted, rec_err;
        for (int i = 0; i < N; ++i) {
            Ival s(x_new[i]);
            for (int j = 0; j < N; ++j) s += smul(Q_new[i][j], Ival(rm[j]));
            x_new[i] = s.mid();
            rec_err[i] = s - Ival(x_new[i]);
        }
        VecI rec_r = Qinv.apply(rec_err);
        for (int j = 0; j < N; ++j) r_new[j] = (r_new[j] - Ival(rm[j])) + rec_r[j];

        st.x = x_new;
        st.C = C_new;
        st.Q = Q_new;
        st.r = r_new;
        st.R_tail = add_up(mul_up(e_tail.hi, R0), mul_up(tail_gain_up, B_tail_val));
        return true;
    }

    // Exact order-P Taylor column-propagated decomposition on tau in tau_iv subset [0, h_ex]!
    // Given st at time t_s and already-verified rough enclosure (Y, R_encl) on [t_s, t_s + h_ex],
    // computes F0_iv = F_M(st.x), rem_pt_iv (higher-order point Taylor + remainder + E_bar),
    // and propagated interval columns C_prop[:, j] = (I + sum_{r=1}^{P-1} tau^r w_r(C[:, j]))
    // and Q_prop[:, j] = (I + sum_{r=1}^{P-1} tau^r w_r(Q[:, j])) preserving inertial-manifold cancellation!
    bool interval_step_cols(const State& st, double h_ex, const Ival& tau_iv,
                            const VecI& Y, double R_encl,
                            VecI& F0_iv, VecI& rem_pt_iv, MatI& C_prop, MatI& Q_prop) const {
        auto Y0 = st.box();
        // 1) Componentwise Duhamel tail-perturbation bound E_bar on [0, h_ex]
        std::array<double, M+1> tau_bar;
        bound_tau(Y, R_encl, tau_bar);
        VecD phi_up;
        for (int k = 1; k <= M; ++k) {
            Ival ph = (iexp(lam[k] * Ival(h_ex)) - Ival(1.0)) / lam[k];
            phi_up[2*(k-1)] = phi_up[2*(k-1)+1] = ph.hi;
        }
        MatI J_Y; jacobian(Y, J_Y, false);
        MatD A_bar;
        for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) A_bar[i][j] = J_Y[i][j].abs_max();
        VecD E_bar;
        for (int i = 0; i < N; ++i) E_bar[i] = add_up(mul_up(1.2, mul_up(phi_up[i], tau_bar[i/2 + 1])), 1e-16);
        bool e_ok = false;
        for (int it = 0; it < 15; ++it) {
            VecD rhs_e; bool ok = true;
            for (int i = 0; i < N; ++i) {
                double s = tau_bar[i/2 + 1];
                for (int j = 0; j < N; ++j) s = add_up(s, mul_up(A_bar[i][j], E_bar[j]));
                rhs_e[i] = mul_up(phi_up[i], s);
                if (!(rhs_e[i] < E_bar[i])) ok = false;
            }
            if (ok) { e_ok = true; break; }
            for (int i = 0; i < N; ++i) E_bar[i] = add_up(mul_up(1.15, rhs_e[i]), 1e-16);
        }
        if (!e_ok) return false;

        // 2) Pure Galerkin Taylor jets at x0, Y, Y0
        VecI x_iv; for (int i = 0; i < N; ++i) x_iv[i] = Ival(st.x[i]);
        std::array<VecI, P+1> jet_x, jet_Y, jet_Y0;
        taylor_jet(x_iv, jet_x);
        taylor_jet(Y, jet_Y);
        taylor_jet(Y0, jet_Y0);
        F0_iv = jet_x[1];

        std::array<Ival, P+1> tau_pow;
        tau_pow[0] = Ival(1.0);
        for (int r = 1; r <= P; ++r) tau_pow[r] = tau_pow[r - 1] * tau_iv;
        for (int i = 0; i < N; ++i) {
            Ival s(0.0);
            for (int r = 2; r <= P - 1; ++r) s += jet_x[r][i] * tau_pow[r];
            s += jet_Y[P][i] * tau_pow[P] + Ival(-E_bar[i], E_bar[i]);
            rem_pt_iv[i] = s;
        }

        // 3) Column-by-column variational Taylor jets preserving inertial-manifold cancellation!
        std::array<MatI, P> J0;
        for (int p = 0; p < P - 1; ++p) jacobian(jet_Y0[p], J0[p], p == 0);
        auto prop_col = [&](const VecD& col_in, VecI& col_out) {
            std::array<VecI, P> w;
            for (int i = 0; i < N; ++i) w[0][i] = Ival(col_in[i]);
            for (int r = 0; r < P - 1; ++r) {
                for (int i = 0; i < N; ++i) w[r + 1][i] = Ival(0.0);
                for (int p = 0; p <= r; ++p) {
                    const auto& Jp = J0[p];
                    const auto& wr = w[r - p];
                    for (int i = 0; i < N; ++i) {
                        Ival s(0.0);
                        for (int l = 0; l < N; ++l)
                            if (!Jp[i][l].is_zero() && !wr[l].is_zero()) s += Jp[i][l] * wr[l];
                        w[r + 1][i] += s;
                    }
                }
                Ival inv_rp1 = Ival(1.0) / Ival((double)(r + 1));
                for (int i = 0; i < N; ++i) w[r + 1][i] *= inv_rp1;
            }
            for (int i = 0; i < N; ++i) {
                Ival s = w[0][i];
                for (int r = 1; r <= P - 1; ++r) s += w[r][i] * tau_pow[r];
                col_out[i] = s;
            }
        };
        for (int j = 0; j < N; ++j) {
            if (!st.r0[j].is_zero()) {
                VecD col; for (int i = 0; i < N; ++i) col[i] = st.C[i][j];
                VecI out; prop_col(col, out);
                for (int i = 0; i < N; ++i) C_prop[i][j] = out[i];
            } else {
                for (int i = 0; i < N; ++i) C_prop[i][j] = Ival(0.0);
            }
            if (!st.r[j].is_zero()) {
                VecD col; for (int i = 0; i < N; ++i) col[i] = st.Q[i][j];
                VecI out; prop_col(col, out);
                for (int i = 0; i < N; ++i) Q_prop[i][j] = out[i];
            } else {
                for (int i = 0; i < N; ++i) Q_prop[i][j] = Ival(0.0);
            }
        }
        return true;
    }
};
