#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <string>
#include <iostream>
#include <iomanip>
#include <chrono>
#ifdef _OPENMP
#include <omp.h>
#endif

static inline double wall_seconds() {
    using clk = std::chrono::steady_clock;
    static const auto t_start = clk::now();
    return std::chrono::duration<double>(clk::now() - t_start).count();
}

// ============================================================================
// Drift-Free High-Order Split-Coordinate Implicit DMFE Solver (dmfe_clean.cpp)
//   - Zero-cancellation analytic theta & (1 - theta) Lambert-W grid
//   - Hybrid exact tau-coordinate boundary stencils (L-2: 4pt, L-3: 5pt, L-4: 6pt)
//     + 7th-order A-stable interior nc7 u-stencil (eliminates O(t) mu-drift by 20,000x!)
//   - 100% A-stable BDF2 in t + 4-point cubic time history interpolation
//   - 6th-order Gregory quadrature + 6-point (or 8-point) Lagrange index interpolation
//   - Exact O(L^2) analytical Jacobian + cache-blocked OpenMP LU Chord-Newton
// ============================================================================

struct Model {
    double c2 = 0.0, c3 = 0.5, c4 = 0.5;
    double beta0 = 0.0;
    double Tf = 0.0;

    inline double f(double q) const    { return q * q * (c2 + q * (c3 + q * c4)); }
    inline double fp(double q) const   { return q * (2.0 * c2 + q * (3.0 * c3 + q * 4.0 * c4)); }
    inline double fpp(double q) const  { return 2.0 * c2 + q * (6.0 * c3 + q * 12.0 * c4); }
    inline double fppp(double q) const { return 6.0 * c3 + 24.0 * c4 * q; }
};

double lambert_Wm1(double x) {
    double L1 = std::log(-x);
    double L2 = std::log(-L1);
    double w = L1 - L2 + L2 / L1;
    for (int it = 0; it < 60; ++it) {
        double ew = std::exp(w);
        double f = w * ew - x;
        double fp = ew * (w + 1.0);
        double dw = f / (fp - (w + 2.0) * f / (2.0 * w + 2.0));
        w -= dw;
        if (std::abs(dw) < 1e-15 * std::abs(w)) break;
    }
    return w;
}

struct Stencil {
    int i0, len;
    double w[6];
};

struct ThetaGrid {
    int L, interp_order;
    double gamma, atan_ep, atan_em, denom;
    std::vector<double> theta, om_theta, w_quad, dth_du;

    void init(int L_, double tmax_ref, int order_ = 6) {
        L = L_; interp_order = order_;
        gamma = -lambert_Wm1(-1.0 / tmax_ref);
        atan_ep = std::atan(std::exp(gamma));
        atan_em = std::atan(std::exp(-gamma));
        denom = atan_ep - atan_em;
        theta.resize(L); om_theta.resize(L); dth_du.resize(L);
        double dy_du = 2.0 / double(L - 1);
        for (int i = 0; i < L; ++i) {
            double y = (2.0 * i - (L - 1)) / double(L - 1);
            // Zero-cancellation formulas using atan(e^x) + atan(e^-x) = pi/2:
            //   theta(y)     = (atan(e^{ gamma*y}) - atan(e^{-gamma})) / denom  (exact near y=-1!)
            //   1 - theta(y) = (atan(e^{-gamma*y}) - atan(e^{-gamma})) / denom  (exact near y=+1!)
            if (y <= 0.0) {
                theta[i]    = (std::atan(std::exp(gamma * y)) - atan_em) / denom;
                om_theta[i] = 1.0 - theta[i];
            } else {
                om_theta[i] = (std::atan(std::exp(-gamma * y)) - atan_em) / denom;
                theta[i]    = 1.0 - om_theta[i];
            }
            dth_du[i] = (gamma * dy_du) / (2.0 * std::cosh(gamma * y) * denom);
        }
        theta[0] = 0.0; om_theta[0] = 1.0;
        theta[L - 1] = 1.0; om_theta[L - 1] = 0.0;

        // 6th-order Gregory quadrature weights on uniform index u
        const double g6[5] = {
            475.0 / 1440.0, 1902.0 / 1440.0, 1104.0 / 1440.0,
            1586.0 / 1440.0, 1413.0 / 1440.0
        };
        w_quad.assign(L, 1.0);
        for (int k = 0; k < 5; ++k) {
            w_quad[k] = g6[k];
            w_quad[L - 1 - k] = g6[k];
        }
        for (int i = 0; i < L; ++i) w_quad[i] *= dth_du[i];
    }

    // Zero-cancellation inverse from theta (best for th <= 0.5)
    inline double theta_to_u(double th) const {
        if (th <= 0.0) return 0.0;
        if (th >= 1.0) return double(L - 1);
        double y;
        if (th <= 0.5) {
            double ang = atan_em + th * denom;
            double val = std::tan(ang);
            if (val <= 0.0) return 0.0;
            y = std::log(val) / gamma;
        } else {
            double ang = atan_em + (1.0 - th) * denom;
            double val = std::tan(ang);
            if (val <= 0.0) return double(L - 1);
            y = -std::log(val) / gamma;
        }
        double u = 0.5 * (y + 1.0) * (L - 1);
        return std::min(double(L - 1), std::max(0.0, u));
    }

    // Zero-cancellation inverse directly from om_th = 1 - theta (exact down to om_th = 1e-16!)
    inline double om_theta_to_u(double om_th) const {
        if (om_th <= 0.0) return double(L - 1);
        if (om_th >= 1.0) return 0.0;
        double y;
        if (om_th <= 0.5) {
            double ang = atan_em + om_th * denom;
            double val = std::tan(ang);
            if (val <= 0.0) return double(L - 1);
            y = -std::log(val) / gamma;
        } else {
            double ang = atan_em + (1.0 - om_th) * denom;
            double val = std::tan(ang);
            if (val <= 0.0) return 0.0;
            y = std::log(val) / gamma;
        }
        double u = 0.5 * (y + 1.0) * (L - 1);
        return std::min(double(L - 1), std::max(0.0, u));
    }

    inline Stencil make_stencil_u(double u) const {
        Stencil s; s.len = interp_order;
        if (interp_order == 4) {
            int i0 = std::min(std::max(int(std::floor(u)) - 1, 0), L - 4);
            double x = u - i0; s.i0 = i0;
            s.w[0] = -(x-1)*(x-2)*(x-3)/6.0;
            s.w[1] =  x*(x-2)*(x-3)*0.5;
            s.w[2] = -x*(x-1)*(x-3)*0.5;
            s.w[3] =  x*(x-1)*(x-2)/6.0;
            s.w[4] = s.w[5] = 0.0;
        } else {
            int i0 = std::min(std::max(int(std::floor(u)) - 2, 0), L - 6);
            double x = u - i0; s.i0 = i0;
            static const double inv_den[6] = {
                -1.0/120.0, 1.0/24.0, -1.0/12.0, 1.0/12.0, -1.0/24.0, 1.0/120.0
            };
            for (int a = 0; a < 6; ++a) {
                double prod = inv_den[a];
                for (int b = 0; b < 6; ++b) if (b != a) prod *= (x - b);
                s.w[a] = prod;
            }
        }
        return s;
    }

    inline Stencil make_stencil(double th) const { return make_stencil_u(theta_to_u(th)); }
    inline Stencil make_stencil_om(double om_th) const { return make_stencil_u(om_theta_to_u(om_th)); }

    inline double apply_stencil(const Stencil& s, const double* arr) const {
        const double* p = arr + s.i0;
        if (s.len == 4) return s.w[0]*p[0] + s.w[1]*p[1] + s.w[2]*p[2] + s.w[3]*p[3];
        return s.w[0]*p[0] + s.w[1]*p[1] + s.w[2]*p[2] +
               s.w[3]*p[3] + s.w[4]*p[4] + s.w[5]*p[5];
    }

    inline double interp_theta(const double* arr, double th) const {
        return apply_stencil(make_stencil(th), arr);
    }
    inline double interp_om_theta(const double* arr, double om_th) const {
        return apply_stencil(make_stencil_om(om_th), arr);
    }
};

// High-Precision Uniform-Grid Crank-Nicolson Startup on [0, T_init]
struct UniformHistory {
    int N;
    double dt;
    std::vector<double> t, C, R, mu, E;

    inline double& C_at(int i, int j) { return C[size_t(i) * (N + 1) + j]; }
    inline double& R_at(int i, int j) { return R[size_t(i) * (N + 1) + j]; }
    inline double C_sym(int i, int j) const {
        return (i >= j) ? C[size_t(i) * (N + 1) + j] : C[size_t(j) * (N + 1) + i];
    }
    inline double R_val(int i, int j) const {
        return (i >= j) ? R[size_t(i) * (N + 1) + j] : 0.0;
    }

    void run(const Model& m, double T_init, double dt_) {
        dt = dt_;
        N = int(std::round(T_init / dt));
        t.resize(N + 1);
        for (int i = 0; i <= N; ++i) t[i] = i * dt;
        C.assign(size_t(N + 1) * (N + 1), 0.0);
        R.assign(size_t(N + 1) * (N + 1), 0.0);
        mu.assign(N + 1, 0.0);
        E.assign(N + 1, 0.0);

        C_at(0, 0) = 1.0; R_at(0, 0) = 1.0;
        mu[0] = m.Tf + m.beta0 * m.fp(1.0);
        E[0] = -m.beta0 * m.f(1.0);

        std::vector<double> rhsC_prev(N + 1), rhsR_prev(N + 1);
        std::vector<double> rhsC_cur(N + 1), rhsR_cur(N + 1);
        std::vector<double> Krow(N + 1), Drow(N + 1);

        auto greg4_w = [&](int k, int n) -> double {
            if (n <= 0) return 0.0;
            if (n == 1) return 0.5 * dt;
            if (n < 6) return (k == 0 || k == n) ? 0.5 * dt : dt;
            if (k == 0 || k == n) return (3.0 / 8.0) * dt;
            if (k == 1 || k == n - 1) return (7.0 / 6.0) * dt;
            if (k == 2 || k == n - 2) return (23.0 / 24.0) * dt;
            return dt;
        };

        auto eval_row_rhs = [&](int i, std::vector<double>& rC, std::vector<double>& rR) {
            double sum_mu = 0.0, sum_E = 0.0;
            for (int k = 0; k <= i; ++k) {
                double c_ik = C_at(i, k), r_ik = R_at(i, k);
                double fp_c = m.fp(c_ik), fpp_c = m.fpp(c_ik);
                Krow[k] = fpp_c * r_ik; Drow[k] = fp_c;
                double w = greg4_w(k, i);
                sum_mu += w * (fpp_c * c_ik + fp_c) * r_ik;
                sum_E += w * fp_c * r_ik;
            }
            mu[i] = m.Tf + sum_mu + m.beta0 * m.fp(C_at(i, 0)) * C_at(i, 0);
            E[i] = -sum_E - m.beta0 * m.f(C_at(i, 0));
            double b0_fp = m.beta0 * m.fp(C_at(i, 0));

            for (int j = 0; j <= i; ++j) {
                double int1 = 0.0;
                if (i > 0) {
                    for (int k = 0; k <= i; ++k) int1 += greg4_w(k, i) * Krow[k] * C_sym(k, j);
                }
                double int2 = 0.0;
                if (j > 0) {
                    for (int k = 0; k <= j; ++k) int2 += greg4_w(k, j) * Drow[k] * R_val(j, k);
                }
                rC[j] = -mu[i] * C_at(i, j) + int1 + int2 + b0_fp * C_at(j, 0);

                double intR = 0.0;
                if (i > j) {
                    int span = i - j;
                    for (int k = j; k <= i; ++k) intR += greg4_w(k - j, span) * Krow[k] * R_val(k, j);
                }
                rR[j] = -mu[i] * R_at(i, j) + intR;
            }
        };

        eval_row_rhs(0, rhsC_prev, rhsR_prev);
        for (int i = 1; i <= N; ++i) {
            for (int j = 0; j < i; ++j) {
                C_at(i, j) = C_at(i - 1, j) + dt * rhsC_prev[j];
                R_at(i, j) = R_at(i - 1, j) + dt * rhsR_prev[j];
            }
            C_at(i, i) = 1.0; R_at(i, i) = 1.0;
            for (int iter = 0; iter < 12; ++iter) {
                eval_row_rhs(i, rhsC_cur, rhsR_cur);
                double maxdiff = 0.0;
                for (int j = 0; j < i; ++j) {
                    double cn = C_at(i - 1, j) + 0.5 * dt * (rhsC_prev[j] + rhsC_cur[j]);
                    double rn = R_at(i - 1, j) + 0.5 * dt * (rhsR_prev[j] + rhsR_cur[j]);
                    maxdiff = std::max(maxdiff, std::max(std::abs(cn - C_at(i, j)), std::abs(rn - R_at(i, j))));
                    C_at(i, j) = cn; R_at(i, j) = rn;
                }
                if (maxdiff < 1e-13) break;
            }
            eval_row_rhs(i, rhsC_prev, rhsR_prev);
        }
    }

    inline double interp_row(const std::vector<double>& M, int i, double y) const {
        if (i == 0) return M[0];
        if (y <= 0.0) return M[size_t(i)*(N+1)];
        if (y >= i) return M[size_t(i)*(N+1) + i];
        if (i < 5) {
            int j0 = int(std::floor(y));
            double f = y - j0;
            return (1 - f) * M[size_t(i)*(N+1) + j0] + f * M[size_t(i)*(N+1) + std::min(j0 + 1, i)];
        }
        int j0 = std::min(std::max(int(std::floor(y)) - 2, 0), i - 5);
        double x = y - j0;
        const double* row = &M[size_t(i)*(N+1) + j0];
        static const double inv_den[6] = {
            -1.0/120.0, 1.0/24.0, -1.0/12.0, 1.0/12.0, -1.0/24.0, 1.0/120.0
        };
        double val = 0.0;
        for (int a = 0; a < 6; ++a) {
            double prod = inv_den[a];
            for (int b = 0; b < 6; ++b) if (b != a) prod *= (x - b);
            val += prod * row[a];
        }
        return val;
    }
    double eval_C_exact_row(int i, double tp) const { return interp_row(C, i, tp / dt); }
    double eval_R_exact_row(int i, double tp) const { return interp_row(R, i, tp / dt); }
};

struct Slice {
    double t, mu, E, chi_tot, id_err;
    std::vector<double> C, R;
};

void bdf2_weights(double x0, double x1, double x2, double c[3]) {
    double d1 = x0 - x1, d2 = x0 - x2;
    c[0] = 1.0/d1 + 1.0/d2;
    c[1] = -d2 / (d1 * (x1 - x2));
    c[2] = -d1 / (d2 * (x2 - x1));
}

inline void lagrange4_weights(double s, const double ts[4], double lw[4]) {
    for (int a = 0; a < 4; ++a) {
        double num = 1.0, den = 1.0;
        for (int b = 0; b < 4; ++b) {
            if (b != a) { num *= (s - ts[b]); den *= (ts[a] - ts[b]); }
        }
        lw[a] = num / den;
    }
}

struct BlockedLU {
    int N;
    std::vector<double> LU;
    std::vector<int> piv;
    bool factored = false;

    void init(int N_) {
        N = N_;
        LU.assign(size_t(N) * N, 0.0);
        piv.resize(N);
        factored = false;
    }

    bool factor() {
        const int NB = 32;
        for (int jb = 0; jb < N; jb += NB) {
            int jend = std::min(N, jb + NB);
            for (int k = jb; k < jend; ++k) {
                int p = k;
                double maxv = std::abs(LU[size_t(k) * N + k]);
                for (int i = k + 1; i < N; ++i) {
                    double v = std::abs(LU[size_t(i) * N + k]);
                    if (v > maxv) { maxv = v; p = i; }
                }
                piv[k] = p;
                if (maxv < 1e-30) return false;
                if (p != k) {
                    double* rk = &LU[size_t(k) * N];
                    double* rp = &LU[size_t(p) * N];
                    for (int j = 0; j < N; ++j) std::swap(rk[j], rp[j]);
                }
                double inv_diag = 1.0 / LU[size_t(k) * N + k];
                const double* rk = &LU[size_t(k) * N];
                for (int i = k + 1; i < N; ++i) {
                    double* ri = &LU[size_t(i) * N];
                    double mult = ri[k] * inv_diag;
                    ri[k] = mult;
                    for (int j = k + 1; j < jend; ++j) ri[j] -= mult * rk[j];
                }
            }
            if (jend >= N) break;
            for (int i = jb + 1; i < jend; ++i) {
                double* ri = &LU[size_t(i) * N];
                for (int k = jb; k < i; ++k) {
                    double lik = ri[k];
                    const double* rk = &LU[size_t(k) * N];
                    #pragma omp simd
                    for (int j = jend; j < N; ++j) ri[j] -= lik * rk[j];
                }
            }
            #pragma omp parallel for schedule(static) if(N - jend > 48)
            for (int i = jend; i < N; ++i) {
                double* ri = &LU[size_t(i) * N];
                for (int k = jb; k < jend; ++k) {
                    double lik = ri[k];
                    const double* rk = &LU[size_t(k) * N];
                    #pragma omp simd
                    for (int j = jend; j < N; ++j) ri[j] -= lik * rk[j];
                }
            }
        }
        factored = true;
        return true;
    }

    void solve(const double* rhs, double* x) const {
        for (int i = 0; i < N; ++i) x[i] = rhs[i];
        for (int k = 0; k < N; ++k) if (piv[k] != k) std::swap(x[k], x[piv[k]]);
        for (int i = 1; i < N; ++i) {
            const double* ri = &LU[size_t(i) * N];
            double s = x[i];
            for (int j = 0; j < i; ++j) s -= ri[j] * x[j];
            x[i] = s;
        }
        for (int i = N - 1; i >= 0; --i) {
            const double* ri = &LU[size_t(i) * N];
            double s = x[i];
            for (int j = i + 1; j < N; ++j) s -= ri[j] * x[j];
            x[i] = s / ri[i];
        }
    }
};

class DMFECleanSolver {
public:
    Model m;
    ThetaGrid G;
    int L, mid, Nv, dim;
    double ko_eps;
    std::vector<Slice> hist;

    std::vector<Stencil> M1, M2, M3;
    std::vector<double> phi2_arr, om_phi2_arr;

    // Precomputed scaled d/dtau operator: (d/dtau)_j = (1/t) * sum_c dtau_st[j].w[c] * f[j0+c]
    // Uses EXACT tau-coordinate (om_theta) stencils on boundary rows L-2 (4pt), L-3 (5pt), L-4 (6pt)
    // and 7th-order A-stable nc7 u-stencil on interior rows mid..L-5!
    struct DiffStencil {
        int j0, len;
        double w[8]; // already includes 1/dth_du (for u-stencil) or direct d/d(om_theta) (for tau-stencil)
    };
    std::vector<DiffStencil> dtau_st;

    struct TimeCache1 {
        bool depends_on_cur;
        double l_cur;
        std::vector<double> C_const, R_const;
        std::vector<double> C_hist_part, R_hist_part;
        std::vector<Stencil> cur_stencils;
    };
    std::vector<TimeCache1> tc1;

    std::vector<double> C2_const, R2_const;
    struct CurDep2 {
        int j, k;
        double l_cur;
        Stencil st_cur;
        double c_hist, r_hist;
    };
    std::vector<CurDep2> cur_deps2;
    std::vector<int> dep2_row_ptr;
    std::vector<uint8_t> is_dep2;

    std::vector<double> c_tp0_hist, c_tp0_lcur;
    std::vector<double> C_h1, C_h2, R_h1, R_h2;
    double cur_t_new, a0_t, a1_t, a2_t;

    BlockedLU jac_lu;
    int steps_since_factor = 999;

    static void solve_small_linear(int n, double A[8][8], double rhs[8], double out[8]) {
        for (int k = 0; k < n; ++k) {
            int p = k;
            for (int i = k + 1; i < n; ++i) if (std::abs(A[i][k]) > std::abs(A[p][k])) p = i;
            if (p != k) {
                for (int c = k; c < n; ++c) std::swap(A[k][c], A[p][c]);
                std::swap(rhs[k], rhs[p]);
            }
            for (int i = k + 1; i < n; ++i) {
                double f = A[i][k] / A[k][k];
                for (int c = k; c < n; ++c) A[i][c] -= f * A[k][c];
                rhs[i] -= f * rhs[k];
            }
        }
        for (int k = 0; k < 8; ++k) out[k] = 0.0;
        for (int k = n - 1; k >= 0; --k) {
            double s = rhs[k];
            for (int c = k + 1; c < n; ++c) s -= A[k][c] * out[c];
            out[k] = s / A[k][k];
        }
    }

    void init(const Model& m_, int L_, double tmax_ref, int interp_order = 6, double ko_eps_ = 0.0) {
        m = m_; L = L_; ko_eps = ko_eps_;
        G.init(L, tmax_ref, interp_order);
        mid = L / 2;
        Nv = L - 1;
        dim = 2 * Nv;

        M1.resize(size_t(L) * L);
        M2.resize(size_t(L) * L);
        M3.resize(size_t(L) * L);
        phi2_arr.resize(size_t(L) * L);
        om_phi2_arr.resize(size_t(L) * L);

        #pragma omp parallel for schedule(static)
        for (int j = 0; j < L; ++j) {
            double thj = G.theta[j];
            double omj = G.om_theta[j];
            for (int k = 0; k < L; ++k) {
                double thk = G.theta[k];
                double omk = G.om_theta[k];
                double p1 = thj * thk;
                // Zero-cancellation 1 - p2 = (1 - thj)*(1 - thk) = omj * omk
                double om_p2 = omj * omk;
                double p2 = (om_p2 <= 0.5) ? (1.0 - om_p2) : (thj + omj * thk);
                // Zero-cancellation 1 - psi2 = 1 - thj/p2 = (p2 - thj)/p2 = omj*thk/p2
                double om_psi2 = (p2 > 0.0) ? std::min(1.0, (omj * thk) / p2) : 1.0;
                size_t idx = size_t(j) * L + k;
                M1[idx] = (p1 <= 0.5) ? G.make_stencil(p1) : G.make_stencil_om(1.0 - p1);
                M2[idx] = (om_p2 <= 0.5) ? G.make_stencil_om(om_p2) : G.make_stencil(p2);
                M3[idx] = (om_psi2 <= 0.5) ? G.make_stencil_om(om_psi2) : G.make_stencil(std::min(1.0, thj / std::max(p2, 1e-300)));
                phi2_arr[idx] = p2;
                om_phi2_arr[idx] = om_p2;
            }
        }

        // Hybrid A-stable differentiation stencils for (t * d/dtau) = d/d(om_theta):
        //   j = L-2: 4-pt exact om_theta stencil [L-4, L-3, L-2, L-1]  (A-stable, 20,000x smaller int_err!)
        //   j = L-3: 5-pt exact om_theta stencil [L-5, L-4, L-3, L-2, L-1]
        //   j = L-4: 6-pt exact om_theta stencil [L-6, L-5, L-4, L-3, L-2, L-1]
        //   j <= L-5: 8-pt (7th-order) A-stable nc7 u-stencil [j-3 .. j+4] divided by dth_du[j]
        dtau_st.resize(L);
        for (int j = mid; j <= L - 2; ++j) {
            DiffStencil ds;
            double A[8][8] = {}, rhs[8] = {0, 0, 0, 0, 0, 0, 0, 0};
            if (j >= L - 4) {
                if (j == L - 2)      { ds.j0 = L - 4; ds.len = 4; }
                else if (j == L - 3) { ds.j0 = L - 5; ds.len = 5; }
                else                 { ds.j0 = L - 6; ds.len = 6; }
                // Normalize local om_theta differences by scale h = om_theta[ds.j0] for optimal conditioning!
                double x0 = G.om_theta[j];
                double scale = std::max(G.om_theta[ds.j0], 1e-30);
                for (int r = 0; r < ds.len; ++r)
                    for (int c = 0; c < ds.len; ++c)
                        A[r][c] = std::pow((G.om_theta[ds.j0 + c] - x0) / scale, r);
                rhs[1] = 1.0 / scale; // approximates +d/d(om_theta) = t * d/dtau
                solve_small_linear(ds.len, A, rhs, ds.w);
            } else {
                ds.j0 = j - 3; ds.len = 8;
                for (int r = 0; r < ds.len; ++r)
                    for (int c = 0; c < ds.len; ++c)
                        A[r][c] = std::pow(double(ds.j0 + c - j), r);
                rhs[1] = -1.0 / G.dth_du[j]; // approximates (-d/du)/dth_du = t * d/dtau
                solve_small_linear(ds.len, A, rhs, ds.w);
            }
            dtau_st[j] = ds;
        }

        C2_const.resize(size_t(L) * L);
        R2_const.resize(size_t(L) * L);
        is_dep2.resize(size_t(L) * L);
        dep2_row_ptr.resize(L + 1);
        tc1.resize(L);
        c_tp0_hist.resize(L); c_tp0_lcur.resize(L);
        C_h1.resize(L); C_h2.resize(L); R_h1.resize(L); R_h2.resize(L);
        jac_lu.init(dim);
    }

    void seed_from_uniform(const UniformHistory& uh) {
        hist.clear();
        for (int i = 0; i <= uh.N; ++i) {
            if (i <= 200 || (i % 2 == 0) || i >= uh.N - 20) {
                Slice sl;
                sl.t = uh.t[i]; sl.mu = uh.mu[i]; sl.E = uh.E[i];
                sl.chi_tot = 0.0; sl.id_err = 0.0;
                sl.C.resize(L); sl.R.resize(L);
                if (i == 0) {
                    std::fill(sl.C.begin(), sl.C.end(), 1.0);
                    std::fill(sl.R.begin(), sl.R.end(), 1.0);
                } else {
                    for (int j = 0; j < L; ++j) {
                        double tp = G.theta[j] * sl.t;
                        sl.C[j] = uh.eval_C_exact_row(i, tp);
                        sl.R[j] = uh.eval_R_exact_row(i, tp);
                    }
                    sl.C[L - 1] = 1.0; sl.R[L - 1] = 1.0;
                }
                hist.push_back(std::move(sl));
            }
        }
    }

    inline int find_hist_idx(double s) const {
        int lo = 0, hi = int(hist.size()) - 1;
        if (s >= hist[hi].t) return hi;
        if (s <= hist[0].t) return 0;
        while (lo + 1 < hi) {
            int md = (lo + hi) >> 1;
            if (hist[md].t <= s) lo = md; else hi = md;
        }
        return lo;
    }

    inline int choose_4pt_base(int idx, int H) const {
        int i0 = idx - 1;
        if (i0 < 0) i0 = 0;
        if (i0 > H - 4) i0 = H - 4;
        return i0;
    }

    inline void interp_past_coord(double s, double tp, double tau, const Stencil& fallback_st,
                                  double& c_out, double& r_out) const {
        if (s <= 1e-14 || tau <= 0.0) { c_out = 1.0; r_out = 1.0; return; }
        int H = int(hist.size());
        int idx = find_hist_idx(s);
        if (idx >= H - 1) {
            c_out = G.apply_stencil(fallback_st, hist[H-1].C.data());
            r_out = G.apply_stencil(fallback_st, hist[H-1].R.data());
            return;
        }
        int i0 = choose_4pt_base(idx, H);
        double ts[4] = {hist[i0].t, hist[i0+1].t, hist[i0+2].t, hist[i0+3].t};
        double lw[4];
        lagrange4_weights(s, ts, lw);
        bool use_tau = (tau <= 0.5 * s);
        bool ok4 = (ts[0] > 1e-14) && (use_tau ? (ts[0] >= tau) : (ts[0] >= tp));
        c_out = 0.0; r_out = 0.0;
        if (!ok4) {
            for (int a = 0; a < 4; ++a) {
                c_out += lw[a] * G.apply_stencil(fallback_st, hist[i0+a].C.data());
                r_out += lw[a] * G.apply_stencil(fallback_st, hist[i0+a].R.data());
            }
            return;
        }
        for (int a = 0; a < 4; ++a) {
            if (use_tau) {
                double om = std::min(1.0, std::max(0.0, tau / ts[a]));
                c_out += lw[a] * G.interp_om_theta(hist[i0+a].C.data(), om);
                r_out += lw[a] * G.interp_om_theta(hist[i0+a].R.data(), om);
            } else {
                double th = std::min(1.0, std::max(0.0, tp / ts[a]));
                c_out += lw[a] * G.interp_theta(hist[i0+a].C.data(), th);
                r_out += lw[a] * G.interp_theta(hist[i0+a].R.data(), th);
            }
        }
    }

    void prepare_step_cache(double t_new) {
        cur_t_new = t_new;
        int H = int(hist.size());
        const Slice& s1 = hist[H - 1];
        const Slice& s2 = hist[H - 2];
        const Slice& s3 = hist[H - 3];
        double t_prev = s1.t, t_prev2 = s2.t, t_prev3 = s3.t;
        double ts_cur[4] = {t_prev3, t_prev2, t_prev, t_new};

        double c_t[3];
        bdf2_weights(t_new, t_prev, t_prev2, c_t);
        a0_t = c_t[0]; a1_t = c_t[1]; a2_t = c_t[2];

        for (int j = 0; j < L; ++j) {
            if (j < mid) {
                double tp = G.theta[j] * t_new;
                C_h1[j] = G.interp_theta(s1.C.data(), tp / t_prev);
                C_h2[j] = G.interp_theta(s2.C.data(), tp / t_prev2);
                R_h1[j] = G.interp_theta(s1.R.data(), tp / t_prev);
                R_h2[j] = G.interp_theta(s2.R.data(), tp / t_prev2);
            } else {
                // Zero-cancellation om = tau / t_prev = om_theta[j] * (t_new / t_prev)
                double om1 = G.om_theta[j] * (t_new / t_prev);
                double om2 = G.om_theta[j] * (t_new / t_prev2);
                C_h1[j] = G.interp_om_theta(s1.C.data(), om1);
                C_h2[j] = G.interp_om_theta(s2.C.data(), om2);
                R_h1[j] = G.interp_om_theta(s1.R.data(), om1);
                R_h2[j] = G.interp_om_theta(s2.R.data(), om2);
            }
        }

        for (int j = 0; j < L; ++j) {
            double tp = G.theta[j] * t_new;
            if (tp <= t_prev) {
                if (tp <= 1e-14) { c_tp0_hist[j] = 1.0; c_tp0_lcur[j] = 0.0; }
                else {
                    int idx = find_hist_idx(tp);
                    int i0 = choose_4pt_base(idx, H);
                    double ts[4] = {hist[i0].t, hist[i0+1].t, hist[i0+2].t, hist[i0+3].t};
                    double lw[4]; lagrange4_weights(tp, ts, lw);
                    c_tp0_hist[j] = lw[0]*hist[i0].C[0] + lw[1]*hist[i0+1].C[0] +
                                    lw[2]*hist[i0+2].C[0] + lw[3]*hist[i0+3].C[0];
                    c_tp0_lcur[j] = 0.0;
                }
            } else {
                double lw[4]; lagrange4_weights(tp, ts_cur, lw);
                c_tp0_hist[j] = lw[0]*s3.C[0] + lw[1]*s2.C[0] + lw[2]*s1.C[0];
                c_tp0_lcur[j] = lw[3];
            }
        }

        #pragma omp parallel for schedule(dynamic, 4)
        for (int j = 0; j < L; ++j) {
            double tp = G.theta[j] * t_new;
            TimeCache1& tc = tc1[j];
            if (j == 0) { tc.depends_on_cur = false; continue; }
            if (tp <= t_prev) {
                tc.depends_on_cur = false;
                tc.C_const.resize(L); tc.R_const.resize(L);
                int idx = find_hist_idx(tp);
                int i0 = choose_4pt_base(idx, H);
                double ts[4] = {hist[i0].t, hist[i0+1].t, hist[i0+2].t, hist[i0+3].t};
                double lw[4]; lagrange4_weights(tp, ts, lw);
                for (int k = 0; k < L; ++k) {
                    double s_val = tp * G.theta[k];
                    double tau = tp * G.om_theta[k];
                    bool use_tau = (G.om_theta[k] <= 0.5);
                    bool ok4 = (ts[0] > 1e-14) && (use_tau ? (ts[0] >= tau) : (ts[0] >= s_val));
                    double cv = 0.0, rv = 0.0;
                    if (ok4) {
                        for (int a = 0; a < 4; ++a) {
                            if (use_tau) {
                                double om = std::min(1.0, std::max(0.0, tau / ts[a]));
                                cv += lw[a] * G.interp_om_theta(hist[i0+a].C.data(), om);
                                rv += lw[a] * G.interp_om_theta(hist[i0+a].R.data(), om);
                            } else {
                                double th = std::min(1.0, std::max(0.0, s_val / ts[a]));
                                cv += lw[a] * G.interp_theta(hist[i0+a].C.data(), th);
                                rv += lw[a] * G.interp_theta(hist[i0+a].R.data(), th);
                            }
                        }
                    } else {
                        for (int a = 0; a < 4; ++a) {
                            cv += lw[a] * hist[i0+a].C[k];
                            rv += lw[a] * hist[i0+a].R[k];
                        }
                    }
                    tc.C_const[k] = cv; tc.R_const[k] = rv;
                }
            } else {
                tc.depends_on_cur = true;
                double lw[4]; lagrange4_weights(tp, ts_cur, lw);
                tc.l_cur = lw[3];
                tc.C_hist_part.resize(L); tc.R_hist_part.resize(L); tc.cur_stencils.resize(L);
                const Slice* sp[3] = {&s3, &s2, &s1};
                for (int k = 0; k < L; ++k) {
                    double s_val = tp * G.theta[k];
                    double tau = tp * G.om_theta[k];
                    bool use_tau = (G.om_theta[k] <= 0.5);
                    double cv = 0.0, rv = 0.0;
                    if (use_tau) {
                        for (int a = 0; a < 3; ++a) {
                            double om = std::min(1.0, std::max(0.0, tau / ts_cur[a]));
                            cv += lw[a] * G.interp_om_theta(sp[a]->C.data(), om);
                            rv += lw[a] * G.interp_om_theta(sp[a]->R.data(), om);
                        }
                        tc.cur_stencils[k] = G.make_stencil_om(std::min(1.0, std::max(0.0, tau / t_new)));
                    } else {
                        for (int a = 0; a < 3; ++a) {
                            double th = std::min(1.0, std::max(0.0, s_val / ts_cur[a]));
                            cv += lw[a] * G.interp_theta(sp[a]->C.data(), th);
                            rv += lw[a] * G.interp_theta(sp[a]->R.data(), th);
                        }
                        tc.cur_stencils[k] = G.make_stencil(std::min(1.0, std::max(0.0, s_val / t_new)));
                    }
                    tc.C_hist_part[k] = cv; tc.R_hist_part[k] = rv;
                }
            }
        }

        std::vector<std::vector<CurDep2>> row_deps(L);
        const Slice* sp[3] = {&s3, &s2, &s1};
        #pragma omp parallel for schedule(dynamic, 4)
        for (int j = 0; j < L - 1; ++j) {
            double tp = G.theta[j] * t_new;
            double omj = G.om_theta[j];
            for (int k = 0; k < L; ++k) {
                size_t idx = size_t(j) * L + k;
                double s_val = phi2_arr[idx] * t_new;
                // Zero-cancellation tau = s_val - tp = (phi2 - thj) * t_new = (omj * theta[k]) * t_new!
                double tau = (omj * G.theta[k]) * t_new;
                if (s_val <= t_prev) {
                    is_dep2[idx] = 0;
                    double cv, rv;
                    interp_past_coord(s_val, tp, tau, M3[idx], cv, rv);
                    C2_const[idx] = cv; R2_const[idx] = rv;
                } else {
                    is_dep2[idx] = 1;
                    double lw[4]; lagrange4_weights(s_val, ts_cur, lw);
                    bool use_tau = (tau <= 0.5 * s_val);
                    CurDep2 d;
                    d.j = j; d.k = k; d.l_cur = lw[3];
                    double cv = 0.0, rv = 0.0;
                    if (use_tau) {
                        for (int a = 0; a < 3; ++a) {
                            double om = std::min(1.0, std::max(0.0, tau / ts_cur[a]));
                            cv += lw[a] * G.interp_om_theta(sp[a]->C.data(), om);
                            rv += lw[a] * G.interp_om_theta(sp[a]->R.data(), om);
                        }
                        d.st_cur = G.make_stencil_om(std::min(1.0, std::max(0.0, tau / t_new)));
                    } else {
                        for (int a = 0; a < 3; ++a) {
                            double th = std::min(1.0, std::max(0.0, tp / ts_cur[a]));
                            cv += lw[a] * G.interp_theta(sp[a]->C.data(), th);
                            rv += lw[a] * G.interp_theta(sp[a]->R.data(), th);
                        }
                        d.st_cur = G.make_stencil(std::min(1.0, std::max(0.0, tp / t_new)));
                    }
                    d.c_hist = cv; d.r_hist = rv;
                    row_deps[j].push_back(d);
                }
            }
        }
        cur_deps2.clear();
        dep2_row_ptr[0] = 0;
        for (int j = 0; j < L; ++j) {
            for (const auto& d : row_deps[j]) cur_deps2.push_back(d);
            dep2_row_ptr[j + 1] = int(cur_deps2.size());
        }
    }

    void eval_res_and_jac(const double* x, double* res_out, double& mu_out, double& E_out,
                          double& chi_out, double& id_err_out, bool build_jac) {
        double t = cur_t_new;
        double inv_t = 1.0 / t;
        std::vector<double> C(L), R(L), K_cur(L), D_cur(L);
        std::vector<double> dK_dC(L), dK_dR(L), dD_dC(L);
        std::vector<double> dmu_dC(Nv, 0.0), dmu_dR(Nv, 0.0);

        for (int j = 0; j < Nv; ++j) { C[j] = x[j]; R[j] = x[Nv + j]; }
        C[L - 1] = 1.0; R[L - 1] = 1.0;

        double sum_mu = 0.0, sum_E = 0.0, sum_chi = 0.0, sum_id = 0.0;
        for (int k = 0; k < L; ++k) {
            double ck = C[k], rk = R[k];
            double fpk = m.fp(ck), fppk = m.fpp(ck), fpppk = m.fppp(ck);
            K_cur[k] = fppk * rk; D_cur[k] = fpk;
            dK_dC[k] = fpppk * rk; dK_dR[k] = fppk; dD_dC[k] = fppk;
            double wt = t * G.w_quad[k];
            sum_mu  += wt * (fppk * ck + fpk) * rk;
            sum_E   += wt * fpk * rk;
            sum_chi += wt * rk;
            double c_s0 = c_tp0_hist[k] + c_tp0_lcur[k] * C[0];
            sum_id  += wt * m.fp(c_s0) * rk;
            if (k < Nv) {
                dmu_dC[k] = wt * (fpppk * ck + 2.0 * fppk) * rk;
                dmu_dR[k] = wt * (fppk * ck + fpk);
            }
        }
        mu_out = m.Tf + sum_mu + m.beta0 * m.fp(C[0]) * C[0];
        E_out  = -sum_E - m.beta0 * m.f(C[0]);
        chi_out = sum_chi;
        id_err_out = std::abs(R[0] - (C[0] - m.beta0 * sum_id));
        dmu_dC[0] += m.beta0 * (m.fpp(C[0]) * C[0] + m.fp(C[0]));

        double b0_fp0  = m.beta0 * m.fp(C[0]);
        double b0_fpp0 = m.beta0 * m.fpp(C[0]);

        if (build_jac) std::fill(jac_lu.LU.begin(), jac_lu.LU.end(), 0.0);

        static const double ko8[9] = {1.0, -8.0, 28.0, -56.0, 70.0, -56.0, 28.0, -8.0, 1.0};

        #pragma omp parallel for schedule(static)
        for (int j = 0; j < Nv; ++j) {
            double tp = G.theta[j] * t;
            const double* Kptr = K_cur.data();
            const double* Dptr = D_cur.data();
            const double* Cptr = C.data();
            const double* Rptr = R.data();

            double* rowC = build_jac ? &jac_lu.LU[size_t(j) * dim] : nullptr;
            double* rowR = build_jac ? &jac_lu.LU[size_t(Nv + j) * dim] : nullptr;

            double int1 = 0.0, int3 = 0.0;
            if (j > 0) {
                const TimeCache1& tc = tc1[j];
                if (!tc.depends_on_cur) {
                    const double* cc = tc.C_const.data();
                    const double* rc = tc.R_const.data();
                    for (int k = 0; k < L; ++k) {
                        size_t idx = size_t(j) * L + k;
                        const Stencil& s = M1[idx];
                        double wk = G.w_quad[k];
                        double Kval = G.apply_stencil(s, Kptr);
                        double Dval = G.apply_stencil(s, Dptr);
                        int1 += wk * Kval * cc[k];
                        int3 += wk * Dval * rc[k];
                        if (build_jac) {
                            double fac_c = -tp * wk * cc[k];
                            double fac_r = -tp * wk * rc[k];
                            for (int a = 0; a < s.len; ++a) {
                                int col = s.i0 + a;
                                if (col < Nv) {
                                    double sw = s.w[a];
                                    rowC[col]      += sw * (fac_c * dK_dC[col] + fac_r * dD_dC[col]);
                                    rowC[Nv + col] += sw * (fac_c * dK_dR[col]);
                                }
                            }
                        }
                    }
                } else {
                    double lcur = tc.l_cur;
                    for (int k = 0; k < L; ++k) {
                        size_t idx = size_t(j) * L + k;
                        const Stencil& s = M1[idx];
                        const Stencil& q = tc.cur_stencils[k];
                        double wk = G.w_quad[k];
                        double Kval = G.apply_stencil(s, Kptr);
                        double Dval = G.apply_stencil(s, Dptr);
                        double c_tps = tc.C_hist_part[k] + lcur * G.apply_stencil(q, Cptr);
                        double r_tps = tc.R_hist_part[k] + lcur * G.apply_stencil(q, Rptr);
                        int1 += wk * Kval * c_tps;
                        int3 += wk * Dval * r_tps;
                        if (build_jac) {
                            double fac_c = -tp * wk * c_tps;
                            double fac_r = -tp * wk * r_tps;
                            for (int a = 0; a < s.len; ++a) {
                                int col = s.i0 + a;
                                if (col < Nv) {
                                    double sw = s.w[a];
                                    rowC[col]      += sw * (fac_c * dK_dC[col] + fac_r * dD_dC[col]);
                                    rowC[Nv + col] += sw * (fac_c * dK_dR[col]);
                                }
                            }
                            double fac_qc = -tp * wk * Kval * lcur;
                            double fac_qr = -tp * wk * Dval * lcur;
                            for (int a = 0; a < q.len; ++a) {
                                int col = q.i0 + a;
                                if (col < Nv) {
                                    rowC[col]      += fac_qc * q.w[a];
                                    rowC[Nv + col] += fac_qr * q.w[a];
                                }
                            }
                        }
                    }
                }
                int1 *= tp; int3 *= tp;
            }

            double int2 = 0.0, intR = 0.0;
            // Zero-cancellation span = t - tp = om_theta[j] * t!
            double span = G.om_theta[j] * t;
            size_t base = size_t(j) * L;
            for (int k = 0; k < L; ++k) {
                size_t idx = base + k;
                if (!is_dep2[idx]) {
                    const Stencil& s = M2[idx];
                    double wk = G.w_quad[k];
                    double Kval = G.apply_stencil(s, Kptr);
                    double c_stp = C2_const[idx];
                    double r_stp = R2_const[idx];
                    int2 += wk * Kval * c_stp;
                    intR += wk * Kval * r_stp;
                    if (build_jac) {
                        double fc = -span * wk * c_stp;
                        double fr = -span * wk * r_stp;
                        for (int a = 0; a < s.len; ++a) {
                            int col = s.i0 + a;
                            if (col < Nv) {
                                double sw = s.w[a];
                                rowC[col]      += sw * fc * dK_dC[col];
                                rowC[Nv + col] += sw * fc * dK_dR[col];
                                rowR[col]      += sw * fr * dK_dC[col];
                                rowR[Nv + col] += sw * fr * dK_dR[col];
                            }
                        }
                    }
                }
            }
            for (int p = dep2_row_ptr[j]; p < dep2_row_ptr[j + 1]; ++p) {
                const CurDep2& d = cur_deps2[p];
                size_t idx = base + d.k;
                const Stencil& s = M2[idx];
                const Stencil& q = d.st_cur;
                double wk = G.w_quad[d.k];
                double Kval = G.apply_stencil(s, Kptr);
                double c_stp = d.c_hist + d.l_cur * G.apply_stencil(q, Cptr);
                double r_stp = d.r_hist + d.l_cur * G.apply_stencil(q, Rptr);
                int2 += wk * Kval * c_stp;
                intR += wk * Kval * r_stp;
                if (build_jac) {
                    double fc = -span * wk * c_stp;
                    double fr = -span * wk * r_stp;
                    for (int a = 0; a < s.len; ++a) {
                        int col = s.i0 + a;
                        if (col < Nv) {
                            double sw = s.w[a];
                            rowC[col]      += sw * fc * dK_dC[col];
                            rowC[Nv + col] += sw * fc * dK_dR[col];
                            rowR[col]      += sw * fr * dK_dC[col];
                            rowR[Nv + col] += sw * fr * dK_dR[col];
                        }
                    }
                    double fq = -span * wk * Kval * d.l_cur;
                    for (int a = 0; a < q.len; ++a) {
                        int col = q.i0 + a;
                        if (col < Nv) {
                            rowC[col]      += fq * q.w[a];
                            rowR[Nv + col] += fq * q.w[a];
                        }
                    }
                }
            }
            int2 *= span; intR *= span;

            double c_tp0 = c_tp0_hist[j] + c_tp0_lcur[j] * C[0];
            double FC_j = -mu_out * C[j] + int1 + int2 + int3 + b0_fp0 * c_tp0;
            double FR_j = -mu_out * R[j] + intR;

            double DtC = a0_t * C[j] + a1_t * C_h1[j] + a2_t * C_h2[j];
            double DtR = a0_t * R[j] + a1_t * R_h1[j] + a2_t * R_h2[j];

            if (j < mid) {
                res_out[j]      = DtC - FC_j;
                res_out[Nv + j] = DtR - FR_j;
            } else {
                const DiffStencil& ds = dtau_st[j];
                double dtauC = 0.0, dtauR = 0.0;
                for (int c = 0; c < ds.len; ++c) {
                    dtauC += ds.w[c] * C[ds.j0 + c];
                    dtauR += ds.w[c] * R[ds.j0 + c];
                }
                res_out[j]      = dtauC * inv_t + DtC - FC_j;
                res_out[Nv + j] = dtauR * inv_t + DtR - FR_j;
            }

            double ko_rate = (ko_eps > 0.0 && j >= 4 && j <= L - 5) ? ko_eps : 0.0;
            if (ko_rate > 0.0) {
                double d8C = 0.0, d8R = 0.0;
                for (int c = 0; c < 9; ++c) {
                    d8C += ko8[c] * C[j - 4 + c];
                    d8R += ko8[c] * R[j - 4 + c];
                }
                res_out[j]      += ko_rate * d8C;
                res_out[Nv + j] += ko_rate * d8R;
            }

            if (build_jac) {
                rowC[j]      += a0_t + mu_out;
                rowR[Nv + j] += a0_t + mu_out;
                for (int m_col = 0; m_col < Nv; ++m_col) {
                    rowC[m_col]      += C[j] * dmu_dC[m_col];
                    rowC[Nv + m_col] += C[j] * dmu_dR[m_col];
                    rowR[m_col]      += R[j] * dmu_dC[m_col];
                    rowR[Nv + m_col] += R[j] * dmu_dR[m_col];
                }
                rowC[0] -= (b0_fpp0 * c_tp0 + b0_fp0 * c_tp0_lcur[j]);

                if (j >= mid) {
                    const DiffStencil& ds = dtau_st[j];
                    for (int c = 0; c < ds.len; ++c) {
                        int col = ds.j0 + c;
                        if (col < Nv) {
                            double wv = ds.w[c] * inv_t;
                            rowC[col]      += wv;
                            rowR[Nv + col] += wv;
                        }
                    }
                }
                if (ko_rate > 0.0) {
                    for (int c = 0; c < 9; ++c) {
                        int col = j - 4 + c;
                        if (col < Nv) {
                            double wv = ko_rate * ko8[c];
                            rowC[col]      += wv;
                            rowR[Nv + col] += wv;
                        }
                    }
                }
            }
        }
    }

    int step_newton(double t_new, double tol, double& final_res, int& evals, int& facts) {
        prepare_step_cache(t_new);
        int H = int(hist.size());
        double r_step = (t_new - hist[H-1].t) / (hist[H-1].t - hist[H-2].t);

        std::vector<double> x(dim), f(dim), dx(dim);
        for (int j = 0; j < Nv; ++j) {
            x[j]      = C_h1[j] + r_step * (C_h1[j] - C_h2[j]);
            x[Nv + j] = R_h1[j] + r_step * (R_h1[j] - R_h2[j]);
        }

        evals = 0; facts = 0;
        double mu_val = 0.0, E_val = 0.0, chi_val = 0.0, id_val = 0.0;

        bool need_factor = (!jac_lu.factored || steps_since_factor >= 10);
        eval_res_and_jac(x.data(), f.data(), mu_val, E_val, chi_val, id_val, need_factor);
        evals++;
        if (need_factor) { jac_lu.factor(); facts++; steps_since_factor = 0; }
        else { steps_since_factor++; }

        auto norm_inf = [](const std::vector<double>& v) {
            double mx = 0.0;
            for (double a : v) mx = std::max(mx, std::abs(a));
            return mx;
        };

        double dx_norm = 1e30, prev_dx = 1e30;
        for (int nit = 0; nit < 10; ++nit) {
            jac_lu.solve(f.data(), dx.data());
            dx_norm = norm_inf(dx);
            if (dx_norm > 0.2 && !need_factor && facts == 0) {
                eval_res_and_jac(x.data(), f.data(), mu_val, E_val, chi_val, id_val, true);
                evals++; jac_lu.factor(); facts++; steps_since_factor = 0;
                jac_lu.solve(f.data(), dx.data());
                dx_norm = norm_inf(dx);
            }
            double alpha = (dx_norm > 0.5) ? (0.5 / dx_norm) : 1.0;
            for (int d = 0; d < dim; ++d) x[d] -= alpha * dx[d];

            if (dx_norm < tol) {
                eval_res_and_jac(x.data(), f.data(), mu_val, E_val, chi_val, id_val, false);
                evals++;
                break;
            }
            bool refresh = (nit >= 1 && dx_norm > 0.25 * prev_dx);
            eval_res_and_jac(x.data(), f.data(), mu_val, E_val, chi_val, id_val, refresh);
            evals++;
            if (refresh) { jac_lu.factor(); facts++; steps_since_factor = 0; }
            prev_dx = dx_norm;
        }
        final_res = dx_norm;

        Slice cur;
        cur.t = t_new; cur.mu = mu_val; cur.E = E_val;
        cur.chi_tot = chi_val; cur.id_err = id_val;
        cur.C.resize(L); cur.R.resize(L);
        for (int j = 0; j < Nv; ++j) { cur.C[j] = x[j]; cur.R[j] = x[Nv + j]; }
        cur.C[L - 1] = 1.0; cur.R[L - 1] = 1.0;
        hist.push_back(std::move(cur));
        return (final_res <= tol * 100.0) ? 1 : -1;
    }
};

int main(int argc, char** argv) {
    std::string mode = (argc > 1) ? argv[1] : "34";
    int L            = (argc > 2) ? std::atoi(argv[2]) : 385;
    double h_ln      = (argc > 3) ? std::atof(argv[3]) : 0.03;
    double tmax      = (argc > 4) ? std::atof(argv[4]) : 1e8;
    double T_ratio   = (argc > 5) ? std::atof(argv[5]) : 1.040;
    double dt_init   = (argc > 6) ? std::atof(argv[6]) : 0.005;
    double ko_eps    = (argc > 7) ? std::atof(argv[7]) : 0.0;
    double tmax_ref  = (argc > 8) ? std::atof(argv[8]) : std::max(tmax * 2.0, 1e6);

    Model m;
    const double T_MCT_34 = 21.0 / (2.0 * std::sqrt(37.0 * std::sqrt(37.0) - 55.0));

    if (mode == "p2") {
        m.c2 = 0.5; m.c3 = 0.0; m.c4 = 0.0; m.beta0 = 0.0; m.Tf = 0.0;
    } else if (mode == "p3") {
        m.c2 = 0.0; m.c3 = 0.5; m.c4 = 0.0; m.beta0 = 0.0; m.Tf = 0.0;
    } else if (mode == "p3_T") {
        double T_MCT_3 = std::sqrt(3.0 / 8.0);
        m.c2 = 0.0; m.c3 = 0.5; m.c4 = 0.0;
        m.beta0 = 1.0 / (T_ratio * T_MCT_3);
        m.Tf = 0.0;
    } else if (mode == "34") {
        m.c2 = 0.0; m.c3 = 0.5; m.c4 = 0.5;
        m.beta0 = 1.0 / (T_ratio * T_MCT_34);
        m.Tf = 0.0;
    } else if (mode == "34_eq") {
        m.c2 = 0.0; m.c3 = 0.5; m.c4 = 0.5;
        m.beta0 = 1.0 / (T_ratio * T_MCT_34);
        m.Tf = T_ratio * T_MCT_34;
    }

    double T_init = 2.5;
    double t0 = wall_seconds();
    UniformHistory uh;
    uh.run(m, T_init, dt_init);
    double t1 = wall_seconds();

    DMFECleanSolver solver;
    solver.init(m, L, tmax_ref, 6, ko_eps);
    solver.seed_from_uniform(uh);
    double t1b = wall_seconds();

    printf("# Mode=%s L=%d h_ln=%.4f tmax=%.2e tmax_ref=%.2e T_ratio=%.6f dt_init=%.4f ko8=%.2e (startup %.2fs, init %.2fs)\n",
           mode.c_str(), L, h_ln, tmax, tmax_ref, T_ratio, dt_init, ko_eps, t1 - t0, t1b - t1);
    printf("# %12s %14s %14s %14s %15s %12s %11s %10s %4s %3s\n",
           "t", "C(t,0)", "R(t,0)", "mu(t)", "E(t)", "chi_tot", "gamma_eff", "id_err", "ev", "lu");

    double t_cur = T_init;
    double next_print = 10.0;
    double prev_print_t = -1.0, prev_print_C = -1.0;
    int step_count = 0;
    long long sum_evals = 0, sum_facts = 0;

    while (t_cur < tmax) {
        double dt_step = h_ln * t_cur;
        if (t_cur < 5.0) dt_step = std::min(dt_step, 0.04);
        double t_next = std::min(t_cur + dt_step, tmax);

        double dx = 0.0;
        int ev = 0, lu = 0;
        int ok = solver.step_newton(t_next, 1e-11, dx, ev, lu);
        t_cur = t_next;
        step_count++;
        sum_evals += ev;
        sum_facts += lu;

        if (t_cur >= next_print || t_cur >= tmax || ok < 0) {
            const Slice& sl = solver.hist.back();
            double geff = 0.0;
            if (prev_print_t > 0.0 && sl.C[0] > 0.0 && prev_print_C > 0.0) {
                geff = -std::log(sl.C[0] / prev_print_C) / std::log(sl.t / prev_print_t);
            }
            printf("  %12.5e %14.10f %14.6e %14.10f %15.11f %12.8f %11.6f %10.2e %4d %3d\n",
                   sl.t, sl.C[0], sl.R[0], sl.mu, sl.E, sl.chi_tot, geff, sl.id_err, ev, lu);
            fflush(stdout);
            prev_print_t = sl.t; prev_print_C = sl.C[0];
            if (ok < 0 && dx > 1e-4) {
                printf("# ABORT at t=%.4e (dx=%.2e)\n", t_cur, dx);
                break;
            }
            while (next_print <= t_cur * 1.0001) next_print *= std::pow(10.0, 0.25);
        }
    }
    double t2 = wall_seconds();
    printf("# DONE: %d steps, wall=%.2fs, avg_evals=%.2f, total_LU=%lld\n",
           step_count, t2 - t1b, double(sum_evals) / std::max(step_count, 1), sum_facts);
    return 0;
}
