#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
#include <string>
#include <chrono>
#ifdef _OPENMP
#include <omp.h>
#endif

// ============================================================================
// Completely Independent Uniform-Grid Volterra DMFE Reference Solver
//   - ZERO theta-grid, ZERO Lambert-W map, ZERO d/dtau FD, ZERO time interp,
//     ZERO BDF2, ZERO LU/Newton!
//   - Crank-Nicolson (2nd-order trapezoidal in t) + 4th-order Gregory quadrature
//     in s, iterated to 1e-13 fixed-point tolerance at every step.
// ============================================================================

static inline double wall_seconds() {
    using clk = std::chrono::steady_clock;
    static const auto t_start = clk::now();
    return std::chrono::duration<double>(clk::now() - t_start).count();
}

struct Model {
    double c2 = 0.0, c3 = 0.5, c4 = 0.5;
    double beta0 = 0.0;
    double Tf = 0.0;
    inline double f(double q) const   { return q * q * (c2 + q * (c3 + q * c4)); }
    inline double fp(double q) const  { return q * (2.0 * c2 + q * (3.0 * c3 + q * 4.0 * c4)); }
    inline double fpp(double q) const { return 2.0 * c2 + q * (6.0 * c3 + q * 12.0 * c4); }
};

inline double greg4_w(int k, int n, double dt) {
    if (n <= 0) return 0.0;
    if (n == 1) return 0.5 * dt;
    if (n < 6) return (k == 0 || k == n) ? 0.5 * dt : dt;
    if (k == 0 || k == n) return (3.0 / 8.0) * dt;
    if (k == 1 || k == n - 1) return (7.0 / 6.0) * dt;
    if (k == 2 || k == n - 2) return (23.0 / 24.0) * dt;
    return dt;
}

int main(int argc, char** argv) {
    std::string mode = (argc > 1) ? argv[1] : "34";
    double T_max     = (argc > 2) ? std::atof(argv[2]) : 20.0;
    double dt        = (argc > 3) ? std::atof(argv[3]) : 0.02;
    double T_ratio   = (argc > 4) ? std::atof(argv[4]) : 1.0377;

    Model m;
    const double T_MCT_34 = 21.0 / (2.0 * std::sqrt(37.0 * std::sqrt(37.0) - 55.0));
    if (mode == "p2") { m.c2 = 0.5; m.c3 = 0.0; m.c4 = 0.0; }
    else if (mode == "p3") { m.c2 = 0.0; m.c3 = 0.5; m.c4 = 0.0; }
    else if (mode == "34") { m.c2 = 0.0; m.c3 = 0.5; m.c4 = 0.5; m.beta0 = 1.0 / (T_ratio * T_MCT_34); }
    else if (mode == "34_eq") { m.c2 = 0.0; m.c3 = 0.5; m.c4 = 0.5; m.Tf = T_ratio * T_MCT_34; m.beta0 = 1.0 / m.Tf; }

    int N = int(std::round(T_max / dt));
    size_t stride = size_t(N + 1);
    std::vector<double> C(stride * stride, 0.0), R(stride * stride, 0.0);
    std::vector<double> mu(N + 1, 0.0), E(N + 1, 0.0);
    auto Cat = [&](int i, int j) -> double& { return C[size_t(i) * stride + j]; };
    auto Rat = [&](int i, int j) -> double& { return R[size_t(i) * stride + j]; };

    Cat(0, 0) = 1.0; Rat(0, 0) = 1.0;
    mu[0] = m.Tf + m.beta0 * m.fp(1.0);
    E[0]  = -m.beta0 * m.f(1.0);

    std::vector<double> rhsC_prev(N + 1), rhsR_prev(N + 1);
    std::vector<double> rhsC_cur(N + 1), rhsR_cur(N + 1);
    std::vector<double> Krow(N + 1), Drow(N + 1), C0(N + 1);
    C0[0] = 1.0;

    auto eval_row = [&](int i, std::vector<double>& rC, std::vector<double>& rR) {
        double sum_mu = 0.0, sum_E = 0.0;
        const double* Ci = &C[size_t(i) * stride];
        const double* Ri = &R[size_t(i) * stride];
        for (int k = 0; k <= i; ++k) {
            double c_ik = Ci[k], r_ik = Ri[k];
            double fp_c = m.fp(c_ik), fpp_c = m.fpp(c_ik);
            Krow[k] = fpp_c * r_ik;
            Drow[k] = fp_c;
            double w = greg4_w(k, i, dt);
            sum_mu += w * (fpp_c * c_ik + fp_c) * r_ik;
            sum_E  += w * fp_c * r_ik;
        }
        mu[i] = m.Tf + sum_mu + m.beta0 * m.fp(Ci[0]) * Ci[0];
        E[i]  = -sum_E - m.beta0 * m.f(Ci[0]);
        double b0_fp = m.beta0 * m.fp(Ci[0]);
        double mui = mu[i];

        #pragma omp parallel for schedule(static) if(i > 128)
        for (int j = 0; j <= i; ++j) {
            double int1 = 0.0;
            if (i > 0) {
                const double* Cj = &C[size_t(j) * stride];
                for (int k = 0; k <= j; ++k)
                    int1 += greg4_w(k, i, dt) * Krow[k] * Cj[k];
                for (int k = j + 1; k <= i; ++k)
                    int1 += greg4_w(k, i, dt) * Krow[k] * C[size_t(k) * stride + j];
            }
            double int2 = 0.0;
            if (j > 0) {
                const double* Rj = &R[size_t(j) * stride];
                for (int k = 0; k <= j; ++k)
                    int2 += greg4_w(k, j, dt) * Drow[k] * Rj[k];
            }
            rC[j] = -mui * Ci[j] + int1 + int2 + b0_fp * C0[j];

            double intR = 0.0;
            if (i > j) {
                int span = i - j;
                for (int k = j; k <= i; ++k)
                    intR += greg4_w(k - j, span, dt) * Krow[k] * R[size_t(k) * stride + j];
            }
            rR[j] = -mui * Ri[j] + intR;
        }
    };

    double t0 = wall_seconds();
    printf("# INDEP_UNIFORM Mode=%s T_max=%.2f dt=%.4f T_ratio=%.6f (N=%d)\n",
           mode.c_str(), T_max, dt, T_ratio, N);
    printf("# %12s %14s %14s %14s %15s %12s %10s\n",
           "t", "C(t,0)", "R(t,0)", "mu(t)", "E(t)", "chi_tot", "id_err");

    eval_row(0, rhsC_prev, rhsR_prev);
    double next_print = 10.0;
    for (int i = 1; i <= N; ++i) {
        double* Ci = &C[size_t(i) * stride];
        double* Ri = &R[size_t(i) * stride];
        const double* Cim1 = &C[size_t(i - 1) * stride];
        const double* Rim1 = &R[size_t(i - 1) * stride];
        for (int j = 0; j < i; ++j) {
            Ci[j] = Cim1[j] + dt * rhsC_prev[j];
            Ri[j] = Rim1[j] + dt * rhsR_prev[j];
        }
        Ci[i] = 1.0; Ri[i] = 1.0; C0[i] = Ci[0];
        for (int it = 0; it < 15; ++it) {
            eval_row(i, rhsC_cur, rhsR_cur);
            double md = 0.0;
            for (int j = 0; j < i; ++j) {
                double cn = Cim1[j] + 0.5 * dt * (rhsC_prev[j] + rhsC_cur[j]);
                double rn = Rim1[j] + 0.5 * dt * (rhsR_prev[j] + rhsR_cur[j]);
                md = std::max(md, std::max(std::abs(cn - Ci[j]), std::abs(rn - Ri[j])));
                Ci[j] = cn; Ri[j] = rn;
            }
            C0[i] = Ci[0];
            if (md < 1e-13) break;
        }
        eval_row(i, rhsC_prev, rhsR_prev);
        double ti = i * dt;
        if (ti + 1e-9 >= next_print || i == N) {
            double chi = 0.0, sum_id = 0.0;
            for (int k = 0; k <= i; ++k) {
                double w = greg4_w(k, i, dt);
                chi += w * Ri[k];
                sum_id += w * m.fp(C0[k]) * Ri[k];
            }
            double id_err = std::abs(Ri[0] - (Ci[0] - m.beta0 * sum_id));
            printf("  %12.5e %14.10f %14.6e %14.10f %15.11f %12.8f %10.2e\n",
                   ti, Ci[0], Ri[0], mu[i], E[i], chi, id_err);
            fflush(stdout);
            while (next_print <= ti + 1e-9) next_print *= std::pow(10.0, 0.25);
        }
    }
    printf("# DONE wall=%.2fs\n", wall_seconds() - t0);
    return 0;
}
