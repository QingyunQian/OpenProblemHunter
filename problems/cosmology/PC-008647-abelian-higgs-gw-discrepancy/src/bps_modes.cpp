#include <cmath>
#include <cstdio>
#include <vector>
#include <algorithm>

struct VortexSolution {
    double beta;
    int N;
    double dr;
    std::vector<double> r, f, a, fp, ap;
    double mu_over_v2;
    double fD, fB, fV;
};

VortexSolution solve_bps(double rmax = 25.0, int N = 25000) {
    VortexSolution sol;
    sol.beta = 1.0;
    sol.N = N;
    sol.dr = rmax / N;
    sol.r.resize(N + 1); sol.f.resize(N + 1); sol.a.resize(N + 1);
    sol.fp.resize(N + 1); sol.ap.resize(N + 1);

    auto integrate = [&](double c1, bool store) -> double {
        double r0 = 1e-4;
        double f = c1 * r0 * (1.0 - r0 * r0 / 8.0);
        double a = 0.25 * r0 * r0 * (1.0 - 0.25 * c1 * c1 * r0 * r0);
        auto deriv = [](double x, double fv, double av, double &df, double &da) {
            df = (1.0 - av) / x * fv;
            da = 0.5 * x * (1.0 - fv * fv);
        };
        double h = rmax / N;
        if (store) { sol.r[0] = 0.0; sol.f[0] = 0.0; sol.a[0] = 0.0; sol.fp[0] = c1; sol.ap[0] = 0.0; }
        double x = r0;
        {
            double dh = h - r0;
            double k1f, k1a, k2f, k2a, k3f, k3a, k4f, k4a;
            deriv(x, f, a, k1f, k1a);
            deriv(x + 0.5 * dh, f + 0.5 * dh * k1f, a + 0.5 * dh * k1a, k2f, k2a);
            deriv(x + 0.5 * dh, f + 0.5 * dh * k2f, a + 0.5 * dh * k2a, k3f, k3a);
            deriv(x + dh, f + dh * k3f, a + dh * k3a, k4f, k4a);
            f += dh / 6.0 * (k1f + 2 * k2f + 2 * k3f + k4f);
            a += dh / 6.0 * (k1a + 2 * k2a + 2 * k3a + k4a);
            x = h;
            if (store) { sol.r[1] = x; sol.f[1] = f; sol.a[1] = a; deriv(x, f, a, sol.fp[1], sol.ap[1]); }
        }
        for (int i = 1; i < N; ++i) {
            double k1f, k1a, k2f, k2a, k3f, k3a, k4f, k4a;
            deriv(x, f, a, k1f, k1a);
            deriv(x + 0.5 * h, f + 0.5 * h * k1f, a + 0.5 * h * k1a, k2f, k2a);
            deriv(x + 0.5 * h, f + 0.5 * h * k2f, a + 0.5 * h * k2a, k3f, k3a);
            deriv(x + h, f + h * k3f, a + h * k3a, k4f, k4a);
            f += h / 6.0 * (k1f + 2 * k2f + 2 * k3f + k4f);
            a += h / 6.0 * (k1a + 2 * k2a + 2 * k3a + k4a);
            x = (i + 1) * h;
            if (!store) {
                if (f > 1.5) return +1.0;
                if (f < 0.0 || a > 1.5) return -1.0;
            }
            if (store) { sol.r[i + 1] = x; sol.f[i + 1] = f; sol.a[i + 1] = a; deriv(x, f, a, sol.fp[i + 1], sol.ap[i + 1]); }
        }
        return f - 1.0;
    };

    double lo = 0.5, hi = 1.2;
    for (int it = 0; it < 100; ++it) {
        double mid = 0.5 * (lo + hi);
        if (integrate(mid, false) > 0.0) hi = mid; else lo = mid;
    }
    double c1 = 0.5 * (lo + hi);
    integrate(c1, true);
    int icut = N;
    for (int i = 100; i <= N; ++i) {
        if (std::fabs(sol.f[i] - 1.0) > std::fabs(sol.f[i - 1] - 1.0) && sol.r[i] > 10.0) { icut = i; break; }
    }
    for (int i = icut; i <= N; ++i) { sol.f[i] = 1.0; sol.a[i] = 1.0; sol.fp[i] = 0.0; sol.ap[i] = 0.0; }

    double ED = 0, EB = 0, EV = 0;
    for (int i = 1; i <= N; ++i) {
        double x = sol.r[i];
        double w = (i == N ? 0.5 : 1.0) * sol.dr * 2.0 * M_PI * x;
        double eD = sol.fp[i] * sol.fp[i] + std::pow((1.0 - sol.a[i]) / x * sol.f[i], 2);
        double eB = std::pow(sol.ap[i] / x, 2);
        double eV = 0.25 * std::pow(sol.f[i] * sol.f[i] - 1.0, 2);
        ED += w * eD; EB += w * eB; EV += w * eV;
    }
    sol.mu_over_v2 = ED + EB + EV;
    sol.fD = ED / sol.mu_over_v2; sol.fB = EB / sol.mu_over_v2; sol.fV = EV / sol.mu_over_v2;
    std::printf("BPS (beta=1): c1 = %.12f, mu/v^2 = %.10f (2pi = %.10f), fD=%.6f fB=%.6f fV=%.6f\n",
                c1, sol.mu_over_v2, 2.0 * M_PI, sol.fD, sol.fB, sol.fV);
    std::fflush(stdout);
    return sol;
}

// Fast 2x2 block-tridiagonal Newton-Raphson solver for general beta (converges in ~10 iters!)
VortexSolution solve_general_beta(double beta, double rmax = 60.0, int N = 3000) {
    VortexSolution sol;
    sol.beta = beta; sol.N = N; sol.dr = rmax / N;
    sol.r.resize(N + 1); sol.f.resize(N + 1); sol.a.resize(N + 1);
    sol.fp.resize(N + 1); sol.ap.resize(N + 1);

    double rv = 1.0 / std::sqrt(beta);
    for (int i = 0; i <= N; ++i) {
        sol.r[i] = i * sol.dr;
        sol.f[i] = std::tanh(0.8 * sol.r[i]);
        sol.a[i] = 1.0 - std::exp(-sol.r[i] * sol.r[i] / (2.0 * rv * rv));
    }
    sol.f[0] = 0.0; sol.a[0] = 0.0; sol.f[N] = 1.0; sol.a[N] = 1.0;

    int M = N - 1;
    double h = sol.dr, h2 = h * h;
    // Block tridiagonal arrays: A_i x_{i-1} + B_i x_i + C_i x_{i+1} = R_i, each 2x2
    std::vector<double> A(4 * M), B(4 * M), C(4 * M), R(2 * M), dx(2 * M);
    for (int it = 0; it < 30; ++it) {
        double maxres = 0.0;
        for (int k = 0; k < M; ++k) {
            int i = k + 1;
            double x = sol.r[i];
            double fi = sol.f[i], ai = sol.a[i];
            double fpp = (sol.f[i + 1] - 2.0 * fi + sol.f[i - 1]) / h2;
            double fp1 = (sol.f[i + 1] - sol.f[i - 1]) / (2.0 * h);
            double app = (sol.a[i + 1] - 2.0 * ai + sol.a[i - 1]) / h2;
            double ap1 = (sol.a[i + 1] - sol.a[i - 1]) / (2.0 * h);
            double rf = fpp + fp1 / x - std::pow((1.0 - ai) / x, 2) * fi - 0.5 * (fi * fi - 1.0) * fi;
            double ra = app - ap1 / x + beta * (1.0 - ai) * fi * fi;
            R[2 * k] = -rf;
            R[2 * k + 1] = -ra;
            maxres = std::max(maxres, std::max(std::fabs(rf), std::fabs(ra)));

            // Derivatives w.r.t. (f_{i-1}, a_{i-1})
            A[4 * k + 0] = 1.0 / h2 - 1.0 / (2.0 * h * x); A[4 * k + 1] = 0.0;
            A[4 * k + 2] = 0.0;                            A[4 * k + 3] = 1.0 / h2 + 1.0 / (2.0 * h * x);
            // Derivatives w.r.t. (f_i, a_i)
            B[4 * k + 0] = -2.0 / h2 - std::pow((1.0 - ai) / x, 2) - 1.5 * fi * fi + 0.5;
            B[4 * k + 1] = 2.0 * (1.0 - ai) / (x * x) * fi;
            B[4 * k + 2] = 2.0 * beta * (1.0 - ai) * fi;
            B[4 * k + 3] = -2.0 / h2 - beta * fi * fi;
            // Derivatives w.r.t. (f_{i+1}, a_{i+1})
            C[4 * k + 0] = 1.0 / h2 + 1.0 / (2.0 * h * x); C[4 * k + 1] = 0.0;
            C[4 * k + 2] = 0.0;                            C[4 * k + 3] = 1.0 / h2 - 1.0 / (2.0 * h * x);
        }
        if (maxres < 1e-12) break;
        // Thomas algorithm for 2x2 blocks
        std::vector<double> Cp(4 * M), Rp(2 * M);
        auto inv2 = [](double m00, double m01, double m10, double m11, double out[4]) {
            double det = m00 * m11 - m01 * m10;
            out[0] = m11 / det; out[1] = -m01 / det; out[2] = -m10 / det; out[3] = m00 / det;
        };
        for (int k = 0; k < M; ++k) {
            double M00 = B[4 * k + 0], M01 = B[4 * k + 1], M10 = B[4 * k + 2], M11 = B[4 * k + 3];
            double r0 = R[2 * k], r1 = R[2 * k + 1];
            if (k > 0) {
                double a00 = A[4 * k + 0], a01 = A[4 * k + 1], a10 = A[4 * k + 2], a11 = A[4 * k + 3];
                double c00 = Cp[4 * (k - 1) + 0], c01 = Cp[4 * (k - 1) + 1], c10 = Cp[4 * (k - 1) + 2], c11 = Cp[4 * (k - 1) + 3];
                M00 -= a00 * c00 + a01 * c10; M01 -= a00 * c01 + a01 * c11;
                M10 -= a10 * c00 + a11 * c10; M11 -= a10 * c01 + a11 * c11;
                r0 -= a00 * Rp[2 * (k - 1)] + a01 * Rp[2 * (k - 1) + 1];
                r1 -= a10 * Rp[2 * (k - 1)] + a11 * Rp[2 * (k - 1) + 1];
            }
            double iv[4]; inv2(M00, M01, M10, M11, iv);
            Rp[2 * k]     = iv[0] * r0 + iv[1] * r1;
            Rp[2 * k + 1] = iv[2] * r0 + iv[3] * r1;
            if (k < M - 1) {
                double c00 = C[4 * k + 0], c01 = C[4 * k + 1], c10 = C[4 * k + 2], c11 = C[4 * k + 3];
                Cp[4 * k + 0] = iv[0] * c00 + iv[1] * c10; Cp[4 * k + 1] = iv[0] * c01 + iv[1] * c11;
                Cp[4 * k + 2] = iv[2] * c00 + iv[3] * c10; Cp[4 * k + 3] = iv[2] * c01 + iv[3] * c11;
            }
        }
        dx[2 * (M - 1)] = Rp[2 * (M - 1)];
        dx[2 * (M - 1) + 1] = Rp[2 * (M - 1) + 1];
        for (int k = M - 2; k >= 0; --k) {
            dx[2 * k]     = Rp[2 * k]     - Cp[4 * k + 0] * dx[2 * (k + 1)] - Cp[4 * k + 1] * dx[2 * (k + 1) + 1];
            dx[2 * k + 1] = Rp[2 * k + 1] - Cp[4 * k + 2] * dx[2 * (k + 1)] - Cp[4 * k + 3] * dx[2 * (k + 1) + 1];
        }
        for (int k = 0; k < M; ++k) {
            sol.f[k + 1] = std::clamp(sol.f[k + 1] + dx[2 * k], 0.0, 1.0);
            sol.a[k + 1] = std::clamp(sol.a[k + 1] + dx[2 * k + 1], 0.0, 1.0);
        }
    }
    sol.fp[0] = (sol.f[1] - sol.f[0]) / h; sol.ap[0] = 0.0;
    for (int i = 1; i < N; ++i) {
        sol.fp[i] = (sol.f[i + 1] - sol.f[i - 1]) / (2.0 * h);
        sol.ap[i] = (sol.a[i + 1] - sol.a[i - 1]) / (2.0 * h);
    }
    sol.fp[N] = 0.0; sol.ap[N] = 0.0;

    double ED = 0, EB = 0, EV = 0;
    for (int i = 1; i <= N; ++i) {
        double x = sol.r[i];
        double w = (i == N ? 0.5 : 1.0) * h * 2.0 * M_PI * x;
        double eD = sol.fp[i] * sol.fp[i] + std::pow((1.0 - sol.a[i]) / x * sol.f[i], 2);
        double eB = (1.0 / beta) * std::pow(sol.ap[i] / x, 2);
        double eV = 0.25 * std::pow(sol.f[i] * sol.f[i] - 1.0, 2);
        ED += w * eD; EB += w * eB; EV += w * eV;
    }
    sol.mu_over_v2 = ED + EB + EV;
    sol.fD = ED / sol.mu_over_v2; sol.fB = EB / sol.mu_over_v2; sol.fV = EV / sol.mu_over_v2;
    std::printf("beta=%.5f (mv/ms=%.4f): mu/(2pi v^2)=%.6f, fD=%.5f, fB=%.5f, fV=%.5f, 2fB=%.5f, fD+2fB=%.5f\n",
                beta, std::sqrt(beta), sol.mu_over_v2 / (2.0 * M_PI), sol.fD, sol.fB, sol.fV, 2*sol.fB, sol.fD + 2*sol.fB);
    std::fflush(stdout);
    return sol;
}

void solve_bound_mode(const VortexSolution &bps) {
    int M = 15000;
    double h = bps.dr;
    std::vector<double> psi(M + 1), psip(M + 1);
    auto shoot = [&](double w2, bool store) -> double {
        double p = 1.0, dp = 0.0;
        if (store) { psi[0] = p; psip[0] = dp; }
        p = 1.0 - 0.25 * w2 * h * h; dp = -0.5 * w2 * h;
        if (store) { psi[1] = p; psip[1] = dp; }
        for (int i = 1; i < M; ++i) {
            double x = bps.r[i];
            double f2 = bps.f[i] * bps.f[i];
            double f2h = 0.25 * std::pow(bps.f[i] + bps.f[i + 1], 2);
            double f2n = bps.f[i + 1] * bps.f[i + 1];
            auto rhs = [](double rv, double f2v, double w2v, double pv, double dpv) {
                return -dpv / rv + (f2v - w2v) * pv;
            };
            double k1p = dp, k1d = rhs(x, f2, w2, p, dp);
            double k2p = dp + 0.5 * h * k1d, k2d = rhs(x + 0.5 * h, f2h, w2, p + 0.5 * h * k1p, dp + 0.5 * h * k1d);
            double k3p = dp + 0.5 * h * k2d, k3d = rhs(x + 0.5 * h, f2h, w2, p + 0.5 * h * k2p, dp + 0.5 * h * k2d);
            double k4p = dp + h * k3d, k4d = rhs(x + h, f2n, w2, p + h * k3p, dp + h * k3d);
            p += h / 6.0 * (k1p + 2 * k2p + 2 * k3p + k4p);
            dp += h / 6.0 * (k1d + 2 * k2d + 2 * k3d + k4d);
            if (store) { psi[i + 1] = p; psip[i + 1] = dp; }
            if (!store) {
                if (p < 0.0) return -1.0;
                if (p > 10.0) return +1.0;
            }
        }
        return p;
    };
    double lo = 0.5, hi = 0.99;
    for (int it = 0; it < 100; ++it) {
        double mid = 0.5 * (lo + hi);
        if (shoot(mid, false) > 0.0) lo = mid; else hi = mid;
    }
    double w2 = 0.5 * (lo + hi), wb = std::sqrt(w2);
    shoot(w2, true);
    int icut = M;
    for (int i = 500; i <= M; ++i) {
        if (std::fabs(psi[i]) > std::fabs(psi[i - 1]) && bps.r[i] > 8.0) { icut = i; break; }
    }
    for (int i = icut; i <= M; ++i) { psi[i] = 0.0; psip[i] = 0.0; }
    double norm = 0.0;
    for (int i = 1; i <= M; ++i) norm += 2.0 * M_PI * bps.r[i] * psi[i] * psi[i] * h;
    double inv_sn = 1.0 / std::sqrt(norm);
    for (int i = 0; i <= M; ++i) { psi[i] *= inv_sn; psip[i] *= inv_sn; }

    double kappaS = 0, kappaV = 0, kappaOm = 0, gSV = 0, norm_shape = 0;
    for (int i = 1; i <= M; ++i) {
        double x = bps.r[i];
        double ph = bps.f[i] * psi[i] / wb;
        double am = -psip[i] / wb;
        norm_shape += 2.0 * M_PI * x * (ph * ph + am * am) * h;
        kappaS += M_PI * (x * x * bps.fp[i] * ph + x * bps.ap[i] * am) * h;
        kappaV += 2.0 * M_PI * x * (1.0 - bps.a[i]) * psi[i] * h;
        kappaOm += -0.5 * M_PI * x * std::pow(1.0 - bps.a[i], 2) * h;
        gSV += 2.0 * M_PI * x * bps.f[i] * ph * psi[i] * psi[i] * h;
    }
    std::printf("\n=== Exact Bound Mode & 2611.26013 EFT Matching (beta=1) ===\n");
    std::printf("omega_b / m_s = %.8f  (2611.26013: ~0.882)\n", wb);
    std::printf("omega_b / 2   = %.8f  (principal parametric resonance k_par)\n", 0.5 * wb);
    std::printf("shape norm    = %.8f  (exact: 1.0)\n", norm_shape);
    std::printf("kappa_S       = %.6f   (2611.26013: 1.2005)\n", kappaS);
    std::printf("kappa_V       = %.6f   (2611.26013: 2.7228)\n", kappaV);
    std::printf("wb*kappa_V/2  = %.6f   (exact BPS identity: = kappa_S = %.6f)\n", 0.5 * wb * kappaV, kappaS);
    std::printf("kappa_Omega   = %.6f  (2611.26013: -1.9503)\n", kappaOm);
    std::printf("g_SV          = %.6f   (2611.26013: 0.0864)\n", gSV);
    std::fflush(stdout);
}

void compute_form_factors(const VortexSolution &sol) {
    std::printf("\n=== Transverse Form Factors for beta=%.5f (mv/ms=%.4f) ===\n",
                sol.beta, std::sqrt(sol.beta));
    std::printf("k_perp/ms   F_D(k)     F_B(k)     F_tot(k)   |F_tot|^2   F_m2(k)\n");
    double ks[] = {0.0, 0.05, 0.1, 0.2, 0.4, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0};
    double h = sol.dr;
    double normD = sol.mu_over_v2 * sol.fD;
    double normB = sol.mu_over_v2 * sol.fB;
    for (double k : ks) {
        double iD = 0, iB = 0, iM2 = 0;
        for (int i = 1; i <= sol.N; ++i) {
            double x = sol.r[i];
            double w = 2.0 * M_PI * x * h;
            double bj0 = ::j0(k * x);
            double bj2 = ::jn(2, k * x);
            double eDr = sol.fp[i] * sol.fp[i];
            double eDt = std::pow((1.0 - sol.a[i]) / x * sol.f[i], 2);
            double eB = (1.0 / sol.beta) * std::pow(sol.ap[i] / x, 2);
            iD += w * (eDr + eDt) * bj0;
            iB += w * eB * bj0;
            iM2 += w * (eDr - eDt) * (-bj2);
        }
        double FD = iD / normD;
        double FB = iB / normB;
        double Ftot = sol.fD * FD + 2.0 * sol.fB * FB;
        double Fm2 = iM2 / sol.mu_over_v2;
        std::printf("%8.3f  %9.5f  %9.5f  %9.5f  %9.5f  %9.6f\n", k, FD, FB, Ftot, Ftot * Ftot, Fm2);
    }
    std::fflush(stdout);
}

int main() {
    auto bps = solve_bps();
    solve_bound_mode(bps);
    compute_form_factors(bps);

    auto weak = solve_general_beta(0.025, 80.0, 4000);
    compute_form_factors(weak);

    auto med = solve_general_beta(0.25, 40.0, 2000);
    compute_form_factors(med);

    auto crit_check = solve_general_beta(1.0, 25.0, 2000);
    return 0;
}
