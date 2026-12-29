// Self-contained C++17 solver for the zero-temperature KHGPS model (PC-004415)
// Implements:
//   (1) Exact replica-symmetric (RS) equations, dAT boundary, special point (J_sp, h_sp), and RS Lambda=0 line
//   (2) Continuum T=0 full-RSB Parisi + Fokker-Planck PDE solver (Scharfetter-Gummel + Chang-Cooper + Sommers-Dupont)
//       both constrained on J^2*chi = kappa_min and unconstrained inside the physical GOE-RSB wedge (m_min > 0)
//   (3) Independent finite-N KHGPS ground-state L-BFGS minimizer & Cholesky Hessian spectral-edge analyzer
//
// Build (optional OpenMP):
//   g++ -O3 -std=c++17 -fopenmp khgps_fullrsb_solver.cpp -o khgps_fullrsb_solver
//   g++ -O3 -std=c++17 khgps_fullrsb_solver.cpp -o khgps_fullrsb_solver

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

static constexpr double PI = 3.141592653589793238462643383279502884;

inline double solve_x_star(double m, double y) {
    if (m <= 0.0) return std::cbrt(6.0 * y);
    double s2m = std::sqrt(2.0 * m);
    double arg = 3.0 * y / (s2m * s2m * s2m);
    return 2.0 * s2m * std::sinh(std::asinh(arg) / 3.0);
}

inline double bernoulli(double z) {
    if (std::abs(z) < 1e-4) {
        double z2 = z * z;
        return 1.0 - 0.5 * z + z2 / 12.0 - z2 * z2 / 720.0;
    }
    if (z > 60.0) return 0.0;
    if (z < -60.0) return -z;
    return z / std::expm1(z);
}

void gauss_legendre(int n, std::vector<double>& x, std::vector<double>& w) {
    x.resize(n);
    w.resize(n);
    for (int i = 0; i < (n + 1) / 2; ++i) {
        double z = std::cos(PI * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 60; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            double z1 = z;
            z = z1 - p1 / pp;
            if (std::abs(z - z1) < 1e-15) break;
        }
        x[i] = -z;
        x[n - 1 - i] = z;
        w[i] = 2.0 / ((1.0 - z * z) * pp * pp);
        w[n - 1 - i] = w[i];
    }
}

inline void solve_tridiag(int n, const double* a, const double* b,
                          const double* c, const double* d,
                          double* x, double* cp, double* dp) {
    cp[0] = c[0] / b[0];
    dp[0] = d[0] / b[0];
    for (int i = 1; i < n; ++i) {
        double inv = 1.0 / (b[i] - a[i] * cp[i - 1]);
        cp[i] = c[i] * inv;
        dp[i] = (d[i] - a[i] * dp[i - 1]) * inv;
    }
    x[n - 1] = dp[n - 1];
    for (int i = n - 2; i >= 0; --i) x[i] = dp[i] - cp[i] * x[i + 1];
}

// ============================================================================
// PART 1: EXACT REPLICA-SYMMETRIC (RS) SOLVER (width-rescaled w = 1, S0 = kmin/w)
// ============================================================================
struct ExactRS {
    double alpha;
    int Nm;
    std::vector<double> u_nodes, u_weights, zx, zw;

    ExactRS(double alpha_, int Nm_ = 48) : alpha(alpha_), Nm(Nm_) {
        double p = std::max(3.0, 4.0 / (alpha + 0.5));
        std::vector<double> xg, wg;
        gauss_legendre(Nm, xg, wg);
        u_nodes.resize(Nm);
        u_weights.resize(Nm);
        for (int i = 0; i < Nm; ++i) {
            double t = 0.5 * (xg[i] + 1.0), wt = 0.5 * wg[i];
            u_nodes[i] = std::pow(t, p);
            u_weights[i] = (alpha + 1.0) * p * std::pow(t, p * (alpha + 1.0) - 1.0) * wt;
        }
        gauss_legendre(6, zx, zw);
    }

    struct Res {
        double qn, chi, I2, I2_edge;
    };

    Res eval(double J, double h, double q, double mmin) const {
        double sig = J * std::sqrt(std::max(q, 0.0));
        std::vector<double> H, wH;
        if (sig < 1e-30) {
            H = {h};
            wH = {1.0};
        } else {
            double z0 = -h / sig;
            std::vector<double> pts = {-9.5, 9.5};
            if (std::abs(z0) < 9.0) {
                for (double d : {0.0, 1e-10, 1e-7, 1e-5, 3e-4, 5e-3, 5e-2, 0.3, 1.5, 4.0}) {
                    if (z0 + d > -9.5 && z0 + d < 9.5) pts.push_back(z0 + d);
                    if (d > 0 && z0 - d > -9.5 && z0 - d < 9.5) pts.push_back(z0 - d);
                }
            } else {
                for (double zc : {-4.5, -2.0, -0.5, 0.5, 2.0, 4.5}) pts.push_back(zc);
            }
            std::sort(pts.begin(), pts.end());
            pts.erase(std::unique(pts.begin(), pts.end(),
                                  [](double a, double b) { return std::abs(a - b) < 1e-13; }),
                      pts.end());
            double inv_s2p = 1.0 / std::sqrt(2.0 * PI);
            H.reserve(pts.size() * 6);
            wH.reserve(pts.size() * 6);
            for (size_t k = 0; k + 1 < pts.size(); ++k) {
                double a = pts[k], b = pts[k + 1], half = 0.5 * (b - a), mid = 0.5 * (b + a);
                for (int i = 0; i < 6; ++i) {
                    double z = half * zx[i] + mid;
                    H.push_back(h + sig * z);
                    wH.push_back(half * zw[i] * std::exp(-0.5 * z * z) * inv_s2p);
                }
            }
        }
        double qn = 0.0, chi = 0.0, I2 = 0.0, I2e = 0.0;
        int NH = (int)H.size();
        #pragma omp parallel for reduction(+:qn,chi,I2,I2e)
        for (int im = 0; im < Nm; ++im) {
            double u = u_nodes[im], mm = mmin + u, wm = u_weights[im];
            double sq = 0.0, sc = 0.0, si2 = 0.0, si2e = 0.0;
            for (int iz = 0; iz < NH; ++iz) {
                double x = solve_x_star(mm, H[iz]);
                double x2h = 0.5 * x * x;
                double curv = mm + x2h, curv_e = u + x2h, w = wH[iz];
                sq += w * x * x;
                sc += w / curv;
                si2 += w / (curv * curv);
                if (curv_e > 1e-30) si2e += w / (curv_e * curv_e);
            }
            qn += wm * sq;
            chi += wm * sc;
            I2 += wm * si2;
            I2e += wm * si2e;
        }
        return {qn, chi, I2, I2e};
    }

    Res solve_J_for_S(double h, double mmin, double target_J2chi, double& J_out, double& q_out) const {
        double J = (J_out > 1e-8) ? J_out : std::sqrt(target_J2chi);
        double q = (q_out > 1e-30) ? q_out : (h > 0 ? std::pow(h, 1.3) : 0.0);
        for (int it = 0; it < 45; ++it) {
            auto r = eval(J, h, q, mmin);
            double Jn = std::sqrt(target_J2chi / r.chi);
            double relJ = std::abs(Jn - J) / J;
            double relq = (h > 0) ? (std::abs(r.qn - q) / std::max(q, 1e-30)) : 0.0;
            J = 0.30 * J + 0.70 * Jn;
            q = (h > 0) ? std::sqrt(q * std::max(r.qn, 1e-300)) : 0.0;
            if (relJ < 1e-8 && relq < 1e-8) {
                J_out = J;
                q_out = q;
                return eval(J, h, q, mmin);
            }
        }
        J_out = J;
        q_out = q;
        return eval(J, h, q, mmin);
    }

    void find_Jc_h0(double S0, double& Jc, double& mmc, double& chic) const {
        auto calc = [&](double mm, double& ch, double& i2) {
            ch = 0.0;
            i2 = 0.0;
            for (int i = 0; i < Nm; ++i) {
                double d = mm + u_nodes[i];
                ch += u_weights[i] / d;
                i2 += u_weights[i] / (d * d);
            }
        };
        double lo = 1e-14, hi = S0, ch, i2;
        calc(lo, ch, i2);
        if (lo + ch / i2 >= S0) {
            mmc = 0.0;
            chic = (alpha + 1.0) / alpha;
            Jc = std::sqrt(S0 / chic);
            return;
        }
        for (int it = 0; it < 70; ++it) {
            double mid = 0.5 * (lo + hi);
            calc(mid, ch, i2);
            if (mid + ch / i2 < S0) lo = mid;
            else hi = mid;
        }
        mmc = 0.5 * (lo + hi);
        calc(mmc, ch, i2);
        chic = ch;
        Jc = 1.0 / std::sqrt(i2);
    }

    bool find_special_point(double S0, double& Jh, double& hh, double& qh) const {
        auto lam_at_lh = [&](double lh, double& Jo, double& qo) -> double {
            Jo = std::sqrt(S0);
            qo = std::pow(std::exp(lh), 1.3);
            auto r = solve_J_for_S(std::exp(lh), 0.0, S0, Jo, qo);
            return 1.0 - Jo * Jo * r.I2;
        };
        double llo = -18.0, lhi = 4.0, Jt, qt;
        if (lam_at_lh(llo, Jt, qt) > 0.0) return false;
        if (lam_at_lh(lhi, Jt, qt) < 0.0) return false;
        for (int it = 0; it < 34; ++it) {
            double mid = 0.5 * (llo + lhi);
            if (lam_at_lh(mid, Jt, qt) < 0.0) llo = mid;
            else lhi = mid;
        }
        hh = std::exp(0.5 * (llo + lhi));
        lam_at_lh(0.5 * (llo + lhi), Jh, qh);
        return true;
    }

    void solve_RS_given_Jh(double S0, double J, double h, double& mm, double& q, double& lamR, double& Lam) const {
        mm = std::max(1e-6, S0 - J * J);
        q = std::pow(h, 1.3);
        for (int it = 0; it < 60; ++it) {
            auto r = eval(J, h, q, mm);
            double mmn = std::max(1e-12, S0 - J * J * r.chi);
            double err = std::abs(mmn - mm) + std::abs(r.qn - q) / std::max(q, 1e-20);
            mm = 0.5 * mm + 0.5 * mmn;
            q = std::sqrt(q * std::max(r.qn, 1e-300));
            if (err < 1e-10) break;
        }
        auto r = eval(J, h, q, mm);
        lamR = 1.0 - J * J * r.I2;
        Lam = 1.0 - J * J * r.I2_edge;
    }
};

// ============================================================================
// PART 2: CONTINUUM T=0 FULL-RSB PARISI + FOKKER-PLANCK PDE SOLVER
// ============================================================================
struct ContinuumFullRSB {
    double w, alpha, h;
    int Nm, Ny;
    double ymin, ymax, dy;
    std::vector<double> dk_nodes, weights, y_grid;

    ContinuumFullRSB(double w_, double alpha_, double h_, int Nm_, int Ny_, double L_half)
        : w(w_), alpha(alpha_), h(h_), Nm(Nm_), Ny(Ny_) {
        double p = std::max(2.5, 3.0 / (alpha + 0.5));
        std::vector<double> xg, wg;
        gauss_legendre(Nm, xg, wg);
        dk_nodes.resize(Nm);
        weights.resize(Nm);
        for (int i = 0; i < Nm; ++i) {
            double t = 0.5 * (xg[i] + 1.0), wt = 0.5 * wg[i];
            dk_nodes[i] = w * std::pow(t, p);
            weights[i] = (alpha + 1.0) * p * std::pow(t, p * (alpha + 1.0) - 1.0) * wt;
        }
        ymin = -L_half;
        ymax = L_half;
        dy = (2.0 * L_half) / Ny;
        y_grid.resize(Ny);
        for (int i = 0; i < Ny; ++i) y_grid[i] = ymin + (i + 0.5) * dy;
    }

    struct PassOut {
        double chi, lamR_K, Lambda_edge, gam_max_exact, max_Bq;
        std::vector<double> B_l, lamR_l, gam_sd;
    };

    PassOut run_pass(double J, double mmin_cur, const std::vector<double>& q,
                     const std::vector<double>& gam_mid, bool calc_edge = false) const {
        int K = (int)gam_mid.size();
        PassOut out;
        out.B_l.assign(K + 1, 0.0);
        out.lamR_l.assign(K + 1, 0.0);
        out.gam_sd.assign(K + 1, 0.0);
        bool exact_h0 = (h == 0.0 && q[0] < 1e-18);
        std::vector<double> p0(Ny, 0.0);
        if (!exact_h0) {
            double sig0 = J * std::sqrt(std::max(q[0], 1e-30)), s = 0.0;
            for (int i = 0; i < Ny; ++i) {
                double a = (y_grid[i] - 0.5 * dy - h) / (std::sqrt(2.0) * sig0);
                double b = (y_grid[i] + 0.5 * dy - h) / (std::sqrt(2.0) * sig0);
                p0[i] = (a > 8.5 || b < -8.5) ? 0.0 : 0.5 * (std::erf(b) - std::erf(a));
                s += p0[i];
            }
            for (double& v : p0) v /= s;
        }
        double inv_dy = 1.0 / dy, inv_dy2 = inv_dy * inv_dy;
        std::vector<double> b_acc(K + 1, 0.0), i2_acc(K + 1, 0.0), i3_acc(K + 1, 0.0), m22_acc(K + 1, 0.0);
        double chi_acc = 0.0, i2e_acc = 0.0, i3K_acc = 0.0, m22K_acc = 0.0;

        #pragma omp parallel
        {
            std::vector<std::vector<double>> M_all(K + 1, std::vector<double>(Ny));
            std::vector<double> M_cur(Ny), M_nxt(Ny), M_mid(Ny), P_cur(Ny), P_nxt(Ny), phi1(Ny);
            std::vector<double> a(Ny), b(Ny), c(Ny), d(Ny), cp(Ny), dp(Ny);
            std::vector<double> b_loc(K + 1, 0.0), i2_loc(K + 1, 0.0), i3_loc(K + 1, 0.0), m22_loc(K + 1, 0.0);
            double chi_loc = 0.0, i2e_loc = 0.0, i3K_loc = 0.0, m22K_loc = 0.0;

            #pragma omp for schedule(static)
            for (int im = 0; im < Nm; ++im) {
                double wm = weights[im], dk = dk_nodes[im], m = mmin_cur + dk;
                double s2m = std::sqrt(2.0 * std::max(m, 1e-30));
                for (int i = 0; i < Ny; ++i) M_all[K][i] = solve_x_star(m, y_grid[i]);

                for (int l = K; l >= 1; --l) {
                    double dq = std::max(q[l] - q[l - 1], 0.0);
                    double tau_tot = 0.5 * J * J * dq;
                    if (tau_tot < 1e-30) {
                        M_all[l - 1] = M_all[l];
                        continue;
                    }
                    double g = gam_mid[l - 1];
                    int ns = (l == K) ? 3 : 1;
                    double dt = tau_tot / ns;
                    M_cur = M_all[l];
                    for (int s = 0; s < ns; ++s) {
                        double theta = (l == K && s < 2) ? 1.0 : 0.5;
                        double c_imp = theta * dt * inv_dy2, c_exp = (1.0 - theta) * dt * inv_dy2;
                        M_nxt = M_cur;
                        for (int pic = 0; pic < 2; ++pic) {
                            a[0] = 0.0; b[0] = 1.0; c[0] = -1.0; d[0] = M_cur[0] - M_cur[1];
                            a[Ny - 1] = -1.0; b[Ny - 1] = 1.0; c[Ny - 1] = 0.0; d[Ny - 1] = M_cur[Ny - 1] - M_cur[Ny - 2];
                            for (int i = 1; i < Ny - 1; ++i) {
                                double mm = 0.5 * (M_cur[i] + M_nxt[i]);
                                double pe = 2.0 * g * mm * dy;
                                double bm = bernoulli(-pe), bp = bernoulli(pe);
                                double Lcur = bm * (M_cur[i + 1] - M_cur[i]) - bp * (M_cur[i] - M_cur[i - 1]);
                                a[i] = -c_imp * bp;
                                c[i] = -c_imp * bm;
                                b[i] = 1.0 + c_imp * (bp + bm);
                                d[i] = M_cur[i] + c_exp * Lcur;
                            }
                            solve_tridiag(Ny, a.data(), b.data(), c.data(), d.data(), M_nxt.data(), cp.data(), dp.data());
                        }
                        M_cur.swap(M_nxt);
                    }
                    M_all[l - 1] = M_cur;
                }

                int l_start = 0;
                if (exact_h0) {
                    double v1 = J * J * q[1], g0 = gam_mid[0];
                    const auto& M1 = M_all[1];
                    int mid_r = Ny / 2;
                    phi1[mid_r] = 0.25 * dy * M1[mid_r];
                    phi1[mid_r - 1] = -0.25 * dy * M1[mid_r - 1];
                    for (int i = mid_r + 1; i < Ny; ++i) phi1[i] = phi1[i - 1] + 0.5 * dy * (M1[i - 1] + M1[i]);
                    for (int i = mid_r - 2; i >= 0; --i) phi1[i] = phi1[i + 1] - 0.5 * dy * (M1[i + 1] + M1[i]);
                    double mx = -1e300;
                    for (int i = 0; i < Ny; ++i) {
                        double ex = -0.5 * y_grid[i] * y_grid[i] / v1 + g0 * phi1[i];
                        P_nxt[i] = ex;
                        if (ex > mx) mx = ex;
                    }
                    double Zs = 0.0;
                    for (int i = 0; i < Ny; ++i) {
                        P_cur[i] = std::exp(P_nxt[i] - mx);
                        Zs += P_cur[i];
                    }
                    for (double& v : P_cur) v /= Zs;
                    double ey2 = 0.0;
                    for (int i = 0; i < Ny; ++i) ey2 += P_cur[i] * y_grid[i] * y_grid[i];
                    double m0p = (ey2 / v1 - 1.0) / (g0 * v1);
                    i2_loc[0] += wm * m0p * m0p;
                    i3_loc[0] += wm * m0p * m0p * m0p;
                    l_start = 1;
                } else {
                    P_cur = p0;
                }

                for (int l = l_start; l <= K; ++l) {
                    const auto& Ml = M_all[l];
                    double s_b = 0.0, s_i2 = 0.0, s_i3 = 0.0, s_m22 = 0.0, s_chi = 0.0, s_i2e = 0.0;
                    if (l == K) {
                        for (int i = 0; i < Ny; ++i) {
                            double p = P_cur[i];
                            if (p < 1e-300) continue;
                            double y = y_grid[i], yl = y - 0.5 * dy, yr = y + 0.5 * dy;
                            double xl = solve_x_star(m, yl), xr = solve_x_star(m, yr);
                            s_b += p * ((m / 3.0) * (xr * xr * xr - xl * xl * xl)
                                        + 0.1 * (xr * xr * xr * xr * xr - xl * xl * xl * xl * xl)) / dy;
                            s_chi += p * (xr - xl) / dy;
                            s_i2 += p * (2.0 / s2m) * (std::atan(xr / s2m) - std::atan(xl / s2m)) / dy;
                            if (calc_edge) {
                                auto F_i3 = [&](double x) {
                                    return x / (2.0 * m * (m + 0.5 * x * x)) + std::atan(x / s2m) / (m * s2m);
                                };
                                auto F_m22 = [&](double x) {
                                    double u = std::atan(x / s2m), s = std::sin(u), c = std::cos(u);
                                    double ic6 = s * c * c * c * c * c / 6.0 + (5.0 / 24.0) * s * c * c * c
                                               + (5.0 / 16.0) * s * c + (5.0 / 16.0) * u;
                                    return (2.0 * s2m / (m * m * m * m)) * (-s * c * c * c * c * c * c * c / 8.0 + ic6 / 8.0);
                                };
                                i3K_loc += wm * p * (F_i3(xr) - F_i3(xl)) / dy;
                                m22K_loc += wm * p * (F_m22(xr) - F_m22(xl)) / dy;
                                if (dk > 1e-30) {
                                    double s2d = std::sqrt(2.0 * dk);
                                    auto F_ed = [&](double x) {
                                        return (2.0 / s2d) * std::atan(x / s2d)
                                             + (m - dk) * (x / (2.0 * dk * (dk + 0.5 * x * x)) + std::atan(x / s2d) / (dk * s2d));
                                    };
                                    s_i2e += p * (F_ed(xr) - F_ed(xl)) / dy;
                                }
                            }
                        }
                    } else {
                        for (int i = 0; i < Ny; ++i) {
                            double p = P_cur[i];
                            if (p < 1e-300) continue;
                            s_b += p * Ml[i] * Ml[i];
                            double m1 = 0.0, m2 = 0.0;
                            if (i >= 2 && i < Ny - 2) {
                                m1 = (-Ml[i + 2] + 8.0 * Ml[i + 1] - 8.0 * Ml[i - 1] + Ml[i - 2]) * (inv_dy / 12.0);
                                m2 = (-Ml[i + 2] + 16.0 * Ml[i + 1] - 30.0 * Ml[i] + 16.0 * Ml[i - 1] - Ml[i - 2]) * (inv_dy2 / 12.0);
                            }
                            s_i2 += p * m1 * m1;
                            s_i3 += p * m1 * m1 * m1;
                            s_m22 += p * m2 * m2;
                        }
                    }
                    b_loc[l] += wm * s_b;
                    i2_loc[l] += wm * s_i2;
                    i3_loc[l] += wm * s_i3;
                    m22_loc[l] += wm * s_m22;
                    if (l == K) {
                        chi_loc += wm * s_chi;
                        i2e_loc += wm * s_i2e;
                    }

                    if (l < K) {
                        double dq = std::max(q[l + 1] - q[l], 0.0);
                        double tau_tot = 0.5 * J * J * dq;
                        if (tau_tot >= 1e-30) {
                            double g = gam_mid[l], coeff = 0.5 * tau_tot * inv_dy2;
                            for (int i = 0; i < Ny; ++i) M_mid[i] = 0.5 * (M_all[l][i] + M_all[l + 1][i]);
                            for (int i = 0; i < Ny; ++i) {
                                double bp_r = 0.0, bm_r = 0.0, bp_l = 0.0, bm_l = 0.0;
                                if (i < Ny - 1) {
                                    double pe_r = g * (M_mid[i] + M_mid[i + 1]) * dy;
                                    bp_r = bernoulli(pe_r);
                                    bm_r = bernoulli(-pe_r);
                                }
                                if (i > 0) {
                                    double pe_l = g * (M_mid[i - 1] + M_mid[i]) * dy;
                                    bp_l = bernoulli(pe_l);
                                    bm_l = bernoulli(-pe_l);
                                }
                                double Lcur = 0.0;
                                if (i < Ny - 1) Lcur += bp_r * P_cur[i + 1] - bm_r * P_cur[i];
                                if (i > 0)      Lcur -= bp_l * P_cur[i] - bm_l * P_cur[i - 1];
                                a[i] = (i > 0) ? (-coeff * bm_l) : 0.0;
                                c[i] = (i < Ny - 1) ? (-coeff * bp_r) : 0.0;
                                b[i] = 1.0 + coeff * (bm_r + bp_l);
                                d[i] = P_cur[i] + coeff * Lcur;
                            }
                            solve_tridiag(Ny, a.data(), b.data(), c.data(), d.data(), P_nxt.data(), cp.data(), dp.data());
                            P_cur.swap(P_nxt);
                        }
                    }
                }
            }
            #pragma omp critical
            {
                chi_acc += chi_loc;
                i2e_acc += i2e_loc;
                i3K_acc += i3K_loc;
                m22K_acc += m22K_loc;
                for (int l = 0; l <= K; ++l) {
                    b_acc[l] += b_loc[l];
                    i2_acc[l] += i2_loc[l];
                    i3_acc[l] += i3_loc[l];
                    m22_acc[l] += m22_loc[l];
                }
            }
        }
        out.chi = chi_acc;
        out.Lambda_edge = 1.0 - J * J * i2e_acc;
        out.gam_max_exact = (i3K_acc > 1e-30) ? (m22K_acc / (2.0 * i3K_acc)) : 0.0;
        out.max_Bq = 0.0;
        for (int l = 0; l <= K; ++l) {
            out.B_l[l] = b_acc[l];
            out.lamR_l[l] = 1.0 - J * J * i2_acc[l];
            out.gam_sd[l] = (i3_acc[l] > 1e-30) ? (m22_acc[l] / (2.0 * i3_acc[l])) : 0.0;
            out.max_Bq = std::max(out.max_Bq, std::abs(out.B_l[l] - q[l]));
        }
        out.lamR_K = out.lamR_l[K];
        return out;
    }
};

void update_gamma_sd(int K, const std::vector<double>& sl, double h, double mmin, bool use_gmax,
                     const ContinuumFullRSB::PassOut& r, std::vector<double>& gm, double& err_g) {
    std::vector<double> gnew(K, 0.0);
    for (int l = 1; l <= K - 2; ++l)
        gnew[l] = std::sqrt(std::max(1e-8, r.gam_sd[l]) * std::max(1e-8, r.gam_sd[l + 1]));
    if (h > 0.0 && r.gam_sd[0] > 1e-8 && r.gam_sd[1] > 1e-8)
        gnew[0] = std::sqrt(r.gam_sd[0] * r.gam_sd[1]);
    else if (K >= 3 && r.gam_sd[1] > 1e-8 && r.gam_sd[2] > 1e-8)
        gnew[0] = r.gam_sd[1] * std::pow(std::max(0.2, std::min(1.5, r.gam_sd[1] / r.gam_sd[2])), 0.5);
    else
        gnew[0] = std::max(1e-5, r.gam_sd[1]);

    if (mmin > 0.0 && use_gmax && r.gam_max_exact > 1e-8) {
        gnew[K - 1] = std::sqrt(std::max(1e-8, r.gam_sd[K - 1]) * r.gam_max_exact);
    } else if (K >= 3 && r.gam_sd[K - 2] > 1e-8 && r.gam_sd[K - 1] > 1e-8) {
        double p_est = std::log(r.gam_sd[K - 1] / r.gam_sd[K - 2]) / std::log((1.0 - sl[K - 2]) / (1.0 - sl[K - 1]));
        p_est = std::max(0.0, std::min(1.6, p_est));
        gnew[K - 1] = r.gam_sd[K - 1] * std::pow((1.0 - sl[K - 1]) / (1.0 - 0.5 * (sl[K - 1] + 1.0)), p_est);
    } else {
        gnew[K - 1] = std::max(1e-5, r.gam_sd[K - 1] * 1.5);
    }
    for (int l = 1; l < K; ++l)
        if (gnew[l] < gnew[l - 1]) gnew[l] = gnew[l - 1];

    err_g = 0.0;
    for (int l = 0; l < K; ++l) {
        err_g = std::max(err_g, std::abs(gnew[l] - gm[l]) / std::max(gm[l], 1e-8));
        gm[l] = std::exp(0.58 * std::log(gm[l]) + 0.42 * std::log(std::max(gnew[l], 1e-8)));
    }
}

void solve_line_point(double kmin, double kmax, double alpha, double h, int K, int Ny, int Nm,
                      double& J, double& q0, double& qEA, ContinuumFullRSB::PassOut& r, int max_it = 90) {
    double w = kmax - kmin;
    std::vector<double> sl(K + 1), q(K + 1), gm(K);
    for (int l = 0; l <= K; ++l) sl[l] = 1.0 - std::pow(1.0 - (double)l / K, 2.0);
    double g0 = 0.04 / (J * J * std::max(qEA - q0, 1e-10) + 1e-14);
    for (int l = 0; l < K; ++l) gm[l] = g0 * std::pow(std::max(1.0 - 0.5 * (sl[l] + sl[l + 1]), 1e-3), -0.65);

    auto run_stage = [&](double Lh, int nit) {
        ContinuumFullRSB solver(w, alpha, h, Nm, Ny, Lh);
        for (int it = 0; it < nit; ++it) {
            if (h == 0.0) q0 = 0.0;
            for (int l = 0; l <= K; ++l) q[l] = q0 + (qEA - q0) * sl[l];
            r = solver.run_pass(J, 0.0, q, gm, false);
            double dq0 = (h > 0.0) ? (r.B_l[0] - q0) : 0.0;
            double dqEA = r.B_l[K] - qEA;
            if (h > 0.0) {
                double lr = std::max(-0.25, std::min(0.25, r.lamR_l[K / 2]));
                double q0_try = std::max(1e-16, q0 + 0.45 * dq0) * std::exp(+0.10 * lr);
                q0 = std::max(1e-16, std::min(qEA * 0.9995, q0_try));
            }
            qEA = std::max(q0 * 1.0005 + 1e-15, qEA + 0.48 * dqEA);
            double err_g = 0.0;
            update_gamma_sd(K, sl, h, 0.0, false, r, gm, err_g);
            double S = J * J * r.chi;
            double dS = std::abs(S - kmin) / kmin;
            if (it >= 3) J *= std::pow(kmin / S, 0.32);
            if (std::abs(dqEA) < 1e-9 * std::max(qEA, 1e-9) && std::abs(dq0) < 1e-9 * std::max(qEA, 1e-9)
                && std::abs(r.lamR_l[K / 2]) < 5e-4 && err_g < 2e-4 && dS < 2e-6)
                break;
        }
        if (h == 0.0) q0 = 0.0;
        for (int l = 0; l <= K; ++l) q[l] = q0 + (qEA - q0) * sl[l];
        r = solver.run_pass(J, 0.0, q, gm, false);
    };

    double Lh1 = std::max(h + 7.5 * J * std::sqrt(std::max(qEA, 1e-12)), 1e-6);
    run_stage(Lh1, 18);
    double Lh2 = std::max(h + 7.2 * J * std::sqrt(std::max(qEA, 1e-12)), 1e-6);
    run_stage(Lh2, max_it);
}

// ============================================================================
// PART 3: FINITE-N KHGPS L-BFGS MINIMIZER & CHOLESKY HESSIAN ANALYZER
// ============================================================================
struct FiniteNInstance {
    int N;
    double J, h;
    std::vector<double> kappa, Jmat;
};

FiniteNInstance make_instance(int N, double J, double h, double kmin, double kmax, double alpha, uint64_t seed) {
    FiniteNInstance inst{N, J, h, std::vector<double>(N), std::vector<double>((size_t)N * N, 0.0)};
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> udist(0.0, 1.0);
    std::normal_distribution<double> ndist(0.0, J / std::sqrt((double)N));
    double w = kmax - kmin;
    for (int i = 0; i < N; ++i)
        inst.kappa[i] = kmin + w * std::pow(udist(rng), 1.0 / (alpha + 1.0));
    for (int i = 0; i < N; ++i) {
        for (int j = i + 1; j < N; ++j) {
            double v = ndist(rng);
            inst.Jmat[(size_t)i * N + j] = v;
            inst.Jmat[(size_t)j * N + i] = v;
        }
    }
    return inst;
}

double eval_energy_grad(const FiniteNInstance& inst, const std::vector<double>& x, std::vector<double>& g) {
    int N = inst.N;
    const double* xp = x.data();
    double E = 0.0;
    for (int i = 0; i < N; ++i) {
        double xi = xp[i], xi2 = xi * xi;
        const double* row = &inst.Jmat[(size_t)i * N];
        double s = 0.0;
        for (int j = 0; j < N; ++j) s += row[j] * xp[j];
        E += xi2 * xi2 / 24.0 + 0.5 * inst.kappa[i] * xi2 - inst.h * xi + 0.5 * xi * s;
        g[i] = xi * xi2 / 6.0 + inst.kappa[i] * xi - inst.h + s;
    }
    return E;
}

double minimize_lbfgs(const FiniteNInstance& inst, std::vector<double>& x, int max_iter = 600, double gtol = 1e-9) {
    int N = inst.N;
    const int M = 10;
    std::vector<double> g(N), g_new(N), x_new(N), d(N), q(N);
    std::vector<std::vector<double>> s_hist(M, std::vector<double>(N)), y_hist(M, std::vector<double>(N));
    std::vector<double> rho_hist(M, 0.0), alpha_l(M, 0.0);
    int hist_len = 0, hist_pos = 0;
    double E = eval_energy_grad(inst, x, g);
    for (int it = 0; it < max_iter; ++it) {
        double gmax = 0.0;
        for (int i = 0; i < N; ++i) gmax = std::max(gmax, std::abs(g[i]));
        if (gmax < gtol) break;
        q = g;
        int cur = hist_pos;
        for (int k = hist_len - 1; k >= 0; --k) {
            cur = (cur - 1 + M) % M;
            double dot = 0.0;
            for (int i = 0; i < N; ++i) dot += s_hist[cur][i] * q[i];
            alpha_l[k] = rho_hist[cur] * dot;
            for (int i = 0; i < N; ++i) q[i] -= alpha_l[k] * y_hist[cur][i];
        }
        double gamma = 1.0;
        if (hist_len > 0) {
            int last = (hist_pos - 1 + M) % M;
            double sy = 0.0, yy = 0.0;
            for (int i = 0; i < N; ++i) {
                sy += s_hist[last][i] * y_hist[last][i];
                yy += y_hist[last][i] * y_hist[last][i];
            }
            if (yy > 1e-30) gamma = sy / yy;
        }
        for (int i = 0; i < N; ++i) d[i] = -gamma * q[i];
        for (int k = 0; k < hist_len; ++k) {
            double dot = 0.0;
            for (int i = 0; i < N; ++i) dot += y_hist[cur][i] * d[i];
            double beta = rho_hist[cur] * dot;
            for (int i = 0; i < N; ++i) d[i] += s_hist[cur][i] * (alpha_l[k] - beta);
            cur = (cur + 1) % M;
        }
        double dg = 0.0;
        for (int i = 0; i < N; ++i) dg += d[i] * g[i];
        if (dg >= 0.0) {
            hist_len = 0;
            for (int i = 0; i < N; ++i) d[i] = -g[i];
            dg = 0.0;
            for (int i = 0; i < N; ++i) dg += d[i] * g[i];
        }
        double step = 1.0, E_new = E;
        for (int ls = 0; ls < 25; ++ls) {
            for (int i = 0; i < N; ++i) x_new[i] = x[i] + step * d[i];
            E_new = eval_energy_grad(inst, x_new, g_new);
            if (E_new <= E + 1e-4 * step * dg) break;
            step *= 0.5;
        }
        double sy = 0.0;
        for (int i = 0; i < N; ++i) {
            s_hist[hist_pos][i] = x_new[i] - x[i];
            y_hist[hist_pos][i] = g_new[i] - g[i];
            sy += s_hist[hist_pos][i] * y_hist[hist_pos][i];
        }
        if (sy > 1e-30) {
            rho_hist[hist_pos] = 1.0 / sy;
            hist_pos = (hist_pos + 1) % M;
            if (hist_len < M) hist_len++;
        }
        x.swap(x_new);
        g.swap(g_new);
        E = E_new;
    }
    return E;
}

bool cholesky(int N, std::vector<double>& A) {
    for (int i = 0; i < N; ++i) {
        double* Ai = &A[(size_t)i * N];
        for (int j = 0; j <= i; ++j) {
            const double* Aj = &A[(size_t)j * N];
            double s = Ai[j];
            for (int k = 0; k < j; ++k) s -= Ai[k] * Aj[k];
            if (i == j) {
                if (s <= 1e-18) return false;
                Ai[i] = std::sqrt(s);
            } else {
                Ai[j] = s / Aj[j];
            }
        }
    }
    return true;
}

// ============================================================================
// CLI DRIVER
// ============================================================================
double get_arg_d(int argc, char** argv, const char* name, double def) {
    for (int i = 1; i + 1 < argc; ++i)
        if (std::strcmp(argv[i], name) == 0) return std::atof(argv[i + 1]);
    return def;
}
int get_arg_i(int argc, char** argv, const char* name, int def) {
    for (int i = 1; i + 1 < argc; ++i)
        if (std::strcmp(argv[i], name) == 0) return std::atoi(argv[i + 1]);
    return def;
}
std::string get_arg_s(int argc, char** argv, const char* name, const char* def) {
    for (int i = 1; i + 1 < argc; ++i)
        if (std::strcmp(argv[i], name) == 0) return std::string(argv[i + 1]);
    return std::string(def);
}

int main(int argc, char** argv) {
    setvbuf(stdout, NULL, _IONBF, 0);
    std::string mode = get_arg_s(argc, argv, "--mode", "benchmarks");
    int threads = get_arg_i(argc, argv, "--threads", 4);
#ifdef _OPENMP
    omp_set_num_threads(threads);
#endif

    if (mode == "benchmarks") {
        double kmin = 0.1, kmax = 1.0, w = kmax - kmin, S0 = kmin / w;
        ExactRS rs0(0.0, 64);
        double Jc0, mm0, ch0;
        rs0.find_Jc_h0(S0, Jc0, mm0, ch0);
        printf("BENCH_2012_Jc0 %.8f\n", w * Jc0);
        for (double a : {0.0, 1.0, 2.0}) {
            ExactRS rs(a, 64);
            double Jh = 0.25, qh = 0.1;
            rs.solve_J_for_S(0.1975 / std::pow(w, 1.5), 0.0, S0, Jh, qh);
            printf("BENCH_2611_h01975_a%.0f %.6f\n", a, w * Jh);
        }
        double a0 = w / (w - kmin);
        printf("BENCH_2611_alpha0 %.6f %.6f\n", a0, std::sqrt((a0 / (a0 + 1.0)) * kmin * w));
        return 0;
    }

    if (mode == "rs_special") {
        double alpha = get_arg_d(argc, argv, "--alpha", 0.0);
        double kmin = get_arg_d(argc, argv, "--kmin", 0.1);
        double kmax = get_arg_d(argc, argv, "--kmax", 1.0);
        double w = kmax - kmin, S0 = kmin / w;
        ExactRS rs(alpha, 48);
        double Jc0, mm0, ch0, Jsp = 0.0, hsp = 0.0, qsp = 0.0;
        rs.find_Jc_h0(S0, Jc0, mm0, ch0);
        bool ok = rs.find_special_point(S0, Jsp, hsp, qsp);
        printf("RS_SPECIAL alpha=%.4f kmin=%.6f kmax=%.6f Jc0=%.8f mm0=%.8f ok=%d Jsp=%.8f hsp=%.8e qsp=%.8e\n",
               alpha, kmin, kmax, w * Jc0, w * mm0, ok ? 1 : 0, w * Jsp, std::pow(w, 1.5) * hsp, w * qsp);
        return 0;
    }

    if (mode == "rs_lambda0") {
        double alpha = get_arg_d(argc, argv, "--alpha", 0.6);
        double kmin = get_arg_d(argc, argv, "--kmin", 0.1);
        double kmax = get_arg_d(argc, argv, "--kmax", 1.0);
        double Jp = get_arg_d(argc, argv, "--J", 0.175);
        double w = kmax - kmin, S0 = kmin / w, J = Jp / w;
        ExactRS rs(alpha, 48);
        double llo = -14.0, lhi = -1.0, mm = 0, q = 0, lr = 0, L = 0;
        for (int it = 0; it < 30; ++it) {
            double mid = 0.5 * (llo + lhi);
            rs.solve_RS_given_Jh(S0, J, std::exp(mid), mm, q, lr, L);
            if (L < 0.0) llo = mid;
            else lhi = mid;
        }
        double hh = std::exp(0.5 * (llo + lhi));
        rs.solve_RS_given_Jh(S0, J, hh, mm, q, lr, L);
        printf("RS_LAM0 J=%.6f h=%.8e mmin=%.8f lamR=%+.6f Lambda=%+.2e\n",
               Jp, std::pow(w, 1.5) * hh, w * mm, lr, L);
        return 0;
    }

    if (mode == "line_point") {
        double alpha = get_arg_d(argc, argv, "--alpha", 0.0);
        double kmin = get_arg_d(argc, argv, "--kmin", 0.1);
        double kmax = get_arg_d(argc, argv, "--kmax", 1.0);
        double h = get_arg_d(argc, argv, "--h", 0.0);
        int K = get_arg_i(argc, argv, "--K", 28);
        int Ny = get_arg_i(argc, argv, "--Ny", 384);
        int Nm = get_arg_i(argc, argv, "--Nm", 44);
        int max_it = get_arg_i(argc, argv, "--maxit", 90);
        double J = get_arg_d(argc, argv, "--Jinit", 0.165);
        double q0 = get_arg_d(argc, argv, "--q0init", 0.0);
        double qEA = get_arg_d(argc, argv, "--qEAinit", 0.015);
        ContinuumFullRSB::PassOut r;
        solve_line_point(kmin, kmax, alpha, h, K, Ny, Nm, J, q0, qEA, r, max_it);
        printf("LINE_POINT alpha=%.4f kmin=%.6f kmax=%.6f h=%.8e J=%.8f q0=%.6e qEA=%.6e J2chi=%.8f maxBq=%.3e lamR0=%+.6f lamRmid=%+.6f lamRK=%+.6f\n",
               alpha, kmin, kmax, h, J, q0, qEA, J * J * r.chi, r.max_Bq, r.lamR_l[0], r.lamR_l[K / 2], r.lamR_K);
        return 0;
    }

    if (mode == "unconstrained_h0") {
        double alpha = get_arg_d(argc, argv, "--alpha", 0.6);
        double kmin = get_arg_d(argc, argv, "--kmin", 0.1);
        double kmax = get_arg_d(argc, argv, "--kmax", 1.0);
        double J = get_arg_d(argc, argv, "--J", 0.1885);
        int K = get_arg_i(argc, argv, "--K", 24);
        int Ny = get_arg_i(argc, argv, "--Ny", 320);
        int Nm = get_arg_i(argc, argv, "--Nm", 40);
        double mmin = get_arg_d(argc, argv, "--mmin", 0.002);
        double qEA = get_arg_d(argc, argv, "--qEAinit", 5e-5);
        double Lh = get_arg_d(argc, argv, "--Lh", 0.016);
        double w = kmax - kmin;
        ContinuumFullRSB solver(w, alpha, 0.0, Nm, Ny, Lh);
        std::vector<double> sl(K + 1), q(K + 1), gm(K);
        for (int l = 0; l <= K; ++l) sl[l] = 1.0 - std::pow(1.0 - (double)l / K, 2.0);
        double g0 = 0.04 / (J * J * qEA);
        for (int l = 0; l < K; ++l) gm[l] = g0 * std::pow(std::max(1.0 - 0.5 * (sl[l] + sl[l + 1]), 1e-3), -0.6);
        ContinuumFullRSB::PassOut r;
        for (int it = 0; it < 100; ++it) {
            for (int l = 0; l <= K; ++l) q[l] = qEA * sl[l];
            r = solver.run_pass(J, mmin, q, gm, true);
            double dq = r.B_l[K] - qEA;
            qEA = std::max(1e-12, qEA + 0.48 * dq);
            double err_g = 0.0;
            update_gamma_sd(K, sl, 0.0, mmin, true, r, gm, err_g);
            double mnew = kmin - J * J * r.chi;
            double dm = std::abs(mnew - mmin);
            mmin = std::max(1e-7, 0.55 * mmin + 0.45 * std::max(0.0, mnew));
            if (std::abs(dq) < 1e-9 * std::max(qEA, 1e-7) && err_g < 2e-4 && dm < 1e-6) break;
        }
        for (int l = 0; l <= K; ++l) q[l] = qEA * sl[l];
        r = solver.run_pass(J, mmin, q, gm, true);
        printf("UNCONST_H0 alpha=%.4f J=%.6f mmin=%.8f J2chi=%.8f qEA=%.6e lamRmid=%+.6f lamRK=%+.6f gam_max=%.3f Lambda=%+.6f\n",
               alpha, J, mmin, J * J * r.chi, qEA, r.lamR_l[K / 2], r.lamR_K, r.gam_max_exact, r.Lambda_edge);
        return 0;
    }

    if (mode == "finite_n") {
        int N = get_arg_i(argc, argv, "--N", 300);
        int nsamp = get_arg_i(argc, argv, "--nsamp", 12);
        int nstarts = get_arg_i(argc, argv, "--nstarts", 2);
        double alpha = get_arg_d(argc, argv, "--alpha", 0.0);
        double kmin = get_arg_d(argc, argv, "--kmin", 0.1);
        double kmax = get_arg_d(argc, argv, "--kmax", 1.0);
        double h = get_arg_d(argc, argv, "--h", 0.0);
        double J = get_arg_d(argc, argv, "--J", 0.163);
        double sq = 0.0, samin = 0.0, spast = 0.0, smat = 0.0, sfdw = 0.0;
        int nok = 0;
        #pragma omp parallel for reduction(+:sq,samin,spast,smat,sfdw,nok)
        for (int is = 0; is < nsamp; ++is) {
            uint64_t seed = 1000003ULL * (uint64_t)N + 9973ULL * (uint64_t)(J * 10000) + (uint64_t)is + 1;
            auto inst = make_instance(N, J, h, kmin, kmax, alpha, seed);
            std::mt19937_64 rng(seed ^ 0x9e3779b97f4a7c15ULL);
            std::normal_distribution<double> init_d(0.0, 0.35);
            std::vector<double> x(N), bx(N, 0.0);
            double bE = 1e300;
            for (int st = 0; st < nstarts; ++st) {
                for (int i = 0; i < N; ++i) x[i] = init_d(rng);
                double E = minimize_lbfgs(inst, x, 550, 1e-9);
                if (E < bE) { bE = E; bx = x; }
            }
            std::vector<double> a(N);
            double q = 0.0;
            for (int i = 0; i < N; ++i) {
                q += bx[i] * bx[i];
                a[i] = inst.kappa[i] + 0.5 * bx[i] * bx[i];
            }
            double amin = *std::min_element(a.begin(), a.end());
            auto gp = [&](double s) {
                double su = 0.0;
                for (double ai : a) { double d = ai - s; su += 1.0 / (d * d); }
                return 1.0 - (J * J / N) * su;
            };
            auto g = [&](double s) {
                double su = 0.0;
                for (double ai : a) su += 1.0 / (ai - s);
                return s - (J * J / N) * su;
            };
            double slo = 0.0, shi = amin * (1.0 - 1e-11), sc = 0.0;
            if (gp(0.0) > 0.0) {
                for (int it = 0; it < 50; ++it) {
                    double mid = 0.5 * (slo + shi);
                    if (gp(mid) > 0.0) slo = mid; else shi = mid;
                }
                double smax = slo;
                if (g(smax) >= 0.0) {
                    double rlo = 0.0, rhi = smax;
                    for (int it = 0; it < 50; ++it) {
                        double mid = 0.5 * (rlo + rhi);
                        if (g(mid) < 0.0) rlo = mid; else rhi = mid;
                    }
                    sc = 0.5 * (rlo + rhi);
                } else sc = smax;
            }
            int ndw = 0;
            for (int i = 0; i < N; ++i) if (inst.kappa[i] < sc) ndw++;
            sq += q / N;
            samin += amin;
            spast += sc;
            sfdw += (double)ndw / N;

            std::vector<double> L = inst.Jmat;
            for (int i = 0; i < N; ++i) L[(size_t)i * N + i] = a[i] + 2e-3;
            if (cholesky(N, L)) {
                double tr = 0.0;
                std::vector<double> col(N);
                for (int k = 0; k < N; ++k) {
                    std::fill(col.begin() + k, col.end(), 0.0);
                    col[k] = 1.0 / L[(size_t)k * N + k];
                    tr += col[k] * col[k];
                    for (int i = k + 1; i < N; ++i) {
                        const double* Li = &L[(size_t)i * N];
                        double s = 0.0;
                        for (int j = k; j < i; ++j) s -= Li[j] * col[j];
                        col[i] = s / Li[i];
                        tr += col[i] * col[i];
                    }
                }
                smat += (J * J / N) * tr;
                nok++;
            }
        }
        printf("FINITE_N N=%d nsamp=%d J=%.5f h=%.4f qN=%.5e amin=%.6f J2chi_Past=%.6f J2chi_mat=%.6f frac_DW=%.5f\n",
               N, nsamp, J, h, sq / nsamp, samin / nsamp, spast / nsamp, nok ? smat / nok : 0.0, sfdw / nsamp);
        return 0;
    }

    return 1;
}
