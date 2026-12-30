#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static constexpr double PI = 3.1415926535897932384626433832795;
static constexpr double HBAR2_M_HE = 12.11928;        // K * A^2 (Hiyama & Kamimura 2014)
static constexpr double BOHR_TO_ANG = 0.529177210903;
static constexpr double HARTREE_TO_K = 315775.02480407;
static constexpr int MAX_N = 16;
static constexpr int MAX_FW = 64;

enum PotType {
    POT_LM2M2, POT_TTY, POT_HFDB, POT_HFDHE2,
    POT_LJ24, POT_LJ18, POT_LJ12, POT_LJ10, POT_LJ8, POT_LJ7,
    POT_HS_VDW, POT_SOFT6, POT_EXP6, POT_SOFTREP
};

struct Potential {
    PotType type = POT_LJ12;
    double param = 0.9197277;
    double param2 = 0.0;
    double r0 = 0.45;
    double rvdw0_A = 2.68848;
    double Evdw0_K = 1.6767;
    double scale_r = 1.0;
    double scale_E = 1.0;
    double tty_C[13] = {0};

    void init(const std::string &name, double p1, double p2 = 0.0) {
        param = p1;
        param2 = p2;
        tty_C[3] = 1.461; tty_C[4] = 14.11; tty_C[5] = 183.5;
        for (int n = 6; n <= 12; ++n) {
            double r = tty_C[n-1] / tty_C[n-2];
            tty_C[n] = r * r * r * tty_C[n-3];
        }
        auto set_he = [&](double c6_KA6) {
            rvdw0_A = 0.5 * std::pow(c6_KA6 / HBAR2_M_HE, 0.25);
            Evdw0_K = HBAR2_M_HE / (rvdw0_A * rvdw0_A);
            scale_r = rvdw0_A * std::pow(param, 0.25);
            scale_E = Evdw0_K / std::sqrt(param);
            r0 = 1.40 / scale_r;
        };
        if (name == "LM2M2") {
            type = POT_LM2M2;
            set_he(10.97 * 1.34687065 * std::pow(2.9695, 6));
        } else if (name == "TTY") {
            type = POT_TTY;
            set_he(HARTREE_TO_K * 1.461 * std::pow(BOHR_TO_ANG, 6));
        } else if (name == "HFD-B") {
            type = POT_HFDB;
            set_he(10.948 * 1.36745214 * std::pow(2.963, 6));
        } else if (name == "HFD-HE2") {
            type = POT_HFDHE2;
            set_he(10.8 * 1.3732412 * std::pow(2.9673, 6));
        } else if (name == "LJ24") {
            type = POT_LJ24;
            r0 = std::pow(16.0 * std::pow(param, 18) / 2e4, 1.0 / 24.0);
        } else if (name == "LJ18") {
            type = POT_LJ18;
            r0 = std::pow(16.0 * std::pow(param, 12) / 2e4, 1.0 / 18.0);
        } else if (name == "LJ12") {
            type = POT_LJ12;
            r0 = std::pow(16.0 * std::pow(param, 6) / 2e4, 1.0 / 12.0);
        } else if (name == "LJ10") {
            type = POT_LJ10;
            r0 = std::pow(16.0 * std::pow(param, 4) / 2e4, 1.0 / 10.0);
        } else if (name == "LJ8") {
            type = POT_LJ8;
            r0 = std::pow(16.0 * std::pow(param, 2) / 2e4, 1.0 / 8.0);
        } else if (name == "LJ7") {
            type = POT_LJ7;
            r0 = std::pow(16.0 * param / 2e4, 1.0 / 7.0);
        } else if (name == "HS_vdW") {
            type = POT_HS_VDW;
            r0 = param;
        } else if (name == "Soft6") {
            type = POT_SOFT6;
            r0 = 0.0;
        } else if (name == "Exp6") {
            type = POT_EXP6;
            r0 = 0.0;
        } else if (name == "SoftRep") {
            type = POT_SOFTREP;
            r0 = 0.0;
        } else {
            std::cerr << "Unknown potential: " << name << "\n";
            std::exit(1);
        }
    }

    static double V_aziz(double rA, double eps, double rm, double A, double alpha, double beta,
                         double C6, double C8, double C10, double D,
                         double Aa = 0.0, double z1 = 0.0, double z2 = 0.0) {
        double x = rA / rm;
        double ea = -alpha * x + beta * x * x;
        double vrep = (ea > -700.0) ? A * std::exp(ea) : 0.0;
        double F = 1.0;
        if (x < D) {
            double d = D / x - 1.0;
            double da = -d * d;
            F = (da > -700.0) ? std::exp(da) : 0.0;
        }
        double ix2 = 1.0 / (x * x);
        double ix6 = ix2 * ix2 * ix2;
        double vdisp = -(C6 + C8 * ix2 + C10 * ix2 * ix2) * ix6 * F;
        double va = 0.0;
        if (Aa != 0.0 && x >= z1 && x <= z2) {
            va = Aa * (std::sin(2.0 * PI * (x - z1) / (z2 - z1) - 0.5 * PI) + 1.0);
        }
        return eps * (vrep + vdisp + va);
    }

    double V_tty_K(double rA) const {
        double x = rA / BOHR_TO_ANG;
        double beta = 1.3443, D = 7.449;
        double p = 7.0 / (2.0 * beta) - 1.0;
        double vex = D * std::pow(x, p) * std::exp(-2.0 * beta * x);
        double bx = (2.0 * beta - p / x) * x;
        double eb = (bx < 700.0) ? std::exp(-bx) : 0.0;
        double vdisp = 0.0, s = 1.0, term = 1.0;
        int kcur = 0;
        double ix2 = 1.0 / (x * x), ix2n = ix2 * ix2;
        for (int n = 3; n <= 12; ++n) {
            ix2n *= ix2;
            while (kcur < 2 * n) {
                ++kcur;
                term *= bx / kcur;
                s += term;
            }
            vdisp -= tty_C[n] * (1.0 - eb * s) * ix2n;
        }
        return HARTREE_TO_K * (vex + vdisp);
    }

    // Dimensionless tilde-vdW units (hbar^2/m = 1, C6_eff = 16)
    double operator()(double r) const {
        if (r <= r0 && r0 > 0.0) return 1e12;
        switch (type) {
            case POT_LM2M2:
                return param * V_aziz(r * scale_r, 10.97, 2.9695, 189635.353, 10.70203539,
                                      -1.90740649, 1.34687065, 0.41308398, 0.17060159, 1.4088,
                                      0.0026, 1.003535949, 1.454790369) / scale_E;
            case POT_TTY:
                return param * V_tty_K(r * scale_r) / scale_E;
            case POT_HFDB:
                return param * V_aziz(r * scale_r, 10.948, 2.963, 184431.01, 10.43329537,
                                      -2.27965105, 1.36745214, 0.42123807, 0.17473318, 1.4826) / scale_E;
            case POT_HFDHE2:
                return param * V_aziz(r * scale_r, 10.8, 2.9673, 544850.4, 13.353384,
                                      0.0, 1.3732412, 0.4253785, 0.178100, 1.241314) / scale_E;
            case POT_LJ24: {
                double ir6 = 1.0 / (r*r*r*r*r*r);
                return 16.0 * (std::pow(param, 18) * ir6*ir6*ir6*ir6 - ir6);
            }
            case POT_LJ18: {
                double ir6 = 1.0 / (r*r*r*r*r*r);
                return 16.0 * (std::pow(param, 12) * ir6*ir6*ir6 - ir6);
            }
            case POT_LJ12: {
                double r2 = r*r; double ir6 = 1.0 / (r2*r2*r2);
                double s2 = param*param; double s6 = s2*s2*s2;
                return 16.0 * (s6 * ir6 * ir6 - ir6);
            }
            case POT_LJ10: {
                double r2 = r*r; double ir6 = 1.0 / (r2*r2*r2);
                double s4 = param*param*param*param;
                return 16.0 * (s4 * ir6 / (r2*r2) - ir6);
            }
            case POT_LJ8: {
                double r2 = r*r; double ir6 = 1.0 / (r2*r2*r2);
                return 16.0 * (param*param * ir6 / r2 - ir6);
            }
            case POT_LJ7: {
                double r2 = r*r; double ir6 = 1.0 / (r2*r2*r2);
                return 16.0 * (param * ir6 / r - ir6);
            }
            case POT_HS_VDW: {
                double r2 = r*r;
                return -16.0 / (r2*r2*r2);
            }
            case POT_SOFT6: {
                double r2 = r*r, s2 = param*param;
                return -16.0 / (r2*r2*r2 + s2*s2*s2);
            }
            case POT_EXP6: {
                if (r < 0.05 * param) return 0.0;
                double sr = param / r;
                double sr2 = sr*sr; double sr6 = sr2*sr2*sr2;
                if (sr6 > 700.0) return 0.0;
                double r2 = r*r;
                return -(16.0 / (r2*r2*r2)) * std::exp(-sr6);
            }
            case POT_SOFTREP: {
                double r2 = r*r, s2 = param*param;
                return param2 * std::exp(-r2 / 0.36) - 16.0 / (r2*r2*r2 + s2*s2*s2);
            }
        }
        return 0.0;
    }
};

// Exact 2-body Numerov zero-energy scattering & bound-state diagnostic (--calib2b mode)
static int run_calib2b(const std::string &pot_name, double p1, double p2) {
    Potential V;
    V.init(pot_name, p1, p2);
    double r0 = V.r0, dr = 0.002, rmax = 160.0;
    int M = (int)std::round((rmax - r0) / dr);
    double h2_12 = dr * dr / 12.0;
    std::vector<double> u(M + 1, 0.0);
    u[0] = 0.0; u[1] = 1e-12;
    double fp0 = 1.0 - h2_12 * ((r0 > 0.0) ? V(r0 + 1e-6) : V(0.0));
    double fp1 = 1.0 - h2_12 * V(r0 + dr);
    int nb = 0;
    for (int i = 1; i < M; ++i) {
        double r = r0 + i * dr;
        double fc = 2.0 + 10.0 * h2_12 * V(r);
        double fp2 = 1.0 - h2_12 * V(r + dr);
        double un = (fc * u[i] - fp0 * u[i-1]) / fp2;
        if (u[i] * un < 0.0) ++nb;
        u[i+1] = un;
        fp0 = fp1; fp1 = fp2;
    }
    double up = (25*u[M] - 48*u[M-1] + 36*u[M-2] - 16*u[M-3] + 3*u[M-4]) / (12.0 * dr);
    double a = (r0 + M * dr) - u[M] / up;
    double inv_a = 1.0 / a;
    double norm = (std::fabs(a) > 1e6) ? u[M] : (-a * up);
    double re = (std::fabs(a) > 1e6) ? 2.0 * r0 : 2.0 * (r0 - r0*r0/a + r0*r0*r0/(3.0*a*a));
    double xi = 0.0;
    double vmin = 1e9;
    for (int i = 0; i < M; ++i) {
        double r1 = r0 + i * dr, r2 = r1 + dr;
        if (r1 <= 4.0) vmin = std::min(vmin, (i == 0 && r0 > 0.0) ? V(r0 + 1e-6) : V(r1));
        double u1 = u[i] / norm, u2 = u[i+1] / norm;
        double q1 = (std::fabs(a) > 1e6) ? 1.0 : (1.0 - r1 / a);
        double q2 = (std::fabs(a) > 1e6) ? 1.0 : (1.0 - r2 / a);
        re += dr * ((q1*q1 - u1*u1) + (q2*q2 - u2*u2));
        if (r2 <= 1.0) xi += 0.5 * dr * (u1*u1 + u2*u2);
    }
    std::cout << std::fixed << std::setprecision(6);
    std::cout << "CALIB2B pot=" << pot_name << " p1=" << p1 << " p2=" << p2
              << " inv_a=" << inv_a << " a=" << (std::fabs(a) > 1e5 ? 1e5 : a)
              << " re=" << re << " xi_in=" << xi << " De=" << (-vmin) << " nb=" << nb << "\n";
    return 0;
}

struct PairJastrow {
    double r0 = 0.0, rmax = 60.0, dr = 0.002, inv_dr = 500.0;
    int M = 0;
    double Et = -0.0025, kappa0 = 0.05, gamma = 0.15, p0 = 0.0, w = 1.0, k2_at_0 = 0.0;
    std::vector<double> g0, L0, Vtab;

    void build_u0(const Potential &V, double Et_in) {
        r0 = V.r0; Et = Et_in;
        kappa0 = std::sqrt(std::max(1e-12, -Et));
        dr = 0.002; inv_dr = 1.0 / dr; rmax = 60.0;
        M = static_cast<int>(std::round((rmax - r0) / dr));
        rmax = r0 + M * dr;
        g0.assign(M + 1, 0.0); L0.assign(M + 1, 0.0); Vtab.assign(M + 1, 0.0);
        std::vector<double> k2(M + 1);
        for (int i = 0; i <= M; ++i) {
            double r = r0 + i * dr;
            double vr = (i == 0 && r0 > 0.0) ? V(r0 + 1e-6) : V(r);
            Vtab[i] = vr;
            k2[i] = Et - vr;
        }
        k2_at_0 = k2[0];
        double h2_12 = dr * dr / 12.0;
        g0[0] = -1e9; L0[0] = 1e9;
        double u_prev = 0.0, u_curr = 1.0;
        g0[1] = 0.0;
        for (int i = 1; i < M; ++i) {
            double fp0 = 1.0 + h2_12 * k2[i - 1];
            double fc1 = 2.0 - 10.0 * h2_12 * k2[i];
            double fp2 = 1.0 + h2_12 * k2[i + 1];
            double u_next = (fc1 * u_curr - fp0 * u_prev) / fp2;
            if (u_next <= 0.0) {
                std::cerr << "FATAL: u0 node at i=" << i << " r=" << (r0 + (i+1)*dr) << " Et=" << Et << "\n";
                std::exit(2);
            }
            double rat = u_next / u_curr;
            g0[i + 1] = g0[i] + std::log(rat);
            L0[i] = (u_next - u_prev) / (2.0 * dr * u_curr)
                  + (dr / 12.0) * (k2[i + 1] * rat - k2[i - 1] * (u_prev / u_curr));
            u_prev = 1.0 / rat;
            u_curr = 1.0;
        }
        L0[M] = kappa0;
        int iref = std::min(M, std::max(2, static_cast<int>(2.0 / dr)));
        double shift = g0[iref];
        for (int i = 1; i <= M; ++i) g0[i] -= shift;
    }

    inline void eval_h(double r, double &h, double &hp, double &hpp) const {
        double x = r - r0, x2 = x * x, s2 = x2 + w * w;
        double s = std::sqrt(s2), is = 1.0 / s, is3 = is / s2, is5 = is3 / s2;
        double h1 = -gamma * x2 * is;
        double h1p = -gamma * x * (2.0 * is - x2 * is3);
        double h1pp = -gamma * (2.0 * is - 5.0 * x2 * is3 + 3.0 * x2 * x2 * is5);
        double h2 = -p0 * std::log(s);
        double h2p = -p0 * x / s2;
        double h2pp = -p0 * (w * w - x2) / (s2 * s2);
        h = h1 + h2; hp = h1p + h2p; hpp = h1pp + h2pp;
    }

    inline bool eval(double r, double &f, double &fp, double &eps2, double &Vr) const {
        if (r <= r0 + 1e-6) return false;
        double h, hp, hpp;
        eval_h(r, h, hp, hpp);
        double g0v, L0v, Vr_tail_corr = 0.0;
        if (r < rmax - 2.0 * dr) {
            double t = (r - r0) * inv_dr;
            int i = static_cast<int>(t);
            if (i < 1) {
                double dx = r - r0;
                g0v = g0[1] + std::log(dx * inv_dr);
                L0v = 1.0 / dx - (1.0 / 3.0) * k2_at_0 * dx;
                Vr = Vtab[0];
            } else {
                double frac = t - i;
                g0v = g0[i] + frac * (g0[i + 1] - g0[i]);
                L0v = L0[i] + frac * (L0[i + 1] - L0[i]);
                Vr = Vtab[i] + frac * (Vtab[i + 1] - Vtab[i]);
            }
        } else {
            double dx = r - rmax;
            g0v = g0[M] + kappa0 * dx;
            L0v = kappa0;
            double r2 = r * r;
            Vr = -16.0 / (r2 * r2 * r2);
            Vr_tail_corr = Vr;
        }
        f = g0v - std::log(r) + h;
        fp = L0v - 1.0 / r + hp;
        eps2 = Et - 2.0 * L0v * hp - hpp - hp * hp + Vr_tail_corr;
        return true;
    }
};

struct alignas(64) Walker {
    double pos[3 * MAX_N];
    double F[3 * MAX_N];
    double logpsi = 0.0, EL = 0.0, Vint = 0.0;
    int fw_head = 0;
    float hist_RN[MAX_FW], hist_V[MAX_FW], hist_rmin[MAX_FW], hist_rmean[MAX_FW];
};

static inline bool eval_walker(const PairJastrow &J, int N, Walker &w) {
    for (int k = 0; k < 3 * N; ++k) w.F[k] = 0.0;
    double logp = 0.0, sum_eps2 = 0.0, sum_fp2_twice = 0.0, Vtot = 0.0;
    for (int i = 0; i < N; ++i) {
        double xi = w.pos[3*i], yi = w.pos[3*i+1], zi = w.pos[3*i+2];
        for (int j = i + 1; j < N; ++j) {
            double dx = xi - w.pos[3*j], dy = yi - w.pos[3*j+1], dz = zi - w.pos[3*j+2];
            double r = std::sqrt(dx*dx + dy*dy + dz*dz);
            double f, fp, eps2, vr;
            if (!J.eval(r, f, fp, eps2, vr)) return false;
            logp += f; sum_eps2 += eps2; sum_fp2_twice += 2.0 * fp * fp; Vtot += vr;
            double fac = fp / r;
            double fx = fac * dx, fy = fac * dy, fz = fac * dz;
            w.F[3*i] += fx; w.F[3*i+1] += fy; w.F[3*i+2] += fz;
            w.F[3*j] -= fx; w.F[3*j+1] -= fy; w.F[3*j+2] -= fz;
        }
    }
    double sum_F2 = 0.0;
    for (int k = 0; k < 3 * N; ++k) sum_F2 += w.F[k] * w.F[k];
    w.logpsi = logp;
    w.EL = sum_eps2 - 0.5 * (sum_F2 - sum_fp2_twice);
    w.Vint = Vtot;
    return std::isfinite(w.EL) && std::isfinite(w.logpsi);
}

static inline void recenter(int N, Walker &w) {
    double cx = 0, cy = 0, cz = 0;
    for (int i = 0; i < N; ++i) { cx += w.pos[3*i]; cy += w.pos[3*i+1]; cz += w.pos[3*i+2]; }
    double invN = 1.0 / N;
    cx *= invN; cy *= invN; cz *= invN;
    for (int i = 0; i < N; ++i) { w.pos[3*i] -= cx; w.pos[3*i+1] -= cy; w.pos[3*i+2] -= cz; }
}

static inline void geom_obs(int N, const Walker &w, double &RN, double &rmin, double &rmean) {
    double sum_r2 = 0.0, sum_r = 0.0;
    rmin = 1e9;
    int np = N * (N - 1) / 2;
    for (int i = 0; i < N; ++i) {
        for (int j = i + 1; j < N; ++j) {
            double dx = w.pos[3*i] - w.pos[3*j], dy = w.pos[3*i+1] - w.pos[3*j+1], dz = w.pos[3*i+2] - w.pos[3*j+2];
            double r2 = dx*dx + dy*dy + dz*dz, r = std::sqrt(r2);
            sum_r2 += r2; sum_r += r;
            if (r < rmin) rmin = r;
        }
    }
    RN = std::sqrt(2.0 * sum_r2 / N);
    rmean = sum_r / np;
}

static void init_config(int N, Walker &w, double d_init, std::mt19937_64 &rng) {
    std::normal_distribution<double> nd(0.0, 1.0);
    for (int attempt = 0; attempt < 5000; ++attempt) {
        double rad = d_init * std::pow((double)N, 1.0 / 3.0) * 0.9;
        for (int i = 0; i < 3 * N; ++i) w.pos[i] = rad * nd(rng);
        recenter(N, w);
        double rmin = 1e9;
        for (int i = 0; i < N; ++i)
            for (int j = i + 1; j < N; ++j) {
                double dx = w.pos[3*i]-w.pos[3*j], dy = w.pos[3*i+1]-w.pos[3*j+1], dz = w.pos[3*i+2]-w.pos[3*j+2];
                rmin = std::min(rmin, std::sqrt(dx*dx+dy*dy+dz*dz));
            }
        if (rmin > d_init) break;
    }
}

static std::pair<double, double> run_vmc(const PairJastrow &J, int N, int nsteps, uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> nd(0.0, 1.0);
    std::uniform_real_distribution<double> ud(0.0, 1.0);
    Walker cur, prop;
    init_config(N, cur, std::max(0.8, J.r0 + 0.35), rng);
    eval_walker(J, N, cur);
    double step = 0.45;
    int acc = 0, nmeas = 0, therm = nsteps / 4;
    double sumE = 0.0, sumE2 = 0.0;
    for (int s = 0; s < nsteps; ++s) {
        for (int k = 0; k < 3 * N; ++k) prop.pos[k] = cur.pos[k] + step * nd(rng);
        if (eval_walker(J, N, prop)) {
            double dlog = 2.0 * (prop.logpsi - cur.logpsi);
            if (dlog >= 0.0 || std::log(ud(rng)) < dlog) { cur = prop; ++acc; }
        }
        if ((s + 1) % 200 == 0 && s < therm) {
            double rate = acc / 200.0;
            if (rate > 0.55) step *= 1.15; else if (rate < 0.35) step *= 0.85;
            acc = 0;
        }
        if (s >= therm) { sumE += cur.EL; sumE2 += cur.EL * cur.EL; ++nmeas; }
        if (s % 50 == 0) recenter(N, cur);
    }
    double mean = sumE / nmeas;
    double var = std::max(0.0, sumE2 / nmeas - mean * mean);
    return {mean, std::sqrt(var / std::max(1, nmeas / 20))};
}

int main(int argc, char **argv) {
    if (argc >= 4 && std::string(argv[1]) == "--calib2b") {
        double p2 = (argc > 4) ? std::stod(argv[4]) : 0.0;
        return run_calib2b(argv[2], std::stod(argv[3]), p2);
    }
    if (argc < 4) {
        std::cerr << "Usage: dmc_nbody <pot_name> <param1> <N> [tau] [nwalkers] [nblocks] [nsteps_blk] [fw_steps] [out_prefix] [param2]\n";
        return 1;
    }
    std::string pot_name = argv[1];
    double param1 = std::stod(argv[2]);
    int N = std::stoi(argv[3]);
    double tau = (argc > 4) ? std::stod(argv[4]) : 0.015;
    int target_walkers = (argc > 5) ? std::stoi(argv[5]) : 1400;
    int nblocks = (argc > 6) ? std::stoi(argv[6]) : 45;
    int steps_per_block = (argc > 7) ? std::stoi(argv[7]) : 30;
    int fw_steps = std::min(MAX_FW, (argc > 8) ? std::stoi(argv[8]) : 60);
    std::string out_prefix = (argc > 9) ? argv[9] : "";
    double param2 = (argc > 10) ? std::stod(argv[10]) : 0.0;

    Potential pot;
    pot.init(pot_name, param1, param2);

    double Et_2b = -0.0025;
    PairJastrow J;
    J.build_u0(pot, Et_2b);
    J.w = 1.0; J.p0 = 0.0;

    std::vector<std::pair<double, double>> cands;
    double nscale = std::max(1.0, (double)(N - 2) * 0.5);
    for (double dg : {0.015, 0.03, 0.05, 0.08, 0.12, 0.18, 0.26, 0.38, 0.55, 0.80, 1.2}) {
        for (double p0v : {-0.3, 0.0, 0.3, 0.6}) {
            cands.push_back({J.kappa0 + dg / nscale, p0v});
        }
    }
    std::vector<double> cand_E(cands.size(), 1e9);
    #pragma omp parallel for schedule(dynamic)
    for (int ci = 0; ci < (int)cands.size(); ++ci) {
        PairJastrow Jloc = J;
        Jloc.gamma = cands[ci].first;
        Jloc.p0 = cands[ci].second;
        auto [em, es] = run_vmc(Jloc, N, 8000, 1000007ULL + 7919ULL * ci);
        cand_E[ci] = em;
    }
    int best_i = 0;
    for (int ci = 1; ci < (int)cands.size(); ++ci)
        if (cand_E[ci] < cand_E[best_i]) best_i = ci;
    J.gamma = cands[best_i].first;
    J.p0 = cands[best_i].second;
    auto [E_vmc, err_vmc] = run_vmc(J, N, 30000, 424242ULL);

    std::vector<Walker> walkers(target_walkers), next_walkers;
    next_walkers.reserve((int)(1.5 * target_walkers));

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(987654321ULL + 1315423911ULL * (tid + 1));
        std::normal_distribution<double> nd(0.0, 1.0);
        std::uniform_real_distribution<double> ud(0.0, 1.0);
        Walker prop;
        #pragma omp for schedule(static)
        for (int wi = 0; wi < target_walkers; ++wi) {
            init_config(N, walkers[wi], std::max(0.8, pot.r0 + 0.35), rng);
            eval_walker(J, N, walkers[wi]);
            double step = 0.45;
            for (int s = 0; s < 300; ++s) {
                for (int k = 0; k < 3 * N; ++k) prop.pos[k] = walkers[wi].pos[k] + step * nd(rng);
                if (eval_walker(J, N, prop)) {
                    double dlog = 2.0 * (prop.logpsi - walkers[wi].logpsi);
                    if (dlog >= 0.0 || std::log(ud(rng)) < dlog) walkers[wi] = prop;
                }
                if (s % 40 == 0) recenter(N, walkers[wi]);
            }
            double RN, rmin, rmean;
            geom_obs(N, walkers[wi], RN, rmin, rmean);
            walkers[wi].fw_head = 0;
            for (int f = 0; f < fw_steps; ++f) {
                walkers[wi].hist_RN[f] = (float)RN;
                walkers[wi].hist_V[f] = (float)walkers[wi].Vint;
                walkers[wi].hist_rmin[f] = (float)rmin;
                walkers[wi].hist_rmean[f] = (float)rmean;
            }
        }
    }

    double E_T = E_vmc, E_est = E_vmc, E_cut = std::max(5.0, 1.0 / std::sqrt(tau));
    double R_hist_max = std::max(20.0, 4.5 * std::pow((double)N, 0.85));
    const int NBINS = 1000;
    double dR = R_hist_max / NBINS, inv_dR = 1.0 / dR;
    std::vector<double> hist_pure(NBINS, 0.0), hist_mix(NBINS, 0.0), hist_V_pure(NBINS, 0.0), hist_rmin_pure(NBINS, 0.0);
    double pure_cnt = 0.0, mix_cnt = 0.0, pure_R2 = 0.0, pure_R = 0.0, pure_rmin = 0.0, pure_rmean = 0.0, pure_V = 0.0;

    int eq_blocks = std::max(25, nblocks / 3), total_blocks = eq_blocks + nblocks;
    std::vector<double> blk_Emix, blk_Eg;
    std::mt19937_64 master_rng(20261230ULL + 31 * N);
    int nthreads = omp_get_max_threads();
    std::vector<std::mt19937_64> trngs(nthreads);
    for (int t = 0; t < nthreads; ++t) trngs[t].seed(master_rng() ^ (0x9e3779b97f4a7c15ULL * (t + 1)));

    auto scale_drift = [&](const double *F, double *vbar) {
        double F2 = 0.0;
        for (int k = 0; k < 3 * N; ++k) F2 += F[k] * F[k];
        double fac = (F2 * tau > 1e-8) ? ((std::sqrt(1.0 + 2.0 * F2 * tau) - 1.0) / (F2 * tau)) : 1.0;
        for (int k = 0; k < 3 * N; ++k) vbar[k] = fac * F[k];
    };

    double sum_acc = 0.0, sum_prop = 0.0;
    std::vector<double> E_old_arr, E_new_arr, weights;

    for (int blk = 0; blk < total_blocks; ++blk) {
        double blk_E_sum = 0.0, blk_E_cnt = 0.0, blk_Eg_sum = 0.0;
        for (int st = 0; st < steps_per_block; ++st) {
            int nw = (int)walkers.size();
            E_old_arr.resize(nw); E_new_arr.resize(nw); weights.resize(nw);
            double step_dr2_acc = 0.0, step_dr2_prop = 0.0;
            int step_acc = 0;
            double sqt = std::sqrt(tau);

            #pragma omp parallel reduction(+:step_dr2_acc, step_dr2_prop, step_acc)
            {
                int tid = omp_get_thread_num();
                auto &rng = trngs[tid];
                std::normal_distribution<double> nd(0.0, 1.0);
                std::uniform_real_distribution<double> ud(0.0, 1.0);
                double v_old[3 * MAX_N], v_new[3 * MAX_N];
                Walker prop;
                #pragma omp for schedule(static)
                for (int wi = 0; wi < nw; ++wi) {
                    Walker &w = walkers[wi];
                    E_old_arr[wi] = w.EL;
                    scale_drift(w.F, v_old);
                    double dr2_p = 0.0;
                    for (int k = 0; k < 3 * N; ++k) {
                        double dp = tau * v_old[k] + sqt * nd(rng);
                        prop.pos[k] = w.pos[k] + dp;
                        dr2_p += dp * dp;
                    }
                    step_dr2_prop += dr2_p;
                    if (eval_walker(J, N, prop)) {
                        scale_drift(prop.F, v_new);
                        double g_fwd = 0.0, g_bwd = 0.0;
                        for (int k = 0; k < 3 * N; ++k) {
                            double df = prop.pos[k] - w.pos[k] - tau * v_old[k];
                            double db = w.pos[k] - prop.pos[k] - tau * v_new[k];
                            g_fwd += df * df; g_bwd += db * db;
                        }
                        double log_acc = 2.0 * (prop.logpsi - w.logpsi) + (g_fwd - g_bwd) / (2.0 * tau);
                        if (log_acc >= 0.0 || std::log(ud(rng)) < log_acc) {
                            std::memcpy(w.pos, prop.pos, 3 * N * sizeof(double));
                            std::memcpy(w.F, prop.F, 3 * N * sizeof(double));
                            w.logpsi = prop.logpsi; w.EL = prop.EL; w.Vint = prop.Vint;
                            step_dr2_acc += dr2_p; ++step_acc;
                        }
                    }
                    recenter(N, w);
                    E_new_arr[wi] = w.EL;
                }
            }
            sum_acc += step_acc; sum_prop += nw;
            double tau_eff = tau * std::max(0.2, step_dr2_acc / std::max(1e-30, step_dr2_prop));
            double W_tot = 0.0;
            bool measure = (blk >= eq_blocks);
            for (int wi = 0; wi < nw; ++wi) {
                double E1 = std::clamp(E_old_arr[wi], E_est - E_cut, E_est + E_cut);
                double E2 = std::clamp(E_new_arr[wi], E_est - E_cut, E_est + E_cut);
                double wt = std::exp(-tau_eff * (0.5 * (E1 + E2) - E_T));
                weights[wi] = wt; W_tot += wt;

                Walker &w = walkers[wi];
                double RN, rmin, rmean;
                geom_obs(N, w, RN, rmin, rmean);
                int slot = w.fw_head;
                if (measure) {
                    double pRN = w.hist_RN[slot], pV = w.hist_V[slot], prmin = w.hist_rmin[slot], prmean = w.hist_rmean[slot];
                    int b_p = static_cast<int>(pRN * inv_dR);
                    if (b_p >= 0 && b_p < NBINS) {
                        hist_pure[b_p] += 1.0; hist_V_pure[b_p] += pV; hist_rmin_pure[b_p] += prmin;
                    }
                    pure_R2 += pRN * pRN; pure_R += pRN; pure_rmin += prmin; pure_rmean += prmean; pure_V += pV; pure_cnt += 1.0;
                    int b_m = static_cast<int>(RN * inv_dR);
                    if (b_m >= 0 && b_m < NBINS) hist_mix[b_m] += 1.0;
                    mix_cnt += 1.0;
                }
                w.hist_RN[slot] = (float)RN; w.hist_V[slot] = (float)w.Vint;
                w.hist_rmin[slot] = (float)rmin; w.hist_rmean[slot] = (float)rmean;
                w.fw_head = (slot + 1) % fw_steps;
                blk_E_sum += E2; blk_E_cnt += 1.0;
            }
            blk_Eg_sum += E_T - std::log(W_tot / nw) / tau_eff;

            next_walkers.clear();
            std::uniform_real_distribution<double> ud(0.0, 1.0);
            for (int wi = 0; wi < nw; ++wi) {
                int mult = std::min(4, static_cast<int>(weights[wi] + ud(master_rng)));
                for (int c = 0; c < mult; ++c) next_walkers.push_back(walkers[wi]);
            }
            if (next_walkers.empty()) next_walkers = walkers;
            walkers.swap(next_walkers);
            E_T = E_est - std::log((double)walkers.size() / (double)target_walkers) / (10.0 * tau_eff);
        }
        double bm = blk_E_sum / blk_E_cnt, bg = blk_Eg_sum / steps_per_block;
        if (blk < eq_blocks) E_est = 0.7 * E_est + 0.3 * bm;
        else {
            blk_Emix.push_back(bm); blk_Eg.push_back(bg);
            E_est = std::accumulate(blk_Emix.begin(), blk_Emix.end(), 0.0) / blk_Emix.size();
        }
    }

    auto stats = [](const std::vector<double> &v) -> std::pair<double, double> {
        double m = std::accumulate(v.begin(), v.end(), 0.0) / v.size(), s2 = 0.0;
        for (double x : v) s2 += (x - m) * (x - m);
        return {m, std::sqrt(s2 / (v.size() * (v.size() - 1)))};
    };
    auto [Em_mean, Em_err] = stats(blk_Emix);
    auto [Eg_mean, Eg_err] = stats(blk_Eg);

    std::cout << std::fixed << std::setprecision(6);
    std::cout << "SUMMARY pot=" << pot_name << " param=" << param1 << " N=" << N
              << " tau=" << tau << " acc=" << (sum_acc / sum_prop)
              << " Evmc=" << E_vmc << " Emix=" << Em_mean << "+-" << Em_err
              << " Eg=" << Eg_mean << "+-" << Eg_err
              << " R_rms=" << std::sqrt(pure_R2 / pure_cnt) << " R_avg=" << (pure_R / pure_cnt)
              << " rmin=" << (pure_rmin / pure_cnt) << " rmean=" << (pure_rmean / pure_cnt)
              << " Vavg=" << (pure_V / pure_cnt) << std::endl;

    if (!out_prefix.empty()) {
        std::ofstream fh(out_prefix + "_hist.dat");
        fh << std::setprecision(10);
        fh << "# pot=" << pot_name << " param=" << param1 << " N=" << N << " E=" << Em_mean << " E_err=" << Em_err << "\n";
        fh << "# R  P_pure(R)  P_mix(R)  V_cond(R)  rmin_cond(R)  counts_pure\n";
        for (int b = 0; b < NBINS; ++b) {
            double R = (b + 0.5) * dR;
            double pp = hist_pure[b] / (pure_cnt * dR);
            double pm = hist_mix[b] / (mix_cnt * dR);
            double vc = (hist_pure[b] > 0.5) ? (hist_V_pure[b] / hist_pure[b]) : 0.0;
            double rc = (hist_pure[b] > 0.5) ? (hist_rmin_pure[b] / hist_pure[b]) : 0.0;
            fh << R << " " << pp << " " << pm << " " << vc << " " << rc << " " << hist_pure[b] << "\n";
        }
    }
    return 0;
}
