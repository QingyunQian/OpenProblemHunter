// First-principles 1D3V Relativistic Electrostatic Esirkepov-TSC PIC code
// for EDR Debye-scale streaming instabilities (Buneman & Electron Two-Stream) up to physical
// mass ratio mu = 1836 and frequency ratio tau = 50 (PC-006660).
//
// Physics: Longitudinal electrostatic modes along guide field B_x = B0 (d/dy = d/dz = 0).
//   Ampere's law with equilibrium curl-B current J0 = <J_x>: dE_x/dt = -(J_x - <J_x>),
//   which preserves exact Gauss's law dE_x/dx = rho to machine precision (~1e-14)
//   with zero spurious 1D DC plasma oscillation and no light-wave CFL bottleneck
//   (stability governed strictly by w_pe * dt <= 0.15 and particle CFL v_max * dt < dx).
//
// Units: c = 1, m_e = 1, e = 1, eps0 = 1, mu0 = 1, n0 = 1 (d_e = 1, w_pe0 = 1).
// Build: g++ -O3 -march=native -std=c++17 pic1d_edr.cpp -o pic1d_edr

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>

static constexpr double PI = 3.1415926535897932384626433832795;

struct Params1D {
    std::string mode = "buneman"; // "buneman", "twostream", or "noise"
    double mu = 1836.0;
    double tau = 10.0;
    double beta_e = 1.0 / 6.0;
    double Ti_Te = 5.0;
    double alpha = 1.0;        // drift parameter u_d / v_Ae -> beta_d = (alpha/tau)/sqrt(1+(alpha/tau)^2)
    double Lx_de = 0.0;        // if > 0: fixed box in d_e (tests finite-EDR geometric cutoff!)
    double n_lam = 8.0;        // box length in fastest wavelengths when Lx_de <= 0
    double dx_over_lDe = 0.5;
    double wpe_dt = 0.12;
    double t_end_wpe = 400.0;
    int ppc = 256;
    int min_nx = 64;
    int max_nx = 2048;
    uint64_t seed = 101;
    std::string out_json = "edr1d.json";
};

struct P1D {
    double x, ux, uy, uz, w;
};

inline void tsc1d(double pos, int &i0, double w[3]) {
    i0 = static_cast<int>(std::floor(pos + 0.5));
    double d = pos - static_cast<double>(i0);
    double a = 0.5 - d;
    double b = 0.5 + d;
    w[0] = 0.5 * a * a;
    w[1] = 0.75 - d * d;
    w[2] = 0.5 * b * b;
}

inline void sample_mj(double theta, std::mt19937_64 &rng, double &ux, double &uy, double &uz) {
    if (theta < 1e-3) {
        std::normal_distribution<double> nd(0.0, std::sqrt(theta));
        ux = nd(rng); uy = nd(rng); uz = nd(rng);
        return;
    }
    std::uniform_real_distribution<double> ud(0.0, 1.0);
    double c1 = 1.0, c2 = 1.25 * 1.5 * theta, c3 = 0.75 * 1.5 * 2.5 * theta * theta;
    double csum = c1 + c2 + c3;
    std::gamma_distribution<double> g1(1.5, theta), g2(2.5, theta), g3(3.5, theta);
    double u_mag = 0.0;
    while (true) {
        double r = ud(rng) * csum;
        double E = (r < c1) ? g1(rng) : ((r < c1 + c2) ? g2(rng) : g3(rng));
        double lhs = (1.0 + E) * std::sqrt(1.0 + 0.5 * E);
        double rhs = 1.0 + 1.25 * E + 0.75 * E * E;
        if (ud(rng) * rhs <= lhs) {
            u_mag = std::sqrt(E * (E + 2.0));
            break;
        }
    }
    double costh = 2.0 * ud(rng) - 1.0;
    double sinth = std::sqrt(std::max(0.0, 1.0 - costh * costh));
    double phi = 2.0 * PI * ud(rng);
    ux = u_mag * sinth * std::cos(phi);
    uy = u_mag * sinth * std::sin(phi);
    uz = u_mag * costh;
}

inline void boost_x(double beta_x, std::mt19937_64 &rng, double &ux, double &uy, double &uz) {
    if (std::abs(beta_x) < 1e-12) return;
    double gam_b = 1.0 / std::sqrt(1.0 - beta_x * beta_x);
    double gam = std::sqrt(1.0 + ux * ux + uy * uy + uz * uz);
    std::uniform_real_distribution<double> ud(0.0, 1.0);
    if (-(beta_x * ux / gam) > ud(rng)) ux = -ux;
    ux = gam_b * (ux + beta_x * gam);
}

int main(int argc, char **argv) {
    Params1D P;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next_d = [&]() { return std::stod(argv[++i]); };
        auto next_i = [&]() { return std::stoi(argv[++i]); };
        if (a == "--mode") P.mode = argv[++i];
        else if (a == "--mu") P.mu = next_d();
        else if (a == "--tau") P.tau = next_d();
        else if (a == "--beta_e") P.beta_e = next_d();
        else if (a == "--Ti_Te") P.Ti_Te = next_d();
        else if (a == "--alpha") P.alpha = next_d();
        else if (a == "--Lx_de") P.Lx_de = next_d();
        else if (a == "--n_lam") P.n_lam = next_d();
        else if (a == "--dx_lDe") P.dx_over_lDe = next_d();
        else if (a == "--wpe_dt") P.wpe_dt = next_d();
        else if (a == "--tend") P.t_end_wpe = next_d();
        else if (a == "--ppc") P.ppc = next_i();
        else if (a == "--seed") P.seed = static_cast<uint64_t>(std::stoll(argv[++i]));
        else if (a == "--out") P.out_json = argv[++i];
    }

    const double B0 = 1.0 / P.tau;
    const double vAe = 1.0 / P.tau;
    const double vAi = 1.0 / (P.tau * std::sqrt(P.mu));
    const double E_ai = B0 * vAi;
    const double E_ae = B0 * vAe;
    const double U_B = 0.5 * B0 * B0;

    const double gam_d = std::sqrt(1.0 + (P.alpha / P.tau) * (P.alpha / P.tau));
    const double beta_d = (P.alpha / P.tau) / gam_d;
    const double Te = 0.5 * P.beta_e / (P.tau * P.tau);
    const double Ti = P.Ti_Te * Te;
    const double lDe = std::sqrt(Te);

    // Fastest wavelength estimate: 2*pi * beta_d * gam_d^(3/2)
    const double lam_est = 2.0 * PI * std::max(beta_d, lDe) * std::pow(gam_d, 1.5);
    const double Lx = (P.Lx_de > 0.0) ? P.Lx_de : (P.n_lam * lam_est);
    int nx = static_cast<int>(std::round(Lx / (P.dx_over_lDe * lDe)));
    nx = std::max(P.min_nx, std::min(P.max_nx, (nx + 1) & ~1));
    const double dx = Lx / nx;
    // Particle CFL: max speed after wave trapping can reach ~2.5*beta_d + 6*lDe; keep v_max * dt <= 0.4 * dx
    const double v_max = std::min(1.0, 2.5 * beta_d + 6.0 * lDe);
    const double dt = std::min(P.wpe_dt, 0.4 * dx / std::max(v_max, 1e-9));
    const int n_steps = static_cast<int>(std::ceil(P.t_end_wpe / dt));

    std::vector<double> Ex(nx, 0.0), Jx(nx, 0.0), rho(nx, 0.0);
    const size_t N = static_cast<size_t>(nx) * P.ppc;
    const double wp = dx / P.ppc;
    std::vector<P1D> ions(N), elecs(N);

    std::mt19937_64 rng(P.seed);
    std::uniform_real_distribution<double> ud(0.0, 1.0);
    for (int ic = 0; ic < nx; ++ic) {
        size_t base = static_cast<size_t>(ic) * P.ppc;
        for (int k = 0; k < P.ppc; ++k) {
            double x = (ic + ud(rng)) * dx;
            double uix, uiy, uiz, uex, uey, uez;
            sample_mj(Ti / P.mu, rng, uix, uiy, uiz);
            sample_mj(Te, rng, uex, uey, uez);
            if (P.mode == "buneman") {
                boost_x(beta_d, rng, uex, uey, uez);
            } else if (P.mode == "twostream") {
                double sgn = (k % 2 == 0) ? +1.0 : -1.0;
                boost_x(sgn * beta_d, rng, uex, uey, uez);
            }
            ions[base + k] = {x, uix, uiy, uiz, wp};
            elecs[base + k] = {x, uex, uey, uez, wp};
        }
    }

    auto push_species = [&](std::vector<P1D> &pts, double q, double m) {
        const double inv_dx = 1.0 / dx;
        const double inv_dt = 1.0 / dt;
        const double qdtm = q * dt / m;
        const double fx_pref = -q * wp * inv_dt;
        for (size_t ip = 0; ip < pts.size(); ++ip) {
            P1D &p = pts[ip];
            double x0 = p.x;
            int ii, ih;
            double wi[3], wh[3];
            tsc1d(x0 * inv_dx, ii, wi);
            tsc1d(x0 * inv_dx - 0.5, ih, wh);
            double ex = 0.0;
            for (int a = 0; a < 3; ++a) {
                int idx_h = ih + a - 1;
                if (idx_h < 0) idx_h += nx;
                else if (idx_h >= nx) idx_h -= nx;
                ex += wh[a] * Ex[idx_h];
            }
            // Exact relativistic 1D longitudinal kick (B_x || x does not alter u_x or gamma!)
            double uxn = p.ux + qdtm * ex;
            double ign = 1.0 / std::sqrt(1.0 + uxn * uxn + p.uy * p.uy + p.uz * p.uz);
            double vx = uxn * ign;
            double x1 = x0 + dt * vx;

            int ii1; double wi1[3];
            tsc1d(x1 * inv_dx, ii1, wi1);
            double S0[5] = {0.0, wi[0], wi[1], wi[2], 0.0};
            double S1[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
            int sh = ii1 - ii;
            for (int k = 0; k < 3; ++k) {
                int a = k + 1 + sh;
                if (a >= 0 && a < 5) S1[a] = wi1[k];
            }
            double cum = 0.0;
            for (int a = 0; a < 4; ++a) {
                cum += (S1[a] - S0[a]);
                if (cum != 0.0) {
                    int idx_x = ii + a - 2;
                    while (idx_x < 0) idx_x += nx;
                    while (idx_x >= nx) idx_x -= nx;
                    Jx[idx_x] += fx_pref * cum;
                }
            }
            if (x1 < 0.0) x1 += Lx;
            else if (x1 >= Lx) x1 -= Lx;
            p.x = x1; p.ux = uxn;
        }
    };

    auto gauss_res = [&]() {
        std::fill(rho.begin(), rho.end(), 0.0);
        const double inv_dx = 1.0 / dx;
        auto dep = [&](const std::vector<P1D> &pts, double q) {
            for (const auto &p : pts) {
                int ii; double wi[3];
                tsc1d(p.x * inv_dx, ii, wi);
                for (int a = 0; a < 3; ++a) {
                    int idx = (ii + a - 1) % nx; if (idx < 0) idx += nx;
                    rho[idx] += q * p.w * inv_dx * wi[a];
                }
            }
        };
        dep(ions, +1.0); dep(elecs, -1.0);
        double mr = 0.0;
        for (int i = 0; i < nx; ++i) {
            int im = (i == 0) ? (nx - 1) : (i - 1);
            double divE = (Ex[i] - Ex[im]) * inv_dx;
            mr = std::max(mr, std::abs(divE - rho[i]));
        }
        return mr;
    };

    auto total_energy = [&]() {
        double E_em = 0.0;
        for (int i = 0; i < nx; ++i) E_em += 0.5 * Ex[i] * Ex[i] * dx;
        double E_k = 0.0;
        for (const auto &p : ions) {
            double u2 = p.ux * p.ux + p.uy * p.uy + p.uz * p.uz;
            E_k += p.w * P.mu * (u2 / (1.0 + std::sqrt(1.0 + u2)));
        }
        for (const auto &p : elecs) {
            double u2 = p.ux * p.ux + p.uy * p.uy + p.uz * p.uz;
            E_k += p.w * (u2 / (1.0 + std::sqrt(1.0 + u2)));
        }
        return E_em + E_k;
    };

    const double K_e0 = (P.mode == "noise") ? (0.5 * Te) : (gam_d - 1.0);
    const double E_tot0 = total_energy();

    double WE_peak_UB = 0.0, WE_peak_Ke = 0.0;
    double WE_late_UB = 0.0, WE_late_Ke = 0.0;
    double t_peak = 0.0;
    double max_gauss = 0.0, max_rel_dE = 0.0;
    int n_late = 0;
    int diag_every = std::max(1, n_steps / 250);
    std::vector<double> Ex_at_peak(nx, 0.0);

    for (int step = 1; step <= n_steps; ++step) {
        std::fill(Jx.begin(), Jx.end(), 0.0);
        push_species(ions, +1.0, P.mu);
        push_species(elecs, -1.0, 1.0);
        double j_mean = 0.0;
        for (int i = 0; i < nx; ++i) j_mean += Jx[i];
        j_mean /= nx;
        for (int i = 0; i < nx; ++i) Ex[i] -= dt * (Jx[i] - j_mean);

        if (step % diag_every == 0 || step == n_steps) {
            double t_wpe = step * dt;
            double we = 0.0;
            for (int i = 0; i < nx; ++i) we += 0.5 * Ex[i] * Ex[i];
            we /= nx;
            if (we / U_B > WE_peak_UB) {
                WE_peak_UB = we / U_B;
                WE_peak_Ke = (K_e0 > 0) ? (we / K_e0) : 0.0;
                t_peak = t_wpe;
                Ex_at_peak = Ex;
            }
            if (t_wpe >= 0.5 * P.t_end_wpe) {
                WE_late_UB += we / U_B;
                WE_late_Ke += (K_e0 > 0) ? (we / K_e0) : 0.0;
                n_late++;
            }
            if (step == n_steps || step % (diag_every * 50) == 0) {
                max_gauss = std::max(max_gauss, gauss_res());
                max_rel_dE = std::max(max_rel_dE, std::abs(total_energy() - E_tot0) / E_tot0);
            }
        }
    }

    // Single DFT on Ex_at_peak at end of run (O(nx^2) once -> < 1 ms!)
    double WE_deb_peak_UB = 0.0, k_peak_lDe = 0.0, best_p = 0.0;
    int best_m = 1;
    for (int m = 1; m <= nx / 2; ++m) {
        double k = 2.0 * PI * m / Lx;
        double re = 0.0, im = 0.0;
        for (int i = 0; i < nx; ++i) {
            double ang = -2.0 * PI * m * i / nx;
            re += Ex_at_peak[i] * std::cos(ang);
            im += Ex_at_peak[i] * std::sin(ang);
        }
        double pm = (m == nx / 2 ? 1.0 : 2.0) * 0.5 * (re * re + im * im) / (static_cast<double>(nx) * nx);
        if (pm > best_p) { best_p = pm; best_m = m; }
        if (k * lDe >= 0.05 && k * lDe <= 1.5) WE_deb_peak_UB += pm / U_B;
    }
    k_peak_lDe = (2.0 * PI * best_m / Lx) * lDe;
    if (n_late > 0) { WE_late_UB /= n_late; WE_late_Ke /= n_late; }

    std::ofstream ofs(P.out_json);
    ofs << std::setprecision(10);
    ofs << "{\n";
    ofs << "  \"mode\": \"" << P.mode << "\",\n";
    ofs << "  \"mu\": " << P.mu << ",\n";
    ofs << "  \"tau\": " << P.tau << ",\n";
    ofs << "  \"beta_e\": " << P.beta_e << ",\n";
    ofs << "  \"Ti_Te\": " << P.Ti_Te << ",\n";
    ofs << "  \"alpha\": " << P.alpha << ",\n";
    ofs << "  \"Lx_de\": " << Lx << ",\n";
    ofs << "  \"nx\": " << nx << ",\n";
    ofs << "  \"ppc\": " << P.ppc << ",\n";
    ofs << "  \"dx_over_lDe\": " << dx / lDe << ",\n";
    ofs << "  \"wpe_dt\": " << dt << ",\n";
    ofs << "  \"n_steps\": " << n_steps << ",\n";
    ofs << "  \"max_gauss_residual\": " << max_gauss << ",\n";
    ofs << "  \"max_rel_dE\": " << max_rel_dE << ",\n";
    ofs << "  \"gamma_Lorentz\": " << gam_d << ",\n";
    ofs << "  \"t_peak_wpe\": " << t_peak << ",\n";
    ofs << "  \"k_peak_lDe\": " << k_peak_lDe << ",\n";
    ofs << "  \"WE_peak_UB\": " << WE_peak_UB << ",\n";
    ofs << "  \"WE_peak_Ke\": " << WE_peak_Ke << ",\n";
    ofs << "  \"WE_deb_peak_UB\": " << WE_deb_peak_UB << ",\n";
    ofs << "  \"WE_late_UB\": " << WE_late_UB << ",\n";
    ofs << "  \"WE_late_Ke\": " << WE_late_Ke << ",\n";
    ofs << "  \"dE2_peak_Eai2\": " << (2.0 * WE_peak_UB * U_B / (E_ai * E_ai)) << ",\n";
    ofs << "  \"dE2_peak_Eae2\": " << (2.0 * WE_peak_UB * U_B / (E_ae * E_ae)) << "\n";
    ofs << "}\n";
    ofs.close();

    std::printf("1D[%s] mu=%.0f tau=%.1f Lx/de=%.2f nx=%d dt=%.3f | gauss=%.2e dE=%.2e | WE_pk/UB=%.4e WE_pk/Ke=%.4e dE2/Eai2=%.4e k*lD=%.3f t_pk=%.1f\n",
                P.mode.c_str(), P.mu, P.tau, Lx, nx, dt, max_gauss, max_rel_dE,
                WE_peak_UB, WE_peak_Ke, 2.0 * WE_peak_UB * U_B / (E_ai * E_ai), k_peak_lDe, t_peak);
    return 0;
}
