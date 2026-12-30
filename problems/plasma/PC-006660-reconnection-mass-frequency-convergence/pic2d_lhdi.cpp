// First-principles 2D3V Relativistic Electromagnetic Esirkepov-CIC PIC code
// for cross-field Lower-Hybrid Drift Instability (LHDI) wave power and anomalous drag
// across mu = 25..1836 and tau = 0.5..8 (PC-006660).
// Ultra-fast same-cell Esirkepov CIC with exact machine-precision Gauss conservation.
//
// Build: g++ -O3 -march=native -fopenmp -std=c++17 pic2d_lhdi.cpp -o pic2d_lhdi

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>
#include <omp.h>

static constexpr double PI = 3.1415926535897932384626433832795;

struct ParamsLH {
    double mu = 100.0;
    double tau = 2.0;
    double beta_e = 0.16;
    double Ti_Te = 1.25;
    double n_inf = 0.4;
    double lam_de = 1.0;      // electron-scale current layer => strong V_d / v_Ae ~ 0.11!
    double Lx_de = 12.0;
    double Lz_de = 12.0;
    double t_end_wLH = 24.0;
    int nx = 64;
    int nz = 64;
    int ppc = 64;
    double cfl = 0.45;
    double wpe_dt_max = 0.18;
    bool noise_ctrl = false;
    uint64_t seed = 77;
    int threads = 1;
    std::string out_json = "lhdi.json";
};

struct Particle {
    double x, z, ux, uy, uz, w;
};

inline int wrap_x(int i, int nx) {
    if (i < 0) return i + nx;
    if (i >= nx) return i - nx;
    return i;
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
        if (ud(rng) * rhs <= lhs) { u_mag = std::sqrt(E * (E + 2.0)); break; }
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

struct Grid {
    int nx, nz, stride;
    double dx, dz, Lx, Lz;
    std::vector<double> Ex, Ey, Ez, Bx, By, Bz, Jx, Jy, Jz, rho;

    Grid(int nx_, int nz_, double Lx_, double Lz_)
        : nx(nx_), nz(nz_), stride(nz_ + 1), dx(Lx_ / nx_), dz(Lz_ / nz_), Lx(Lx_), Lz(Lz_),
          Ex(nx_ * (nz_ + 1), 0.0), Ey(nx_ * (nz_ + 1), 0.0), Ez(nx_ * (nz_ + 1), 0.0),
          Bx(nx_ * (nz_ + 1), 0.0), By(nx_ * (nz_ + 1), 0.0), Bz(nx_ * (nz_ + 1), 0.0),
          Jx(nx_ * (nz_ + 1), 0.0), Jy(nx_ * (nz_ + 1), 0.0), Jz(nx_ * (nz_ + 1), 0.0),
          rho(nx_ * (nz_ + 1), 0.0) {}

    void advance_B(double dt_half) {
        const double inv_dx = 1.0 / dx, inv_dz = 1.0 / dz;
        for (int i = 0; i < nx; ++i) {
            int ip = (i + 1 == nx) ? 0 : (i + 1);
            int off = i * stride, off_p = ip * stride;
            for (int j = 0; j < nz; ++j) {
                Bx[off + j] += dt_half * (Ey[off + j + 1] - Ey[off + j]) * inv_dz;
                By[off + j] -= dt_half * ((Ex[off + j + 1] - Ex[off + j]) * inv_dz -
                                          (Ez[off_p + j] - Ez[off + j]) * inv_dx);
            }
            for (int j = 1; j < nz; ++j) Bz[off + j] -= dt_half * (Ey[off_p + j] - Ey[off + j]) * inv_dx;
            Bz[off + 0] = 0.0; Bz[off + nz] = 0.0;
        }
    }

    void advance_E(double dt) {
        const double inv_dx = 1.0 / dx, inv_dz = 1.0 / dz;
        for (int i = 0; i < nx; ++i) {
            int im = (i == 0) ? (nx - 1) : (i - 1);
            int off = i * stride, off_m = im * stride;
            Ex[off + 0] = 0.0; Ex[off + nz] = 0.0;
            Ey[off + 0] = 0.0; Ey[off + nz] = 0.0;
            for (int j = 1; j < nz; ++j) {
                Ex[off + j] += dt * (-(By[off + j] - By[off + j - 1]) * inv_dz - Jx[off + j]);
                Ey[off + j] += dt * ((Bx[off + j] - Bx[off + j - 1]) * inv_dz -
                                     (Bz[off + j] - Bz[off_m + j]) * inv_dx - Jy[off + j]);
            }
            for (int j = 0; j < nz; ++j) Ez[off + j] += dt * ((By[off + j] - By[off_m + j]) * inv_dx - Jz[off + j]);
        }
    }

    double max_gauss_residual(const std::vector<Particle> &ions,
                              const std::vector<Particle> &elecs) {
        std::fill(rho.begin(), rho.end(), 0.0);
        const double inv_dx = 1.0 / dx, inv_dz = 1.0 / dz, inv_vol = inv_dx * inv_dz;
        auto dep = [&](const std::vector<Particle> &pts, double q) {
            for (const auto &p : pts) {
                double px = p.x * inv_dx, pz = p.z * inv_dz;
                int i0 = static_cast<int>(std::floor(px)), j0 = static_cast<int>(std::floor(pz));
                double fx = px - i0, fz = pz - j0;
                double wx[2] = {1.0 - fx, fx}, wz[2] = {1.0 - fz, fz};
                double qw = q * p.w * inv_vol;
                for (int a = 0; a < 2; ++a) {
                    int off = wrap_x(i0 + a, nx) * stride;
                    for (int b = 0; b < 2; ++b) {
                        int jj = j0 + b;
                        if (jj < 0) jj = -jj; else if (jj > nz) jj = 2 * nz - jj;
                        rho[off + jj] += qw * wx[a] * wz[b];
                    }
                }
            }
        };
        dep(ions, +1.0); dep(elecs, -1.0);
        double mr = 0.0;
        for (int i = 0; i < nx; ++i) {
            int im = (i == 0) ? (nx - 1) : (i - 1);
            int off = i * stride, off_m = im * stride;
            for (int j = 1; j < nz; ++j) {
                double divE = (Ex[off + j] - Ex[off_m + j]) * inv_dx + (Ez[off + j] - Ez[off + j - 1]) * inv_dz;
                mr = std::max(mr, std::abs(divE - rho[off + j]));
            }
        }
        return mr;
    }
};

void push_and_deposit_cic(std::vector<Particle> &pts, double q, double m, double dt,
                          const Grid &g,
                          std::vector<double> &Jx, std::vector<double> &Jy, std::vector<double> &Jz) {
    const double inv_dx = 1.0 / g.dx, inv_dz = 1.0 / g.dz, inv_dt = 1.0 / dt;
    const double qdt2m = 0.5 * q * dt / m;
    const double Lx = g.Lx, Lz = g.Lz;
    const int nx = g.nx, nz = g.nz, stride = g.stride;
    const size_t N = pts.size();
    const double * __restrict__ Ex = g.Ex.data(), * __restrict__ Ey = g.Ey.data(), * __restrict__ Ez = g.Ez.data();
    const double * __restrict__ Bx = g.Bx.data(), * __restrict__ By = g.By.data(), * __restrict__ Bz = g.Bz.data();
    double * __restrict__ Jxl = Jx.data(), * __restrict__ Jyl = Jy.data(), * __restrict__ Jzl = Jz.data();

    for (size_t ip = 0; ip < N; ++ip) {
        Particle &p = pts[ip];
        const double x0 = p.x, z0 = p.z;
        const double px0 = x0 * inv_dx, pz0 = z0 * inv_dz;
        const int i0 = static_cast<int>(px0), j0 = static_cast<int>(pz0);
        const double fx0 = px0 - i0, fz0 = pz0 - j0;
        const double wxi0 = 1.0 - fx0, wxi1 = fx0, wzi0 = 1.0 - fz0, wzi1 = fz0;

        const double pxh = px0 - 0.5, pzh = pz0 - 0.5;
        const int ih = static_cast<int>(std::floor(pxh)), jh = static_cast<int>(std::floor(pzh));
        const double wxh1 = pxh - ih, wxh0 = 1.0 - wxh1, wzh1 = pzh - jh, wzh0 = 1.0 - wzh1;

        const int oi0 = i0 * stride, oi1 = (i0 + 1 == nx ? 0 : i0 + 1) * stride;
        const int oh0 = (ih < 0 ? nx - 1 : ih) * stride, oh1 = (ih + 1 == nx ? 0 : ih + 1) * stride;
        const int ji0 = j0, ji1 = (j0 < nz ? j0 + 1 : nz);
        const int jh0 = (jh < 0 ? 0 : jh), jh1 = (jh + 1 >= nz ? nz - 1 : jh + 1);

        const double ey = wxi0 * (wzi0 * Ey[oi0 + ji0] + wzi1 * Ey[oi0 + ji1]) + wxi1 * (wzi0 * Ey[oi1 + ji0] + wzi1 * Ey[oi1 + ji1]);
        const double ex = wxh0 * (wzi0 * Ex[oh0 + ji0] + wzi1 * Ex[oh0 + ji1]) + wxh1 * (wzi0 * Ex[oh1 + ji0] + wzi1 * Ex[oh1 + ji1]);
        const double bz = wxh0 * (wzi0 * Bz[oh0 + ji0] + wzi1 * Bz[oh0 + ji1]) + wxh1 * (wzi0 * Bz[oh1 + ji0] + wzi1 * Bz[oh1 + ji1]);
        const double ez = wxi0 * (wzh0 * Ez[oi0 + jh0] + wzh1 * Ez[oi0 + jh1]) + wxi1 * (wzh0 * Ez[oi1 + jh0] + wzh1 * Ez[oi1 + jh1]);
        const double bx = wxi0 * (wzh0 * Bx[oi0 + jh0] + wzh1 * Bx[oi0 + jh1]) + wxi1 * (wzh0 * Bx[oi1 + jh0] + wzh1 * Bx[oi1 + jh1]);
        const double by = wxh0 * (wzh0 * By[oh0 + jh0] + wzh1 * By[oh0 + jh1]) + wxh1 * (wzh0 * By[oh1 + jh0] + wzh1 * By[oh1 + jh1]);

        const double uxm = p.ux + qdt2m * ex, uym = p.uy + qdt2m * ey, uzm = p.uz + qdt2m * ez;
        const double ig = 1.0 / std::sqrt(1.0 + uxm * uxm + uym * uym + uzm * uzm);
        const double tx = qdt2m * ig * bx, ty = qdt2m * ig * by, tz = qdt2m * ig * bz;
        const double sf = 2.0 / (1.0 + tx * tx + ty * ty + tz * tz);
        const double uxp = uxm + (uym * tz - uzm * ty), uyp = uym + (uzm * tx - uxm * tz), uzp = uzm + (uxm * ty - uym * tx);
        const double uxn = uxm + sf * (uyp * tz - uzp * ty) + qdt2m * ex;
        const double uyn = uym + sf * (uzp * tx - uxp * tz) + qdt2m * ey;
        double uzn = uzm + sf * (uxp * ty - uyp * tx) + qdt2m * ez;
        const double ign = 1.0 / std::sqrt(1.0 + uxn * uxn + uyn * uyn + uzn * uzn);
        const double vx = uxn * ign, vy = uyn * ign, vz = uzn * ign;

        double x1 = x0 + dt * vx, z1 = z0 + dt * vz;
        const double px1 = x1 * inv_dx, pz1 = z1 * inv_dz;
        const int i1 = static_cast<int>(std::floor(px1)), j1 = static_cast<int>(std::floor(pz1));
        const double fx1 = px1 - i1, fz1 = pz1 - j1;

        const double fx_pref = q * p.w * inv_dt * inv_dz;
        const double fz_pref = q * p.w * inv_dt * inv_dx;
        const double fy_pref = q * p.w * vy * inv_dx * inv_dz / 3.0;

        if (i1 == i0 && j1 == j0) {
            const double dfx = fx1 - fx0, dfz = fz1 - fz0;
            const double mx1 = 0.5 * (fx0 + fx1), mx0 = 1.0 - mx1;
            const double mz1 = 0.5 * (fz0 + fz1), mz0 = 1.0 - mz1;
            Jxl[oi0 + j0] += fx_pref * dfx * mz0;
            Jxl[oi0 + j0 + 1] += fx_pref * dfx * mz1;
            Jzl[oi0 + j0] += fz_pref * dfz * mx0;
            Jzl[oi1 + j0] += fz_pref * dfz * mx1;
            const double s1x0 = 1.0 - fx1, s1x1 = fx1, s1z0 = 1.0 - fz1, s1z1 = fz1;
            Jyl[oi0 + j0]     += fy_pref * (wxi0 * wzi0 + s1x0 * s1z0 + 0.5 * (wxi0 * s1z0 + s1x0 * wzi0));
            Jyl[oi0 + j0 + 1] += fy_pref * (wxi0 * wzi1 + s1x0 * s1z1 + 0.5 * (wxi0 * s1z1 + s1x0 * wzi1));
            Jyl[oi1 + j0]     += fy_pref * (wxi1 * wzi0 + s1x1 * s1z0 + 0.5 * (wxi1 * s1z0 + s1x1 * wzi0));
            Jyl[oi1 + j0 + 1] += fy_pref * (wxi1 * wzi1 + s1x1 * s1z1 + 0.5 * (wxi1 * s1z1 + s1x1 * wzi1));
        } else {
            double Sx0[4] = {0.0, wxi0, wxi1, 0.0}, Sz0[4] = {0.0, wzi0, wzi1, 0.0};
            double Sx1[4] = {0.0, 0.0, 0.0, 0.0}, Sz1[4] = {0.0, 0.0, 0.0, 0.0};
            const int dxs = i1 - i0, dzs = j1 - j0;
            if (1 + dxs >= 0 && 1 + dxs < 4) Sx1[1 + dxs] = 1.0 - fx1;
            if (2 + dxs >= 0 && 2 + dxs < 4) Sx1[2 + dxs] = fx1;
            if (1 + dzs >= 0 && 1 + dzs < 4) Sz1[1 + dzs] = 1.0 - fz1;
            if (2 + dzs >= 0 && 2 + dzs < 4) Sz1[2 + dzs] = fz1;
            double dSx[4], dSz[4], mx[4], mz[4];
            for (int k = 0; k < 4; ++k) {
                dSx[k] = Sx1[k] - Sx0[k]; dSz[k] = Sz1[k] - Sz0[k];
                mx[k] = 0.5 * (Sx0[k] + Sx1[k]); mz[k] = 0.5 * (Sz0[k] + Sz1[k]);
            }
            int ox4[4], jint4[4], jz3[3]; double sz3[3];
            for (int k = 0; k < 4; ++k) {
                ox4[k] = wrap_x(i0 + k - 1, nx) * stride;
                int jj = j0 + k - 1;
                if (jj < 0) jj = -jj; else if (jj > nz) jj = 2 * nz - jj;
                jint4[k] = jj;
            }
            for (int b = 0; b < 3; ++b) {
                int jj = j0 + b - 1;
                if (jj < 0) { jz3[b] = -1 - jj; sz3[b] = -1.0; }
                else if (jj >= nz) { jz3[b] = 2 * nz - 1 - jj; sz3[b] = -1.0; }
                else { jz3[b] = jj; sz3[b] = 1.0; }
            }
            double p_x[3], p_z[3];
            p_x[0] = -fx_pref * dSx[0]; p_x[1] = p_x[0] - fx_pref * dSx[1]; p_x[2] = p_x[1] - fx_pref * dSx[2];
            p_z[0] = -fz_pref * dSz[0]; p_z[1] = p_z[0] - fz_pref * dSz[1]; p_z[2] = p_z[1] - fz_pref * dSz[2];
            for (int a = 0; a < 3; ++a) if (p_x[a] != 0.0) {
                const int ox = ox4[a]; const double pxa = p_x[a];
                for (int b = 0; b < 4; ++b) if (mz[b] != 0.0) Jxl[ox + jint4[b]] += pxa * mz[b];
            }
            for (int a = 0; a < 4; ++a) {
                const int ox = ox4[a]; const double mxa = mx[a];
                if (mxa != 0.0) for (int b = 0; b < 3; ++b) if (p_z[b] != 0.0) Jzl[ox + jz3[b]] += sz3[b] * mxa * p_z[b];
                const double s0a = Sx0[a], s1a = Sx1[a];
                if (s0a != 0.0 || s1a != 0.0) for (int b = 0; b < 4; ++b) {
                    double wy = s0a * Sz0[b] + s1a * Sz1[b] + 0.5 * (s0a * Sz1[b] + s1a * Sz0[b]);
                    if (wy != 0.0) Jyl[ox + jint4[b]] += fy_pref * wy;
                }
            }
        }
        if (x1 < 0.0) x1 += Lx; else if (x1 >= Lx) x1 -= Lx;
        if (z1 < 0.0) { z1 = -z1; uzn = -uzn; } else if (z1 > Lz) { z1 = 2.0 * Lz - z1; uzn = -uzn; }
        p.x = x1; p.z = z1; p.ux = uxn; p.uy = uyn; p.uz = uzn;
    }
}

int main(int argc, char **argv) {
    ParamsLH P;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next_d = [&]() { return std::stod(argv[++i]); };
        auto next_i = [&]() { return std::stoi(argv[++i]); };
        if (a == "--mu") P.mu = next_d();
        else if (a == "--tau") P.tau = next_d();
        else if (a == "--beta_e") P.beta_e = next_d();
        else if (a == "--Ti_Te") P.Ti_Te = next_d();
        else if (a == "--n_inf") P.n_inf = next_d();
        else if (a == "--lam_de") P.lam_de = next_d();
        else if (a == "--Lx_de") P.Lx_de = next_d();
        else if (a == "--Lz_de") P.Lz_de = next_d();
        else if (a == "--tend_wLH") P.t_end_wLH = next_d();
        else if (a == "--nx") P.nx = next_i();
        else if (a == "--nz") P.nz = next_i();
        else if (a == "--ppc") P.ppc = next_i();
        else if (a == "--cfl") P.cfl = next_d();
        else if (a == "--wpe_dt") P.wpe_dt_max = next_d();
        else if (a == "--noise_ctrl") P.noise_ctrl = true;
        else if (a == "--seed") P.seed = static_cast<uint64_t>(std::stoll(argv[++i]));
        else if (a == "--threads") P.threads = next_i();
        else if (a == "--out") P.out_json = argv[++i];
    }

    const double B0 = 1.0 / P.tau, vAe = 1.0 / P.tau, vAi = 1.0 / (P.tau * std::sqrt(P.mu));
    const double E_ai = B0 * vAi, E_ae = B0 * vAe, U_B = 0.5 * B0 * B0;
    const double w_LH = 1.0 / std::sqrt(P.mu * (1.0 + P.tau * P.tau));
    const double Te = 0.5 * P.beta_e * B0 * B0, Ti = P.Ti_Te * Te, lDe = std::sqrt(Te);
    const double zc = 0.5 * P.Lz_de;

    Grid g(P.nx, P.nz, P.Lx_de, P.Lz_de);
    double dt = std::min(P.cfl / std::hypot(1.0 / g.dx, 1.0 / g.dz), P.wpe_dt_max);
    int n_steps = static_cast<int>(std::ceil((P.t_end_wLH / w_LH) / dt));
    int diag_every = std::max(1, n_steps / 40);

    auto n_prof = [&](double z) {
        if (P.noise_ctrl) return 1.0;
        double u = (z - zc) / P.lam_de, ch = std::cosh(u);
        return P.n_inf + (1.0 - P.n_inf) / (ch * ch);
    };
    auto dn_dz = [&](double z) {
        if (P.noise_ctrl) return 0.0;
        double u = (z - zc) / P.lam_de, ch = std::cosh(u);
        return -2.0 * (1.0 - P.n_inf) * std::tanh(u) / (P.lam_de * ch * ch);
    };
    auto By_prof = [&](double z) {
        return std::sqrt(B0 * B0 + 2.0 * (Ti + Te) * (1.0 - n_prof(z)));
    };

    for (int i = 0; i < P.nx; ++i)
        for (int j = 0; j < P.nz; ++j)
            g.By[i * g.stride + j] = By_prof((j + 0.5) * g.dz);

    std::vector<int> cell_cnt(P.nx * P.nz, 0);
    std::vector<size_t> cell_off(P.nx * P.nz + 1, 0);
    for (int cell = 0; cell < P.nx * P.nz; ++cell) {
        int cnt = std::max(1, static_cast<int>(std::llround(P.ppc * n_prof((cell % P.nz + 0.5) * g.dz))));
        cell_cnt[cell] = cnt; cell_off[cell + 1] = cell_off[cell] + cnt;
    }
    std::vector<Particle> ions(cell_off.back()), elecs(cell_off.back());

    double Vd_peak_vAe = 0.0;
    for (int j = 0; j < P.nz; ++j) {
        double z = (j + 0.5) * g.dz;
        Vd_peak_vAe = std::max(Vd_peak_vAe, std::abs(((Ti + Te) / (By_prof(z) * n_prof(z))) * dn_dz(z)) / vAe);
    }

    std::mt19937_64 rng(P.seed);
    std::uniform_real_distribution<double> ud(0.0, 1.0);
    for (int cell = 0; cell < P.nx * P.nz; ++cell) {
        int ic = cell / P.nz, jc = cell % P.nz;
        int cnt = cell_cnt[cell];
        double w_loc = n_prof((jc + 0.5) * g.dz) * g.dx * g.dz / cnt;
        size_t base = cell_off[cell];
        for (int k = 0; k < cnt; ++k) {
            double x = (ic + ud(rng)) * g.dx, z = (jc + ud(rng)) * g.dz;
            double n = n_prof(z), by = By_prof(z), dndz = dn_dz(z);
            double b_ix = std::max(-0.9, std::min(0.9, +Ti * dndz / (n * by)));
            double b_ex = std::max(-0.9, std::min(0.9, -Te * dndz / (n * by)));
            double uix, uiy, uiz, uex, uey, uez;
            sample_mj(Ti / P.mu, rng, uix, uiy, uiz); boost_x(b_ix, rng, uix, uiy, uiz);
            sample_mj(Te, rng, uex, uey, uez); boost_x(b_ex, rng, uex, uey, uez);
            ions[base + k] = {x, z, uix, uiy, uiz, w_loc};
            elecs[base + k] = {x, z, uex, uey, uez, w_loc};
        }
    }

    std::vector<double> ne_g(P.nx * (P.nz + 1), 0.0);
    double max_gauss = 0.0, dEx_rms_peak_Eai = 0.0, dEx_rms_peak_Eae = 0.0, WE_peak_UB = 0.0, drag_peak_Eai = 0.0, t_peak_wLH = 0.0;
    double dEx_rms_avg_Eai = 0.0, WE_avg_UB = 0.0; int n_avg = 0;
    double t0_wall = omp_get_wtime();

    for (int step = 1; step <= n_steps; ++step) {
        std::memset(g.Jx.data(), 0, g.Jx.size() * sizeof(double));
        std::memset(g.Jy.data(), 0, g.Jy.size() * sizeof(double));
        std::memset(g.Jz.data(), 0, g.Jz.size() * sizeof(double));
        push_and_deposit_cic(ions, +1.0, P.mu, dt, g, g.Jx, g.Jy, g.Jz);
        push_and_deposit_cic(elecs, -1.0, 1.0, dt, g, g.Jx, g.Jy, g.Jz);
        g.advance_B(0.5 * dt); g.advance_E(dt); g.advance_B(0.5 * dt);

        if (step % diag_every == 0 || step == n_steps) {
            std::fill(ne_g.begin(), ne_g.end(), 0.0);
            const double inv_dx = 1.0 / g.dx, inv_dz = 1.0 / g.dz, inv_vol = inv_dx * inv_dz;
            for (const auto &p : elecs) {
                double px = p.x * inv_dx, pz = p.z * inv_dz;
                int i0 = static_cast<int>(std::floor(px)), j0 = static_cast<int>(std::floor(pz));
                double fx = px - i0, fz = pz - j0;
                double wx[2] = {1.0 - fx, fx}, wz[2] = {1.0 - fz, fz};
                for (int a = 0; a < 2; ++a) {
                    int off = wrap_x(i0 + a, P.nx) * g.stride;
                    for (int b = 0; b < 2; ++b) {
                        int jj = j0 + b;
                        if (jj < 0) jj = -jj; else if (jj > P.nz) jj = 2 * P.nz - jj;
                        ne_g[off + jj] += p.w * inv_vol * wx[a] * wz[b];
                    }
                }
            }
            double best_rms = 0.0, best_drag = 0.0;
            for (int j = P.nz / 6; j <= 5 * P.nz / 6; ++j) {
                double ex_m = 0.0, ne_m = 0.0;
                for (int i = 0; i < P.nx; ++i) {
                    int im = (i == 0) ? (P.nx - 1) : (i - 1);
                    ex_m += 0.5 * (g.Ex[i * g.stride + j] + g.Ex[im * g.stride + j]);
                    ne_m += ne_g[i * g.stride + j];
                }
                ex_m /= P.nx; ne_m /= P.nx;
                double ex2 = 0.0, dn_de = 0.0;
                for (int i = 0; i < P.nx; ++i) {
                    int im = (i == 0) ? (P.nx - 1) : (i - 1);
                    double dex = 0.5 * (g.Ex[i * g.stride + j] + g.Ex[im * g.stride + j]) - ex_m;
                    double dne = ne_g[i * g.stride + j] - ne_m;
                    ex2 += dex * dex; dn_de += dne * dex;
                }
                double rms = std::sqrt(ex2 / P.nx);
                double drag = (ne_m > 1e-9) ? std::abs((dn_de / P.nx) / ne_m) : 0.0;
                if (rms > best_rms) best_rms = rms;
                if (drag > best_drag) best_drag = drag;
            }
            double t_wLH = step * dt * w_LH;
            if (t_wLH >= 2.0) {
                if (best_rms / E_ai > dEx_rms_peak_Eai) {
                    dEx_rms_peak_Eai = best_rms / E_ai; dEx_rms_peak_Eae = best_rms / E_ae;
                    WE_peak_UB = 0.5 * best_rms * best_rms / U_B; t_peak_wLH = t_wLH;
                }
                if (best_drag / E_ai > drag_peak_Eai) drag_peak_Eai = best_drag / E_ai;
                dEx_rms_avg_Eai += best_rms / E_ai;
                WE_avg_UB += 0.5 * best_rms * best_rms / U_B;
                n_avg++;
            }
            if (step == n_steps || step == n_steps / 2) max_gauss = std::max(max_gauss, g.max_gauss_residual(ions, elecs));
        }
    }
    if (n_avg > 0) { dEx_rms_avg_Eai /= n_avg; WE_avg_UB /= n_avg; }

    double wall_s = omp_get_wtime() - t0_wall;
    std::ofstream ofs(P.out_json);
    ofs << std::setprecision(10) << "{\n";
    ofs << "  \"mu\": " << P.mu << ", \"tau\": " << P.tau << ", \"beta_e\": " << P.beta_e << ", \"Ti_Te\": " << P.Ti_Te << ",\n";
    ofs << "  \"lam_de\": " << P.lam_de << ", \"Vd_peak_vAe\": " << Vd_peak_vAe << ", \"noise_ctrl\": " << (P.noise_ctrl ? "true" : "false") << ",\n";
    ofs << "  \"nx\": " << P.nx << ", \"nz\": " << P.nz << ", \"ppc\": " << P.ppc << ", \"dx_over_lDe\": " << g.dx / lDe << ", \"wpe_dt\": " << dt << ", \"n_steps\": " << n_steps << ",\n";
    ofs << "  \"wall_s\": " << wall_s << ", \"max_gauss_residual\": " << max_gauss << ", \"t_peak_wLH\": " << t_peak_wLH << ",\n";
    ofs << "  \"dEx_rms_peak_Eai\": " << dEx_rms_peak_Eai << ", \"dEx_rms_peak_Eae\": " << dEx_rms_peak_Eae << ",\n";
    ofs << "  \"WE_peak_UB\": " << WE_peak_UB << ", \"WE_avg_UB\": " << WE_avg_UB << ", \"drag_peak_Eai\": " << drag_peak_Eai << "\n";
    ofs << "}\n";
    ofs.close();

    std::printf("LHDI[%s] mu=%.0f tau=%.2f ppc=%d | wall=%.2fs gauss=%.2e | dEx/Eai=%.4f dEx/Eae=%.4f WE/UB=%.3e drag/Eai=%.4f t_pk=%.1f\n",
                P.noise_ctrl ? "noise" : "wave", P.mu, P.tau, P.ppc, wall_s, max_gauss,
                dEx_rms_peak_Eai, dEx_rms_peak_Eae, WE_peak_UB, drag_peak_Eai, t_peak_wLH);
    return 0;
}
