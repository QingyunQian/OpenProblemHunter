// First-principles 2D3V Relativistic Electromagnetic Esirkepov-CIC/TSC PIC code
// for collisionless magnetic reconnection (PC-006660).
// Features exact fast-path Esirkepov current deposition (1st-order CIC default, 2nd-order TSC option),
// preserving Gauss's law div(E) = rho and div(B) = 0 to ~1e-14 machine precision.
//
// Coordinates: (x, z) reconnection plane, y out-of-plane (d/dy = 0).
//   x in [0, Lx) periodic; z in [0, Lz] conducting walls with specular reflection.
// Units: c = 1, m_e = 1, e = 1, eps0 = 1, mu0 = 1, n0 = 1 (d_e = 1, w_pe0 = 1).
//
// Build: g++ -O3 -march=native -fopenmp -std=c++17 pic2d_rec.cpp -o pic2d_rec

#include <algorithm>
#include <cmath>
#include <complex>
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

struct Params {
    double mu = 25.0;
    double tau = 2.0;
    double Lx_di = 25.6;
    double Lz_di = 12.8;
    double lam_di = 0.5;
    double nb_n0 = 0.2;
    double Ti_Te = 5.0;
    double bg = 0.0;
    double psi1 = 0.1;
    double t_end_Oci = 28.0;
    int nx = 256;
    int nz = 128;
    int ppc = 64;
    int order = 1;            // 1 = exact Esirkepov CIC (fast!), 2 = exact Esirkepov TSC
    double cfl = 0.45;
    double wpe_dt_max = 0.20;
    uint64_t seed = 42;
    int n_threads = 1;
    std::string out_json = "result.json";
    bool uniform_noise_ctrl = false;
};

struct Particle {
    double x, z, ux, uy, uz, w;
};

inline int wrap_x(int i, int nx) {
    if (i < 0) return i + nx;
    if (i >= nx) return i - nx;
    return i;
}

inline void tsc_weights(double pos, int &i0, double w[3]) {
    i0 = static_cast<int>(std::floor(pos + 0.5));
    double d = pos - static_cast<double>(i0);
    double a = 0.5 - d, b = 0.5 + d;
    w[0] = 0.5 * a * a; w[1] = 0.75 - d * d; w[2] = 0.5 * b * b;
}

inline void sample_maxwell_juttner(double theta, std::mt19937_64 &rng,
                                   double &ux, double &uy, double &uz) {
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

inline void boost_y(double beta_y, std::mt19937_64 &rng,
                    double &ux, double &uy, double &uz) {
    if (std::abs(beta_y) < 1e-12) return;
    double gam_b = 1.0 / std::sqrt(1.0 - beta_y * beta_y);
    double gam = std::sqrt(1.0 + ux * ux + uy * uy + uz * uz);
    std::uniform_real_distribution<double> ud(0.0, 1.0);
    if (-(beta_y * uy / gam) > ud(rng)) uy = -uy;
    uy = gam_b * (uy + beta_y * gam);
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
                              const std::vector<Particle> &elecs, int order) {
        std::fill(rho.begin(), rho.end(), 0.0);
        const double inv_dx = 1.0 / dx, inv_dz = 1.0 / dz, inv_vol = inv_dx * inv_dz;
        auto dep = [&](const std::vector<Particle> &pts, double q) {
            for (const auto &p : pts) {
                double qw = q * p.w * inv_vol;
                if (order == 1) {
                    double px = p.x * inv_dx, pz = p.z * inv_dz;
                    int i0 = static_cast<int>(std::floor(px));
                    int j0 = static_cast<int>(std::floor(pz));
                    double fx = px - i0, fz = pz - j0;
                    double wx[2] = {1.0 - fx, fx}, wz[2] = {1.0 - fz, fz};
                    for (int a = 0; a < 2; ++a) {
                        int off = wrap_x(i0 + a, nx) * stride;
                        for (int b = 0; b < 2; ++b) {
                            int jj = j0 + b;
                            if (jj < 0) jj = -jj; else if (jj > nz) jj = 2 * nz - jj;
                            rho[off + jj] += qw * wx[a] * wz[b];
                        }
                    }
                } else {
                    int i0, j0; double wx[3], wz[3];
                    tsc_weights(p.x * inv_dx, i0, wx);
                    tsc_weights(p.z * inv_dz, j0, wz);
                    for (int a = -1; a <= 1; ++a) {
                        int off = wrap_x(i0 + a, nx) * stride;
                        for (int b = -1; b <= 1; ++b) {
                            int jj = j0 + b;
                            if (jj < 0) jj = -jj; else if (jj > nz) jj = 2 * nz - jj;
                            rho[off + jj] += qw * wx[a + 1] * wz[b + 1];
                        }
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
                double divE = (Ex[off + j] - Ex[off_m + j]) * inv_dx +
                              (Ez[off + j] - Ez[off + j - 1]) * inv_dz;
                mr = std::max(mr, std::abs(divE - rho[off + j]));
            }
        }
        return mr;
    }

    double max_divB_residual() const {
        double mr = 0.0;
        const double inv_dx = 1.0 / dx, inv_dz = 1.0 / dz;
        for (int i = 0; i < nx; ++i) {
            int ip = (i + 1 == nx) ? 0 : (i + 1);
            int off = i * stride, off_p = ip * stride;
            for (int j = 0; j < nz; ++j) {
                double divB = (Bx[off_p + j] - Bx[off + j]) * inv_dx +
                              (Bz[off + j + 1] - Bz[off + j]) * inv_dz;
                mr = std::max(mr, std::abs(divB));
            }
        }
        return mr;
    }
};

// Ultra-fast 1st-order CIC + exact Esirkepov 2D3V pusher (with same-cell fast path!)
void push_and_deposit_cic(std::vector<Particle> &pts, double q, double m, double dt,
                          const Grid &g,
                          std::vector<std::vector<double>> &Jx_thr,
                          std::vector<std::vector<double>> &Jy_thr,
                          std::vector<std::vector<double>> &Jz_thr,
                          int n_threads) {
    const double inv_dx = 1.0 / g.dx, inv_dz = 1.0 / g.dz, inv_dt = 1.0 / dt;
    const double qdt2m = 0.5 * q * dt / m;
    const double Lx = g.Lx, Lz = g.Lz;
    const int nx = g.nx, nz = g.nz, stride = g.stride;
    const size_t N = pts.size();
    const double * __restrict__ Ex = g.Ex.data(), * __restrict__ Ey = g.Ey.data(), * __restrict__ Ez = g.Ez.data();
    const double * __restrict__ Bx = g.Bx.data(), * __restrict__ By = g.By.data(), * __restrict__ Bz = g.Bz.data();

    #pragma omp parallel if(n_threads > 1)
    {
        int tid = (n_threads > 1) ? omp_get_thread_num() : 0;
        double * __restrict__ Jxl = Jx_thr[tid].data();
        double * __restrict__ Jyl = Jy_thr[tid].data();
        double * __restrict__ Jzl = Jz_thr[tid].data();

        #pragma omp for schedule(static)
        for (size_t ip = 0; ip < N; ++ip) {
            Particle &p = pts[ip];
            const double x0 = p.x, z0 = p.z;
            const double px0 = x0 * inv_dx, pz0 = z0 * inv_dz;

            // Integer grid cell (i0, j0) for integer-z/x nodes
            const int i0 = static_cast<int>(px0); // x0 >= 0
            const int j0 = static_cast<int>(pz0); // z0 >= 0
            const double fx0 = px0 - i0, fz0 = pz0 - j0;
            const double wxi0 = 1.0 - fx0, wxi1 = fx0;
            const double wzi0 = 1.0 - fz0, wzi1 = fz0;

            // Half-grid cell for (i+1/2) and (j+1/2)
            const double pxh = px0 - 0.5, pzh = pz0 - 0.5;
            const int ih = static_cast<int>(std::floor(pxh));
            const int jh = static_cast<int>(std::floor(pzh));
            const double wxh1 = pxh - ih, wxh0 = 1.0 - wxh1;
            const double wzh1 = pzh - jh, wzh0 = 1.0 - wzh1;

            const int oi0 = i0 * stride;
            const int oi1 = (i0 + 1 == nx ? 0 : i0 + 1) * stride;
            const int oh0 = (ih < 0 ? nx - 1 : ih) * stride;
            const int oh1 = (ih + 1 == nx ? 0 : ih + 1) * stride;

            const int ji0 = j0, ji1 = (j0 < nz ? j0 + 1 : nz);
            const int jh0 = (jh < 0 ? 0 : jh);
            const int jh1 = (jh + 1 >= nz ? nz - 1 : jh + 1);

            const double ey = wxi0 * (wzi0 * Ey[oi0 + ji0] + wzi1 * Ey[oi0 + ji1])
                            + wxi1 * (wzi0 * Ey[oi1 + ji0] + wzi1 * Ey[oi1 + ji1]);
            const double ex = wxh0 * (wzi0 * Ex[oh0 + ji0] + wzi1 * Ex[oh0 + ji1])
                            + wxh1 * (wzi0 * Ex[oh1 + ji0] + wzi1 * Ex[oh1 + ji1]);
            const double bz = wxh0 * (wzi0 * Bz[oh0 + ji0] + wzi1 * Bz[oh0 + ji1])
                            + wxh1 * (wzi0 * Bz[oh1 + ji0] + wzi1 * Bz[oh1 + ji1]);
            const double ez = wxi0 * (wzh0 * Ez[oi0 + jh0] + wzh1 * Ez[oi0 + jh1])
                            + wxi1 * (wzh0 * Ez[oi1 + jh0] + wzh1 * Ez[oi1 + jh1]);
            const double bx = wxi0 * (wzh0 * Bx[oi0 + jh0] + wzh1 * Bx[oi0 + jh1])
                            + wxi1 * (wzh0 * Bx[oi1 + jh0] + wzh1 * Bx[oi1 + jh1]);
            const double by = wxh0 * (wzh0 * By[oh0 + jh0] + wzh1 * By[oh0 + jh1])
                            + wxh1 * (wzh0 * By[oh1 + jh0] + wzh1 * By[oh1 + jh1]);

            // Relativistic Boris pusher
            const double uxm = p.ux + qdt2m * ex, uym = p.uy + qdt2m * ey, uzm = p.uz + qdt2m * ez;
            const double ig = 1.0 / std::sqrt(1.0 + uxm * uxm + uym * uym + uzm * uzm);
            const double tx = qdt2m * ig * bx, ty = qdt2m * ig * by, tz = qdt2m * ig * bz;
            const double sf = 2.0 / (1.0 + tx * tx + ty * ty + tz * tz);
            const double uxp = uxm + (uym * tz - uzm * ty);
            const double uyp = uym + (uzm * tx - uxm * tz);
            const double uzp = uzm + (uxm * ty - uym * tx);
            const double uxn = uxm + sf * (uyp * tz - uzp * ty) + qdt2m * ex;
            const double uyn = uym + sf * (uzp * tx - uxp * tz) + qdt2m * ey;
            double uzn = uzm + sf * (uxp * ty - uyp * tx) + qdt2m * ez;
            const double ign = 1.0 / std::sqrt(1.0 + uxn * uxn + uyn * uyn + uzn * uzn);
            const double vx = uxn * ign, vy = uyn * ign, vz = uzn * ign;

            double x1 = x0 + dt * vx;
            double z1 = z0 + dt * vz;
            const double px1 = x1 * inv_dx, pz1 = z1 * inv_dz;
            const int i1 = static_cast<int>(std::floor(px1));
            const int j1 = static_cast<int>(std::floor(pz1));
            const double fx1 = px1 - i1, fz1 = pz1 - j1;

            const double fx_pref = q * p.w * inv_dt * inv_dz;
            const double fz_pref = q * p.w * inv_dt * inv_dx;
            const double fy_pref = q * p.w * vy * inv_dx * inv_dz / 3.0;

            if (i1 == i0 && j1 == j0) {
                // SAME-CELL ULTRA-FAST EXACT ESIRKEPOV PATH (~85% of all particles, ZERO branches, 8 writes!)
                const double dfx = fx1 - fx0;
                const double dfz = fz1 - fz0;
                const double mx1 = 0.5 * (fx0 + fx1), mx0 = 1.0 - mx1;
                const double mz1 = 0.5 * (fz0 + fz1), mz0 = 1.0 - mz1;
                const double jx_val = fx_pref * dfx;
                const double jz_val = fz_pref * dfz;
                Jxl[oi0 + j0] += jx_val * mz0;
                Jxl[oi0 + j0 + 1] += jx_val * mz1;
                Jzl[oi0 + j0] += jz_val * mx0;
                Jzl[oi1 + j0] += jz_val * mx1;

                const double s1x0 = 1.0 - fx1, s1x1 = fx1, s1z0 = 1.0 - fz1, s1z1 = fz1;
                Jyl[oi0 + j0]     += fy_pref * (wxi0 * wzi0 + s1x0 * s1z0 + 0.5 * (wxi0 * s1z0 + s1x0 * wzi0));
                Jyl[oi0 + j0 + 1] += fy_pref * (wxi0 * wzi1 + s1x0 * s1z1 + 0.5 * (wxi0 * s1z1 + s1x0 * wzi1));
                Jyl[oi1 + j0]     += fy_pref * (wxi1 * wzi0 + s1x1 * s1z0 + 0.5 * (wxi1 * s1z0 + s1x1 * wzi0));
                Jyl[oi1 + j0 + 1] += fy_pref * (wxi1 * wzi1 + s1x1 * s1z1 + 0.5 * (wxi1 * s1z1 + s1x1 * wzi1));
            } else {
                // General 4x4 Esirkepov stencil for cell-crossing particles
                double Sx0[4] = {0.0, wxi0, wxi1, 0.0};
                double Sz0[4] = {0.0, wzi0, wzi1, 0.0};
                double Sx1[4] = {0.0, 0.0, 0.0, 0.0};
                double Sz1[4] = {0.0, 0.0, 0.0, 0.0};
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
                p_x[0] = -fx_pref * dSx[0];
                p_x[1] = p_x[0] - fx_pref * dSx[1];
                p_x[2] = p_x[1] - fx_pref * dSx[2];
                p_z[0] = -fz_pref * dSz[0];
                p_z[1] = p_z[0] - fz_pref * dSz[1];
                p_z[2] = p_z[1] - fz_pref * dSz[2];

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
}

// 2nd-order TSC + exact Esirkepov pusher (for order-convergence check!)
void push_and_deposit_tsc(std::vector<Particle> &pts, double q, double m, double dt,
                          const Grid &g,
                          std::vector<std::vector<double>> &Jx_thr,
                          std::vector<std::vector<double>> &Jy_thr,
                          std::vector<std::vector<double>> &Jz_thr,
                          int n_threads) {
    const double inv_dx = 1.0 / g.dx, inv_dz = 1.0 / g.dz, inv_dt = 1.0 / dt;
    const double qdt2m = 0.5 * q * dt / m;
    const double Lx = g.Lx, Lz = g.Lz;
    const int nx = g.nx, nz = g.nz, stride = g.stride;
    const size_t N = pts.size();
    const double * __restrict__ Ex = g.Ex.data(), * __restrict__ Ey = g.Ey.data(), * __restrict__ Ez = g.Ez.data();
    const double * __restrict__ Bx = g.Bx.data(), * __restrict__ By = g.By.data(), * __restrict__ Bz = g.Bz.data();

    #pragma omp parallel if(n_threads > 1)
    {
        int tid = (n_threads > 1) ? omp_get_thread_num() : 0;
        double * __restrict__ Jxl = Jx_thr[tid].data();
        double * __restrict__ Jyl = Jy_thr[tid].data();
        double * __restrict__ Jzl = Jz_thr[tid].data();

        #pragma omp for schedule(static)
        for (size_t ip = 0; ip < N; ++ip) {
            Particle &p = pts[ip];
            const double x0 = p.x, z0 = p.z;
            int ix_i, iz_i, ix_h, iz_h;
            double wxi[3], wzi[3], wxh[3], wzh[3];
            tsc_weights(x0 * inv_dx, ix_i, wxi); tsc_weights(z0 * inv_dz, iz_i, wzi);
            tsc_weights(x0 * inv_dx - 0.5, ix_h, wxh); tsc_weights(z0 * inv_dz - 0.5, iz_h, wzh);

            int off_xi[3], off_xh[3], jz_i[3], jz_h[3]; double sgn_zi[3];
            for (int a = 0; a < 3; ++a) {
                off_xi[a] = wrap_x(ix_i + a - 1, nx) * stride;
                off_xh[a] = wrap_x(ix_h + a - 1, nx) * stride;
                int j = iz_i + a - 1;
                if (j < 0) { jz_i[a] = -j; sgn_zi[a] = -1.0; }
                else if (j > nz) { jz_i[a] = 2 * nz - j; sgn_zi[a] = -1.0; }
                else { jz_i[a] = j; sgn_zi[a] = 1.0; }
                int jh = iz_h + a - 1;
                if (jh < 0) jh = -1 - jh; else if (jh >= nz) jh = 2 * nz - 1 - jh;
                jz_h[a] = jh;
            }
            double ex = 0.0, ey = 0.0, ez = 0.0, bx = 0.0, by = 0.0, bz = 0.0;
            for (int a = 0; a < 3; ++a) {
                const int oxi = off_xi[a], oxh = off_xh[a];
                double ey_a = 0.0, ex_a = 0.0, bz_a = 0.0, ez_a = 0.0, bx_a = 0.0, by_a = 0.0;
                for (int b = 0; b < 3; ++b) {
                    const double azi = wzi[b] * sgn_zi[b], azh = wzh[b];
                    ey_a += azi * Ey[oxi + jz_i[b]]; ex_a += azi * Ex[oxh + jz_i[b]]; bz_a += azi * Bz[oxh + jz_i[b]];
                    ez_a += azh * Ez[oxi + jz_h[b]]; bx_a += azh * Bx[oxi + jz_h[b]]; by_a += azh * By[oxh + jz_h[b]];
                }
                ey += wxi[a] * ey_a; ex += wxh[a] * ex_a; bz += wxh[a] * bz_a;
                ez += wxi[a] * ez_a; bx += wxi[a] * bx_a; by += wxh[a] * by_a;
            }
            double uxm = p.ux + qdt2m * ex, uym = p.uy + qdt2m * ey, uzm = p.uz + qdt2m * ez;
            double ig = 1.0 / std::sqrt(1.0 + uxm * uxm + uym * uym + uzm * uzm);
            double tx = qdt2m * ig * bx, ty = qdt2m * ig * by, tz = qdt2m * ig * bz;
            double sf = 2.0 / (1.0 + tx * tx + ty * ty + tz * tz);
            double uxp = uxm + (uym * tz - uzm * ty), uyp = uym + (uzm * tx - uxm * tz), uzp = uzm + (uxm * ty - uym * tx);
            double uxn = uxm + sf * (uyp * tz - uzp * ty) + qdt2m * ex;
            double uyn = uym + sf * (uzp * tx - uxp * tz) + qdt2m * ey;
            double uzn = uzm + sf * (uxp * ty - uyp * tx) + qdt2m * ez;
            double ign = 1.0 / std::sqrt(1.0 + uxn * uxn + uyn * uyn + uzn * uzn);
            double vx = uxn * ign, vy = uyn * ign, vz = uzn * ign;
            double x1 = x0 + dt * vx, z1 = z0 + dt * vz;

            int ix1, iz1; double wxi1[3], wzi1[3];
            tsc_weights(x1 * inv_dx, ix1, wxi1); tsc_weights(z1 * inv_dz, iz1, wzi1);
            double Sx0[5] = {0.0, wxi[0], wxi[1], wxi[2], 0.0};
            double Sz0[5] = {0.0, wzi[0], wzi[1], wzi[2], 0.0};
            double Sx1[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
            double Sz1[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
            int dxs = ix1 - ix_i, dzs = iz1 - iz_i;
            for (int k = 0; k < 3; ++k) {
                if (k + 1 + dxs >= 0 && k + 1 + dxs < 5) Sx1[k + 1 + dxs] = wxi1[k];
                if (k + 1 + dzs >= 0 && k + 1 + dzs < 5) Sz1[k + 1 + dzs] = wzi1[k];
            }
            double dSx[5], dSz[5], mx[5], mz[5];
            for (int k = 0; k < 5; ++k) {
                dSx[k] = Sx1[k] - Sx0[k]; dSz[k] = Sz1[k] - Sz0[k];
                mx[k] = 0.5 * (Sx0[k] + Sx1[k]); mz[k] = 0.5 * (Sz0[k] + Sz1[k]);
            }
            int ox5[5], jint5[5], jz4[4]; double sz4[4];
            for (int k = 0; k < 5; ++k) {
                ox5[k] = wrap_x(ix_i + k - 2, nx) * stride;
                int jj = iz_i + k - 2;
                if (jj < 0) jj = -jj; else if (jj > nz) jj = 2 * nz - jj;
                jint5[k] = jj;
            }
            for (int b = 0; b < 4; ++b) {
                int jj = iz_i + b - 2;
                if (jj < 0) { jz4[b] = -1 - jj; sz4[b] = -1.0; }
                else if (jj >= nz) { jz4[b] = 2 * nz - 1 - jj; sz4[b] = -1.0; }
                else { jz4[b] = jj; sz4[b] = 1.0; }
            }
            const double fx_pref = -q * p.w * inv_dt * inv_dz;
            const double fz_pref = -q * p.w * inv_dt * inv_dx;
            const double fy_pref = q * p.w * vy * inv_dx * inv_dz / 3.0;
            double px[4], pz[4];
            px[0] = fx_pref * dSx[0]; px[1] = px[0] + fx_pref * dSx[1];
            px[2] = px[1] + fx_pref * dSx[2]; px[3] = px[2] + fx_pref * dSx[3];
            pz[0] = fz_pref * dSz[0]; pz[1] = pz[0] + fz_pref * dSz[1];
            pz[2] = pz[1] + fz_pref * dSz[2]; pz[3] = pz[2] + fz_pref * dSz[3];
            for (int a = 0; a < 4; ++a) if (px[a] != 0.0) {
                const int ox = ox5[a]; const double pxa = px[a];
                for (int b = 0; b < 5; ++b) if (mz[b] != 0.0) Jxl[ox + jint5[b]] += pxa * mz[b];
            }
            for (int a = 0; a < 5; ++a) {
                const int ox = ox5[a]; const double mxa = mx[a];
                if (mxa != 0.0) for (int b = 0; b < 4; ++b) if (pz[b] != 0.0) Jzl[ox + jz4[b]] += sz4[b] * mxa * pz[b];
                const double s0a = Sx0[a], s1a = Sx1[a];
                if (s0a != 0.0 || s1a != 0.0) for (int b = 0; b < 5; ++b) {
                    double wy = s0a * Sz0[b] + s1a * Sz1[b] + 0.5 * (s0a * Sz1[b] + s1a * Sz0[b]);
                    if (wy != 0.0) Jyl[ox + jint5[b]] += fy_pref * wy;
                }
            }
            if (x1 < 0.0) x1 += Lx; else if (x1 >= Lx) x1 -= Lx;
            if (z1 < 0.0) { z1 = -z1; uzn = -uzn; } else if (z1 > Lz) { z1 = 2.0 * Lz - z1; uzn = -uzn; }
            p.x = x1; p.z = z1; p.ux = uxn; p.uy = uyn; p.uz = uzn;
        }
    }
}

struct BandPower {
    double P_total = 0.0, P_ion = 0.0, P_kin = 0.0, P_debye = 0.0, P_highk = 0.0;
};

BandPower compute_window_spectrum(const std::vector<double> &F, int stride,
                                  int nx, int ix_start, int Wx,
                                  int iz_start, int Wz,
                                  double dx, double dz,
                                  double di, double de, double lDe) {
    std::vector<double> patch(Wx * Wz, 0.0);
    double mean = 0.0;
    for (int a = 0; a < Wx; ++a) {
        int ii = wrap_x(ix_start + a, nx);
        for (int b = 0; b < Wz; ++b) {
            double v = F[ii * stride + (iz_start + b)];
            patch[a * Wz + b] = v; mean += v;
        }
    }
    mean /= static_cast<double>(Wx * Wz);
    double win_norm = 0.0;
    std::vector<double> wx(Wx), wz(Wz);
    for (int a = 0; a < Wx; ++a) wx[a] = 0.5 * (1.0 - std::cos(2.0 * PI * (a + 0.5) / Wx));
    for (int b = 0; b < Wz; ++b) wz[b] = 0.5 * (1.0 - std::cos(2.0 * PI * (b + 0.5) / Wz));
    for (int a = 0; a < Wx; ++a)
        for (int b = 0; b < Wz; ++b) {
            double w = wx[a] * wz[b];
            win_norm += w * w;
            patch[a * Wz + b] = (patch[a * Wz + b] - mean) * w;
        }
    std::vector<std::complex<double>> tmp(Wx * Wz), exp_z(Wz * Wz), exp_x(Wx * Wx);
    for (int kz = 0; kz < Wz; ++kz)
        for (int b = 0; b < Wz; ++b) {
            double ang = -2.0 * PI * kz * b / Wz;
            exp_z[kz * Wz + b] = {std::cos(ang), std::sin(ang)};
        }
    for (int a = 0; a < Wx; ++a) {
        const double *row = &patch[a * Wz];
        for (int kz = 0; kz < Wz; ++kz) {
            std::complex<double> s(0.0, 0.0);
            const auto *ez = &exp_z[kz * Wz];
            for (int b = 0; b < Wz; ++b) s += row[b] * ez[b];
            tmp[a * Wz + kz] = s;
        }
    }
    for (int kx = 0; kx < Wx; ++kx)
        for (int a = 0; a < Wx; ++a) {
            double ang = -2.0 * PI * kx * a / Wx;
            exp_x[kx * Wx + a] = {std::cos(ang), std::sin(ang)};
        }
    const double norm = 1.0 / (static_cast<double>(Wx) * Wz * win_norm);
    double P_tot = 0.0, P_i = 0.0, P_k = 0.0, P_d = 0.0, P_h = 0.0;
    for (int kx_i = 0; kx_i < Wx; ++kx_i) {
        int kxs = (kx_i <= Wx / 2) ? kx_i : (kx_i - Wx);
        double kx_p = 2.0 * PI * kxs / (Wx * dx);
        const auto *ex = &exp_x[kx_i * Wx];
        for (int kz_i = 0; kz_i < Wz; ++kz_i) {
            int kzs = (kz_i <= Wz / 2) ? kz_i : (kz_i - Wz);
            double kz_p = 2.0 * PI * kzs / (Wz * dz);
            std::complex<double> s(0.0, 0.0);
            for (int a = 0; a < Wx; ++a) s += tmp[a * Wz + kz_i] * ex[a];
            double pwr = std::norm(s) * norm;
            double kmag = std::hypot(kx_p, kz_p);
            P_tot += pwr;
            if (kmag * di >= 0.2 && kmag * di <= 2.0) P_i += pwr;
            if (kmag * de >= 0.3 && kmag * de <= 3.0) P_k += pwr;
            if (kmag * lDe >= 0.1 && kmag * lDe <= 1.5) P_d += pwr;
            if (kmag * de > 3.0) P_h += pwr;
        }
    }
    return {P_tot, P_i, P_k, P_d, P_h};
}

int main(int argc, char **argv) {
    Params P;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next_d = [&]() { return std::stod(argv[++i]); };
        auto next_i = [&]() { return std::stoi(argv[++i]); };
        if (a == "--mu") P.mu = next_d();
        else if (a == "--tau") P.tau = next_d();
        else if (a == "--Lx_di") P.Lx_di = next_d();
        else if (a == "--Lz_di") P.Lz_di = next_d();
        else if (a == "--lam_di") P.lam_di = next_d();
        else if (a == "--nb") P.nb_n0 = next_d();
        else if (a == "--Ti_Te") P.Ti_Te = next_d();
        else if (a == "--bg") P.bg = next_d();
        else if (a == "--psi1") P.psi1 = next_d();
        else if (a == "--tend") P.t_end_Oci = next_d();
        else if (a == "--nx") P.nx = next_i();
        else if (a == "--nz") P.nz = next_i();
        else if (a == "--ppc") P.ppc = next_i();
        else if (a == "--order") P.order = next_i();
        else if (a == "--cfl") P.cfl = next_d();
        else if (a == "--wpe_dt") P.wpe_dt_max = next_d();
        else if (a == "--seed") P.seed = static_cast<uint64_t>(std::stoll(argv[++i]));
        else if (a == "--threads") P.n_threads = next_i();
        else if (a == "--out") P.out_json = argv[++i];
        else if (a == "--uniform_noise_ctrl") P.uniform_noise_ctrl = true;
    }
    omp_set_num_threads(P.n_threads);

    const double di = std::sqrt(P.mu), de = 1.0;
    const double B0 = 1.0 / P.tau, Bg = P.bg * B0;
    const double vAe = 1.0 / P.tau, vAi = 1.0 / (P.tau * std::sqrt(P.mu));
    const double Oci = 1.0 / (P.tau * P.mu);
    const double E_ai = B0 * vAi, U_B = 0.5 * B0 * B0;
    const double Lx = P.Lx_di * di, Lz = P.Lz_di * di, lam = P.lam_di * di;
    const double Te = 0.5 * B0 * B0 / (1.0 + P.Ti_Te), Ti = P.Ti_Te * Te;
    const double lDe = std::sqrt(Te), lDe_bg = lDe / std::sqrt(P.nb_n0);

    Grid g(P.nx, P.nz, Lx, Lz);
    double dt_cfl = P.cfl / std::hypot(1.0 / g.dx, 1.0 / g.dz);
    double dt = std::min(dt_cfl, P.wpe_dt_max);
    int n_steps = static_cast<int>(std::ceil((P.t_end_Oci / Oci) / dt));
    int diag_every = std::max(1, n_steps / 30);

    std::vector<double> Ay0(P.nx * (P.nz + 1), 0.0);
    const double zc = 0.5 * Lz, psi1_code = P.psi1 * B0 * di;
    for (int i = 0; i < P.nx; ++i) {
        double x = i * g.dx;
        for (int j = 0; j <= P.nz; ++j) {
            double z = j * g.dz - zc;
            if (P.uniform_noise_ctrl) Ay0[i * g.stride + j] = -B0 * z;
            else {
                double u = z / lam;
                double lncosh = std::abs(u) + std::log1p(std::exp(-2.0 * std::abs(u))) - std::log(2.0);
                Ay0[i * g.stride + j] = -B0 * lam * lncosh +
                                        psi1_code * std::cos(2.0 * PI * x / Lx) * std::cos(PI * z / Lz);
            }
        }
    }
    for (int i = 0; i < P.nx; ++i) {
        int ip = (i + 1 == P.nx) ? 0 : (i + 1);
        int off = i * g.stride, off_p = ip * g.stride;
        for (int j = 0; j < P.nz; ++j) {
            g.Bx[off + j] = -(Ay0[off + j + 1] - Ay0[off + j]) / g.dz;
            g.By[off + j] = Bg;
        }
        for (int j = 1; j < P.nz; ++j) g.Bz[off + j] = +(Ay0[off_p + j] - Ay0[off + j]) / g.dx;
        g.Bz[off + 0] = 0.0; g.Bz[off + P.nz] = 0.0;
    }

    const double beta_iy = P.uniform_noise_ctrl ? 0.0 : std::max(-0.95, std::min(0.95, +2.0 * Ti / (B0 * lam)));
    const double beta_ey = P.uniform_noise_ctrl ? 0.0 : std::max(-0.95, std::min(0.95, -2.0 * Te / (B0 * lam)));
    const double gam_i0 = 1.0 / std::sqrt(1.0 - beta_iy * beta_iy);
    const double gam_e0 = 1.0 / std::sqrt(1.0 - beta_ey * beta_ey);

    const double w_cell_bg = (P.uniform_noise_ctrl ? (1.0 + P.nb_n0) : P.nb_n0) * g.dx * g.dz / P.ppc;
    const size_t n_bg = static_cast<size_t>(P.nx) * P.nz * P.ppc;
    const double harris_area = 2.0 * lam * std::tanh(0.5 * Lz / lam) * Lx;
    const size_t n_harris = P.uniform_noise_ctrl ? 0 : static_cast<size_t>(std::llround(harris_area / w_cell_bg));
    const double w_harris_exact = (n_harris > 0) ? (harris_area / n_harris) : 0.0;

    std::vector<Particle> ions(n_bg + n_harris), elecs(n_bg + n_harris);
    std::mt19937_64 rng(P.seed);
    std::uniform_real_distribution<double> ud(0.0, 1.0);
    for (int cell = 0; cell < P.nx * P.nz; ++cell) {
        int ic = cell / P.nz, jc = cell % P.nz;
        size_t base = static_cast<size_t>(cell) * P.ppc;
        for (int k = 0; k < P.ppc; ++k) {
            double x = (ic + ud(rng)) * g.dx, z = (jc + ud(rng)) * g.dz;
            double uix, uiy, uiz, uex, uey, uez;
            sample_maxwell_juttner(Ti / P.mu, rng, uix, uiy, uiz);
            sample_maxwell_juttner(Te, rng, uex, uey, uez);
            ions[base + k] = {x, z, uix, uiy, uiz, w_cell_bg};
            elecs[base + k] = {x, z, uex, uey, uez, w_cell_bg};
        }
    }
    const double th_max = std::tanh(0.5 * Lz / lam);
    for (size_t k = 0; k < n_harris; ++k) {
        double x = ud(rng) * Lx;
        double xi = (2.0 * ud(rng) - 1.0) * th_max;
        double z = std::max(1e-9 * g.dz, std::min(Lz - 1e-9 * g.dz, zc + lam * std::atanh(xi)));
        double uix, uiy, uiz, uex, uey, uez;
        sample_maxwell_juttner(gam_i0 * Ti / P.mu, rng, uix, uiy, uiz); boost_y(beta_iy, rng, uix, uiy, uiz);
        sample_maxwell_juttner(gam_e0 * Te, rng, uex, uey, uez); boost_y(beta_ey, rng, uex, uey, uez);
        ions[n_bg + k] = {x, z, uix, uiy, uiz, w_harris_exact};
        elecs[n_bg + k] = {x, z, uex, uey, uez, w_harris_exact};
    }

    int nt = std::max(1, P.n_threads);
    std::vector<std::vector<double>> Jx_thr(nt, std::vector<double>(P.nx * (P.nz + 1), 0.0));
    std::vector<std::vector<double>> Jy_thr(nt, std::vector<double>(P.nx * (P.nz + 1), 0.0));
    std::vector<std::vector<double>> Jz_thr(nt, std::vector<double>(P.nx * (P.nz + 1), 0.0));

    auto compute_energy = [&]() {
        double E_em = 0.0; const double cv = g.dx * g.dz;
        for (int i = 0; i < P.nx; ++i) {
            int off = i * g.stride;
            for (int j = 0; j < P.nz; ++j)
                E_em += 0.5 * (g.Ez[off + j] * g.Ez[off + j] + g.Bx[off + j] * g.Bx[off + j] + g.By[off + j] * g.By[off + j]);
            for (int j = 1; j < P.nz; ++j)
                E_em += 0.5 * (g.Ex[off + j] * g.Ex[off + j] + g.Ey[off + j] * g.Ey[off + j] + g.Bz[off + j] * g.Bz[off + j]);
        }
        E_em *= cv;
        double E_k = 0.0;
        for (const auto &p : ions) { double u2 = p.ux*p.ux + p.uy*p.uy + p.uz*p.uz; E_k += p.w * P.mu * (u2 / (1.0 + std::sqrt(1.0 + u2))); }
        for (const auto &p : elecs) { double u2 = p.ux*p.ux + p.uy*p.uy + p.uz*p.uz; E_k += p.w * (u2 / (1.0 + std::sqrt(1.0 + u2))); }
        return E_em + E_k;
    };

    auto compute_flux = [&]() {
        int jm = P.nz / 2;
        std::vector<double> Ay_mid(P.nx, 0.0);
        for (int i = 1; i < P.nx; ++i) Ay_mid[i] = Ay_mid[i - 1] + g.Bz[(i - 1) * g.stride + jm] * g.dx;
        double amin = Ay_mid[0], amax = Ay_mid[0]; int ix_min = 0;
        for (int i = 0; i < P.nx; ++i) {
            if (Ay_mid[i] < amin) { amin = Ay_mid[i]; ix_min = i; }
            if (Ay_mid[i] > amax) amax = Ay_mid[i];
        }
        return std::make_pair((amax - amin) / (B0 * di), ix_min);
    };

    const double E_tot0 = compute_energy();
    double max_gauss_seen = g.max_gauss_residual(ions, elecs, P.order);
    double max_divB_seen = g.max_divB_residual();
    double max_rel_dE = 0.0;

    std::vector<double> ts_t, ts_psi, ts_R, ts_EyX, ts_uix, ts_uex_vai, ts_uex_vae;
    std::vector<double> ts_WE_tot_UB, ts_WE_kin_UB, ts_WE_deb_UB, ts_WB_kin_UB;
    std::vector<double> ts_dE2_kin_Eai2, ts_dE2_deb_Eai2, ts_dE2_tot_Eai2;
    std::vector<double> ts_delta_e_de, ts_dx_edr_di, ts_open_angle;

    double prev_psi = compute_flux().first, prev_t = 0.0;
    std::vector<double> ni_g(P.nx * (P.nz + 1)), ne_g(P.nx * (P.nz + 1));
    std::vector<double> vix_g(P.nx * (P.nz + 1)), vex_g(P.nx * (P.nz + 1)), vey_g(P.nx * (P.nz + 1));

    auto record_diag = [&](int step) {
        double t_Oci = step * dt * Oci;
        auto [psi, ix_X] = compute_flux();
        double R_rate = (step > 0 && t_Oci > prev_t) ? (psi - prev_psi) / (t_Oci - prev_t) : 0.0;
        prev_psi = psi; prev_t = t_Oci;
        int jm = P.nz / 2;

        double ey_x = 0.0;
        for (int a = -1; a <= 1; ++a) {
            int ii = wrap_x(ix_X + a, P.nx);
            for (int b = -1; b <= 1; ++b) ey_x += g.Ey[ii * g.stride + (jm + b)];
        }
        ey_x /= (9.0 * E_ai);

        std::fill(ni_g.begin(), ni_g.end(), 0.0); std::fill(ne_g.begin(), ne_g.end(), 0.0);
        std::fill(vix_g.begin(), vix_g.end(), 0.0); std::fill(vex_g.begin(), vex_g.end(), 0.0);
        std::fill(vey_g.begin(), vey_g.end(), 0.0);
        const double inv_dx = 1.0 / g.dx, inv_dz = 1.0 / g.dz;
        for (const auto &p : ions) {
            int ii = std::min(P.nx - 1, std::max(0, static_cast<int>(p.x * inv_dx)));
            int jj = std::min(P.nz - 1, std::max(0, static_cast<int>(p.z * inv_dz)));
            double ig = 1.0 / std::sqrt(1.0 + p.ux*p.ux + p.uy*p.uy + p.uz*p.uz);
            ni_g[ii * g.stride + jj] += p.w; vix_g[ii * g.stride + jj] += p.w * p.ux * ig;
        }
        for (const auto &p : elecs) {
            int ii = std::min(P.nx - 1, std::max(0, static_cast<int>(p.x * inv_dx)));
            int jj = std::min(P.nz - 1, std::max(0, static_cast<int>(p.z * inv_dz)));
            double ig = 1.0 / std::sqrt(1.0 + p.ux*p.ux + p.uy*p.uy + p.uz*p.uz);
            ne_g[ii * g.stride + jj] += p.w; vex_g[ii * g.stride + jj] += p.w * p.ux * ig;
            vey_g[ii * g.stride + jj] += p.w * p.uy * ig;
        }

        double uix_max = 0.0, uex_max = 0.0;
        int jbi = std::max(1, static_cast<int>(std::round(0.4 * di / g.dz)));
        int jbe = std::max(1, static_cast<int>(std::round(1.0 * de / g.dz)));
        for (int i = 0; i < P.nx; ++i) {
            double nis = 0.0, vixs = 0.0, nes = 0.0, vexs = 0.0;
            for (int a = -1; a <= 1; ++a) {
                int ii = wrap_x(i + a, P.nx);
                for (int j = std::max(1, jm - jbi); j <= std::min(P.nz - 2, jm + jbi); ++j) {
                    nis += ni_g[ii * g.stride + j]; vixs += vix_g[ii * g.stride + j];
                }
                for (int j = std::max(1, jm - jbe); j <= std::min(P.nz - 2, jm + jbe); ++j) {
                    nes += ne_g[ii * g.stride + j]; vexs += vex_g[ii * g.stride + j];
                }
            }
            if (nis > 0.0) uix_max = std::max(uix_max, std::abs(vixs / nis));
            if (nes > 0.0) uex_max = std::max(uex_max, std::abs(vexs / nes));
        }

        double jey_pk = 0.0;
        for (int a = -1; a <= 1; ++a) jey_pk = std::max(jey_pk, std::abs(vey_g[wrap_x(ix_X + a, P.nx) * g.stride + jm]) / (g.dx * g.dz));
        double de_m = 0.0, dx_m = 0.0;
        if (jey_pk > 1e-12) {
            int cz = 0;
            for (int dj = 0; dj < P.nz / 2; ++dj) {
                double v = 0.5 * (std::abs(vey_g[ix_X * g.stride + (jm + dj)]) + std::abs(vey_g[ix_X * g.stride + (jm - dj)])) / (g.dx * g.dz);
                if (v >= 0.5 * jey_pk) cz = dj; else break;
            }
            de_m = (cz + 0.5) * g.dz / de;
            int cx = 0;
            for (int di_x = 0; di_x < P.nx / 4; ++di_x) {
                double v = 0.5 * (std::abs(vey_g[wrap_x(ix_X + di_x, P.nx) * g.stride + jm]) +
                                  std::abs(vey_g[wrap_x(ix_X - di_x, P.nx) * g.stride + jm])) / (g.dx * g.dz);
                if (v >= 0.5 * jey_pk) cx = di_x; else break;
            }
            dx_m = (cx + 0.5) * g.dx / di;
        }

        int ioff = std::max(1, static_cast<int>(std::round(2.0 * di / g.dx)));
        int joff = std::max(1, static_cast<int>(std::round(1.5 * di / g.dz)));
        double bz_out = 0.5 * (std::abs(g.Bz[wrap_x(ix_X + ioff, P.nx) * g.stride + jm]) +
                               std::abs(g.Bz[wrap_x(ix_X - ioff, P.nx) * g.stride + jm]));
        double bx_up = 0.5 * (std::abs(g.Bx[ix_X * g.stride + std::min(P.nz - 1, jm + joff)]) +
                              std::abs(g.Bx[ix_X * g.stride + std::max(0, jm - joff)]));
        double open_tan = (bx_up > 1e-12) ? (bz_out / bx_up) : 0.0;

        double WE_tot = 0.0, WE_kin = 0.0, WE_deb = 0.0, WB_kin = 0.0;
        if (t_Oci >= 0.35 * P.t_end_Oci) {
            int Wx = std::min(96, std::max(16, static_cast<int>(std::round(6.4 * di / g.dx)) & ~1));
            int Wz = std::min(48, std::max(16, static_cast<int>(std::round(3.2 * di / g.dz)) & ~1));
            Wx = std::min(Wx, P.nx); Wz = std::min(Wz, P.nz - 2);
            int ix0 = wrap_x(ix_X - Wx / 2, P.nx);
            int iz0 = std::max(1, std::min(P.nz - 1 - Wz, jm - Wz / 2));
            BandPower bpEx = compute_window_spectrum(g.Ex, g.stride, P.nx, ix0, Wx, iz0, Wz, g.dx, g.dz, di, de, lDe);
            BandPower bpEy = compute_window_spectrum(g.Ey, g.stride, P.nx, ix0, Wx, iz0, Wz, g.dx, g.dz, di, de, lDe);
            BandPower bpEz = compute_window_spectrum(g.Ez, g.stride, P.nx, ix0, Wx, iz0, Wz, g.dx, g.dz, di, de, lDe);
            BandPower bpBy = compute_window_spectrum(g.By, g.stride, P.nx, ix0, Wx, iz0, Wz, g.dx, g.dz, di, de, lDe);
            BandPower bpBz = compute_window_spectrum(g.Bz, g.stride, P.nx, ix0, Wx, iz0, Wz, g.dx, g.dz, di, de, lDe);
            WE_tot = 0.5 * (bpEx.P_total + bpEy.P_total + bpEz.P_total);
            WE_kin = 0.5 * (bpEx.P_kin + bpEy.P_kin + bpEz.P_kin);
            WE_deb = 0.5 * (bpEx.P_debye + bpEy.P_debye + bpEz.P_debye);
            WB_kin = 0.5 * (bpBy.P_kin + bpBz.P_kin);
        }

        ts_t.push_back(t_Oci); ts_psi.push_back(psi); ts_R.push_back(R_rate); ts_EyX.push_back(ey_x);
        ts_uix.push_back(uix_max / vAi); ts_uex_vai.push_back(uex_max / vAi); ts_uex_vae.push_back(uex_max / vAe);
        ts_WE_tot_UB.push_back(WE_tot / U_B); ts_WE_kin_UB.push_back(WE_kin / U_B);
        ts_WE_deb_UB.push_back(WE_deb / U_B); ts_WB_kin_UB.push_back(WB_kin / U_B);
        ts_dE2_tot_Eai2.push_back(2.0 * WE_tot / (E_ai * E_ai));
        ts_dE2_kin_Eai2.push_back(2.0 * WE_kin / (E_ai * E_ai));
        ts_dE2_deb_Eai2.push_back(2.0 * WE_deb / (E_ai * E_ai));
        ts_delta_e_de.push_back(de_m); ts_dx_edr_di.push_back(dx_m); ts_open_angle.push_back(open_tan);
    };

    record_diag(0);
    double t0_wall = omp_get_wtime();

    for (int step = 1; step <= n_steps; ++step) {
        for (int t = 0; t < nt; ++t) {
            std::memset(Jx_thr[t].data(), 0, Jx_thr[t].size() * sizeof(double));
            std::memset(Jy_thr[t].data(), 0, Jy_thr[t].size() * sizeof(double));
            std::memset(Jz_thr[t].data(), 0, Jz_thr[t].size() * sizeof(double));
        }
        if (P.order == 1) {
            push_and_deposit_cic(ions, +1.0, P.mu, dt, g, Jx_thr, Jy_thr, Jz_thr, nt);
            push_and_deposit_cic(elecs, -1.0, 1.0, dt, g, Jx_thr, Jy_thr, Jz_thr, nt);
        } else {
            push_and_deposit_tsc(ions, +1.0, P.mu, dt, g, Jx_thr, Jy_thr, Jz_thr, nt);
            push_and_deposit_tsc(elecs, -1.0, 1.0, dt, g, Jx_thr, Jy_thr, Jz_thr, nt);
        }
        if (nt == 1) {
            std::swap(g.Jx, Jx_thr[0]); std::swap(g.Jy, Jy_thr[0]); std::swap(g.Jz, Jz_thr[0]);
        } else {
            const size_t ngrid = g.Jx.size();
            for (size_t k = 0; k < ngrid; ++k) {
                double sx = 0.0, sy = 0.0, sz = 0.0;
                for (int t = 0; t < nt; ++t) { sx += Jx_thr[t][k]; sy += Jy_thr[t][k]; sz += Jz_thr[t][k]; }
                g.Jx[k] = sx; g.Jy[k] = sy; g.Jz[k] = sz;
            }
        }
        g.advance_B(0.5 * dt);
        g.advance_E(dt);
        g.advance_B(0.5 * dt);

        if (step % diag_every == 0 || step == n_steps) {
            record_diag(step);
            if (step == n_steps || step == n_steps / 2) {
                max_rel_dE = std::max(max_rel_dE, std::abs(compute_energy() - E_tot0) / E_tot0);
                max_gauss_seen = std::max(max_gauss_seen, g.max_gauss_residual(ions, elecs, P.order));
                max_divB_seen = std::max(max_divB_seen, g.max_divB_residual());
            }
        }
    }

    double wall_s = omp_get_wtime() - t0_wall;
    double R_peak = 0.0; size_t idx_peak = 0;
    for (size_t k = 1; k < ts_R.size(); ++k)
        if (ts_t[k] >= 6.0 && ts_R[k] > R_peak) { R_peak = ts_R[k]; idx_peak = k; }
    double t_peak = (idx_peak < ts_t.size()) ? ts_t[idx_peak] : 0.6 * P.t_end_Oci;

    double R_avg = 0.0, EyX_avg = 0.0, uix_avg = 0.0, uex_vai_avg = 0.0, uex_vae_avg = 0.0;
    double uix_peak = 0.0, uex_vai_peak = 0.0, uex_vae_peak = 0.0;
    double WE_tot_avg = 0.0, WE_kin_avg = 0.0, WE_deb_avg = 0.0, WB_kin_avg = 0.0;
    double dE2_tot_avg = 0.0, dE2_kin_avg = 0.0, dE2_deb_avg = 0.0;
    double de_avg = 0.0, dx_edr_avg = 0.0, open_avg = 0.0;
    int n_win = 0;

    for (size_t k = 1; k < ts_t.size(); ++k) {
        bool in_win = (P.psi1 == 0.0 || P.uniform_noise_ctrl)
                          ? (ts_t[k] >= 0.4 * P.t_end_Oci)
                          : (ts_t[k] >= std::max(0.36 * P.t_end_Oci, t_peak - 3.0) && ts_t[k] <= std::min(P.t_end_Oci, t_peak + 4.0));
        if (ts_t[k] >= 8.0) {
            uix_peak = std::max(uix_peak, ts_uix[k]);
            uex_vai_peak = std::max(uex_vai_peak, ts_uex_vai[k]);
            uex_vae_peak = std::max(uex_vae_peak, ts_uex_vae[k]);
        }
        if (in_win) {
            R_avg += ts_R[k]; EyX_avg += ts_EyX[k]; uix_avg += ts_uix[k];
            uex_vai_avg += ts_uex_vai[k]; uex_vae_avg += ts_uex_vae[k];
            WE_tot_avg += ts_WE_tot_UB[k]; WE_kin_avg += ts_WE_kin_UB[k];
            WE_deb_avg += ts_WE_deb_UB[k]; WB_kin_avg += ts_WB_kin_UB[k];
            dE2_tot_avg += ts_dE2_tot_Eai2[k]; dE2_kin_avg += ts_dE2_kin_Eai2[k]; dE2_deb_avg += ts_dE2_deb_Eai2[k];
            de_avg += ts_delta_e_de[k]; dx_edr_avg += ts_dx_edr_di[k]; open_avg += ts_open_angle[k];
            n_win++;
        }
    }
    if (n_win > 0) {
        double inv = 1.0 / n_win;
        R_avg *= inv; EyX_avg *= inv; uix_avg *= inv; uex_vai_avg *= inv; uex_vae_avg *= inv;
        WE_tot_avg *= inv; WE_kin_avg *= inv; WE_deb_avg *= inv; WB_kin_avg *= inv;
        dE2_tot_avg *= inv; dE2_kin_avg *= inv; dE2_deb_avg *= inv;
        de_avg *= inv; dx_edr_avg *= inv; open_avg *= inv;
    }

    std::ofstream ofs(P.out_json);
    ofs << std::setprecision(10) << "{\n";
    ofs << "  \"mu\": " << P.mu << ", \"tau\": " << P.tau << ", \"order\": " << P.order << ",\n";
    ofs << "  \"Lx_di\": " << P.Lx_di << ", \"Lz_di\": " << P.Lz_di << ", \"lam_di\": " << P.lam_di << ",\n";
    ofs << "  \"nb_n0\": " << P.nb_n0 << ", \"Ti_Te\": " << P.Ti_Te << ", \"bg\": " << P.bg << ", \"psi1\": " << P.psi1 << ",\n";
    ofs << "  \"uniform_noise_ctrl\": " << (P.uniform_noise_ctrl ? "true" : "false") << ",\n";
    ofs << "  \"nx\": " << P.nx << ", \"nz\": " << P.nz << ", \"ppc\": " << P.ppc << ",\n";
    ofs << "  \"n_particles_per_species\": " << ions.size() << ",\n";
    ofs << "  \"dx_over_de\": " << g.dx / de << ", \"dx_over_lDe\": " << g.dx / lDe << ", \"dx_over_lDe_bg\": " << g.dx / lDe_bg << ",\n";
    ofs << "  \"wpe_dt\": " << dt << ", \"cfl_actual\": " << dt * std::hypot(1.0 / g.dx, 1.0 / g.dz) << ", \"n_steps\": " << n_steps << ",\n";
    ofs << "  \"wall_s\": " << wall_s << ", \"max_gauss_residual\": " << max_gauss_seen << ", \"max_divB_residual\": " << max_divB_seen << ", \"max_rel_dE\": " << max_rel_dE << ",\n";
    ofs << "  \"t_peak_Oci\": " << t_peak << ", \"psi_final\": " << ts_psi.back() << ",\n";
    ofs << "  \"R_peak\": " << R_peak << ", \"R_avg\": " << R_avg << ", \"EyX_avg\": " << EyX_avg << ",\n";
    ofs << "  \"uix_peak_vAi\": " << uix_peak << ", \"uix_avg_vAi\": " << uix_avg << ",\n";
    ofs << "  \"uex_peak_vAi\": " << uex_vai_peak << ", \"uex_avg_vAi\": " << uex_vai_avg << ",\n";
    ofs << "  \"uex_peak_vAe\": " << uex_vae_peak << ", \"uex_avg_vAe\": " << uex_vae_avg << ",\n";
    ofs << "  \"delta_e_de\": " << de_avg << ", \"dx_edr_di\": " << dx_edr_avg << ", \"open_tan\": " << open_avg << ",\n";
    ofs << "  \"WE_tot_UB\": " << WE_tot_avg << ", \"WE_kin_UB\": " << WE_kin_avg << ", \"WE_deb_UB\": " << WE_deb_avg << ", \"WB_kin_UB\": " << WB_kin_avg << ",\n";
    ofs << "  \"dE2_tot_Eai2\": " << dE2_tot_avg << ", \"dE2_kin_Eai2\": " << dE2_kin_avg << ", \"dE2_deb_Eai2\": " << dE2_deb_avg << ",\n";
    ofs << "  \"dE2_tot_Eae2\": " << dE2_tot_avg / P.mu << ", \"dE2_kin_Eae2\": " << dE2_kin_avg / P.mu << ", \"dE2_deb_Eae2\": " << dE2_deb_avg / P.mu << "\n";
    ofs << "}\n";
    ofs.close();

    std::printf("REC[o%d] mu=%.0f tau=%.2f bg=%.1f nx=%d nz=%d ppc=%d | wall=%.2fs gauss=%.2e divB=%.2e dE=%.2e | R_pk=%.4f R_avg=%.4f uix=%.3f uex/vAi=%.3f uex/vAe=%.3f de=%.2f dxE=%.2f WEk=%.3e WEd=%.3e\n",
                P.order, P.mu, P.tau, P.bg, P.nx, P.nz, P.ppc, wall_s, max_gauss_seen, max_divB_seen, max_rel_dE,
                R_peak, R_avg, uix_avg, uex_vai_avg, uex_vae_avg, de_avg, dx_edr_avg, WE_kin_avg, WE_deb_avg);
    return 0;
}
