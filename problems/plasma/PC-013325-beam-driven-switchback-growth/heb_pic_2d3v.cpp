// 2D3V Hybrid Expanding Box (HEB) Particle-in-Cell Simulator
// Kinetic ions (Strang-split EBM Boris pusher) + massless polytropic fluid electrons
// with Hall term, exact divergence-free rescaled magnetic field b = (a^2 Bx, a By, a Bz),
// and SSP-RK3 subcycled Faraday induction.
//
// Units: d_{i,0} = 1, Omega_{ci,0}^{-1} = 1, V_{A,0} = 1, B_{0,R}(t=0) = 1, n_0(t=0) = 1.
// Expansion factor: a(t) = 1 + adot * max(0, t - a_start_exp).
// License: Apache-2.0

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <queue>
#include <random>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;

struct Config {
    std::string mode = "shear_beam"; // shear_beam, hom_beam, test_adiabatic, test_wkb
    int nx = 64;
    int ny = 128;
    double lx = 100.0;
    double ly = 200.0;
    int ppc = 32;
    double vb = 10.0;
    double fb = 0.5;
    double beta_i = 0.25;
    double beta_e = 0.25;
    double gamma_e = 5.0 / 3.0;
    double jet_frac = 0.5;
    double shear_w = 2.0;
    double adot = 0.0;
    double a_start_exp = 0.0;
    double tmax = 80.0;
    double dt = 0.03;
    double eta = 0.012;
    double eta4 = 0.004;
    double nfloor = 0.15;
    int smooth_passes = 1;
    int diag_every = 200;
    double b_pert = 0.02;
    int seed = 42;
    std::string dump_file = "";
    double dump_time = -1.0;
};

void dft1d(std::vector<std::complex<double>>& a) {
    int n = (int)a.size();
    if ((n & (n - 1)) == 0) {
        for (int i = 1, j = 0; i < n; ++i) {
            int bit = n >> 1;
            for (; j & bit; bit >>= 1) j ^= bit;
            j ^= bit;
            if (i < j) std::swap(a[i], a[j]);
        }
        for (int len = 2; len <= n; len <<= 1) {
            double ang = -2.0 * PI / len;
            std::complex<double> wlen(std::cos(ang), std::sin(ang));
            for (int i = 0; i < n; i += len) {
                std::complex<double> w(1.0, 0.0);
                for (int j = 0; j < len / 2; ++j) {
                    auto u = a[i + j];
                    auto v = a[i + j + len / 2] * w;
                    a[i + j] = u + v;
                    a[i + j + len / 2] = u - v;
                    w *= wlen;
                }
            }
        }
    } else {
        std::vector<std::complex<double>> out(n, 0.0);
        for (int k = 0; k < n; ++k) {
            double ang0 = -2.0 * PI * k / n;
            std::complex<double> s(0.0, 0.0);
            for (int j = 0; j < n; ++j) {
                double ang = ang0 * j;
                s += a[j] * std::complex<double>(std::cos(ang), std::sin(ang));
            }
            out[k] = s;
        }
        a.swap(out);
    }
}

void fft2d_real(const std::vector<double>& in, int nx, int ny, std::vector<std::complex<double>>& out) {
    out.resize(nx * ny);
    for (int i = 0; i < nx * ny; ++i) out[i] = std::complex<double>(in[i], 0.0);
    std::vector<std::complex<double>> row(ny);
    for (int i = 0; i < nx; ++i) {
        for (int j = 0; j < ny; ++j) row[j] = out[i * ny + j];
        dft1d(row);
        for (int j = 0; j < ny; ++j) out[i * ny + j] = row[j];
    }
    std::vector<std::complex<double>> col(nx);
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) col[i] = out[i * ny + j];
        dft1d(col);
        for (int i = 0; i < nx; ++i) out[i * ny + j] = col[i];
    }
}

struct HEBSim {
    Config cfg;
    double dx, dy, idx, idy;
    int ng, npart;
    double w_part;

    std::vector<double> px, py, vx, vy, vz;
    std::vector<uint8_t> ptype;
    std::vector<double> px_half, py_half, vx_half, vy_half, vz_half;

    std::vector<double> bx, by, bz;
    std::vector<double> Bx, By, Bz, Ex, Ey, Ez;
    std::vector<double> nc, ux, uy, uz;
    std::vector<double> bx_half, by_half, bz_half;
    std::vector<double> nc_half, ux_half, uy_half, uz_half;
    std::vector<double> Ex_half, Ey_half, Ez_half, Bx_half, By_half, Bz_half;
    std::vector<double> tmp;
    std::vector<double> bx1, by1, bz1, bx2, by2, bz2, rhs_x, rhs_y, rhs_z;

    inline double a_of_t(double t) const {
        if (t <= cfg.a_start_exp) return 1.0;
        return 1.0 + cfg.adot * (t - cfg.a_start_exp);
    }

    inline double Te_of_a(double a) const {
        return 0.5 * cfg.beta_e * std::pow(a, -2.0 * (cfg.gamma_e - 1.0));
    }

    void smooth2d(std::vector<double>& f, int passes) {
        const int nx = cfg.nx, ny = cfg.ny;
        for (int p = 0; p < passes; ++p) {
            for (int i = 0; i < nx; ++i) {
                int im = (i == 0) ? nx - 1 : i - 1;
                int ip = (i == nx - 1) ? 0 : i + 1;
                const double* fm = &f[im * ny];
                const double* fc = &f[i * ny];
                const double* fp = &f[ip * ny];
                double* t = &tmp[i * ny];
                for (int j = 0; j < ny; ++j) t[j] = 0.25 * fm[j] + 0.5 * fc[j] + 0.25 * fp[j];
            }
            for (int i = 0; i < nx; ++i) {
                const double* t = &tmp[i * ny];
                double* fc = &f[i * ny];
                for (int j = 0; j < ny; ++j) {
                    int jm = (j == 0) ? ny - 1 : j - 1;
                    int jp = (j == ny - 1) ? 0 : j + 1;
                    fc[j] = 0.25 * t[jm] + 0.5 * t[j] + 0.25 * t[jp];
                }
            }
        }
    }

    void init(const Config& c) {
        cfg = c;
        dx = cfg.lx / cfg.nx;
        dy = cfg.ly / cfg.ny;
        idx = 1.0 / dx;
        idy = 1.0 / dy;
        ng = cfg.nx * cfg.ny;
        npart = ng * cfg.ppc;
        w_part = 1.0 / cfg.ppc;

        px.resize(npart); py.resize(npart);
        vx.resize(npart); vy.resize(npart); vz.resize(npart);
        ptype.resize(npart, 0);
        px_half.resize(npart); py_half.resize(npart);
        vx_half.resize(npart); vy_half.resize(npart); vz_half.resize(npart);

        bx.assign(ng, 1.0); by.assign(ng, 0.0); bz.assign(ng, 0.0);
        Bx.assign(ng, 1.0); By.assign(ng, 0.0); Bz.assign(ng, 0.0);
        Ex.assign(ng, 0.0); Ey.assign(ng, 0.0); Ez.assign(ng, 0.0);
        nc.assign(ng, 1.0); ux.assign(ng, 0.0); uy.assign(ng, 0.0); uz.assign(ng, 0.0);
        bx_half.resize(ng); by_half.resize(ng); bz_half.resize(ng);
        nc_half.resize(ng); ux_half.resize(ng); uy_half.resize(ng); uz_half.resize(ng);
        Ex_half.resize(ng); Ey_half.resize(ng); Ez_half.resize(ng);
        Bx_half.resize(ng); By_half.resize(ng); Bz_half.resize(ng);
        tmp.resize(ng);
        bx1.resize(ng); by1.resize(ng); bz1.resize(ng);
        bx2.resize(ng); by2.resize(ng); bz2.resize(ng);
        rhs_x.resize(ng); rhs_y.resize(ng); rhs_z.resize(ng);

        std::mt19937_64 rng(cfg.seed);
        std::uniform_real_distribution<double> U(0.0, 1.0);
        std::normal_distribution<double> N01(0.0, 1.0);
        double vth_i = std::sqrt(0.5 * cfg.beta_i);

        if (cfg.mode == "test_adiabatic") {
            for (int i = 0; i < cfg.nx; ++i)
                for (int j = 0; j < cfg.ny; ++j)
                    for (int p = 0; p < cfg.ppc; ++p) {
                        int idxp = (i * cfg.ny + j) * cfg.ppc + p;
                        px[idxp] = (i + (p + 0.5) / cfg.ppc) * dx;
                        py[idxp] = (j + 0.5) * dy;
                        double phi = 2.0 * PI * p / cfg.ppc;
                        vx[idxp] = 0.5 * std::cos(phi);
                        vy[idxp] = 1.0 * std::cos(phi);
                        vz[idxp] = 1.0 * std::sin(phi);
                        ptype[idxp] = 0;
                    }
            return;
        }

        if (cfg.mode == "test_wkb") {
            double kx = 2.0 * PI * 2.0 / cfg.lx;
            double amp = 0.1;
            for (int i = 0; i < cfg.nx; ++i) {
                double x = (i + 0.5) * dx;
                double val = amp * std::sin(kx * x);
                for (int j = 0; j < cfg.ny; ++j) bz[i * cfg.ny + j] = val;
            }
            for (int i = 0; i < cfg.nx; ++i)
                for (int j = 0; j < cfg.ny; ++j)
                    for (int p = 0; p < cfg.ppc; ++p) {
                        int idxp = (i * cfg.ny + j) * cfg.ppc + p;
                        double x = (i + U(rng)) * dx;
                        double y = (j + U(rng)) * dy;
                        px[idxp] = x; py[idxp] = y;
                        double u_wave = -amp * std::sin(kx * x);
                        vx[idxp] = vth_i * N01(rng);
                        vy[idxp] = vth_i * N01(rng);
                        vz[idxp] = u_wave + vth_i * N01(rng);
                        ptype[idxp] = 0;
                    }
            return;
        }

        if (cfg.b_pert > 0.0) {
            std::vector<double> psi(ng, 0.0);
            for (int mx = 1; mx <= 8; ++mx) {
                for (int my = 1; my <= 8; ++my) {
                    double kx = 2.0 * PI * mx / cfg.lx;
                    double ky = 2.0 * PI * my / cfg.ly;
                    double ph1 = 2.0 * PI * U(rng);
                    double ph2 = 2.0 * PI * U(rng);
                    double kmag = std::hypot(kx, ky);
                    double a_mode = cfg.b_pert / (8.0 * kmag);
                    double bz_mode = cfg.b_pert / 8.0;
                    for (int i = 0; i < cfg.nx; ++i) {
                        double x = (i + 0.5) * dx;
                        for (int j = 0; j < cfg.ny; ++j) {
                            double y = (j + 0.5) * dy;
                            psi[i * cfg.ny + j] += a_mode * std::sin(kx * x + ky * y + ph1);
                            bz[i * cfg.ny + j] += bz_mode * std::sin(kx * x + ky * y + ph2);
                        }
                    }
                }
            }
            for (int i = 0; i < cfg.nx; ++i) {
                int im = (i == 0) ? cfg.nx - 1 : i - 1;
                int ip = (i == cfg.nx - 1) ? 0 : i + 1;
                for (int j = 0; j < cfg.ny; ++j) {
                    int jm = (j == 0) ? cfg.ny - 1 : j - 1;
                    int jp = (j == cfg.ny - 1) ? 0 : j + 1;
                    bx[i * cfg.ny + j] += 0.5 * idy * (psi[i * cfg.ny + jp] - psi[i * cfg.ny + jm]);
                    by[i * cfg.ny + j] -= 0.5 * idx * (psi[ip * cfg.ny + j] - psi[im * cfg.ny + j]);
                }
            }
        }

        double y1 = 0.5 * (1.0 - cfg.jet_frac) * cfg.ly;
        double y2 = 0.5 * (1.0 + cfg.jet_frac) * cfg.ly;
        for (int i = 0; i < cfg.nx; ++i) {
            for (int j = 0; j < cfg.ny; ++j) {
                for (int p = 0; p < cfg.ppc; ++p) {
                    int idxp = (i * cfg.ny + j) * cfg.ppc + p;
                    double x = (i + U(rng)) * dx;
                    double y = (j + U(rng)) * dy;
                    px[idxp] = x; py[idxp] = y;
                    double f_local = cfg.fb;
                    if (cfg.mode == "shear_beam") {
                        double prof = 0.5 * (std::tanh((y - y1) / cfg.shear_w) - std::tanh((y - y2) / cfg.shear_w));
                        f_local = cfg.fb * prof;
                    }
                    bool is_beam = (U(rng) < f_local);
                    ptype[idxp] = is_beam ? 1 : 0;
                    double v0 = is_beam ? cfg.vb : 0.0;
                    vx[idxp] = v0 + vth_i * N01(rng);
                    vy[idxp] = vth_i * N01(rng);
                    vz[idxp] = vth_i * N01(rng);
                }
            }
        }
    }

    void deposit(const std::vector<double>& x_arr, const std::vector<double>& y_arr,
                 const std::vector<double>& vx_arr, const std::vector<double>& vy_arr, const std::vector<double>& vz_arr,
                 std::vector<double>& n_out, std::vector<double>& ux_out, std::vector<double>& uy_out, std::vector<double>& uz_out) {
        std::fill(n_out.begin(), n_out.end(), 0.0);
        std::fill(ux_out.begin(), ux_out.end(), 0.0);
        std::fill(uy_out.begin(), uy_out.end(), 0.0);
        std::fill(uz_out.begin(), uz_out.end(), 0.0);
        const int nx = cfg.nx, ny = cfg.ny;
        for (int p = 0; p < npart; ++p) {
            double fx = x_arr[p] * idx - 0.5;
            double fy = y_arr[p] * idy - 0.5;
            int ix = (int)std::floor(fx);
            int iy = (int)std::floor(fy);
            double wx = fx - ix, wy = fy - iy;
            int ix0 = ix < 0 ? ix + nx : (ix >= nx ? ix - nx : ix);
            int ix1 = (ix0 + 1 == nx) ? 0 : ix0 + 1;
            int iy0 = iy < 0 ? iy + ny : (iy >= ny ? iy - ny : iy);
            int iy1 = (iy0 + 1 == ny) ? 0 : iy0 + 1;

            double w00 = (1.0 - wx) * (1.0 - wy) * w_part;
            double w10 = wx * (1.0 - wy) * w_part;
            double w01 = (1.0 - wx) * wy * w_part;
            double w11 = wx * wy * w_part;

            int c00 = ix0 * ny + iy0, c10 = ix1 * ny + iy0;
            int c01 = ix0 * ny + iy1, c11 = ix1 * ny + iy1;

            double pvx = vx_arr[p], pvy = vy_arr[p], pvz = vz_arr[p];
            n_out[c00] += w00; ux_out[c00] += w00 * pvx; uy_out[c00] += w00 * pvy; uz_out[c00] += w00 * pvz;
            n_out[c10] += w10; ux_out[c10] += w10 * pvx; uy_out[c10] += w10 * pvy; uz_out[c10] += w10 * pvz;
            n_out[c01] += w01; ux_out[c01] += w01 * pvx; uy_out[c01] += w01 * pvy; uz_out[c01] += w01 * pvz;
            n_out[c11] += w11; ux_out[c11] += w11 * pvx; uy_out[c11] += w11 * pvy; uz_out[c11] += w11 * pvz;
        }
        smooth2d(n_out, cfg.smooth_passes);
        smooth2d(ux_out, cfg.smooth_passes);
        smooth2d(uy_out, cfg.smooth_passes);
        smooth2d(uz_out, cfg.smooth_passes);
        for (int c = 0; c < ng; ++c) {
            double inv_n = 1.0 / std::max(n_out[c], cfg.nfloor);
            ux_out[c] *= inv_n;
            uy_out[c] *= inv_n;
            uz_out[c] *= inv_n;
        }
    }

    void compute_EB(const std::vector<double>& bx_in, const std::vector<double>& by_in, const std::vector<double>& bz_in,
                    const std::vector<double>& n_in, const std::vector<double>& ux_in, const std::vector<double>& uy_in, const std::vector<double>& uz_in,
                    double a,
                    std::vector<double>& Bx_out, std::vector<double>& By_out, std::vector<double>& Bz_out,
                    std::vector<double>& Ex_out, std::vector<double>& Ey_out, std::vector<double>& Ez_out) {
        const double ia = 1.0 / a, ia2 = ia * ia, a2 = a * a;
        const double Te = Te_of_a(a);
        const int nx = cfg.nx, ny = cfg.ny;
        const double nf = cfg.nfloor;
        for (int c = 0; c < ng; ++c) {
            Bx_out[c] = bx_in[c] * ia2;
            By_out[c] = by_in[c] * ia;
            Bz_out[c] = bz_in[c] * ia;
        }
        for (int i = 0; i < nx; ++i) {
            int im = (i == 0) ? nx - 1 : i - 1;
            int ip = (i == nx - 1) ? 0 : i + 1;
            for (int j = 0; j < ny; ++j) {
                int jm = (j == 0) ? ny - 1 : j - 1;
                int jp = (j == ny - 1) ? 0 : j + 1;
                int c = i * ny + j;
                double dBz_dx = 0.5 * idx * (Bz_out[ip * ny + j] - Bz_out[im * ny + j]);
                double dBz_dy = 0.5 * idy * (Bz_out[i * ny + jp] - Bz_out[i * ny + jm]);
                double dBy_dx = 0.5 * idx * (By_out[ip * ny + j] - By_out[im * ny + j]);
                double dBx_dy = 0.5 * idy * (Bx_out[i * ny + jp] - Bx_out[i * ny + jm]);
                double jx = ia * dBz_dy, jy = -dBz_dx, jz = dBy_dx - ia * dBx_dy;

                double nc_safe = std::max(n_in[c], nf);
                double hall = a2 / nc_safe;
                double bxv = Bx_out[c], byv = By_out[c], bzv = Bz_out[c];
                double uxv = ux_in[c], uyv = uy_in[c], uzv = uz_in[c];

                double ex = -(uyv * bzv - uzv * byv) + hall * (jy * bzv - jz * byv) + cfg.eta * jx;
                double ey = -(uzv * bxv - uxv * bzv) + hall * (jz * bxv - jx * bzv) + cfg.eta * jy;
                double ez = -(uxv * byv - uyv * bxv) + hall * (jx * byv - jy * bxv) + cfg.eta * jz;

                double dn_dx = 0.5 * idx * (std::max(n_in[ip * ny + j], nf) - std::max(n_in[im * ny + j], nf));
                double dn_dy = 0.5 * idy * (std::max(n_in[i * ny + jp], nf) - std::max(n_in[i * ny + jm], nf));
                ex -= Te * dn_dx / nc_safe;
                ey -= Te * ia * dn_dy / nc_safe;

                Ex_out[c] = ex; Ey_out[c] = ey; Ez_out[c] = ez;
            }
        }
    }

    void advance_b_subcycled(const std::vector<double>& bx0, const std::vector<double>& by0, const std::vector<double>& bz0,
                             const std::vector<double>& n_in, const std::vector<double>& ux_in, const std::vector<double>& uy_in, const std::vector<double>& uz_in,
                             double t0, double dt_tot,
                             std::vector<double>& bx_out, std::vector<double>& by_out, std::vector<double>& bz_out) {
        double a_mid = a_of_t(t0 + 0.5 * dt_tot);
        double ia_mid = 1.0 / a_mid, ia2_mid = ia_mid * ia_mid;
        double bmax2 = 1e-12, nmin = 1.0;
        for (int c = 0; c < ng; ++c) {
            double bxv = bx0[c] * ia2_mid, byv = by0[c] * ia_mid, bzv = bz0[c] * ia_mid;
            double bm2 = bxv*bxv + byv*byv + bzv*bzv;
            if (bm2 > bmax2) bmax2 = bm2;
            if (n_in[c] < nmin) nmin = n_in[c];
        }
        double bmax = std::sqrt(bmax2);
        nmin = std::max(nmin, cfg.nfloor);
        double k2_fd = idx * idx + (idy * ia_mid) * (idy * ia_mid);
        double omega_w = k2_fd * (a_mid * a_mid / nmin) * bmax;
        double omega_r = k2_fd * cfg.eta + 32.0 * cfg.eta4;
        double omega_max = std::max({omega_w, omega_r, 1.0});
        int nsub = std::max(2, (int)std::ceil(dt_tot * omega_max / 1.1));
        if (nsub > 120) nsub = 120;
        double h = dt_tot / nsub;

        bx_out = bx0; by_out = by0; bz_out = bz0;
        const int nx = cfg.nx, ny = cfg.ny;
        const double c4 = cfg.eta4;

        auto eval_rhs = [&](const std::vector<double>& cbx, const std::vector<double>& cby, const std::vector<double>& cbz, double t_eval) {
            double a = a_of_t(t_eval);
            compute_EB(cbx, cby, cbz, n_in, ux_in, uy_in, uz_in, a, Bx, By, Bz, Ex, Ey, Ez);
            for (int i = 0; i < nx; ++i) {
                int im = (i == 0) ? nx - 1 : i - 1;
                int ip = (i == nx - 1) ? 0 : i + 1;
                int im2 = (im == 0) ? nx - 1 : im - 1;
                int ip2 = (ip == nx - 1) ? 0 : ip + 1;
                for (int j = 0; j < ny; ++j) {
                    int jm = (j == 0) ? ny - 1 : j - 1;
                    int jp = (j == ny - 1) ? 0 : j + 1;
                    int jm2 = (jm == 0) ? ny - 1 : jm - 1;
                    int jp2 = (jp == ny - 1) ? 0 : jp + 1;
                    int c = i * ny + j;
                    double rbx = -0.5 * idy * a * (Ez[i * ny + jp] - Ez[i * ny + jm]);
                    double rby =  0.5 * idx * a * (Ez[ip * ny + j] - Ez[im * ny + j]);
                    double rbz = -0.5 * idx * a * (Ey[ip * ny + j] - Ey[im * ny + j])
                                 +0.5 * idy *     (Ex[i * ny + jp] - Ex[i * ny + jm]);
                    if (c4 > 0.0) {
                        auto bih = [&](const std::vector<double>& f) {
                            return -(f[im2*ny+j] - 4.0*f[im*ny+j] + 12.0*f[c] - 4.0*f[ip*ny+j] + f[ip2*ny+j]
                                   + f[i*ny+jm2] - 4.0*f[i*ny+jm] - 4.0*f[i*ny+jp] + f[i*ny+jp2]);
                        };
                        rbx += c4 * bih(cbx);
                        rby += c4 * bih(cby);
                        rbz += c4 * bih(cbz);
                    }
                    rhs_x[c] = rbx; rhs_y[c] = rby; rhs_z[c] = rbz;
                }
            }
        };

        for (int s = 0; s < nsub; ++s) {
            double ts = t0 + s * h;
            eval_rhs(bx_out, by_out, bz_out, ts);
            for (int c = 0; c < ng; ++c) {
                bx1[c] = bx_out[c] + h * rhs_x[c];
                by1[c] = by_out[c] + h * rhs_y[c];
                bz1[c] = bz_out[c] + h * rhs_z[c];
            }
            eval_rhs(bx1, by1, bz1, ts + h);
            for (int c = 0; c < ng; ++c) {
                bx2[c] = 0.75 * bx_out[c] + 0.25 * (bx1[c] + h * rhs_x[c]);
                by2[c] = 0.75 * by_out[c] + 0.25 * (by1[c] + h * rhs_y[c]);
                bz2[c] = 0.75 * bz_out[c] + 0.25 * (bz1[c] + h * rhs_z[c]);
            }
            eval_rhs(bx2, by2, bz2, ts + 0.5 * h);
            for (int c = 0; c < ng; ++c) {
                bx_out[c] = (1.0 / 3.0) * bx_out[c] + (2.0 / 3.0) * (bx2[c] + h * rhs_x[c]);
                by_out[c] = (1.0 / 3.0) * by_out[c] + (2.0 / 3.0) * (by2[c] + h * rhs_y[c]);
                bz_out[c] = (1.0 / 3.0) * bz_out[c] + (2.0 / 3.0) * (bz2[c] + h * rhs_z[c]);
            }
        }
    }

    void push_particles(const std::vector<double>& x_in, const std::vector<double>& y_in,
                        const std::vector<double>& vx_in, const std::vector<double>& vy_in, const std::vector<double>& vz_in,
                        const std::vector<double>& x_eval, const std::vector<double>& y_eval,
                        const std::vector<double>& Ex_f, const std::vector<double>& Ey_f, const std::vector<double>& Ez_f,
                        const std::vector<double>& Bx_f, const std::vector<double>& By_f, const std::vector<double>& Bz_f,
                        double dt_push, double a0, double a_mid, double a1,
                        std::vector<double>& x_out, std::vector<double>& y_out,
                        std::vector<double>& vx_out, std::vector<double>& vy_out, std::vector<double>& vz_out,
                        bool midpoint_pos) {
        const double decay1 = a0 / a_mid, decay2 = a_mid / a1, ia_pos = 1.0 / a_mid, hdt = 0.5 * dt_push;
        const int nx = cfg.nx, ny = cfg.ny;
        for (int p = 0; p < npart; ++p) {
            double fx = x_eval[p] * idx - 0.5;
            double fy = y_eval[p] * idy - 0.5;
            int ix = (int)std::floor(fx), iy = (int)std::floor(fy);
            double wx = fx - ix, wy = fy - iy;
            int ix0 = ix < 0 ? ix + nx : (ix >= nx ? ix - nx : ix);
            int ix1 = (ix0 + 1 == nx) ? 0 : ix0 + 1;
            int iy0 = iy < 0 ? iy + ny : (iy >= ny ? iy - ny : iy);
            int iy1 = (iy0 + 1 == ny) ? 0 : iy0 + 1;

            double w00 = (1.0 - wx) * (1.0 - wy), w10 = wx * (1.0 - wy);
            double w01 = (1.0 - wx) * wy, w11 = wx * wy;
            int c00 = ix0 * ny + iy0, c10 = ix1 * ny + iy0;
            int c01 = ix0 * ny + iy1, c11 = ix1 * ny + iy1;

            double ex = w00*Ex_f[c00] + w10*Ex_f[c10] + w01*Ex_f[c01] + w11*Ex_f[c11];
            double ey = w00*Ey_f[c00] + w10*Ey_f[c10] + w01*Ey_f[c01] + w11*Ey_f[c11];
            double ez = w00*Ez_f[c00] + w10*Ez_f[c10] + w01*Ez_f[c01] + w11*Ez_f[c11];
            double bxv = w00*Bx_f[c00] + w10*Bx_f[c10] + w01*Bx_f[c01] + w11*Bx_f[c11];
            double byv = w00*By_f[c00] + w10*By_f[c10] + w01*By_f[c01] + w11*By_f[c11];
            double bzv = w00*Bz_f[c00] + w10*Bz_f[c10] + w01*Bz_f[c01] + w11*Bz_f[c11];

            double pvx = vx_in[p], pvy = vy_in[p] * decay1, pvz = vz_in[p] * decay1;
            double vmx = pvx + hdt * ex, vmy = pvy + hdt * ey, vmz = pvz + hdt * ez;
            double tx = hdt * bxv, ty = hdt * byv, tz = hdt * bzv;
            double inv1t2 = 2.0 / (1.0 + tx*tx + ty*ty + tz*tz);
            double sx = tx * inv1t2, sy = ty * inv1t2, sz = tz * inv1t2;
            double vpx = vmx + (vmy * tz - vmz * ty);
            double vpy = vmy + (vmz * tx - vmx * tz);
            double vpz = vmz + (vmx * ty - vmy * tx);
            double vx_new = vmx + (vpy * sz - vpz * sy) + hdt * ex;
            double vy_new = (vmy + (vpz * sx - vpx * sz) + hdt * ey) * decay2;
            double vz_new = (vmz + (vpx * sy - vpy * sx) + hdt * ez) * decay2;

            vx_out[p] = vx_new; vy_out[p] = vy_new; vz_out[p] = vz_new;

            double vax = midpoint_pos ? 0.5 * (vx_in[p] + vx_new) : vx_in[p];
            double vay = midpoint_pos ? 0.5 * (vy_in[p] + vy_new) : vy_in[p];
            double nx_p = x_in[p] + dt_push * vax;
            double ny_p = y_in[p] + dt_push * ia_pos * vay;
            if (nx_p < 0.0) nx_p += cfg.lx; else if (nx_p >= cfg.lx) nx_p -= cfg.lx;
            if (nx_p < 0.0 || nx_p >= cfg.lx) nx_p -= cfg.lx * std::floor(nx_p / cfg.lx);
            if (ny_p < 0.0) ny_p += cfg.ly; else if (ny_p >= cfg.ly) ny_p -= cfg.ly;
            if (ny_p < 0.0 || ny_p >= cfg.ly) ny_p -= cfg.ly * std::floor(ny_p / cfg.ly);
            x_out[p] = nx_p; y_out[p] = ny_p;
        }
    }

    void dump_snapshot(double t) {
        if (cfg.dump_file.empty()) return;
        double a = a_of_t(t);
        compute_EB(bx, by, bz, nc, ux, uy, uz, a, Bx, By, Bz, Ex, Ey, Ez);
        std::ofstream ofs(cfg.dump_file, std::ios::binary);
        int header[2] = {cfg.nx, cfg.ny};
        double dheader[4] = {cfg.lx, cfg.ly, t, a};
        ofs.write((char*)header, sizeof(header));
        ofs.write((char*)dheader, sizeof(dheader));
        ofs.write((char*)nc.data(), ng * sizeof(double));
        ofs.write((char*)ux.data(), ng * sizeof(double));
        ofs.write((char*)uy.data(), ng * sizeof(double));
        ofs.write((char*)uz.data(), ng * sizeof(double));
        ofs.write((char*)Bx.data(), ng * sizeof(double));
        ofs.write((char*)By.data(), ng * sizeof(double));
        ofs.write((char*)Bz.data(), ng * sizeof(double));
        ofs.close();
    }

    void print_diagnostics(int step, double t) {
        double a = a_of_t(t), B0 = 1.0 / (a * a), VA = 1.0 / a;
        compute_EB(bx, by, bz, nc, ux, uy, uz, a, Bx, By, Bz, Ex, Ey, Ez);

        double y1 = 0.5 * (1.0 - cfg.jet_frac) * cfg.ly;
        double y2 = 0.5 * (1.0 + cfg.jet_frac) * cfg.ly;
        double max_div = 0.0, mean_Bmag = 0.0, mean_Bmag2 = 0.0, mean_n = 0.0, mean_n2 = 0.0;
        double dBx2 = 0.0, dBy2 = 0.0, dBz2 = 0.0, min_Bx = 1e9, max_Bx = -1e9, max_n = 0.0;
        int n_rev_core = 0, n_core = 0;

        double ux_cm = 0.0, uy_cm = 0.0, uz_cm = 0.0, Bx_cm = 0.0, By_cm = 0.0, Bz_cm = 0.0;
        for (int i = 0; i < cfg.nx; ++i)
            for (int j = 0; j < cfg.ny; ++j) {
                int c = i * cfg.ny + j;
                double y = (j + 0.5) * dy;
                if (cfg.mode != "shear_beam" || (y >= y1 && y <= y2)) {
                    n_core++;
                    ux_cm += ux[c]; uy_cm += uy[c]; uz_cm += uz[c];
                    Bx_cm += Bx[c]; By_cm += By[c]; Bz_cm += Bz[c];
                }
            }
        ux_cm /= n_core; uy_cm /= n_core; uz_cm /= n_core;
        Bx_cm /= n_core; By_cm /= n_core; Bz_cm /= n_core;

        double sum_uvA = 0.0, sum_u2 = 0.0, sum_vA2 = 0.0;
        for (int i = 0; i < cfg.nx; ++i) {
            int im = (i == 0) ? cfg.nx - 1 : i - 1, ip = (i == cfg.nx - 1) ? 0 : i + 1;
            for (int j = 0; j < cfg.ny; ++j) {
                int jm = (j == 0) ? cfg.ny - 1 : j - 1, jp = (j == cfg.ny - 1) ? 0 : j + 1;
                int c = i * cfg.ny + j;
                double divb = 0.5 * idx * (bx[ip * cfg.ny + j] - bx[im * cfg.ny + j])
                            + 0.5 * idy * (by[i * cfg.ny + jp] - by[i * cfg.ny + jm]);
                max_div = std::max(max_div, std::abs(divb));
                max_Bx = std::max(max_Bx, Bx[c]);
                max_n = std::max(max_n, nc[c]);
                double y = (j + 0.5) * dy;
                if (cfg.mode != "shear_beam" || (y >= y1 && y <= y2)) {
                    if (Bx[c] < 0.0) n_rev_core++;
                    min_Bx = std::min(min_Bx, Bx[c]);
                    double bmag = std::sqrt(Bx[c]*Bx[c] + By[c]*By[c] + Bz[c]*Bz[c]);
                    mean_Bmag += bmag; mean_Bmag2 += bmag * bmag;
                    mean_n += nc[c]; mean_n2 += nc[c] * nc[c];
                    double dbx = Bx[c] - Bx_cm, dby = By[c] - By_cm, dbz = Bz[c] - Bz_cm;
                    dBx2 += dbx*dbx; dBy2 += dby*dby; dBz2 += dbz*dbz;
                    double dux = ux[c] - ux_cm, duy = uy[c] - uy_cm, duz = uz[c] - uz_cm;
                    double inv_sr = a / std::sqrt(std::max(nc[c], cfg.nfloor));
                    double dvax = dbx * inv_sr, dvay = dby * inv_sr, dvaz = dbz * inv_sr;
                    sum_uvA += dux*dvax + duy*dvay + duz*dvaz;
                    sum_u2 += dux*dux + duy*duy + duz*duz;
                    sum_vA2 += dvax*dvax + dvay*dvay + dvaz*dvaz;
                }
            }
        }
        mean_Bmag /= n_core; mean_Bmag2 /= n_core; mean_n /= n_core; mean_n2 /= n_core;
        double C_B = std::sqrt(std::max(0.0, mean_Bmag2 - mean_Bmag*mean_Bmag)) / std::max(mean_Bmag, 1e-12);
        double C_n = std::sqrt(std::max(0.0, mean_n2 - mean_n*mean_n)) / std::max(mean_n, 1e-12);
        double sigma_c = 2.0 * sum_uvA / std::max(sum_u2 + sum_vA2, 1e-15);
        double dBx_rms = std::sqrt(dBx2 / n_core) / B0;
        double dBy_rms = std::sqrt(dBy2 / n_core) / B0;
        double dBz_rms = std::sqrt(dBz2 / n_core) / B0;

        std::vector<int> vis(ng, 0);
        int n_patches = 0;
        double max_deq_di = 0.0, mean_deq_di = 0.0, max_lr_di = 0.0, max_lt_di = 0.0;
        double cell_area_phys = dx * (dy * a);
        double di_loc = a;
        for (int i = 0; i < cfg.nx; ++i)
            for (int j = 0; j < cfg.ny; ++j) {
                int c0 = i * cfg.ny + j;
                if (Bx[c0] < 0.0 && !vis[c0]) {
                    n_patches++;
                    std::queue<std::pair<int,int>> q;
                    q.push({i, j}); vis[c0] = 1;
                    int cnt = 0, imin = i, imax = i, jmin = j, jmax = j;
                    while (!q.empty()) {
                        auto [ci, cj] = q.front(); q.pop();
                        cnt++;
                        imin = std::min(imin, ci); imax = std::max(imax, ci);
                        jmin = std::min(jmin, cj); jmax = std::max(jmax, cj);
                        const int di4[4] = {-1, 1, 0, 0}, dj4[4] = {0, 0, -1, 1};
                        for (int d = 0; d < 4; ++d) {
                            int ni = (ci + di4[d] + cfg.nx) % cfg.nx;
                            int nj = (cj + dj4[d] + cfg.ny) % cfg.ny;
                            int nci = ni * cfg.ny + nj;
                            if (Bx[nci] < 0.0 && !vis[nci]) { vis[nci] = 1; q.push({ni, nj}); }
                        }
                    }
                    double deq_di = std::sqrt(4.0 * cnt * cell_area_phys / PI) / di_loc;
                    double lr_di = ((imax - imin + 1) * dx) / di_loc;
                    double lt_di = ((jmax - jmin + 1) * dy * a) / di_loc;
                    mean_deq_di += deq_di;
                    if (deq_di > max_deq_di) { max_deq_di = deq_di; max_lr_di = lr_di; max_lt_di = lt_di; }
                }
            }
        if (n_patches > 0) mean_deq_di /= n_patches;

        std::vector<double> fz(ng);
        for (int c = 0; c < ng; ++c) fz[c] = Bz[c];
        std::vector<std::complex<double>> Fz;
        fft2d_real(fz, cfg.nx, cfg.ny, Fz);
        double wsum = 0.0, kr_z = 0.0, kt_z = 0.0;
        for (int i = 0; i < cfg.nx; ++i) {
            int mi = (i <= cfg.nx / 2) ? i : i - cfg.nx;
            double kx = 2.0 * PI * std::abs(mi) / cfg.lx;
            for (int j = 0; j < cfg.ny; ++j) {
                if (i == 0 && j == 0) continue;
                int mj = (j <= cfg.ny / 2) ? j : j - cfg.ny;
                double ky_phys = (2.0 * PI * std::abs(mj) / cfg.ly) / a;
                double pz = std::norm(Fz[i * cfg.ny + j]);
                wsum += pz; kr_z += pz * kx; kt_z += pz * ky_phys;
            }
        }
        double lamR_di = (kr_z > 0) ? (2.0 * PI / (kr_z / wsum)) / di_loc : 0.0;
        double lamT_di = (kt_z > 0) ? (2.0 * PI / (kt_z / wsum)) / di_loc : 0.0;

        double v_amb_x = 0.0, v_beam_x = 0.0, E_par = 0.0, E_perp = 0.0, mu_mean = 0.0;
        long long c_amb = 0, c_beam = 0, c_core_p = 0;
        for (int p = 0; p < npart; ++p) {
            if (cfg.mode == "shear_beam" && (py[p] < y1 || py[p] > y2)) continue;
            c_core_p++;
            if (ptype[p] == 1) { v_beam_x += vx[p]; c_beam++; } else { v_amb_x += vx[p]; c_amb++; }
            double vp2 = vy[p]*vy[p] + vz[p]*vz[p];
            E_perp += 0.5 * vp2;
            mu_mean += 0.5 * vp2 / B0;
        }
        double drift_VA = (c_beam > 0 && c_amb > 0) ? (v_beam_x / c_beam - v_amb_x / c_amb) / VA : 0.0;
        double mean_vx_core = (c_amb + c_beam > 0) ? (v_amb_x + v_beam_x) / (c_amb + c_beam) : 0.0;
        for (int p = 0; p < npart; ++p) {
            if (cfg.mode == "shear_beam" && (py[p] < y1 || py[p] > y2)) continue;
            double dvx = vx[p] - mean_vx_core;
            E_par += 0.5 * dvx * dvx;
        }
        double T_par = (c_core_p > 0) ? 2.0 * E_par / c_core_p : 0.0;
        double T_perp = (c_core_p > 0) ? E_perp / c_core_p : 0.0;
        double bp = 2.0 * (mean_n / (a*a)) * T_perp / (B0 * B0);
        double bpar = 2.0 * (mean_n / (a*a)) * T_par / (B0 * B0);
        mu_mean /= std::max(1LL, c_core_p);

        printf("STEP %5d t=%6.2f a=%5.2f | dBR=%5.2f dBT=%5.2f dBN=%5.2f | fRev=%6.4f minBR=%+6.2f maxBR=%5.2f | "
               "Np=%3d Dmax/di=%5.2f Davg/di=%4.2f Lr/di=%5.2f Lt/di=%5.2f | lamR/di=%6.2f lamT/di=%6.2f | "
               "CB=%4.2f Cn=%4.2f sigC=%+5.2f | dr/VA=%5.2f bp=%5.1f bpar=%5.1f nC=%4.2f nMax=%4.2f | mu=%7.5f div=%7.1e\n",
               step, t, a, dBx_rms, dBy_rms, dBz_rms,
               (double)n_rev_core / n_core, min_Bx / B0, max_Bx / B0,
               n_patches, max_deq_di, mean_deq_di, max_lr_di, max_lt_di,
               lamR_di, lamT_di, C_B, C_n, sigma_c, drift_VA, bp, bpar, mean_n, max_n, mu_mean, max_div);
        fflush(stdout);
    }

    void run() {
        int nsteps = (int)std::round(cfg.tmax / cfg.dt);
        deposit(px, py, vx, vy, vz, nc, ux, uy, uz);
        print_diagnostics(0, 0.0);
        bool dumped = false;

        for (int step = 1; step <= nsteps; ++step) {
            double t0 = (step - 1) * cfg.dt, t_half = t0 + 0.5 * cfg.dt, t1 = step * cfg.dt;
            double a0 = a_of_t(t0), a_half = a_of_t(t_half), a1 = a_of_t(t1);

            compute_EB(bx, by, bz, nc, ux, uy, uz, a0, Bx, By, Bz, Ex, Ey, Ez);
            if (cfg.mode == "test_adiabatic") {
                std::fill(Ex.begin(), Ex.end(), 0.0);
                std::fill(Ey.begin(), Ey.end(), 0.0);
                std::fill(Ez.begin(), Ez.end(), 0.0);
                bx_half = bx; by_half = by; bz_half = bz;
            } else {
                advance_b_subcycled(bx, by, bz, nc, ux, uy, uz, t0, 0.5 * cfg.dt, bx_half, by_half, bz_half);
            }

            push_particles(px, py, vx, vy, vz, px, py, Ex, Ey, Ez, Bx, By, Bz,
                           0.5 * cfg.dt, a0, a_of_t(t0 + 0.25 * cfg.dt), a_half,
                           px_half, py_half, vx_half, vy_half, vz_half, false);
            deposit(px_half, py_half, vx_half, vy_half, vz_half, nc_half, ux_half, uy_half, uz_half);

            compute_EB(bx_half, by_half, bz_half, nc_half, ux_half, uy_half, uz_half, a_half,
                       Bx_half, By_half, Bz_half, Ex_half, Ey_half, Ez_half);
            if (cfg.mode == "test_adiabatic") {
                std::fill(Ex_half.begin(), Ex_half.end(), 0.0);
                std::fill(Ey_half.begin(), Ey_half.end(), 0.0);
                std::fill(Ez_half.begin(), Ez_half.end(), 0.0);
            } else {
                advance_b_subcycled(bx, by, bz, nc_half, ux_half, uy_half, uz_half, t0, cfg.dt, bx, by, bz);
            }

            push_particles(px, py, vx, vy, vz, px_half, py_half, Ex_half, Ey_half, Ez_half, Bx_half, By_half, Bz_half,
                           cfg.dt, a0, a_half, a1, px, py, vx, vy, vz, true);
            deposit(px, py, vx, vy, vz, nc, ux, uy, uz);

            if (step % cfg.diag_every == 0 || step == nsteps) print_diagnostics(step, t1);
            if (!dumped && cfg.dump_time >= 0.0 && t1 >= cfg.dump_time) { dump_snapshot(t1); dumped = true; }
        }
        if (!dumped && !cfg.dump_file.empty()) dump_snapshot(cfg.tmax);
    }
};

int main(int argc, char** argv) {
    Config cfg;
    for (int i = 1; i < argc; ++i) {
        std::string k = argv[i];
        auto next_d = [&]() { return std::atof(argv[++i]); };
        auto next_i = [&]() { return std::atoi(argv[++i]); };
        if (k == "--mode") cfg.mode = argv[++i];
        else if (k == "--nx") cfg.nx = next_i();
        else if (k == "--ny") cfg.ny = next_i();
        else if (k == "--lx") cfg.lx = next_d();
        else if (k == "--ly") cfg.ly = next_d();
        else if (k == "--ppc") cfg.ppc = next_i();
        else if (k == "--vb") cfg.vb = next_d();
        else if (k == "--fb") cfg.fb = next_d();
        else if (k == "--betai") cfg.beta_i = next_d();
        else if (k == "--betae") cfg.beta_e = next_d();
        else if (k == "--gammae") cfg.gamma_e = next_d();
        else if (k == "--jetfrac") cfg.jet_frac = next_d();
        else if (k == "--shearw") cfg.shear_w = next_d();
        else if (k == "--adot") cfg.adot = next_d();
        else if (k == "--astart") cfg.a_start_exp = next_d();
        else if (k == "--tmax") cfg.tmax = next_d();
        else if (k == "--dt") cfg.dt = next_d();
        else if (k == "--eta") cfg.eta = next_d();
        else if (k == "--eta4") cfg.eta4 = next_d();
        else if (k == "--nfloor") cfg.nfloor = next_d();
        else if (k == "--smooth") cfg.smooth_passes = next_i();
        else if (k == "--diag") cfg.diag_every = next_i();
        else if (k == "--bpert") cfg.b_pert = next_d();
        else if (k == "--seed") cfg.seed = next_i();
        else if (k == "--dump") cfg.dump_file = argv[++i];
        else if (k == "--dumpt") cfg.dump_time = next_d();
    }
    HEBSim sim;
    sim.init(cfg);
    sim.run();
    return 0;
}
