// 2D3V Pseudospectral (2/3-Dealiased Radix-2 FFT + RK4) Expanding-Box
// Compressible Hall-MHD / Ideal MHD Simulator
//
// Variables: s = ln(a^2 rho), u = (ux, uy, uz), b = (a^2 Bx, a By, a Bz).
// Exact spectral divergence-free projection: kx*bx + ky*by = 0 => tilde_nabla . B = 0.
// Hall switch: --di0 1.0 (Hall-MHD) vs --di0 0.0 (compressible MHD).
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
using cpx = std::complex<double>;

struct MHDConfig {
    std::string mode = "beam_seed"; // from_pic, beam_seed, alfven_outward, flux_rope_train, shear_jet_khi
    int nx = 64;
    int ny = 64;
    double lx = 128.0;
    double ly = 128.0;
    double di0 = 1.0;
    double beta0 = 1.0;
    double gamma_eos = 2.0;
    double adot = 0.05;
    double tmax = 120.0;
    double dt_max = 0.08;
    double nu = 0.01;
    double eta = 0.01;
    double nu4 = 0.15;
    double seed_lam = 12.0;
    double seed_amp = 1.6;
    double sigma_c0 = 0.0;
    double jet_w = 40.0;
    double jet_v = 3.5;
    double jet_seed = 0.0;
    int n_ropes = 8;
    int seed = 101;
    double diag_dt = 20.0;
    std::string pic_file = "";
    double cfl = 0.4;
};

struct FFT1DPlan {
    int n = 0;
    std::vector<int> rev;
    std::vector<cpx> tw_fwd, tw_inv;
    void init(int n_) {
        n = n_;
        rev.resize(n);
        int lg = 0; while ((1 << lg) < n) lg++;
        for (int i = 0; i < n; ++i) {
            int r = 0;
            for (int b = 0; b < lg; ++b) if (i & (1 << b)) r |= (1 << (lg - 1 - b));
            rev[i] = r;
        }
        tw_fwd.resize(n); tw_inv.resize(n);
        for (int len = 2; len <= n; len <<= 1) {
            int half = len >> 1;
            for (int j = 0; j < half; ++j) {
                double ang = 2.0 * PI * j / len;
                tw_fwd[half + j] = cpx(std::cos(ang), -std::sin(ang));
                tw_inv[half + j] = cpx(std::cos(ang),  std::sin(ang));
            }
        }
    }
    void exec(cpx* a, bool inv) const {
        for (int i = 0; i < n; ++i) if (i < rev[i]) std::swap(a[i], a[rev[i]]);
        const cpx* tw = inv ? tw_inv.data() : tw_fwd.data();
        for (int len = 2; len <= n; len <<= 1) {
            int half = len >> 1;
            for (int i = 0; i < n; i += len) {
                for (int j = 0; j < half; ++j) {
                    cpx u = a[i + j];
                    cpx v = a[i + j + half] * tw[half + j];
                    a[i + j] = u + v;
                    a[i + j + half] = u - v;
                }
            }
        }
        if (inv) {
            double inv_n = 1.0 / n;
            for (int i = 0; i < n; ++i) a[i] *= inv_n;
        }
    }
};

struct FFT2D {
    int nx, ny, ng;
    FFT1DPlan px, py;
    std::vector<cpx> col, tmp;
    void init(int nx_, int ny_) {
        nx = nx_; ny = ny_; ng = nx * ny;
        px.init(nx); py.init(ny);
        col.resize(nx); tmp.resize(ng);
    }
    void fwd(const std::vector<double>& r, std::vector<cpx>& k) {
        for (int i = 0; i < ng; ++i) k[i] = cpx(r[i], 0.0);
        for (int i = 0; i < nx; ++i) py.exec(&k[i * ny], false);
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) col[i] = k[i * ny + j];
            px.exec(col.data(), false);
            for (int i = 0; i < nx; ++i) k[i * ny + j] = col[i];
        }
    }
    void bwd(const std::vector<cpx>& k, std::vector<double>& r) {
        std::memcpy(tmp.data(), k.data(), ng * sizeof(cpx));
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) col[i] = tmp[i * ny + j];
            px.exec(col.data(), true);
            for (int i = 0; i < nx; ++i) tmp[i * ny + j] = col[i];
        }
        for (int i = 0; i < nx; ++i) {
            py.exec(&tmp[i * ny], true);
            for (int j = 0; j < ny; ++j) r[i * ny + j] = tmp[i * ny + j].real();
        }
    }
};

struct State {
    std::vector<cpx> f[7];
    void resize(int ng) { for (int m = 0; m < 7; ++m) f[m].assign(ng, cpx(0.0, 0.0)); }
};

struct EBMHallMHD {
    MHDConfig cfg;
    int nx, ny, ng;
    double dx, dy;
    FFT2D fft;
    std::vector<double> kx_arr, ky_arr, hyp_arr;
    std::vector<uint8_t> dealias;
    double kx_cut, ky_cut;

    State U, k1, k2, k3, k4, Utmp;
    std::vector<double> rs, rux, ruy, ruz, rbx, rby, rbz;
    std::vector<double> dsdx, dsdy, duxdx, duxdy, duydx, duydy, duzdx, duzdy;
    std::vector<double> dbz_dy, dbz_dx, dby_dx, dbx_dy;
    std::vector<double> rEx, rEy, rEz;
    std::vector<double> rhs_r[7];
    std::vector<cpx> wk, wEx, wEy, wEz;

    void init_grid(int nx_, int ny_, double lx_, double ly_) {
        cfg.nx = nx_; cfg.ny = ny_; cfg.lx = lx_; cfg.ly = ly_;
        nx = nx_; ny = ny_; ng = nx * ny;
        dx = cfg.lx / nx; dy = cfg.ly / ny;
        fft.init(nx, ny);
        kx_arr.resize(nx); ky_arr.resize(ny);
        for (int i = 0; i < nx; ++i) kx_arr[i] = 2.0 * PI * ((i <= nx / 2) ? i : i - nx) / cfg.lx;
        for (int j = 0; j < ny; ++j) ky_arr[j] = 2.0 * PI * ((j <= ny / 2) ? j : j - ny) / cfg.ly;
        int cx = nx / 3, cy = ny / 3;
        kx_cut = 2.0 * PI * cx / cfg.lx;
        ky_cut = 2.0 * PI * cy / cfg.ly;
        dealias.assign(ng, 0);
        hyp_arr.assign(ng, 0.0);
        double k2_cut = kx_cut * kx_cut + ky_cut * ky_cut;
        for (int i = 0; i < nx; ++i) {
            int mi = std::abs((i <= nx / 2) ? i : i - nx);
            for (int j = 0; j < ny; ++j) {
                int mj = std::abs((j <= ny / 2) ? j : j - ny);
                int c = i * ny + j;
                if (mi <= cx && mj <= cy) {
                    dealias[c] = 1;
                    double kn2 = (kx_arr[i]*kx_arr[i] + ky_arr[j]*ky_arr[j]) / std::max(k2_cut, 1e-12);
                    hyp_arr[c] = cfg.nu4 * kn2 * kn2 * kn2;
                }
            }
        }
        U.resize(ng); k1.resize(ng); k2.resize(ng); k3.resize(ng); k4.resize(ng); Utmp.resize(ng);
        rs.resize(ng); rux.resize(ng); ruy.resize(ng); ruz.resize(ng);
        rbx.resize(ng); rby.resize(ng); rbz.resize(ng);
        dsdx.resize(ng); dsdy.resize(ng);
        duxdx.resize(ng); duxdy.resize(ng); duydx.resize(ng); duydy.resize(ng); duzdx.resize(ng); duzdy.resize(ng);
        dbz_dy.resize(ng); dbz_dx.resize(ng); dby_dx.resize(ng); dbx_dy.resize(ng);
        rEx.resize(ng); rEy.resize(ng); rEz.resize(ng);
        for (int m = 0; m < 7; ++m) rhs_r[m].resize(ng);
        wk.resize(ng); wEx.resize(ng); wEy.resize(ng); wEz.resize(ng);
    }

    void project_div_free(State& S) {
        for (int i = 0; i < nx; ++i) {
            double kx = kx_arr[i];
            for (int j = 0; j < ny; ++j) {
                int c = i * ny + j;
                if (!dealias[c]) { for (int m = 0; m < 7; ++m) S.f[m][c] = 0.0; continue; }
                double ky = ky_arr[j];
                double k2 = kx * kx + ky * ky;
                if (k2 > 0.0) {
                    cpx dot = (kx * S.f[4][c] + ky * S.f[5][c]) / k2;
                    S.f[4][c] -= kx * dot;
                    S.f[5][c] -= ky * dot;
                }
            }
        }
    }

    void init(const MHDConfig& c) {
        cfg = c;
        if (cfg.mode == "from_pic") {
            std::ifstream ifs(cfg.pic_file, std::ios::binary);
            if (!ifs) { std::cerr << "Cannot open PIC snapshot file\n"; std::exit(1); }
            int hdr[2]; double dhdr[4];
            ifs.read((char*)hdr, sizeof(hdr));
            ifs.read((char*)dhdr, sizeof(dhdr));
            init_grid(hdr[0], hdr[1], dhdr[0], dhdr[1]);
            std::vector<double> nc_in(ng), ux_in(ng), uy_in(ng), uz_in(ng), Bx_in(ng), By_in(ng), Bz_in(ng);
            ifs.read((char*)nc_in.data(), ng * sizeof(double));
            ifs.read((char*)ux_in.data(), ng * sizeof(double));
            ifs.read((char*)uy_in.data(), ng * sizeof(double));
            ifs.read((char*)uz_in.data(), ng * sizeof(double));
            ifs.read((char*)Bx_in.data(), ng * sizeof(double));
            ifs.read((char*)By_in.data(), ng * sizeof(double));
            ifs.read((char*)Bz_in.data(), ng * sizeof(double));
            ifs.close();
            double uxm = 0.0, uym = 0.0, uzm = 0.0;
            for (int k = 0; k < ng; ++k) { uxm += ux_in[k]; uym += uy_in[k]; uzm += uz_in[k]; }
            uxm /= ng; uym /= ng; uzm /= ng;
            for (int k = 0; k < ng; ++k) {
                rs[k] = std::log(std::max(nc_in[k], 0.1));
                rux[k] = ux_in[k] - uxm; ruy[k] = uy_in[k] - uym; ruz[k] = uz_in[k] - uzm;
                rbx[k] = Bx_in[k]; rby[k] = By_in[k]; rbz[k] = Bz_in[k];
            }
            fft.fwd(rs, U.f[0]); fft.fwd(rux, U.f[1]); fft.fwd(ruy, U.f[2]); fft.fwd(ruz, U.f[3]);
            fft.fwd(rbx, U.f[4]); fft.fwd(rby, U.f[5]); fft.fwd(rbz, U.f[6]);
            project_div_free(U);
            return;
        }

        init_grid(cfg.nx, cfg.ny, cfg.lx, cfg.ly);
        std::fill(rs.begin(), rs.end(), 0.0);
        std::fill(rux.begin(), rux.end(), 0.0);
        std::fill(ruy.begin(), ruy.end(), 0.0);
        std::fill(ruz.begin(), ruz.end(), 0.0);
        std::fill(rbx.begin(), rbx.end(), 1.0);
        std::fill(rby.begin(), rby.end(), 0.0);
        std::fill(rbz.begin(), rbz.end(), 0.0);

        std::mt19937_64 rng(cfg.seed);
        std::uniform_real_distribution<double> U01(0.0, 1.0);
        std::normal_distribution<double> N01(0.0, 1.0);

        auto add_spectral_band = [&](double lam_peak, double amp_rms, double sigc, bool isotropic, double kpar_ratio) {
            double k0 = 2.0 * PI / lam_peak;
            std::vector<cpx> psi_k(ng, 0.0), bz_k(ng, 0.0), phi_k(ng, 0.0), uz_k(ng, 0.0);
            for (int i = 0; i < nx; ++i)
                for (int j = 0; j < ny; ++j) {
                    int c = i * ny + j;
                    if (!dealias[c] || (i == 0 && j == 0)) continue;
                    double kx = kx_arr[i], ky = ky_arr[j], k = std::hypot(kx, ky);
                    double env = 0.0;
                    if (isotropic) {
                        double dk = (k - k0) / (0.35 * k0);
                        env = std::exp(-0.5 * dk * dk);
                    } else {
                        double dkx = (std::abs(kx) - k0 * kpar_ratio) / (0.45 * k0 * kpar_ratio + 1e-6);
                        double dky = (std::abs(ky) - k0) / (0.45 * k0);
                        env = std::exp(-0.5 * (dkx * dkx + dky * dky));
                    }
                    if (env < 1e-3) continue;
                    cpx r1 = std::polar(env * std::abs(N01(rng)), 2.0 * PI * U01(rng));
                    cpx r2 = std::polar(env * std::abs(N01(rng)), 2.0 * PI * U01(rng));
                    cpx r3 = std::polar(env * std::abs(N01(rng)), 2.0 * PI * U01(rng));
                    cpx r4 = std::polar(env * std::abs(N01(rng)), 2.0 * PI * U01(rng));
                    psi_k[c] = r1 / k;
                    bz_k[c] = r2 * 1.4;
                    double c_ind = std::sqrt(std::max(0.0, 1.0 - sigc * sigc));
                    phi_k[c] = -sigc * psi_k[c] + c_ind * (r3 / k);
                    uz_k[c] = -sigc * bz_k[c] + c_ind * (r4 * 1.4);
                }
            std::vector<double> dBx(ng), dBy(ng), dBz(ng), dux(ng), duy(ng), duz(ng);
            std::vector<cpx> bxk(ng), byk(ng), uxk(ng), uyk(ng);
            for (int i = 0; i < nx; ++i)
                for (int j = 0; j < ny; ++j) {
                    int c = i * ny + j;
                    bxk[c] = cpx(0.0, ky_arr[j]) * psi_k[c];
                    byk[c] = cpx(0.0, -kx_arr[i]) * psi_k[c];
                    uxk[c] = cpx(0.0, ky_arr[j]) * phi_k[c];
                    uyk[c] = cpx(0.0, -kx_arr[i]) * phi_k[c];
                }
            fft.bwd(bxk, dBx); fft.bwd(byk, dBy); fft.bwd(bz_k, dBz);
            fft.bwd(uxk, dux); fft.bwd(uyk, duy); fft.bwd(uz_k, duz);
            double b2 = 0.0;
            for (int c = 0; c < ng; ++c) b2 += dBx[c]*dBx[c] + dBy[c]*dBy[c] + dBz[c]*dBz[c];
            double sc = (b2 > 1e-18) ? amp_rms / std::sqrt(b2 / ng) : 0.0;
            for (int c = 0; c < ng; ++c) {
                rbx[c] += sc * dBx[c]; rby[c] += sc * dBy[c]; rbz[c] += sc * dBz[c];
                rux[c] += sc * dux[c]; ruy[c] += sc * duy[c]; ruz[c] += sc * duz[c];
            }
        };

        if (cfg.mode == "beam_seed") {
            add_spectral_band(cfg.seed_lam, cfg.seed_amp, cfg.sigma_c0, true, 1.0);
        } else if (cfg.mode == "alfven_outward") {
            add_spectral_band(cfg.seed_lam, cfg.seed_amp, 1.0, false, 0.35);
        } else if (cfg.mode == "flux_rope_train") {
            double y1 = 0.40 * cfg.ly, y2 = 0.60 * cfg.ly, wcs = 2.5;
            double k_tear = 2.0 * PI * cfg.n_ropes / cfg.lx;
            for (int i = 0; i < nx; ++i) {
                double x = i * dx;
                for (int j = 0; j < ny; ++j) {
                    double y = j * dy;
                    int c = i * ny + j;
                    double prof = 0.5 * (std::tanh((y - y1) / wcs) - std::tanh((y - y2) / wcs));
                    double bx0 = 1.0 - 1.5 * prof;
                    double bz0 = std::sqrt(std::max(0.0, 1.2 * 1.2 - bx0 * bx0));
                    double env = std::exp(-0.5 * std::pow((y - y1) / (2.0 * wcs), 2))
                               + std::exp(-0.5 * std::pow((y - y2) / (2.0 * wcs), 2));
                    double dby = 0.20 * env * (std::sin(k_tear * x) + 0.4 * std::sin(0.5 * k_tear * x + 0.7) + 0.3 * std::sin(0.25 * k_tear * x + 1.9));
                    rbx[c] = bx0; rby[c] = dby; rbz[c] = bz0;
                }
            }
        } else if (cfg.mode == "shear_jet_khi") {
            double y1 = 0.5 * (cfg.ly - cfg.jet_w), y2 = 0.5 * (cfg.ly + cfg.jet_w);
            double sw = std::max(2.5, 0.10 * cfg.jet_w);
            for (int i = 0; i < nx; ++i) {
                double x = i * dx;
                for (int j = 0; j < ny; ++j) {
                    double y = j * dy;
                    int c = i * ny + j;
                    double prof = 0.5 * (std::tanh((y - y1) / sw) - std::tanh((y - y2) / sw));
                    rux[c] = cfg.jet_v * (prof - cfg.jet_w / cfg.ly);
                    double edge = std::exp(-0.5 * std::pow((y - y1) / sw, 2)) + std::exp(-0.5 * std::pow((y - y2) / sw, 2));
                    for (int m = 1; m <= 10; ++m) {
                        double km = 2.0 * PI * m / cfg.lx;
                        ruy[c] += 0.08 * edge * std::sin(km * x + 1.7 * m);
                    }
                }
            }
            if (cfg.jet_seed > 0.0) {
                std::vector<double> rbx0 = rbx, rby0 = rby, rbz0 = rbz, rux0 = rux, ruy0 = ruy, ruz0 = ruz;
                add_spectral_band(cfg.seed_lam, cfg.jet_seed, 0.0, true, 1.0);
                for (int i = 0; i < nx; ++i)
                    for (int j = 0; j < ny; ++j) {
                        double y = j * dy;
                        int c = i * ny + j;
                        double prof = 0.5 * (std::tanh((y - y1) / sw) - std::tanh((y - y2) / sw));
                        rbx[c] = rbx0[c] + prof * (rbx[c] - rbx0[c]);
                        rby[c] = rby0[c] + prof * (rby[c] - rby0[c]);
                        rbz[c] = rbz0[c] + prof * (rbz[c] - rbz0[c]);
                        rux[c] = rux0[c] + prof * (rux[c] - rux0[c]);
                        ruy[c] = ruy0[c] + prof * (ruy[c] - ruy0[c]);
                        ruz[c] = ruz0[c] + prof * (ruz[c] - ruz0[c]);
                    }
            }
        }

        fft.fwd(rs, U.f[0]); fft.fwd(rux, U.f[1]); fft.fwd(ruy, U.f[2]); fft.fwd(ruz, U.f[3]);
        fft.fwd(rbx, U.f[4]); fft.fwd(rby, U.f[5]); fft.fwd(rbz, U.f[6]);
        project_div_free(U);
    }

    inline double a_of_t(double t) const { return 1.0 + cfg.adot * t; }
    inline double cs2_of_a(double a) const { return 0.5 * cfg.beta0 * std::pow(a, -2.0 * (cfg.gamma_eos - 1.0)); }

    void deriv_x(const std::vector<cpx>& in, std::vector<double>& out) {
        for (int i = 0; i < nx; ++i) {
            cpx ikx(0.0, kx_arr[i]);
            for (int j = 0; j < ny; ++j) { int c = i * ny + j; wk[c] = dealias[c] ? ikx * in[c] : 0.0; }
        }
        fft.bwd(wk, out);
    }
    void deriv_y(const std::vector<cpx>& in, std::vector<double>& out) {
        for (int i = 0; i < nx; ++i)
            for (int j = 0; j < ny; ++j) { int c = i * ny + j; wk[c] = dealias[c] ? cpx(0.0, ky_arr[j]) * in[c] : 0.0; }
        fft.bwd(wk, out);
    }

    void eval_rhs(const State& S, double t, State& R, double& max_rate_out) {
        double a = a_of_t(t), ia = 1.0 / a, ia2 = ia * ia, a2 = a * a;
        double exp_rate = cfg.adot / a, cs2 = cs2_of_a(a);

        fft.bwd(S.f[0], rs);
        fft.bwd(S.f[1], rux); fft.bwd(S.f[2], ruy); fft.bwd(S.f[3], ruz);
        fft.bwd(S.f[4], rbx); fft.bwd(S.f[5], rby); fft.bwd(S.f[6], rbz);

        deriv_x(S.f[0], dsdx); deriv_y(S.f[0], dsdy);
        deriv_x(S.f[1], duxdx); deriv_y(S.f[1], duxdy);
        deriv_x(S.f[2], duydx); deriv_y(S.f[2], duydy);
        deriv_x(S.f[3], duzdx); deriv_y(S.f[3], duzdy);
        deriv_y(S.f[6], dbz_dy); deriv_x(S.f[6], dbz_dx);
        deriv_x(S.f[5], dby_dx); deriv_y(S.f[4], dbx_dy);

        double vmax = 1e-6, bmax = 1e-6, rhomin = 1.0;
        for (int c = 0; c < ng; ++c) {
            double s_cl = std::max(-2.5, std::min(3.0, rs[c]));
            double trho = std::exp(s_cl);
            double inv_rho = a2 / trho;
            if (trho < rhomin) rhomin = trho;

            double uxv = rux[c], uyv = ruy[c], uzv = ruz[c];
            double Bx = rbx[c] * ia2, By = rby[c] * ia, Bz = rbz[c] * ia;
            double Jx = ia2 * dbz_dy[c], Jy = -ia * dbz_dx[c], Jz = ia * dby_dx[c] - ia2 * ia * dbx_dy[c];

            double vm = std::sqrt(uxv*uxv + uyv*uyv + uzv*uzv);
            double bm = std::sqrt(Bx*Bx + By*By + Bz*Bz);
            double vfast = vm + std::sqrt(bm*bm * inv_rho + cs2);
            if (vfast > vmax) vmax = vfast;
            if (bm > bmax) bmax = bm;

            rhs_r[0][c] = -(uxv * dsdx[c] + ia * uyv * dsdy[c]) - (duxdx[c] + ia * duydy[c]);
            double fx = Jy * Bz - Jz * By, fy = Jz * Bx - Jx * Bz, fz = Jx * By - Jy * Bx;
            rhs_r[1][c] = -(uxv * duxdx[c] + ia * uyv * duxdy[c]) - cs2 * dsdx[c] + inv_rho * fx;
            rhs_r[2][c] = -(uxv * duydx[c] + ia * uyv * duydy[c]) - cs2 * ia * dsdy[c] + inv_rho * fy - exp_rate * uyv;
            rhs_r[3][c] = -(uxv * duzdx[c] + ia * uyv * duzdy[c]) + inv_rho * fz - exp_rate * uzv;

            double ex = -(uyv * Bz - uzv * By) + cfg.di0 * inv_rho * fx;
            double ey = -(uzv * Bx - uxv * Bz) + cfg.di0 * inv_rho * fy;
            double ez = -(uxv * By - uyv * Bx) + cfg.di0 * inv_rho * fz;
            rEx[c] = ex; rEy[c] = a * ey; rEz[c] = a * ez;
        }

        for (int m = 0; m < 4; ++m) fft.fwd(rhs_r[m], R.f[m]);
        fft.fwd(rEx, wEx); fft.fwd(rEy, wEy); fft.fwd(rEz, wEz);

        double hyp_scale = std::max(1.0, vmax * std::hypot(kx_cut, ky_cut * ia));
        for (int i = 0; i < nx; ++i) {
            double kx = kx_arr[i];
            for (int j = 0; j < ny; ++j) {
                int c = i * ny + j;
                if (!dealias[c]) { for (int m = 0; m < 7; ++m) R.f[m][c] = 0.0; continue; }
                double ky = ky_arr[j];
                double k2_phys = kx * kx + (ky * ia) * (ky * ia);
                double dh = hyp_arr[c] * hyp_scale;
                R.f[0][c] -= (0.5 * cfg.nu * k2_phys + dh) * S.f[0][c];
                R.f[1][c] -= (cfg.nu * k2_phys + dh) * S.f[1][c];
                R.f[2][c] -= (cfg.nu * k2_phys + dh) * S.f[2][c];
                R.f[3][c] -= (cfg.nu * k2_phys + dh) * S.f[3][c];
                R.f[4][c] = cpx(0.0, -ky) * wEz[c] - (cfg.eta * k2_phys + dh) * S.f[4][c];
                R.f[5][c] = cpx(0.0,  kx) * wEz[c] - (cfg.eta * k2_phys + dh) * S.f[5][c];
                R.f[6][c] = cpx(0.0, -kx) * wEy[c] + cpx(0.0, ky) * wEx[c] - (cfg.eta * k2_phys + dh) * S.f[6][c];
            }
        }
        double kmax_phys = std::hypot(kx_cut, ky_cut * ia);
        double rate_adv = vmax * kmax_phys;
        double rate_hall = cfg.di0 * (a2 / rhomin) * bmax * kmax_phys * kmax_phys;
        double rate_diff = std::max(cfg.nu, cfg.eta) * kmax_phys * kmax_phys + cfg.nu4 * hyp_scale;
        max_rate_out = std::max({rate_adv, rate_hall, rate_diff, 1e-3});
    }

    void print_diagnostics(int step, double t) {
        double a = a_of_t(t), B0 = 1.0 / (a * a), di_loc = a;
        fft.bwd(U.f[0], rs);
        fft.bwd(U.f[1], rux); fft.bwd(U.f[2], ruy); fft.bwd(U.f[3], ruz);
        fft.bwd(U.f[4], rbx); fft.bwd(U.f[5], rby); fft.bwd(U.f[6], rbz);

        std::vector<double> Bx(ng), By(ng), Bz(ng);
        double mean_B = 0.0, mean_B2 = 0.0, mean_n = 0.0, mean_n2 = 0.0;
        double dBx2 = 0.0, dBy2 = 0.0, dBz2 = 0.0, min_Bx = 1e9;
        double sum_uvA = 0.0, sum_u2 = 0.0, sum_vA2 = 0.0;
        int n_rev = 0;

        double uxm = 0.0, uym = 0.0, uzm = 0.0;
        for (int c = 0; c < ng; ++c) { uxm += rux[c]; uym += ruy[c]; uzm += ruz[c]; }
        uxm /= ng; uym /= ng; uzm /= ng;

        for (int c = 0; c < ng; ++c) {
            Bx[c] = rbx[c] / (a * a); By[c] = rby[c] / a; Bz[c] = rbz[c] / a;
            if (Bx[c] < 0.0) n_rev++;
            if (Bx[c] < min_Bx) min_Bx = Bx[c];
            double bm = std::sqrt(Bx[c]*Bx[c] + By[c]*By[c] + Bz[c]*Bz[c]);
            mean_B += bm; mean_B2 += bm * bm;
            double trho = std::exp(std::max(-2.5, std::min(3.0, rs[c])));
            mean_n += trho; mean_n2 += trho * trho;
            double dbx = Bx[c] - B0, dby = By[c], dbz = Bz[c];
            dBx2 += dbx*dbx; dBy2 += dby*dby; dBz2 += dbz*dbz;
            double dux = rux[c] - uxm, duy = ruy[c] - uym, duz = ruz[c] - uzm;
            double inv_sr = a / std::sqrt(trho);
            double dvax = dbx * inv_sr, dvay = dby * inv_sr, dvaz = dbz * inv_sr;
            sum_uvA += dux*dvax + duy*dvay + duz*dvaz;
            sum_u2 += dux*dux + duy*duy + duz*duz;
            sum_vA2 += dvax*dvax + dvay*dvay + dvaz*dvaz;
        }
        mean_B /= ng; mean_B2 /= ng; mean_n /= ng; mean_n2 /= ng;
        double C_B = std::sqrt(std::max(0.0, mean_B2 - mean_B*mean_B)) / std::max(mean_B, 1e-12);
        double C_n = std::sqrt(std::max(0.0, mean_n2 - mean_n*mean_n)) / std::max(mean_n, 1e-12);
        double sigC = 2.0 * sum_uvA / std::max(sum_u2 + sum_vA2, 1e-15);

        double wsum = 0.0, kr_sum = 0.0, kt_sum = 0.0, kinv_sum = 0.0, max_div = 0.0;
        for (int i = 0; i < nx; ++i) {
            double kx = std::abs(kx_arr[i]);
            for (int j = 0; j < ny; ++j) {
                int c = i * ny + j;
                if (i == 0 && j == 0) continue;
                double ky_p = std::abs(ky_arr[j]) / a;
                double divc = std::abs(kx_arr[i] * U.f[4][c] + ky_arr[j] * U.f[5][c]) / ng;
                if (divc > max_div) max_div = divc;
                double pwr = std::norm(U.f[4][c]) / (a*a*a*a) + std::norm(U.f[5][c]) / (a*a) + std::norm(U.f[6][c]) / (a*a);
                wsum += pwr; kr_sum += pwr * kx; kt_sum += pwr * ky_p;
                double km = std::hypot(kx, ky_p);
                if (km > 0) kinv_sum += pwr / km;
            }
        }
        double lamR_di = (kr_sum > 0) ? (2.0 * PI / (kr_sum / wsum)) / di_loc : 0.0;
        double lamT_di = (kt_sum > 0) ? (2.0 * PI / (kt_sum / wsum)) / di_loc : 0.0;
        double lint_di = (wsum > 0) ? (2.0 * PI * (kinv_sum / wsum)) / di_loc : 0.0;
        double kpar_di = (wsum > 0) ? (kr_sum / wsum) * di_loc : 0.0;

        std::vector<int> vis(ng, 0);
        int npat = 0;
        double max_deq_di = 0.0, max_lr_di = 0.0, max_lt_di = 0.0;
        double cell_area = dx * (dy * a);
        for (int i = 0; i < nx; ++i)
            for (int j = 0; j < ny; ++j) {
                int c0 = i * ny + j;
                if (Bx[c0] < 0.0 && !vis[c0]) {
                    npat++;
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
                            int ni = (ci + di4[d] + nx) % nx, nj = (cj + dj4[d] + ny) % ny;
                            int nci = ni * ny + nj;
                            if (Bx[nci] < 0.0 && !vis[nci]) { vis[nci] = 1; q.push({ni, nj}); }
                        }
                    }
                    double deq = std::sqrt(4.0 * cnt * cell_area / PI) / di_loc;
                    double lr = ((imax - imin + 1) * dx) / di_loc;
                    double lt = ((jmax - jmin + 1) * dy * a) / di_loc;
                    if (deq > max_deq_di) { max_deq_di = deq; max_lr_di = lr; max_lt_di = lt; }
                }
            }

        printf("STEP %5d t=%6.2f a=%5.2f | dBR=%5.2f dBT=%5.2f dBN=%5.2f | fRev=%6.4f minBR=%+6.2f | "
               "Np=%3d Dmax/di=%6.2f Lr/di=%6.2f Lt/di=%6.2f | lamR/di=%6.2f lamT/di=%6.2f Lint/di=%6.2f kpar*di=%5.2f | "
               "CB=%4.2f Cn=%4.2f sigC=%+5.2f | div=%7.1e\n",
               step, t, a,
               std::sqrt(dBx2 / ng) / B0, std::sqrt(dBy2 / ng) / B0, std::sqrt(dBz2 / ng) / B0,
               (double)n_rev / ng, min_Bx / B0,
               npat, max_deq_di, max_lr_di, max_lt_di,
               lamR_di, lamT_di, lint_di, kpar_di,
               C_B, C_n, sigC, max_div);
        fflush(stdout);
    }

    void run() {
        double t = 0.0, next_diag = cfg.diag_dt;
        int step = 0;
        print_diagnostics(0, 0.0);
        while (t < cfg.tmax - 1e-9) {
            double r1 = 1.0, rd = 1.0;
            eval_rhs(U, t, k1, r1);
            double dt = std::min(cfg.dt_max, cfg.cfl / r1);
            if (t + dt > cfg.tmax) dt = cfg.tmax - t;
            if (dt < 1e-6) { std::cerr << "dt collapsed at t=" << t << "\n"; break; }
            for (int m = 0; m < 7; ++m) for (int c = 0; c < ng; ++c) Utmp.f[m][c] = U.f[m][c] + 0.5 * dt * k1.f[m][c];
            eval_rhs(Utmp, t + 0.5 * dt, k2, rd);
            for (int m = 0; m < 7; ++m) for (int c = 0; c < ng; ++c) Utmp.f[m][c] = U.f[m][c] + 0.5 * dt * k2.f[m][c];
            eval_rhs(Utmp, t + 0.5 * dt, k3, rd);
            for (int m = 0; m < 7; ++m) for (int c = 0; c < ng; ++c) Utmp.f[m][c] = U.f[m][c] + dt * k3.f[m][c];
            eval_rhs(Utmp, t + dt, k4, rd);
            for (int m = 0; m < 7; ++m) for (int c = 0; c < ng; ++c)
                U.f[m][c] += (dt / 6.0) * (k1.f[m][c] + 2.0 * k2.f[m][c] + 2.0 * k3.f[m][c] + k4.f[m][c]);
            project_div_free(U);
            t += dt; step++;
            if (t >= next_diag - 1e-9 || t >= cfg.tmax - 1e-9) {
                print_diagnostics(step, t);
                next_diag += cfg.diag_dt;
            }
        }
    }
};

int main(int argc, char** argv) {
    MHDConfig cfg;
    for (int i = 1; i < argc; ++i) {
        std::string k = argv[i];
        auto next_d = [&]() { return std::atof(argv[++i]); };
        auto next_i = [&]() { return std::atoi(argv[++i]); };
        if (k == "--mode") cfg.mode = argv[++i];
        else if (k == "--nx") cfg.nx = next_i();
        else if (k == "--ny") cfg.ny = next_i();
        else if (k == "--lx") cfg.lx = next_d();
        else if (k == "--ly") cfg.ly = next_d();
        else if (k == "--di0") cfg.di0 = next_d();
        else if (k == "--beta0") cfg.beta0 = next_d();
        else if (k == "--gamma") cfg.gamma_eos = next_d();
        else if (k == "--adot") cfg.adot = next_d();
        else if (k == "--tmax") cfg.tmax = next_d();
        else if (k == "--dtmax") cfg.dt_max = next_d();
        else if (k == "--nu") cfg.nu = next_d();
        else if (k == "--eta") cfg.eta = next_d();
        else if (k == "--nu4") cfg.nu4 = next_d();
        else if (k == "--lam") cfg.seed_lam = next_d();
        else if (k == "--amp") cfg.seed_amp = next_d();
        else if (k == "--sigc") cfg.sigma_c0 = next_d();
        else if (k == "--jetw") cfg.jet_w = next_d();
        else if (k == "--jetv") cfg.jet_v = next_d();
        else if (k == "--jetseed") cfg.jet_seed = next_d();
        else if (k == "--nropes") cfg.n_ropes = next_i();
        else if (k == "--seed") cfg.seed = next_i();
        else if (k == "--diagdt") cfg.diag_dt = next_d();
        else if (k == "--pic") cfg.pic_file = argv[++i];
        else if (k == "--cfl") cfg.cfl = next_d();
    }
    EBMHallMHD sim;
    sim.init(cfg);
    sim.run();
    return 0;
}
