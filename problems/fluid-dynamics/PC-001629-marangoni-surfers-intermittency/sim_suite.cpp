// PC-001629 Production Verification Simulation Suite (Self-Contained C++17 + OpenMP)
// Zero external dependencies (built-in precomputed-twiddle radix-2 2D FFT).
//
// Runs three decoupled verification suites and outputs structured JSON to stdout:
//   Suite A (M0..M7): 2D coupled chemical-PDE + inertial Marangoni-surfer surgical interventions
//     M0: PRX-2020-matched bursty Langmuir N=30 (L=140 mm)
//     M1: Scale-separated baseline N=120 (L=280 mm, l_c=25.4 mm, hard steric e=0.85, NO pairwise visc)
//     M2: M1 + isotropic pairwise viscous dissipation range (eta_diss=11 mm, gamma_p=25/s, l_mem~7.2 mm)
//     M3: M1 + isotropic pairwise viscosity SHORT-MEMORY (eta_diss=11 mm, drag=14/s -> l_mem~1.7 mm)
//     M4: M1 + hydrodynamic Stokes lubrication range (eta_diss=11 mm, gamma_p=12/s)
//     M5: M1 + continuum viscous flow filter (eta_diss=11 mm)
//     M6: M1 + strongly inelastic collisions (e=0.25)
//     M7: M1 + purely soft repulsion (ZERO hard collisions)
//   Suite B (C1a, C1b): 2D Forced Compressible Burgers direct-cascade positive control
//     C1a: Eulerian viscous Burgers (nu=2.0)
//     C1b: Hard-core colliding disks (N=256, D=5 mm, nu=0.2)
//   Suite C (C2a..C2d): 2D Incompressible K62 Multifractal Vortex Cascade positive control (div u = 0, g(r)=1)
//     C2a: Multifractal (mu=0.45) + viscous cutoff (eta=12 mm, point tracers)
//     C2b: Multifractal (mu=0.45) + hard-core disk collisions (D=5 mm, NO viscous cutoff)
//     C2c: Non-intermittent K41 (mu=0.00) + viscous cutoff (eta=12 mm, point tracers)
//     C2d: 3D-NS-like (mu=0.25) + hard-core disk collisions (D=5 mm, NO viscous cutoff) + sparse N=30 bootstrap

#include <algorithm>
#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>
#include <omp.h>

static constexpr double PI = 3.14159265358979323846;

inline double wrap(double x, double L) { return x - L * std::floor(x / L); }
inline double min_img(double dx, double L) {
    if (dx > 0.5 * L) dx -= L;
    if (dx < -0.5 * L) dx += L;
    return dx;
}

struct FastFFT2D {
    int M;
    std::vector<int> bitrev;
    std::vector<std::vector<std::complex<double>>> tw_fwd, tw_inv;
    explicit FastFFT2D(int m) : M(m), bitrev(m) {
        int logm = 0;
        while ((1 << logm) < M) logm++;
        for (int i = 0; i < M; i++) {
            int r = 0;
            for (int b = 0; b < logm; b++) if (i & (1 << b)) r |= (1 << (logm - 1 - b));
            bitrev[i] = r;
        }
        for (int len = 2; len <= M; len <<= 1) {
            int half = len >> 1;
            std::vector<std::complex<double>> wf(half), wi(half);
            for (int j = 0; j < half; j++) {
                double ang = 2.0 * PI * j / len;
                wf[j] = {std::cos(ang), -std::sin(ang)};
                wi[j] = {std::cos(ang),  std::sin(ang)};
            }
            tw_fwd.push_back(std::move(wf));
            tw_inv.push_back(std::move(wi));
        }
    }
    inline void fft1d(std::complex<double>* a, bool invert) const {
        for (int i = 0; i < M; i++) {
            int j = bitrev[i];
            if (i < j) std::swap(a[i], a[j]);
        }
        const auto& tw = invert ? tw_inv : tw_fwd;
        int stage = 0;
        for (int len = 2; len <= M; len <<= 1, stage++) {
            int half = len >> 1;
            const auto* w = tw[stage].data();
            for (int i = 0; i < M; i += len) {
                for (int j = 0; j < half; j++) {
                    auto u = a[i + j];
                    auto v = a[i + j + half] * w[j];
                    a[i + j] = u + v;
                    a[i + j + half] = u - v;
                }
            }
        }
        if (invert) {
            double invM = 1.0 / M;
            for (int i = 0; i < M; i++) a[i] *= invM;
        }
    }
    void transform(std::vector<std::complex<double>>& g, bool invert) const {
        std::vector<std::complex<double>> buf(M);
        for (int y = 0; y < M; y++) fft1d(&g[y * M], invert);
        for (int x = 0; x < M; x++) {
            for (int y = 0; y < M; y++) buf[y] = g[y * M + x];
            fft1d(buf.data(), invert);
            for (int y = 0; y < M; y++) g[y * M + x] = buf[y];
        }
    }
};

struct BinData {
    int nbins = 24;
    double rmin = 4.8, rmax = 100.0;
    std::vector<double> r_c, r_lo, r_hi, cnt, g_r;
    std::vector<std::vector<double>> Sp; // p=1..8
    std::vector<double> S3s, Sav, Qflux, Wpar_mean;
    std::vector<double> cnt_in, cnt_out, s2_in, s2_out, s4_in, s4_out;
    // Block bootstrap accumulators (8 temporal blocks for error bars!)
    static constexpr int NBLK = 8;
    std::vector<std::vector<double>> blk_cnt, blk_S2, blk_S3, blk_S4, blk_S6, blk_S8;

    BinData(int nb = 24, double r0 = 4.8, double r1 = 100.0) : nbins(nb), rmin(r0), rmax(r1) {
        r_c.resize(nb); r_lo.resize(nb); r_hi.resize(nb);
        double lr0 = std::log(r0), lr1 = std::log(r1);
        for (int b = 0; b < nb; b++) {
            r_lo[b] = std::exp(lr0 + (lr1 - lr0) * b / nb);
            r_hi[b] = std::exp(lr0 + (lr1 - lr0) * (b + 1) / nb);
            r_c[b]  = std::sqrt(r_lo[b] * r_hi[b]);
        }
        cnt.assign(nb, 0.0); g_r.assign(nb, 0.0);
        Sp.assign(9, std::vector<double>(nb, 0.0));
        S3s.assign(nb, 0.0); Sav.assign(nb, 0.0); Qflux.assign(nb, 0.0); Wpar_mean.assign(nb, 0.0);
        cnt_in.assign(nb, 0.0); cnt_out.assign(nb, 0.0);
        s2_in.assign(nb, 0.0); s2_out.assign(nb, 0.0);
        s4_in.assign(nb, 0.0); s4_out.assign(nb, 0.0);
        blk_cnt.assign(NBLK, std::vector<double>(nb, 0.0));
        blk_S2.assign(NBLK, std::vector<double>(nb, 0.0));
        blk_S3.assign(NBLK, std::vector<double>(nb, 0.0));
        blk_S4.assign(NBLK, std::vector<double>(nb, 0.0));
        blk_S6.assign(NBLK, std::vector<double>(nb, 0.0));
        blk_S8.assign(NBLK, std::vector<double>(nb, 0.0));
    }
};

struct MarParams {
    std::string id, label;
    int N = 120, M = 128;
    double L = 280.0, a = 2.5, sig_s = 3.0;
    double D_diff = 90.0, alpha = 0.14, s0 = 1.0;
    double M_force = 1.5e6, c0 = 0.030, drag = 3.5;
    double k_steric = 1.5e4, e_rest = 0.85;
    bool soft_core = false;
    int visc_mode = 0; // 0=none, 1=DPD pairwise, 2=Stokes lubrication, 3=Continuum viscous filter
    double gamma_pair = 0.0, eta_diss = 11.0;
    double dt = 0.006;
    int n_warmup = 1800, n_steps = 6000, sample_every = 4;
    double rmax_stat = 100.0;
    unsigned seed = 42;
};

struct CaseResult {
    std::string id, label;
    int N = 0;
    double L = 0, l_c = 0, sig_vx = 0, sig_v = 0, kurt_vx = 0, kurt_ax = 0, l_mem = 0;
    long long hard_contacts = 0;
    BinData bins;
};

static std::string to_json(const CaseResult& R) {
    std::ostringstream os;
    os << std::scientific << std::setprecision(6);
    os << "  {\n";
    os << "    \"id\": \"" << R.id << "\",\n";
    os << "    \"label\": \"" << R.label << "\",\n";
    os << "    \"N\": " << R.N << ", \"L\": " << R.L << ", \"l_c\": " << R.l_c
       << ", \"sig_vx\": " << R.sig_vx << ", \"sig_v\": " << R.sig_v
       << ", \"kurt_vx\": " << R.kurt_vx << ", \"kurt_ax\": " << R.kurt_ax
       << ", \"l_mem\": " << R.l_mem << ", \"hard_contacts\": " << R.hard_contacts << ",\n";
    os << "    \"bins\": [\n";
    bool first = true;
    for (int b = 0; b < R.bins.nbins; b++) {
        if (R.bins.cnt[b] < 20.0) continue;
        if (!first) os << ",\n";
        first = false;
        double c = R.bins.cnt[b];
        os << "      {\"r\": " << R.bins.r_c[b] << ", \"cnt\": " << (long long)c
           << ", \"g\": " << R.bins.g_r[b]
           << ", \"Sp\": [";
        for (int p = 1; p <= 8; p++) os << (p > 1 ? ", " : "") << (R.bins.Sp[p][b] / c);
        double ci = std::max(1.0, R.bins.cnt_in[b]), co = std::max(1.0, R.bins.cnt_out[b]);
        os << "], \"S3s\": " << (R.bins.S3s[b] / c)
           << ", \"Sav\": " << (R.bins.Sav[b] / c)
           << ", \"Qflux\": " << (R.bins.Qflux[b] / c)
           << ", \"Wpar\": " << (R.bins.Wpar_mean[b] / c)
           << ", \"frac_in\": " << (R.bins.cnt_in[b] / c)
           << ", \"s2_in\": " << (R.bins.s2_in[b] / ci)
           << ", \"s2_out\": " << (R.bins.s2_out[b] / co)
           << ", \"s4_in\": " << (R.bins.s4_in[b] / ci)
           << ", \"s4_out\": " << (R.bins.s4_out[b] / co)
           << ", \"blk_S2\": [";
        for (int k = 0; k < BinData::NBLK; k++) {
            double bc = std::max(1.0, R.bins.blk_cnt[k][b]);
            os << (k > 0 ? "," : "") << (R.bins.blk_S2[k][b] / bc);
        }
        os << "], \"blk_S3\": [";
        for (int k = 0; k < BinData::NBLK; k++) {
            double bc = std::max(1.0, R.bins.blk_cnt[k][b]);
            os << (k > 0 ? "," : "") << (R.bins.blk_S3[k][b] / bc);
        }
        os << "], \"blk_S4\": [";
        for (int k = 0; k < BinData::NBLK; k++) {
            double bc = std::max(1.0, R.bins.blk_cnt[k][b]);
            os << (k > 0 ? "," : "") << (R.bins.blk_S4[k][b] / bc);
        }
        os << "], \"blk_S6\": [";
        for (int k = 0; k < BinData::NBLK; k++) {
            double bc = std::max(1.0, R.bins.blk_cnt[k][b]);
            os << (k > 0 ? "," : "") << (R.bins.blk_S6[k][b] / bc);
        }
        os << "]}";
    }
    os << "\n    ]\n  }";
    return os.str();
}

// ---------- SUITE A: 2D MARANGONI SURFER PDE + INERTIAL PARTICLES ----------
CaseResult run_marangoni(const MarParams& P) {
    const int M = P.M, M2 = M * M;
    const double dx = P.L / M, inv_dx = 1.0 / dx, dk = 2.0 * PI / P.L;
    FastFFT2D fft(M);

    std::vector<double> kx(M), ky(M);
    for (int i = 0; i < M; i++) {
        int ki = (i <= M / 2) ? i : i - M;
        kx[i] = ki * dk; ky[i] = ki * dk;
    }
    std::vector<double> decay(M2), src_fac(M2), g_filt(M2), f_filt(M2);
    for (int y = 0; y < M; y++) {
        for (int x = 0; x < M; x++) {
            double k2 = kx[x] * kx[x] + ky[y] * ky[y];
            double rate = P.D_diff * k2 + P.alpha;
            double dec = std::exp(-rate * P.dt);
            decay[y * M + x] = dec;
            src_fac[y * M + x] = (rate > 1e-12) ? (1.0 - dec) / rate : P.dt;
            g_filt[y * M + x] = std::exp(-0.5 * k2 * P.sig_s * P.sig_s);
            double sv = (P.visc_mode == 3) ? (0.5 * P.eta_diss) : P.sig_s;
            f_filt[y * M + x] = std::exp(-0.5 * k2 * sv * sv);
        }
    }

    std::mt19937_64 rng(P.seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::vector<double> rx(P.N), ry(P.N), vx(P.N), vy(P.N), ax(P.N, 0.0), ay(P.N, 0.0);
    for (int i = 0; i < P.N; i++) {
        bool ok = false;
        for (int tries = 0; tries < 20000 && !ok; tries++) {
            rx[i] = u01(rng) * P.L; ry[i] = u01(rng) * P.L; ok = true;
            for (int j = 0; j < i; j++) {
                double ddx = min_img(rx[i] - rx[j], P.L), ddy = min_img(ry[i] - ry[j], P.L);
                if (ddx * ddx + ddy * ddy < (2.1 * P.a) * (2.1 * P.a)) { ok = false; break; }
            }
        }
        double ang = 2.0 * PI * u01(rng);
        vx[i] = 14.0 * std::cos(ang); vy[i] = 14.0 * std::sin(ang);
    }

    std::vector<std::complex<double>> c_hat(M2, 0.0), s_grid(M2, 0.0), c_grid(M2, 0.0);
    std::vector<std::complex<double>> gx_grid(M2, 0.0), gy_grid(M2, 0.0);
    std::vector<double> fx_field(M2, 0.0), fy_field(M2, 0.0);

    auto interp = [&](const std::vector<double>& f, double x, double y) {
        double gx = x * inv_dx, gy = y * inv_dx;
        int ix = (int)std::floor(gx), iy = (int)std::floor(gy);
        double fx_ = gx - ix, fy_ = gy - iy;
        int ix0 = ((ix % M) + M) % M, ix1 = (ix0 + 1) % M;
        int iy0 = ((iy % M) + M) % M, iy1 = (iy0 + 1) % M;
        return (1 - fx_) * (1 - fy_) * f[iy0 * M + ix0] + fx_ * (1 - fy_) * f[iy0 * M + ix1]
             + (1 - fx_) * fy_ * f[iy1 * M + ix0]       + fx_ * fy_ * f[iy1 * M + ix1];
    };

    CaseResult R;
    R.id = P.id; R.label = P.label; R.N = P.N; R.L = P.L;
    R.l_c = std::sqrt(P.D_diff / P.alpha);
    R.bins = BinData(24, 4.8, P.rmax_stat);
    double lrmin = std::log(R.bins.rmin), lrmax = std::log(R.bins.rmax);
    double inv_dlr = R.bins.nbins / (lrmax - lrmin);

    double gamma_contact = 0.0;
    if (P.e_rest < 0.9999) {
        double ln_e = std::log(std::max(P.e_rest, 0.01));
        double zeta = -ln_e / std::sqrt(PI * PI + ln_e * ln_e);
        gamma_contact = 2.0 * zeta * std::sqrt(2.0 * P.k_steric);
    }

    double vx2 = 0, vx4 = 0, ax2 = 0, ax4 = 0, v2s = 0, n_frames = 0;
    int total_steps = P.n_warmup + P.n_steps;
    for (int step = 0; step < total_steps; step++) {
        std::fill(s_grid.begin(), s_grid.end(), std::complex<double>(0.0, 0.0));
        double w_norm = P.s0 / (dx * dx);
        for (int i = 0; i < P.N; i++) {
            double gx = rx[i] * inv_dx, gy = ry[i] * inv_dx;
            int ix = (int)std::floor(gx), iy = (int)std::floor(gy);
            double fx_ = gx - ix, fy_ = gy - iy;
            int ix0 = ((ix % M) + M) % M, ix1 = (ix0 + 1) % M;
            int iy0 = ((iy % M) + M) % M, iy1 = (iy0 + 1) % M;
            s_grid[iy0 * M + ix0] += w_norm * (1 - fx_) * (1 - fy_);
            s_grid[iy0 * M + ix1] += w_norm * fx_ * (1 - fy_);
            s_grid[iy1 * M + ix0] += w_norm * (1 - fx_) * fy_;
            s_grid[iy1 * M + ix1] += w_norm * fx_ * fy_;
        }
        fft.transform(s_grid, false);
        for (int idx = 0; idx < M2; idx++) {
            c_hat[idx] = c_hat[idx] * decay[idx] + s_grid[idx] * g_filt[idx] * src_fac[idx];
            c_grid[idx] = c_hat[idx];
            int y = idx / M, x = idx % M;
            gx_grid[idx] = std::complex<double>(0.0, kx[x]) * c_hat[idx];
            gy_grid[idx] = std::complex<double>(0.0, ky[y]) * c_hat[idx];
        }
        fft.transform(c_grid, true); fft.transform(gx_grid, true); fft.transform(gy_grid, true);
        for (int idx = 0; idx < M2; idx++) {
            double cval = std::max(0.0, c_grid[idx].real());
            double fac = P.c0 / (cval + P.c0);
            double pre = -P.M_force * fac * fac;
            gx_grid[idx] = {pre * gx_grid[idx].real(), 0.0};
            gy_grid[idx] = {pre * gy_grid[idx].real(), 0.0};
        }
        fft.transform(gx_grid, false); fft.transform(gy_grid, false);
        for (int idx = 0; idx < M2; idx++) { gx_grid[idx] *= f_filt[idx]; gy_grid[idx] *= f_filt[idx]; }
        fft.transform(gx_grid, true); fft.transform(gy_grid, true);
        for (int idx = 0; idx < M2; idx++) {
            fx_field[idx] = gx_grid[idx].real();
            fy_field[idx] = gy_grid[idx].real();
        }

        std::vector<double> fx(P.N, 0.0), fy(P.N, 0.0);
        for (int i = 0; i < P.N; i++) {
            fx[i] = interp(fx_field, rx[i], ry[i]) - P.drag * vx[i];
            fy[i] = interp(fy_field, rx[i], ry[i]) - P.drag * vy[i];
        }

        double d_cut = 2.0 * P.a;
        double max_r = std::max(d_cut, (P.visc_mode == 1 || P.visc_mode == 2) ? P.eta_diss : (P.soft_core ? 2.5 * d_cut : d_cut));
        double max_r2 = max_r * max_r;
        for (int i = 0; i < P.N; i++) {
            for (int j = i + 1; j < P.N; j++) {
                double ddx = min_img(rx[i] - rx[j], P.L), ddy = min_img(ry[i] - ry[j], P.L);
                double r2 = ddx * ddx + ddy * ddy;
                if (r2 >= max_r2 || r2 < 1e-18) continue;
                double r = std::sqrt(r2), nx = ddx / r, ny = ddy / r;
                double dvx = vx[i] - vx[j], dvy = vy[i] - vy[j];
                double vn = dvx * nx + dvy * ny;

                if (!P.soft_core && r < d_cut) {
                    if (step >= P.n_warmup) R.hard_contacts++;
                    double fn = P.k_steric * (d_cut - r) - gamma_contact * vn;
                    if (fn < 0.0) fn = 0.0;
                    fx[i] += fn * nx; fy[i] += fn * ny;
                    fx[j] -= fn * nx; fy[j] -= fn * ny;
                } else if (P.soft_core && r < 2.5 * d_cut) {
                    double fn = 250.0 * std::exp(-(r - d_cut) / (0.6 * P.a));
                    fx[i] += fn * nx; fy[i] += fn * ny;
                    fx[j] -= fn * nx; fy[j] -= fn * ny;
                }

                if (P.visc_mode == 1 && r < P.eta_diss) {
                    double w = 1.0 - std::max(0.0, r - d_cut) / std::max(1e-6, P.eta_diss - d_cut);
                    w = w * w;
                    fx[i] -= P.gamma_pair * w * dvx; fy[i] -= P.gamma_pair * w * dvy;
                    fx[j] += P.gamma_pair * w * dvx; fy[j] += P.gamma_pair * w * dvy;
                } else if (P.visc_mode == 2 && r < P.eta_diss) {
                    double gap = std::max(0.2 * P.a, r - d_cut);
                    double w = (P.a / gap) - (P.a / std::max(0.2 * P.a, P.eta_diss - d_cut));
                    if (w > 0.0) {
                        double fn_v = -P.gamma_pair * w * vn;
                        fx[i] += fn_v * nx; fy[i] += fn_v * ny;
                        fx[j] -= fn_v * nx; fy[j] -= fn_v * ny;
                    }
                }
            }
        }

        for (int i = 0; i < P.N; i++) {
            ax[i] = fx[i]; ay[i] = fy[i];
            vx[i] += ax[i] * P.dt; vy[i] += ay[i] * P.dt;
            rx[i] = wrap(rx[i] + vx[i] * P.dt, P.L);
            ry[i] = wrap(ry[i] + vy[i] * P.dt, P.L);
        }

        if (step >= P.n_warmup && ((step - P.n_warmup) % P.sample_every == 0)) {
            int blk = std::min(BinData::NBLK - 1, (int)((long long)(step - P.n_warmup) * BinData::NBLK / P.n_steps));
            n_frames += 1.0;
            for (int i = 0; i < P.N; i++) {
                v2s += vx[i] * vx[i] + vy[i] * vy[i];
                vx2 += vx[i] * vx[i]; vx4 += std::pow(vx[i], 4);
                ax2 += ax[i] * ax[i]; ax4 += std::pow(ax[i], 4);
            }
            for (int i = 0; i < P.N; i++) {
                for (int j = i + 1; j < P.N; j++) {
                    double ddx = min_img(rx[i] - rx[j], P.L), ddy = min_img(ry[i] - ry[j], P.L);
                    double r = std::sqrt(ddx * ddx + ddy * ddy);
                    if (r < R.bins.rmin || r >= R.bins.rmax) continue;
                    int b = (int)((std::log(r) - lrmin) * inv_dlr);
                    if (b < 0 || b >= R.bins.nbins) continue;
                    double nx = ddx / r, ny = ddy / r;
                    double dvx = vx[i] - vx[j], dvy = vy[i] - vy[j];
                    double dax = ax[i] - ax[j], day = ay[i] - ay[j];
                    double du = dvx * nx + dvy * ny;
                    double adu = std::abs(du), du2 = du * du, du4 = du2 * du2, du6 = du4 * du2;
                    R.bins.cnt[b] += 1.0;
                    double pwr = adu;
                    for (int p = 1; p <= 8; p++) { R.bins.Sp[p][b] += pwr; pwr *= adu; }
                    R.bins.S3s[b] += du * du2;
                    R.bins.Sav[b] += dvx * dax + dvy * day;
                    R.bins.Qflux[b] += 0.5 * (dvx * dvx + dvy * dvy) * du;
                    R.bins.Wpar_mean[b] += du;
                    if (du < 0.0) { R.bins.cnt_in[b] += 1.0; R.bins.s2_in[b] += du2; R.bins.s4_in[b] += du4; }
                    else          { R.bins.cnt_out[b] += 1.0; R.bins.s2_out[b] += du2; R.bins.s4_out[b] += du4; }
                    R.bins.blk_cnt[blk][b] += 1.0;
                    R.bins.blk_S2[blk][b] += du2;
                    R.bins.blk_S3[blk][b] += adu * du2;
                    R.bins.blk_S4[blk][b] += du4;
                    R.bins.blk_S6[blk][b] += du6;
                    R.bins.blk_S8[blk][b] += du4 * du4;
                }
            }
        }
    }

    double ns = n_frames * P.N;
    R.sig_vx = std::sqrt(vx2 / ns);
    R.sig_v = std::sqrt(v2s / ns);
    R.kurt_vx = (vx4 / ns) / std::pow(vx2 / ns, 2);
    R.kurt_ax = (ax4 / ns) / std::pow(ax2 / ns, 2);
    R.l_mem = R.sig_v / P.drag;
    double rho_pair = 0.5 * P.N * (P.N - 1) / (P.L * P.L);
    for (int b = 0; b < R.bins.nbins; b++) {
        double area = PI * (R.bins.r_hi[b] * R.bins.r_hi[b] - R.bins.r_lo[b] * R.bins.r_lo[b]);
        R.bins.g_r[b] = R.bins.cnt[b] / (n_frames * rho_pair * area);
    }
    return R;
}

// ---------- SUITE B: 2D FORCED BURGERS POSITIVE CONTROL ----------
CaseResult run_burgers(const std::string& id, const std::string& label, int Np, double nu,
                       double a_disk, bool hard_coll, bool sample_eulerian, int n_steps) {
    const int M = 128, M2 = M * M;
    const double L = 140.0, dx = L / M, inv_dx = 1.0 / dx, inv_dx2 = inv_dx * inv_dx, dt = 0.004;
    std::vector<double> ux(M2, 0.0), uy(M2, 0.0), ux_n(M2, 0.0), uy_n(M2, 0.0);
    std::mt19937_64 rng(777);
    std::normal_distribution<double> n01(0.0, 1.0);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    struct Mode { int mx, my; double a, b; };
    std::vector<Mode> modes = {{1,0,0,0},{0,1,0,0},{1,1,0,0},{1,-1,0,0},{2,0,0,0},{0,2,0,0}};
    double dk = 2.0 * PI / L;
    std::vector<std::vector<double>> fx_m(modes.size(), std::vector<double>(M2)), fy_m(modes.size(), std::vector<double>(M2));
    std::vector<std::vector<double>> fx_ms(modes.size(), std::vector<double>(M2)), fy_ms(modes.size(), std::vector<double>(M2));
    for (size_t m = 0; m < modes.size(); m++) {
        double kx = modes[m].mx * dk, ky = modes[m].my * dk;
        for (int y = 0; y < M; y++) for (int x = 0; x < M; x++) {
            double ph = kx * (x * dx) + ky * (y * dx), c = std::cos(ph), s = std::sin(ph);
            fx_m[m][y*M+x] = kx * s; fy_m[m][y*M+x] = ky * s;
            fx_ms[m][y*M+x] = -kx * c; fy_ms[m][y*M+x] = -ky * c;
        }
    }
    std::vector<double> rx(Np), ry(Np), vx(Np, 0.0), vy(Np, 0.0), ax(Np, 0.0), ay(Np, 0.0);
    for (int i = 0; i < Np; i++) { rx[i] = u01(rng) * L; ry[i] = u01(rng) * L; }
    auto interp = [&](const std::vector<double>& f, double x, double y) {
        double gx = x * inv_dx, gy = y * inv_dx;
        int ix = (int)std::floor(gx), iy = (int)std::floor(gy);
        double fx = gx - ix, fy = gy - iy;
        int ix0 = ((ix % M) + M) % M, ix1 = (ix0 + 1) % M;
        int iy0 = ((iy % M) + M) % M, iy1 = (iy0 + 1) % M;
        return (1-fx)*(1-fy)*f[iy0*M+ix0] + fx*(1-fy)*f[iy0*M+ix1]
             + (1-fx)*fy*f[iy1*M+ix0]     + fx*fy*f[iy1*M+ix1];
    };

    CaseResult R; R.id = id; R.label = label; R.N = Np; R.L = L;
    R.bins = BinData(20, 4.5, 68.0);
    double lrmin = std::log(R.bins.rmin), lrmax = std::log(R.bins.rmax);
    double inv_dlr = R.bins.nbins / (lrmax - lrmin);
    int warmup = 1000;
    double tau_f = 1.5, sigma_f = 500.0, drag_L = 0.15, gamma_track = 35.0, k_steric = 1.2e4;
    double u2s = 0, ucnt = 0;

    for (int step = 0; step < warmup + n_steps; step++) {
        double f_dec = std::exp(-dt / tau_f), f_sig = sigma_f * std::sqrt(1.0 - f_dec * f_dec);
        for (auto& m : modes) { m.a = f_dec * m.a + f_sig * n01(rng); m.b = f_dec * m.b + f_sig * n01(rng); }
        for (int y = 0; y < M; y++) {
            int ym = (y - 1 + M) % M, yp = (y + 1) % M;
            for (int x = 0; x < M; x++) {
                int xm = (x - 1 + M) % M, xp = (x + 1) % M, id0 = y * M + x;
                double u = ux[id0], v = uy[id0];
                double dux = (u >= 0.0) ? (u - ux[y*M+xm])*inv_dx : (ux[y*M+xp] - u)*inv_dx;
                double duy = (v >= 0.0) ? (u - ux[ym*M+x])*inv_dx : (ux[yp*M+x] - u)*inv_dx;
                double dvx = (u >= 0.0) ? (v - uy[y*M+xm])*inv_dx : (uy[y*M+xp] - v)*inv_dx;
                double dvy = (v >= 0.0) ? (v - uy[ym*M+x])*inv_dx : (uy[yp*M+x] - v)*inv_dx;
                double lap_u = (ux[y*M+xp]+ux[y*M+xm]+ux[yp*M+x]+ux[ym*M+x]-4.0*u)*inv_dx2;
                double lap_v = (uy[y*M+xp]+uy[y*M+xm]+uy[yp*M+x]+uy[ym*M+x]-4.0*v)*inv_dx2;
                double fxf = 0, fyf = 0;
                for (size_t m = 0; m < modes.size(); m++) {
                    fxf += modes[m].a*fx_m[m][id0] + modes[m].b*fx_ms[m][id0];
                    fyf += modes[m].a*fy_m[m][id0] + modes[m].b*fy_ms[m][id0];
                }
                ux_n[id0] = u + dt * (-(u*dux + v*duy) + nu*lap_u - drag_L*u + fxf);
                uy_n[id0] = v + dt * (-(u*dvx + v*dvy) + nu*lap_v - drag_L*v + fyf);
            }
        }
        ux.swap(ux_n); uy.swap(uy_n);

        if (!sample_eulerian) {
            std::vector<double> fx(Np), fy(Np);
            for (int i = 0; i < Np; i++) {
                fx[i] = gamma_track * (interp(ux, rx[i], ry[i]) - vx[i]);
                fy[i] = gamma_track * (interp(uy, rx[i], ry[i]) - vy[i]);
            }
            if (hard_coll) {
                double d_cut = 2.0 * a_disk;
                for (int i = 0; i < Np; i++) for (int j = i + 1; j < Np; j++) {
                    double ddx = min_img(rx[i]-rx[j], L), ddy = min_img(ry[i]-ry[j], L);
                    double r2 = ddx*ddx + ddy*ddy;
                    if (r2 < d_cut*d_cut && r2 > 1e-18) {
                        double r = std::sqrt(r2), nx = ddx/r, ny = ddy/r, fn = k_steric*(d_cut - r);
                        fx[i] += fn*nx; fy[i] += fn*ny; fx[j] -= fn*nx; fy[j] -= fn*ny;
                    }
                }
            }
            for (int i = 0; i < Np; i++) {
                ax[i] = fx[i]; ay[i] = fy[i];
                vx[i] += ax[i]*dt; vy[i] += ay[i]*dt;
                rx[i] = wrap(rx[i] + vx[i]*dt + 0.15*std::sqrt(dt)*n01(rng), L);
                ry[i] = wrap(ry[i] + vy[i]*dt + 0.15*std::sqrt(dt)*n01(rng), L);
            }
        }

        if (step >= warmup && ((step - warmup) % 5 == 0)) {
            int blk = std::min(BinData::NBLK - 1, (int)((long long)(step - warmup) * BinData::NBLK / n_steps));
            for (int id0 = 0; id0 < M2; id0 += 16) { u2s += ux[id0]*ux[id0] + uy[id0]*uy[id0]; ucnt += 1.0; }
            if (sample_eulerian) {
                for (int b = 0; b < R.bins.nbins; b++) {
                    int shift = std::max(1, (int)std::round(R.bins.r_c[b] * inv_dx));
                    if (shift >= M / 2) continue;
                    for (int y = 0; y < M; y += 2) for (int x = 0; x < M; x += 2) {
                        double du1 = ux[y*M + ((x+shift)%M)] - ux[y*M + x];
                        double du2 = uy[((y+shift)%M)*M + x] - uy[y*M + x];
                        for (double du : {du1, du2}) {
                            double adu = std::abs(du), du2_ = du*du, du4 = du2_*du2_, pwr = adu;
                            R.bins.cnt[b] += 1.0;
                            for (int p = 1; p <= 8; p++) { R.bins.Sp[p][b] += pwr; pwr *= adu; }
                            R.bins.S3s[b] += du * du2_;
                            R.bins.blk_cnt[blk][b] += 1.0; R.bins.blk_S2[blk][b] += du2_;
                            R.bins.blk_S3[blk][b] += adu*du2_; R.bins.blk_S4[blk][b] += du4;
                            R.bins.blk_S6[blk][b] += du4*du2_;
                        }
                    }
                }
            } else {
                for (int i = 0; i < Np; i++) for (int j = i + 1; j < Np; j++) {
                    double ddx = min_img(rx[i]-rx[j], L), ddy = min_img(ry[i]-ry[j], L);
                    double r = std::sqrt(ddx*ddx + ddy*ddy);
                    if (r < R.bins.rmin || r >= R.bins.rmax) continue;
                    int b = (int)((std::log(r) - lrmin) * inv_dlr);
                    if (b < 0 || b >= R.bins.nbins) continue;
                    double nx = ddx/r, ny = ddy/r;
                    double dvx = vx[i]-vx[j], dvy = vy[i]-vy[j];
                    double dax = ax[i]-ax[j], day = ay[i]-ay[j];
                    double du = dvx*nx + dvy*ny, adu = std::abs(du), du2_ = du*du, du4 = du2_*du2_, pwr = adu;
                    R.bins.cnt[b] += 1.0;
                    for (int p = 1; p <= 8; p++) { R.bins.Sp[p][b] += pwr; pwr *= adu; }
                    R.bins.S3s[b] += du * du2_; R.bins.Sav[b] += dvx*dax + dvy*day;
                    R.bins.blk_cnt[blk][b] += 1.0; R.bins.blk_S2[blk][b] += du2_;
                    R.bins.blk_S3[blk][b] += adu*du2_; R.bins.blk_S4[blk][b] += du4;
                    R.bins.blk_S6[blk][b] += du4*du2_;
                }
            }
        }
    }
    R.sig_v = std::sqrt(u2s / std::max(1.0, ucnt));
    R.sig_vx = R.sig_v / std::sqrt(2.0);
    return R;
}

// ---------- SUITE C: 2D INCOMPRESSIBLE K62 MULTIFRACTAL VORTEX CASCADE ----------
struct Vortex { double cx, cy, inv_2l2, amp; };
static void build_cascade(std::vector<double>& ux, std::vector<double>& uy, int M, double L,
                          int J, double l0, double mu_int, bool visc_cut, double eta_visc, std::mt19937_64& rng) {
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::normal_distribution<double> n01(0.0, 1.0);
    double s_eps = std::sqrt(mu_int * std::log(2.0));
    std::vector<Vortex> vorts;
    struct Node { double x, y, eps; };
    std::vector<Node> cur;
    for (int iy = 0; iy < 4; iy++) for (int ix = 0; ix < 4; ix++)
        cur.push_back({(ix + u01(rng))*L/4.0, (iy + u01(rng))*L/4.0, 1.0});
    for (int j = 0; j < J; j++) {
        double lj = l0 * std::pow(2.0, -j);
        double filt = visc_cut ? std::exp(-0.5*(eta_visc/lj)*(eta_visc/lj)) : 1.0;
        if (filt > 1e-4) {
            for (const auto& nd : cur) {
                double sgn = (u01(rng) < 0.5) ? 1.0 : -1.0;
                vorts.push_back({nd.x, nd.y, 0.5/(lj*lj), sgn*filt*std::cbrt(nd.eps)*std::pow(lj, 4.0/3.0)});
            }
        }
        if (j + 1 < J) {
            std::vector<Node> nxt; nxt.reserve(cur.size() * 4);
            double sh = 0.5 * lj;
            for (const auto& nd : cur) for (int c = 0; c < 4; c++) {
                double dxc = ((c&1)?0.5:-0.5)*sh + (u01(rng)-0.5)*0.4*sh;
                double dyc = ((c&2)?0.5:-0.5)*sh + (u01(rng)-0.5)*0.4*sh;
                double mult = (mu_int > 0.0) ? std::exp(-0.5*s_eps*s_eps + s_eps*n01(rng)) : 1.0;
                nxt.push_back({wrap(nd.x+dxc, L), wrap(nd.y+dyc, L), nd.eps*mult});
            }
            cur.swap(nxt);
        }
    }
    std::fill(ux.begin(), ux.end(), 0.0); std::fill(uy.begin(), uy.end(), 0.0);
    double dx = L / M;
    for (const auto& v : vorts) {
        int span = std::min(M/2, (int)std::ceil(std::sqrt(6.25 / v.inv_2l2) / dx));
        int cxi = (int)std::floor(v.cx / dx), cyi = (int)std::floor(v.cy / dx);
        for (int dyi = -span; dyi <= span; dyi++) {
            int gy = ((cyi + dyi) % M + M) % M;
            double ddy = min_img(gy*dx - v.cy, L);
            for (int dxi = -span; dxi <= span; dxi++) {
                int gx = ((cxi + dxi) % M + M) % M;
                double ddx = min_img(gx*dx - v.cx, L);
                double arg = (ddx*ddx + ddy*ddy) * v.inv_2l2;
                if (arg > 6.25) continue;
                double e = v.amp * (-2.0*v.inv_2l2) * std::exp(-arg);
                ux[gy*M+gx] += e*ddy; uy[gy*M+gx] -= e*ddx;
            }
        }
    }
    double e2 = 0.0;
    for (int i = 0; i < M*M; i++) e2 += ux[i]*ux[i] + uy[i]*uy[i];
    double sc = 17.1 / std::sqrt(e2/(M*M) + 1e-30);
    for (int i = 0; i < M*M; i++) { ux[i]*=sc; uy[i]*=sc; }
}

static void build_gaussian_k41(std::vector<double>& ux, std::vector<double>& uy, int M, double L,
                               double eta_visc, std::mt19937_64& rng) {
    // Exact divergence-free 2D random-phase Gaussian K41 field with resolved viscous cutoff eta_visc:
    // E(k) ~ k * |u_hat(k)|^2 ~ k^{-5/3} * exp(-(k * eta_visc)^2) for k >= k_min
    // => |psi_hat(k)|^2 ~ k^{-14/3} * exp(-(k * eta_visc)^2)
    FastFFT2D fft(M);
    const int M2 = M * M;
    const double dk = 2.0 * PI / L;
    std::normal_distribution<double> n01(0.0, 1.0);
    std::vector<double> kx(M), ky(M);
    for (int i = 0; i < M; i++) { int ki = (i <= M / 2) ? i : i - M; kx[i] = ki * dk; ky[i] = ki * dk; }
    std::vector<std::complex<double>> psi(M2, 0.0), uxg(M2, 0.0), uyg(M2, 0.0);
    for (int y = 0; y < M; y++) {
        int cy = (M - y) % M;
        for (int x = 0; x < M; x++) {
            int cx = (M - x) % M;
            int i1 = y * M + x, i2 = cy * M + cx;
            if (i1 > i2 || (x == 0 && y == 0)) continue;
            double k = std::sqrt(kx[x] * kx[x] + ky[y] * ky[y]);
            double amp = std::pow(k, -7.0 / 3.0) * std::exp(-0.5 * (k * eta_visc) * (k * eta_visc));
            std::complex<double> z = (i1 == i2) ? std::complex<double>(n01(rng) * amp, 0.0)
                                                : std::complex<double>(n01(rng) * amp, n01(rng) * amp);
            psi[i1] = z;
            if (i1 != i2) psi[i2] = std::conj(z);
        }
    }
    for (int idx = 0; idx < M2; idx++) {
        int y = idx / M, x = idx % M;
        uxg[idx] = std::complex<double>(0.0,  ky[y]) * psi[idx];
        uyg[idx] = std::complex<double>(0.0, -kx[x]) * psi[idx];
    }
    fft.transform(uxg, true);
    fft.transform(uyg, true);
    double e2 = 0.0;
    for (int i = 0; i < M2; i++) {
        ux[i] = uxg[i].real(); uy[i] = uyg[i].real();
        e2 += ux[i] * ux[i] + uy[i] * uy[i];
    }
    double sc = 17.1 / std::sqrt(e2 / M2 + 1e-30);
    for (int i = 0; i < M2; i++) { ux[i] *= sc; uy[i] *= sc; }
}

CaseResult run_multifractal(const std::string& id, const std::string& label, int Np, double mu_int,
                            bool visc_cut, double eta_visc, bool hard_coll, double a_disk, int n_real, unsigned seed0) {
    const int M = 128;
    const double L = 280.0, dx = L/M, inv_dx = 1.0/dx;
    CaseResult R; R.id = id; R.label = label; R.N = Np; R.L = L;
    R.bins = BinData(20, 5.0, 95.0);
    double lrmin = std::log(R.bins.rmin), lrmax = std::log(R.bins.rmax);
    double inv_dlr = R.bins.nbins / (lrmax - lrmin);
    std::vector<double> ux(M*M), uy(M*M);

    for (int r_id = 0; r_id < n_real; r_id++) {
        int blk = std::min(BinData::NBLK - 1, r_id * BinData::NBLK / n_real);
        std::mt19937_64 rng(seed0 + r_id * 131u);
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        if (mu_int == 0.0) {
            build_gaussian_k41(ux, uy, M, L, visc_cut ? eta_visc : 0.0, rng);
        } else {
            build_cascade(ux, uy, M, L, 5, 56.0, mu_int, visc_cut, eta_visc, rng);
        }
        auto interp = [&](const std::vector<double>& f, double x, double y) {
            double gx=x*inv_dx, gy=y*inv_dx; int ix=(int)std::floor(gx), iy=(int)std::floor(gy);
            double fx=gx-ix, fy=gy-iy;
            int ix0=((ix%M)+M)%M, ix1=(ix0+1)%M, iy0=((iy%M)+M)%M, iy1=(iy0+1)%M;
            return (1-fx)*(1-fy)*f[iy0*M+ix0]+fx*(1-fy)*f[iy0*M+ix1]+(1-fx)*fy*f[iy1*M+ix0]+fx*fy*f[iy1*M+ix1];
        };
        std::vector<double> rx(Np), ry(Np), vx(Np), vy(Np);
        for (int i=0; i<Np; i++) {
            bool ok = false;
            for (int t=0; t<1000 && !ok; t++) {
                rx[i] = u01(rng)*L; ry[i] = u01(rng)*L; ok = true;
                if (hard_coll) for (int j=0; j<i; j++) {
                    double ddx=min_img(rx[i]-rx[j],L), ddy=min_img(ry[i]-ry[j],L);
                    if (ddx*ddx+ddy*ddy < (2.02*a_disk)*(2.02*a_disk)) { ok = false; break; }
                }
            }
            vx[i] = interp(ux, rx[i], ry[i]); vy[i] = interp(uy, rx[i], ry[i]);
        }
        if (hard_coll) {
            double dt=0.008, d_cut=2.0*a_disk, k_st=1.5e4, g_tr=25.0;
            for (int s=0; s<30; s++) {
                std::vector<double> fx(Np), fy(Np);
                for (int i=0; i<Np; i++) {
                    fx[i] = g_tr*(interp(ux, rx[i], ry[i]) - vx[i]);
                    fy[i] = g_tr*(interp(uy, rx[i], ry[i]) - vy[i]);
                }
                for (int i=0; i<Np; i++) for (int j=i+1; j<Np; j++) {
                    double ddx=min_img(rx[i]-rx[j],L), ddy=min_img(ry[i]-ry[j],L);
                    double r2 = ddx*ddx + ddy*ddy;
                    if (r2 < d_cut*d_cut && r2 > 1e-18) {
                        double r=std::sqrt(r2), nx=ddx/r, ny=ddy/r, fn=k_st*(d_cut-r);
                        fx[i]+=fn*nx; fy[i]+=fn*ny; fx[j]-=fn*nx; fy[j]-=fn*ny;
                    }
                }
                for (int i=0; i<Np; i++) {
                    vx[i]+=fx[i]*dt; vy[i]+=fy[i]*dt;
                    rx[i]=wrap(rx[i]+vx[i]*dt,L); ry[i]=wrap(ry[i]+vy[i]*dt,L);
                }
            }
        }
        for (int i=0; i<Np; i++) for (int j=i+1; j<Np; j++) {
            double ddx=min_img(rx[i]-rx[j],L), ddy=min_img(ry[i]-ry[j],L);
            double r=std::sqrt(ddx*ddx+ddy*ddy);
            if (r<R.bins.rmin || r>=R.bins.rmax) continue;
            int b=(int)((std::log(r)-lrmin)*inv_dlr);
            if (b<0 || b>=R.bins.nbins) continue;
            double du=((vx[i]-vx[j])*ddx+(vy[i]-vy[j])*ddy)/r;
            double adu=std::abs(du), du2=du*du, du4=du2*du2, pwr=adu;
            R.bins.cnt[b] += 1.0;
            for (int p=1; p<=8; p++) { R.bins.Sp[p][b] += pwr; pwr *= adu; }
            R.bins.S3s[b] += du*du2;
            R.bins.blk_cnt[blk][b] += 1.0; R.bins.blk_S2[blk][b] += du2;
            R.bins.blk_S3[blk][b] += adu*du2; R.bins.blk_S4[blk][b] += du4;
            R.bins.blk_S6[blk][b] += du4*du2;
        }
    }
    R.sig_v = 17.1; R.sig_vx = 17.1 / std::sqrt(2.0);
    double rho_pair = 0.5 * Np * (Np - 1) / (L * L);
    for (int b=0; b<R.bins.nbins; b++) {
        double area = PI*(R.bins.r_hi[b]*R.bins.r_hi[b] - R.bins.r_lo[b]*R.bins.r_lo[b]);
        R.bins.g_r[b] = R.bins.cnt[b] / (n_real * rho_pair * area);
    }
    return R;
}

int main() {
    // Prepare all 14 independent jobs and run in parallel across 6 OpenMP threads (zero inner barriers!)
    std::vector<MarParams> m_jobs;
    {
        MarParams p;
        p.id = "M0"; p.label = "PRX-Match Bursty N=30 (L=140mm, strong Langmuir, hard steric)";
        p.N = 30; p.M = 64; p.L = 140.0; p.D_diff = 55.0; p.alpha = 0.08;
        p.c0 = 0.006; p.M_force = 3.0e6; p.drag = 3.5; p.rmax_stat = 70.0;
        p.dt = 0.008; p.n_warmup = 2500; p.n_steps = 16000; p.sample_every = 3;
        m_jobs.push_back(p);
    }
    {
        MarParams p; p.id = "M1"; p.label = "ScaleSep BASELINE (N=120, L=280mm, hard steric e=0.85, NO pairwise visc)";
        m_jobs.push_back(p);
    }
    {
        MarParams p; p.id = "M2"; p.label = "ScaleSep + Pairwise DPD Viscosity (eta=11mm, gamma_p=25, l_mem~7.2mm)";
        p.visc_mode = 1; p.eta_diss = 11.0; p.gamma_pair = 25.0;
        m_jobs.push_back(p);
    }
    {
        MarParams p; p.id = "M3"; p.label = "ScaleSep + Pairwise DPD Viscosity SHORT-MEMORY (eta=11mm, drag=14, l_mem~1.7mm)";
        p.visc_mode = 1; p.eta_diss = 11.0; p.gamma_pair = 25.0; p.drag = 14.0; p.M_force = 6.0e6;
        m_jobs.push_back(p);
    }
    {
        MarParams p; p.id = "M4"; p.label = "ScaleSep + Stokes Lubrication (eta=11mm, gamma_p=12)";
        p.visc_mode = 2; p.eta_diss = 11.0; p.gamma_pair = 12.0;
        m_jobs.push_back(p);
    }
    {
        MarParams p; p.id = "M5"; p.label = "ScaleSep + Continuum Viscous Flow Filter (eta=11mm)";
        p.visc_mode = 3; p.eta_diss = 11.0;
        m_jobs.push_back(p);
    }
    {
        MarParams p; p.id = "M6"; p.label = "ScaleSep + Strongly Inelastic Collisions (e=0.25)";
        p.e_rest = 0.25;
        m_jobs.push_back(p);
    }
    {
        MarParams p; p.id = "M7"; p.label = "ScaleSep + Purely Soft Repulsion (ZERO hard collisions)";
        p.soft_core = true;
        m_jobs.push_back(p);
    }

    const int n_total = (int)m_jobs.size() + 6;
    std::vector<CaseResult> results(n_total);

    omp_set_num_threads(6);
    #pragma omp parallel for schedule(dynamic)
    for (int idx = 0; idx < n_total; idx++) {
        if (idx < (int)m_jobs.size()) {
            results[idx] = run_marangoni(m_jobs[idx]);
        } else if (idx == 8) {
            results[idx] = run_burgers("C1a", "2D Burgers Eulerian Direct Cascade (viscous nu=2.0)", 0, 2.0, 0.0, false, true, 2200);
        } else if (idx == 9) {
            results[idx] = run_burgers("C1b", "2D Burgers + Hard-Core Disks (N=256, D=5mm, nu=0.2)", 256, 0.2, 2.5, true, false, 2200);
        } else if (idx == 10) {
            results[idx] = run_multifractal("C2a", "2D Incomp K62 Cascade (mu=0.45) + Viscous Cutoff (eta=12mm)", 256, 0.45, true, 12.0, false, 0.0, 80, 10000);
        } else if (idx == 11) {
            results[idx] = run_multifractal("C2b", "2D Incomp K62 Cascade (mu=0.45) + Hard-Core Collisions (D=5mm, NO visc)", 256, 0.45, false, 0.0, true, 2.5, 80, 20000);
        } else if (idx == 12) {
            results[idx] = run_multifractal("C2c", "2D Incomp Non-Intermittent K41 (mu=0.0) + Viscous Cutoff (eta=12mm)", 256, 0.0, true, 12.0, false, 0.0, 120, 30000);
        } else if (idx == 13) {
            results[idx] = run_multifractal("C2d", "2D Incomp 3D-NS-like Cascade (mu=0.25) + Hard-Core Collisions (D=5mm)", 256, 0.25, false, 0.0, true, 2.5, 80, 40000);
        }
    }

    std::cout << "{\n\"cases\": [\n";
    for (int i = 0; i < n_total; i++) {
        std::cout << to_json(results[i]) << (i + 1 < n_total ? ",\n" : "\n");
    }
    std::cout << "]\n}\n";
    return 0;
}
