// 3D Triply-Periodic Thin-Layer Stably Stratified Boussinesq Pseudospectral DNS
// with Exact 8-Sector Orthogonal Mode Decomposition & Scale-by-Scale Triad Transfer Diagnostics
// Zero external dependencies (C++17 + OpenMP).

#include <algorithm>
#include <array>
#include <chrono>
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
#include <sstream>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#if defined(__x86_64__) || defined(_M_X64)
#include <xmmintrin.h>
#include <pmmintrin.h>
#endif

static constexpr double PI = 3.141592653589793238462643383279502884;
using cdouble = std::complex<double>;

// ---------------------------------------------------------------------------
// Fast SIMD-friendly SoA radix-2 1D & 3D Complex FFT
// Explicit real/imag arithmetic avoids libgcc __muldc3; contiguous-z tiling
// eliminates power-of-2 cache-set thrashing and enables full AVX2/AVX-512 FMA.
// ---------------------------------------------------------------------------
struct FFT1D {
    int n = 0;
    int logn = 0;
    std::vector<int> rev;
    std::vector<double> tw_fwd_r, tw_fwd_i;
    std::vector<double> tw_inv_r, tw_inv_i;

    void init(int N) {
        n = N;
        logn = 0;
        while ((1 << logn) < N) ++logn;
        if ((1 << logn) != N) {
            std::cerr << "FFT1D requires power-of-2 size, got " << N << "\n";
            std::exit(1);
        }
        rev.resize(N);
        for (int i = 0; i < N; ++i) {
            int x = i, r = 0;
            for (int b = 0; b < logn; ++b) {
                r = (r << 1) | (x & 1);
                x >>= 1;
            }
            rev[i] = r;
        }
        tw_fwd_r.resize(N); tw_fwd_i.resize(N);
        tw_inv_r.resize(N); tw_inv_i.resize(N);
        for (int len = 2; len <= N; len <<= 1) {
            int half = len >> 1;
            double ang = -2.0 * PI / len;
            for (int j = 0; j < half; ++j) {
                double c = std::cos(ang * j);
                double s = std::sin(ang * j);
                tw_fwd_r[half + j] = c; tw_fwd_i[half + j] = s;
                tw_inv_r[half + j] = c; tw_inv_i[half + j] = -s;
            }
        }
    }

    // 1D transform on contiguous (ar[0..n-1], ai[0..n-1])
    inline void transform_contig(double* __restrict__ ar, double* __restrict__ ai, bool inverse) const {
        for (int i = 0; i < n; ++i) {
            int r = rev[i];
            if (i < r) {
                std::swap(ar[i], ar[r]);
                std::swap(ai[i], ai[r]);
            }
        }
        const double* __restrict__ twr = inverse ? tw_inv_r.data() : tw_fwd_r.data();
        const double* __restrict__ twi = inverse ? tw_inv_i.data() : tw_fwd_i.data();
        for (int len = 2; len <= n; len <<= 1) {
            int half = len >> 1;
            const double* __restrict__ wr = twr + half;
            const double* __restrict__ wi = twi + half;
            for (int i = 0; i < n; i += len) {
                for (int j = 0; j < half; ++j) {
                    double ur = ar[i + j], ui = ai[i + j];
                    double xr = ar[i + j + half], xi = ai[i + j + half];
                    double vr = xr * wr[j] - xi * wi[j];
                    double vi = xr * wi[j] + xi * wr[j];
                    ar[i + j] = ur + vr;
                    ai[i + j] = ui + vi;
                    ar[i + j + half] = ur - vr;
                    ai[i + j + half] = ui - vi;
                }
            }
        }
        if (!inverse) {
            double invN = 1.0 / n;
            for (int i = 0; i < n; ++i) { ar[i] *= invN; ai[i] *= invN; }
        }
    }

    // Batched 1D transform over `batch` contiguous lanes (lane k at index i*batch + k)!
    // Inner loop over `batch` (== nz == 16 or 32) vectorizes cleanly with AVX2/AVX-512!
    inline void transform_batched(double* __restrict__ ar, double* __restrict__ ai,
                                  int batch, bool inverse) const {
        for (int i = 0; i < n; ++i) {
            int r = rev[i];
            if (i < r) {
                double* __restrict__ r1 = ar + i * batch;
                double* __restrict__ r2 = ar + r * batch;
                double* __restrict__ i1 = ai + i * batch;
                double* __restrict__ i2 = ai + r * batch;
                for (int k = 0; k < batch; ++k) {
                    std::swap(r1[k], r2[k]);
                    std::swap(i1[k], i2[k]);
                }
            }
        }
        const double* __restrict__ twr = inverse ? tw_inv_r.data() : tw_fwd_r.data();
        const double* __restrict__ twi = inverse ? tw_inv_i.data() : tw_fwd_i.data();
        for (int len = 2; len <= n; len <<= 1) {
            int half = len >> 1;
            const double* __restrict__ wr = twr + half;
            const double* __restrict__ wi = twi + half;
            for (int i = 0; i < n; i += len) {
                for (int j = 0; j < half; ++j) {
                    double cr = wr[j], ci = wi[j];
                    double* __restrict__ ar1 = ar + (i + j) * batch;
                    double* __restrict__ ai1 = ai + (i + j) * batch;
                    double* __restrict__ ar2 = ar + (i + j + half) * batch;
                    double* __restrict__ ai2 = ai + (i + j + half) * batch;
                    for (int k = 0; k < batch; ++k) {
                        double ur = ar1[k], ui = ai1[k];
                        double xr = ar2[k], xi = ai2[k];
                        double vr = xr * cr - xi * ci;
                        double vi = xr * ci + xi * cr;
                        ar1[k] = ur + vr;
                        ai1[k] = ui + vi;
                        ar2[k] = ur - vr;
                        ai2[k] = ui - vi;
                    }
                }
            }
        }
        if (!inverse) {
            double invN = 1.0 / n;
            int tot = n * batch;
            for (int k = 0; k < tot; ++k) { ar[k] *= invN; ai[k] *= invN; }
        }
    }
};

struct FFT3D {
    int nx = 0, ny = 0, nz = 0;
    size_t ntot = 0;
    FFT1D fx, fy, fz;
    mutable std::vector<double> wr, wi; // SoA work buffers
    mutable std::vector<double> xbuf_r, xbuf_i; // Preallocated per-thread X-tile buffers
    int max_threads = 1;

    void init(int Nx, int Ny, int Nz) {
        nx = Nx; ny = Ny; nz = Nz;
        ntot = static_cast<size_t>(nx) * ny * nz;
        fx.init(nx);
        fy.init(ny);
        fz.init(nz);
        wr.resize(ntot);
        wi.resize(ntot);
#ifdef _OPENMP
        max_threads = std::max(1, omp_get_max_threads());
#else
        max_threads = 1;
#endif
        xbuf_r.resize(static_cast<size_t>(max_threads) * nx * nz);
        xbuf_i.resize(static_cast<size_t>(max_threads) * nx * nz);
    }

    // Core SoA 3D FFT on (wr, wi) in-place:
    // Forward: f_hat(k) = (1/Ntot) sum_x f(x) exp(-i k.x)
    // Inverse: f(x)     =          sum_k f_hat(k) exp(+i k.x)
    void execute_soa(double* __restrict__ dr, double* __restrict__ di, bool inverse) const {
        // 1. Along z (contiguous per (ix, iy))
        #pragma omp parallel for schedule(static)
        for (int ij = 0; ij < nx * ny; ++ij) {
            size_t off = static_cast<size_t>(ij) * nz;
            fz.transform_contig(dr + off, di + off, inverse);
        }
        // 2. Along y (in-place batched across contiguous z — ZERO copy, full SIMD!)
        #pragma omp parallel for schedule(static)
        for (int ix = 0; ix < nx; ++ix) {
            size_t off = static_cast<size_t>(ix) * ny * nz;
            fy.transform_batched(dr + off, di + off, nz, inverse);
        }
        // 3. Along x (tile (nx, nz) into preallocated L1-resident buffer -> batched SIMD!)
        size_t stride = static_cast<size_t>(ny) * nz;
        size_t tile_sz = static_cast<size_t>(nx) * nz;
        #pragma omp parallel
        {
#ifdef _OPENMP
            int tid = omp_get_thread_num();
#else
            int tid = 0;
#endif
            double* br = xbuf_r.data() + static_cast<size_t>(tid) * tile_sz;
            double* bi = xbuf_i.data() + static_cast<size_t>(tid) * tile_sz;
            #pragma omp for schedule(static)
            for (int iy = 0; iy < ny; ++iy) {
                size_t yoff = static_cast<size_t>(iy) * nz;
                for (int ix = 0; ix < nx; ++ix) {
                    const double* src_r = dr + static_cast<size_t>(ix) * stride + yoff;
                    const double* src_i = di + static_cast<size_t>(ix) * stride + yoff;
                    double* dst_r = br + static_cast<size_t>(ix) * nz;
                    double* dst_i = bi + static_cast<size_t>(ix) * nz;
                    std::memcpy(dst_r, src_r, sizeof(double) * nz);
                    std::memcpy(dst_i, src_i, sizeof(double) * nz);
                }
                fx.transform_batched(br, bi, nz, inverse);
                for (int ix = 0; ix < nx; ++ix) {
                    double* dst_r = dr + static_cast<size_t>(ix) * stride + yoff;
                    double* dst_i = di + static_cast<size_t>(ix) * stride + yoff;
                    const double* src_r = br + static_cast<size_t>(ix) * nz;
                    const double* src_i = bi + static_cast<size_t>(ix) * nz;
                    std::memcpy(dst_r, src_r, sizeof(double) * nz);
                    std::memcpy(dst_i, src_i, sizeof(double) * nz);
                }
            }
        }
    }

    // Transform two real fields packed into one complex array:
    // Forward: real (a, b) -> complex h = a + i b -> FFT -> unpack (a_hat, b_hat)
    void forward_pair(const std::vector<double>& a, const std::vector<double>& b,
                      std::vector<cdouble>& ahat, std::vector<cdouble>& bhat,
                      std::vector<cdouble>& /*unused*/) const {
        std::memcpy(wr.data(), a.data(), sizeof(double) * ntot);
        std::memcpy(wi.data(), b.data(), sizeof(double) * ntot);
        execute_soa(wr.data(), wi.data(), false);
        #pragma omp parallel for schedule(static)
        for (int ix = 0; ix < nx; ++ix) {
            int nix = (nx - ix) % nx;
            for (int iy = 0; iy < ny; ++iy) {
                int niy = (ny - iy) % ny;
                size_t row = (static_cast<size_t>(ix) * ny + iy) * nz;
                size_t nrow = (static_cast<size_t>(nix) * ny + niy) * nz;
                for (int iz = 0; iz < nz; ++iz) {
                    int niz = (nz - iz) % nz;
                    double hpr = wr[row + iz], hpi = wi[row + iz];
                    double hmr = wr[nrow + niz], hmi = -wi[nrow + niz];
                    ahat[row + iz] = cdouble(0.5 * (hpr + hmr), 0.5 * (hpi + hmi));
                    bhat[row + iz] = cdouble(0.5 * (hpi - hmi), -0.5 * (hpr - hmr));
                }
            }
        }
    }

    // Inverse: (ahat, bhat) -> work = ahat + i bhat -> IFFT -> (a = Re, b = Im)
    void inverse_pair(const std::vector<cdouble>& ahat, const std::vector<cdouble>& bhat,
                      std::vector<double>& a, std::vector<double>& b,
                      std::vector<cdouble>& /*unused*/) const {
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < ntot; ++i) {
            wr[i] = ahat[i].real() - bhat[i].imag();
            wi[i] = ahat[i].imag() + bhat[i].real();
        }
        execute_soa(wr.data(), wi.data(), true);
        std::memcpy(a.data(), wr.data(), sizeof(double) * ntot);
        std::memcpy(b.data(), wi.data(), sizeof(double) * ntot);
    }

    void forward_single(const std::vector<double>& a, std::vector<cdouble>& ahat,
                        std::vector<cdouble>& /*unused*/) const {
        std::memcpy(wr.data(), a.data(), sizeof(double) * ntot);
        std::memset(wi.data(), 0, sizeof(double) * ntot);
        execute_soa(wr.data(), wi.data(), false);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < ntot; ++i) ahat[i] = cdouble(wr[i], wi[i]);
    }
};

// ---------------------------------------------------------------------------
// Configuration & State
// ---------------------------------------------------------------------------
struct Config {
    int nx = 128, ny = 128, nz = 16;
    double aspect = 16.0;       // Lh / H (Lh = 2*pi, H = 2*pi/aspect, k_H = aspect)
    double kf = 4.0;            // Forcing horizontal wavenumber
    double dkf = 0.5;           // Half-width of forcing shell |k_h - kf| <= dkf
    double eps_f = 1.0;         // Target white-noise kinetic energy injection rate
    double Nb = 0.0;            // Buoyancy frequency N_b
    double nu = 4.0e-3;         // Kinematic viscosity (Pr = nu/kappa = 1)
    double kappa = 4.0e-3;      // Buoyancy diffusivity
    int hyper_p = 1;            // Dissipation order p: (-1)^(p-1) nu nabla^(2p), p=1 is exact Laplacian
    double alpha = 0.5;         // Large-scale friction on 2DV for 1 <= k_h <= k_alpha
    double k_alpha = 1.5;       // Cutoff for large-scale drag (k_h <= k_alpha)
    double dt = 2.0e-3;         // Initial/max time step
    double cfl = 0.35;          // Advective CFL safety factor
    double tmax = 40.0;         // Total simulation time
    double tavg_start = 15.0;   // Start time for steady-state diagnostics
    double diag_dt = 0.25;      // Interval between full triad diagnostics
    uint64_t seed = 42;
    std::string ablation = "none"; // none | no3dv | no_2dv_adv_b | no_vshf | no_2dw | no_2dv_mix_3d
    std::string stepper = "rk2";   // rk2 (IFRK2 Heun) | rk4 (IFRK4)
    std::string out_prefix = "run";
    bool unit_test_only = false;
};

struct SpectralState {
    std::vector<cdouble> ux, uy, uz, b;
    void resize(size_t n) {
        ux.assign(n, cdouble(0.0, 0.0));
        uy.assign(n, cdouble(0.0, 0.0));
        uz.assign(n, cdouble(0.0, 0.0));
        b.assign(n, cdouble(0.0, 0.0));
    }
};

// 5 kinetic velocity sectors:
// 0: 2DV   (kz=0, kh>0, e1)
// 1: 3DV   (kz!=0, kh>0, e1)
// 2: VSHF  (kz!=0, kh=0, ex/ey)
// 3: 2DW_K (kz=0, kh>0, ez)
// 4: 3DW_K (kz!=0, kh>0, e2)
static constexpr int NSEC = 5;
static const char* SEC_NAMES[NSEC] = {"2DV", "3DV", "VSHF", "2DW_K", "3DW_K"};

// 3 buoyancy (PE) sectors:
// 0: 2DW_P (kz=0, kh>0)
// 1: 3DW_P (kz!=0, kh>0)
// 2: B_SH  (kz!=0, kh=0)
static constexpr int NBSEC = 3;

struct Solver {
    Config cfg;
    FFT3D fft;
    size_t ntot = 0;

    std::vector<double> kx_arr, ky_arr, kz_arr;
    std::vector<uint8_t> dealias;
    std::vector<size_t> active_idx; // Compact list of active (2/3-dealiased) mode indices (~29.6% of ntot!)
    std::vector<int> kh_bin, k_bin, kz_bin;
    int max_kh_bin = 0, max_k_bin = 0, max_kz_bin = 0;

    // Forcing mode list (independent half-plane pairs so Hermitian symmetry is exact)
    struct ForcePair {
        size_t idx_pos;
        size_t idx_neg;
        double e1x, e1y;
        int kh_b;
    };
    std::vector<ForcePair> force_pairs;
    int n_force_modes = 0; // total count including conjugates

    // Work buffers (reused across RHS evaluations)
    std::vector<cdouble> cwork;
    std::vector<double> r_ux, r_uy, r_uz, r_b;
    std::vector<double> p0, p1, p2, p3, p4, p5, p6, p7, p8;
    std::vector<cdouble> h0, h1, h2, h3, h4, h5, h6, h7, h8;
    SpectralState y2, y3, y4, k1, k2, k3, k4;

    std::mt19937_64 rng;

    void init(const Config& c) {
        cfg = c;
        fft.init(cfg.nx, cfg.ny, cfg.nz);
        ntot = fft.ntot;
        rng.seed(cfg.seed);

        kx_arr.resize(cfg.nx);
        ky_arr.resize(cfg.ny);
        kz_arr.resize(cfg.nz);
        for (int i = 0; i < cfg.nx; ++i)
            kx_arr[i] = (i <= cfg.nx / 2) ? double(i) : double(i - cfg.nx);
        for (int j = 0; j < cfg.ny; ++j)
            ky_arr[j] = (j <= cfg.ny / 2) ? double(j) : double(j - cfg.ny);
        for (int k = 0; k < cfg.nz; ++k) {
            int nz_i = (k <= cfg.nz / 2) ? k : (k - cfg.nz);
            kz_arr[k] = cfg.aspect * double(nz_i);
        }

        int kxmax = (cfg.nx - 1) / 3;
        int kymax = (cfg.ny - 1) / 3;
        int kzmax = (cfg.nz - 1) / 3;

        dealias.assign(ntot, 0);
        active_idx.clear();
        active_idx.reserve(ntot / 3);
        kh_bin.assign(ntot, 0);
        k_bin.assign(ntot, 0);
        kz_bin.assign(ntot, 0);

        max_kh_bin = static_cast<int>(std::ceil(std::sqrt(double(kxmax * kxmax + kymax * kymax)))) + 1;
        max_kz_bin = kzmax;
        double kmax_iso = std::sqrt(double(kxmax * kxmax + kymax * kymax) +
                                    std::pow(cfg.aspect * kzmax, 2));
        max_k_bin = static_cast<int>(std::ceil(kmax_iso)) + 1;

        for (int ix = 0; ix < cfg.nx; ++ix) {
            int nx_i = (ix <= cfg.nx / 2) ? ix : (ix - cfg.nx);
            for (int iy = 0; iy < cfg.ny; ++iy) {
                int ny_i = (iy <= cfg.ny / 2) ? iy : (iy - cfg.ny);
                double kh = std::sqrt(double(nx_i * nx_i + ny_i * ny_i));
                int khb = static_cast<int>(std::floor(kh + 0.5));
                for (int iz = 0; iz < cfg.nz; ++iz) {
                    int nz_i = (iz <= cfg.nz / 2) ? iz : (iz - cfg.nz);
                    size_t idx = (static_cast<size_t>(ix) * cfg.ny + iy) * cfg.nz + iz;
                    if (std::abs(nx_i) <= kxmax && std::abs(ny_i) <= kymax &&
                        std::abs(nz_i) <= kzmax && !(nx_i == 0 && ny_i == 0 && nz_i == 0)) {
                        dealias[idx] = 1;
                        active_idx.push_back(idx);
                    }
                    kh_bin[idx] = std::min(khb, max_kh_bin);
                    double kz = cfg.aspect * double(nz_i);
                    double kmag = std::sqrt(kh * kh + kz * kz);
                    k_bin[idx] = std::min(static_cast<int>(std::floor(kmag + 0.5)), max_k_bin);
                    kz_bin[idx] = std::min(std::abs(nz_i), max_kz_bin);
                }
            }
        }

        // Build forcing pairs on kz=0, |kh - kf| <= dkf (canonical half-plane: nx_i > 0 or (nx_i==0 && ny_i>0))
        force_pairs.clear();
        for (int ix = 0; ix < cfg.nx; ++ix) {
            int nx_i = (ix <= cfg.nx / 2) ? ix : (ix - cfg.nx);
            for (int iy = 0; iy < cfg.ny; ++iy) {
                int ny_i = (iy <= cfg.ny / 2) ? iy : (iy - cfg.ny);
                if (nx_i < 0 || (nx_i == 0 && ny_i <= 0)) continue;
                size_t idx = (static_cast<size_t>(ix) * cfg.ny + iy) * cfg.nz; // iz=0
                if (!dealias[idx]) continue;
                double kh = std::sqrt(double(nx_i * nx_i + ny_i * ny_i));
                if (std::abs(kh - cfg.kf) <= cfg.dkf) {
                    int nix = (cfg.nx - ix) % cfg.nx;
                    int niy = (cfg.ny - iy) % cfg.ny;
                    size_t nidx = (static_cast<size_t>(nix) * cfg.ny + niy) * cfg.nz;
                    // e1 = (z x k)/kh = (-ky/kh, kx/kh, 0)
                    force_pairs.push_back({idx, nidx, -double(ny_i) / kh, double(nx_i) / kh,
                                           static_cast<int>(std::floor(kh + 0.5))});
                }
            }
        }
        n_force_modes = 2 * static_cast<int>(force_pairs.size());

        // Allocate work arrays
        cwork.resize(ntot);
        r_ux.resize(ntot); r_uy.resize(ntot); r_uz.resize(ntot); r_b.resize(ntot);
        p0.resize(ntot); p1.resize(ntot); p2.resize(ntot); p3.resize(ntot);
        p4.resize(ntot); p5.resize(ntot); p6.resize(ntot); p7.resize(ntot); p8.resize(ntot);
        h0.resize(ntot); h1.resize(ntot); h2.resize(ntot); h3.resize(ntot);
        h4.resize(ntot); h5.resize(ntot); h6.resize(ntot); h7.resize(ntot); h8.resize(ntot);
        y2.resize(ntot); y3.resize(ntot); y4.resize(ntot);
        k1.resize(ntot); k2.resize(ntot); k3.resize(ntot); k4.resize(ntot);
    }

    // Project state onto dealias + divergence-free + ablation constraints + exact Hermitian symmetry
    void project_state(SpectralState& s) const {
        const bool no3dv = (cfg.ablation == "no3dv");
        const bool no_vshf = (cfg.ablation == "no_vshf");
        const bool no_2dw = (cfg.ablation == "no_2dw");

        #pragma omp parallel for schedule(static)
        for (int ix = 0; ix < cfg.nx; ++ix) {
            double kx = kx_arr[ix];
            for (int iy = 0; iy < cfg.ny; ++iy) {
                double ky = ky_arr[iy];
                double kh2 = kx * kx + ky * ky;
                double kh = std::sqrt(kh2);
                size_t row = (static_cast<size_t>(ix) * cfg.ny + iy) * cfg.nz;
                for (int iz = 0; iz < cfg.nz; ++iz) {
                    size_t idx = row + iz;
                    if (!dealias[idx]) {
                        s.ux[idx] = s.uy[idx] = s.uz[idx] = s.b[idx] = cdouble(0.0, 0.0);
                        continue;
                    }
                    double kz = kz_arr[iz];
                    double k2 = kh2 + kz * kz;
                    // Solenoidal projection
                    cdouble kdotu = kx * s.ux[idx] + ky * s.uy[idx] + kz * s.uz[idx];
                    double invk2 = 1.0 / k2;
                    s.ux[idx] -= (kx * invk2) * kdotu;
                    s.uy[idx] -= (ky * invk2) * kdotu;
                    s.uz[idx] -= (kz * invk2) * kdotu;

                    if (no_vshf && ix == 0 && iy == 0 && iz != 0) {
                        s.ux[idx] = s.uy[idx] = s.uz[idx] = cdouble(0.0, 0.0);
                    }
                    if (no_2dw && iz == 0 && kh > 0.0) {
                        s.uz[idx] = cdouble(0.0, 0.0);
                        s.b[idx] = cdouble(0.0, 0.0);
                    }
                    if (no3dv && iz != 0 && kh > 0.0) {
                        double e1x = -ky / kh, e1y = kx / kh;
                        cdouble ut = e1x * s.ux[idx] + e1y * s.uy[idx];
                        s.ux[idx] -= ut * e1x;
                        s.uy[idx] -= ut * e1y;
                    }
                }
            }
        }
        enforce_hermitian(s);
    }

    void enforce_hermitian(SpectralState& s) const {
        for (int ix = 0; ix < cfg.nx; ++ix) {
            int nix = (cfg.nx - ix) % cfg.nx;
            for (int iy = 0; iy < cfg.ny; ++iy) {
                int niy = (cfg.ny - iy) % cfg.ny;
                size_t row = (static_cast<size_t>(ix) * cfg.ny + iy) * cfg.nz;
                size_t nrow = (static_cast<size_t>(nix) * cfg.ny + niy) * cfg.nz;
                for (int iz = 0; iz < cfg.nz; ++iz) {
                    int niz = (cfg.nz - iz) % cfg.nz;
                    size_t idx = row + iz;
                    size_t nidx = nrow + niz;
                    if (idx < nidx) {
                        s.ux[idx] = 0.5 * (s.ux[idx] + std::conj(s.ux[nidx]));
                        s.ux[nidx] = std::conj(s.ux[idx]);
                        s.uy[idx] = 0.5 * (s.uy[idx] + std::conj(s.uy[nidx]));
                        s.uy[nidx] = std::conj(s.uy[idx]);
                        s.uz[idx] = 0.5 * (s.uz[idx] + std::conj(s.uz[nidx]));
                        s.uz[nidx] = std::conj(s.uz[idx]);
                        s.b[idx]  = 0.5 * (s.b[idx]  + std::conj(s.b[nidx]));
                        s.b[nidx] = std::conj(s.b[idx]);
                    } else if (idx == nidx) {
                        s.ux[idx] = cdouble(s.ux[idx].real(), 0.0);
                        s.uy[idx] = cdouble(s.uy[idx].real(), 0.0);
                        s.uz[idx] = cdouble(s.uz[idx].real(), 0.0);
                        s.b[idx]  = cdouble(s.b[idx].real(), 0.0);
                    }
                }
            }
        }
    }

    // Apply exact linear exponential operator exp(tau * L) strictly over active_idx (~29.6% of grid!)
    // dst = exp(tau * L) * src (works in-place if &dst == &src)
    void apply_linear_exp(const SpectralState& src, SpectralState& dst, double tau) const {
        const double Nb = cfg.Nb;
        const double nu = cfg.nu;
        const double kappa = cfg.kappa;
        const double alpha = cfg.alpha;
        const double k_alpha = cfg.k_alpha;
        const size_t nact = active_idx.size();
        const size_t nyz = static_cast<size_t>(cfg.ny) * cfg.nz;

        #pragma omp parallel for schedule(static)
        for (size_t a = 0; a < nact; ++a) {
            size_t idx = active_idx[a];
            int ix = static_cast<int>(idx / nyz);
            int iy = static_cast<int>((idx / cfg.nz) % cfg.ny);
            int iz = static_cast<int>(idx % cfg.nz);
            double kx = kx_arr[ix];
            double ky = ky_arr[iy];
            double kz = kz_arr[iz];
            double kh2 = kx * kx + ky * ky;
            double k2 = kh2 + kz * kz;
            double k2p = (cfg.hyper_p == 1) ? k2 : std::pow(k2, cfg.hyper_p);
            double damp_u = std::exp(-nu * k2p * tau);
            double damp_b = std::exp(-kappa * k2p * tau);

            if (kh2 == 0.0) {
                dst.ux[idx] = damp_u * src.ux[idx];
                dst.uy[idx] = damp_u * src.uy[idx];
                dst.uz[idx] = cdouble(0.0, 0.0);
                dst.b[idx]  = damp_b * src.b[idx];
                continue;
            }

            double kh = std::sqrt(kh2);
            double kmag = std::sqrt(k2);
            double e1x = -ky / kh, e1y = kx / kh;
            double e2x = (kx * kz) / (kh * kmag);
            double e2y = (ky * kz) / (kh * kmag);
            double e2z = -kh / kmag;

            cdouble ux = src.ux[idx], uy = src.uy[idx], uz = src.uz[idx], bv = src.b[idx];
            cdouble ut = e1x * ux + e1y * uy;
            cdouble up = e2x * ux + e2y * uy + e2z * uz;

            double damp_t = (iz == 0 && kh <= k_alpha) ? std::exp(-(nu * k2p + alpha) * tau) : damp_u;
            cdouble ut_new = damp_t * ut;

            cdouble up_new, b_new;
            if (Nb > 0.0) {
                double om = Nb * (kh / kmag);
                double avg_d = 0.5 * (nu + kappa) * k2p;
                double diff_d = 0.5 * (nu - kappa) * k2p;
                double damp = std::exp(-avg_d * tau);
                cdouble th = bv / Nb;
                if (std::abs(diff_d) < 1e-15) {
                    double c = std::cos(om * tau);
                    double s = std::sin(om * tau);
                    up_new = damp * (c * up - s * th);
                    b_new  = Nb * damp * (s * up + c * th);
                } else {
                    double disc = om * om - diff_d * diff_d;
                    if (disc >= 0.0) {
                        double r = std::sqrt(disc);
                        double c = std::cos(r * tau);
                        double s = (r > 0.0) ? std::sin(r * tau) / r : tau;
                        up_new = damp * ((c - diff_d * s) * up - om * s * th);
                        b_new  = Nb * damp * (om * s * up + (c + diff_d * s) * th);
                    } else {
                        double r = std::sqrt(-disc);
                        double c = std::cosh(r * tau);
                        double s = std::sinh(r * tau) / r;
                        up_new = damp * ((c - diff_d * s) * up - om * s * th);
                        b_new  = Nb * damp * (om * s * up + (c + diff_d * s) * th);
                    }
                }
            } else {
                up_new = damp_u * up;
                b_new  = damp_b * bv;
            }

            dst.ux[idx] = ut_new * e1x + up_new * e2x;
            dst.uy[idx] = ut_new * e1y + up_new * e2y;
            dst.uz[idx] = up_new * e2z;
            dst.b[idx]  = b_new;
        }
    }

    // Compute nonlinear RHS N(s) = (-P[(u.grad)u], -(u.grad)b) in exact dealiased divergence form
    // Returns max(|ux|/dx + |uy|/dy + |uz|/dz) for CFL monitoring
    double compute_nonlinear(const SpectralState& s, SpectralState& rhs) {
        // Inverse FFT of (ux, uy) and (uz, b)
        fft.inverse_pair(s.ux, s.uy, r_ux, r_uy, cwork);
        fft.inverse_pair(s.uz, s.b,  r_uz, r_b,  cwork);

        // Compute products and transform in 2-buffer streaming pairs (cuts DRAM footprint ~4x!)
        // Accumulate -i k_j T_{ji} directly into rhs.ux, rhs.uy, rhs.uz, rhs.b!
        const bool no_2dv_adv_b = (cfg.ablation == "no_2dv_adv_b");
        const bool no_2dv_mix_3d = (cfg.ablation == "no_2dv_mix_3d");
        const bool no3dv = (cfg.ablation == "no3dv");
        const bool no_vshf = (cfg.ablation == "no_vshf");
        const bool no_2dw = (cfg.ablation == "no_2dw");

        double max_u = 0.0, max_v = 0.0, max_w = 0.0;
        // Zero active modes of rhs
        const size_t nact = active_idx.size();
        for (size_t a = 0; a < nact; ++a) {
            size_t idx = active_idx[a];
            rhs.ux[idx] = rhs.uy[idx] = rhs.uz[idx] = rhs.b[idx] = cdouble(0.0, 0.0);
        }

        // Pair 1: p0 = ux*ux, p1 = uy*uy (also compute max_u, max_v, max_w here)
        #pragma omp parallel for reduction(max:max_u,max_v,max_w) schedule(static)
        for (size_t i = 0; i < ntot; ++i) {
            double ux = r_ux[i], uy = r_uy[i], uz = r_uz[i];
            max_u = std::max(max_u, std::abs(ux));
            max_v = std::max(max_v, std::abs(uy));
            max_w = std::max(max_w, std::abs(uz));
            p0[i] = ux * ux;
            p1[i] = uy * uy;
        }
        fft.forward_pair(p0, p1, h0, h1, cwork);
        for (size_t a = 0; a < nact; ++a) {
            size_t idx = active_idx[a];
            int ix = static_cast<int>(idx / (static_cast<size_t>(cfg.ny) * cfg.nz));
            int iy = static_cast<int>((idx / cfg.nz) % cfg.ny);
            double kx = kx_arr[ix], ky = ky_arr[iy];
            cdouble tx = kx * h0[idx], ty = ky * h1[idx];
            rhs.ux[idx] += cdouble(tx.imag(), -tx.real());
            rhs.uy[idx] += cdouble(ty.imag(), -ty.real());
        }

        // Pair 2: p0 = uz*uz, p1 = ux*uy
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < ntot; ++i) {
            p0[i] = r_uz[i] * r_uz[i];
            p1[i] = r_ux[i] * r_uy[i];
        }
        fft.forward_pair(p0, p1, h0, h1, cwork);
        for (size_t a = 0; a < nact; ++a) {
            size_t idx = active_idx[a];
            int ix = static_cast<int>(idx / (static_cast<size_t>(cfg.ny) * cfg.nz));
            int iy = static_cast<int>((idx / cfg.nz) % cfg.ny);
            int iz = static_cast<int>(idx % cfg.nz);
            double kx = kx_arr[ix], ky = ky_arr[iy], kz = kz_arr[iz];
            cdouble tx = ky * h1[idx], ty = kx * h1[idx], tz = kz * h0[idx];
            rhs.ux[idx] += cdouble(tx.imag(), -tx.real());
            rhs.uy[idx] += cdouble(ty.imag(), -ty.real());
            rhs.uz[idx] += cdouble(tz.imag(), -tz.real());
        }

        // Pair 3: p0 = ux*uz, p1 = uy*uz
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < ntot; ++i) {
            p0[i] = r_ux[i] * r_uz[i];
            p1[i] = r_uy[i] * r_uz[i];
        }
        fft.forward_pair(p0, p1, h0, h1, cwork);
        for (size_t a = 0; a < nact; ++a) {
            size_t idx = active_idx[a];
            int ix = static_cast<int>(idx / (static_cast<size_t>(cfg.ny) * cfg.nz));
            int iy = static_cast<int>((idx / cfg.nz) % cfg.ny);
            int iz = static_cast<int>(idx % cfg.nz);
            double kx = kx_arr[ix], ky = ky_arr[iy], kz = kz_arr[iz];
            cdouble tx = kz * h0[idx], ty = kz * h1[idx], tz = kx * h0[idx] + ky * h1[idx];
            rhs.ux[idx] += cdouble(tx.imag(), -tx.real());
            rhs.uy[idx] += cdouble(ty.imag(), -ty.real());
            rhs.uz[idx] += cdouble(tz.imag(), -tz.real());
        }

        // Buoyancy pairs (only when Nb > 0)
        if (cfg.Nb > 0.0) {
            if (!no_2dv_adv_b) {
                #pragma omp parallel for schedule(static)
                for (size_t i = 0; i < ntot; ++i) {
                    p0[i] = r_ux[i] * r_b[i];
                    p1[i] = r_uy[i] * r_b[i];
                }
            } else {
                std::vector<double> u2dx(static_cast<size_t>(cfg.nx) * cfg.ny, 0.0);
                std::vector<double> u2dy(static_cast<size_t>(cfg.nx) * cfg.ny, 0.0);
                double invNz = 1.0 / cfg.nz;
                for (int ij = 0; ij < cfg.nx * cfg.ny; ++ij) {
                    double sx = 0.0, sy = 0.0;
                    size_t base = static_cast<size_t>(ij) * cfg.nz;
                    for (int iz = 0; iz < cfg.nz; ++iz) { sx += r_ux[base + iz]; sy += r_uy[base + iz]; }
                    u2dx[ij] = sx * invNz; u2dy[ij] = sy * invNz;
                }
                #pragma omp parallel for schedule(static)
                for (size_t i = 0; i < ntot; ++i) {
                    size_t ij = i / cfg.nz;
                    p0[i] = (r_ux[i] - u2dx[ij]) * r_b[i];
                    p1[i] = (r_uy[i] - u2dy[ij]) * r_b[i];
                }
            }
            fft.forward_pair(p0, p1, h0, h1, cwork);
            for (size_t a = 0; a < nact; ++a) {
                size_t idx = active_idx[a];
                int ix = static_cast<int>(idx / (static_cast<size_t>(cfg.ny) * cfg.nz));
                int iy = static_cast<int>((idx / cfg.nz) % cfg.ny);
                cdouble tb = kx_arr[ix] * h0[idx] + ky_arr[iy] * h1[idx];
                rhs.b[idx] += cdouble(tb.imag(), -tb.real());
            }
            #pragma omp parallel for schedule(static)
            for (size_t i = 0; i < ntot; ++i) p0[i] = r_uz[i] * r_b[i];
            fft.forward_single(p0, h0, cwork);
            for (size_t a = 0; a < nact; ++a) {
                size_t idx = active_idx[a];
                int iz = static_cast<int>(idx % cfg.nz);
                cdouble tb = kz_arr[iz] * h0[idx];
                rhs.b[idx] += cdouble(tb.imag(), -tb.real());
            }
        }

        // Solenoidal projection + ablations strictly on active_idx (~29.6% of grid!)
        #pragma omp parallel for schedule(static)
        for (size_t a = 0; a < nact; ++a) {
            size_t idx = active_idx[a];
            int ix = static_cast<int>(idx / (static_cast<size_t>(cfg.ny) * cfg.nz));
            int iy = static_cast<int>((idx / cfg.nz) % cfg.ny);
            int iz = static_cast<int>(idx % cfg.nz);
            double kx = kx_arr[ix], ky = ky_arr[iy], kz = kz_arr[iz];
            double kh2 = kx * kx + ky * ky;
            double k2 = kh2 + kz * kz;
            cdouble nx_v = rhs.ux[idx], ny_v = rhs.uy[idx], nz_v = rhs.uz[idx], nb_v = rhs.b[idx];
            cdouble kdotn = kx * nx_v + ky * ny_v + kz * nz_v;
            double invk2 = 1.0 / k2;
            nx_v -= (kx * invk2) * kdotn;
            ny_v -= (ky * invk2) * kdotn;
            nz_v -= (kz * invk2) * kdotn;
            if (no_vshf && ix == 0 && iy == 0 && iz != 0) {
                nx_v = ny_v = nz_v = cdouble(0.0, 0.0);
            }
            if (no_2dw && iz == 0 && kh2 > 0.0) {
                nz_v = cdouble(0.0, 0.0);
                nb_v = cdouble(0.0, 0.0);
            }
            if (no3dv && iz != 0 && kh2 > 0.0) {
                double kh = std::sqrt(kh2);
                double e1x = -ky / kh, e1y = kx / kh;
                cdouble nt = e1x * nx_v + e1y * ny_v;
                nx_v -= nt * e1x;
                ny_v -= nt * e1y;
            }
            rhs.ux[idx] = nx_v;
            rhs.uy[idx] = ny_v;
            rhs.uz[idx] = nz_v;
            rhs.b[idx]  = nb_v;
        }

        // Optional ablation: no_2dv_mix_3d removes ONLY the 2DV-catalyzed 3DV <-> 3DW_K mixing
        // while keeping intra-sector 2DV advection intact!
        if (no_2dv_mix_3d) {
            remove_2dv_mix_3d(s, rhs);
        }

        double dx = 2.0 * PI / cfg.nx;
        double dy = 2.0 * PI / cfg.ny;
        double dz = (2.0 * PI / cfg.aspect) / cfg.nz;
        return max_u / dx + max_v / dy + max_w / dz;
    }

    // Helper for no_2dv_mix_3d ablation: subtract P_{3DW}[-(u_2D.grad)u_3DV] and P_{3DV}[-(u_2D.grad)u_3DW]
    void remove_2dv_mix_3d(const SpectralState& s, SpectralState& rhs) {
        std::vector<cdouble> u2x(ntot, 0.0), u2y(ntot, 0.0);
        std::vector<cdouble> v3x(ntot, 0.0), v3y(ntot, 0.0);
        std::vector<cdouble> w3x(ntot, 0.0), w3y(ntot, 0.0), w3z(ntot, 0.0);
        #pragma omp parallel for schedule(static)
        for (int ix = 0; ix < cfg.nx; ++ix) {
            double kx = kx_arr[ix];
            for (int iy = 0; iy < cfg.ny; ++iy) {
                double ky = ky_arr[iy];
                double kh2 = kx * kx + ky * ky;
                if (kh2 == 0.0) continue;
                double kh = std::sqrt(kh2);
                double e1x = -ky / kh, e1y = kx / kh;
                size_t row = (static_cast<size_t>(ix) * cfg.ny + iy) * cfg.nz;
                // iz = 0 -> 2DV
                if (dealias[row]) {
                    cdouble ut = e1x * s.ux[row] + e1y * s.uy[row];
                    u2x[row] = ut * e1x;
                    u2y[row] = ut * e1y;
                }
                for (int iz = 1; iz < cfg.nz; ++iz) {
                    size_t idx = row + iz;
                    if (!dealias[idx]) continue;
                    cdouble ut = e1x * s.ux[idx] + e1y * s.uy[idx];
                    v3x[idx] = ut * e1x;
                    v3y[idx] = ut * e1y;
                    w3x[idx] = s.ux[idx] - v3x[idx];
                    w3y[idx] = s.uy[idx] - v3y[idx];
                    w3z[idx] = s.uz[idx];
                }
            }
        }
        std::vector<double> r2x(ntot), r2y(ntot), rv3x(ntot), rv3y(ntot), rw3x(ntot), rw3y(ntot), rw3z(ntot), rzero(ntot, 0.0);
        fft.inverse_pair(u2x, u2y, r2x, r2y, cwork);
        fft.inverse_pair(v3x, v3y, rv3x, rv3y, cwork);
        fft.inverse_pair(w3x, w3y, rw3x, rw3y, cwork);
        fft.inverse_pair(w3z, u2x, rw3z, rzero, cwork); // reuse u2x dummy

        // Compute -(u_2D . grad) u_3DV = -div_h(u_2D x u_3DV) -> subtract its 3DW projection
        std::vector<double> q0(ntot), q1(ntot), q2(ntot), q3(ntot);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < ntot; ++i) {
            q0[i] = r2x[i] * rv3x[i];
            q1[i] = r2y[i] * rv3x[i];
            q2[i] = r2x[i] * rv3y[i];
            q3[i] = r2y[i] * rv3y[i];
        }
        fft.forward_pair(q0, q1, h0, h1, cwork);
        fft.forward_pair(q2, q3, h2, h3, cwork);
        #pragma omp parallel for schedule(static)
        for (int ix = 0; ix < cfg.nx; ++ix) {
            double kx = kx_arr[ix];
            for (int iy = 0; iy < cfg.ny; ++iy) {
                double ky = ky_arr[iy];
                double kh2 = kx * kx + ky * ky;
                if (kh2 == 0.0) continue;
                double kh = std::sqrt(kh2);
                size_t row = (static_cast<size_t>(ix) * cfg.ny + iy) * cfg.nz;
                for (int iz = 1; iz < cfg.nz; ++iz) {
                    size_t idx = row + iz;
                    if (!dealias[idx]) continue;
                    double kz = kz_arr[iz];
                    double kmag = std::sqrt(kh2 + kz * kz);
                    double e2x = (kx * kz) / (kh * kmag);
                    double e2y = (ky * kz) / (kh * kmag);
                    double e2z = -kh / kmag;
                    cdouble nx_v = cdouble(0.0, -1.0) * (kx * h0[idx] + ky * h1[idx]);
                    cdouble ny_v = cdouble(0.0, -1.0) * (kx * h2[idx] + ky * h3[idx]);
                    cdouble np = e2x * nx_v + e2y * ny_v; // nz_v = 0
                    rhs.ux[idx] -= np * e2x;
                    rhs.uy[idx] -= np * e2y;
                    rhs.uz[idx] -= np * e2z;
                }
            }
        }
        // Compute -(u_2D . grad) u_3DW = -div_h(u_2D x u_3DW_h) -> subtract its 3DV projection
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < ntot; ++i) {
            q0[i] = r2x[i] * rw3x[i];
            q1[i] = r2y[i] * rw3x[i];
            q2[i] = r2x[i] * rw3y[i];
            q3[i] = r2y[i] * rw3y[i];
        }
        fft.forward_pair(q0, q1, h0, h1, cwork);
        fft.forward_pair(q2, q3, h2, h3, cwork);
        #pragma omp parallel for schedule(static)
        for (int ix = 0; ix < cfg.nx; ++ix) {
            double kx = kx_arr[ix];
            for (int iy = 0; iy < cfg.ny; ++iy) {
                double ky = ky_arr[iy];
                double kh2 = kx * kx + ky * ky;
                if (kh2 == 0.0) continue;
                double kh = std::sqrt(kh2);
                double e1x = -ky / kh, e1y = kx / kh;
                size_t row = (static_cast<size_t>(ix) * cfg.ny + iy) * cfg.nz;
                for (int iz = 1; iz < cfg.nz; ++iz) {
                    size_t idx = row + iz;
                    if (!dealias[idx]) continue;
                    cdouble nx_v = cdouble(0.0, -1.0) * (kx * h0[idx] + ky * h1[idx]);
                    cdouble ny_v = cdouble(0.0, -1.0) * (kx * h2[idx] + ky * h3[idx]);
                    cdouble nt = e1x * nx_v + e1y * ny_v;
                    rhs.ux[idx] -= nt * e1x;
                    rhs.uy[idx] -= nt * e1y;
                }
            }
        }
    }

    // One IFRK2 (Heun) step + white-in-time Gaussian 2DV forcing kick
    // Exact 2nd-order integrating factor scheme (only 2 nonlinear evaluations per step!)
    std::pair<double, double> step_ifrk2(SpectralState& y, double dt, std::vector<double>* f_shell = nullptr) {
        double cfl_rate = compute_nonlinear(y, k1);
        const size_t nact = active_idx.size();

        // Predictor: y2 = E_1(y + dt * k1) strictly over active_idx (~29.6% of grid!)
        #pragma omp parallel for schedule(static)
        for (size_t a = 0; a < nact; ++a) {
            size_t i = active_idx[a];
            y2.ux[i] = y.ux[i] + dt * k1.ux[i];
            y2.uy[i] = y.uy[i] + dt * k1.uy[i];
            y2.uz[i] = y.uz[i] + dt * k1.uz[i];
            y2.b[i]  = y.b[i]  + dt * k1.b[i];
        }
        apply_linear_exp(y2, y2, dt);
        compute_nonlinear(y2, k2);

        // Corrector: y_{n+1} = E_1(y + 0.5*dt*k1) + 0.5*dt*k2
        #pragma omp parallel for schedule(static)
        for (size_t a = 0; a < nact; ++a) {
            size_t i = active_idx[a];
            y3.ux[i] = y.ux[i] + 0.5 * dt * k1.ux[i];
            y3.uy[i] = y.uy[i] + 0.5 * dt * k1.uy[i];
            y3.uz[i] = y.uz[i] + 0.5 * dt * k1.uz[i];
            y3.b[i]  = y.b[i]  + 0.5 * dt * k1.b[i];
        }
        apply_linear_exp(y3, y3, dt);
        #pragma omp parallel for schedule(static)
        for (size_t a = 0; a < nact; ++a) {
            size_t i = active_idx[a];
            y.ux[i] = y3.ux[i] + 0.5 * dt * k2.ux[i];
            y.uy[i] = y3.uy[i] + 0.5 * dt * k2.uy[i];
            y.uz[i] = y3.uz[i] + 0.5 * dt * k2.uz[i];
            y.b[i]  = y3.b[i]  + 0.5 * dt * k2.b[i];
        }

        return {cfl_rate, apply_forcing_kick(y, dt, f_shell)};
    }

    double apply_forcing_kick(SpectralState& y, double dt, std::vector<double>* f_shell = nullptr) {
        double dE_kick = 0.0;
        if (cfg.eps_f > 0.0 && n_force_modes > 0) {
            double sigma = std::sqrt(2.0 * cfg.eps_f / double(n_force_modes));
            double amp = sigma * std::sqrt(dt) / std::sqrt(2.0);
            std::normal_distribution<double> nd(0.0, 1.0);
            for (const auto& fp : force_pairs) {
                cdouble dut(amp * nd(rng), amp * nd(rng));
                cdouble dux = dut * fp.e1x;
                cdouble duy = dut * fp.e1y;
                cdouble ox = y.ux[fp.idx_pos], oy = y.uy[fp.idx_pos];
                double e_before = std::norm(ox) + std::norm(oy);
                y.ux[fp.idx_pos] = ox + dux;
                y.uy[fp.idx_pos] = oy + duy;
                double e_after = std::norm(y.ux[fp.idx_pos]) + std::norm(y.uy[fp.idx_pos]);
                y.ux[fp.idx_neg] = std::conj(y.ux[fp.idx_pos]);
                y.uy[fp.idx_neg] = std::conj(y.uy[fp.idx_pos]);
                double pair_dE = (e_after - e_before);
                dE_kick += pair_dE;
                if (f_shell) (*f_shell)[fp.kh_b] += pair_dE / dt;
            }
        }
        return dE_kick / dt;
    }

    // One IFRK4 step + white-in-time Gaussian 2DV forcing kick
    // Returns (max_cfl_rate, realized_eps_inj)
    std::pair<double, double> step_ifrk4(SpectralState& y, double dt, std::vector<double>* f_shell = nullptr) {
        double cfl_rate = compute_nonlinear(y, k1);

        // y2 = E_h(y + 0.5*dt*k1)
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < ntot; ++i) {
            y2.ux[i] = y.ux[i] + 0.5 * dt * k1.ux[i];
            y2.uy[i] = y.uy[i] + 0.5 * dt * k1.uy[i];
            y2.uz[i] = y.uz[i] + 0.5 * dt * k1.uz[i];
            y2.b[i]  = y.b[i]  + 0.5 * dt * k1.b[i];
        }
        apply_linear_exp(y2, y2, 0.5 * dt);
        compute_nonlinear(y2, k2);

        // y3 = E_h(y) + 0.5*dt*k2
        apply_linear_exp(y, y3, 0.5 * dt);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < ntot; ++i) {
            y4.ux[i] = y3.ux[i] + 0.5 * dt * k2.ux[i];
            y4.uy[i] = y3.uy[i] + 0.5 * dt * k2.uy[i];
            y4.uz[i] = y3.uz[i] + 0.5 * dt * k2.uz[i];
            y4.b[i]  = y3.b[i]  + 0.5 * dt * k2.b[i];
        }
        compute_nonlinear(y4, k3);

        // y4 = E_1(y) + dt * E_h(k3) = E_h(y3 + dt * k3)  (since y3 == E_h(y)!)
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < ntot; ++i) {
            y4.ux[i] = y3.ux[i] + dt * k3.ux[i];
            y4.uy[i] = y3.uy[i] + dt * k3.uy[i];
            y4.uz[i] = y3.uz[i] + dt * k3.uz[i];
            y4.b[i]  = y3.b[i]  + dt * k3.b[i];
        }
        apply_linear_exp(y4, y4, 0.5 * dt);
        compute_nonlinear(y4, k4);

        // Combine: y_{n+1} = E_1(y + (dt/6)*k1) + E_h((dt/3)*(k2 + k3)) + (dt/6)*k4
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < ntot; ++i) {
            y2.ux[i] = y.ux[i] + (dt / 6.0) * k1.ux[i];
            y2.uy[i] = y.uy[i] + (dt / 6.0) * k1.uy[i];
            y2.uz[i] = y.uz[i] + (dt / 6.0) * k1.uz[i];
            y2.b[i]  = y.b[i]  + (dt / 6.0) * k1.b[i];

            y3.ux[i] = (dt / 3.0) * (k2.ux[i] + k3.ux[i]);
            y3.uy[i] = (dt / 3.0) * (k2.uy[i] + k3.uy[i]);
            y3.uz[i] = (dt / 3.0) * (k2.uz[i] + k3.uz[i]);
            y3.b[i]  = (dt / 3.0) * (k2.b[i]  + k3.b[i]);
        }
        apply_linear_exp(y2, y2, dt);
        apply_linear_exp(y3, y3, 0.5 * dt);

        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < ntot; ++i) {
            y.ux[i] = y2.ux[i] + y3.ux[i] + (dt / 6.0) * k4.ux[i];
            y.uy[i] = y2.uy[i] + y3.uy[i] + (dt / 6.0) * k4.uy[i];
            y.uz[i] = y2.uz[i] + y3.uz[i] + (dt / 6.0) * k4.uz[i];
            y.b[i]  = y2.b[i]  + y3.b[i]  + (dt / 6.0) * k4.b[i];
        }

        // Apply white-in-time Gaussian forcing kick strictly to 2DV forcing shell
        double dE_kick = 0.0;
        if (cfg.eps_f > 0.0 && n_force_modes > 0) {
            double sigma = std::sqrt(2.0 * cfg.eps_f / double(n_force_modes));
            double amp = sigma * std::sqrt(dt) / std::sqrt(2.0);
            std::normal_distribution<double> nd(0.0, 1.0);
            for (const auto& fp : force_pairs) {
                cdouble dut(amp * nd(rng), amp * nd(rng));
                cdouble dux = dut * fp.e1x;
                cdouble duy = dut * fp.e1y;
                // Pos mode
                cdouble ox = y.ux[fp.idx_pos], oy = y.uy[fp.idx_pos];
                double e_before = std::norm(ox) + std::norm(oy);
                y.ux[fp.idx_pos] = ox + dux;
                y.uy[fp.idx_pos] = oy + duy;
                double e_after = std::norm(y.ux[fp.idx_pos]) + std::norm(y.uy[fp.idx_pos]);
                // Neg mode (Hermitian conjugate!)
                y.ux[fp.idx_neg] = std::conj(y.ux[fp.idx_pos]);
                y.uy[fp.idx_neg] = std::conj(y.uy[fp.idx_pos]);
                // Contribution of pair = 0.5 * 2 * (e_after - e_before)
                double pair_dE = (e_after - e_before);
                dE_kick += pair_dE;
                if (f_shell) (*f_shell)[fp.kh_b] += pair_dE / dt;
            }
        }
        return {cfl_rate, dE_kick / dt};
    }

    // -----------------------------------------------------------------------
    // Exact 8-Sector Orthogonal Decomposition & Complete Triad Transfer Suite
    // -----------------------------------------------------------------------
    struct Diagnostics {
        int n_samples = 0;
        // Global energies
        double E_sec[NSEC] = {0};
        double E_bsec[NBSEC] = {0};
        double E_uz = 0.0;
        double E_wave_equi = 0.0;
        // Global dissipations & conversion
        double eps_nu_sec[NSEC] = {0};
        double eps_alpha_2dv = 0.0;
        double eps_kap_bsec[NBSEC] = {0};
        double C_2dw = 0.0, C_3dw = 0.0;
        double C_abs_max = 0.0; // sum_k omega_k |a+| |a-|
        // Complete 5x5x5 kinetic integral transfer tensor T_int[C][A][B]
        double T_kin_int[NSEC][NSEC][NSEC] = {{{0}}};
        // Complete 5x3x3 buoyancy integral transfer tensor T_pe_int[C][P][Q]
        double T_pe_int[NSEC][NBSEC][NBSEC] = {{{0}}};
        // 1D horizontal spectra (size max_kh_bin + 1)
        std::vector<double> E_kh[NSEC];
        std::vector<double> Eb_kh[NBSEC];
        std::vector<double> C2dw_kh, C3dw_kh;
        std::vector<double> Dnu_kh[NSEC];
        std::vector<double> Dalpha_2dv_kh;
        std::vector<double> Dkap_kh[NBSEC];
        // Selected key triad transfer spectra T(k_h) (complete decomposition!)
        // Kinetic transfers T_{A->B}^{(C)}(k_h) stored for ALL (C, A, B) pairs -> 125 tiny vectors!
        std::vector<double> T_kin_kh[NSEC][NSEC][NSEC];
        // Potential transfers T_{P->Q}^{(C)}(k_h) stored for ALL (C, P, Q) -> 45 tiny vectors!
        std::vector<double> T_pe_kh[NSEC][NBSEC][NBSEC];
        // Isotropic spherical spectra & total transfers (for Sozza et al. comparison)
        std::vector<double> EK_iso, EP_iso, TK_iso, TP_iso, C_iso;
        // Vertical wavenumber spectra
        std::vector<double> EK_kz, EP_kz, C_kz;
        // Conservation & zero-theorem max errors across all snapshots
        double max_err_kin_closure = 0.0;
        double max_err_pe_closure = 0.0;
        double max_err_antisym = 0.0;
        double max_err_zero_theorems = 0.0;
        double max_err_thm2_lie = 0.0;

        void init(int mkh, int mk, int mkz) {
            for (int a = 0; a < NSEC; ++a) {
                E_kh[a].assign(mkh + 1, 0.0);
                Dnu_kh[a].assign(mkh + 1, 0.0);
                for (int b = 0; b < NSEC; ++b)
                    for (int c = 0; c < NSEC; ++c)
                        T_kin_kh[c][a][b].assign(mkh + 1, 0.0);
            }
            for (int p = 0; p < NBSEC; ++p) {
                Eb_kh[p].assign(mkh + 1, 0.0);
                Dkap_kh[p].assign(mkh + 1, 0.0);
                for (int q = 0; q < NBSEC; ++q)
                    for (int c = 0; c < NSEC; ++c)
                        T_pe_kh[c][p][q].assign(mkh + 1, 0.0);
            }
            C2dw_kh.assign(mkh + 1, 0.0);
            C3dw_kh.assign(mkh + 1, 0.0);
            Dalpha_2dv_kh.assign(mkh + 1, 0.0);
            EK_iso.assign(mk + 1, 0.0);
            EP_iso.assign(mk + 1, 0.0);
            TK_iso.assign(mk + 1, 0.0);
            TP_iso.assign(mk + 1, 0.0);
            C_iso.assign(mk + 1, 0.0);
            EK_kz.assign(mkz + 1, 0.0);
            EP_kz.assign(mkz + 1, 0.0);
            C_kz.assign(mkz + 1, 0.0);
        }
    };

    void accumulate_diagnostics(const SpectralState& s, Diagnostics& d) {
        const double Nb = cfg.Nb;
        const double invNb2 = (Nb > 0.0) ? (1.0 / (Nb * Nb)) : 0.0;
        const double nu = cfg.nu;
        const double kappa = cfg.kappa;
        const double alpha = cfg.alpha;
        const double k_alpha = cfg.k_alpha;

        // 1. Decompose spectral velocity into 5 exact orthogonal solenoidal sectors
        //    and buoyancy into 3 exact orthogonal sectors
        std::array<std::vector<cdouble>, NSEC> sx, sy, sz;
        for (int m = 0; m < NSEC; ++m) {
            sx[m].assign(ntot, cdouble(0.0, 0.0));
            sy[m].assign(ntot, cdouble(0.0, 0.0));
            sz[m].assign(ntot, cdouble(0.0, 0.0));
        }
        std::array<std::vector<cdouble>, NBSEC> sb;
        for (int p = 0; p < NBSEC; ++p) sb[p].assign(ntot, cdouble(0.0, 0.0));

        for (int ix = 0; ix < cfg.nx; ++ix) {
            double kx = kx_arr[ix];
            for (int iy = 0; iy < cfg.ny; ++iy) {
                double ky = ky_arr[iy];
                double kh2 = kx * kx + ky * ky;
                double kh = std::sqrt(kh2);
                size_t row = (static_cast<size_t>(ix) * cfg.ny + iy) * cfg.nz;
                for (int iz = 0; iz < cfg.nz; ++iz) {
                    size_t idx = row + iz;
                    if (!dealias[idx]) continue;
                    double kz = kz_arr[iz];
                    double k2 = kh2 + kz * kz;
                    double k2p = (cfg.hyper_p == 1) ? k2 : std::pow(k2, cfg.hyper_p);
                    double kmag = std::sqrt(k2);
                    int khb = kh_bin[idx];
                    int kb  = k_bin[idx];
                    int kzb = kz_bin[idx];

                    cdouble ux = s.ux[idx], uy = s.uy[idx], uz = s.uz[idx], bv = s.b[idx];
                    double ek_tot = 0.5 * (std::norm(ux) + std::norm(uy) + std::norm(uz));
                    double ep_tot = 0.5 * invNb2 * std::norm(bv);
                    double conv = - (std::conj(uz) * bv).real();

                    d.E_uz += 0.5 * std::norm(uz);
                    d.EK_iso[kb] += ek_tot;
                    d.EP_iso[kb] += ep_tot;
                    d.C_iso[kb]  += conv;
                    d.EK_kz[kzb] += ek_tot;
                    d.EP_kz[kzb] += ep_tot;
                    d.C_kz[kzb]  += conv;

                    if (kh == 0.0) {
                        // VSHF (sec 2) & B_SH (bsec 2)
                        sx[2][idx] = ux;
                        sy[2][idx] = uy;
                        sb[2][idx] = bv;
                        double e_s = 0.5 * (std::norm(ux) + std::norm(uy));
                        d.E_sec[2] += e_s;
                        d.E_kh[2][khb] += e_s;
                        d.eps_nu_sec[2] += 2.0 * nu * k2p * e_s;
                        d.Dnu_kh[2][khb] += 2.0 * nu * k2p * e_s;

                        d.E_bsec[2] += ep_tot;
                        d.Eb_kh[2][khb] += ep_tot;
                        d.eps_kap_bsec[2] += 2.0 * kappa * k2p * ep_tot;
                        d.Dkap_kh[2][khb] += 2.0 * kappa * k2p * ep_tot;
                    } else {
                        double e1x = -ky / kh, e1y = kx / kh;
                        cdouble ut = e1x * ux + e1y * uy;
                        cdouble vx = ut * e1x, vy = ut * e1y;
                        cdouble wx = ux - vx, wy = uy - vy, wz = uz;

                        double e_v = 0.5 * std::norm(ut);
                        double e_w = 0.5 * (std::norm(wx) + std::norm(wy) + std::norm(wz));

                        if (iz == 0) {
                            // 2DV (sec 0), 2DW_K (sec 3), 2DW_P (bsec 0)
                            sx[0][idx] = vx; sy[0][idx] = vy;
                            sz[3][idx] = wz; // wx=wy=0 for iz=0
                            sb[0][idx] = bv;

                            d.E_sec[0] += e_v;
                            d.E_kh[0][khb] += e_v;
                            d.eps_nu_sec[0] += 2.0 * nu * k2p * e_v;
                            d.Dnu_kh[0][khb] += 2.0 * nu * k2p * e_v;
                            if (kh <= k_alpha) {
                                d.eps_alpha_2dv += 2.0 * alpha * e_v;
                                d.Dalpha_2dv_kh[khb] += 2.0 * alpha * e_v;
                            }

                            d.E_sec[3] += e_w;
                            d.E_kh[3][khb] += e_w;
                            d.eps_nu_sec[3] += 2.0 * nu * k2p * e_w;
                            d.Dnu_kh[3][khb] += 2.0 * nu * k2p * e_w;

                            d.E_bsec[0] += ep_tot;
                            d.Eb_kh[0][khb] += ep_tot;
                            d.eps_kap_bsec[0] += 2.0 * kappa * k2p * ep_tot;
                            d.Dkap_kh[0][khb] += 2.0 * kappa * k2p * ep_tot;

                            d.C_2dw += conv;
                            d.C2dw_kh[khb] += conv;
                        } else {
                            // 3DV (sec 1), 3DW_K (sec 4), 3DW_P (bsec 1)
                            sx[1][idx] = vx; sy[1][idx] = vy;
                            sx[4][idx] = wx; sy[4][idx] = wy; sz[4][idx] = wz;
                            sb[1][idx] = bv;

                            d.E_sec[1] += e_v;
                            d.E_kh[1][khb] += e_v;
                            d.eps_nu_sec[1] += 2.0 * nu * k2p * e_v;
                            d.Dnu_kh[1][khb] += 2.0 * nu * k2p * e_v;

                            d.E_sec[4] += e_w;
                            d.E_kh[4][khb] += e_w;
                            d.eps_nu_sec[4] += 2.0 * nu * k2p * e_w;
                            d.Dnu_kh[4][khb] += 2.0 * nu * k2p * e_w;

                            d.E_bsec[1] += ep_tot;
                            d.Eb_kh[1][khb] += ep_tot;
                            d.eps_kap_bsec[1] += 2.0 * kappa * k2p * ep_tot;
                            d.Dkap_kh[1][khb] += 2.0 * kappa * k2p * ep_tot;

                            d.C_3dw += conv;
                            d.C3dw_kh[khb] += conv;
                        }
                        if (Nb > 0.0) {
                            double om = Nb * (kh / kmag);
                            double e2x = (kx * kz) / (kh * kmag);
                            double e2y = (ky * kz) / (kh * kmag);
                            double e2z = -kh / kmag;
                            cdouble up = e2x * ux + e2y * uy + e2z * uz;
                            cdouble ap = (up + cdouble(0.0, 1.0) * (bv / Nb)) / std::sqrt(2.0);
                            cdouble am = (up - cdouble(0.0, 1.0) * (bv / Nb)) / std::sqrt(2.0);
                            d.C_abs_max += om * std::abs(ap) * std::abs(am);
                            d.E_wave_equi += 2.0 * std::min(e_w, ep_tot);
                        }
                    }
                }
            }
        }

        // 2. Transform all 5 velocity sectors & 3 buoyancy sectors to physical space
        std::array<std::vector<double>, NSEC> rx, ry, rz;
        for (int m = 0; m < NSEC; ++m) {
            rx[m].resize(ntot); ry[m].resize(ntot); rz[m].resize(ntot);
            fft.inverse_pair(sx[m], sy[m], rx[m], ry[m], cwork);
            std::vector<double> dummy(ntot);
            fft.inverse_pair(sz[m], sx[0], rz[m], dummy, cwork); // sx[0] dummy
        }
        std::array<std::vector<double>, NBSEC> rb;
        for (int p = 0; p < NBSEC; ++p) rb[p].resize(ntot);
        fft.inverse_pair(sb[0], sb[1], rb[0], rb[1], cwork);
        {
            std::vector<double> dummy(ntot);
            fft.inverse_pair(sb[2], sb[0], rb[2], dummy, cwork);
        }

        // Also compute exact total nonlinear RHS for closure & isotropic flux check
        SpectralState full_rhs;
        full_rhs.resize(ntot);
        compute_nonlinear(s, full_rhs);

        std::vector<double> tk_full_kh[NSEC], tp_full_kh[NBSEC];
        for (int b = 0; b < NSEC; ++b) tk_full_kh[b].assign(max_kh_bin + 1, 0.0);
        for (int q = 0; q < NBSEC; ++q) tp_full_kh[q].assign(max_kh_bin + 1, 0.0);

        for (size_t idx = 0; idx < ntot; ++idx) {
            if (!dealias[idx]) continue;
            int khb = kh_bin[idx];
            int kb  = k_bin[idx];
            double tk_mode = (std::conj(s.ux[idx]) * full_rhs.ux[idx] +
                              std::conj(s.uy[idx]) * full_rhs.uy[idx] +
                              std::conj(s.uz[idx]) * full_rhs.uz[idx]).real();
            double tp_mode = invNb2 * (std::conj(s.b[idx]) * full_rhs.b[idx]).real();
            d.TK_iso[kb] += tk_mode;
            d.TP_iso[kb] += tp_mode;
            for (int b = 0; b < NSEC; ++b) {
                tk_full_kh[b][khb] += (std::conj(sx[b][idx]) * full_rhs.ux[idx] +
                                       std::conj(sy[b][idx]) * full_rhs.uy[idx] +
                                       std::conj(sz[b][idx]) * full_rhs.uz[idx]).real();
            }
            for (int q = 0; q < NBSEC; ++q) {
                tp_full_kh[q][khb] += invNb2 * (std::conj(sb[q][idx]) * full_rhs.b[idx]).real();
            }
        }

        // 3. Exact mode-to-mode kinetic transfers (exploiting zero components for 3x speedup
        //    while retaining 100% exact verification in unit_test_only mode!):
        //    Sectors 0(2DV), 1(3DV), 2(VSHF) have uz == 0; sector 3(2DW_K) has ux == uy == 0.
        double snap_T_kin[NSEC][NSEC][NSEC] = {{{0}}};
        std::vector<double> snap_sum_B[NSEC];
        for (int b = 0; b < NSEC; ++b) snap_sum_B[b].assign(max_kh_bin + 1, 0.0);

        auto has_h = [](int m) { return m != 3; };
        auto has_z = [](int m) { return m == 3 || m == 4; };

        for (int C = 0; C < NSEC; ++C) {
            const auto& cx = rx[C]; const auto& cy = ry[C]; const auto& cz = rz[C];
            const bool ch = cfg.unit_test_only || has_h(C);
            const bool czf = cfg.unit_test_only || has_z(C);
            for (int A = 0; A < NSEC; ++A) {
                // Skip exact zero pairs when not running unit_test_only:
                // (C in {0,1,2} && A == 2) => (u_C . grad_h) u_VSHF == 0 identically!
                // (C == 3 && (A == 0 || A == 3)) => uz0 * d_z (2D field) == 0 identically!
                if (!cfg.unit_test_only) {
                    if (A == 2 && !has_z(C)) continue;
                    if (C == 3 && (A == 0 || A == 3)) continue;
                }
                const auto& ax = rx[A]; const auto& ay = ry[A]; const auto& az = rz[A];
                const bool ah = cfg.unit_test_only || has_h(A);
                const bool azf = cfg.unit_test_only || has_z(A);

                // Collect active product slots and transform in pairs
                std::vector<double> zzero;
                auto zero_h = [&](std::vector<cdouble>& dst) {
                    std::fill(dst.begin(), dst.end(), cdouble(0.0, 0.0));
                };
                bool need[9] = {
                    ch && ah,  ch && ah,  czf && ah,
                    ch && ah,  ch && ah,  czf && ah,
                    ch && azf, ch && azf, czf && azf
                };
                std::vector<double>* ps[9] = {&p0,&p1,&p2,&p3,&p4,&p5,&p6,&p7,&p8};
                std::vector<cdouble>* hs[9] = {&h0,&h1,&h2,&h3,&h4,&h5,&h6,&h7,&h8};
                std::vector<int> active;
                for (int q = 0; q < 9; ++q) {
                    if (need[q]) active.push_back(q);
                    else zero_h(*hs[q]);
                }
                #pragma omp parallel for schedule(static)
                for (size_t i = 0; i < ntot; ++i) {
                    if (need[0]) p0[i] = cx[i] * ax[i];
                    if (need[1]) p1[i] = cy[i] * ax[i];
                    if (need[2]) p2[i] = cz[i] * ax[i];
                    if (need[3]) p3[i] = cx[i] * ay[i];
                    if (need[4]) p4[i] = cy[i] * ay[i];
                    if (need[5]) p5[i] = cz[i] * ay[i];
                    if (need[6]) p6[i] = cx[i] * az[i];
                    if (need[7]) p7[i] = cy[i] * az[i];
                    if (need[8]) p8[i] = cz[i] * az[i];
                }
                for (size_t m = 0; m < active.size(); m += 2) {
                    if (m + 1 < active.size()) {
                        fft.forward_pair(*ps[active[m]], *ps[active[m+1]],
                                         *hs[active[m]], *hs[active[m+1]], cwork);
                    } else {
                        fft.forward_single(*ps[active[m]], *hs[active[m]], cwork);
                    }
                }

                // Accumulate -Re(u_B^* . (i k_j T_{ji})) into each recipient B and kh_bin
                for (int ix = 0; ix < cfg.nx; ++ix) {
                    double kx = kx_arr[ix];
                    for (int iy = 0; iy < cfg.ny; ++iy) {
                        double ky = ky_arr[iy];
                        size_t row = (static_cast<size_t>(ix) * cfg.ny + iy) * cfg.nz;
                        for (int iz = 0; iz < cfg.nz; ++iz) {
                            size_t idx = row + iz;
                            if (!dealias[idx]) continue;
                            double kz = kz_arr[iz];
                            cdouble fx_v = cdouble(0.0, -1.0) * (kx * h0[idx] + ky * h1[idx] + kz * h2[idx]);
                            cdouble fy_v = cdouble(0.0, -1.0) * (kx * h3[idx] + ky * h4[idx] + kz * h5[idx]);
                            cdouble fz_v = cdouble(0.0, -1.0) * (kx * h6[idx] + ky * h7[idx] + kz * h8[idx]);
                            int khb = kh_bin[idx];
                            for (int B = 0; B < NSEC; ++B) {
                                double val = (std::conj(sx[B][idx]) * fx_v +
                                              std::conj(sy[B][idx]) * fy_v +
                                              std::conj(sz[B][idx]) * fz_v).real();
                                d.T_kin_kh[C][A][B][khb] += val;
                                d.T_kin_int[C][A][B] += val;
                                snap_T_kin[C][A][B] += val;
                                snap_sum_B[B][khb] += val;
                            }
                        }
                    }
                }
            }
        }

        // 4. Exact mode-to-mode potential energy transfers:
        //    For every advector C in 0..4 and buoyancy donor P in 0..2, compute
        //    G^{(C,P)} = -(u_C . grad) b_P = -div(u_C b_P) -> dot with b_Q^* / N_b^2
        double snap_T_pe[NSEC][NBSEC][NBSEC] = {{{0}}};
        std::vector<double> snap_sum_Q[NBSEC];
        for (int q = 0; q < NBSEC; ++q) snap_sum_Q[q].assign(max_kh_bin + 1, 0.0);

        if (Nb > 0.0) {
            for (int C = 0; C < NSEC; ++C) {
                const auto& cx = rx[C]; const auto& cy = ry[C]; const auto& cz = rz[C];
                for (int P = 0; P < NBSEC; ++P) {
                    const auto& bp = rb[P];
                    #pragma omp parallel for schedule(static)
                    for (size_t i = 0; i < ntot; ++i) {
                        p0[i] = cx[i] * bp[i];
                        p1[i] = cy[i] * bp[i];
                        p2[i] = cz[i] * bp[i];
                    }
                    fft.forward_pair(p0, p1, h0, h1, cwork);
                    fft.forward_single(p2, h2, cwork);

                    for (int ix = 0; ix < cfg.nx; ++ix) {
                        double kx = kx_arr[ix];
                        for (int iy = 0; iy < cfg.ny; ++iy) {
                            double ky = ky_arr[iy];
                            size_t row = (static_cast<size_t>(ix) * cfg.ny + iy) * cfg.nz;
                            for (int iz = 0; iz < cfg.nz; ++iz) {
                                size_t idx = row + iz;
                                if (!dealias[idx]) continue;
                                double kz = kz_arr[iz];
                                cdouble gb_v = cdouble(0.0, -1.0) * (kx * h0[idx] + ky * h1[idx] + kz * h2[idx]);
                                int khb = kh_bin[idx];
                                for (int Q = 0; Q < NBSEC; ++Q) {
                                    double val = invNb2 * (std::conj(sb[Q][idx]) * gb_v).real();
                                    d.T_pe_kh[C][P][Q][khb] += val;
                                    d.T_pe_int[C][P][Q] += val;
                                    snap_T_pe[C][P][Q] += val;
                                    snap_sum_Q[Q][khb] += val;
                                }
                            }
                        }
                    }
                }
            }
        }

        // 5. Machine-precision verification of EVERY analytical identity on this snapshot!
        //    (Only when no ablation modifies the PDE RHS relative to full Boussinesq)
        if (cfg.ablation == "none") {
            for (int B = 0; B < NSEC; ++B) {
                for (int khb = 0; khb <= max_kh_bin; ++khb) {
                    d.max_err_kin_closure = std::max(d.max_err_kin_closure,
                        std::abs(snap_sum_B[B][khb] - tk_full_kh[B][khb]));
                }
            }
            for (int Q = 0; Q < NBSEC; ++Q) {
                for (int khb = 0; khb <= max_kh_bin; ++khb) {
                    d.max_err_pe_closure = std::max(d.max_err_pe_closure,
                        std::abs(snap_sum_Q[Q][khb] - tp_full_kh[Q][khb]));
                }
            }
        }
        // Detailed antisymmetry T[C][A][B] + T[C][B][A] == 0 ALWAYS holds for every solenoidal field!
        for (int C = 0; C < NSEC; ++C) {
            for (int A = 0; A < NSEC; ++A) {
                for (int B = A; B < NSEC; ++B) {
                    d.max_err_antisym = std::max(d.max_err_antisym,
                        std::abs(snap_T_kin[C][A][B] + snap_T_kin[C][B][A]));
                }
            }
            for (int P = 0; P < NBSEC; ++P) {
                for (int Q = P; Q < NBSEC; ++Q) {
                    d.max_err_antisym = std::max(d.max_err_antisym,
                        std::abs(snap_T_pe[C][P][Q] + snap_T_pe[C][Q][P]));
                }
            }
        }
        // Exact analytical zero-selection-rule theorems:
        // (1) T[C][A][2DW_K] == 0 for ALL C in 0..4 and ALL A in {2DV(0), 3DV(1), VSHF(2)}
        for (int C = 0; C < NSEC; ++C) {
            for (int A : {0, 1, 2}) {
                d.max_err_zero_theorems = std::max(d.max_err_zero_theorems, std::abs(snap_T_kin[C][A][3]));
                d.max_err_zero_theorems = std::max(d.max_err_zero_theorems, std::abs(snap_T_kin[C][3][A]));
            }
        }
        // (2) T[2DV][2DV][X] == 0 for ALL X != 2DV
        for (int X : {1, 2, 3, 4}) {
            d.max_err_zero_theorems = std::max(d.max_err_zero_theorems, std::abs(snap_T_kin[0][0][X]));
            d.max_err_zero_theorems = std::max(d.max_err_zero_theorems, std::abs(snap_T_kin[0][X][0]));
        }
        // (3) T[2DV][VSHF][X] == 0 and T[2DV][X][VSHF] == 0 for ALL X
        for (int X = 0; X < NSEC; ++X) {
            d.max_err_zero_theorems = std::max(d.max_err_zero_theorems, std::abs(snap_T_kin[0][2][X]));
            d.max_err_zero_theorems = std::max(d.max_err_zero_theorems, std::abs(snap_T_kin[0][X][2]));
        }
        // (4) T[C][2DV][VSHF] == 0 for C != 3DW_K(4) (and T[C][VSHF][X] == 0 for C in {2DV,3DV,VSHF}!)
        for (int C : {0, 1, 2}) {
            for (int X = 0; X < NSEC; ++X) {
                d.max_err_zero_theorems = std::max(d.max_err_zero_theorems, std::abs(snap_T_kin[C][2][X]));
                d.max_err_zero_theorems = std::max(d.max_err_zero_theorems, std::abs(snap_T_kin[C][X][2]));
            }
        }
        // (5) T[2DW_K][2DV][X] == 0 for ALL X
        for (int X = 0; X < NSEC; ++X) {
            d.max_err_zero_theorems = std::max(d.max_err_zero_theorems, std::abs(snap_T_kin[3][0][X]));
            d.max_err_zero_theorems = std::max(d.max_err_zero_theorems, std::abs(snap_T_kin[3][X][0]));
        }
        // (6) Buoyancy selection rules for 2DV advector: zero inter-sector PE mixing & zero B_SH advection!
        for (int P = 0; P < NBSEC; ++P) {
            for (int Q = 0; Q < NBSEC; ++Q) {
                if (P != Q || P == 2) {
                    d.max_err_zero_theorems = std::max(d.max_err_zero_theorems, std::abs(snap_T_pe[0][P][Q]));
                }
            }
        }
        // (7) Theorem 2 (Toroidal Lie-Bracket Equipartition & VSHF Poloidal-Orthogonality)
        //     Holds shell-by-shell at EVERY horizontal wavenumber kh!
        //     Note: T_kin_kh accumulates across samples; check on single snapshot via d.n_samples==0 or difference!
        if (d.n_samples == 0) {
            for (int k = 0; k <= max_kh_bin; ++k) {
                // T_{2DV->3DW_K}^{(3DV)}(kh) == T_{3DV->3DW_K}^{(2DV)}(kh)
                d.max_err_thm2_lie = std::max(d.max_err_thm2_lie,
                    std::abs(d.T_kin_kh[1][0][4][k] - d.T_kin_kh[0][1][4][k]));
                // T_{2DV->3DW_K}^{(VSHF)}(kh) == 0 and T_{3DV->3DW_K}^{(VSHF)}(kh) == 0
                d.max_err_thm2_lie = std::max(d.max_err_thm2_lie, std::abs(d.T_kin_kh[2][0][4][k]));
                d.max_err_thm2_lie = std::max(d.max_err_thm2_lie, std::abs(d.T_kin_kh[2][1][4][k]));
                // T_{PE}^{(VSHF)}(kh) == 0 at every kh!
                double tpe_vshf_k = 0.0;
                for (int P = 0; P < NBSEC; ++P)
                    for (int Q = 0; Q < NBSEC; ++Q)
                        tpe_vshf_k += d.T_pe_kh[2][P][Q][k];
                d.max_err_thm2_lie = std::max(d.max_err_thm2_lie, std::abs(tpe_vshf_k));
            }
        }

        d.n_samples++;
    }

    // Initialize small random 3D perturbation across all sectors (to trigger 3D instability immediately)
    void init_random_state(SpectralState& s, double amp = 1e-2) {
        s.resize(ntot);
        std::normal_distribution<double> nd(0.0, 1.0);
        for (int ix = 0; ix < cfg.nx; ++ix) {
            double kx = kx_arr[ix];
            for (int iy = 0; iy < cfg.ny; ++iy) {
                double ky = ky_arr[iy];
                double kh2 = kx * kx + ky * ky;
                for (int iz = 0; iz < cfg.nz; ++iz) {
                    size_t idx = (static_cast<size_t>(ix) * cfg.ny + iy) * cfg.nz + iz;
                    if (!dealias[idx]) continue;
                    double kz = kz_arr[iz];
                    double k2 = kh2 + kz * kz;
                    double kmag = std::sqrt(k2);
                    if (kmag > 0.5 && kmag <= std::max(2.0 * cfg.aspect, 3.0 * cfg.kf)) {
                        double sc = amp / (1.0 + k2 / (cfg.kf * cfg.kf));
                        s.ux[idx] = cdouble(sc * nd(rng), sc * nd(rng));
                        s.uy[idx] = cdouble(sc * nd(rng), sc * nd(rng));
                        s.uz[idx] = cdouble(sc * nd(rng), sc * nd(rng));
                        s.b[idx]  = (cfg.Nb > 0.0) ? cdouble(cfg.Nb * sc * nd(rng), cfg.Nb * sc * nd(rng))
                                                   : cdouble(0.0, 0.0);
                    }
                }
            }
        }
        project_state(s);
    }

    // Write comprehensive JSON summary + CSV scale-by-scale spectra
    void write_outputs(const Diagnostics& d, double avg_eps_inj,
                       const std::vector<double>& avg_f_shell, double wall_sec) const {
        double invN = 1.0 / std::max(1, d.n_samples);
        double S_aspect = cfg.kf / cfg.aspect;
        double Fr = (cfg.Nb > 0.0) ? (std::pow(cfg.eps_f, 1.0 / 3.0) * std::pow(cfg.kf, 2.0 / 3.0) / cfg.Nb) : 1e9;
        double Re_f = std::pow(cfg.eps_f, 1.0 / 3.0) / (cfg.nu * std::pow(cfg.kf, 4.0 / 3.0));
        double Re_H = std::pow(cfg.eps_f, 1.0 / 3.0) / (cfg.nu * std::pow(cfg.aspect, 4.0 / 3.0));

        double E_K = 0.0, E_P = 0.0, eps_nu = 0.0, eps_kap = 0.0;
        for (int m = 0; m < NSEC; ++m) { E_K += d.E_sec[m] * invN; eps_nu += d.eps_nu_sec[m] * invN; }
        for (int p = 0; p < NBSEC; ++p) { E_P += d.E_bsec[p] * invN; eps_kap += d.eps_kap_bsec[p] * invN; }
        double eps_alpha = d.eps_alpha_2dv * invN;
        double C_2dw = d.C_2dw * invN, C_3dw = d.C_3dw * invN;
        double C_tot = C_2dw + C_3dw;
        double E_Wk = (d.E_sec[3] + d.E_sec[4]) * invN;
        double E_Wp = (d.E_bsec[0] + d.E_bsec[1]) * invN;
        double eta = std::pow(cfg.nu * cfg.nu * cfg.nu / std::max(1e-12, eps_nu), 0.25);
        double kmax_h = double((cfg.nx - 1) / 3);
        double kmax_eta = kmax_h * eta;

        // Key global channels feeding 3DW_K (Master Theorem!)
        // T_kin_int[C][A][B]
        double ch_2dv_to_3dw = 0.0, ch_2dv_to_3dv = 0.0, ch_2dv_to_vshf = 0.0;
        double ch_3dv_to_3dw_by_2dv = d.T_kin_int[0][1][4] * invN;
        double ch_3dv_to_3dw_by_R = 0.0;
        double ch_vshf_to_3dw_by_R = 0.0;
        double ch_3dv_to_vshf_by_R = 0.0;
        double ch_3dw_to_2dw_by_3d = 0.0;
        for (int C = 1; C < NSEC; ++C) {
            ch_2dv_to_3dw += d.T_kin_int[C][0][4] * invN;
            ch_2dv_to_3dv += d.T_kin_int[C][0][1] * invN;
            ch_2dv_to_vshf += d.T_kin_int[C][0][2] * invN;
            ch_3dv_to_3dw_by_R += d.T_kin_int[C][1][4] * invN;
            ch_vshf_to_3dw_by_R += d.T_kin_int[C][2][4] * invN;
            ch_3dv_to_vshf_by_R += d.T_kin_int[C][1][2] * invN;
            ch_3dw_to_2dw_by_3d += d.T_kin_int[C][4][3] * invN;
        }
        // Advector breakdown of 2DV -> 3DW_K and 2DV -> 3DV
        double ch_2dv_to_3dw_by_3dv  = d.T_kin_int[1][0][4] * invN;
        double ch_2dv_to_3dw_by_vshf = d.T_kin_int[2][0][4] * invN;
        double ch_2dv_to_3dw_by_3dw  = d.T_kin_int[4][0][4] * invN;
        double ch_2dv_to_3dv_by_3dv  = d.T_kin_int[1][0][1] * invN;
        double ch_2dv_to_3dv_by_vshf = d.T_kin_int[2][0][1] * invN;
        double ch_2dv_to_3dv_by_3dw  = d.T_kin_int[4][0][1] * invN;

        // PE advector peak fluxes (forward evacuation of converted PE!)
        double max_Pi_PE_tot = 0.0, max_Pi_PE_by_2dv = 0.0, max_Pi_PE_by_3dv = 0.0;
        double max_Pi_PE_by_3dw = 0.0, max_Pi_PE_by_vshf = 0.0, max_Pi_PE_by_2dw = 0.0;
        double cum_pe[NSEC] = {0};
        for (int khb = 0; khb <= max_kh_bin; ++khb) {
            double cum_tot = 0.0;
            for (int C = 0; C < NSEC; ++C) {
                double t_c = 0.0;
                for (int P = 0; P < NBSEC; ++P)
                    for (int Q = 0; Q < NBSEC; ++Q)
                        t_c += d.T_pe_kh[C][P][Q][khb] * invN;
                cum_pe[C] -= t_c;
                cum_tot += cum_pe[C];
            }
            if (cum_tot > max_Pi_PE_tot) {
                max_Pi_PE_tot = cum_tot;
                max_Pi_PE_by_2dv = cum_pe[0];
                max_Pi_PE_by_3dv = cum_pe[1];
                max_Pi_PE_by_vshf = cum_pe[2];
                max_Pi_PE_by_2dw = cum_pe[3];
                max_Pi_PE_by_3dw = cum_pe[4];
            }
        }

        // Write JSON summary
        std::ofstream jf(cfg.out_prefix + "_summary.json");
        jf << std::setprecision(10);
        jf << "{\n";
        jf << "  \"config\": {\n";
        jf << "    \"nx\": " << cfg.nx << ", \"ny\": " << cfg.ny << ", \"nz\": " << cfg.nz << ",\n";
        jf << "    \"aspect\": " << cfg.aspect << ", \"kf\": " << cfg.kf << ", \"S\": " << S_aspect << ",\n";
        jf << "    \"Nb\": " << cfg.Nb << ", \"Fr\": " << Fr << ", \"nu\": " << cfg.nu << ", \"kappa\": " << cfg.kappa << ",\n";
        jf << "    \"alpha\": " << cfg.alpha << ", \"k_alpha\": " << cfg.k_alpha << ", \"eps_f\": " << cfg.eps_f << ",\n";
        jf << "    \"Re_f\": " << Re_f << ", \"Re_H\": " << Re_H << ", \"ablation\": \"" << cfg.ablation << "\",\n";
        jf << "    \"tmax\": " << cfg.tmax << ", \"tavg_start\": " << cfg.tavg_start << ", \"n_samples\": " << d.n_samples << ",\n";
        jf << "    \"wall_sec\": " << wall_sec << "\n";
        jf << "  },\n";
        jf << "  \"global\": {\n";
        jf << "    \"eps_inj\": " << avg_eps_inj << ", \"eps_alpha_2dv\": " << eps_alpha << ",\n";
        jf << "    \"eps_nu_tot\": " << eps_nu << ", \"eps_kap_tot\": " << eps_kap << ",\n";
        jf << "    \"eps_nu_2dv\": " << d.eps_nu_sec[0] * invN << ", \"eps_nu_3dv\": " << d.eps_nu_sec[1] * invN << ",\n";
        jf << "    \"eps_nu_vshf\": " << d.eps_nu_sec[2] * invN << ", \"eps_nu_2dw\": " << d.eps_nu_sec[3] * invN << ",\n";
        jf << "    \"eps_nu_3dw\": " << d.eps_nu_sec[4] * invN << ",\n";
        jf << "    \"eps_kap_2dw\": " << d.eps_kap_bsec[0] * invN << ", \"eps_kap_3dw\": " << d.eps_kap_bsec[1] * invN << ",\n";
        jf << "    \"eps_kap_bsh\": " << d.eps_kap_bsec[2] * invN << ",\n";
        jf << "    \"C_tot\": " << C_tot << ", \"C_2dw\": " << C_2dw << ", \"C_3dw\": " << C_3dw << ",\n";
        jf << "    \"C_phase_coherence\": " << (d.C_abs_max > 0 ? C_tot / (d.C_abs_max * invN) : 0.0) << ",\n";
        jf << "    \"E_K\": " << E_K << ", \"E_P\": " << E_P << ", \"E_uz\": " << d.E_uz * invN << ",\n";
        jf << "    \"E_2dv\": " << d.E_sec[0] * invN << ", \"E_3dv\": " << d.E_sec[1] * invN << ",\n";
        jf << "    \"E_vshf\": " << d.E_sec[2] * invN << ", \"E_2dw_k\": " << d.E_sec[3] * invN << ", \"E_3dw_k\": " << d.E_sec[4] * invN << ",\n";
        jf << "    \"E_2dw_p\": " << d.E_bsec[0] * invN << ", \"E_3dw_p\": " << d.E_bsec[1] * invN << ", \"E_bsh\": " << d.E_bsec[2] * invN << ",\n";
        jf << "    \"D_tilde_wave\": " << ((E_Wk + E_Wp > 0) ? (E_Wk - E_Wp) / (E_Wk + E_Wp) : 0.0) << ",\n";
        jf << "    \"kmax_eta\": " << kmax_eta << ",\n";
        jf << "    \"budget_residual\": " << (avg_eps_inj - (eps_alpha + eps_nu + eps_kap)) << ",\n";
        jf << "    \"conversion_residual\": " << (C_tot - eps_kap) << "\n";
        jf << "  },\n";
        jf << "  \"channels\": {\n";
        jf << "    \"T_2dv_to_3dw_by_3d\": " << ch_2dv_to_3dw << ",\n";
        jf << "    \"T_2dv_to_3dw_by_3dv\": " << ch_2dv_to_3dw_by_3dv << ",\n";
        jf << "    \"T_2dv_to_3dw_by_vshf\": " << ch_2dv_to_3dw_by_vshf << ",\n";
        jf << "    \"T_2dv_to_3dw_by_3dw\": " << ch_2dv_to_3dw_by_3dw << ",\n";
        jf << "    \"T_2dv_to_3dv_by_3d\": " << ch_2dv_to_3dv << ",\n";
        jf << "    \"T_2dv_to_3dv_by_3dv\": " << ch_2dv_to_3dv_by_3dv << ",\n";
        jf << "    \"T_2dv_to_3dv_by_vshf\": " << ch_2dv_to_3dv_by_vshf << ",\n";
        jf << "    \"T_2dv_to_3dv_by_3dw\": " << ch_2dv_to_3dv_by_3dw << ",\n";
        jf << "    \"T_2dv_to_vshf_by_3dw\": " << ch_2dv_to_vshf << ",\n";
        jf << "    \"T_3dv_to_3dw_by_2dv\": " << ch_3dv_to_3dw_by_2dv << ",\n";
        jf << "    \"T_3dv_to_3dw_by_R\": " << ch_3dv_to_3dw_by_R << ",\n";
        jf << "    \"T_3dv_to_3dw_by_3dv\": " << d.T_kin_int[1][1][4] * invN << ",\n";
        jf << "    \"T_3dv_to_3dw_by_vshf\": " << d.T_kin_int[2][1][4] * invN << ",\n";
        jf << "    \"T_3dv_to_3dw_by_2dw\": " << d.T_kin_int[3][1][4] * invN << ",\n";
        jf << "    \"T_3dv_to_3dw_by_3dw\": " << d.T_kin_int[4][1][4] * invN << ",\n";
        jf << "    \"T_vshf_to_3dw_by_R\": " << ch_vshf_to_3dw_by_R << ",\n";
        jf << "    \"T_3dv_to_vshf_by_R\": " << ch_3dv_to_vshf_by_R << ",\n";
        jf << "    \"T_3dw_to_2dw_by_3d\": " << ch_3dw_to_2dw_by_3d << ",\n";
        jf << "    \"master_wave_feed_sum\": " << (ch_2dv_to_3dw + ch_3dv_to_3dw_by_2dv + ch_3dv_to_3dw_by_R + ch_vshf_to_3dw_by_R) << ",\n";
        jf << "    \"master_wave_sink_sum\": " << (C_tot + (d.eps_nu_sec[3] + d.eps_nu_sec[4]) * invN) << ",\n";
        jf << "    \"peak_Pi_PE_tot\": " << max_Pi_PE_tot << ",\n";
        jf << "    \"peak_Pi_PE_by_2dv\": " << max_Pi_PE_by_2dv << ",\n";
        jf << "    \"peak_Pi_PE_by_3dv\": " << max_Pi_PE_by_3dv << ",\n";
        jf << "    \"peak_Pi_PE_by_3dw\": " << max_Pi_PE_by_3dw << ",\n";
        jf << "    \"peak_Pi_PE_by_vshf\": " << max_Pi_PE_by_vshf << ",\n";
        jf << "    \"peak_Pi_PE_by_2dw\": " << max_Pi_PE_by_2dw << "\n";
        jf << "  },\n";
        jf << "  \"exact_checks\": {\n";
        jf << "    \"max_err_kin_closure\": " << d.max_err_kin_closure << ",\n";
        jf << "    \"max_err_pe_closure\": " << d.max_err_pe_closure << ",\n";
        jf << "    \"max_err_antisym\": " << d.max_err_antisym << ",\n";
        jf << "    \"max_err_zero_theorems\": " << d.max_err_zero_theorems << ",\n";
        jf << "    \"max_err_thm2_lie\": " << d.max_err_thm2_lie << "\n";
        jf << "  }\n";
        jf << "}\n";
        jf.close();

        // Write scale-by-scale horizontal wavenumber CSV (complete KE & PE budgets!)
        std::ofstream cf(cfg.out_prefix + "_kh_spectra.csv");
        cf << std::setprecision(10);
        cf << "kh,E_2dv,E_3dv,E_vshf,E_2dw_k,E_3dw_k,E_2dw_p,E_3dw_p,E_bsh,"
           << "F_2dv,Dalpha_2dv,Dnu_2dv,Dnu_3dv,Dnu_wk,Dkap_pe,"
           << "C_2dw,C_3dw,C_tot,"
           << "T_2dv_self,T_3dv_to_2dv,T_3dw_to_2dv,T_vshf_to_2dv,"
           << "T_2dv_to_3dv,T_3dv_self_by_2dv,T_3dv_self_by_R,T_3dw_to_3dv_by_2dv,T_3dw_to_3dv_by_R,"
           << "T_2dv_to_3dw,T_3dv_to_3dw_by_2dv,T_3dv_to_3dw_by_R,T_vshf_to_3dw_by_R,"
           << "T_wk_self_by_2dv,T_wk_self_by_R,"
           << "T_pe_by_2dv,T_pe_by_3dv,T_pe_by_3dw,T_pe_by_vshf,T_pe_by_2dw,"
           << "Pi_2dv_self,Pi_2dv_tot,Pi_K_tot,Pi_wk_by_2dv,Pi_wk_by_R,"
           << "Pi_pe_tot,Pi_pe_by_2dv,Pi_pe_by_3dv,Pi_pe_by_3dw,Pi_pe_by_vshf,Pi_pe_by_2dw\n";

        double pi_2dv_self = 0.0, pi_2dv_tot = 0.0, pi_k_tot = 0.0;
        double pi_wk_2dv = 0.0, pi_wk_R = 0.0;
        double pi_pe_tot = 0.0, pi_pe_2dv = 0.0, pi_pe_3dv = 0.0, pi_pe_3dw = 0.0, pi_pe_vshf = 0.0, pi_pe_2dw = 0.0;

        for (int k = 0; k <= max_kh_bin; ++k) {
            double t_2dv_self = d.T_kin_kh[0][0][0][k] * invN;
            double t_3dv_to_2dv = 0.0, t_3dw_to_2dv = 0.0, t_vshf_to_2dv = 0.0;
            double t_2dv_to_3dv = 0.0, t_3dv_self_R = 0.0, t_3dw_to_3dv_R = 0.0;
            double t_2dv_to_3dw = 0.0, t_3dv_to_3dw_R = 0.0, t_vshf_to_3dw_R = 0.0;
            double t_wk_self_2dv = (d.T_kin_kh[0][3][3][k] + d.T_kin_kh[0][4][4][k]) * invN;
            double t_wk_self_R = 0.0;
            double t_k_tot = 0.0;

            for (int C = 1; C < NSEC; ++C) {
                t_3dv_to_2dv   += d.T_kin_kh[C][1][0][k] * invN;
                t_3dw_to_2dv   += d.T_kin_kh[C][4][0][k] * invN;
                t_vshf_to_2dv  += d.T_kin_kh[C][2][0][k] * invN;
                t_2dv_to_3dv   += d.T_kin_kh[C][0][1][k] * invN;
                t_3dv_self_R   += d.T_kin_kh[C][1][1][k] * invN;
                t_3dw_to_3dv_R += d.T_kin_kh[C][4][1][k] * invN;
                t_2dv_to_3dw   += d.T_kin_kh[C][0][4][k] * invN;
                t_3dv_to_3dw_R += d.T_kin_kh[C][1][4][k] * invN;
                t_vshf_to_3dw_R+= d.T_kin_kh[C][2][4][k] * invN;
                t_wk_self_R    += (d.T_kin_kh[C][3][3][k] + d.T_kin_kh[C][4][4][k] +
                                   d.T_kin_kh[C][3][4][k] + d.T_kin_kh[C][4][3][k]) * invN;
            }
            for (int C = 0; C < NSEC; ++C)
                for (int A = 0; A < NSEC; ++A)
                    for (int B = 0; B < NSEC; ++B)
                        t_k_tot += d.T_kin_kh[C][A][B][k] * invN;

            double t_3dv_self_2dv = d.T_kin_kh[0][1][1][k] * invN;
            double t_3dw_to_3dv_2dv = d.T_kin_kh[0][4][1][k] * invN;
            double t_3dv_to_3dw_2dv = d.T_kin_kh[0][1][4][k] * invN;

            double t_pe_c[NSEC] = {0};
            for (int C = 0; C < NSEC; ++C)
                for (int P = 0; P < NBSEC; ++P)
                    for (int Q = 0; Q < NBSEC; ++Q)
                        t_pe_c[C] += d.T_pe_kh[C][P][Q][k] * invN;
            double t_pe_tot = t_pe_c[0] + t_pe_c[1] + t_pe_c[2] + t_pe_c[3] + t_pe_c[4];

            pi_2dv_self -= t_2dv_self;
            pi_2dv_tot  -= (t_2dv_self + t_3dv_to_2dv + t_3dw_to_2dv + t_vshf_to_2dv);
            pi_k_tot    -= t_k_tot;
            pi_wk_2dv   -= t_wk_self_2dv;
            pi_wk_R     -= t_wk_self_R;
            pi_pe_tot   -= t_pe_tot;
            pi_pe_2dv   -= t_pe_c[0];
            pi_pe_3dv   -= t_pe_c[1];
            pi_pe_vshf  -= t_pe_c[2];
            pi_pe_2dw   -= t_pe_c[3];
            pi_pe_3dw   -= t_pe_c[4];

            double c2 = d.C2dw_kh[k] * invN, c3 = d.C3dw_kh[k] * invN;
            double dnu_wk = (d.Dnu_kh[3][k] + d.Dnu_kh[4][k]) * invN;
            double dkap_pe = (d.Dkap_kh[0][k] + d.Dkap_kh[1][k] + d.Dkap_kh[2][k]) * invN;

            cf << k << ","
               << d.E_kh[0][k]*invN << "," << d.E_kh[1][k]*invN << "," << d.E_kh[2][k]*invN << ","
               << d.E_kh[3][k]*invN << "," << d.E_kh[4][k]*invN << ","
               << d.Eb_kh[0][k]*invN << "," << d.Eb_kh[1][k]*invN << "," << d.Eb_kh[2][k]*invN << ","
               << avg_f_shell[k] << "," << d.Dalpha_2dv_kh[k]*invN << ","
               << d.Dnu_kh[0][k]*invN << "," << d.Dnu_kh[1][k]*invN << "," << dnu_wk << "," << dkap_pe << ","
               << c2 << "," << c3 << "," << (c2 + c3) << ","
               << t_2dv_self << "," << t_3dv_to_2dv << "," << t_3dw_to_2dv << "," << t_vshf_to_2dv << ","
               << t_2dv_to_3dv << "," << t_3dv_self_2dv << "," << t_3dv_self_R << ","
               << t_3dw_to_3dv_2dv << "," << t_3dw_to_3dv_R << ","
               << t_2dv_to_3dw << "," << t_3dv_to_3dw_2dv << "," << t_3dv_to_3dw_R << "," << t_vshf_to_3dw_R << ","
               << t_wk_self_2dv << "," << t_wk_self_R << ","
               << t_pe_c[0] << "," << t_pe_c[1] << "," << t_pe_c[4] << "," << t_pe_c[2] << "," << t_pe_c[3] << ","
               << pi_2dv_self << "," << pi_2dv_tot << "," << pi_k_tot << "," << pi_wk_2dv << "," << pi_wk_R << ","
               << pi_pe_tot << "," << pi_pe_2dv << "," << pi_pe_3dv << "," << pi_pe_3dw << "," << pi_pe_vshf << "," << pi_pe_2dw << "\n";
        }
        cf.close();

        // Also write isotropic & kz CSV
        std::ofstream isof(cfg.out_prefix + "_iso_kz.csv");
        isof << std::setprecision(10);
        isof << "k_iso,EK_iso,EP_iso,TK_iso,TP_iso,C_iso,Pi_K_iso,Pi_P_iso\n";
        double pik = 0.0, pip = 0.0;
        for (int k = 0; k <= max_k_bin; ++k) {
            double tk = d.TK_iso[k] * invN, tp = d.TP_iso[k] * invN;
            pik -= tk; pip -= tp;
            isof << k << "," << d.EK_iso[k]*invN << "," << d.EP_iso[k]*invN << ","
                 << tk << "," << tp << "," << d.C_iso[k]*invN << "," << pik << "," << pip << "\n";
        }
        isof.close();

        std::ofstream kzf(cfg.out_prefix + "_kz.csv");
        kzf << std::setprecision(10);
        kzf << "nz_mode,kz_phys,EK_kz,EP_kz,C_kz\n";
        for (int m = 0; m <= max_kz_bin; ++m) {
            kzf << m << "," << m * cfg.aspect << ","
                << d.EK_kz[m]*invN << "," << d.EP_kz[m]*invN << "," << d.C_kz[m]*invN << "\n";
        }
        kzf.close();
    }
};

// ---------------------------------------------------------------------------
// Command-line parser & main driver
// ---------------------------------------------------------------------------
Config parse_args(int argc, char** argv) {
    Config c;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next_d = [&]() { return std::stod(argv[++i]); };
        auto next_i = [&]() { return std::stoi(argv[++i]); };
        auto next_s = [&]() { return std::string(argv[++i]); };
        if (a == "--nx") c.nx = next_i();
        else if (a == "--ny") c.ny = next_i();
        else if (a == "--nz") c.nz = next_i();
        else if (a == "--aspect") c.aspect = next_d();
        else if (a == "--kf") c.kf = next_d();
        else if (a == "--dkf") c.dkf = next_d();
        else if (a == "--eps") c.eps_f = next_d();
        else if (a == "--Nb") c.Nb = next_d();
        else if (a == "--nu") { c.nu = next_d(); c.kappa = c.nu; }
        else if (a == "--kappa") c.kappa = next_d();
        else if (a == "--hyper_p") c.hyper_p = next_i();
        else if (a == "--alpha") c.alpha = next_d();
        else if (a == "--kalpha") c.k_alpha = next_d();
        else if (a == "--dt") c.dt = next_d();
        else if (a == "--cfl") c.cfl = next_d();
        else if (a == "--tmax") c.tmax = next_d();
        else if (a == "--tavg") c.tavg_start = next_d();
        else if (a == "--diag_dt") c.diag_dt = next_d();
        else if (a == "--seed") c.seed = std::stoull(next_s());
        else if (a == "--ablation") c.ablation = next_s();
        else if (a == "--stepper") c.stepper = next_s();
        else if (a == "--out") c.out_prefix = next_s();
        else if (a == "--unit_test") c.unit_test_only = true;
        else {
            std::cerr << "Unknown arg: " << a << "\n";
            std::exit(1);
        }
    }
    return c;
}

int main(int argc, char** argv) {
#if defined(__x86_64__) || defined(_M_X64)
    // Flush subnormals (< 2.2e-308) to zero to avoid ~150-cycle x86 microcode stalls
    // on exponentially damped high-k modes (zero effect on numbers >= 1e-300).
    _MM_SET_FLUSH_ZERO_MODE(_MM_FLUSH_ZERO_ON);
    _MM_SET_DENORMALS_ZERO_MODE(_MM_DENORMALS_ZERO_ON);
#endif
    Config cfg = parse_args(argc, argv);
    Solver solver;
    solver.init(cfg);

    SpectralState state;
    solver.init_random_state(state, cfg.unit_test_only ? 0.1 : 0.05);

    if (cfg.unit_test_only) {
        // Test 1: Machine-precision conservation, antisymmetry, closure, and all zero-selection theorems!
        Solver::Diagnostics d;
        d.init(solver.max_kh_bin, solver.max_k_bin, solver.max_kz_bin);
        solver.accumulate_diagnostics(state, d);
        std::cout << std::scientific << std::setprecision(3);
        std::cout << "[UNIT TEST 1: Exact Algebra & Selection Rules on Random Solenoidal Boussinesq Field]\n";
        std::cout << "  max_err_kin_closure   = " << d.max_err_kin_closure << "\n";
        std::cout << "  max_err_pe_closure    = " << d.max_err_pe_closure << "\n";
        std::cout << "  max_err_antisym       = " << d.max_err_antisym << "\n";
        std::cout << "  max_err_zero_theorems = " << d.max_err_zero_theorems << "\n";
        std::cout << "  max_err_thm2_lie_kh   = " << d.max_err_thm2_lie << "\n";

        // Test 2: Exact inviscid energy conservation of IFRK4 over 50 steps!
        Config inv_cfg = cfg;
        inv_cfg.nu = 0.0; inv_cfg.kappa = 0.0; inv_cfg.alpha = 0.0; inv_cfg.eps_f = 0.0;
        Solver inv_solver;
        inv_solver.init(inv_cfg);
        SpectralState s2 = state;
        auto calc_E = [&](const SpectralState& st) {
            double ek = 0.0, ep = 0.0;
            double invNb2 = (inv_cfg.Nb > 0.0) ? 1.0 / (inv_cfg.Nb * inv_cfg.Nb) : 0.0;
            for (size_t i = 0; i < inv_solver.ntot; ++i) {
                if (!inv_solver.dealias[i]) continue;
                ek += 0.5 * (std::norm(st.ux[i]) + std::norm(st.uy[i]) + std::norm(st.uz[i]));
                ep += 0.5 * invNb2 * std::norm(st.b[i]);
            }
            return ek + ep;
        };
        double E0 = calc_E(s2);
        for (int step = 0; step < 50; ++step) {
            inv_solver.step_ifrk4(s2, 5e-4);
        }
        double E1 = calc_E(s2);
        double rel_dE = std::abs(E1 - E0) / std::max(1e-12, E0);
        std::cout << "[UNIT TEST 2: Inviscid Unforced IFRK4 Energy Conservation (50 steps, Nb=" << inv_cfg.Nb << ")]\n";
        std::cout << "  E0 = " << E0 << ", E1 = " << E1 << ", |dE|/E0 = " << rel_dE << "\n";

        bool ok = (d.max_err_kin_closure < 1e-12 &&
                   d.max_err_pe_closure < 1e-12 &&
                   d.max_err_antisym < 1e-12 &&
                   d.max_err_zero_theorems < 1e-12 &&
                   d.max_err_thm2_lie < 1e-12 &&
                   rel_dE < 1e-10);
        std::cout << (ok ? "UNIT_TESTS_PASSED\n" : "UNIT_TESTS_FAILED\n");
        return ok ? 0 : 1;
    }

    auto t0_clk = std::chrono::steady_clock::now();

    Solver::Diagnostics diag;
    diag.init(solver.max_kh_bin, solver.max_k_bin, solver.max_kz_bin);

    double t = 0.0;
    double next_diag = cfg.tavg_start;
    double dt = cfg.dt;
    double sum_eps_inj = 0.0;
    double sum_t_inj = 0.0;
    std::vector<double> sum_f_shell(solver.max_kh_bin + 1, 0.0);
    std::vector<double> step_f_shell(solver.max_kh_bin + 1, 0.0);

    std::ofstream tsf(cfg.out_prefix + "_timeseries.csv");
    tsf << std::setprecision(8);
    tsf << "t,E_2dv,E_3dv,E_vshf,E_2dw_k,E_3dw_k,E_P,eps_alpha,eps_nu,eps_kap,C_tot\n";

    int step = 0;
    double next_ts = 0.0;
    while (t < cfg.tmax - 1e-12) {
        double dt_use = std::min(dt, cfg.tmax - t);
        bool in_avg = (t >= cfg.tavg_start);
        if (in_avg) std::fill(step_f_shell.begin(), step_f_shell.end(), 0.0);

        auto [cfl_rate, eps_real] = (cfg.stepper == "rk4")
            ? solver.step_ifrk4(state, dt_use, in_avg ? &step_f_shell : nullptr)
            : solver.step_ifrk2(state, dt_use, in_avg ? &step_f_shell : nullptr);
        t += dt_use;
        step++;

        if (in_avg) {
            sum_eps_inj += eps_real * dt_use;
            sum_t_inj += dt_use;
            for (int k = 0; k <= solver.max_kh_bin; ++k) sum_f_shell[k] += step_f_shell[k] * dt_use;
        }

        // Adaptive CFL step control (bounded above by cfg.dt and wave accuracy 0.35/Nb if Nb>0)
        double dt_max = cfg.dt;
        if (cfg.Nb > 0.0) dt_max = std::min(dt_max, 0.4 / cfg.Nb);
        if (cfl_rate > 1e-9) {
            double dt_cfl = cfg.cfl / cfl_rate;
            dt = std::min(dt_max, std::max(1e-5, dt_cfl));
        } else {
            dt = dt_max;
        }

        // Periodic lightweight time-series log
        if (t >= next_ts - 1e-12) {
            double e_sec[NSEC] = {0}, ep = 0.0, ea = 0.0, enu = 0.0, ekap = 0.0, conv = 0.0;
            double invNb2 = (cfg.Nb > 0.0) ? 1.0 / (cfg.Nb * cfg.Nb) : 0.0;
            for (int ix = 0; ix < cfg.nx; ++ix) {
                double kx = solver.kx_arr[ix];
                for (int iy = 0; iy < cfg.ny; ++iy) {
                    double ky = solver.ky_arr[iy];
                    double kh2 = kx * kx + ky * ky;
                    double kh = std::sqrt(kh2);
                    size_t row = (static_cast<size_t>(ix) * cfg.ny + iy) * cfg.nz;
                    for (int iz = 0; iz < cfg.nz; ++iz) {
                        size_t idx = row + iz;
                        if (!solver.dealias[idx]) continue;
                        double kz = solver.kz_arr[iz];
                        double k2 = kh2 + kz * kz;
                        double k2p = (cfg.hyper_p == 1) ? k2 : std::pow(k2, cfg.hyper_p);
                        cdouble ux = state.ux[idx], uy = state.uy[idx], uz = state.uz[idx], bv = state.b[idx];
                        double ep_m = 0.5 * invNb2 * std::norm(bv);
                        ep += ep_m;
                        ekap += 2.0 * cfg.kappa * k2p * ep_m;
                        conv += -(std::conj(uz) * bv).real();
                        if (kh == 0.0) {
                            double es = 0.5 * (std::norm(ux) + std::norm(uy));
                            e_sec[2] += es; enu += 2.0 * cfg.nu * k2p * es;
                        } else {
                            double e1x = -ky / kh, e1y = kx / kh;
                            cdouble ut = e1x * ux + e1y * uy;
                            double ev = 0.5 * std::norm(ut);
                            double ew = 0.5 * (std::norm(ux) + std::norm(uy) + std::norm(uz)) - ev;
                            if (iz == 0) {
                                e_sec[0] += ev; e_sec[3] += ew;
                                if (kh <= cfg.k_alpha) ea += 2.0 * cfg.alpha * ev;
                            } else {
                                e_sec[1] += ev; e_sec[4] += ew;
                            }
                            enu += 2.0 * cfg.nu * k2p * (ev + ew);
                        }
                    }
                }
            }
            tsf << t << "," << e_sec[0] << "," << e_sec[1] << "," << e_sec[2] << ","
                << e_sec[3] << "," << e_sec[4] << "," << ep << ","
                << ea << "," << enu << "," << ekap << "," << conv << "\n" << std::flush;
            next_ts += 0.5;
        }

        // Full 8-sector triad transfer diagnostic in steady-state window
        if (t >= next_diag - 1e-12 && t >= cfg.tavg_start - 1e-12) {
            solver.accumulate_diagnostics(state, diag);
            next_diag += cfg.diag_dt;
            if (diag.n_samples % 3 == 0) {
                double w_now = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0_clk).count();
                double avg_ei = (sum_t_inj > 0.0) ? (sum_eps_inj / sum_t_inj) : cfg.eps_f;
                std::vector<double> avg_fs(solver.max_kh_bin + 1, 0.0);
                if (sum_t_inj > 0.0)
                    for (int k = 0; k <= solver.max_kh_bin; ++k) avg_fs[k] = sum_f_shell[k] / sum_t_inj;
                solver.write_outputs(diag, avg_ei, avg_fs, w_now);
            }
        }
    }
    tsf.close();

    double wall_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0_clk).count();

    double avg_eps_inj = (sum_t_inj > 0.0) ? (sum_eps_inj / sum_t_inj) : cfg.eps_f;
    std::vector<double> avg_f_shell(solver.max_kh_bin + 1, 0.0);
    if (sum_t_inj > 0.0) {
        for (int k = 0; k <= solver.max_kh_bin; ++k) avg_f_shell[k] = sum_f_shell[k] / sum_t_inj;
    }

    solver.write_outputs(diag, avg_eps_inj, avg_f_shell, wall_sec);

    double invN = 1.0 / std::max(1, diag.n_samples);
    double eps_nu = 0.0, eps_kap = 0.0;
    for (int m = 0; m < NSEC; ++m) eps_nu += diag.eps_nu_sec[m] * invN;
    for (int p = 0; p < NBSEC; ++p) eps_kap += diag.eps_kap_bsec[p] * invN;
    std::cout << std::fixed << std::setprecision(4);
    std::cout << "DONE " << cfg.out_prefix
              << " steps=" << step << " samples=" << diag.n_samples
              << " wall=" << wall_sec << "s"
              << " eps_inj=" << avg_eps_inj
              << " eps_alpha=" << diag.eps_alpha_2dv * invN
              << " eps_nu=" << eps_nu
              << " eps_kap=" << eps_kap
              << " C=" << (diag.C_2dw + diag.C_3dw) * invN
              << " err_chk=" << std::scientific << std::setprecision(2)
              << std::max({diag.max_err_kin_closure, diag.max_err_pe_closure,
                           diag.max_err_antisym, diag.max_err_zero_theorems})
              << "\n";
    return 0;
}
