// sqg_engine.cpp
// High-performance self-contained C++17 + OpenMP dealiased 2D pseudospectral SQG solver
// with AVX-512-friendly SoA 2D FFT, exact C^2 periodic cubic B-spline Lagrangian triplet tracking,
// Benettin Eulerian/Lagrangian Lyapunov exponents, and shared-forcing twin predictability.
//
// Governing equation on T^2 = [0, 2*pi)^2:
//   d_t theta + u . grad theta = nu Laplacian theta + F(x, t)
//   u = -grad^perp (-Laplacian)^(-1/2) theta,  grad^perp = (-d_y, d_x)
//   Fourier space: u_hat(k) = -i (k^perp / |k|) theta_hat(k), k^perp = (-k_y, k_x)
//   Forcing + low-mode damping (Valade, Bec & Thalabard, JFM 2025):
//     F_hat(k) = sigma_k eta_hat(k) - alpha theta_hat(k) 1_{|k| <= k_f}
//
// Compile: g++ -O3 -march=native -fopenmp -std=c++17 sqg_engine.cpp -o sqg_engine -lm

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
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

static constexpr double PI = 3.141592653589793238462643383279502884;
static constexpr double TWO_PI = 2.0 * PI;

struct Cplx {
    double r, i;
    inline Cplx() : r(0.0), i(0.0) {}
    inline Cplx(double re, double im) : r(re), i(im) {}
    inline Cplx operator+(const Cplx& o) const { return {r + o.r, i + o.i}; }
    inline Cplx operator-(const Cplx& o) const { return {r - o.r, i - o.i}; }
    inline Cplx operator*(double s) const { return {r * s, i * s}; }
    inline Cplx conj() const { return {r, -i}; }
    inline double norm2() const { return r * r + i * i; }
};

// ============================================================================
// L1-Cache-Resident SoA 2D Radix-2 FFT (zero cache-set aliasing, SIMD-ready)
// ============================================================================
struct FFT2D {
    int N;
    int logN;
    int padN; // padded row stride to avoid power-of-2 L1/L2 set aliasing
    std::vector<int> bitrev;
    std::vector<double> tw_r, tw_i_fwd, tw_i_inv;
    mutable std::vector<double> tr, ti; // padded N x padN transpose workspace

    explicit FFT2D(int n) : N(n), padN(n + 8) {
        logN = 0;
        while ((1 << logN) < N) ++logN;
        if ((1 << logN) != N) {
            std::cerr << "FFT2D requires power-of-2 N, got " << N << "\n";
            std::exit(1);
        }
        bitrev.resize(N);
        for (int i = 0; i < N; ++i) {
            int rev = 0, x = i;
            for (int b = 0; b < logN; ++b) {
                rev = (rev << 1) | (x & 1);
                x >>= 1;
            }
            bitrev[i] = rev;
        }
        tw_r.resize(N);
        tw_i_fwd.resize(N);
        tw_i_inv.resize(N);
        for (int half = 1; half < N; half <<= 1) {
            double ang = -PI / static_cast<double>(half);
            for (int j = 0; j < half; ++j) {
                double a = ang * j;
                tw_r[half + j] = std::cos(a);
                tw_i_fwd[half + j] = std::sin(a);
                tw_i_inv[half + j] = -std::sin(a);
            }
        }
        tr.resize(static_cast<size_t>(N) * padN);
        ti.resize(static_cast<size_t>(N) * padN);
    }

    // L1-cache-resident 1D SoA FFT on contiguous arrays rr[0..N), ii[0..N)
    inline void fft1d_soa(double* __restrict__ rr, double* __restrict__ ii, bool inverse) const {
        const double* __restrict__ twr = tw_r.data();
        const double* __restrict__ twi = inverse ? tw_i_inv.data() : tw_i_fwd.data();
        // Stage half = 1 (twiddle = 1)
        for (int i = 0; i < N; i += 2) {
            double ur = rr[i], ui = ii[i], vr = rr[i + 1], vi = ii[i + 1];
            rr[i] = ur + vr; ii[i] = ui + vi;
            rr[i + 1] = ur - vr; ii[i + 1] = ui - vi;
        }
        // Stage half = 2 (twiddles: 1, +-i)
        const double sgn = inverse ? 1.0 : -1.0;
        for (int i = 0; i < N; i += 4) {
            double u0r = rr[i], u0i = ii[i], v0r = rr[i + 2], v0i = ii[i + 2];
            rr[i] = u0r + v0r; ii[i] = u0i + v0i;
            rr[i + 2] = u0r - v0r; ii[i + 2] = u0i - v0i;
            double u1r = rr[i + 1], u1i = ii[i + 1];
            double t1r = rr[i + 3], t1i = ii[i + 3];
            double v1r = -sgn * t1i, v1i = sgn * t1r;
            rr[i + 1] = u1r + v1r; ii[i + 1] = u1i + v1i;
            rr[i + 3] = u1r - v1r; ii[i + 3] = u1i - v1i;
        }
        // Remaining stages half = 4, 8, ..., N/2 (unit-stride SIMD!)
        for (int half = 4; half < N; half <<= 1) {
            int step = half << 1;
            const double* __restrict__ wr = twr + half;
            const double* __restrict__ wi = twi + half;
            for (int i = 0; i < N; i += step) {
                double* __restrict__ r1 = rr + i;
                double* __restrict__ i1 = ii + i;
                double* __restrict__ r2 = r1 + half;
                double* __restrict__ i2 = i1 + half;
                #pragma omp simd
                for (int j = 0; j < half; ++j) {
                    double ur = r1[j], ui = i1[j];
                    double xr = r2[j], xi = i2[j];
                    double vr = xr * wr[j] - xi * wi[j];
                    double vi = xr * wi[j] + xi * wr[j];
                    r1[j] = ur + vr; i1[j] = ui + vi;
                    r2[j] = ur - vr; i2[j] = ui - vi;
                }
            }
        }
    }

    // Forward: hat = (1/N^2) sum f exp(-i k.x); Inverse: f = sum hat exp(+i k.x)
    void execute(std::vector<Cplx>& data, bool inverse) const {
        constexpr int B = 32;
        double* TR = tr.data();
        double* TI = ti.data();
        const int* br = bitrev.data();

        // 1. Row-wise L1-resident FFTs directly from AoS data -> bit-reversed into L1 buffer -> transposed?
        // First unpack + bitrev + FFT each row into data (in-place via thread-local L1 buffer)
        #pragma omp parallel if(omp_get_max_threads() > 1 && N >= 256)
        {
            std::vector<double> rr(N), ii(N);
            #pragma omp for schedule(static)
            for (int y = 0; y < N; ++y) {
                const Cplx* src = &data[y * N];
                for (int x = 0; x < N; ++x) {
                    int j = br[x];
                    rr[x] = src[j].r;
                    ii[x] = src[j].i;
                }
                fft1d_soa(rr.data(), ii.data(), inverse);
                // Store back into row y of data
                Cplx* dst = &data[y * N];
                for (int x = 0; x < N; ++x) dst[x] = {rr[x], ii[x]};
            }
        }

        // 2. Blocked transpose data -> padded SoA TR, TI
        #pragma omp parallel for collapse(2) schedule(static) if(omp_get_max_threads() > 1 && N >= 256)
        for (int y0 = 0; y0 < N; y0 += B) {
            for (int x0 = 0; x0 < N; x0 += B) {
                int ymax = std::min(y0 + B, N);
                int xmax = std::min(x0 + B, N);
                for (int y = y0; y < ymax; ++y) {
                    const Cplx* row = &data[y * N];
                    for (int x = x0; x < xmax; ++x) {
                        TR[static_cast<size_t>(x) * padN + y] = row[x].r;
                        TI[static_cast<size_t>(x) * padN + y] = row[x].i;
                    }
                }
            }
        }

        // 3. Column-wise (now contiguous rows of TR, TI) L1-resident FFTs
        #pragma omp parallel if(omp_get_max_threads() > 1 && N >= 256)
        {
            std::vector<double> rr(N), ii(N);
            #pragma omp for schedule(static)
            for (int x = 0; x < N; ++x) {
                const double* sr = &TR[static_cast<size_t>(x) * padN];
                const double* si = &TI[static_cast<size_t>(x) * padN];
                for (int y = 0; y < N; ++y) {
                    int j = br[y];
                    rr[y] = sr[j];
                    ii[y] = si[j];
                }
                fft1d_soa(rr.data(), ii.data(), inverse);
                double* dr = &TR[static_cast<size_t>(x) * padN];
                double* di = &TI[static_cast<size_t>(x) * padN];
                std::memcpy(dr, rr.data(), sizeof(double) * N);
                std::memcpy(di, ii.data(), sizeof(double) * N);
            }
        }

        // 4. Blocked transpose back into AoS data with scaling
        double scale = inverse ? 1.0 : (1.0 / (static_cast<double>(N) * N));
        #pragma omp parallel for collapse(2) schedule(static) if(omp_get_max_threads() > 1 && N >= 256)
        for (int y0 = 0; y0 < N; y0 += B) {
            for (int x0 = 0; x0 < N; x0 += B) {
                int ymax = std::min(y0 + B, N);
                int xmax = std::min(x0 + B, N);
                for (int y = y0; y < ymax; ++y) {
                    Cplx* row = &data[y * N];
                    for (int x = x0; x < xmax; ++x) {
                        size_t idx = static_cast<size_t>(x) * padN + y;
                        row[x] = {TR[idx] * scale, TI[idx] * scale};
                    }
                }
            }
        }
    }
};

// ============================================================================
// Exact C^2 Periodic Cubic B-Spline Prefilter & Evaluator
// ============================================================================
struct PeriodicCubicSpline2D {
    int N;
    double dx, inv_dx;
    std::vector<double> cprime, inv_denom, q_vec;
    double sm_denom;

    explicit PeriodicCubicSpline2D(int n) : N(n), dx(TWO_PI / n), inv_dx(n / TWO_PI) {
        const double a = 1.0 / 6.0, b = 2.0 / 3.0, c = 1.0 / 6.0;
        const double gamma = -b;
        std::vector<double> diag(N, b);
        diag[0] = b - gamma;
        diag[N - 1] = b - (a * c) / gamma;

        cprime.resize(N);
        inv_denom.resize(N);
        inv_denom[0] = 1.0 / diag[0];
        cprime[0] = c * inv_denom[0];
        for (int i = 1; i < N; ++i) {
            double d = diag[i] - a * cprime[i - 1];
            inv_denom[i] = 1.0 / d;
            cprime[i] = (i < N - 1) ? (c * inv_denom[i]) : 0.0;
        }
        q_vec.assign(N, 0.0);
        q_vec[0] = gamma;
        q_vec[N - 1] = c;
        solve_tridiag(q_vec.data());
        sm_denom = 1.0 + q_vec[0] + (a / gamma) * q_vec[N - 1];
    }

    inline void solve_tridiag(double* x) const {
        const double a = 1.0 / 6.0;
        x[0] *= inv_denom[0];
        for (int i = 1; i < N; ++i) x[i] = (x[i] - a * x[i - 1]) * inv_denom[i];
        for (int i = N - 2; i >= 0; --i) x[i] -= cprime[i] * x[i + 1];
    }

    inline void solve_1d(double* x) const {
        const double v_last = -0.25;
        solve_tridiag(x);
        double fact = (x[0] + v_last * x[N - 1]) / sm_denom;
        for (int i = 0; i < N; ++i) x[i] -= fact * q_vec[i];
    }

    void prefilter_complex(const std::vector<Cplx>& uv_phys,
                           std::vector<double>& cx, std::vector<double>& cy) const {
        cx.resize(N * N);
        cy.resize(N * N);
        #pragma omp parallel for schedule(static) if(omp_get_max_threads() > 1)
        for (int y = 0; y < N; ++y) {
            double* rx = &cx[y * N];
            double* ry = &cy[y * N];
            const Cplx* src = &uv_phys[y * N];
            for (int x = 0; x < N; ++x) { rx[x] = src[x].r; ry[x] = src[x].i; }
            solve_1d(rx);
            solve_1d(ry);
        }
        #pragma omp parallel if(omp_get_max_threads() > 1)
        {
            std::vector<double> colx(N), coly(N);
            #pragma omp for schedule(static)
            for (int x = 0; x < N; ++x) {
                for (int y = 0; y < N; ++y) { colx[y] = cx[y * N + x]; coly[y] = cy[y * N + x]; }
                solve_1d(colx.data());
                solve_1d(coly.data());
                for (int y = 0; y < N; ++y) { cx[y * N + x] = colx[y]; cy[y * N + x] = coly[y]; }
            }
        }
    }

    inline void eval_vel(const double* cx, const double* cy, double x, double y,
                         double& ux, double& uy) const {
        double gx = x * inv_dx, gy = y * inv_dx;
        double fx = std::floor(gx), fy = std::floor(gy);
        double sx = gx - fx, sy = gy - fy;
        int ix = static_cast<int>(static_cast<long long>(fx) & (N - 1));
        int iy = static_cast<int>(static_cast<long long>(fy) & (N - 1));

        double sx2 = sx * sx, sx3 = sx2 * sx, ox = 1.0 - sx;
        double wx[4] = {
            (ox * ox * ox) * (1.0 / 6.0),
            (3.0 * sx3 - 6.0 * sx2 + 4.0) * (1.0 / 6.0),
            (-3.0 * sx3 + 3.0 * sx2 + 3.0 * sx + 1.0) * (1.0 / 6.0),
            sx3 * (1.0 / 6.0)
        };
        double sy2 = sy * sy, sy3 = sy2 * sy, oy = 1.0 - sy;
        double wy[4] = {
            (oy * oy * oy) * (1.0 / 6.0),
            (3.0 * sy3 - 6.0 * sy2 + 4.0) * (1.0 / 6.0),
            (-3.0 * sy3 + 3.0 * sy2 + 3.0 * sy + 1.0) * (1.0 / 6.0),
            sy3 * (1.0 / 6.0)
        };

        int mask = N - 1;
        int jx[4] = {(ix - 1) & mask, ix, (ix + 1) & mask, (ix + 2) & mask};
        double vx = 0.0, vy = 0.0;
        for (int a = 0; a < 4; ++a) {
            int row = ((iy + a - 1) & mask) * N;
            double rx = wx[0]*cx[row+jx[0]] + wx[1]*cx[row+jx[1]] + wx[2]*cx[row+jx[2]] + wx[3]*cx[row+jx[3]];
            double ry = wx[0]*cy[row+jx[0]] + wx[1]*cy[row+jx[1]] + wx[2]*cy[row+jx[2]] + wx[3]*cy[row+jx[3]];
            vx += wy[a] * rx;
            vy += wy[a] * ry;
        }
        ux = vx; uy = vy;
    }

    inline void eval_vel_and_grad(const double* cx, const double* cy, double x, double y,
                                  double& ux, double& uy,
                                  double& dux_dx, double& dux_dy,
                                  double& duy_dx, double& duy_dy) const {
        double gx = x * inv_dx, gy = y * inv_dx;
        double fx = std::floor(gx), fy = std::floor(gy);
        double sx = gx - fx, sy = gy - fy;
        int ix = static_cast<int>(static_cast<long long>(fx) & (N - 1));
        int iy = static_cast<int>(static_cast<long long>(fy) & (N - 1));

        double sx2 = sx * sx, sx3 = sx2 * sx, ox = 1.0 - sx;
        double wx[4] = {
            (ox * ox * ox) * (1.0 / 6.0),
            (3.0 * sx3 - 6.0 * sx2 + 4.0) * (1.0 / 6.0),
            (-3.0 * sx3 + 3.0 * sx2 + 3.0 * sx + 1.0) * (1.0 / 6.0),
            sx3 * (1.0 / 6.0)
        };
        double dwx[4] = {
            -0.5 * ox * ox * inv_dx,
            (1.5 * sx2 - 2.0 * sx) * inv_dx,
            (-1.5 * sx2 + sx + 0.5) * inv_dx,
            0.5 * sx2 * inv_dx
        };
        double sy2 = sy * sy, sy3 = sy2 * sy, oy = 1.0 - sy;
        double wy[4] = {
            (oy * oy * oy) * (1.0 / 6.0),
            (3.0 * sy3 - 6.0 * sy2 + 4.0) * (1.0 / 6.0),
            (-3.0 * sy3 + 3.0 * sy2 + 3.0 * sy + 1.0) * (1.0 / 6.0),
            sy3 * (1.0 / 6.0)
        };
        double dwy[4] = {
            -0.5 * oy * oy * inv_dx,
            (1.5 * sy2 - 2.0 * sy) * inv_dx,
            (-1.5 * sy2 + sy + 0.5) * inv_dx,
            0.5 * sy2 * inv_dx
        };

        int mask = N - 1;
        int jx[4] = {(ix - 1) & mask, ix, (ix + 1) & mask, (ix + 2) & mask};
        double vx = 0.0, vy = 0.0, gxx = 0.0, gxy = 0.0, gyx = 0.0, gyy = 0.0;
        for (int a = 0; a < 4; ++a) {
            int row = ((iy + a - 1) & mask) * N;
            double c0x = cx[row+jx[0]], c1x = cx[row+jx[1]], c2x = cx[row+jx[2]], c3x = cx[row+jx[3]];
            double c0y = cy[row+jx[0]], c1y = cy[row+jx[1]], c2y = cy[row+jx[2]], c3y = cy[row+jx[3]];
            double rx  = wx[0]*c0x + wx[1]*c1x + wx[2]*c2x + wx[3]*c3x;
            double drx = dwx[0]*c0x + dwx[1]*c1x + dwx[2]*c2x + dwx[3]*c3x;
            double ry  = wx[0]*c0y + wx[1]*c1y + wx[2]*c2y + wx[3]*c3y;
            double dry = dwx[0]*c0y + dwx[1]*c1y + dwx[2]*c2y + dwx[3]*c3y;
            vx  += wy[a] * rx;  vy  += wy[a] * ry;
            gxx += wy[a] * drx; gxy += dwy[a] * rx;
            gyx += wy[a] * dry; gyy += dwy[a] * ry;
        }
        ux = vx; uy = vy;
        dux_dx = gxx; dux_dy = gxy;
        duy_dx = gyx; duy_dy = gyy;
    }
};

// ============================================================================
// SQG Solver Core
// ============================================================================
struct ForceMode {
    int idx_pos;
    int idx_neg;
    double amp_ou;
};

struct SQGSolver {
    int N;
    double nu, alpha, kf, I_inj, dt;
    int kmax;

    FFT2D fft;
    PeriodicCubicSpline2D spline;

    std::vector<double> kx_arr, ky_arr, kmod_arr, k2_arr;
    std::vector<double> rk_arr, ik_arr;
    std::vector<uint8_t> dealias_mask, damp_mask;
    std::vector<double> L_arr, E_half, E_full;
    std::vector<int> conj_idx;
    std::vector<ForceMode> force_modes;
    double k_I_exact, c_d_exact;

    std::vector<Cplx> work_u, work_th, work_flx;
    std::vector<Cplx> k1, k2, k3, k4, th_stage;
    std::vector<double> spl_cx, spl_cy;

    SQGSolver(int n, double nu_, double alpha_, double kf_, double I_, double dt_)
        : N(n), nu(nu_), alpha(alpha_), kf(kf_), I_inj(I_), dt(dt_),
          kmax(n / 3), fft(n), spline(n)
    {
        int NN = N * N;
        kx_arr.resize(NN); ky_arr.resize(NN);
        kmod_arr.resize(NN); k2_arr.resize(NN);
        rk_arr.assign(NN, 0.0); ik_arr.assign(NN, 0.0);
        dealias_mask.assign(NN, 0); damp_mask.assign(NN, 0);
        L_arr.assign(NN, 0.0); E_half.assign(NN, 1.0); E_full.assign(NN, 1.0);
        conj_idx.resize(NN);

        for (int iy = 0; iy < N; ++iy) {
            int ky = (iy <= N / 2) ? iy : (iy - N);
            int iy_neg = (N - iy) & (N - 1);
            for (int ix = 0; ix < N; ++ix) {
                int kx = (ix <= N / 2) ? ix : (ix - N);
                int ix_neg = (N - ix) & (N - 1);
                int id = iy * N + ix;
                kx_arr[id] = static_cast<double>(kx);
                ky_arr[id] = static_cast<double>(ky);
                double k2 = static_cast<double>(kx * kx + ky * ky);
                double km = std::sqrt(k2);
                k2_arr[id] = k2;
                kmod_arr[id] = km;
                conj_idx[id] = iy_neg * N + ix_neg;
                if (km > 0.0 && km <= static_cast<double>(kmax)) {
                    dealias_mask[id] = 1;
                    rk_arr[id] = kx / km;
                    ik_arr[id] = ky / km;
                    if (km <= kf + 1e-12) damp_mask[id] = 1;
                    double L = nu * k2 + (damp_mask[id] ? alpha : 0.0);
                    L_arr[id] = L;
                    E_half[id] = std::exp(-0.5 * L * dt);
                    E_full[id] = std::exp(-L * dt);
                }
            }
        }

        double sum_w = 0.0, sum_w_invk = 0.0;
        double kf_cut = std::min(static_cast<double>(kmax), 8.0 * kf);
        for (int id = 0; id < NN; ++id) {
            if (!dealias_mask[id]) continue;
            double km = kmod_arr[id];
            if (km <= kf_cut) {
                double w = std::exp(-k2_arr[id] / (kf * kf));
                sum_w += w;
                sum_w_invk += w / km;
            }
        }
        c_d_exact = sum_w / (PI * kf * kf);
        k_I_exact = sum_w / sum_w_invk;
        double A_f = std::sqrt(2.0 * I_inj / sum_w);

        for (int iy = 0; iy < N; ++iy) {
            int ky = (iy <= N / 2) ? iy : (iy - N);
            for (int ix = 0; ix < N; ++ix) {
                int kx = (ix <= N / 2) ? ix : (ix - N);
                int id = iy * N + ix;
                if (!dealias_mask[id]) continue;
                if (!(ky > 0 || (ky == 0 && kx > 0))) continue;
                if (kmod_arr[id] <= kf_cut) {
                    double sigma_k = A_f * std::exp(-0.5 * k2_arr[id] / (kf * kf));
                    double L = L_arr[id];
                    double ou_fac = (2.0 * L * dt > 1e-10)
                        ? std::sqrt((1.0 - std::exp(-2.0 * L * dt)) / (2.0 * L))
                        : std::sqrt(dt);
                    force_modes.push_back({id, conj_idx[id], sigma_k * ou_fac});
                }
            }
        }

        work_u.resize(NN); work_th.resize(NN); work_flx.resize(NN);
        k1.resize(NN); k2.resize(NN); k3.resize(NN); k4.resize(NN); th_stage.resize(NN);
    }

    void compute_rhs(const std::vector<Cplx>& th_hat, std::vector<Cplx>& rhs_hat) {
        int NN = N * N;
        #pragma omp parallel for schedule(static) if(omp_get_max_threads() > 1)
        for (int id = 0; id < NN; ++id) {
            if (dealias_mask[id]) {
                Cplx t = th_hat[id];
                work_th[id] = t;
                double rk = rk_arr[id], ik = ik_arr[id];
                work_u[id] = {rk * t.r - ik * t.i, rk * t.i + ik * t.r};
            } else {
                work_th[id] = {0.0, 0.0};
                work_u[id] = {0.0, 0.0};
            }
        }
        fft.execute(work_th, true);
        fft.execute(work_u, true);

        #pragma omp parallel for schedule(static) if(omp_get_max_threads() > 1)
        for (int id = 0; id < NN; ++id) {
            double th = work_th[id].r;
            work_flx[id] = {work_u[id].r * th, work_u[id].i * th};
        }
        fft.execute(work_flx, false);

        #pragma omp parallel for schedule(static) if(omp_get_max_threads() > 1)
        for (int id = 0; id < NN; ++id) {
            if (dealias_mask[id]) {
                Cplx Fp = work_flx[id];
                Cplx Fm = work_flx[conj_idx[id]].conj();
                double kx = kx_arr[id], ky = ky_arr[id];
                double sr = Fp.r + Fm.r, si = Fp.i + Fm.i;
                double dr = Fp.r - Fm.r, di = Fp.i - Fm.i;
                rhs_hat[id] = {0.5 * (kx * si - ky * dr), 0.5 * (-kx * sr - ky * di)};
            } else {
                rhs_hat[id] = {0.0, 0.0};
            }
        }
    }

    void sample_forcing(std::mt19937_64& rng, std::vector<Cplx>& df_vals) const {
        std::normal_distribution<double> N01(0.0, 1.0);
        df_vals.resize(force_modes.size());
        const double inv_sqrt2 = 0.70710678118654752440;
        for (size_t m = 0; m < force_modes.size(); ++m) {
            double g1 = N01(rng), g2 = N01(rng);
            double s = force_modes[m].amp_ou * inv_sqrt2;
            df_vals[m] = {s * g1, s * g2};
        }
    }

    void add_forcing(std::vector<Cplx>& th_hat, const std::vector<Cplx>& df_vals) const {
        for (size_t m = 0; m < force_modes.size(); ++m) {
            int ip = force_modes[m].idx_pos, in = force_modes[m].idx_neg;
            Cplx d = df_vals[m];
            th_hat[ip].r += d.r; th_hat[ip].i += d.i;
            th_hat[in].r += d.r; th_hat[in].i -= d.i;
        }
    }

    void step_field(std::vector<Cplx>& th_hat, const std::vector<Cplx>* df_vals) {
        int NN = N * N;
        compute_rhs(th_hat, k1);

        #pragma omp parallel for schedule(static) if(omp_get_max_threads() > 1)
        for (int id = 0; id < NN; ++id) {
            if (dealias_mask[id]) {
                double eh = E_half[id];
                th_stage[id] = {eh * (th_hat[id].r + 0.5 * dt * k1[id].r),
                                eh * (th_hat[id].i + 0.5 * dt * k1[id].i)};
            } else th_stage[id] = {0.0, 0.0};
        }
        compute_rhs(th_stage, k2);

        #pragma omp parallel for schedule(static) if(omp_get_max_threads() > 1)
        for (int id = 0; id < NN; ++id) {
            if (dealias_mask[id]) {
                double eh = E_half[id];
                th_stage[id] = {eh * th_hat[id].r + 0.5 * dt * k2[id].r,
                                eh * th_hat[id].i + 0.5 * dt * k2[id].i};
            } else th_stage[id] = {0.0, 0.0};
        }
        compute_rhs(th_stage, k3);

        #pragma omp parallel for schedule(static) if(omp_get_max_threads() > 1)
        for (int id = 0; id < NN; ++id) {
            if (dealias_mask[id]) {
                double ef = E_full[id], eh = E_half[id];
                th_stage[id] = {ef * th_hat[id].r + dt * eh * k3[id].r,
                                ef * th_hat[id].i + dt * eh * k3[id].i};
            } else th_stage[id] = {0.0, 0.0};
        }
        compute_rhs(th_stage, k4);

        const double dt6 = dt / 6.0;
        #pragma omp parallel for schedule(static) if(omp_get_max_threads() > 1)
        for (int id = 0; id < NN; ++id) {
            if (dealias_mask[id]) {
                double ef = E_full[id], eh = E_half[id];
                th_hat[id] = {
                    ef * th_hat[id].r + dt6 * (ef * k1[id].r + 2.0 * eh * (k2[id].r + k3[id].r) + k4[id].r),
                    ef * th_hat[id].i + dt6 * (ef * k1[id].i + 2.0 * eh * (k2[id].i + k3[id].i) + k4[id].i)
                };
            } else th_hat[id] = {0.0, 0.0};
        }
        if (df_vals) add_forcing(th_hat, *df_vals);
    }

    struct ParticleSet {
        std::vector<double> x, y, x0, y0, vx1, vy1, vx2, vy2, vx3, vy3;
        void resize(size_t n) {
            x.resize(n); y.resize(n); x0.resize(n); y0.resize(n);
            vx1.resize(n); vy1.resize(n); vx2.resize(n); vy2.resize(n);
            vx3.resize(n); vy3.resize(n);
        }
        size_t size() const { return x.size(); }
    };

    struct TangentSet {
        std::vector<double> x, y, dx, dy, x0, y0, dx0, dy0;
        std::vector<double> k1x, k1y, k1dx, k1dy, k2x, k2y, k2dx, k2dy, k3x, k3y, k3dx, k3dy;
        void resize(size_t n) {
            x.resize(n); y.resize(n); dx.resize(n); dy.resize(n);
            x0.resize(n); y0.resize(n); dx0.resize(n); dy0.resize(n);
            k1x.resize(n); k1y.resize(n); k1dx.resize(n); k1dy.resize(n);
            k2x.resize(n); k2y.resize(n); k2dx.resize(n); k2dy.resize(n);
            k3x.resize(n); k3y.resize(n); k3dx.resize(n); k3dy.resize(n);
        }
        size_t size() const { return x.size(); }
    };

    void step_field_and_particles(std::vector<Cplx>& th_hat,
                                  const std::vector<Cplx>* df_vals,
                                  ParticleSet* pts,
                                  TangentSet* tang)
    {
        int NN = N * N;
        size_t np = pts ? pts->size() : 0;
        size_t nt = tang ? tang->size() : 0;

        compute_rhs(th_hat, k1);
        if (np > 0 || nt > 0) {
            spline.prefilter_complex(work_u, spl_cx, spl_cy);
            if (np > 0) {
                #pragma omp parallel for schedule(static) if(omp_get_max_threads() > 1)
                for (size_t p = 0; p < np; ++p) {
                    pts->x0[p] = pts->x[p]; pts->y0[p] = pts->y[p];
                    double ux, uy;
                    spline.eval_vel(spl_cx.data(), spl_cy.data(), pts->x0[p], pts->y0[p], ux, uy);
                    pts->vx1[p] = ux; pts->vy1[p] = uy;
                }
            }
            if (nt > 0) {
                #pragma omp parallel for schedule(static) if(omp_get_max_threads() > 1)
                for (size_t p = 0; p < nt; ++p) {
                    tang->x0[p] = tang->x[p]; tang->y0[p] = tang->y[p];
                    tang->dx0[p] = tang->dx[p]; tang->dy0[p] = tang->dy[p];
                    double ux, uy, gxx, gxy, gyx, gyy;
                    spline.eval_vel_and_grad(spl_cx.data(), spl_cy.data(), tang->x0[p], tang->y0[p],
                                             ux, uy, gxx, gxy, gyx, gyy);
                    tang->k1x[p] = ux; tang->k1y[p] = uy;
                    tang->k1dx[p] = gxx * tang->dx0[p] + gxy * tang->dy0[p];
                    tang->k1dy[p] = gyx * tang->dx0[p] + gyy * tang->dy0[p];
                }
            }
        }

        #pragma omp parallel for schedule(static) if(omp_get_max_threads() > 1)
        for (int id = 0; id < NN; ++id) {
            if (dealias_mask[id]) {
                double eh = E_half[id];
                th_stage[id] = {eh * (th_hat[id].r + 0.5 * dt * k1[id].r),
                                eh * (th_hat[id].i + 0.5 * dt * k1[id].i)};
            } else th_stage[id] = {0.0, 0.0};
        }
        compute_rhs(th_stage, k2);
        if (np > 0 || nt > 0) {
            spline.prefilter_complex(work_u, spl_cx, spl_cy);
            if (np > 0) {
                #pragma omp parallel for schedule(static) if(omp_get_max_threads() > 1)
                for (size_t p = 0; p < np; ++p) {
                    double ux, uy;
                    spline.eval_vel(spl_cx.data(), spl_cy.data(),
                                    pts->x0[p] + 0.5 * dt * pts->vx1[p],
                                    pts->y0[p] + 0.5 * dt * pts->vy1[p], ux, uy);
                    pts->vx2[p] = ux; pts->vy2[p] = uy;
                }
            }
            if (nt > 0) {
                #pragma omp parallel for schedule(static) if(omp_get_max_threads() > 1)
                for (size_t p = 0; p < nt; ++p) {
                    double ux, uy, gxx, gxy, gyx, gyy;
                    double tdx = tang->dx0[p] + 0.5 * dt * tang->k1dx[p];
                    double tdy = tang->dy0[p] + 0.5 * dt * tang->k1dy[p];
                    spline.eval_vel_and_grad(spl_cx.data(), spl_cy.data(),
                                             tang->x0[p] + 0.5 * dt * tang->k1x[p],
                                             tang->y0[p] + 0.5 * dt * tang->k1y[p],
                                             ux, uy, gxx, gxy, gyx, gyy);
                    tang->k2x[p] = ux; tang->k2y[p] = uy;
                    tang->k2dx[p] = gxx * tdx + gxy * tdy;
                    tang->k2dy[p] = gyx * tdx + gyy * tdy;
                }
            }
        }

        #pragma omp parallel for schedule(static) if(omp_get_max_threads() > 1)
        for (int id = 0; id < NN; ++id) {
            if (dealias_mask[id]) {
                double eh = E_half[id];
                th_stage[id] = {eh * th_hat[id].r + 0.5 * dt * k2[id].r,
                                eh * th_hat[id].i + 0.5 * dt * k2[id].i};
            } else th_stage[id] = {0.0, 0.0};
        }
        compute_rhs(th_stage, k3);
        if (np > 0 || nt > 0) {
            spline.prefilter_complex(work_u, spl_cx, spl_cy);
            if (np > 0) {
                #pragma omp parallel for schedule(static) if(omp_get_max_threads() > 1)
                for (size_t p = 0; p < np; ++p) {
                    double ux, uy;
                    spline.eval_vel(spl_cx.data(), spl_cy.data(),
                                    pts->x0[p] + 0.5 * dt * pts->vx2[p],
                                    pts->y0[p] + 0.5 * dt * pts->vy2[p], ux, uy);
                    pts->vx3[p] = ux; pts->vy3[p] = uy;
                }
            }
            if (nt > 0) {
                #pragma omp parallel for schedule(static) if(omp_get_max_threads() > 1)
                for (size_t p = 0; p < nt; ++p) {
                    double ux, uy, gxx, gxy, gyx, gyy;
                    double tdx = tang->dx0[p] + 0.5 * dt * tang->k2dx[p];
                    double tdy = tang->dy0[p] + 0.5 * dt * tang->k2dy[p];
                    spline.eval_vel_and_grad(spl_cx.data(), spl_cy.data(),
                                             tang->x0[p] + 0.5 * dt * tang->k2x[p],
                                             tang->y0[p] + 0.5 * dt * tang->k2y[p],
                                             ux, uy, gxx, gxy, gyx, gyy);
                    tang->k3x[p] = ux; tang->k3y[p] = uy;
                    tang->k3dx[p] = gxx * tdx + gxy * tdy;
                    tang->k3dy[p] = gyx * tdx + gyy * tdy;
                }
            }
        }

        #pragma omp parallel for schedule(static) if(omp_get_max_threads() > 1)
        for (int id = 0; id < NN; ++id) {
            if (dealias_mask[id]) {
                double ef = E_full[id], eh = E_half[id];
                th_stage[id] = {ef * th_hat[id].r + dt * eh * k3[id].r,
                                ef * th_hat[id].i + dt * eh * k3[id].i};
            } else th_stage[id] = {0.0, 0.0};
        }
        compute_rhs(th_stage, k4);
        const double dt6 = dt / 6.0;
        if (np > 0 || nt > 0) {
            spline.prefilter_complex(work_u, spl_cx, spl_cy);
            if (np > 0) {
                #pragma omp parallel for schedule(static) if(omp_get_max_threads() > 1)
                for (size_t p = 0; p < np; ++p) {
                    double ux, uy;
                    spline.eval_vel(spl_cx.data(), spl_cy.data(),
                                    pts->x0[p] + dt * pts->vx3[p],
                                    pts->y0[p] + dt * pts->vy3[p], ux, uy);
                    pts->x[p] = pts->x0[p] + dt6 * (pts->vx1[p] + 2.0 * (pts->vx2[p] + pts->vx3[p]) + ux);
                    pts->y[p] = pts->y0[p] + dt6 * (pts->vy1[p] + 2.0 * (pts->vy2[p] + pts->vy3[p]) + uy);
                }
            }
            if (nt > 0) {
                #pragma omp parallel for schedule(static) if(omp_get_max_threads() > 1)
                for (size_t p = 0; p < nt; ++p) {
                    double ux, uy, gxx, gxy, gyx, gyy;
                    double tdx = tang->dx0[p] + dt * tang->k3dx[p];
                    double tdy = tang->dy0[p] + dt * tang->k3dy[p];
                    spline.eval_vel_and_grad(spl_cx.data(), spl_cy.data(),
                                             tang->x0[p] + dt * tang->k3x[p],
                                             tang->y0[p] + dt * tang->k3y[p],
                                             ux, uy, gxx, gxy, gyx, gyy);
                    double k4dx = gxx * tdx + gxy * tdy;
                    double k4dy = gyx * tdx + gyy * tdy;
                    tang->x[p]  = tang->x0[p]  + dt6 * (tang->k1x[p]  + 2.0 * (tang->k2x[p]  + tang->k3x[p])  + ux);
                    tang->y[p]  = tang->y0[p]  + dt6 * (tang->k1y[p]  + 2.0 * (tang->k2y[p]  + tang->k3y[p])  + uy);
                    tang->dx[p] = tang->dx0[p] + dt6 * (tang->k1dx[p] + 2.0 * (tang->k2dx[p] + tang->k3dx[p]) + k4dx);
                    tang->dy[p] = tang->dy0[p] + dt6 * (tang->k1dy[p] + 2.0 * (tang->k2dy[p] + tang->k3dy[p]) + k4dy);
                }
            }
        }

        #pragma omp parallel for schedule(static) if(omp_get_max_threads() > 1)
        for (int id = 0; id < NN; ++id) {
            if (dealias_mask[id]) {
                double ef = E_full[id], eh = E_half[id];
                th_hat[id] = {
                    ef * th_hat[id].r + dt6 * (ef * k1[id].r + 2.0 * eh * (k2[id].r + k3[id].r) + k4[id].r),
                    ef * th_hat[id].i + dt6 * (ef * k1[id].i + 2.0 * eh * (k2[id].i + k3[id].i) + k4[id].i)
                };
            } else th_hat[id] = {0.0, 0.0};
        }
        if (df_vals) add_forcing(th_hat, *df_vals);
    }

    void spectral_to_physical(const std::vector<Cplx>& th_hat) {
        int NN = N * N;
        #pragma omp parallel for schedule(static) if(omp_get_max_threads() > 1)
        for (int id = 0; id < NN; ++id) {
            if (dealias_mask[id]) {
                Cplx t = th_hat[id];
                work_th[id] = t;
                double rk = rk_arr[id], ik = ik_arr[id];
                work_u[id] = {rk * t.r - ik * t.i, rk * t.i + ik * t.r};
            } else {
                work_th[id] = {0.0, 0.0};
                work_u[id] = {0.0, 0.0};
            }
        }
        fft.execute(work_th, true);
        fft.execute(work_u, true);
    }

    struct GlobalDiag {
        double E, H, eps, gamma, th_f2, th_f_psif, u_max;
    };

    GlobalDiag compute_global_diag(const std::vector<Cplx>& th_hat) {
        int NN = N * N;
        double E = 0.0, H = 0.0, eps = 0.0, gam = 0.0, tf2 = 0.0, tfpf = 0.0;
        for (int id = 0; id < NN; ++id) {
            if (!dealias_mask[id]) continue;
            double n2 = th_hat[id].norm2();
            double k = kmod_arr[id];
            double k2 = k2_arr[id];
            E += 0.5 * n2;
            H += 0.5 * n2 / k;
            eps += nu * k2 * n2;
            gam += nu * k * n2;
            if (damp_mask[id]) { tf2 += n2; tfpf += n2 / k; }
        }
        spectral_to_physical(th_hat);
        double umax = 0.0;
        for (int id = 0; id < NN; ++id) {
            double u2 = work_u[id].norm2();
            if (u2 > umax) umax = u2;
        }
        return {E, H, eps, gam, tf2, tfpf, std::sqrt(umax)};
    }

    void compute_spectrum(const std::vector<Cplx>& th_hat, std::vector<double>& Ek) const {
        Ek.assign(kmax + 2, 0.0);
        int NN = N * N;
        for (int id = 0; id < NN; ++id) {
            if (!dealias_mask[id]) continue;
            int kb = static_cast<int>(std::floor(kmod_arr[id] + 0.5));
            if (kb >= 0 && kb <= kmax + 1) Ek[kb] += 0.5 * th_hat[id].norm2();
        }
    }

    void compute_flux(const std::vector<Cplx>& th_hat, std::vector<double>& Pi_k) {
        compute_rhs(th_hat, k1);
        std::vector<double> Tk(kmax + 2, 0.0);
        int NN = N * N;
        for (int id = 0; id < NN; ++id) {
            if (!dealias_mask[id]) continue;
            int kb = static_cast<int>(std::floor(kmod_arr[id] + 0.5));
            double T = th_hat[id].r * k1[id].r + th_hat[id].i * k1[id].i;
            if (kb >= 0 && kb <= kmax + 1) Tk[kb] += T;
        }
        Pi_k.assign(kmax + 2, 0.0);
        double cum = 0.0;
        for (int kb = kmax + 1; kb >= 0; --kb) { cum += Tk[kb]; Pi_k[kb] = cum; }
    }
};

// ============================================================================
// Fast Structure Function Accumulator (zero std::pow in inner loop!)
// ============================================================================
struct SFAccum {
    std::vector<int> lags;
    int n_samples = 0;
    int stride;
    std::vector<double> s1_th, s2_th, s3_th_abs, s3_th_sgn, s4_th, s6_th;
    std::vector<double> s1_up, s2_up, s3_up_abs, s3_up_sgn, s4_up, s6_up;
    std::vector<double> s1_ut, s2_ut, s3_ut_abs, s3_ut_sgn, s4_ut, s6_ut;
    std::vector<double> s2_mix_par, s3_mix_par, s3_mix_perp, s4_mix_par, s5_mix_par, s6_mix_par;
    std::vector<double> s3_wg, s3_u_tot;

    explicit SFAccum(int N) : stride(N >= 1024 ? 2 : 1) {
        int l = 1;
        while (l <= N / 2) {
            lags.push_back(l);
            int next_l = static_cast<int>(std::round(l * 1.18));
            l = (next_l > l) ? next_l : (l + 1);
        }
        size_t M = lags.size();
        auto z = [&]() { return std::vector<double>(M, 0.0); };
        s1_th = z(); s2_th = z(); s3_th_abs = z(); s3_th_sgn = z(); s4_th = z(); s6_th = z();
        s1_up = z(); s2_up = z(); s3_up_abs = z(); s3_up_sgn = z(); s4_up = z(); s6_up = z();
        s1_ut = z(); s2_ut = z(); s3_ut_abs = z(); s3_ut_sgn = z(); s4_ut = z(); s6_ut = z();
        s2_mix_par = z(); s3_mix_par = z(); s3_mix_perp = z();
        s4_mix_par = z(); s5_mix_par = z(); s6_mix_par = z();
        s3_wg = z(); s3_u_tot = z();
    }

    void accumulate(const SQGSolver& sqg, const std::vector<Cplx>& th_phys, const std::vector<Cplx>& u_phys) {
        int N = sqg.N;
        int mask = N - 1;
        int st = stride;
        double npts = static_cast<double>(N / st) * (N / st);
        double inv_2pts = 0.5 / npts;
        size_t M = lags.size();

        #pragma omp parallel for schedule(dynamic) if(omp_get_max_threads() > 1)
        for (size_t m = 0; m < M; ++m) {
            int L = lags[m];
            double a1t=0, a2t=0, a3ta=0, a3ts=0, a4t=0, a6t=0;
            double a1p=0, a2p=0, a3pa=0, a3ps=0, a4p=0, a6p=0;
            double a1n=0, a2n=0, a3na=0, a3ns=0, a4n=0, a6n=0;
            double m2=0, m3=0, m3p=0, m4=0, m5=0, m6=0;
            double wg3=0, u3t=0;

            for (int y = 0; y < N; y += st) {
                int row = y * N;
                int rowL = ((y + L) & mask) * N;
                for (int x = 0; x < N; x += st) {
                    int xL = (x + L) & mask;
                    double th0 = th_phys[row + x].r;
                    double ux0 = u_phys[row + x].r;
                    double uy0 = u_phys[row + x].i;
                    // +x
                    {
                        double dth = th_phys[row + xL].r - th0;
                        double dup = u_phys[row + xL].r - ux0;
                        double dun = u_phys[row + xL].i - uy0;
                        double adth = std::abs(dth), dth2 = dth * dth, dth4 = dth2 * dth2;
                        double adup = std::abs(dup), dup2 = dup * dup;
                        double adun = std::abs(dun), dun2 = dun * dun;
                        a1t += adth; a2t += dth2; a3ta += adth * dth2; a3ts += dth * dth2; a4t += dth4; a6t += dth4 * dth2;
                        a1p += adup; a2p += dup2; a3pa += adup * dup2; a3ps += dup * dup2; a4p += dup2 * dup2; a6p += dup2 * dup2 * dup2;
                        a1n += adun; a2n += dun2; a3na += adun * dun2; a3ns += dun * dun2; a4n += dun2 * dun2; a6n += dun2 * dun2 * dun2;
                        m2 += dup * adth; m3 += dup * dth2; m3p += dun * dth2;
                        m4 += dup * adth * dth2; m5 += dup * dth4; m6 += dup * adth * dth4;
                        wg3 += adup * dth2;
                        u3t += dup * (dup2 + dun2);
                    }
                    // +y
                    {
                        double dth = th_phys[rowL + x].r - th0;
                        double dup = u_phys[rowL + x].i - uy0;
                        double dun = -(u_phys[rowL + x].r - ux0);
                        double adth = std::abs(dth), dth2 = dth * dth, dth4 = dth2 * dth2;
                        double adup = std::abs(dup), dup2 = dup * dup;
                        double adun = std::abs(dun), dun2 = dun * dun;
                        a1t += adth; a2t += dth2; a3ta += adth * dth2; a3ts += dth * dth2; a4t += dth4; a6t += dth4 * dth2;
                        a1p += adup; a2p += dup2; a3pa += adup * dup2; a3ps += dup * dup2; a4p += dup2 * dup2; a6p += dup2 * dup2 * dup2;
                        a1n += adun; a2n += dun2; a3na += adun * dun2; a3ns += dun * dun2; a4n += dun2 * dun2; a6n += dun2 * dun2 * dun2;
                        m2 += dup * adth; m3 += dup * dth2; m3p += dun * dth2;
                        m4 += dup * adth * dth2; m5 += dup * dth4; m6 += dup * adth * dth4;
                        wg3 += adup * dth2;
                        u3t += dup * (dup2 + dun2);
                    }
                }
            }
            s1_th[m] += a1t * inv_2pts; s2_th[m] += a2t * inv_2pts;
            s3_th_abs[m] += a3ta * inv_2pts; s3_th_sgn[m] += a3ts * inv_2pts;
            s4_th[m] += a4t * inv_2pts; s6_th[m] += a6t * inv_2pts;
            s1_up[m] += a1p * inv_2pts; s2_up[m] += a2p * inv_2pts;
            s3_up_abs[m] += a3pa * inv_2pts; s3_up_sgn[m] += a3ps * inv_2pts;
            s4_up[m] += a4p * inv_2pts; s6_up[m] += a6p * inv_2pts;
            s1_ut[m] += a1n * inv_2pts; s2_ut[m] += a2n * inv_2pts;
            s3_ut_abs[m] += a3na * inv_2pts; s3_ut_sgn[m] += a3ns * inv_2pts;
            s4_ut[m] += a4n * inv_2pts; s6_ut[m] += a6n * inv_2pts;
            s2_mix_par[m] += m2 * inv_2pts; s3_mix_par[m] += m3 * inv_2pts; s3_mix_perp[m] += m3p * inv_2pts;
            s4_mix_par[m] += m4 * inv_2pts; s5_mix_par[m] += m5 * inv_2pts; s6_mix_par[m] += m6 * inv_2pts;
            s3_wg[m] += wg3 * inv_2pts; s3_u_tot[m] += u3t * inv_2pts;
        }
        ++n_samples;
    }

    void write_csv(const std::string& path, double dx) const {
        std::ofstream f(path);
        f << std::setprecision(10);
        f << "lag,ell,s1_th,s2_th,s3_th_abs,s3_th_sgn,s4_th,s6_th,"
          << "s1_up,s2_up,s3_up_abs,s3_up_sgn,s4_up,s6_up,"
          << "s1_ut,s2_ut,s3_ut_abs,s3_ut_sgn,s4_ut,s6_ut,"
          << "s2_mix,s3_mix_par,s3_mix_perp,s4_mix,s5_mix,s6_mix,s3_wg,s3_u_tot\n";
        double inv = 1.0 / std::max(1, n_samples);
        for (size_t m = 0; m < lags.size(); ++m) {
            f << lags[m] << "," << lags[m] * dx << ","
              << s1_th[m]*inv << "," << s2_th[m]*inv << "," << s3_th_abs[m]*inv << "," << s3_th_sgn[m]*inv << "," << s4_th[m]*inv << "," << s6_th[m]*inv << ","
              << s1_up[m]*inv << "," << s2_up[m]*inv << "," << s3_up_abs[m]*inv << "," << s3_up_sgn[m]*inv << "," << s4_up[m]*inv << "," << s6_up[m]*inv << ","
              << s1_ut[m]*inv << "," << s2_ut[m]*inv << "," << s3_ut_abs[m]*inv << "," << s3_ut_sgn[m]*inv << "," << s4_ut[m]*inv << "," << s6_ut[m]*inv << ","
              << s2_mix_par[m]*inv << "," << s3_mix_par[m]*inv << "," << s3_mix_perp[m]*inv << ","
              << s4_mix_par[m]*inv << "," << s5_mix_par[m]*inv << "," << s6_mix_par[m]*inv << ","
              << s3_wg[m]*inv << "," << s3_u_tot[m]*inv << "\n";
        }
    }
};

void compute_error_s2(int N, const std::vector<Cplx>& dth_phys, const std::vector<Cplx>& du_phys,
                      const std::vector<int>& lags, int st,
                      std::vector<double>& s2_dth, std::vector<double>& s2_dup, std::vector<double>& s2_dut)
{
    int mask = N - 1;
    double npts = static_cast<double>(N / st) * (N / st);
    double inv_2pts = 0.5 / npts;
    size_t M = lags.size();
    s2_dth.assign(M, 0.0); s2_dup.assign(M, 0.0); s2_dut.assign(M, 0.0);
    #pragma omp parallel for schedule(dynamic) if(omp_get_max_threads() > 1)
    for (size_t m = 0; m < M; ++m) {
        int L = lags[m];
        double at = 0.0, ap = 0.0, an = 0.0;
        for (int y = 0; y < N; y += st) {
            int row = y * N, rowL = ((y + L) & mask) * N;
            for (int x = 0; x < N; x += st) {
                int xL = (x + L) & mask;
                double t0 = dth_phys[row + x].r, ux0 = du_phys[row + x].r, uy0 = du_phys[row + x].i;
                double dt1 = dth_phys[row + xL].r - t0;
                double dp1 = du_phys[row + xL].r - ux0;
                double dn1 = du_phys[row + xL].i - uy0;
                double dt2 = dth_phys[rowL + x].r - t0;
                double dp2 = du_phys[rowL + x].i - uy0;
                double dn2 = -(du_phys[rowL + x].r - ux0);
                at += dt1*dt1 + dt2*dt2;
                ap += dp1*dp1 + dp2*dp2;
                an += dn1*dn1 + dn2*dn2;
            }
        }
        s2_dth[m] = at * inv_2pts; s2_dup[m] = ap * inv_2pts; s2_dut[m] = an * inv_2pts;
    }
}

struct TripletGeom {
    double S, chi, z, R_rms;
};

inline TripletGeom compute_triplet_geom(double x1, double y1, double x2, double y2, double x3, double y3) {
    double xc = (x1 + x2 + x3) * (1.0 / 3.0);
    double yc = (y1 + y2 + y3) * (1.0 / 3.0);
    double dx1 = x1 - xc, dy1 = y1 - yc;
    double dx2 = x2 - xc, dy2 = y2 - yc;
    double dx3 = x3 - xc, dy3 = y3 - yc;
    double c11 = (dx1*dx1 + dx2*dx2 + dx3*dx3) * (1.0 / 3.0);
    double c22 = (dy1*dy1 + dy2*dy2 + dy3*dy3) * (1.0 / 3.0);
    double c12 = (dx1*dy1 + dx2*dy2 + dx3*dy3) * (1.0 / 3.0);
    double tr = c11 + c22;
    double diff = c11 - c22;
    double disc = std::sqrt(diff * diff + 4.0 * c12 * c12);
    double lmax = 0.5 * (tr + disc);
    double lmin = std::max(0.0, 0.5 * (tr - disc));
    double chi = (lmax > 1e-30) ? std::min(1.0, lmin / lmax) : 1.0;
    double z = (2.0 * std::sqrt(chi)) / (1.0 + chi);
    return {tr, chi, z, std::sqrt(3.0 * tr)};
}

int run_selftest() {
    std::cout << "=== RUNNING SQG ENGINE UNIT SELF-TESTS ===\n";
    int N = 128;
    FFT2D fft(N);
    std::mt19937_64 rng(42);
    std::normal_distribution<double> N01(0.0, 1.0);
    std::vector<Cplx> a(N*N), b(N*N);
    for (int i = 0; i < N*N; ++i) a[i] = b[i] = {N01(rng), N01(rng)};
    fft.execute(a, false);
    fft.execute(a, true);
    double err_fft = 0.0;
    for (int i = 0; i < N*N; ++i) err_fft = std::max(err_fft, std::hypot(a[i].r - b[i].r, a[i].i - b[i].i));
    std::cout << "[TEST 1] Vectorized SoA 2D FFT roundtrip max err (N=" << N << "): " << err_fft << "\n";
    if (err_fft > 1e-13) return 1;

    double prev_err = 0.0;
    for (int M : {64, 128, 256}) {
        PeriodicCubicSpline2D sp(M);
        std::vector<Cplx> uv(M*M);
        double dx = TWO_PI / M;
        for (int iy = 0; iy < M; ++iy) {
            double y = iy * dx;
            for (int ix = 0; ix < M; ++ix) {
                double x = ix * dx;
                uv[iy*M + ix] = {std::sin(2*x + y) + 0.5*std::cos(3*y - x),
                                 std::cos(x - 2*y) - 0.3*std::sin(2*x + 2*y)};
            }
        }
        std::vector<double> cx, cy;
        sp.prefilter_complex(uv, cx, cy);
        double max_grid_err = 0.0, max_off_err = 0.0, max_grad_err = 0.0;
        for (int k = 0; k < 500; ++k) {
            double x = (k * 0.37123) * TWO_PI, y = (k * 0.71937) * TWO_PI;
            double ux, uy, gxx, gxy, gyx, gyy;
            sp.eval_vel_and_grad(cx.data(), cy.data(), x, y, ux, uy, gxx, gxy, gyx, gyy);
            double ex_ux = std::sin(2*x + y) + 0.5*std::cos(3*y - x);
            double ex_uy = std::cos(x - 2*y) - 0.3*std::sin(2*x + 2*y);
            double ex_gxx = 2*std::cos(2*x + y) + 0.5*std::sin(3*y - x);
            double ex_gxy = std::cos(2*x + y) - 1.5*std::sin(3*y - x);
            max_off_err = std::max(max_off_err, std::hypot(ux - ex_ux, uy - ex_uy));
            max_grad_err = std::max(max_grad_err, std::hypot(gxx - ex_gxx, gxy - ex_gxy));
        }
        for (int iy = 0; iy < M; iy += 7) {
            for (int ix = 0; ix < M; ix += 7) {
                double ux, uy;
                sp.eval_vel(cx.data(), cy.data(), ix*dx, iy*dx, ux, uy);
                max_grid_err = std::max(max_grid_err, std::hypot(ux - uv[iy*M+ix].r, uy - uv[iy*M+ix].i));
            }
        }
        double order = (prev_err > 0.0) ? std::log2(prev_err / max_off_err) : 0.0;
        std::cout << "[TEST 2] Cubic B-spline M=" << M << " grid_err=" << max_grid_err
                  << " offgrid_err=" << max_off_err << " grad_err=" << max_grad_err
                  << (order > 0 ? (" order=" + std::to_string(order)) : "") << "\n";
        if (max_grid_err > 1e-13) return 1;
        prev_err = max_off_err;
    }

    SQGSolver sqg(128, 0.0, 0.0, 3.0, 0.0, 0.002);
    std::vector<Cplx> th_hat(128*128, {0.0, 0.0});
    for (int iy = 0; iy < 128; ++iy) {
        int ky = (iy <= 64) ? iy : (iy - 128);
        for (int ix = 0; ix < 128; ++ix) {
            int kx = (ix <= 64) ? ix : (ix - 128);
            if (!(ky > 0 || (ky == 0 && kx > 0))) continue;
            double k2 = kx*kx + ky*ky;
            if (k2 >= 1 && k2 <= 16) {
                int id = iy*128 + ix;
                double amp = 0.2 * std::exp(-0.25 * k2);
                double ph = 0.7 * kx + 1.3 * ky;
                th_hat[id] = {amp * std::cos(ph), amp * std::sin(ph)};
                th_hat[sqg.conj_idx[id]] = th_hat[id].conj();
            }
        }
    }
    auto d0 = sqg.compute_global_diag(th_hat);
    SFAccum sf(128);
    sf.accumulate(sqg, sqg.work_th, sqg.work_u);
    double max_riesz_err = 0.0;
    for (size_t m = 0; m < sf.lags.size(); ++m) {
        double rel = std::abs((sf.s2_up[m] + sf.s2_ut[m]) - sf.s2_th[m]) / (sf.s2_th[m] + 1e-30);
        max_riesz_err = std::max(max_riesz_err, rel);
    }
    auto t0 = std::chrono::steady_clock::now();
    for (int step = 0; step < 200; ++step) sqg.step_field(th_hat, nullptr);
    double dt_200 = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    auto d1 = sqg.compute_global_diag(th_hat);
    double rel_E = std::abs(d1.E - d0.E) / d0.E;
    double rel_H = std::abs(d1.H - d0.H) / d0.H;
    std::cout << "[TEST 3] Inviscid conservation (200 steps in " << dt_200 << "s): dE/E=" << rel_E
              << " dH/H=" << rel_H << " Riesz(S2u-S2th)/S2th=" << max_riesz_err << "\n";
    if (rel_E > 1e-9 || rel_H > 1e-9 || max_riesz_err > 1e-13) return 1;

    // Benchmark 5 steps of 256^2
    for (int BN : {256}) {
        SQGSolver sb(BN, 1e-3, 0.1, 3.0, 1.0, 0.002);
        std::vector<Cplx> th(BN*BN, {0.0, 0.0});
        th[1] = {0.1, 0.0}; th[sb.conj_idx[1]] = {0.1, 0.0};
        auto tb0 = std::chrono::steady_clock::now();
        for (int s = 0; s < 5; ++s) sb.step_field(th, nullptr);
        double tb = std::chrono::duration<double>(std::chrono::steady_clock::now() - tb0).count();
        std::cout << "[BENCH] N=" << BN << " 5 RK4 steps: " << tb << "s (" << (tb / 5.0 * 1000.0) << " ms/step)\n";
    }
    std::cout << "ALL SELF-TESTS PASSED!\n";
    return 0;
}

void save_checkpoint(const std::string& path, int N, const std::vector<Cplx>& th_hat) {
    std::ofstream f(path, std::ios::binary);
    f.write(reinterpret_cast<const char*>(&N), sizeof(int));
    f.write(reinterpret_cast<const char*>(th_hat.data()), sizeof(Cplx) * th_hat.size());
}

bool load_checkpoint(const std::string& path, int N, std::vector<Cplx>& th_hat) {
    std::ifstream f(path, std::ios::binary);
    if (!f) return false;
    int n_file = 0;
    f.read(reinterpret_cast<char*>(&n_file), sizeof(int));
    if (n_file != N) return false;
    th_hat.resize(N * N);
    f.read(reinterpret_cast<char*>(th_hat.data()), sizeof(Cplx) * th_hat.size());
    return static_cast<bool>(f);
}

struct Config {
    std::string mode = "production";
    std::string outdir = ".";
    std::string ckpt_in = "";
    std::string ckpt_out = "";
    int N = 512;
    double nu = 1.0e-3;
    double alpha = 0.1;
    double kf = 3.0;
    double I_inj = 1.0;
    double dt = 0.001;
    double T_spinup = 25.0;
    double T_stat = 20.0;
    double T_trip = 8.0;
    int n_releases = 3;
    int n_trip_per_size = 8000;
    int n_twin_runs = 4;
    double T_twin = 10.0;
    double E_delta0 = 1e-8;
    double k_pert_frac = 0.5;
    bool localized_pert = false;
    double sigma_loc = 0.03;
    uint64_t seed = 202604610ULL;
};

void init_small_field(SQGSolver& sqg, std::vector<Cplx>& th_hat, std::mt19937_64& rng) {
    int NN = sqg.N * sqg.N;
    th_hat.assign(NN, {0.0, 0.0});
    std::normal_distribution<double> N01(0.0, 1.0);
    for (int iy = 0; iy < sqg.N; ++iy) {
        int ky = (iy <= sqg.N / 2) ? iy : (iy - sqg.N);
        for (int ix = 0; ix < sqg.N; ++ix) {
            int kx = (ix <= sqg.N / 2) ? ix : (ix - sqg.N);
            if (!(ky > 0 || (ky == 0 && kx > 0))) continue;
            int id = iy * sqg.N + ix;
            double km = sqg.kmod_arr[id];
            if (km >= 1.0 && km <= 12.0) {
                double amp = 0.15 * std::pow(km, -5.0 / 6.0);
                Cplx v = {amp * N01(rng), amp * N01(rng)};
                th_hat[id] = v;
                th_hat[sqg.conj_idx[id]] = v.conj();
            }
        }
    }
}

void init_perturbation(const SQGSolver& sqg, std::vector<Cplx>& dth_hat,
                       double E_delta0, double k_pert_frac, bool localized, double sigma_loc,
                       std::mt19937_64& rng)
{
    int NN = sqg.N * sqg.N;
    dth_hat.assign(NN, {0.0, 0.0});
    std::normal_distribution<double> N01(0.0, 1.0);
    std::uniform_real_distribution<double> U2pi(0.0, TWO_PI);

    if (localized) {
        double x0 = U2pi(rng), y0 = U2pi(rng);
        for (int iy = 0; iy < sqg.N; ++iy) {
            int ky = (iy <= sqg.N / 2) ? iy : (iy - sqg.N);
            for (int ix = 0; ix < sqg.N; ++ix) {
                int kx = (ix <= sqg.N / 2) ? ix : (ix - sqg.N);
                if (!(ky > 0 || (ky == 0 && kx > 0))) continue;
                int id = iy * sqg.N + ix;
                if (!sqg.dealias_mask[id]) continue;
                double km = sqg.kmod_arr[id];
                double amp = std::pow(km, 0.6) * std::exp(-0.5 * sigma_loc * sigma_loc * km * km);
                double ph = -(kx * x0 + ky * y0);
                Cplx v = {amp * std::cos(ph), amp * std::sin(ph)};
                dth_hat[id] = v;
                dth_hat[sqg.conj_idx[id]] = v.conj();
            }
        }
    } else {
        double kp = k_pert_frac * sqg.kmax;
        double wk = std::max(2.0, 0.15 * kp);
        for (int iy = 0; iy < sqg.N; ++iy) {
            int ky = (iy <= sqg.N / 2) ? iy : (iy - sqg.N);
            for (int ix = 0; ix < sqg.N; ++ix) {
                int kx = (ix <= sqg.N / 2) ? ix : (ix - sqg.N);
                if (!(ky > 0 || (ky == 0 && kx > 0))) continue;
                int id = iy * sqg.N + ix;
                if (!sqg.dealias_mask[id]) continue;
                double km = sqg.kmod_arr[id];
                double w = std::exp(-0.5 * ((km - kp) / wk) * ((km - kp) / wk));
                if (w > 1e-6) {
                    Cplx v = {w * N01(rng), w * N01(rng)};
                    dth_hat[id] = v;
                    dth_hat[sqg.conj_idx[id]] = v.conj();
                }
            }
        }
    }
    double Ecur = 0.0;
    for (int id = 0; id < NN; ++id) if (sqg.dealias_mask[id]) Ecur += 0.5 * dth_hat[id].norm2();
    double scale = std::sqrt(E_delta0 / (Ecur + 1e-300));
    for (int id = 0; id < NN; ++id) dth_hat[id] = dth_hat[id] * scale;
}

int run_production(const Config& cfg) {
    auto t_wall0 = std::chrono::steady_clock::now();
    SQGSolver sqg(cfg.N, cfg.nu, cfg.alpha, cfg.kf, cfg.I_inj, cfg.dt);
    std::mt19937_64 rng(cfg.seed);
    std::vector<Cplx> th_hat(cfg.N * cfg.N), df_vals;

    std::cout << "=== SQG PRODUCTION RUN ===\n"
              << "N=" << cfg.N << " nu=" << cfg.nu << " alpha=" << cfg.alpha
              << " kf=" << cfg.kf << " I=" << cfg.I_inj << " dt=" << cfg.dt
              << " threads=" << omp_get_max_threads() << "\n"
              << "Exact discrete forcing: c_d=" << sqg.c_d_exact
              << " k_I=" << sqg.k_I_exact << " ell_I=" << (TWO_PI / sqg.k_I_exact) << "\n"
              << std::flush;

    bool loaded = false;
    if (!cfg.ckpt_in.empty()) {
        loaded = load_checkpoint(cfg.ckpt_in, cfg.N, th_hat);
        if (loaded) std::cout << "Loaded checkpoint: " << cfg.ckpt_in << "\n" << std::flush;
    }
    if (!loaded) {
        init_small_field(sqg, th_hat, rng);
        int n_spin = static_cast<int>(std::round(cfg.T_spinup / cfg.dt));
        std::cout << "Spinning up for T=" << cfg.T_spinup << " (" << n_spin << " steps)...\n" << std::flush;
        for (int s = 1; s <= n_spin; ++s) {
            sqg.sample_forcing(rng, df_vals);
            sqg.step_field(th_hat, &df_vals);
            if (s % std::max(1, n_spin / 5) == 0) {
                auto d = sqg.compute_global_diag(th_hat);
                double cfl = d.u_max * cfg.dt / (TWO_PI / cfg.N);
                std::cout << "  spinup t=" << s * cfg.dt << " E=" << d.E
                          << " eps=" << d.eps << " alpha*thf2=" << cfg.alpha * d.th_f2
                          << " sum=" << (d.eps + cfg.alpha * d.th_f2)
                          << " umax=" << d.u_max << " CFL=" << cfl << "\n" << std::flush;
            }
        }
        if (!cfg.ckpt_out.empty()) save_checkpoint(cfg.ckpt_out, cfg.N, th_hat);
    }

    // Phase 2: Stationary Eulerian statistics + Benettin lambda_E & lambda_L
    std::cout << "--- Phase 2: Stationary Eulerian + Benettin lambda_E & lambda_L ---\n" << std::flush;
    int n_stat = static_cast<int>(std::round(cfg.T_stat / cfg.dt));
    int sf_every = std::max(1, n_stat / 35);
    auto d_init = sqg.compute_global_diag(th_hat);
    double eps_est = std::max(0.1, d_init.eps);
    double tau_eta_est = std::sqrt(cfg.nu / eps_est);
    int ben_steps = std::max(5, static_cast<int>(std::round(0.6 * tau_eta_est / cfg.dt)));
    double ben_tau = ben_steps * cfg.dt;
    double E_ben0 = 1e-10;

    std::vector<Cplx> dth_ben, th2_hat(cfg.N * cfg.N);
    init_perturbation(sqg, dth_ben, E_ben0, 0.25, false, 0.0, rng);
    const double sqrt2 = std::sqrt(2.0);
    for (int id = 0; id < cfg.N * cfg.N; ++id) th2_hat[id] = th_hat[id] + dth_ben[id] * sqrt2;

    const size_t N_TANG = 2000;
    SQGSolver::TangentSet tang;
    tang.resize(N_TANG);
    std::uniform_real_distribution<double> U2pi(0.0, TWO_PI);
    for (size_t p = 0; p < N_TANG; ++p) {
        tang.x[p] = U2pi(rng); tang.y[p] = U2pi(rng);
        double ang = U2pi(rng);
        tang.dx[p] = std::cos(ang); tang.dy[p] = std::sin(ang);
    }

    SFAccum sf_accum(cfg.N);
    std::vector<double> Ek_avg(sqg.kmax + 2, 0.0), Pi_avg(sqg.kmax + 2, 0.0), Ek_err_ben(sqg.kmax + 2, 0.0);
    int n_spec = 0, n_ben = 0;
    int ben_warmup = std::max(10, static_cast<int>(std::round(1.5 / ben_tau)));
    double sum_E=0, sum_H=0, sum_eps=0, sum_gam=0, sum_tf2=0, sum_tfpf=0, sum_umax=0;
    int n_gdiag = 0;
    std::vector<double> ftle_E_series, ftle_L_series;

    for (int s = 1; s <= n_stat; ++s) {
        sqg.sample_forcing(rng, df_vals);
        sqg.step_field_and_particles(th_hat, &df_vals, nullptr, &tang);
        sqg.step_field(th2_hat, &df_vals);

        if (s % ben_steps == 0) {
            double E_cur = 0.0;
            for (int id = 0; id < cfg.N * cfg.N; ++id) {
                if (!sqg.dealias_mask[id]) continue;
                Cplx d = (th2_hat[id] - th_hat[id]) * (1.0 / sqrt2);
                E_cur += 0.5 * d.norm2();
            }
            double gam_E = (0.5 / ben_tau) * std::log(E_cur / E_ben0);
            double sum_log_L = 0.0;
            for (size_t p = 0; p < N_TANG; ++p) {
                double nrm = std::hypot(tang.dx[p], tang.dy[p]);
                sum_log_L += std::log(nrm);
                tang.dx[p] /= nrm; tang.dy[p] /= nrm;
            }
            double gam_L = (sum_log_L / N_TANG) / ben_tau;

            ++n_ben;
            if (n_ben > ben_warmup) {
                ftle_E_series.push_back(gam_E);
                ftle_L_series.push_back(gam_L);
                for (int id = 0; id < cfg.N * cfg.N; ++id) {
                    if (!sqg.dealias_mask[id]) continue;
                    Cplx d = (th2_hat[id] - th_hat[id]) * (1.0 / sqrt2);
                    int kb = static_cast<int>(std::floor(sqg.kmod_arr[id] + 0.5));
                    if (kb >= 0 && kb <= sqg.kmax + 1) Ek_err_ben[kb] += 0.5 * d.norm2() / E_cur;
                }
            }
            double rsc = std::sqrt(E_ben0 / (E_cur + 1e-300));
            for (int id = 0; id < cfg.N * cfg.N; ++id) {
                if (sqg.dealias_mask[id]) th2_hat[id] = th_hat[id] + (th2_hat[id] - th_hat[id]) * rsc;
                else th2_hat[id] = {0.0, 0.0};
            }
        }

        if (s % sf_every == 0) {
            auto d = sqg.compute_global_diag(th_hat);
            sum_E += d.E; sum_H += d.H; sum_eps += d.eps; sum_gam += d.gamma;
            sum_tf2 += d.th_f2; sum_tfpf += d.th_f_psif; sum_umax += d.u_max;
            ++n_gdiag;
            sf_accum.accumulate(sqg, sqg.work_th, sqg.work_u);
            std::vector<double> Ek, Pi;
            sqg.compute_spectrum(th_hat, Ek);
            sqg.compute_flux(th_hat, Pi);
            for (size_t k = 0; k < Ek.size(); ++k) { Ek_avg[k] += Ek[k]; Pi_avg[k] += Pi[k]; }
            ++n_spec;
        }
    }

    double E_mean = sum_E / n_gdiag, H_mean = sum_H / n_gdiag;
    double eps_mean = sum_eps / n_gdiag, gam_mean = sum_gam / n_gdiag;
    double tf2_mean = sum_tf2 / n_gdiag, tfpf_mean = sum_tfpf / n_gdiag;
    double k_alpha = tf2_mean / tfpf_mean, k_nu = eps_mean / gam_mean;
    double ell_nu = TWO_PI / k_nu;
    double k_eta = std::pow(eps_mean / (cfg.nu * cfg.nu * cfg.nu), 0.25);
    double eta_K = 1.0 / k_eta, tau_eta = std::sqrt(cfg.nu / eps_mean);
    double ell_I = TWO_PI / sqg.k_I_exact;
    double tau_I = std::pow(eps_mean, -1.0 / 3.0) * std::pow(sqg.k_I_exact, -2.0 / 3.0);
    double Re_vbt = ell_I * std::sqrt(tf2_mean) / cfg.nu;
    double Re_f = std::pow(eps_mean, 1.0 / 3.0) * std::pow(ell_I, 4.0 / 3.0) / cfg.nu;

    double lam_E = 0.0, lam_L = 0.0, var_E = 0.0;
    if (!ftle_E_series.empty()) {
        for (double v : ftle_E_series) lam_E += v;
        lam_E /= ftle_E_series.size();
        for (double v : ftle_L_series) lam_L += v;
        lam_L /= ftle_L_series.size();
        for (double v : ftle_E_series) var_E += (v - lam_E) * (v - lam_E);
        var_E = (var_E / ftle_E_series.size()) * ben_tau;
    }
    std::cout << "  Stationary stats: E=" << E_mean << " eps=" << eps_mean
              << " alpha*thf2=" << cfg.alpha * tf2_mean
              << " balance=" << (eps_mean + cfg.alpha * tf2_mean) / cfg.I_inj
              << " Re_VBT=" << Re_vbt << " Re_f=" << Re_f << "\n"
              << "  Scales: k_nu=" << k_nu << " ell_nu=" << ell_nu
              << " eta_K=" << eta_K << " kmax*eta_K=" << sqg.kmax * eta_K
              << " tau_eta=" << tau_eta << " tau_I=" << tau_I << "\n"
              << "  Lyapunov: lambda_E=" << lam_E << " (lam_E*tau_eta=" << lam_E * tau_eta << ")"
              << " lambda_L=" << lam_L << " (lam_L*tau_eta=" << lam_L * tau_eta << ")"
              << " ratio lam_E/lam_L=" << lam_E / (lam_L + 1e-30) << "\n" << std::flush;

    double dx = TWO_PI / cfg.N;
    sf_accum.write_csv(cfg.outdir + "/eulerian_sf.csv", dx);
    {
        std::ofstream f(cfg.outdir + "/eulerian_spec.csv");
        f << std::setprecision(10) << "k,Ek,Pi_k,Ek_err_ben\n";
        double n_b = std::max(1.0, static_cast<double>(ftle_E_series.size()));
        for (int k = 1; k <= sqg.kmax; ++k) {
            f << k << "," << Ek_avg[k] / n_spec << "," << Pi_avg[k] / n_spec << ","
              << Ek_err_ben[k] / n_b << "\n";
        }
    }
    {
        std::ofstream f(cfg.outdir + "/ftle_series.csv");
        f << std::setprecision(10) << "idx,t_rel,gamma_E,gamma_L\n";
        for (size_t i = 0; i < ftle_E_series.size(); ++i) {
            f << i << "," << (i + 1) * ben_tau << "," << ftle_E_series[i] << "," << ftle_L_series[i] << "\n";
        }
    }
    if (!cfg.ckpt_out.empty()) save_checkpoint(cfg.ckpt_out, cfg.N, th_hat);

    // ========================================================================
    // Phase 3: Multi-Release Massive Equilateral Triplet Dispersion Campaign
    // ========================================================================
    if (cfg.n_releases > 0 && cfg.n_trip_per_size > 0) {
        std::cout << "--- Phase 3: Equilateral Triplet Dispersion (" << cfg.n_releases
                  << " releases x 6 sizes x " << cfg.n_trip_per_size << " triplets) ---\n" << std::flush;
        const std::array<double, 6> mult_dx = {0.5, 1.0, 2.0, 4.0, 8.0, 16.0};
        std::array<double, 6> l0_list;
        for (int s = 0; s < 6; ++s) l0_list[s] = mult_dx[s] * dx;

        const int NSZ = 6, NT = cfg.n_trip_per_size, TOTAL_TRIPS = NSZ * NT;
        int n_trip_steps = static_cast<int>(std::round(cfg.T_trip / cfg.dt));
        std::vector<int> sample_steps;
        for (int k : {1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128}) {
            if (k <= n_trip_steps) sample_steps.push_back(k);
        }
        double cur = 160.0;
        while (static_cast<int>(std::round(cur)) <= n_trip_steps) {
            int st = static_cast<int>(std::round(cur));
            if (sample_steps.empty() || st > sample_steps.back()) sample_steps.push_back(st);
            cur *= 1.15;
        }
        if (sample_steps.empty() || sample_steps.back() != n_trip_steps) sample_steps.push_back(n_trip_steps);
        const int NTIMES = static_cast<int>(sample_steps.size());

        std::array<double, 6> hist_t_targets = {0.05, 0.15, 0.4, 1.0, 2.5, cfg.T_trip};
        std::array<int, 6> hist_steps;
        for (int h = 0; h < 6; ++h) {
            hist_steps[h] = std::max(1, std::min(n_trip_steps, static_cast<int>(std::round(hist_t_targets[h] / cfg.dt))));
        }

        struct MomAcc {
            double S1=0, S2=0, S3=0, Rhalf=0, R3=0, lnS=0, lnS2=0;
            double chi1=0, chi2=0, z1=0, z2=0, p_col05=0, p_col10=0;
            double one_minus_chi=0, one_minus_chi2=0, cov_lnS_chi=0;
            long long cnt=0;
        };
        std::vector<std::vector<MomAcc>> mom(NSZ, std::vector<MomAcc>(NTIMES));

        constexpr int NB_CHI = 50, NB_LNS = 90;
        const double LNS_MIN = -16.0, LNS_MAX = 4.0;
        std::vector<long long> hist_chi(NSZ * 6 * NB_CHI, 0);
        std::vector<long long> hist_z(NSZ * 6 * NB_CHI, 0);
        std::vector<long long> hist_lns(NSZ * 6 * NB_LNS, 0);

        const double GAM_FSLE = std::sqrt(2.0);
        std::vector<double> R_thresh;
        for (double r = 0.75 * dx; r <= 2.5; r *= GAM_FSLE) R_thresh.push_back(r);
        const int NTH = static_cast<int>(R_thresh.size());
        std::vector<std::vector<double>> exit_tau_sum(NSZ, std::vector<double>(NTH, 0.0));
        std::vector<std::vector<double>> exit_tau2_sum(NSZ, std::vector<double>(NTH, 0.0));
        std::vector<std::vector<double>> exit_t_abs_sum(NSZ, std::vector<double>(NTH, 0.0));
        std::vector<std::vector<double>> exit_chi_sum(NSZ, std::vector<double>(NTH, 0.0));
        std::vector<std::vector<double>> exit_chi2_sum(NSZ, std::vector<double>(NTH, 0.0));
        std::vector<std::vector<double>> exit_z_sum(NSZ, std::vector<double>(NTH, 0.0));
        std::vector<std::vector<long long>> exit_cnt(NSZ, std::vector<long long>(NTH, 0));
        std::vector<std::vector<long long>> exit_tau_cnt(NSZ, std::vector<long long>(NTH, 0));
        std::vector<long long> exit_chi_hist(NSZ * NTH * NB_CHI, 0);

        SQGSolver::ParticleSet pts;
        pts.resize(static_cast<size_t>(TOTAL_TRIPS) * 3);
        int n_decorr = std::max(1, static_cast<int>(std::round(1.5 * tau_I / cfg.dt)));

        for (int rel = 0; rel < cfg.n_releases; ++rel) {
            if (rel > 0) {
                for (int s = 0; s < n_decorr; ++s) {
                    sqg.sample_forcing(rng, df_vals);
                    sqg.step_field(th_hat, &df_vals);
                }
            }
            for (int sz = 0; sz < NSZ; ++sz) {
                double a0 = l0_list[sz] / std::sqrt(3.0);
                for (int j = 0; j < NT; ++j) {
                    double xc = U2pi(rng), yc = U2pi(rng), phi = U2pi(rng);
                    size_t base = static_cast<size_t>(sz * NT + j) * 3;
                    for (int v = 0; v < 3; ++v) {
                        double ang = phi + v * (TWO_PI / 3.0);
                        pts.x[base + v] = xc + a0 * std::cos(ang);
                        pts.y[base + v] = yc + a0 * std::sin(ang);
                    }
                }
            }

            std::vector<int> next_th(TOTAL_TRIPS, 0);
            std::vector<double> prev_cross_t(TOTAL_TRIPS, -1.0);
            for (int sz = 0; sz < NSZ; ++sz) {
                int k0 = 0;
                while (k0 < NTH && R_thresh[k0] <= l0_list[sz] * 1.0001) ++k0;
                for (int j = 0; j < NT; ++j) next_th[sz * NT + j] = k0;
            }

            int ptr_sample = 0;
            for (int s = 1; s <= n_trip_steps; ++s) {
                double t_now = s * cfg.dt;
                sqg.sample_forcing(rng, df_vals);
                sqg.step_field_and_particles(th_hat, &df_vals, &pts, nullptr);

                bool check_fsle = (s <= 400) || (s % 4 == 0);
                if (check_fsle) {
                    for (int sz = 0; sz < NSZ; ++sz) {
                        for (int j = 0; j < NT; ++j) {
                            int tid = sz * NT + j;
                            int k = next_th[tid];
                            if (k >= NTH) continue;
                            size_t base = static_cast<size_t>(tid) * 3;
                            auto g = compute_triplet_geom(pts.x[base], pts.y[base],
                                                          pts.x[base+1], pts.y[base+1],
                                                          pts.x[base+2], pts.y[base+2]);
                            while (k < NTH && g.R_rms >= R_thresh[k]) {
                                exit_t_abs_sum[sz][k] += t_now;
                                exit_chi_sum[sz][k] += g.chi;
                                exit_chi2_sum[sz][k] += g.chi * g.chi;
                                exit_z_sum[sz][k] += g.z;
                                exit_cnt[sz][k] += 1;
                                int b = std::min(NB_CHI - 1, std::max(0, static_cast<int>(g.chi * NB_CHI)));
                                exit_chi_hist[(sz * NTH + k) * NB_CHI + b] += 1;
                                if (prev_cross_t[tid] >= 0.0 && k > 0) {
                                    double dtau = t_now - prev_cross_t[tid];
                                    exit_tau_sum[sz][k - 1] += dtau;
                                    exit_tau2_sum[sz][k - 1] += dtau * dtau;
                                    exit_tau_cnt[sz][k - 1] += 1;
                                }
                                prev_cross_t[tid] = t_now;
                                ++k;
                            }
                            next_th[tid] = k;
                        }
                    }
                }

                if (ptr_sample < NTIMES && s == sample_steps[ptr_sample]) {
                    for (int sz = 0; sz < NSZ; ++sz) {
                        MomAcc& acc = mom[sz][ptr_sample];
                        for (int j = 0; j < NT; ++j) {
                            size_t base = static_cast<size_t>(sz * NT + j) * 3;
                            auto g = compute_triplet_geom(pts.x[base], pts.y[base],
                                                          pts.x[base+1], pts.y[base+1],
                                                          pts.x[base+2], pts.y[base+2]);
                            double lns = std::log(std::max(g.S, 1e-30));
                            acc.S1 += g.S; acc.S2 += g.S*g.S; acc.S3 += g.S*g.S*g.S;
                            acc.Rhalf += std::sqrt(g.S); acc.R3 += g.S*std::sqrt(g.S);
                            acc.lnS += lns; acc.lnS2 += lns*lns;
                            acc.chi1 += g.chi; acc.chi2 += g.chi*g.chi;
                            acc.z1 += g.z; acc.z2 += g.z*g.z;
                            if (g.chi < 0.05) acc.p_col05 += 1.0;
                            if (g.chi < 0.10) acc.p_col10 += 1.0;
                            double omc = 1.0 - g.chi;
                            acc.one_minus_chi += omc; acc.one_minus_chi2 += omc*omc;
                            acc.cov_lnS_chi += lns * g.chi;
                            acc.cnt += 1;
                        }
                    }
                    ++ptr_sample;
                }

                for (int h = 0; h < 6; ++h) {
                    if (s == hist_steps[h]) {
                        for (int sz = 0; sz < NSZ; ++sz) {
                            for (int j = 0; j < NT; ++j) {
                                size_t base = static_cast<size_t>(sz * NT + j) * 3;
                                auto g = compute_triplet_geom(pts.x[base], pts.y[base],
                                                              pts.x[base+1], pts.y[base+1],
                                                              pts.x[base+2], pts.y[base+2]);
                                int bc = std::min(NB_CHI - 1, std::max(0, static_cast<int>(g.chi * NB_CHI)));
                                int bz = std::min(NB_CHI - 1, std::max(0, static_cast<int>(g.z * NB_CHI)));
                                double lns = std::log(std::max(g.S, 1e-30));
                                int bs = static_cast<int>((lns - LNS_MIN) / (LNS_MAX - LNS_MIN) * NB_LNS);
                                bs = std::min(NB_LNS - 1, std::max(0, bs));
                                hist_chi[(sz * 6 + h) * NB_CHI + bc] += 1;
                                hist_z[(sz * 6 + h) * NB_CHI + bz] += 1;
                                hist_lns[(sz * 6 + h) * NB_LNS + bs] += 1;
                            }
                        }
                    }
                }
            }
            std::cout << "  Completed triplet release " << (rel + 1) << "/" << cfg.n_releases << "\n" << std::flush;
        }

        {
            std::ofstream f(cfg.outdir + "/triplet_moments.csv");
            f << std::setprecision(10)
              << "size_idx,l0,S0,t,S1,S2,S3,Rhalf,R3,lnS_mean,lnS_var,"
              << "chi_mean,chi_var,z_mean,z_var,p_col05,p_col10,omc_mean,omc2_mean,corr_lnS_chi\n";
            for (int sz = 0; sz < NSZ; ++sz) {
                double S0 = l0_list[sz] * l0_list[sz] / 3.0;
                for (int ti = 0; ti < NTIMES; ++ti) {
                    const auto& a = mom[sz][ti];
                    double inv = 1.0 / std::max(1LL, a.cnt);
                    double lns_m = a.lnS * inv, lns_v = std::max(0.0, a.lnS2 * inv - lns_m * lns_m);
                    double chi_m = a.chi1 * inv, chi_v = std::max(0.0, a.chi2 * inv - chi_m * chi_m);
                    double z_m = a.z1 * inv, z_v = std::max(0.0, a.z2 * inv - z_m * z_m);
                    double cov = a.cov_lnS_chi * inv - lns_m * chi_m;
                    double corr = (lns_v > 1e-20 && chi_v > 1e-20) ? cov / std::sqrt(lns_v * chi_v) : 0.0;
                    f << sz << "," << l0_list[sz] << "," << S0 << "," << sample_steps[ti] * cfg.dt << ","
                      << a.S1*inv << "," << a.S2*inv << "," << a.S3*inv << ","
                      << a.Rhalf*inv << "," << a.R3*inv << "," << lns_m << "," << lns_v << ","
                      << chi_m << "," << chi_v << "," << z_m << "," << z_v << ","
                      << a.p_col05*inv << "," << a.p_col10*inv << ","
                      << a.one_minus_chi*inv << "," << a.one_minus_chi2*inv << "," << corr << "\n";
                }
            }
        }
        {
            std::ofstream f(cfg.outdir + "/triplet_hist_shape.csv");
            f << std::setprecision(10) << "size_idx,l0,snap_idx,t,bin,chi_mid,p_chi,p_z\n";
            double dchi = 1.0 / NB_CHI;
            for (int sz = 0; sz < NSZ; ++sz) {
                for (int h = 0; h < 6; ++h) {
                    long long tot = 0;
                    for (int b = 0; b < NB_CHI; ++b) tot += hist_chi[(sz * 6 + h) * NB_CHI + b];
                    double inv = 1.0 / (std::max(1LL, tot) * dchi);
                    for (int b = 0; b < NB_CHI; ++b) {
                        f << sz << "," << l0_list[sz] << "," << h << "," << hist_steps[h] * cfg.dt << ","
                          << b << "," << (b + 0.5) * dchi << ","
                          << hist_chi[(sz * 6 + h) * NB_CHI + b] * inv << ","
                          << hist_z[(sz * 6 + h) * NB_CHI + b] * inv << "\n";
                    }
                }
            }
        }
        {
            std::ofstream f(cfg.outdir + "/triplet_hist_lns.csv");
            f << std::setprecision(10) << "size_idx,l0,snap_idx,t,bin,lns_mid,p_lns\n";
            double dlns = (LNS_MAX - LNS_MIN) / NB_LNS;
            for (int sz = 0; sz < NSZ; ++sz) {
                for (int h = 0; h < 6; ++h) {
                    long long tot = 0;
                    for (int b = 0; b < NB_LNS; ++b) tot += hist_lns[(sz * 6 + h) * NB_LNS + b];
                    double inv = 1.0 / (std::max(1LL, tot) * dlns);
                    for (int b = 0; b < NB_LNS; ++b) {
                        f << sz << "," << l0_list[sz] << "," << h << "," << hist_steps[h] * cfg.dt << ","
                          << b << "," << LNS_MIN + (b + 0.5) * dlns << ","
                          << hist_lns[(sz * 6 + h) * NB_LNS + b] * inv << "\n";
                    }
                }
            }
        }
        {
            std::ofstream f(cfg.outdir + "/triplet_fsle.csv");
            f << std::setprecision(10)
              << "size_idx,l0,k_idx,R_thresh,R_next,cnt_cross,t_abs_mean,chi_mean,chi_var,z_mean,"
              << "cnt_tau,tau_mean,tau_std,fsle\n";
            for (int sz = 0; sz < NSZ; ++sz) {
                for (int k = 0; k < NTH; ++k) {
                    long long cc = exit_cnt[sz][k], ct = exit_tau_cnt[sz][k];
                    double tabs = (cc > 0) ? exit_t_abs_sum[sz][k] / cc : 0.0;
                    double chim = (cc > 0) ? exit_chi_sum[sz][k] / cc : 0.0;
                    double chiv = (cc > 0) ? std::max(0.0, exit_chi2_sum[sz][k] / cc - chim * chim) : 0.0;
                    double zm = (cc > 0) ? exit_z_sum[sz][k] / cc : 0.0;
                    double taum = (ct > 0) ? exit_tau_sum[sz][k] / ct : 0.0;
                    double taus = (ct > 0) ? std::sqrt(std::max(0.0, exit_tau2_sum[sz][k] / ct - taum * taum)) : 0.0;
                    double fsle = (taum > 1e-12) ? std::log(GAM_FSLE) / taum : 0.0;
                    double rnext = (k + 1 < NTH) ? R_thresh[k + 1] : R_thresh[k] * GAM_FSLE;
                    f << sz << "," << l0_list[sz] << "," << k << "," << R_thresh[k] << "," << rnext << ","
                      << cc << "," << tabs << "," << chim << "," << chiv << "," << zm << ","
                      << ct << "," << taum << "," << taus << "," << fsle << "\n";
                }
            }
        }
        {
            std::ofstream f(cfg.outdir + "/triplet_exit_chi_hist.csv");
            f << std::setprecision(10) << "size_idx,k_idx,R_thresh,bin,chi_mid,p_chi\n";
            double dchi = 1.0 / NB_CHI;
            for (int sz = 0; sz < NSZ; ++sz) {
                for (int k = 0; k < NTH; ++k) {
                    long long tot = exit_cnt[sz][k];
                    if (tot < 500) continue;
                    double inv = 1.0 / (tot * dchi);
                    for (int b = 0; b < NB_CHI; ++b) {
                        f << sz << "," << k << "," << R_thresh[k] << "," << b << ","
                          << (b + 0.5) * dchi << ","
                          << exit_chi_hist[(sz * NTH + k) * NB_CHI + b] * inv << "\n";
                    }
                }
            }
        }
    }

    // ========================================================================
    // Phase 4: Shared-Forcing Nonlinear Twin Eulerian vs Lagrangian Predictability
    // ========================================================================
    if (cfg.n_twin_runs > 0) {
        std::cout << "--- Phase 4: Shared-Forcing Twin Predictability (" << cfg.n_twin_runs
                  << " realizations, T=" << cfg.T_twin << ", E_d0=" << cfg.E_delta0 << ") ---\n" << std::flush;
        int n_twin_steps = static_cast<int>(std::round(cfg.T_twin / cfg.dt));
        int diag_every = std::max(1, static_cast<int>(std::round(0.05 / cfg.dt)));
        int n_diags = n_twin_steps / diag_every;
        int n_decorr = std::max(1, static_cast<int>(std::round(1.5 * tau_I / cfg.dt)));

        const size_t N_TWIN_PTS = 10000, N_INTR_PAIRS = 10000;
        const double r0_intr = dx;

        const double GAM_P = std::sqrt(2.0);
        std::vector<double> d_thresh;
        for (double r = 1e-4; r <= 2.5; r *= GAM_P) d_thresh.push_back(r);
        const int NDTH = static_cast<int>(d_thresh.size());

        std::vector<double> avg_Ed(n_diags + 1, 0.0), avg_E1(n_diags + 1, 0.0);
        std::vector<double> avg_kE50(n_diags + 1, 0.0), avg_kE_int(n_diags + 1, 0.0);
        std::vector<double> avg_d2_twin(n_diags + 1, 0.0), avg_lnd_twin(n_diags + 1, 0.0);
        std::vector<double> avg_d2_intr(n_diags + 1, 0.0), avg_lnd_intr(n_diags + 1, 0.0);
        std::vector<std::vector<double>> avg_DE_ell(n_diags + 1, std::vector<double>(sf_accum.lags.size(), 0.0));

        std::vector<double> twin_tau_sum(NDTH, 0.0), twin_tabs_sum(NDTH, 0.0);
        std::vector<long long> twin_tau_cnt(NDTH, 0), twin_cnt(NDTH, 0);
        std::vector<double> intr_tau_sum(NDTH, 0.0), intr_tabs_sum(NDTH, 0.0);
        std::vector<long long> intr_tau_cnt(NDTH, 0), intr_cnt(NDTH, 0);

        std::vector<double> te25_sum(sf_accum.lags.size(), 0.0), te50_sum(sf_accum.lags.size(), 0.0), te75_sum(sf_accum.lags.size(), 0.0);
        std::vector<int> te25_cnt(sf_accum.lags.size(), 0), te50_cnt(sf_accum.lags.size(), 0), te75_cnt(sf_accum.lags.size(), 0);
        std::vector<double> eul_k50_cross_sum(NDTH, 0.0);
        std::vector<int> eul_k50_cross_cnt(NDTH, 0);

        std::vector<Cplx> th1(cfg.N * cfg.N), th2(cfg.N * cfg.N), dth_init;
        SQGSolver::ParticleSet pts1, pts2;
        pts1.resize(N_TWIN_PTS + 2 * N_INTR_PAIRS);
        pts2.resize(N_TWIN_PTS);

        for (int run = 0; run < cfg.n_twin_runs; ++run) {
            if (run > 0) {
                for (int s = 0; s < n_decorr; ++s) {
                    sqg.sample_forcing(rng, df_vals);
                    sqg.step_field(th_hat, &df_vals);
                }
            }
            th1 = th_hat;
            init_perturbation(sqg, dth_init, cfg.E_delta0, cfg.k_pert_frac, cfg.localized_pert, cfg.sigma_loc, rng);
            for (int id = 0; id < cfg.N * cfg.N; ++id) th2[id] = th1[id] + dth_init[id] * sqrt2;

            for (size_t p = 0; p < N_TWIN_PTS; ++p) {
                double x0 = U2pi(rng), y0 = U2pi(rng);
                pts1.x[p] = pts2.x[p] = x0; pts1.y[p] = pts2.y[p] = y0;
            }
            for (size_t p = 0; p < N_INTR_PAIRS; ++p) {
                double x0 = U2pi(rng), y0 = U2pi(rng), ang = U2pi(rng);
                size_t i1 = N_TWIN_PTS + 2 * p, i2 = i1 + 1;
                pts1.x[i1] = x0; pts1.y[i1] = y0;
                pts1.x[i2] = x0 + r0_intr * std::cos(ang); pts1.y[i2] = y0 + r0_intr * std::sin(ang);
            }

            std::vector<int> twin_next(N_TWIN_PTS, 0), intr_next(N_INTR_PAIRS, 0);
            std::vector<double> twin_prev_t(N_TWIN_PTS, -1.0), intr_prev_t(N_INTR_PAIRS, -1.0);
            int k0_intr = 0;
            while (k0_intr < NDTH && d_thresh[k0_intr] <= r0_intr * 1.0001) ++k0_intr;
            std::fill(intr_next.begin(), intr_next.end(), k0_intr);

            std::vector<uint8_t> hit25(sf_accum.lags.size(), 0), hit50(sf_accum.lags.size(), 0), hit75(sf_accum.lags.size(), 0);
            std::vector<uint8_t> hit_kE(NDTH, 0);

            auto record_diag = [&](int di, double t_now) {
                std::vector<Cplx> dth_hat(cfg.N * cfg.N);
                double Ed = 0.0, E1 = 0.0;
                for (int id = 0; id < cfg.N * cfg.N; ++id) {
                    if (sqg.dealias_mask[id]) {
                        Cplx d = (th2[id] - th1[id]) * (1.0 / sqrt2);
                        dth_hat[id] = d;
                        Ed += 0.5 * d.norm2();
                        E1 += 0.5 * th1[id].norm2();
                    } else dth_hat[id] = {0.0, 0.0};
                }
                avg_Ed[di] += Ed; avg_E1[di] += E1;

                std::vector<double> Ek1, Ekd;
                sqg.compute_spectrum(th1, Ek1);
                sqg.compute_spectrum(dth_hat, Ekd);
                double kE50 = static_cast<double>(sqg.kmax);
                for (int k = 2; k <= sqg.kmax - 1; ++k) {
                    double num = Ekd[k-1] + Ekd[k] + Ekd[k+1];
                    double den = Ek1[k-1] + Ek1[k] + Ek1[k+1];
                    if (den > 1e-30 && num / den >= 0.5) { kE50 = static_cast<double>(k); break; }
                }
                double num_invk = 0.0;
                for (int k = 1; k <= sqg.kmax; ++k) num_invk += Ekd[k] / static_cast<double>(k);
                double kE_int = (num_invk > 1e-30) ? (Ed / num_invk) : static_cast<double>(sqg.kmax);
                avg_kE50[di] += kE50; avg_kE_int[di] += kE_int;

                double ell_E50 = TWO_PI / kE50;
                for (int kt = 0; kt < NDTH; ++kt) {
                    if (!hit_kE[kt] && ell_E50 >= d_thresh[kt]) {
                        hit_kE[kt] = 1; eul_k50_cross_sum[kt] += t_now; eul_k50_cross_cnt[kt] += 1;
                    }
                }

                sqg.spectral_to_physical(dth_hat);
                std::vector<double> s2_dt, s2_dp, s2_dn;
                compute_error_s2(cfg.N, sqg.work_th, sqg.work_u, sf_accum.lags, sf_accum.stride, s2_dt, s2_dp, s2_dn);
                for (size_t m = 0; m < sf_accum.lags.size(); ++m) {
                    double s2_ref = sf_accum.s2_th[m] / std::max(1, sf_accum.n_samples);
                    double de = (s2_ref > 1e-30) ? (s2_dt[m] / s2_ref) : 0.0;
                    avg_DE_ell[di][m] += de;
                    if (!hit25[m] && de >= 0.25) { hit25[m] = 1; te25_sum[m] += t_now; te25_cnt[m] += 1; }
                    if (!hit50[m] && de >= 0.50) { hit50[m] = 1; te50_sum[m] += t_now; te50_cnt[m] += 1; }
                    if (!hit75[m] && de >= 0.75) { hit75[m] = 1; te75_sum[m] += t_now; te75_cnt[m] += 1; }
                }

                double d2t = 0.0, lndt = 0.0, d2i = 0.0, lndi = 0.0;
                for (size_t p = 0; p < N_TWIN_PTS; ++p) {
                    double rx = pts2.x[p] - pts1.x[p], ry = pts2.y[p] - pts1.y[p];
                    double r2 = rx*rx + ry*ry;
                    d2t += r2; lndt += 0.5 * std::log(std::max(r2, 1e-30));
                }
                for (size_t p = 0; p < N_INTR_PAIRS; ++p) {
                    size_t i1 = N_TWIN_PTS + 2 * p, i2 = i1 + 1;
                    double rx = pts1.x[i2] - pts1.x[i1], ry = pts1.y[i2] - pts1.y[i1];
                    double r2 = rx*rx + ry*ry;
                    d2i += r2; lndi += 0.5 * std::log(std::max(r2, 1e-30));
                }
                avg_d2_twin[di] += d2t / N_TWIN_PTS; avg_lnd_twin[di] += lndt / N_TWIN_PTS;
                avg_d2_intr[di] += d2i / N_INTR_PAIRS; avg_lnd_intr[di] += lndi / N_INTR_PAIRS;
            };

            record_diag(0, 0.0);
            for (int s = 1; s <= n_twin_steps; ++s) {
                double t_now = s * cfg.dt;
                sqg.sample_forcing(rng, df_vals);
                sqg.step_field_and_particles(th1, &df_vals, &pts1, nullptr);
                sqg.step_field_and_particles(th2, &df_vals, &pts2, nullptr);

                if (s % 4 == 0) {
                    for (size_t p = 0; p < N_TWIN_PTS; ++p) {
                        int k = twin_next[p];
                        if (k >= NDTH) continue;
                        double r = std::hypot(pts2.x[p] - pts1.x[p], pts2.y[p] - pts1.y[p]);
                        while (k < NDTH && r >= d_thresh[k]) {
                            twin_tabs_sum[k] += t_now; twin_cnt[k] += 1;
                            if (twin_prev_t[p] >= 0.0 && k > 0) {
                                twin_tau_sum[k - 1] += (t_now - twin_prev_t[p]); twin_tau_cnt[k - 1] += 1;
                            }
                            twin_prev_t[p] = t_now; ++k;
                        }
                        twin_next[p] = k;
                    }
                    for (size_t p = 0; p < N_INTR_PAIRS; ++p) {
                        int k = intr_next[p];
                        if (k >= NDTH) continue;
                        size_t i1 = N_TWIN_PTS + 2 * p, i2 = i1 + 1;
                        double r = std::hypot(pts1.x[i2] - pts1.x[i1], pts1.y[i2] - pts1.y[i1]);
                        while (k < NDTH && r >= d_thresh[k]) {
                            intr_tabs_sum[k] += t_now; intr_cnt[k] += 1;
                            if (intr_prev_t[p] >= 0.0 && k > 0) {
                                intr_tau_sum[k - 1] += (t_now - intr_prev_t[p]); intr_tau_cnt[k - 1] += 1;
                            }
                            intr_prev_t[p] = t_now; ++k;
                        }
                        intr_next[p] = k;
                    }
                }
                if (s % diag_every == 0) record_diag(s / diag_every, t_now);
            }
            th_hat = th1;
            std::cout << "  Completed shared-forcing twin realization " << (run + 1) << "/" << cfg.n_twin_runs << "\n" << std::flush;
        }

        double inv_r = 1.0 / cfg.n_twin_runs;
        {
            std::ofstream f(cfg.outdir + "/twin_timeseries.csv");
            f << std::setprecision(10)
              << "t,Ed,E1,Ed_rel,kE50,ellE50,kE_int,d_rms_twin,lnd_twin,d_rms_intr,lnd_intr\n";
            for (int di = 0; di <= n_diags; ++di) {
                double ed = avg_Ed[di] * inv_r, e1 = avg_E1[di] * inv_r;
                double k50 = avg_kE50[di] * inv_r, kint = avg_kE_int[di] * inv_r;
                f << di * diag_every * cfg.dt << "," << ed << "," << e1 << "," << ed / (e1 + 1e-30) << ","
                  << k50 << "," << TWO_PI / k50 << "," << kint << ","
                  << std::sqrt(avg_d2_twin[di] * inv_r) << "," << avg_lnd_twin[di] * inv_r << ","
                  << std::sqrt(avg_d2_intr[di] * inv_r) << "," << avg_lnd_intr[di] * inv_r << "\n";
            }
        }
        {
            std::ofstream f(cfg.outdir + "/twin_eulerian_decorr_times.csv");
            f << std::setprecision(10) << "lag,ell,tE25,cnt25,tE50,cnt50,tE75,cnt75\n";
            for (size_t m = 0; m < sf_accum.lags.size(); ++m) {
                f << sf_accum.lags[m] << "," << sf_accum.lags[m] * dx << ","
                  << (te25_cnt[m] ? te25_sum[m] / te25_cnt[m] : -1.0) << "," << te25_cnt[m] << ","
                  << (te50_cnt[m] ? te50_sum[m] / te50_cnt[m] : -1.0) << "," << te50_cnt[m] << ","
                  << (te75_cnt[m] ? te75_sum[m] / te75_cnt[m] : -1.0) << "," << te75_cnt[m] << "\n";
            }
        }
        {
            std::ofstream f(cfg.outdir + "/twin_DE_matrix.csv");
            f << std::setprecision(8) << "t";
            for (size_t m = 0; m < sf_accum.lags.size(); ++m) f << ",L" << sf_accum.lags[m];
            f << "\n";
            for (int di = 0; di <= n_diags; ++di) {
                f << di * diag_every * cfg.dt;
                for (size_t m = 0; m < sf_accum.lags.size(); ++m) f << "," << avg_DE_ell[di][m] * inv_r;
                f << "\n";
            }
        }
        {
            std::ofstream f(cfg.outdir + "/twin_fsle.csv");
            f << std::setprecision(10)
              << "k_idx,d_thresh,d_next,twin_cnt,twin_tabs,twin_tau,twin_fsle,"
              << "intr_cnt,intr_tabs,intr_tau,intr_fsle,eul_k50_cnt,eul_k50_tabs\n";
            for (int k = 0; k < NDTH; ++k) {
                double dnext = (k + 1 < NDTH) ? d_thresh[k + 1] : d_thresh[k] * GAM_P;
                double tt = twin_tau_cnt[k] ? twin_tau_sum[k] / twin_tau_cnt[k] : 0.0;
                double it = intr_tau_cnt[k] ? intr_tau_sum[k] / intr_tau_cnt[k] : 0.0;
                f << k << "," << d_thresh[k] << "," << dnext << ","
                  << twin_cnt[k] << "," << (twin_cnt[k] ? twin_tabs_sum[k] / twin_cnt[k] : -1.0) << ","
                  << tt << "," << (tt > 1e-12 ? std::log(GAM_P) / tt : 0.0) << ","
                  << intr_cnt[k] << "," << (intr_cnt[k] ? intr_tabs_sum[k] / intr_cnt[k] : -1.0) << ","
                  << it << "," << (it > 1e-12 ? std::log(GAM_P) / it : 0.0) << ","
                  << eul_k50_cross_cnt[k] << "," << (eul_k50_cross_cnt[k] ? eul_k50_cross_sum[k] / eul_k50_cross_cnt[k] : -1.0) << "\n";
            }
        }
    }

    auto t_wall1 = std::chrono::steady_clock::now();
    double wall_s = std::chrono::duration<double>(t_wall1 - t_wall0).count();

    {
        std::ofstream f(cfg.outdir + "/summary.json");
        f << std::setprecision(12)
          << "{\n"
          << "  \"N\": " << cfg.N << ",\n"
          << "  \"nu\": " << cfg.nu << ",\n"
          << "  \"alpha\": " << cfg.alpha << ",\n"
          << "  \"kf\": " << cfg.kf << ",\n"
          << "  \"I_inj\": " << cfg.I_inj << ",\n"
          << "  \"dt\": " << cfg.dt << ",\n"
          << "  \"dx\": " << dx << ",\n"
          << "  \"kmax\": " << sqg.kmax << ",\n"
          << "  \"c_d_exact\": " << sqg.c_d_exact << ",\n"
          << "  \"k_I_exact\": " << sqg.k_I_exact << ",\n"
          << "  \"ell_I\": " << ell_I << ",\n"
          << "  \"E_mean\": " << E_mean << ",\n"
          << "  \"H_mean\": " << H_mean << ",\n"
          << "  \"eps_mean\": " << eps_mean << ",\n"
          << "  \"gamma_mean\": " << gam_mean << ",\n"
          << "  \"theta_f2_mean\": " << tf2_mean << ",\n"
          << "  \"alpha_theta_f2\": " << cfg.alpha * tf2_mean << ",\n"
          << "  \"energy_balance_ratio\": " << (eps_mean + cfg.alpha * tf2_mean) / cfg.I_inj << ",\n"
          << "  \"k_alpha\": " << k_alpha << ",\n"
          << "  \"k_nu\": " << k_nu << ",\n"
          << "  \"ell_nu\": " << ell_nu << ",\n"
          << "  \"k_eta\": " << k_eta << ",\n"
          << "  \"eta_K\": " << eta_K << ",\n"
          << "  \"kmax_eta_K\": " << sqg.kmax * eta_K << ",\n"
          << "  \"kmax_over_k_nu\": " << sqg.kmax / k_nu << ",\n"
          << "  \"tau_eta\": " << tau_eta << ",\n"
          << "  \"tau_I\": " << tau_I << ",\n"
          << "  \"Re_VBT\": " << Re_vbt << ",\n"
          << "  \"Re_f\": " << Re_f << ",\n"
          << "  \"lambda_E\": " << lam_E << ",\n"
          << "  \"lambda_L\": " << lam_L << ",\n"
          << "  \"lambda_E_tau_eta\": " << lam_E * tau_eta << ",\n"
          << "  \"lambda_L_tau_eta\": " << lam_L * tau_eta << ",\n"
          << "  \"lambda_E_over_lambda_L\": " << lam_E / (lam_L + 1e-30) << ",\n"
          << "  \"Omega_E_short\": " << var_E << ",\n"
          << "  \"ben_tau\": " << ben_tau << ",\n"
          << "  \"n_ben_samples\": " << ftle_E_series.size() << ",\n"
          << "  \"wall_seconds\": " << wall_s << "\n"
          << "}\n";
    }
    std::cout << "DONE in " << wall_s << " s.\n" << std::flush;
    return 0;
}

int main(int argc, char** argv) {
    Config cfg;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() -> std::string {
            if (i + 1 >= argc) { std::cerr << "Missing arg for " << a << "\n"; std::exit(1); }
            return argv[++i];
        };
        if (a == "--mode") cfg.mode = next();
        else if (a == "--outdir") cfg.outdir = next();
        else if (a == "--ckpt-in") cfg.ckpt_in = next();
        else if (a == "--ckpt-out") cfg.ckpt_out = next();
        else if (a == "--N") cfg.N = std::stoi(next());
        else if (a == "--nu") cfg.nu = std::stod(next());
        else if (a == "--alpha") cfg.alpha = std::stod(next());
        else if (a == "--kf") cfg.kf = std::stod(next());
        else if (a == "--I") cfg.I_inj = std::stod(next());
        else if (a == "--dt") cfg.dt = std::stod(next());
        else if (a == "--T-spinup") cfg.T_spinup = std::stod(next());
        else if (a == "--T-stat") cfg.T_stat = std::stod(next());
        else if (a == "--T-trip") cfg.T_trip = std::stod(next());
        else if (a == "--n-releases") cfg.n_releases = std::stoi(next());
        else if (a == "--n-trip") cfg.n_trip_per_size = std::stoi(next());
        else if (a == "--n-twin") cfg.n_twin_runs = std::stoi(next());
        else if (a == "--T-twin") cfg.T_twin = std::stod(next());
        else if (a == "--Ed0") cfg.E_delta0 = std::stod(next());
        else if (a == "--kpert") cfg.k_pert_frac = std::stod(next());
        else if (a == "--localized") cfg.localized_pert = true;
        else if (a == "--sigma-loc") cfg.sigma_loc = std::stod(next());
        else if (a == "--seed") cfg.seed = std::stoull(next());
    }
    if (cfg.mode == "selftest" || cfg.mode == "test") return run_selftest();
    return run_production(cfg);
}
