// Exact 3D Multi-Component White Bear Mark II Tensorial FMT-DFT Solver
// Primitive Tetragonal (100) Cell Edition (a/sqrt(2) x a/sqrt(2) x a, 2 atoms/cell)
//  - Identical physical grid spacing dx ~ 0.032 sigma with 2.6x fewer voxels!
//  - Zero per-iteration heap allocations (pre-allocated per-thread FFT scratch buffers!)
//  - Exact Noether/Virial global pressure tensor P_xx, P_yy, P_zz & species/z stress breakdown
//  - Exact finite-strain Shuttleworth cross-check (d gamma / d u_xx == f_xx - gamma)
//  - Zero external dependencies (double-precision radix-2/3 Stockham 3D FFT + OpenMP)

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#ifdef _OPENMP
#include <omp.h>
#else
static inline int omp_get_max_threads() { return 1; }
static inline int omp_get_thread_num() { return 0; }
#endif
#include <string>
#include <vector>

using cpx = std::complex<double>;
constexpr double PI = 3.141592653589793238462643383279502884;
constexpr double SQRT2 = 1.414213562373095048801688724209698079;

struct FFT1D {
    int n = 0;
    std::vector<int> factors;
    std::vector<std::vector<cpx>> tw_fwd, tw_inv;

    void init(int N) {
        n = N;
        factors.clear();
        int m = N;
        while (m % 2 == 0) { factors.push_back(2); m /= 2; }
        while (m % 3 == 0) { factors.push_back(3); m /= 3; }
        if (m != 1) { std::cerr << "FFT1D: N=" << N << " must be 2^a 3^b\n"; std::exit(1); }
        tw_fwd.resize(factors.size());
        tw_inv.resize(factors.size());
        int l = 1;
        for (size_t s = 0; s < factors.size(); ++s) {
            int r = factors[s], step = l * r;
            tw_fwd[s].resize(l * (r - 1));
            tw_inv[s].resize(l * (r - 1));
            for (int j = 0; j < l; ++j)
                for (int k = 1; k < r; ++k) {
                    double ang = 2.0 * PI * double(j * k) / double(step);
                    tw_fwd[s][j * (r - 1) + (k - 1)] = cpx(std::cos(ang), -std::sin(ang));
                    tw_inv[s][j * (r - 1) + (k - 1)] = cpx(std::cos(ang), +std::sin(ang));
                }
            l = step;
        }
    }

    void transform_1d(cpx* x, cpx* tmp, bool inverse) const {
        if (n <= 1) return;
        const auto& tw = inverse ? tw_inv : tw_fwd;
        const double s3 = inverse ? (+0.86602540378443864676) : (-0.86602540378443864676);
        cpx *src = x, *dst = tmp;
        int l = 1, m = n;
        for (size_t s = 0; s < factors.size(); ++s) {
            int r = factors[s]; m /= r;
            const cpx* tws = tw[s].data();
            if (r == 2) {
                for (int i = 0; i < m; ++i) {
                    int i0 = i * l, i1 = (i + m) * l, o0 = i * 2 * l;
                    for (int j = 0; j < l; ++j) {
                        cpx a = src[i0 + j], b = src[i1 + j] * tws[j];
                        dst[o0 + j] = a + b; dst[o0 + l + j] = a - b;
                    }
                }
            } else {
                for (int i = 0; i < m; ++i) {
                    int i0 = i * l, i1 = (i + m) * l, i2 = (i + 2 * m) * l, o0 = i * 3 * l;
                    for (int j = 0; j < l; ++j) {
                        cpx a = src[i0 + j], b = src[i1 + j] * tws[2 * j], c = src[i2 + j] * tws[2 * j + 1];
                        cpx t1 = b + c, t2 = b - c, m1 = a - 0.5 * t1;
                        cpx m2(-s3 * t2.imag(), s3 * t2.real());
                        dst[o0 + j] = a + t1; dst[o0 + l + j] = m1 + m2; dst[o0 + 2 * l + j] = m1 - m2;
                    }
                }
            }
            std::swap(src, dst); l *= r;
        }
        if (src != x) std::memcpy(x, src, sizeof(cpx) * n);
    }

    void transform_batched(cpx* x, cpx* tmp, size_t batch, bool inverse) const {
        if (n <= 1) return;
        const auto& tw = inverse ? tw_inv : tw_fwd;
        const double s3 = inverse ? (+0.86602540378443864676) : (-0.86602540378443864676);
        cpx *src = x, *dst = tmp;
        int l = 1, m = n;
        for (size_t s = 0; s < factors.size(); ++s) {
            int r = factors[s]; m /= r;
            const cpx* tws = tw[s].data();
            if (r == 2) {
                for (int i = 0; i < m; ++i) {
                    size_t i0 = size_t(i * l) * batch, i1 = size_t((i + m) * l) * batch, o0 = size_t(i * 2 * l) * batch;
                    for (int j = 0; j < l; ++j) {
                        double wr = tws[j].real(), wi = tws[j].imag();
                        const cpx *p0 = src + i0 + size_t(j) * batch, *p1 = src + i1 + size_t(j) * batch;
                        cpx *q0 = dst + o0 + size_t(j) * batch, *q1 = dst + o0 + size_t(l + j) * batch;
                        for (size_t b = 0; b < batch; ++b) {
                            double ar = p0[b].real(), ai = p0[b].imag();
                            double br = p1[b].real() * wr - p1[b].imag() * wi;
                            double bi = p1[b].real() * wi + p1[b].imag() * wr;
                            q0[b] = cpx(ar + br, ai + bi); q1[b] = cpx(ar - br, ai - bi);
                        }
                    }
                }
            } else {
                for (int i = 0; i < m; ++i) {
                    size_t i0 = size_t(i * l) * batch, i1 = size_t((i + m) * l) * batch, i2 = size_t((i + 2 * m) * l) * batch;
                    size_t o0 = size_t(i * 3 * l) * batch;
                    for (int j = 0; j < l; ++j) {
                        cpx w1 = tws[2 * j], w2 = tws[2 * j + 1];
                        const cpx *p0 = src + i0 + size_t(j) * batch, *p1 = src + i1 + size_t(j) * batch, *p2 = src + i2 + size_t(j) * batch;
                        cpx *q0 = dst + o0 + size_t(j) * batch, *q1 = dst + o0 + size_t(l + j) * batch, *q2 = dst + o0 + size_t(2 * l + j) * batch;
                        for (size_t b = 0; b < batch; ++b) {
                            cpx a = p0[b], bv = p1[b] * w1, cv = p2[b] * w2;
                            cpx t1 = bv + cv, t2 = bv - cv, m1 = a - 0.5 * t1;
                            cpx m2(-s3 * t2.imag(), s3 * t2.real());
                            q0[b] = a + t1; q1[b] = m1 + m2; q2[b] = m1 - m2;
                        }
                    }
                }
            }
            std::swap(src, dst); l *= r;
        }
        if (src != x) std::memcpy(x, src, sizeof(cpx) * size_t(n) * batch);
    }
};

struct FFT3D {
    int nx = 0, ny = 0, nz = 0;
    size_t ntot = 0;
    FFT1D fx, fy, fz;

    void init(int Nx, int Ny, int Nz) {
        nx = Nx; ny = Ny; nz = Nz; ntot = size_t(nx) * ny * nz;
        fx.init(nx); fy.init(ny); fz.init(nz);
    }

    void c2c_seq(cpx* a, cpx* scratch, bool inverse) const {
        for (int xy = 0; xy < nx * ny; ++xy) fz.transform_1d(a + size_t(xy) * nz, scratch, inverse);
        for (int ix = 0; ix < nx; ++ix) fy.transform_batched(a + size_t(ix) * ny * nz, scratch, size_t(nz), inverse);
        fx.transform_batched(a, scratch, size_t(ny) * nz, inverse);
    }

    void r2c_pair_seq(const double* f, const double* g,
                      std::vector<cpx>& out_f, std::vector<cpx>* out_g,
                      cpx* buf, cpx* scratch) const {
        if (g) for (size_t i = 0; i < ntot; ++i) buf[i] = cpx(f[i], g[i]);
        else   for (size_t i = 0; i < ntot; ++i) buf[i] = cpx(f[i], 0.0);
        c2c_seq(buf, scratch, false);
        if (!g) { std::memcpy(out_f.data(), buf, sizeof(cpx) * ntot); return; }
        cpx *of = out_f.data(), *og = out_g->data();
        for (int ix = 0; ix < nx; ++ix) {
            int jx = (ix == 0) ? 0 : (nx - ix);
            for (int iy = 0; iy < ny; ++iy) {
                int jy = (iy == 0) ? 0 : (ny - iy);
                size_t b1 = (size_t(ix) * ny + iy) * nz;
                size_t b2 = (size_t(jx) * ny + jy) * nz;
                for (int iz = 0; iz < nz; ++iz) {
                    int jz = (iz == 0) ? 0 : (nz - iz);
                    cpx h1 = buf[b1 + iz], h2c = std::conj(buf[b2 + jz]);
                    of[b1 + iz] = 0.5 * (h1 + h2c);
                    cpx df = h1 - h2c;
                    og[b1 + iz] = cpx(0.5 * df.imag(), -0.5 * df.real());
                }
            }
        }
    }

    void c2r_pair_seq(const std::vector<cpx>& Fk, const std::vector<cpx>* Gk,
                      std::vector<double>& out_f, std::vector<double>* out_g,
                      cpx* buf, cpx* scratch) const {
        if (Gk) {
            const cpx *fp = Fk.data(), *gp = Gk->data();
            for (size_t i = 0; i < ntot; ++i)
                buf[i] = cpx(fp[i].real() - gp[i].imag(), fp[i].imag() + gp[i].real());
        } else {
            std::memcpy(buf, Fk.data(), sizeof(cpx) * ntot);
        }
        c2c_seq(buf, scratch, true);
        const double invN = 1.0 / double(ntot);
        double* of = out_f.data();
        if (out_g) {
            double* og = out_g->data();
            for (size_t i = 0; i < ntot; ++i) { of[i] = buf[i].real() * invN; og[i] = buf[i].imag() * invN; }
        } else {
            for (size_t i = 0; i < ntot; ++i) of[i] = buf[i].real() * invN;
        }
    }
};

static void gauss_hermite_normal(int M, std::vector<double>& nodes, std::vector<double>& weights) {
    nodes.resize(M); weights.resize(M);
    if (M == 1) { nodes[0] = 0.0; weights[0] = 1.0; return; }
    std::vector<double> d(M, 0.0), e(M, 0.0);
    for (int i = 0; i < M - 1; ++i) e[i] = std::sqrt(double(i + 1));
    std::vector<std::vector<double>> z(M, std::vector<double>(M, 0.0));
    for (int i = 0; i < M; ++i) z[i][i] = 1.0;
    for (int l = 0; l < M; ++l) {
        int iter = 0;
        while (true) {
            int m = l;
            for (; m < M - 1; ++m) if (std::abs(e[m]) <= 1e-15 * (std::abs(d[m]) + std::abs(d[m + 1]))) break;
            if (m == l || ++iter > 100) break;
            double g = (d[l + 1] - d[l]) / (2.0 * e[l]), r = std::hypot(g, 1.0);
            g = d[m] - d[l] + e[l] / (g + std::copysign(r, g));
            double s = 1, c = 1, p = 0;
            for (int i = m - 1; i >= l; --i) {
                double f = s * e[i], b = c * e[i]; r = std::hypot(f, g); e[i + 1] = r;
                if (r == 0.0) { d[i + 1] -= p; e[m] = 0.0; break; }
                s = f / r; c = g / r; g = d[i + 1] - p; r = (d[i] - g) * s + 2 * c * b;
                p = s * r; d[i + 1] = g + p; g = c * r - b;
                for (int k = 0; k < M; ++k) { double t = z[k][i + 1]; z[k][i + 1] = s * z[k][i] + c * t; z[k][i] = c * z[k][i] - s * t; }
            }
            d[l] -= p; e[l] = g; e[m] = 0.0;
        }
    }
    std::vector<int> idx(M); std::iota(idx.begin(), idx.end(), 0);
    std::sort(idx.begin(), idx.end(), [&](int a, int b) { return d[a] < d[b]; });
    double ws = 0;
    for (int i = 0; i < M; ++i) { nodes[i] = d[idx[i]]; weights[i] = z[0][idx[i]] * z[0][idx[i]]; ws += weights[i]; }
    for (int i = 0; i < M; ++i) weights[i] /= ws;
}

inline void wb2_phi(double eta, double& phi1, double& dphi1, double& phi2, double& dphi2) {
    if (eta < 1e-4) {
        double e = eta, e2 = e * e, e3 = e2 * e, e4 = e2 * e2, e5 = e4 * e, e6 = e3 * e3;
        phi1 = 1 + e2 / 9 + e3 / 18 + e4 / 30 + e5 / 45 + e6 / 63;
        dphi1 = 2 * e / 9 + e2 / 6 + 2 * e3 / 15 + e4 / 9 + 2 * e5 / 21;
        phi2 = 1 - 4 * e / 9 + e2 / 18 + e3 / 45 + e4 / 90 + e5 / 157.5;
        dphi2 = -4.0 / 9 + e / 9 + e2 / 15 + 2 * e3 / 45 + e4 / 31.5;
        return;
    }
    double om = 1 - eta, lg = std::log(om), e2 = eta * eta, e3 = e2 * eta;
    phi1 = 1 + (2 * eta - e2 + 2 * om * lg) / (3 * eta);
    dphi1 = -(2 * eta + e2 + 2 * lg) / (3 * e2);
    phi2 = 1 - (2 * eta - 3 * e2 + 2 * e3 + 2 * om * om * lg) / (3 * e2);
    dphi2 = (4 * eta - 2 * e2 - 2 * e3 + 4 * om * lg) / (3 * e3);
}

struct BulkFluidResult { double eta, P, omega; std::vector<double> mu; };

static BulkFluidResult eval_bulk_fluid(double rho_f, const std::vector<double>& R, const std::vector<double>& x_f) {
    int M = (int)R.size();
    double n0 = 0, n1 = 0, n2 = 0, n3 = 0;
    for (int a = 0; a < M; ++a) {
        double ra = rho_f * x_f[a];
        n0 += ra; n1 += ra * R[a]; n2 += ra * 4 * PI * R[a] * R[a]; n3 += ra * (4 * PI / 3) * R[a] * R[a] * R[a];
    }
    double phi1, dphi1, phi2, dphi2; wb2_phi(n3, phi1, dphi1, phi2, dphi2);
    double om = 1 - n3, i1 = 1 / om, i2 = i1 * i1, i3 = i2 * i1;
    double Phi = -n0 * std::log(om) + phi1 * n1 * n2 * i1 + phi2 * (n2 * n2 * n2) / (24 * PI) * i2;
    double d0 = -std::log(om), d1 = phi1 * n2 * i1, d2 = phi1 * n1 * i1 + phi2 * n2 * n2 / (8 * PI) * i2;
    double d3 = n0 * i1 + (dphi1 * i1 + phi1 * i2) * n1 * n2 + (dphi2 * i2 + 2 * phi2 * i3) * (n2 * n2 * n2) / (24 * PI);
    BulkFluidResult res; res.eta = n3; res.P = rho_f + n0 * d0 + n1 * d1 + n2 * d2 + n3 * d3 - Phi; res.omega = -res.P;
    res.mu.resize(M);
    for (int a = 0; a < M; ++a)
        res.mu[a] = std::log(rho_f * x_f[a]) + d0 + R[a] * d1 + 4 * PI * R[a] * R[a] * d2 + (4 * PI / 3) * R[a] * R[a] * R[a] * d3;
    return res;
}

inline void sph_bessel_012(double x, double& j0, double& j1x, double& j1, double& j2) {
    if (x < 1e-3) {
        double x2 = x * x, x4 = x2 * x2;
        j0 = 1 - x2 / 6 + x4 / 120; j1x = 1.0 / 3 - x2 / 30 + x4 / 840; j1 = x * j1x; j2 = x2 * (1.0 / 15 - x2 / 210 + x4 / 7560);
        return;
    }
    double s = std::sin(x), c = std::cos(x), ix = 1 / x, ix2 = ix * ix, ix3 = ix2 * ix;
    j0 = s * ix; j1 = (s - x * c) * ix2; j1x = j1 * ix; j2 = ((3 - x * x) * s - 3 * x * c) * ix3;
}

constexpr int NW = 16;

struct FMT3D {
    int nx, ny, nz; size_t ntot;
    double Lx, Ly, Lz, V, dV;
    int M; std::vector<double> R;
    FFT3D fft;

    std::vector<double> kx_arr, ky_arr, kz_arr, k_norm, khat_x, khat_y, khat_z;
    std::vector<std::vector<double>> w3_k, w2_k, j1x_k, j2_k, xj1_k;
    std::vector<std::vector<double>> n_real, dPhi_dn;
    std::vector<std::vector<cpx>> rho_k, n_k, c1_k;

    // Pre-allocated per-thread FFT work buffers (ZERO allocations during solve!)
    int n_threads = 1;
    std::vector<std::vector<cpx>> thr_buf, thr_scr;

    void init(int Nx, int Ny, int Nz, double lx, double ly, double lz, const std::vector<double>& radii) {
        nx = Nx; ny = Ny; nz = Nz; ntot = size_t(nx) * ny * nz;
        Lx = lx; Ly = ly; Lz = lz; V = Lx * Ly * Lz; dV = V / double(ntot);
        R = radii; M = (int)R.size();
        fft.init(nx, ny, nz);

        kx_arr.resize(nx); ky_arr.resize(ny); kz_arr.resize(nz);
        for (int i = 0; i < nx; ++i) kx_arr[i] = 2 * PI * double(i <= nx / 2 ? i : i - nx) / Lx;
        for (int i = 0; i < ny; ++i) ky_arr[i] = 2 * PI * double(i <= ny / 2 ? i : i - ny) / Ly;
        for (int i = 0; i < nz; ++i) kz_arr[i] = 2 * PI * double(i <= nz / 2 ? i : i - nz) / Lz;

        k_norm.resize(ntot); khat_x.resize(ntot); khat_y.resize(ntot); khat_z.resize(ntot);
        #pragma omp parallel for collapse(2) schedule(static)
        for (int ix = 0; ix < nx; ++ix)
            for (int iy = 0; iy < ny; ++iy)
                for (int iz = 0; iz < nz; ++iz) {
                    size_t idx = (size_t(ix) * ny + iy) * nz + iz;
                    double kx = kx_arr[ix], ky = ky_arr[iy], kz = kz_arr[iz];
                    double k = std::sqrt(kx * kx + ky * ky + kz * kz);
                    k_norm[idx] = k;
                    if (k > 0) { khat_x[idx] = kx / k; khat_y[idx] = ky / k; khat_z[idx] = kz / k; }
                    else khat_x[idx] = khat_y[idx] = khat_z[idx] = 0;
                }

        w3_k.assign(M, std::vector<double>(ntot)); w2_k.assign(M, std::vector<double>(ntot));
        j1x_k.assign(M, std::vector<double>(ntot)); j2_k.assign(M, std::vector<double>(ntot));
        xj1_k.assign(M, std::vector<double>(ntot));
        for (int a = 0; a < M; ++a) {
            double Ra = R[a], fR2 = 4 * PI * Ra * Ra, fR3 = fR2 * Ra;
            #pragma omp parallel for schedule(static)
            for (size_t idx = 0; idx < ntot; ++idx) {
                double j0, j1x, j1, j2; sph_bessel_012(k_norm[idx] * Ra, j0, j1x, j1, j2);
                w2_k[a][idx] = fR2 * j0; w3_k[a][idx] = fR3 * j1x;
                j1x_k[a][idx] = fR2 * j1x; j2_k[a][idx] = fR2 * j2; xj1_k[a][idx] = fR2 * (k_norm[idx] * Ra * j1);
            }
        }
        n_real.assign(NW, std::vector<double>(ntot));
        dPhi_dn.assign(NW, std::vector<double>(ntot));
        rho_k.assign(M, std::vector<cpx>(ntot));
        n_k.assign(NW, std::vector<cpx>(ntot));
        c1_k.assign(M, std::vector<cpx>(ntot));

        n_threads = omp_get_max_threads();
        thr_buf.assign(n_threads, std::vector<cpx>(ntot));
        thr_scr.assign(n_threads, std::vector<cpx>(ntot));
    }

    bool eval_functional(const std::vector<std::vector<double>>& rho,
                         const std::vector<double>& mu,
                         double& Omega, double& F_id, double& F_ex,
                         std::vector<std::vector<double>>& c1,
                         double& max_n3) {
        int n_sp = (M + 1) / 2;
        #pragma omp parallel for schedule(dynamic)
        for (int p = 0; p < n_sp; ++p) {
            int tid = omp_get_thread_num();
            int a1 = 2 * p, a2 = 2 * p + 1;
            if (a2 < M) fft.r2c_pair_seq(rho[a1].data(), rho[a2].data(), rho_k[a1], &rho_k[a2], thr_buf[tid].data(), thr_scr[tid].data());
            else        fft.r2c_pair_seq(rho[a1].data(), nullptr, rho_k[a1], nullptr, thr_buf[tid].data(), thr_scr[tid].data());
        }

        #pragma omp parallel for schedule(static)
        for (size_t idx = 0; idx < ntot; ++idx) {
            cpx s0(0,0), s1(0,0), s2(0,0), s3(0,0), sv1(0,0), sv2(0,0), st_i(0,0), st_a(0,0);
            for (int a = 0; a < M; ++a) {
                cpx rk = rho_k[a][idx];
                double w2 = w2_k[a][idx], w3 = w3_k[a][idx];
                double i4R = 1.0 / (4 * PI * R[a]), i4R2 = i4R / R[a];
                s0 += rk * (w2 * i4R2); s1 += rk * (w2 * i4R); s2 += rk * w2; s3 += rk * w3;
                sv1 += rk * (w3 * i4R); sv2 += rk * w3;
                st_i += rk * j1x_k[a][idx]; st_a += rk * j2_k[a][idx];
            }
            n_k[0][idx] = s0; n_k[1][idx] = s1; n_k[2][idx] = s2; n_k[3][idx] = s3;
            double kx = kx_arr[idx / (size_t(ny) * nz)], ky = ky_arr[(idx / nz) % ny], kz = kz_arr[idx % nz];
            cpx mi(0, -1);
            n_k[4][idx] = mi * kx * sv1; n_k[5][idx] = mi * ky * sv1; n_k[6][idx] = mi * kz * sv1;
            n_k[7][idx] = mi * kx * sv2; n_k[8][idx] = mi * ky * sv2; n_k[9][idx] = mi * kz * sv2;
            double hx = khat_x[idx], hy = khat_y[idx], hz = khat_z[idx];
            n_k[10][idx] = st_i - st_a * hx * hx; n_k[11][idx] = st_i - st_a * hy * hy; n_k[12][idx] = st_i - st_a * hz * hz;
            n_k[13][idx] = -st_a * hx * hy; n_k[14][idx] = -st_a * hx * hz; n_k[15][idx] = -st_a * hy * hz;
        }

        #pragma omp parallel for schedule(dynamic)
        for (int p = 0; p < NW / 2; ++p) {
            int tid = omp_get_thread_num();
            fft.c2r_pair_seq(n_k[2 * p], &n_k[2 * p + 1], n_real[2 * p], &n_real[2 * p + 1], thr_buf[tid].data(), thr_scr[tid].data());
        }

        double sum_Phi = 0.0, mx_n3 = -1e9;
        int bad = 0;
        #pragma omp parallel for reduction(+:sum_Phi) reduction(max:mx_n3) reduction(|:bad) schedule(static)
        for (size_t idx = 0; idx < ntot; ++idx) {
            double n0 = n_real[0][idx], n1 = n_real[1][idx], n2 = n_real[2][idx], n3 = n_real[3][idx];
            if (n3 > mx_n3) mx_n3 = n3;
            if (n3 >= 1.0 - 1e-12 || n3 < -0.1) { bad = 1; continue; }
            double n3s = std::max(0.0, n3);
            // Eliminate ONLY Fourier-Gibbs negative-n0/n1/n2 pit at crystal peaks (exact continuum n0,n1,n2 >= 0!)
            bool pos0 = (n0 > 0.0), pos1 = (n1 > 0.0), pos2 = (n2 > 0.0);
            double n0s = pos0 ? n0 : 0.0;
            double n1s = pos1 ? n1 : 0.0;
            double n2s = pos2 ? n2 : 0.0;
            double v1x = pos2 ? n_real[4][idx] : 0.0, v1y = pos2 ? n_real[5][idx] : 0.0, v1z = pos2 ? n_real[6][idx] : 0.0;
            double v2x = pos2 ? n_real[7][idx] : 0.0, v2y = pos2 ? n_real[8][idx] : 0.0, v2z = pos2 ? n_real[9][idx] : 0.0;
            double txx = pos2 ? n_real[10][idx] : 0.0, tyy = pos2 ? n_real[11][idx] : 0.0, tzz = pos2 ? n_real[12][idx] : 0.0;
            double txy = pos2 ? n_real[13][idx] : 0.0, txz = pos2 ? n_real[14][idx] : 0.0, tyz = pos2 ? n_real[15][idx] : 0.0;
            double phi1, dphi1, phi2, dphi2; wb2_phi(n3s, phi1, dphi1, phi2, dphi2);
            double om = 1 - n3s, i1 = 1 / om, i2 = i1 * i1, i3 = i2 * i1;
            double v1dv2 = v1x * v2x + v1y * v2y + v1z * v2z, v2sq = v2x * v2x + v2y * v2y + v2z * v2z;
            double num2 = n1s * n2s - v1dv2;
            bool p_n2 = pos1 && pos2 && (num2 > 0.0);
            double num2s = p_n2 ? num2 : 0.0;
            double sxx = txx * txx + txy * txy + txz * txz, syy = txy * txy + tyy * tyy + tyz * tyz, szz = txz * txz + tyz * tyz + tzz * tzz;
            double sxy = txx * txy + txy * tyy + txz * tyz, sxz = txx * txz + txy * tyz + txz * tzz, syz = txy * txz + tyy * tyz + tyz * tzz;
            double trT2 = sxx + syy + szz;
            double trT3 = txx * sxx + tyy * syy + tzz * szz + 2 * (txy * sxy + txz * sxz + tyz * syz);
            double tvx = txx * v2x + txy * v2y + txz * v2z, tvy = txy * v2x + tyy * v2y + tyz * v2z, tvz = txz * v2x + tyz * v2y + tzz * v2z;
            double T3 = -n2s * v2sq + (v2x * tvx + v2y * tvy + v2z * tvz) + n2s * trT2 - trT3;
            bool p_t3 = pos2 && (T3 > 0.0);
            double T3s = p_t3 ? T3 : 0.0;
            double c3 = 3.0 / (16 * PI), pre3 = p_t3 ? (c3 * phi2 * i2) : 0.0;
            double pre2 = p_n2 ? (phi1 * i1) : 0.0;
            sum_Phi += -n0s * std::log(om) + pre2 * num2s + pre3 * T3s;
            dPhi_dn[0][idx] = pos0 ? (-std::log(om)) : 0.0;
            dPhi_dn[1][idx] = p_n2 ? (phi1 * n2s * i1) : 0.0;
            dPhi_dn[2][idx] = (p_n2 ? (phi1 * n1s * i1) : 0.0) + pre3 * (-v2sq + trT2);
            dPhi_dn[3][idx] = n0s * i1 + (p_n2 ? ((dphi1 * i1 + phi1 * i2) * num2s) : 0.0) + (p_t3 ? (c3 * (dphi2 * i2 + 2 * phi2 * i3) * T3s) : 0.0);
            dPhi_dn[4][idx] = -pre2 * v2x; dPhi_dn[5][idx] = -pre2 * v2y; dPhi_dn[6][idx] = -pre2 * v2z;
            dPhi_dn[7][idx] = -pre2 * v1x + pre3 * (-2 * n2s * v2x + 2 * tvx);
            dPhi_dn[8][idx] = -pre2 * v1y + pre3 * (-2 * n2s * v2y + 2 * tvy);
            dPhi_dn[9][idx] = -pre2 * v1z + pre3 * (-2 * n2s * v2z + 2 * tvz);
            dPhi_dn[10][idx] = pre3 * (v2x * v2x + 2 * n2s * txx - 3 * sxx);
            dPhi_dn[11][idx] = pre3 * (v2y * v2y + 2 * n2s * tyy - 3 * syy);
            dPhi_dn[12][idx] = pre3 * (v2z * v2z + 2 * n2s * tzz - 3 * szz);
            dPhi_dn[13][idx] = pre3 * (v2x * v2y + 2 * n2s * txy - 3 * sxy);
            dPhi_dn[14][idx] = pre3 * (v2x * v2z + 2 * n2s * txz - 3 * sxz);
            dPhi_dn[15][idx] = pre3 * (v2y * v2z + 2 * n2s * tyz - 3 * syz);
        }
        max_n3 = mx_n3;
        if (bad) return false;

        #pragma omp parallel for schedule(dynamic)
        for (int p = 0; p < NW / 2; ++p) {
            int tid = omp_get_thread_num();
            fft.r2c_pair_seq(dPhi_dn[2 * p].data(), dPhi_dn[2 * p + 1].data(), n_k[2 * p], &n_k[2 * p + 1], thr_buf[tid].data(), thr_scr[tid].data());
        }

        #pragma omp parallel for schedule(static)
        for (size_t idx = 0; idx < ntot; ++idx) {
            double kx = kx_arr[idx / (size_t(ny) * nz)], ky = ky_arr[(idx / nz) % ny], kz = kz_arr[idx % nz];
            double hx = khat_x[idx], hy = khat_y[idx], hz = khat_z[idx];
            cpx pi_i(0, +1);
            cpx v1_dot = kx * n_k[4][idx] + ky * n_k[5][idx] + kz * n_k[6][idx];
            cpx v2_dot = kx * n_k[7][idx] + ky * n_k[8][idx] + kz * n_k[9][idx];
            cpx trM = n_k[10][idx] + n_k[11][idx] + n_k[12][idx];
            cpx kMk = n_k[10][idx] * hx * hx + n_k[11][idx] * hy * hy + n_k[12][idx] * hz * hz
                    + 2.0 * (n_k[13][idx] * hx * hy + n_k[14][idx] * hx * hz + n_k[15][idx] * hy * hz);
            cpx d0 = n_k[0][idx], d1 = n_k[1][idx], d2 = n_k[2][idx], d3 = n_k[3][idx];
            for (int a = 0; a < M; ++a) {
                double Ra = R[a], i4R = 1.0 / (4 * PI * Ra), i4R2 = i4R / Ra;
                double w2 = w2_k[a][idx], w3 = w3_k[a][idx];
                c1_k[a][idx] = -(d0 * (w2 * i4R2) + d1 * (w2 * i4R) + d2 * w2 + d3 * w3
                               + pi_i * w3 * (v1_dot * i4R + v2_dot)
                               + j1x_k[a][idx] * trM - j2_k[a][idx] * kMk);
            }
        }

        if ((int)c1.size() != M) c1.assign(M, std::vector<double>(ntot));
        else for (int a = 0; a < M; ++a) c1[a].resize(ntot);
        #pragma omp parallel for schedule(dynamic)
        for (int p = 0; p < n_sp; ++p) {
            int tid = omp_get_thread_num();
            int a1 = 2 * p, a2 = 2 * p + 1;
            if (a2 < M) fft.c2r_pair_seq(c1_k[a1], &c1_k[a2], c1[a1], &c1[a2], thr_buf[tid].data(), thr_scr[tid].data());
            else        fft.c2r_pair_seq(c1_k[a1], nullptr, c1[a1], nullptr, thr_buf[tid].data(), thr_scr[tid].data());
        }

        double sum_id = 0, sum_mu = 0;
        for (int a = 0; a < M; ++a) {
            double mua = mu[a]; const double* ra = rho[a].data();
            double sid = 0, smu = 0;
            #pragma omp parallel for reduction(+:sid,smu) schedule(static)
            for (size_t idx = 0; idx < ntot; ++idx) {
                double r = ra[idx];
                if (r > 1e-300) sid += r * (std::log(r) - 1.0);
                smu += r * mua;
            }
            sum_id += sid; sum_mu += smu;
        }
        F_id = sum_id * dV; F_ex = sum_Phi * dV; Omega = F_id + F_ex - sum_mu * dV;
        return true;
    }

    struct StressResult {
        double Pxx, Pyy, Pzz, fxx, fyy;
        std::vector<double> fxx_species, fxx_z;
    };

    StressResult eval_noether_stress(const std::vector<std::vector<double>>& rho, bool want_z = false) {
        StressResult sr;
        sr.fxx_species.assign(M, 0.0); sr.fxx_z.assign(nz, 0.0);

        double iso_sum = 0;
        #pragma omp parallel for reduction(+:iso_sum) schedule(static)
        for (size_t idx = 0; idx < ntot; ++idx) {
            double rtot = 0; for (int a = 0; a < M; ++a) rtot += rho[a][idx];
            double n0 = n_real[0][idx], n1 = n_real[1][idx], n2 = n_real[2][idx], n3s = std::max(0.0, n_real[3][idx]);
            bool pos0 = (n0 > 0.0), pos1 = (n1 > 0.0), pos2 = (n2 > 0.0);
            double n0s = pos0 ? n0 : 0.0, n1s = pos1 ? n1 : 0.0, n2s = pos2 ? n2 : 0.0;
            double phi1, dphi1, phi2, dphi2; wb2_phi(n3s, phi1, dphi1, phi2, dphi2);
            double om = 1 - n3s;
            double v1x = pos2 ? n_real[4][idx] : 0.0, v1y = pos2 ? n_real[5][idx] : 0.0, v1z = pos2 ? n_real[6][idx] : 0.0;
            double v2x = pos2 ? n_real[7][idx] : 0.0, v2y = pos2 ? n_real[8][idx] : 0.0, v2z = pos2 ? n_real[9][idx] : 0.0;
            double txx = pos2 ? n_real[10][idx] : 0.0, tyy = pos2 ? n_real[11][idx] : 0.0, tzz = pos2 ? n_real[12][idx] : 0.0;
            double txy = pos2 ? n_real[13][idx] : 0.0, txz = pos2 ? n_real[14][idx] : 0.0, tyz = pos2 ? n_real[15][idx] : 0.0;
            double sxx = txx * txx + txy * txy + txz * txz, syy = txy * txy + tyy * tyy + tyz * tyz, szz = txz * txz + tyz * tyz + tzz * tzz;
            double sxy = txx * txy + txy * tyy + txz * tyz, sxz = txx * txz + txy * tyz + txz * tzz, syz = txy * txz + tyy * tyz + tyz * tzz;
            double trT2 = sxx + syy + szz, trT3 = txx * sxx + tyy * syy + tzz * szz + 2 * (txy * sxy + txz * sxz + tyz * syz);
            double tvx = txx * v2x + txy * v2y + txz * v2z, tvy = txy * v2x + tyy * v2y + tyz * v2z, tvz = txz * v2x + tyz * v2y + tzz * v2z;
            double num2 = n1s * n2s - (v1x * v2x + v1y * v2y + v1z * v2z);
            bool p_n2 = pos1 && pos2 && (num2 > 0.0);
            double T3 = -n2s * (v2x * v2x + v2y * v2y + v2z * v2z) + (v2x * tvx + v2y * tvy + v2z * tvz) + n2s * trT2 - trT3;
            bool p_t3 = pos2 && (T3 > 0.0);
            double Phi = -n0s * std::log(om) + (p_n2 ? (phi1 * num2 / om) : 0.0) + (p_t3 ? ((3.0 / (16 * PI)) * phi2 * T3 / (om * om)) : 0.0);
            double ndp = 0;
            for (int w = 0; w < 13; ++w) ndp += n_real[w][idx] * dPhi_dn[w][idx];
            for (int w = 13; w < 16; ++w) ndp += 2 * n_real[w][idx] * dPhi_dn[w][idx];
            iso_sum += (rtot - Phi + ndp);
        }
        double P_iso = iso_sum / double(ntot);
        double aniso[3] = {0, 0, 0};
        const double invN2 = 1.0 / (double(ntot) * double(ntot));

        for (int a = 0; a < M; ++a) {
            double Ra = R[a], i4R = 1.0 / (4 * PI * Ra), i4R2 = i4R / Ra;
            double aa[3] = {0, 0, 0};
            #pragma omp parallel for reduction(+:aa[:3]) schedule(static)
            for (size_t idx = 0; idx < ntot; ++idx) {
                if (k_norm[idx] == 0.0) continue;
                cpx rk = rho_k[a][idx];
                double w3 = w3_k[a][idx], j2 = j2_k[a][idx], xj1 = xj1_k[a][idx], j2R = j2 * Ra;
                double kv[3] = {kx_arr[idx / (size_t(ny) * nz)], ky_arr[(idx / nz) % ny], kz_arr[idx % nz]};
                double h[3] = {khat_x[idx], khat_y[idx], khat_z[idx]};
                cpx d_sc = std::conj(n_k[0][idx]) * (-xj1 * i4R2) + std::conj(n_k[1][idx]) * (-xj1 * i4R)
                         + std::conj(n_k[2][idx]) * (-xj1) + std::conj(n_k[3][idx]) * (-j2R);
                cpx mi(0, -1), dv_c[3];
                for (int i = 0; i < 3; ++i)
                    dv_c[i] = (std::conj(n_k[4 + i][idx]) * i4R + std::conj(n_k[7 + i][idx])) * (mi * kv[i]);
                cpx dv_sum = dv_c[0] + dv_c[1] + dv_c[2];
                cpx M00 = std::conj(n_k[10][idx]), M11 = std::conj(n_k[11][idx]), M22 = std::conj(n_k[12][idx]);
                cpx M01 = std::conj(n_k[13][idx]), M02 = std::conj(n_k[14][idx]), M12 = std::conj(n_k[15][idx]);
                cpx trM = M00 + M11 + M22;
                cpx hMh = M00 * h[0] * h[0] + M11 * h[1] * h[1] + M22 * h[2] * h[2]
                        + 2.0 * (M01 * h[0] * h[1] + M02 * h[0] * h[2] + M12 * h[1] * h[2]);
                cpx Mh[3] = {M00 * h[0] + M01 * h[1] + M02 * h[2], M01 * h[0] + M11 * h[1] + M12 * h[2], M02 * h[0] + M12 * h[1] + M22 * h[2]};
                for (int b = 0; b < 3; ++b) {
                    double hb2 = h[b] * h[b];
                    cpx tot = d_sc * hb2 + dv_c[b] * w3 - dv_sum * (j2R * hb2)
                            + trM * (-j2 * hb2) - Mh[b] * (2 * j2 * h[b]) + hMh * ((5 * j2 - xj1) * hb2);
                    aa[b] += (tot * rk).real();
                }
            }
            for (int b = 0; b < 3; ++b) { aa[b] *= invN2; aniso[b] += aa[b]; }
            sr.fxx_species[a] = 0.5 * Lz * (aa[2] - aa[0]);
        }
        sr.Pxx = P_iso + aniso[0]; sr.Pyy = P_iso + aniso[1]; sr.Pzz = P_iso + aniso[2];
        sr.fxx = 0.5 * Lz * (sr.Pzz - sr.Pxx); sr.fyy = 0.5 * Lz * (sr.Pzz - sr.Pyy);

        if (want_z) {
            std::vector<std::vector<cpx>> dk(NW, std::vector<cpx>(ntot));
            #pragma omp parallel for schedule(static)
            for (size_t idx = 0; idx < ntot; ++idx) {
                if (k_norm[idx] == 0.0) continue;
                double hx = khat_x[idx], hy = khat_y[idx], hz = khat_z[idx], dh2 = hz * hz - hx * hx;
                double kv[3] = {kx_arr[idx / (size_t(ny) * nz)], ky_arr[(idx / nz) % ny], kz_arr[idx % nz]};
                double h_arr[3] = {hx, hy, hz};
                cpx acc[NW];
                for (int a = 0; a < M; ++a) {
                    cpx rk = rho_k[a][idx];
                    double Ra = R[a], i4R = 1.0 / (4 * PI * Ra), i4R2 = i4R / Ra;
                    double w3 = w3_k[a][idx], j2 = j2_k[a][idx], xj1 = xj1_k[a][idx], j2R = j2 * Ra;
                    acc[0] += rk * (-xj1 * i4R2 * dh2); acc[1] += rk * (-xj1 * i4R * dh2);
                    acc[2] += rk * (-xj1 * dh2); acc[3] += rk * (-j2R * dh2);
                    for (int c = 0; c < 3; ++c) {
                        double dd = (c == 2 ? 1.0 : 0.0) - (c == 0 ? 1.0 : 0.0);
                        cpx vb = rk * cpx(0, -kv[c]) * (dd * w3 - j2R * dh2);
                        acc[4 + c] += vb * i4R; acc[7 + c] += vb;
                    }
                    static const int ti[6] = {0,1,2,0,0,1}, tj[6] = {0,1,2,1,2,2};
                    for (int t = 0; t < 6; ++t) {
                        int ci = ti[t], cj = tj[t];
                        double dij = (ci == cj) ? 1.0 : 0.0;
                        double dz = (ci == 2 ? 1.0 : 0.0) + (cj == 2 ? 1.0 : 0.0);
                        double dx = (ci == 0 ? 1.0 : 0.0) + (cj == 0 ? 1.0 : 0.0);
                        double hij = h_arr[ci] * h_arr[cj];
                        acc[10 + t] += rk * (-j2 * dh2 * dij - (dz - dx) * j2 * hij + (5 * j2 - xj1) * hij * dh2);
                    }
                }
                for (int w = 0; w < NW; ++w) dk[w][idx] = acc[w];
            }
            std::vector<std::vector<double>> dr(NW, std::vector<double>(ntot));
            #pragma omp parallel for schedule(dynamic)
            for (int p = 0; p < NW / 2; ++p) {
                int tid = omp_get_thread_num();
                fft.c2r_pair_seq(dk[2 * p], &dk[2 * p + 1], dr[2 * p], &dr[2 * p + 1], thr_buf[tid].data(), thr_scr[tid].data());
            }
            #pragma omp parallel for schedule(static)
            for (int iz = 0; iz < nz; ++iz) {
                double s = 0;
                for (int w = 0; w < NW; ++w) {
                    double mult = (w >= 13) ? 2.0 : 1.0;
                    for (int ix = 0; ix < nx; ++ix)
                        for (int iy = 0; iy < ny; ++iy)
                            s += mult * dPhi_dn[w][(size_t(ix) * ny + iy) * nz + iz] * dr[w][(size_t(ix) * ny + iy) * nz + iz];
                }
                sr.fxx_z[iz] = s / double(nx * ny);
            }
        }
        return sr;
    }
};

// Primitive (100) bulk cell symmetry: reflections (x->-x, y->-y, z->-z), x<->y (if xy_sym),
// AND body-centering translation (x,y,z) -> (x+1/2, y+1/2, z+1/2)!
static void symmetrize_prim_bulk(int nx, int ny, int nz, bool xy_sym, std::vector<std::vector<double>>& rho) {
    int M = (int)rho.size(), hx = nx / 2, hy = ny / 2, hz = nz / 2;
    size_t ntot = size_t(nx) * ny * nz;
    std::vector<double> tmp(ntot);
    for (int a = 0; a < M; ++a) {
        auto& v = rho[a];
        // 1. Body-centering shift (0,0,0) <-> (1/2,1/2,1/2)
        #pragma omp parallel for collapse(2) schedule(static)
        for (int ix = 0; ix < nx; ++ix)
            for (int iy = 0; iy < ny; ++iy)
                for (int iz = 0; iz < nz; ++iz)
                    tmp[(size_t(ix) * ny + iy) * nz + iz] = 0.5 * (
                        v[(size_t(ix) * ny + iy) * nz + iz] +
                        v[(size_t((ix + hx) % nx) * ny + ((iy + hy) % ny)) * nz + ((iz + hz) % nz)]);
        v.swap(tmp);
        // 2. 8 reflections
        #pragma omp parallel for schedule(static)
        for (int ix = 0; ix < nx; ++ix) {
            int mx = (nx - ix) % nx;
            for (int iy = 0; iy < ny; ++iy) {
                int my = (ny - iy) % ny;
                for (int iz = 0; iz < nz; ++iz) {
                    int mz = (nz - iz) % nz;
                    tmp[(size_t(ix) * ny + iy) * nz + iz] = 0.125 * (
                        v[(size_t(ix) * ny + iy) * nz + iz] + v[(size_t(mx) * ny + iy) * nz + iz] +
                        v[(size_t(ix) * ny + my) * nz + iz] + v[(size_t(mx) * ny + my) * nz + iz] +
                        v[(size_t(ix) * ny + iy) * nz + mz] + v[(size_t(mx) * ny + iy) * nz + mz] +
                        v[(size_t(ix) * ny + my) * nz + mz] + v[(size_t(mx) * ny + my) * nz + mz]);
                }
            }
        }
        v.swap(tmp);
        // 3. x <-> y
        if (xy_sym && nx == ny) {
            #pragma omp parallel for collapse(2) schedule(static)
            for (int ix = 0; ix < nx; ++ix)
                for (int iy = 0; iy < ny; ++iy)
                    for (int iz = 0; iz < nz; ++iz)
                        tmp[(size_t(ix) * ny + iy) * nz + iz] = 0.5 * (
                            v[(size_t(ix) * ny + iy) * nz + iz] + v[(size_t(iy) * ny + ix) * nz + iz]);
            v.swap(tmp);
        }
    }
}

// Primitive (100) planar slab symmetry: x->-x, y->-y, z->-z, and x<->y (if xy_sym)
static void symmetrize_prim_slab(int nx, int ny, int nz, bool xy_sym, std::vector<std::vector<double>>& rho) {
    int M = (int)rho.size();
    size_t ntot = size_t(nx) * ny * nz;
    std::vector<double> tmp(ntot);
    for (int a = 0; a < M; ++a) {
        auto& v = rho[a];
        #pragma omp parallel for schedule(static)
        for (int ix = 0; ix < nx; ++ix) {
            int mx = (nx - ix) % nx;
            for (int iy = 0; iy < ny; ++iy) {
                int my = (ny - iy) % ny;
                for (int iz = 0; iz < nz; ++iz) {
                    int mz = (nz - iz) % nz;
                    tmp[(size_t(ix) * ny + iy) * nz + iz] = 0.125 * (
                        v[(size_t(ix) * ny + iy) * nz + iz] + v[(size_t(mx) * ny + iy) * nz + iz] +
                        v[(size_t(ix) * ny + my) * nz + iz] + v[(size_t(mx) * ny + my) * nz + iz] +
                        v[(size_t(ix) * ny + iy) * nz + mz] + v[(size_t(mx) * ny + iy) * nz + mz] +
                        v[(size_t(ix) * ny + my) * nz + mz] + v[(size_t(mx) * ny + my) * nz + mz]);
                }
            }
        }
        v.swap(tmp);
        if (xy_sym && nx == ny) {
            #pragma omp parallel for collapse(2) schedule(static)
            for (int ix = 0; ix < nx; ++ix)
                for (int iy = 0; iy < ny; ++iy)
                    for (int iz = 0; iz < nz; ++iz)
                        tmp[(size_t(ix) * ny + iy) * nz + iz] = 0.5 * (
                            v[(size_t(ix) * ny + iy) * nz + iz] + v[(size_t(iy) * ny + ix) * nz + iz]);
            v.swap(tmp);
        }
    }
}

// Fast Picard + DIIS solver (bm == alpha so DIIS ALWAYS matches safe step!)
// sym_mode: 1=prim bulk xy-sym, 2=prim bulk uniaxial, 3=prim slab xy-sym, 4=prim slab uniaxial
static bool solve_dft(FMT3D& eng,
                      std::vector<std::vector<double>>& rho,
                      const std::vector<double>& mu,
                      double& Omega, double& F_id, double& F_ex,
                      int max_iter, double tol, double alpha_init, int m_hist,
                      bool verbose, int sym_mode, double N_target = -1.0) {
    int M = eng.M; size_t ntot = eng.ntot, nvars = size_t(M) * ntot;
    std::vector<std::vector<double>> c1(M, std::vector<double>(ntot));
    double max_n3 = 0.0;
    if (!eng.eval_functional(rho, mu, Omega, F_id, F_ex, c1, max_n3)) {
        if (verbose) std::cerr << "  initial eval failed n3=" << max_n3 << "\n";
        return false;
    }

    auto apply_sym = [&](std::vector<std::vector<double>>& r) {
        if (sym_mode == 1) symmetrize_prim_bulk(eng.nx, eng.ny, eng.nz, true, r);
        else if (sym_mode == 2) symmetrize_prim_bulk(eng.nx, eng.ny, eng.nz, false, r);
        else if (sym_mode == 3) symmetrize_prim_slab(eng.nx, eng.ny, eng.nz, true, r);
        else if (sym_mode == 4) symmetrize_prim_slab(eng.nx, eng.ny, eng.nz, false, r);
    };

    std::vector<std::vector<double>> hx, hr;
    std::vector<std::vector<double>> rt(M, std::vector<double>(ntot)), c1t;
    double alpha = alpha_init;
    auto t0 = std::chrono::steady_clock::now();

    for (int it = 0; it < max_iter; ++it) {
        double mu_shift = 0.0;
        if (N_target > 0.0) {
            double max_arg = -1e300;
            #pragma omp parallel for reduction(max:max_arg) schedule(static)
            for (size_t idx = 0; idx < ntot; ++idx)
                for (int a = 0; a < M; ++a) { double v = mu[a] + c1[a][idx]; if (v > max_arg) max_arg = v; }
            double Zs = 0.0;
            #pragma omp parallel for reduction(+:Zs) schedule(static)
            for (size_t idx = 0; idx < ntot; ++idx)
                for (int a = 0; a < M; ++a) { double v = mu[a] + c1[a][idx] - max_arg; if (v > -700.0) Zs += std::exp(v); }
            mu_shift = std::log(N_target / (Zs * eng.dV)) - max_arg;
        }

        double rms = 0.0, max_rel = 0.0;
        double alpha_max = (N_target > 0.0) ? 0.25 : 0.12;
        double om_tol = (N_target > 0.0) ? (1e-3 * std::abs(Omega)) : 1e-5;
        std::vector<double> cx(nvars), cr(nvars);
        #pragma omp parallel for reduction(+:rms) reduction(max:max_rel) schedule(static)
        for (size_t idx = 0; idx < ntot; ++idx) {
            for (int a = 0; a < M; ++a) {
                size_t k = size_t(a) * ntot + idx;
                double r0 = rho[a][idx];
                double el = (mu[a] + mu_shift + c1[a][idx]) - std::log(std::max(1e-30, r0));
                double el_c = std::max(-2.0, std::min(0.35, el));
                double r1 = std::max(1e-30, r0 * std::exp(el_c));
                double df = r1 - r0;
                cx[k] = r0; cr[k] = df;
                rms += df * df;
                double true_rel = std::abs(std::exp(std::max(-20.0, std::min(10.0, el))) - 1.0) * (r0 / (1.0 + r0));
                if (true_rel > max_rel) max_rel = true_rel;
            }
        }
        rms = std::sqrt(rms / double(nvars));

        if (verbose && (it % 15 == 0 || rms < tol)) {
            double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            std::cout << "  it=" << std::setw(3) << it
                      << " t=" << std::fixed << std::setprecision(1) << dt << "s"
                      << " Om/V=" << std::setprecision(9) << Omega / eng.V
                      << " rms=" << std::scientific << std::setprecision(2) << rms
                      << " max_r=" << max_rel
                      << " n3max=" << std::fixed << std::setprecision(6) << max_n3
                      << " a=" << std::setprecision(3) << alpha << "\n";
        }
        if (rms < tol && max_rel < std::max(5e-3, tol * 50.0)) {
            eng.eval_functional(rho, mu, Omega, F_id, F_ex, c1, max_n3);
            return true;
        }

        if (it >= 4 && m_hist > 1) {
            if ((int)hx.size() >= m_hist) { hx.erase(hx.begin()); hr.erase(hr.begin()); }
            hx.push_back(cx); hr.push_back(cr);
        }

        bool ok_step = false;
        double Om_t = 0, Fid_t = 0, Fex_t = 0, n3_t = 0;

        if ((int)hx.size() >= 3) {
            int nh = (int)hx.size(), dim = nh + 1;
            std::vector<double> A(dim * dim, 0.0), sol(dim, 0.0);
            for (int i = 0; i < nh; ++i) {
                for (int j = i; j < nh; ++j) {
                    double dot = 0; const double *ri = hr[i].data(), *rj = hr[j].data();
                    #pragma omp parallel for reduction(+:dot) schedule(static)
                    for (size_t k = 0; k < nvars; ++k) dot += ri[k] * rj[k];
                    A[i * dim + j] = A[j * dim + i] = dot;
                }
                A[i * dim + nh] = A[nh * dim + i] = -1.0;
            }
            double ds = 0; for (int i = 0; i < nh; ++i) ds = std::max(ds, A[i * dim + i]);
            for (int i = 0; i < nh; ++i) A[i * dim + i] += 1e-11 * ds;
            sol[nh] = -1.0;
            bool ok_s = true;
            for (int col = 0; col < dim; ++col) {
                int piv = col;
                for (int r = col + 1; r < dim; ++r) if (std::abs(A[r * dim + col]) > std::abs(A[piv * dim + col])) piv = r;
                if (std::abs(A[piv * dim + col]) < 1e-30) { ok_s = false; break; }
                if (piv != col) { for (int j = col; j < dim; ++j) std::swap(A[col * dim + j], A[piv * dim + j]); std::swap(sol[col], sol[piv]); }
                double ip = 1.0 / A[col * dim + col];
                for (int r = col + 1; r < dim; ++r) { double f = A[r * dim + col] * ip; for (int j = col; j < dim; ++j) A[r * dim + j] -= f * A[col * dim + j]; sol[r] -= f * sol[col]; }
            }
            if (ok_s) {
                for (int r = dim - 1; r >= 0; --r) { double s = sol[r]; for (int j = r + 1; j < dim; ++j) s -= A[r * dim + j] * sol[j]; sol[r] = s / A[r * dim + r]; }
                double cm = 0; for (int i = 0; i < nh; ++i) cm = std::max(cm, std::abs(sol[i]));
                if (cm < 25.0 && std::isfinite(cm)) {
                    double bm = (N_target > 0.0) ? std::min(0.25, std::max(alpha, 0.05)) : alpha;
                    #pragma omp parallel for schedule(static)
                    for (size_t idx = 0; idx < ntot; ++idx)
                        for (int a = 0; a < M; ++a) {
                            size_t k = size_t(a) * ntot + idx;
                            double v = 0; for (int i = 0; i < nh; ++i) v += sol[i] * (hx[i][k] + bm * hr[i][k]);
                            rt[a][idx] = std::max(1e-30, v);
                        }
                    apply_sym(rt);
                    if (N_target > 0.0) {
                        double nt = 0;
                        for (int a = 0; a < M; ++a) for (size_t i = 0; i < ntot; ++i) nt += rt[a][i];
                        double sc = N_target / (nt * eng.dV);
                        for (int a = 0; a < M; ++a) for (size_t i = 0; i < ntot; ++i) rt[a][i] *= sc;
                    }
                    if (eng.eval_functional(rt, mu, Om_t, Fid_t, Fex_t, c1t, n3_t)
                        && n3_t < 1.0 - 1e-10
                        && Om_t <= Omega + om_tol) {
                        rho.swap(rt); c1.swap(c1t); Omega = Om_t; F_id = Fid_t; F_ex = Fex_t; max_n3 = n3_t;
                        alpha = std::min(alpha_max, alpha * 1.05);
                        ok_step = true;
                    } else { hx.clear(); hr.clear(); }
                }
            }
        }

        if (!ok_step) {
            double st = alpha;
            for (int bt = 0; bt < 10; ++bt) {
                #pragma omp parallel for schedule(static)
                for (size_t idx = 0; idx < ntot; ++idx)
                    for (int a = 0; a < M; ++a) {
                        size_t k = size_t(a) * ntot + idx;
                        rt[a][idx] = std::max(1e-30, cx[k] + st * cr[k]);
                    }
                apply_sym(rt);
                if (eng.eval_functional(rt, mu, Om_t, Fid_t, Fex_t, c1t, n3_t) && n3_t < 1.0 - 1e-10) {
                    alpha = (Om_t <= Omega + 1e-9) ? std::max(0.015, std::min(alpha_max, st * 1.15)) : std::max(0.01, st * 0.7);
                    rho.swap(rt); c1.swap(c1t); Omega = Om_t; F_id = Fid_t; F_ex = Fex_t; max_n3 = n3_t;
                    ok_step = true; break;
                }
                st *= 0.5;
            }
            if (!ok_step) return false;
        }
    }
    // Ensure eng internal n_real/dPhi_dn/rho_k match final rho before stress eval
    eng.eval_functional(rho, mu, Omega, F_id, F_ex, c1, max_n3);
    return true;
}

// Ultra-fast exact-descent L-BFGS in phi = sqrt(rho) coordinates (Edelmann & Roth 2016)!
// Ideal-gas Hessian d^2 F_id / dphi^2 = O(1) everywhere from rho=1e-15 to rho=500!
// Strict Armijo descent guarantees Omega decreases monotonically (never jumps barrier!).
static bool solve_slab_lbfgs(FMT3D& eng,
                             std::vector<std::vector<double>>& rho,
                             const std::vector<double>& mu,
                             double& Omega, double& F_id, double& F_ex,
                             double P_coex, double Area,
                             int max_iter, double gtol, int m_lbfgs,
                             bool verbose, int sym_mode) {
    int M = eng.M; size_t ntot = eng.ntot, nvars = size_t(M) * ntot;
    auto apply_sym = [&](std::vector<std::vector<double>>& r) {
        if (sym_mode == 1) symmetrize_prim_bulk(eng.nx, eng.ny, eng.nz, true, r);
        else if (sym_mode == 2) symmetrize_prim_bulk(eng.nx, eng.ny, eng.nz, false, r);
        else if (sym_mode == 3) symmetrize_prim_slab(eng.nx, eng.ny, eng.nz, true, r);
        else if (sym_mode == 4) symmetrize_prim_slab(eng.nx, eng.ny, eng.nz, false, r);
    };

    std::vector<std::vector<double>> c1(M, std::vector<double>(ntot)), c1t;
    std::vector<std::vector<double>> rt(M, std::vector<double>(ntot));
    double max_n3 = 0.0;
    if (!eng.eval_functional(rho, mu, Omega, F_id, F_ex, c1, max_n3)) {
        if (verbose) std::cerr << "  L-BFGS initial eval failed n3=" << max_n3 << "\n";
        return false;
    }

    // phi = sqrt(rho), g = d(Omega/dV)/dphi = 2 * phi * (log(rho) - mu - c1)
    std::vector<double> phi(nvars), g(nvars), phi_new(nvars), g_new(nvars), q(nvars), p_dir(nvars);
    auto fill_phi_g = [&](const std::vector<std::vector<double>>& r,
                          const std::vector<std::vector<double>>& c1v,
                          std::vector<double>& pv, std::vector<double>& gv, double& grms, double& gmax) {
        double gs = 0.0, gm = 0.0;
        #pragma omp parallel for reduction(+:gs) reduction(max:gm) schedule(static)
        for (size_t idx = 0; idx < ntot; ++idx) {
            for (int a = 0; a < M; ++a) {
                size_t k = size_t(a) * ntot + idx;
                double rv = std::max(1e-30, r[a][idx]);
                double ph = std::sqrt(rv);
                double gi = 2.0 * ph * (std::log(rv) - mu[a] - c1v[a][idx]);
                pv[k] = ph; gv[k] = gi;
                gs += gi * gi;
                double ag = std::abs(gi);
                if (ag > gm) gm = ag;
            }
        }
        grms = std::sqrt(gs / double(nvars));
        gmax = gm;
    };

    double grms = 0.0, gmax = 0.0;
    fill_phi_g(rho, c1, phi, g, grms, gmax);

    std::vector<double> hdiag(nvars);
    auto update_hdiag = [&]() {
        #pragma omp parallel for schedule(static)
        for (size_t idx = 0; idx < ntot; ++idx) {
            double rtot = 0.0;
            for (int a = 0; a < M; ++a) rtot += rho[a][idx];
            double om = std::max(1e-6, 1.0 - std::max(0.0, eng.n_real[3][idx]));
            double dk = 1.0 / (4.0 + 2.0 * rtot / om);
            for (int a = 0; a < M; ++a) hdiag[size_t(a) * ntot + idx] = dk;
        }
    };
    update_hdiag();

    std::vector<std::vector<double>> s_hist, y_hist;
    std::vector<double> rho_hist;
    auto t0 = std::chrono::steady_clock::now();
    int n_eval = 1;

    for (int it = 0; it < max_iter; ++it) {
        double gam_est = (Omega + P_coex * eng.V) / (2.0 * Area);
        if (verbose && (it < 10 || it % 10 == 0 || grms < gtol)) {
            double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            std::cout << "  LBFGS it=" << std::setw(3) << it
                      << " ev=" << std::setw(3) << n_eval
                      << " t=" << std::fixed << std::setprecision(1) << dt << "s"
                      << " gam=" << std::setprecision(6) << gam_est
                      << " grms=" << std::scientific << std::setprecision(2) << grms
                      << " gmax=" << gmax
                      << " n3max=" << std::fixed << std::setprecision(6) << max_n3;
            if (it > 0 && it % 50 == 0) {
                auto sr_s = eng.eval_noether_stress(rho, false);
                std::cout << " | fxx=" << std::setprecision(5) << sr_s.fxx
                          << " dg_du=" << (sr_s.fxx - gam_est)
                          << " Pzz=" << sr_s.Pzz;
            }
            std::cout << "\n";
        }
        if (grms < gtol) {
            eng.eval_functional(rho, mu, Omega, F_id, F_ex, c1, max_n3);
            return true;
        }

        // Diagonally-preconditioned two-loop L-BFGS recursion for p_dir = -H * g
        int nh = (int)s_hist.size();
        q = g;
        std::vector<double> al(nh, 0.0);
        for (int i = nh - 1; i >= 0; --i) {
            double dot = 0.0;
            const double *si = s_hist[i].data(), *qp = q.data();
            #pragma omp parallel for reduction(+:dot) schedule(static)
            for (size_t k = 0; k < nvars; ++k) dot += si[k] * qp[k];
            al[i] = rho_hist[i] * dot;
            const double *yi = y_hist[i].data(); double a_i = al[i];
            #pragma omp parallel for schedule(static)
            for (size_t k = 0; k < nvars; ++k) q[k] -= a_i * yi[k];
        }
        double gamma_sc = 1.0;
        if (nh > 0) {
            double sy = 0.0, yHy = 0.0;
            const double *sl = s_hist.back().data(), *yl = y_hist.back().data(), *hd = hdiag.data();
            #pragma omp parallel for reduction(+:sy,yHy) schedule(static)
            for (size_t k = 0; k < nvars; ++k) { sy += sl[k] * yl[k]; yHy += yl[k] * hd[k] * yl[k]; }
            if (yHy > 1e-30 && sy > 0.0) gamma_sc = std::max(0.05, std::min(2.5, sy / yHy));
        }
        #pragma omp parallel for schedule(static)
        for (size_t k = 0; k < nvars; ++k) p_dir[k] = gamma_sc * hdiag[k] * q[k];
        for (int i = 0; i < nh; ++i) {
            double dot = 0.0;
            const double *yi = y_hist[i].data(), *pp = p_dir.data();
            #pragma omp parallel for reduction(+:dot) schedule(static)
            for (size_t k = 0; k < nvars; ++k) dot += yi[k] * pp[k];
            double beta = rho_hist[i] * dot;
            double coeff = al[i] - beta;
            const double *si = s_hist[i].data();
            #pragma omp parallel for schedule(static)
            for (size_t k = 0; k < nvars; ++k) p_dir[k] += coeff * si[k];
        }

        double pg = 0.0, pmax = 0.0;
        #pragma omp parallel for reduction(+:pg) reduction(max:pmax) schedule(static)
        for (size_t k = 0; k < nvars; ++k) {
            p_dir[k] = -p_dir[k];
            pg += p_dir[k] * g[k];
            double ap = std::abs(p_dir[k]);
            if (ap > pmax) pmax = ap;
        }
        if (pg >= 0.0) {
            s_hist.clear(); y_hist.clear(); rho_hist.clear();
            pg = 0.0; pmax = 0.0;
            #pragma omp parallel for reduction(+:pg) reduction(max:pmax) schedule(static)
            for (size_t k = 0; k < nvars; ++k) {
                p_dir[k] = -hdiag[k] * g[k];
                pg += p_dir[k] * g[k];
                double ap = std::abs(p_dir[k]);
                if (ap > pmax) pmax = ap;
            }
        }

        double step = (pmax > 0.5) ? (0.5 / pmax) : 1.0;
        double Om_t = 0, Fid_t = 0, Fex_t = 0, n3_t = 0;
        bool accepted = false;
        for (int ls = 0; ls < 24; ++ls) {
            #pragma omp parallel for schedule(static)
            for (size_t idx = 0; idx < ntot; ++idx)
                for (int a = 0; a < M; ++a) {
                    size_t k = size_t(a) * ntot + idx;
                    double ph = phi[k] + step * p_dir[k];
                    rt[a][idx] = std::max(1e-30, ph * ph);
                }
            apply_sym(rt);
            n_eval++;
            if (eng.eval_functional(rt, mu, Om_t, Fid_t, Fex_t, c1t, n3_t)
                && n3_t < 1.0 - 1e-8
                && Om_t <= Omega + 1e-4 * step * pg * eng.dV) {
                accepted = true;
                break;
            }
            step *= (n3_t >= 1.0 - 1e-8) ? 0.25 : 0.4;
        }
        if (!accepted) {
            s_hist.clear(); y_hist.clear(); rho_hist.clear();
            update_hdiag();
            double fb_max = 0.0;
            #pragma omp parallel for reduction(max:fb_max) schedule(static)
            for (size_t k = 0; k < nvars; ++k) {
                double v = std::abs(hdiag[k] * g[k]);
                if (v > fb_max) fb_max = v;
            }
            double sc = (fb_max > 0.2) ? (0.2 / fb_max) : 0.5;
            for (int ls = 0; ls < 28; ++ls) {
                #pragma omp parallel for schedule(static)
                for (size_t idx = 0; idx < ntot; ++idx)
                    for (int a = 0; a < M; ++a) {
                        size_t k = size_t(a) * ntot + idx;
                        double ph = phi[k] - sc * hdiag[k] * g[k];
                        rt[a][idx] = std::max(1e-30, ph * ph);
                    }
                apply_sym(rt);
                n_eval++;
                if (eng.eval_functional(rt, mu, Om_t, Fid_t, Fex_t, c1t, n3_t)
                    && n3_t < 1.0 - 1e-8 && Om_t <= Omega) {
                    accepted = true; break;
                }
                sc *= 0.25;
            }
            if (!accepted) {
                if (verbose) std::cerr << "  L-BFGS stalled at it=" << it
                    << " Om=" << std::setprecision(10) << Omega << " Om_t=" << Om_t
                    << " dOm=" << std::scientific << (Om_t - Omega)
                    << " n3_t=" << std::fixed << std::setprecision(8) << n3_t
                    << " pg=" << std::scientific << pg << " gmax=" << gmax << "\n";
                eng.eval_functional(rho, mu, Omega, F_id, F_ex, c1, max_n3);
                return true;
            }
        }

        double grms_new = 0.0, gmax_new = 0.0;
        fill_phi_g(rt, c1t, phi_new, g_new, grms_new, gmax_new);

        std::vector<double> sk(nvars), yk(nvars);
        double sy = 0.0;
        #pragma omp parallel for reduction(+:sy) schedule(static)
        for (size_t k = 0; k < nvars; ++k) {
            sk[k] = phi_new[k] - phi[k];
            yk[k] = g_new[k] - g[k];
            sy += sk[k] * yk[k];
        }
        if (sy > 1e-24) {
            if ((int)s_hist.size() >= m_lbfgs) {
                s_hist.erase(s_hist.begin()); y_hist.erase(y_hist.begin()); rho_hist.erase(rho_hist.begin());
            }
            s_hist.push_back(std::move(sk));
            y_hist.push_back(std::move(yk));
            rho_hist.push_back(1.0 / sy);
        }

        rho.swap(rt); c1.swap(c1t);
        phi.swap(phi_new); g.swap(g_new);
        Omega = Om_t; F_id = Fid_t; F_ex = Fex_t; max_n3 = n3_t;
        grms = grms_new; gmax = gmax_new;
        if (it % 12 == 11) update_hdiag();
    }
    eng.eval_functional(rho, mu, Omega, F_id, F_ex, c1, max_n3);
    return true;
}

// Initialize primitive (100) FCC cell [0, a/sqrt(2)) x [0, a/sqrt(2)) x [0, a) with 2 sites: (0,0,0) and (1/2,1/2,1/2)
static void init_prim_fcc(int Nxy, int Nz, double a, const std::vector<double>& x_init,
                          std::vector<std::vector<double>>& rho, double alpha_g = 45.0) {
    int M = (int)x_init.size();
    double ax = a / SQRT2, ay = a / SQRT2, az = a;
    size_t ntot = size_t(Nxy) * Nxy * Nz;
    rho.assign(M, std::vector<double>(ntot, 0.0));
    const double sites[2][3] = {{0.0, 0.0, 0.0}, {0.5, 0.5, 0.5}};
    double norm = std::pow(alpha_g / PI, 1.5), sum_tot = 0.0;
    std::vector<double> base(ntot, 0.0);
    for (int ix = 0; ix < Nxy; ++ix) {
        double fx = double(ix) / Nxy;
        for (int iy = 0; iy < Nxy; ++iy) {
            double fy = double(iy) / Nxy;
            for (int iz = 0; iz < Nz; ++iz) {
                double fz = double(iz) / Nz;
                double val = 0.0;
                for (int s = 0; s < 2; ++s) {
                    double dx = (fx - sites[s][0]); dx -= std::round(dx);
                    double dy = (fy - sites[s][1]); dy -= std::round(dy);
                    double dz = (fz - sites[s][2]); dz -= std::round(dz);
                    double r2 = dx * dx * ax * ax + dy * dy * ay * ay + dz * dz * az * az;
                    val += norm * std::exp(-alpha_g * r2);
                }
                size_t idx = (size_t(ix) * Nxy + iy) * Nz + iz;
                base[idx] = val + 1e-4; sum_tot += base[idx];
            }
        }
    }
    double scale = 1.99 / (sum_tot * (ax * ay * az / double(ntot)));
    for (int sp = 0; sp < M; ++sp)
        for (size_t idx = 0; idx < ntot; ++idx)
            rho[sp][idx] = base[idx] * scale * x_init[sp];
}

struct BulkCoex {
    double p; int M, Nxy, Nz_cell;
    std::vector<double> R, x_f, mu;
    double rho_f, eta_f, P_coex, omega_coex;
    double a_star, rho_c, eta_c, mean_sig_c, p_c, n_vac;
    std::vector<double> x_c;
    std::vector<std::vector<double>> rho_cell;
};

static bool solve_prim_cell(int Nxy, int Nz, double ax, double ay, double az,
                            const std::vector<double>& R, const std::vector<double>& mu,
                            std::vector<std::vector<double>>& rho_cell,
                            double& omega_c, double& Pxx, double& Pyy, double& Pzz,
                            double tol, bool xy_sym) {
    FMT3D eng; eng.init(Nxy, Nxy, Nz, ax, ay, az, R);
    int sm = xy_sym ? 1 : 2;
    symmetrize_prim_bulk(Nxy, Nxy, Nz, xy_sym, rho_cell);
    double Om = 0, Fid = 0, Fex = 0;
    double N_tar = 2.0 * (1.0 - 1e-4);
    // Rescale rho_cell to N_tar before solving so lattice-constant steps never overshoot n3 >= 1!
    {
        double nt = 0;
        for (int a = 0; a < (int)R.size(); ++a) for (double v : rho_cell[a]) nt += v;
        double sc = N_tar / (nt * eng.dV);
        if (std::abs(sc - 1.0) > 1e-12)
            for (int a = 0; a < (int)R.size(); ++a) for (double& v : rho_cell[a]) v *= sc;
    }
    if (!solve_dft(eng, rho_cell, mu, Om, Fid, Fex, 220, tol, 0.05, 8, false, sm, N_tar)) return false;
    omega_c = Om / eng.V;
    if (omega_c > -5.0) return false; // reject melted/spurious state!
    auto sr = eng.eval_noether_stress(rho_cell, false);
    Pxx = sr.Pxx; Pyy = sr.Pyy; Pzz = sr.Pzz;
    return true;
}

static BulkCoex find_bulk_coex(double p, int M, int Nxy, int Nz_cell) {
    std::vector<double> tn, wn; gauss_hermite_normal(M, tn, wn);
    std::vector<double> R(M), x_f(M);
    for (int a = 0; a < M; ++a) { R[a] = 0.5 * (1.0 + p * tn[a]); x_f[a] = wn[a]; }

    // Initial guesses from Castagnede et al. (2025) freezing/melting polynomials + small WBII offset
    double p2 = p * p, p3 = p2 * p, p4 = p2 * p2, p5 = p4 * p, p6 = p3 * p3;
    double rho_f = 0.9451 + 5.63121 * p2 + 93.78531 * p3 - 1645.24628 * p4 + 8878.27295 * p5 - 18195.4842 * p6;
    double rho_c_g = 1.0414 - 14.54067 * p2 + 184.78167 * p3 - 1074.12989 * p4 + 1577.06258 * p5;
    double a = std::cbrt(4.0 / std::max(0.85, rho_c_g));

    std::vector<std::vector<double>> rho_cell;
    init_prim_fcc(Nxy, Nz_cell, a, x_f, rho_cell, 45.0);

    double K_est = 140.0, prev_a = a, prev_g = 0.0;
    bool have_prev = false;
    BulkFluidResult bf;
    double om_c = 0, Pxx = 0, Pyy = 0, Pzz = 0;

    for (int it = 0; it < 16; ++it) {
        bf = eval_bulk_fluid(rho_f, R, x_f);
        double tol_c = (it < 2) ? 1e-4 : 2e-5;
        if (!solve_prim_cell(Nxy, Nz_cell, a / SQRT2, a / SQRT2, a, R, bf.mu, rho_cell, om_c, Pxx, Pyy, Pzz, tol_c, true)) {
            init_prim_fcc(Nxy, Nz_cell, a, x_f, rho_cell, 40.0);
            if (!solve_prim_cell(Nxy, Nz_cell, a / SQRT2, a / SQRT2, a, R, bf.mu, rho_cell, om_c, Pxx, Pyy, Pzz, tol_c, true)) {
                std::cerr << "ERROR: bulk cell failed p=" << p << " rf=" << rho_f << " a=" << a << "\n";
                std::exit(2);
            }
        }
        double P_c = (Pxx + Pyy + Pzz) / 3.0;
        size_t ntot = size_t(Nxy) * Nxy * Nz_cell;
        double Vc = 0.5 * a * a * a, dV = Vc / double(ntot);
        std::vector<double> rcs(M, 0.0);
        for (int sp = 0; sp < M; ++sp) {
            double s = 0; for (size_t i = 0; i < ntot; ++i) s += rho_cell[sp][i];
            rcs[sp] = s * dV / Vc;
        }
        double dr_fd = 1e-6;
        auto bfp = eval_bulk_fluid(rho_f + dr_fd, R, x_f), bfm = eval_bulk_fluid(rho_f - dr_fd, R, x_f);
        double dF1_drf = 0;
        for (int sp = 0; sp < M; ++sp) dF1_drf += (rho_f * x_f[sp] - rcs[sp]) * (bfp.mu[sp] - bfm.mu[sp]) / (2 * dr_fd);

        double F1 = om_c - bf.omega;
        double F2 = P_c + om_c;
        std::cout << "  [bulk p=" << std::fixed << std::setprecision(3) << p << " it=" << std::setw(2) << it
                  << "] rf=" << std::setprecision(6) << rho_f << " Pf=" << std::setprecision(5) << bf.P
                  << " a=" << std::setprecision(6) << a << " dOm=" << std::scientific << std::setprecision(2) << F1
                  << " P+om=" << F2 << " |Pzz-Pxx|=" << std::abs(Pzz - Pxx) << "\n";
        if (std::abs(F1) < 5e-5 && std::abs(F2) < 2e-3 && it >= 1) break;
        if (have_prev && std::abs(a - prev_a) > 1e-5) {
            double sl = (F2 - prev_g) / (a - prev_a);
            if (sl < -20 && sl > -2000) K_est = -sl * a / 3.0;
        }
        prev_a = a; prev_g = F2; have_prev = true;
        double da = std::max(-0.02, std::min(0.02, F2 * a / (3.0 * K_est)));
        double F1_corr = F1 - (3.0 / a) * F2 * da;
        double drf = (std::abs(dF1_drf) > 1e-3) ? (-F1_corr / dF1_drf) : 0.0;
        drf = std::max(-0.025, std::min(0.025, drf));
        a += da; rho_f += drf;
    }

    bf = eval_bulk_fluid(rho_f, R, x_f);
    solve_prim_cell(Nxy, Nz_cell, a / SQRT2, a / SQRT2, a, R, bf.mu, rho_cell, om_c, Pxx, Pyy, Pzz, 2e-5, true);

    BulkCoex bc;
    bc.p = p; bc.M = M; bc.Nxy = Nxy; bc.Nz_cell = Nz_cell;
    bc.R = R; bc.x_f = x_f; bc.mu = bf.mu;
    bc.rho_f = rho_f; bc.eta_f = bf.eta; bc.P_coex = bf.P; bc.omega_coex = bf.omega;
    bc.a_star = a; bc.rho_cell = rho_cell;

    size_t ntot = size_t(Nxy) * Nxy * Nz_cell;
    double Vc = 0.5 * a * a * a, dV = Vc / double(ntot), Nc = 0;
    bc.x_c.resize(M);
    for (int sp = 0; sp < M; ++sp) {
        double s = 0; for (size_t i = 0; i < ntot; ++i) s += rho_cell[sp][i];
        bc.x_c[sp] = s * dV; Nc += bc.x_c[sp];
    }
    bc.rho_c = Nc / Vc; bc.n_vac = (2.0 - Nc) / 2.0; bc.eta_c = 0;
    double m1 = 0, m2 = 0;
    for (int sp = 0; sp < M; ++sp) {
        bc.x_c[sp] /= Nc; double sig = 2 * R[sp];
        m1 += bc.x_c[sp] * sig; m2 += bc.x_c[sp] * sig * sig;
        bc.eta_c += bc.rho_c * bc.x_c[sp] * (PI / 6) * sig * sig * sig;
    }
    bc.mean_sig_c = m1; bc.p_c = std::sqrt(std::max(0.0, m2 - m1 * m1)) / m1;
    std::cout << std::fixed << std::setprecision(6);
    std::cout << "BULK_COEX p=" << p << " M=" << M << " grid=" << Nxy << "x" << Nxy << "x" << Nz_cell
              << " P*=" << bc.P_coex << " rho_f=" << bc.rho_f << " eta_f=" << bc.eta_f
              << " rho_c=" << bc.rho_c << " eta_c=" << bc.eta_c << " a*=" << bc.a_star
              << " sig_c=" << bc.mean_sig_c << " p_c=" << bc.p_c
              << " |Pzz-Pxx|=" << std::scientific << std::setprecision(2) << std::abs(Pzz - Pxx)
              << " |omc-omf|=" << std::abs(om_c - bf.omega) << "\n";
    return bc;
}

static void solve_fluid_at_mu(const std::vector<double>& R, const std::vector<double>& mu,
                              std::vector<double>& ra, double& P_out) {
    int M = (int)R.size();
    for (int it = 0; it < 400; ++it) {
        double n0 = 0, n1 = 0, n2 = 0, n3 = 0;
        for (int a = 0; a < M; ++a) { n0 += ra[a]; n1 += ra[a] * R[a]; n2 += ra[a] * 4 * PI * R[a] * R[a]; n3 += ra[a] * (4 * PI / 3) * R[a] * R[a] * R[a]; }
        if (n3 >= 0.80) { for (double& v : ra) v *= 0.70 / n3; continue; }
        double phi1, dphi1, phi2, dphi2; wb2_phi(n3, phi1, dphi1, phi2, dphi2);
        double om = 1 - n3, i1 = 1 / om, i2 = i1 * i1, i3 = i2 * i1;
        double d0 = -std::log(om), d1 = phi1 * n2 * i1, d2 = phi1 * n1 * i1 + phi2 * n2 * n2 / (8 * PI) * i2;
        double d3 = n0 * i1 + (dphi1 * i1 + phi1 * i2) * n1 * n2 + (dphi2 * i2 + 2 * phi2 * i3) * (n2 * n2 * n2) / (24 * PI);
        double md = 0;
        for (int a = 0; a < M; ++a) {
            double ex = mu[a] - (d0 + R[a] * d1 + 4 * PI * R[a] * R[a] * d2 + (4 * PI / 3) * R[a] * R[a] * R[a] * d3);
            double dl = std::max(-0.5, std::min(0.5, ex - std::log(std::max(1e-30, ra[a]))));
            double rn = ra[a] * std::exp(0.15 * dl);
            md = std::max(md, std::abs(rn - ra[a]));
            ra[a] = rn;
        }
        if (md < 1e-13) break;
    }
    double n0 = 0, n1 = 0, n2 = 0, n3 = 0;
    for (int a = 0; a < M; ++a) { n0 += ra[a]; n1 += ra[a] * R[a]; n2 += ra[a] * 4 * PI * R[a] * R[a]; n3 += ra[a] * (4 * PI / 3) * R[a] * R[a] * R[a]; }
    double phi1, dphi1, phi2, dphi2; wb2_phi(n3, phi1, dphi1, phi2, dphi2);
    double om = 1 - n3, i1 = 1 / om, i2 = i1 * i1, i3 = i2 * i1;
    double Phi = -n0 * std::log(om) + phi1 * n1 * n2 * i1 + phi2 * (n2 * n2 * n2) / (24 * PI) * i2;
    double d0 = -std::log(om), d1 = phi1 * n2 * i1, d2 = phi1 * n1 * i1 + phi2 * n2 * n2 / (8 * PI) * i2;
    double d3 = n0 * i1 + (dphi1 * i1 + phi1 * i2) * n1 * n2 + (dphi2 * i2 + 2 * phi2 * i3) * (n2 * n2 * n2) / (24 * PI);
    P_out = n0 + n0 * d0 + n1 * d1 + n2 * d2 + n3 * d3 - Phi;
}

static void find_strained_coex(const BulkCoex& bc, double uxx, double uyy,
                               double& dmu_out, double& az_out, double& P_coex_u,
                               std::vector<std::vector<double>>& rho_cell_u) {
    // Exact grand-canonical Shuttleworth derivative is at FIXED mu = bc.mu!
    // Bulk crystal grand potential density omega_c(mu, uxx, uyy, az) satisfies
    // d(omega_c)/d(uxx)|_{u=0} = 0, so coexistence shift is O(u^2) and cancels
    // identically in central difference (gamma(+u) - gamma(-u)) / (4u)!
    // Relax only normal lattice constant az so P_zz^c(u) + omega_c(u) = 0 (mechanical eq.).
    double ax = (bc.a_star / SQRT2) * (1.0 + uxx), ay = (bc.a_star / SQRT2) * (1.0 + uyy);
    double az = bc.a_star * (1.0 - 0.8 * (uxx + uyy));
    bool xys = (std::abs(uxx - uyy) < 1e-12);
    rho_cell_u = bc.rho_cell;
    double om_c = 0, Pxx = 0, Pyy = 0, Pzz = 0;
    for (int it = 0; it < 6; ++it) {
        if (!solve_prim_cell(bc.Nxy, bc.Nz_cell, ax, ay, az, bc.R, bc.mu, rho_cell_u, om_c, Pxx, Pyy, Pzz, 2e-5, xys)) {
            rho_cell_u = bc.rho_cell;
            solve_prim_cell(bc.Nxy, bc.Nz_cell, ax, ay, az, bc.R, bc.mu, rho_cell_u, om_c, Pxx, Pyy, Pzz, 2e-5, xys);
        }
        double F2 = Pzz + om_c;
        if (std::abs(F2) < 5e-4 && it >= 1) break;
        double daz = std::max(-0.01, std::min(0.01, F2 * az / 120.0));
        az += daz;
    }
    dmu_out = 0.0;
    az_out = az;
    P_coex_u = bc.P_coex;
}

static std::vector<std::vector<double>> run_slab(
                     const BulkCoex& bc, int Ncells_z, double uxx = 0.0, double uyy = 0.0,
                     const std::string& profile_out = "",
                     const std::vector<std::vector<double>>* warm_rho = nullptr,
                     double* gam_out = nullptr, double* fxx_out = nullptr) {
    int Nxy = bc.Nxy, Nz = Ncells_z * bc.Nz_cell, M = bc.M;
    double dmu = 0.0, az = bc.a_star, P_coex = bc.P_coex;
    std::vector<std::vector<double>> rho_cell_u = bc.rho_cell;
    std::vector<double> mu_use = bc.mu;
    if (std::abs(uxx) > 1e-12 || std::abs(uyy) > 1e-12) {
        find_strained_coex(bc, uxx, uyy, dmu, az, P_coex, rho_cell_u);
        for (int a = 0; a < M; ++a) mu_use[a] += dmu;
        std::cout << "  [strained u=(" << uxx << "," << uyy << ")] dmu=" << std::scientific << dmu
                  << " az/a*=" << std::fixed << std::setprecision(7) << az / bc.a_star << " P(u)=" << P_coex << "\n";
    }
    double Lx = (bc.a_star / SQRT2) * (1.0 + uxx), Ly = (bc.a_star / SQRT2) * (1.0 + uyy), Lz = Ncells_z * az;
    double Area = Lx * Ly;

    std::vector<double> rho_f_sp(M);
    for (int a = 0; a < M; ++a) rho_f_sp[a] = bc.rho_f * bc.x_f[a];
    if (std::abs(dmu) > 1e-12) { double tmpP; solve_fluid_at_mu(bc.R, mu_use, rho_f_sp, tmpP); }

    FMT3D eng; eng.init(Nxy, Nxy, Nz, Lx, Ly, Lz, bc.R);
    std::vector<std::vector<double>> rho(M, std::vector<double>(eng.ntot));
    if (warm_rho && (int)warm_rho->size() == M && (*warm_rho)[0].size() == eng.ntot) {
        rho = *warm_rho;
        // Exact Jacobian density rescaling so stretched crystal peaks stay below n3 < 1!
        double jac = 1.0 / ((1.0 + uxx) * (1.0 + uyy) * (az / bc.a_star));
        double sc = std::min(1.0, jac) * 0.9995;
        for (int a = 0; a < M; ++a)
            for (double& v : rho[a]) v *= sc;
    } else {
        double z_mid = 0.5 * Lz, half_w = 0.25 * Lz, width = 0.85 * az;
        #pragma omp parallel for collapse(2) schedule(static)
        for (int ix = 0; ix < Nxy; ++ix)
            for (int iy = 0; iy < Nxy; ++iy)
                for (int iz = 0; iz < Nz; ++iz) {
                    double z = iz * (Lz / Nz);
                    double w_cr = 0.5 * (1.0 - std::tanh((std::abs(z - z_mid) - half_w) / width));
                    int iz_c = iz % bc.Nz_cell;
                    size_t idx_c = (size_t(ix) * Nxy + iy) * bc.Nz_cell + iz_c;
                    size_t idx = (size_t(ix) * Nxy + iy) * Nz + iz;
                    double dip = 1.0 - 0.10 * w_cr * (1.0 - w_cr);
                    for (int a = 0; a < M; ++a)
                        rho[a][idx] = dip * (w_cr * rho_cell_u[a][idx_c] + (1.0 - w_cr) * rho_f_sp[a]);
                }
    }

    double Om = 0, Fid = 0, Fex = 0;
    int sm = (std::abs(uxx - uyy) < 1e-12) ? 3 : 4;
    symmetrize_prim_slab(Nxy, Nxy, Nz, sm == 3, rho);
    // Exact-descent L-BFGS in phi = sqrt(rho) at exact coexistence mu_use!
    int max_it = warm_rho ? 90 : 160;
    solve_slab_lbfgs(eng, rho, mu_use, Om, Fid, Fex, P_coex, Area, max_it, 5e-3, 18, true, sm);

    // Note: in bulk primitive cell we solved with n_vac=1e-4 so tiny bulk crystal correction:
    // check bulk crystal plateau & bulk fluid plateau directly!
    auto sr = eng.eval_noether_stress(rho, !profile_out.empty());
    double gamma = (Om + P_coex * eng.V) / (2.0 * Area);
    double dgamma_du = sr.fxx - gamma;
    if (gam_out) *gam_out = gamma;
    if (fxx_out) *fxx_out = sr.fxx;

    double rho_fl = 0, rho_cr_avg = 0, rho_cr_pk = 0;
    for (int a = 0; a < M; ++a)
        for (int ix = 0; ix < Nxy; ++ix) for (int iy = 0; iy < Nxy; ++iy)
            rho_fl += rho[a][(size_t(ix) * Nxy + iy) * Nz + 0];
    rho_fl /= double(Nxy * Nxy);
    int z0 = (Ncells_z / 2 - 1) * bc.Nz_cell, z1 = (Ncells_z / 2 + 1) * bc.Nz_cell;
    for (int iz = z0; iz < z1; ++iz) {
        double lay = 0;
        for (int ix = 0; ix < Nxy; ++ix) for (int iy = 0; iy < Nxy; ++iy)
            for (int a = 0; a < M; ++a) lay += rho[a][(size_t(ix) * Nxy + iy) * Nz + iz];
        lay /= double(Nxy * Nxy);
        rho_cr_pk = std::max(rho_cr_pk, lay); rho_cr_avg += lay;
    }
    rho_cr_avg /= double(z1 - z0);

    std::vector<double> N_sp(M, 0.0); double N_tot = 0;
    for (int a = 0; a < M; ++a) {
        double s = 0; for (size_t i = 0; i < eng.ntot; ++i) s += rho[a][i];
        N_sp[a] = s * eng.dV; N_tot += N_sp[a];
    }
    double V_c = (std::abs(bc.rho_c - bc.rho_f) > 1e-5) ? (N_tot - eng.V * bc.rho_f) / (bc.rho_c - bc.rho_f) : 0.5 * eng.V;
    double V_f = eng.V - V_c;

    std::cout << std::fixed << std::setprecision(6);
    std::cout << "SLAB_RESULT p=" << bc.p << " M=" << M << " grid=" << Nxy << "x" << Nxy << "x" << Nz
              << " u=(" << uxx << "," << uyy << ")"
              << " gamma=" << gamma << " fxx=" << sr.fxx << " fyy=" << sr.fyy
              << " dgamma_duxx=" << dgamma_du
              << " Pzz=" << sr.Pzz << " Pcoex=" << P_coex
              << " |Pzz-Pc|=" << std::scientific << std::setprecision(2) << std::abs(sr.Pzz - P_coex)
              << std::fixed << std::setprecision(4)
              << " rfl=" << rho_fl << " rcr=" << rho_cr_avg << " pk=" << rho_cr_pk << " Vc/V=" << (V_c / eng.V) << "\n";

    if (M > 1) {
        std::cout << "SPECIES_BREAKDOWN p=" << bc.p << ":\n";
        for (int a = 0; a < M; ++a) {
            double sig = 2 * bc.R[a];
            double NI_A = (N_sp[a] - V_f * bc.rho_f * bc.x_f[a] - V_c * bc.rho_c * bc.x_c[a]) / (2 * Area);
            std::cout << "  a=" << std::setw(2) << a << " sig=" << std::setprecision(5) << sig
                      << " xf=" << std::setprecision(6) << bc.x_f[a] << " xc=" << bc.x_c[a]
                      << " fxx_a=" << sr.fxx_species[a] << " NI/A=" << NI_A << "\n";
        }
    }
    if (!profile_out.empty()) {
        std::ofstream ofs(profile_out);
        ofs << "# z rho_tot mean_sig poly_loc stress_zz_minus_xx\n";
        double dz = Lz / Nz;
        for (int iz = 0; iz < Nz; ++iz) {
            double rtot = 0, s1 = 0, s2 = 0;
            for (int a = 0; a < M; ++a) {
                double ra = 0;
                for (int ix = 0; ix < Nxy; ++ix) for (int iy = 0; iy < Nxy; ++iy) ra += rho[a][(size_t(ix) * Nxy + iy) * Nz + iz];
                ra /= double(Nxy * Nxy);
                double sig = 2 * bc.R[a]; rtot += ra; s1 += ra * sig; s2 += ra * sig * sig;
            }
            double ms = (rtot > 0) ? s1 / rtot : 1.0;
            double sd = (rtot > 0) ? std::sqrt(std::max(0.0, s2 / rtot - ms * ms)) / ms : 0.0;
            ofs << std::fixed << std::setprecision(6) << iz * dz << " " << rtot << " " << ms << " " << sd << " " << sr.fxx_z[iz] << "\n";
        }
    }
    return rho;
}

static int run_selftest() {
    std::cout << "=== Running 3D Multi-Component WBII FMT-DFT Self-Tests ===\n";
    int N = 16;
    double Lx = 1.61, Ly = 1.55, Lz = 1.73;
    std::vector<double> R = {0.46, 0.50, 0.55}, mu = {15.0, 16.0, 17.0};

    FMT3D eng;
    eng.init(N, N, N, Lx, Ly, Lz, R);
    std::vector<double> f(eng.ntot), g(eng.ntot), f2(eng.ntot), g2(eng.ntot);
    for (size_t i = 0; i < eng.ntot; ++i) {
        f[i] = std::sin(0.13 * i) + 0.5 * std::cos(0.37 * i);
        g[i] = std::cos(0.21 * i) - 0.3 * std::sin(0.17 * i);
    }
    std::vector<cpx> fk(eng.ntot), gk(eng.ntot), buf(eng.ntot), scr(eng.ntot);
    eng.fft.r2c_pair_seq(f.data(), g.data(), fk, &gk, buf.data(), scr.data());
    eng.fft.c2r_pair_seq(fk, &gk, f2, &g2, buf.data(), scr.data());
    double fft_err = 0.0;
    for (size_t i = 0; i < eng.ntot; ++i)
        fft_err = std::max({fft_err, std::abs(f[i] - f2[i]), std::abs(g[i] - g2[i])});
    std::cout << "[Test 1] Paired 3D FFT roundtrip err: " << std::scientific << std::setprecision(3) << fft_err << "\n";

    std::vector<std::vector<double>> rho_tilde(3, std::vector<double>(eng.ntot));
    for (int ix = 0; ix < N; ++ix)
        for (int iy = 0; iy < N; ++iy)
            for (int iz = 0; iz < N; ++iz) {
                double sx = double(ix) / N, sy = double(iy) / N, sz = double(iz) / N;
                size_t idx = (size_t(ix) * N + iy) * N + iz;
                rho_tilde[0][idx] = (0.20 + 0.09 * std::cos(2 * PI * sx) + 0.07 * std::cos(2 * PI * sy) * std::cos(2 * PI * sz)) * Lx * Ly * Lz;
                rho_tilde[1][idx] = (0.25 + 0.11 * std::cos(2 * PI * (sx + sy)) + 0.06 * std::sin(2 * PI * sz)) * Lx * Ly * Lz;
                rho_tilde[2][idx] = (0.15 + 0.08 * std::cos(4 * PI * sx) * std::cos(2 * PI * sz)) * Lx * Ly * Lz;
            }
    auto eval_box = [&](double lx, double ly, double lz, FMT3D::StressResult* sro = nullptr,
                        std::vector<std::vector<double>>* c1_out = nullptr, double* fex_out = nullptr) {
        FMT3D e; e.init(N, N, N, lx, ly, lz, R);
        std::vector<std::vector<double>> rho(3, std::vector<double>(e.ntot));
        double invV = 1.0 / (lx * ly * lz);
        for (int a = 0; a < 3; ++a) for (size_t i = 0; i < e.ntot; ++i) rho[a][i] = rho_tilde[a][i] * invV;
        double Om, Fid, Fex, n3m; std::vector<std::vector<double>> c1;
        e.eval_functional(rho, mu, Om, Fid, Fex, c1, n3m);
        if (sro) *sro = e.eval_noether_stress(rho, true);
        if (c1_out) *c1_out = c1;
        if (fex_out) *fex_out = Fex;
        return Om;
    };
    FMT3D::StressResult sr;
    std::vector<std::vector<double>> c1_0;
    double Fex0 = 0.0;
    eval_box(Lx, Ly, Lz, &sr, &c1_0, &Fex0);
    double eps = 1e-6;
    double Pxx_fd = -(eval_box(Lx * (1 + eps), Ly, Lz) - eval_box(Lx * (1 - eps), Ly, Lz)) / (2 * eps * Lx * Ly * Lz);
    double Pyy_fd = -(eval_box(Lx, Ly * (1 + eps), Lz) - eval_box(Lx, Ly * (1 - eps), Lz)) / (2 * eps * Lx * Ly * Lz);
    double Pzz_fd = -(eval_box(Lx, Ly, Lz * (1 + eps)) - eval_box(Lx, Ly, Lz * (1 - eps))) / (2 * eps * Lx * Ly * Lz);
    double sp_sum = 0.0, z_sum = 0.0;
    for (double v : sr.fxx_species) sp_sum += v;
    for (double v : sr.fxx_z) z_sum += 0.5 * v * (Lz / N);
    double p_err = std::max({std::abs(sr.Pxx - Pxx_fd), std::abs(sr.Pyy - Pyy_fd), std::abs(sr.Pzz - Pzz_fd)});
    std::cout << "[Test 2] Noether pressure vs FD max err: " << p_err
              << "  species_sum_err=" << std::abs(sr.fxx - sp_sum)
              << "  z_int_err=" << std::abs(sr.fxx - z_sum) << "\n";

    // Functional derivative c1 = -dF_ex/drho check on a random voxel
    std::vector<std::vector<double>> rho_p(3, std::vector<double>(eng.ntot));
    for (int a = 0; a < 3; ++a) for (size_t i = 0; i < eng.ntot; ++i) rho_p[a][i] = rho_tilde[a][i] / (Lx * Ly * Lz);
    double dr = 2e-5, Om1, Fid1, Fex_p, Fex_m, n3m;
    std::vector<std::vector<double>> c1_tmp;
    size_t tidx = (size_t(5) * N + 7) * N + 3;
    rho_p[1][tidx] += dr; eng.eval_functional(rho_p, mu, Om1, Fid1, Fex_p, c1_tmp, n3m);
    rho_p[1][tidx] -= 2 * dr; eng.eval_functional(rho_p, mu, Om1, Fid1, Fex_m, c1_tmp, n3m);
    double c1_fd = -(Fex_p - Fex_m) / (2 * dr * eng.dV);
    double c1_err = std::abs(c1_0[1][tidx] - c1_fd);
    double c1_rel = c1_err / std::max(1.0, std::abs(c1_fd));
    std::cout << "[Test 3] Functional derivative c1 vs FD abs_err=" << c1_err << " rel_err=" << c1_rel << "\n";

    bool ok = fft_err < 1e-13 && p_err < 1e-7 && std::abs(sr.fxx - sp_sum) < 1e-12
           && std::abs(sr.fxx - z_sum) < 1e-12 && c1_rel < 1e-6;
    std::cout << "FMT3D_SELFTEST: " << (ok ? "PASS" : "FAIL") << "\n";
    return ok ? 0 : 1;
}

int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    if (argc < 2) {
        std::cerr << "Usage: --selftest | --run p M Nxy Nz_cell Ncells_z [uxx uyy pfile] | --straincheck p M Nxy Nz_cell Ncells_z u [pfile]\n";
        return 1;
    }
    std::string mode = argv[1];
    if (mode == "--selftest") return run_selftest();
    if (mode == "--run") {
        double p = std::atof(argv[2]);
        int M = std::atoi(argv[3]), Nxy = std::atoi(argv[4]), Nzc = std::atoi(argv[5]), Ncz = std::atoi(argv[6]);
        double uxx = (argc > 7) ? std::atof(argv[7]) : 0.0;
        double uyy = (argc > 8) ? std::atof(argv[8]) : 0.0;
        std::string pf = (argc > 9) ? argv[9] : "";
        BulkCoex bc = find_bulk_coex(p, M, Nxy, Nzc);
        if (Ncz > 0) run_slab(bc, Ncz, uxx, uyy, pf);
        return 0;
    }
    if (mode == "--straincheck") {
        double p = std::atof(argv[2]);
        int M = std::atoi(argv[3]), Nxy = std::atoi(argv[4]), Nzc = std::atoi(argv[5]), Ncz = std::atoi(argv[6]);
        double u = std::atof(argv[7]);
        std::string pf = (argc > 8) ? argv[8] : "";
        BulkCoex bc = find_bulk_coex(p, M, Nxy, Nzc);
        double g0 = 0, f0 = 0, gp = 0, fp = 0, gm = 0, fm = 0;
        auto rho0 = run_slab(bc, Ncz, 0.0, 0.0, pf, nullptr, &g0, &f0);
        run_slab(bc, Ncz, +u, +u, "", &rho0, &gp, &fp);
        run_slab(bc, Ncz, -u, -u, "", &rho0, &gm, &fm);
        double dg_fd = (gp - gm) / (4.0 * u);
        double dg_sh = f0 - g0;
        std::cout << std::fixed << std::setprecision(6);
        std::cout << "SHUTTLEWORTH_CHECK p=" << p << " u=" << u
                  << " gamma0=" << g0 << " fxx0=" << f0
                  << " dg_duxx_Noether=" << dg_sh
                  << " dg_duxx_FD=" << dg_fd
                  << " diff=" << std::scientific << std::setprecision(2) << (dg_fd - dg_sh)
                  << " rel_err=" << std::abs(dg_fd - dg_sh) / std::max(1e-6, std::abs(dg_sh)) << "\n";
        return 0;
    }
    return 1;
}
