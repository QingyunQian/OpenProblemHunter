#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <random>
#include <string>
#include <vector>

constexpr double PI = 3.14159265358979323846;

// High-speed SoA (Structure-of-Arrays) double-precision Radix-2 1D/3D FFT
// Zero std::complex overhead -> full AVX2/AVX-512 auto-vectorization + exact IEEE double precision!
struct FFT1D {
    int N, logN;
    std::vector<int> bitrev;
    std::vector<double> tw_fr, tw_fi, tw_ir, tw_ii;

    FFT1D(int n) : N(n) {
        logN = 0;
        while ((1 << logN) < N) ++logN;
        bitrev.resize(N);
        for (int i = 0; i < N; ++i) {
            int r = 0;
            for (int b = 0; b < logN; ++b)
                if (i & (1 << b)) r |= (1 << (logN - 1 - b));
            bitrev[i] = r;
        }
        tw_fr.resize(N / 2); tw_fi.resize(N / 2);
        tw_ir.resize(N / 2); tw_ii.resize(N / 2);
        for (int k = 0; k < N / 2; ++k) {
            double ang = -2.0 * PI * k / N;
            tw_fr[k] = std::cos(ang); tw_fi[k] = std::sin(ang);
            tw_ir[k] = tw_fr[k];      tw_ii[k] = -tw_fi[k];
        }
    }

    inline void transform(double* __restrict__ ar, double* __restrict__ ai, bool inverse) const {
        for (int i = 0; i < N; ++i) {
            int j = bitrev[i];
            if (i < j) { std::swap(ar[i], ar[j]); std::swap(ai[i], ai[j]); }
        }
        const double* __restrict__ twr = inverse ? tw_ir.data() : tw_fr.data();
        const double* __restrict__ twi = inverse ? tw_ii.data() : tw_fi.data();
        for (int len = 2; len <= N; len <<= 1) {
            int half = len >> 1;
            int step = N / len;
            for (int i = 0; i < N; i += len) {
                for (int j = 0; j < half; ++j) {
                    int p = i + j, q = p + half;
                    double ur = ar[p], ui = ai[p];
                    double xr = ar[q], xi = ai[q];
                    double wr = twr[j * step], wi = twi[j * step];
                    double vr = xr * wr - xi * wi;
                    double vi = xr * wi + xi * wr;
                    ar[p] = ur + vr; ai[p] = ui + vi;
                    ar[q] = ur - vr; ai[q] = ui - vi;
                }
            }
        }
    }
};

struct FieldC {
    std::vector<double> r, i;
    FieldC() = default;
    explicit FieldC(size_t n) : r(n, 0.0), i(n, 0.0) {}
    void resize(size_t n) { r.assign(n, 0.0); i.assign(n, 0.0); }
    void zero() { std::fill(r.begin(), r.end(), 0.0); std::fill(i.begin(), i.end(), 0.0); }
};

struct FFT3D {
    int N;
    size_t N3;
    FFT1D fft1;

    FFT3D(int n) : N(n), N3((size_t)n * n * n), fft1(n) {}

    void forward(FieldC& f) const {
        int n = N;
        size_t n2 = (size_t)n * n;
        #pragma omp parallel for schedule(static)
        for (int jz = 0; jz < n * n; ++jz)
            fft1.transform(&f.r[(size_t)jz * n], &f.i[(size_t)jz * n], false);
        #pragma omp parallel
        {
            std::vector<double> br(n), bi(n);
            #pragma omp for schedule(static)
            for (int z = 0; z < n; ++z) {
                size_t bz = (size_t)z * n2;
                for (int x = 0; x < n; ++x) {
                    for (int y = 0; y < n; ++y) { size_t p = bz + (size_t)y * n + x; br[y] = f.r[p]; bi[y] = f.i[p]; }
                    fft1.transform(br.data(), bi.data(), false);
                    for (int y = 0; y < n; ++y) { size_t p = bz + (size_t)y * n + x; f.r[p] = br[y]; f.i[p] = bi[y]; }
                }
            }
        }
        double invN3 = 1.0 / (double)N3;
        #pragma omp parallel
        {
            std::vector<double> br(n), bi(n);
            #pragma omp for schedule(static)
            for (int y = 0; y < n; ++y) {
                for (int x = 0; x < n; ++x) {
                    size_t off = (size_t)y * n + x;
                    for (int z = 0; z < n; ++z) { size_t p = (size_t)z * n2 + off; br[z] = f.r[p]; bi[z] = f.i[p]; }
                    fft1.transform(br.data(), bi.data(), false);
                    for (int z = 0; z < n; ++z) { size_t p = (size_t)z * n2 + off; f.r[p] = br[z] * invN3; f.i[p] = bi[z] * invN3; }
                }
            }
        }
    }

    void backward(FieldC& f) const {
        int n = N;
        size_t n2 = (size_t)n * n;
        #pragma omp parallel
        {
            std::vector<double> br(n), bi(n);
            #pragma omp for schedule(static)
            for (int y = 0; y < n; ++y) {
                for (int x = 0; x < n; ++x) {
                    size_t off = (size_t)y * n + x;
                    for (int z = 0; z < n; ++z) { size_t p = (size_t)z * n2 + off; br[z] = f.r[p]; bi[z] = f.i[p]; }
                    fft1.transform(br.data(), bi.data(), true);
                    for (int z = 0; z < n; ++z) { size_t p = (size_t)z * n2 + off; f.r[p] = br[z]; f.i[p] = bi[z]; }
                }
            }
        }
        #pragma omp parallel
        {
            std::vector<double> br(n), bi(n);
            #pragma omp for schedule(static)
            for (int z = 0; z < n; ++z) {
                size_t bz = (size_t)z * n2;
                for (int x = 0; x < n; ++x) {
                    for (int y = 0; y < n; ++y) { size_t p = bz + (size_t)y * n + x; br[y] = f.r[p]; bi[y] = f.i[p]; }
                    fft1.transform(br.data(), bi.data(), true);
                    for (int y = 0; y < n; ++y) { size_t p = bz + (size_t)y * n + x; f.r[p] = br[y]; f.i[p] = bi[y]; }
                }
            }
        }
        #pragma omp parallel for schedule(static)
        for (int jz = 0; jz < n * n; ++jz)
            fft1.transform(&f.r[(size_t)jz * n], &f.i[(size_t)jz * n], true);
    }

    void forward_pair(const std::vector<double>& r1, const std::vector<double>& r2,
                      FieldC& h1, FieldC& h2, FieldC& wk) const {
        int n = N, mask = n - 1;
        std::memcpy(wk.r.data(), r1.data(), N3 * sizeof(double));
        std::memcpy(wk.i.data(), r2.data(), N3 * sizeof(double));
        forward(wk);
        for (int z = 0; z < n; ++z) {
            int zm = (n - z) & mask;
            for (int y = 0; y < n; ++y) {
                int ym = (n - y) & mask;
                size_t rp = ((size_t)z * n + y) * n;
                size_t rm = ((size_t)zm * n + ym) * n;
                for (int x = 0; x < n; ++x) {
                    int xm = (n - x) & mask;
                    double ar = wk.r[rp + x], ai = wk.i[rp + x];
                    double brv = wk.r[rm + xm], biv = -wk.i[rm + xm];
                    h1.r[rp + x] = 0.5 * (ar + brv);
                    h1.i[rp + x] = 0.5 * (ai + biv);
                    h2.r[rp + x] = 0.5 * (ai - biv);
                    h2.i[rp + x] = -0.5 * (ar - brv);
                }
            }
        }
    }

    void backward_pair(const FieldC& h1, const FieldC& h2,
                       std::vector<double>& r1, std::vector<double>& r2, FieldC& wk) const {
        const double* __restrict__ h1r = h1.r.data();
        const double* __restrict__ h1i = h1.i.data();
        const double* __restrict__ h2r = h2.r.data();
        const double* __restrict__ h2i = h2.i.data();
        double* __restrict__ wr = wk.r.data();
        double* __restrict__ wi = wk.i.data();
        for (size_t i = 0; i < N3; ++i) {
            wr[i] = h1r[i] - h2i[i];
            wi[i] = h1i[i] + h2r[i];
        }
        backward(wk);
        std::memcpy(r1.data(), wk.r.data(), N3 * sizeof(double));
        std::memcpy(r2.data(), wk.i.data(), N3 * sizeof(double));
    }
};

// Exact 3x3 symmetric Jacobi eigendecomposition (converges to 1e-12 in <=6 sweeps)
inline void sym3_eigh(const double A[6], double w[3], double R[3][3]) {
    double M[3][3] = {
        {A[0], A[3], A[4]},
        {A[3], A[1], A[5]},
        {A[4], A[5], A[2]}
    };
    R[0][0]=1; R[0][1]=0; R[0][2]=0;
    R[1][0]=0; R[1][1]=1; R[1][2]=0;
    R[2][0]=0; R[2][1]=0; R[2][2]=1;
    for (int it = 0; it < 10; ++it) {
        int p = 0, q = 1;
        double a01 = std::abs(M[0][1]), a02 = std::abs(M[0][2]), a12 = std::abs(M[1][2]);
        double mx = a01;
        if (a02 > mx) { mx = a02; p = 0; q = 2; }
        if (a12 > mx) { mx = a12; p = 1; q = 2; }
        if (mx < 1e-12) break;
        double app = M[p][p], aqq = M[q][q], apq = M[p][q];
        double tau = (aqq - app) / (2.0 * apq);
        double t = (tau >= 0.0) ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                                : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
        double c = 1.0 / std::sqrt(1.0 + t * t);
        double s = t * c;
        M[p][p] = app - t * apq;
        M[q][q] = aqq + t * apq;
        M[p][q] = M[q][p] = 0.0;
        int r = 3 - p - q;
        double mrp = M[r][p], mrq = M[r][q];
        M[r][p] = M[p][r] = c * mrp - s * mrq;
        M[r][q] = M[q][r] = s * mrp + c * mrq;
        for (int i = 0; i < 3; ++i) {
            double rip = R[i][p], riq = R[i][q];
            R[i][p] = c * rip - s * riq;
            R[i][q] = s * rip + c * riq;
        }
    }
    w[0] = M[0][0]; w[1] = M[1][1]; w[2] = M[2][2];
}

inline double fk_offdiag(double a, double b, double Gij, double Gji) {
    double x = a - b;
    double c1, c2;
    if (std::abs(x) < 1e-5) {
        double x2 = x * x;
        c1 = 1.0 - 0.5 * x + x2 / 12.0;
        c2 = 1.0 + 0.5 * x + x2 / 12.0;
    } else if (x > 0.0) {
        double emx = std::exp(-x);
        c2 = x / (1.0 - emx);
        c1 = c2 * emx;
    } else {
        double epx = std::exp(x);
        c1 = (-x) / (1.0 - epx);
        c2 = c1 * epx;
    }
    return c1 * Gij + c2 * Gji;
}

struct Params {
    int N = 64;
    double nu_s = 0.010;
    double nu_p = 0.0;
    double tau_p = 1.0;
    double kappa_p = 0.003;
    double Lmax = 0.0;
    double alpha = 1.0;
    double kG_hyper = 0.0;
    double eps_inj = 1.0;
    double dt = 0.004;
    int nsteps = 3000;
    int start_stat = 1200;
    int stat_every = 20;
    int seed = 42;
    std::string out_prefix = "run";
    std::string synth_gamma_file = "";
    int clip_positive_only = 0;
    std::string load_u_file = "";
    std::string save_u_file = "";
};

int main(int argc, char** argv) {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    Params P;
    for (int i = 1; i + 1 < argc; i += 2) {
        std::string k = argv[i], v = argv[i + 1];
        if (k == "--N") P.N = std::stoi(v);
        else if (k == "--nu_s") P.nu_s = std::stod(v);
        else if (k == "--nu_p") P.nu_p = std::stod(v);
        else if (k == "--tau_p") P.tau_p = std::stod(v);
        else if (k == "--kappa_p") P.kappa_p = std::stod(v);
        else if (k == "--Lmax") P.Lmax = std::stod(v);
        else if (k == "--alpha") P.alpha = std::stod(v);
        else if (k == "--kG") P.kG_hyper = std::stod(v);
        else if (k == "--eps") P.eps_inj = std::stod(v);
        else if (k == "--dt") P.dt = std::stod(v);
        else if (k == "--steps") P.nsteps = std::stoi(v);
        else if (k == "--start_stat") P.start_stat = std::stoi(v);
        else if (k == "--stat_every") P.stat_every = std::stoi(v);
        else if (k == "--seed") P.seed = std::stoi(v);
        else if (k == "--out") P.out_prefix = v;
        else if (k == "--synth_gamma") P.synth_gamma_file = v;
        else if (k == "--clip_pos") P.clip_positive_only = std::stoi(v);
        else if (k == "--load_u") P.load_u_file = v;
        else if (k == "--save_u") P.save_u_file = v;
    }

    int N = P.N;
    size_t N3 = (size_t)N * N * N;
    int kmax = N / 3;
    FFT3D fft(N);

    // Self-test SoA paired FFT
    {
        std::vector<double> r1(N3), r2(N3), r1o(N3), r2o(N3);
        FieldC h1(N3), h2(N3), wk(N3);
        std::mt19937 rng(123);
        std::uniform_real_distribution<double> ud(-1.0, 1.0);
        double ep = 0.0;
        for (size_t i = 0; i < N3; ++i) { r1[i] = ud(rng); r2[i] = ud(rng); ep += r1[i]*r1[i]; }
        ep /= (double)N3;
        fft.forward_pair(r1, r2, h1, h2, wk);
        double es = 0.0;
        for (size_t i = 0; i < N3; ++i) es += h1.r[i]*h1.r[i] + h1.i[i]*h1.i[i];
        fft.backward_pair(h1, h2, r1o, r2o, wk);
        double merr = 0.0;
        for (size_t i = 0; i < N3; ++i)
            merr = std::max(merr, std::max(std::abs(r1o[i]-r1[i]), std::abs(r2o[i]-r2[i])));
        std::printf("[SELF-TEST] N=%d kmax=%d SoA_FFT_err=%.3e Parseval_rel=%.3e\n",
                    N, kmax, merr, std::abs(es - ep) / ep);
    }

    std::vector<int> k1d(N);
    for (int i = 0; i < N; ++i) k1d[i] = (i <= N / 2) ? i : (i - N);

    std::vector<uint8_t> dealiased(N3, 0);
    std::vector<int> shell_id(N3, -1);
    std::vector<double> k2_arr(N3, 0.0), visc_rate(N3, 0.0), poly_diff_rate(N3, 0.0);

    std::vector<double> synth_gp(kmax + 2, 0.0);
    bool use_synth = !P.synth_gamma_file.empty();
    if (use_synth) {
        std::ifstream fin(P.synth_gamma_file);
        int kk; double gg;
        while (fin >> kk >> gg) {
            if (kk >= 0 && kk <= kmax + 1) {
                if (P.clip_positive_only && gg < 0.0) gg = 0.0;
                synth_gp[kk] = gg;
            }
        }
        std::printf("[SURGERY] Loaded synthetic gamma_p(k) from %s (clip_pos=%d)\n",
                    P.synth_gamma_file.c_str(), P.clip_positive_only);
    }

    for (int z = 0; z < N; ++z) {
        int kz = k1d[z];
        for (int y = 0; y < N; ++y) {
            int ky = k1d[y];
            size_t row = ((size_t)z * N + y) * N;
            for (int x = 0; x < N; ++x) {
                int kx = k1d[x];
                size_t idx = row + x;
                double k2 = (double)(kx * kx + ky * ky + kz * kz);
                double kmag = std::sqrt(k2);
                k2_arr[idx] = k2;
                int sh = (int)std::lround(kmag);
                if (kmag <= (double)kmax + 1e-9 && sh <= kmax) {
                    dealiased[idx] = 1;
                    shell_id[idx] = sh;
                    double vr;
                    if (std::abs(P.alpha - 1.0) < 1e-12) {
                        vr = P.nu_s * k2;
                    } else {
                        double kg = (P.kG_hyper > 0.0) ? P.kG_hyper : (0.65 * kmax);
                        vr = P.nu_s * kg * kg * std::pow(kmag / kg, 2.0 * P.alpha);
                    }
                    if (use_synth && sh >= 1) {
                        double gadd = synth_gp[sh];
                        if (vr + gadd < 0.08 * P.nu_s * k2) gadd = 0.08 * P.nu_s * k2 - vr;
                        vr += gadd;
                    }
                    visc_rate[idx] = vr;
                    poly_diff_rate[idx] = P.kappa_p * k2;
                }
            }
        }
    }

    FieldC u_hat[3], Psi_hat[6];
    for (int d = 0; d < 3; ++d) u_hat[d].resize(N3);
    bool has_poly = (P.nu_p > 0.0 && !use_synth);
    if (has_poly) for (int c = 0; c < 6; ++c) Psi_hat[c].resize(N3);

    // Initialize velocity field (load checkpoint if provided, else random solenoidal on 1<=k<=4)
    if (!P.load_u_file.empty()) {
        std::ifstream fin(P.load_u_file, std::ios::binary);
        for (int d = 0; d < 3; ++d) {
            fin.read(reinterpret_cast<char*>(u_hat[d].r.data()), N3 * sizeof(double));
            fin.read(reinterpret_cast<char*>(u_hat[d].i.data()), N3 * sizeof(double));
        }
        std::printf("[INIT] Loaded turbulent velocity checkpoint from %s\n", P.load_u_file.c_str());
    } else {
        std::mt19937 rng(P.seed);
        std::normal_distribution<double> nd(0.0, 1.0);
        FieldC wk(N3);
        for (int d = 0; d < 3; ++d) {
            for (size_t i = 0; i < N3; ++i) { wk.r[i] = nd(rng); wk.i[i] = 0.0; }
            fft.forward(wk);
            for (size_t i = 0; i < N3; ++i) {
                double k2 = k2_arr[i];
                if (dealiased[i] && k2 >= 1.0 && k2 <= 16.0) {
                    double fac = std::exp(-0.25 * k2);
                    u_hat[d].r[i] = wk.r[i] * fac;
                    u_hat[d].i[i] = wk.i[i] * fac;
                }
            }
        }
        double E0 = 0.0;
        for (int z = 0; z < N; ++z) {
            double kz = k1d[z];
            for (int y = 0; y < N; ++y) {
                double ky = k1d[y];
                size_t row = ((size_t)z * N + y) * N;
                for (int x = 0; x < N; ++x) {
                    double kx = k1d[x];
                    size_t idx = row + x;
                    double k2 = k2_arr[idx];
                    if (k2 > 0.0 && dealiased[idx]) {
                        double kdr = kx*u_hat[0].r[idx] + ky*u_hat[1].r[idx] + kz*u_hat[2].r[idx];
                        double kdi = kx*u_hat[0].i[idx] + ky*u_hat[1].i[idx] + kz*u_hat[2].i[idx];
                        double ik2 = 1.0 / k2;
                        u_hat[0].r[idx] -= kdr*kx*ik2; u_hat[0].i[idx] -= kdi*kx*ik2;
                        u_hat[1].r[idx] -= kdr*ky*ik2; u_hat[1].i[idx] -= kdi*ky*ik2;
                        u_hat[2].r[idx] -= kdr*kz*ik2; u_hat[2].i[idx] -= kdi*kz*ik2;
                        E0 += 0.5 * (u_hat[0].r[idx]*u_hat[0].r[idx] + u_hat[0].i[idx]*u_hat[0].i[idx]
                                   + u_hat[1].r[idx]*u_hat[1].r[idx] + u_hat[1].i[idx]*u_hat[1].i[idx]
                                   + u_hat[2].r[idx]*u_hat[2].r[idx] + u_hat[2].i[idx]*u_hat[2].i[idx]);
                    } else {
                        for (int d = 0; d < 3; ++d) u_hat[d].r[idx] = u_hat[d].i[idx] = 0.0;
                    }
                }
            }
        }
        double sc = std::sqrt(1.5 / (E0 > 1e-12 ? E0 : 1.0));
        for (int d = 0; d < 3; ++d)
            for (size_t i = 0; i < N3; ++i) { u_hat[d].r[i] *= sc; u_hat[d].i[i] *= sc; }
    }

    // Work arrays
    FieldC wk(N3), w_hat[3], rhs_u[3], prev_u[3];
    std::vector<double> u_r[3], w_r[3], nl_r[3];
    for (int d = 0; d < 3; ++d) {
        w_hat[d].resize(N3); rhs_u[d].resize(N3); prev_u[d].resize(N3);
        u_r[d].resize(N3); w_r[d].resize(N3); nl_r[d].resize(N3);
    }

    FieldC rhs_P[6], prev_P[6], T_hat[6], g_hat[2], pdiv[3];
    std::vector<double> Psi_r[6], T_r[6], rP_r[6], G_r[9], flux_r[2], B_r[6];
    if (has_poly) {
        for (int c = 0; c < 6; ++c) {
            rhs_P[c].resize(N3); prev_P[c].resize(N3); T_hat[c].resize(N3);
            Psi_r[c].resize(N3); T_r[c].resize(N3); rP_r[c].resize(N3); B_r[c].resize(N3);
        }
        for (int g = 0; g < 9; ++g) G_r[g].resize(N3);
        g_hat[0].resize(N3); g_hat[1].resize(N3);
        for (int d = 0; d < 3; ++d) pdiv[d].resize(N3);
        flux_r[0].resize(N3); flux_r[1].resize(N3);
    }

    auto compute_rhs = [&](const FieldC uh[3], const FieldC Ph[6],
                           FieldC ru[3], FieldC rP[6],
                           std::vector<double>* out_Tff,
                           std::vector<double>* out_Tfp,
                           std::vector<double>* out_F,
                           std::vector<double>* out_Ep_shell,
                           double* out_eps_p_dir,
                           double* out_lam_min_C,
                           double* out_mean_trC) {
        for (int z = 0; z < N; ++z) {
            double kz = k1d[z];
            for (int y = 0; y < N; ++y) {
                double ky = k1d[y];
                size_t row = ((size_t)z * N + y) * N;
                for (int x = 0; x < N; ++x) {
                    double kx = k1d[x];
                    size_t idx = row + x;
                    double u0r=uh[0].r[idx], u0i=uh[0].i[idx];
                    double u1r=uh[1].r[idx], u1i=uh[1].i[idx];
                    double u2r=uh[2].r[idx], u2i=uh[2].i[idx];
                    // i * (k x u): Re(i*(a+ib)) = -b, Im(i*(a+ib)) = +a
                    w_hat[0].r[idx] = -(ky*u2i - kz*u1i); w_hat[0].i[idx] = (ky*u2r - kz*u1r);
                    w_hat[1].r[idx] = -(kz*u0i - kx*u2i); w_hat[1].i[idx] = (kz*u0r - kx*u2r);
                    w_hat[2].r[idx] = -(kx*u1i - ky*u0i); w_hat[2].i[idx] = (kx*u1r - ky*u0r);
                }
            }
        }
        fft.backward_pair(uh[0], uh[1], u_r[0], u_r[1], wk);
        fft.backward_pair(uh[2], w_hat[0], u_r[2], w_r[0], wk);
        fft.backward_pair(w_hat[1], w_hat[2], w_r[1], w_r[2], wk);

        for (size_t i = 0; i < N3; ++i) {
            nl_r[0][i] = u_r[1][i]*w_r[2][i] - u_r[2][i]*w_r[1][i];
            nl_r[1][i] = u_r[2][i]*w_r[0][i] - u_r[0][i]*w_r[2][i];
            nl_r[2][i] = u_r[0][i]*w_r[1][i] - u_r[1][i]*w_r[0][i];
        }
        fft.forward_pair(nl_r[0], nl_r[1], ru[0], ru[1], wk);
        std::memcpy(ru[2].r.data(), nl_r[2].data(), N3 * sizeof(double));
        std::fill(ru[2].i.begin(), ru[2].i.end(), 0.0);
        fft.forward(ru[2]);

        for (int z = 0; z < N; ++z) {
            double kz = k1d[z];
            for (int y = 0; y < N; ++y) {
                double ky = k1d[y];
                size_t row = ((size_t)z * N + y) * N;
                for (int x = 0; x < N; ++x) {
                    size_t idx = row + x;
                    if (!dealiased[idx] || k2_arr[idx] == 0.0) {
                        ru[0].r[idx]=ru[0].i[idx]=ru[1].r[idx]=ru[1].i[idx]=ru[2].r[idx]=ru[2].i[idx]=0.0;
                        continue;
                    }
                    double kx = k1d[x], ik2 = 1.0 / k2_arr[idx];
                    double kdr = kx*ru[0].r[idx] + ky*ru[1].r[idx] + kz*ru[2].r[idx];
                    double kdi = kx*ru[0].i[idx] + ky*ru[1].i[idx] + kz*ru[2].i[idx];
                    ru[0].r[idx] -= kdr*kx*ik2; ru[0].i[idx] -= kdi*kx*ik2;
                    ru[1].r[idx] -= kdr*ky*ik2; ru[1].i[idx] -= kdi*ky*ik2;
                    ru[2].r[idx] -= kdr*kz*ik2; ru[2].i[idx] -= kdi*kz*ik2;
                }
            }
        }

        if (out_Tff) {
            out_Tff->assign(kmax + 2, 0.0);
            for (size_t idx = 0; idx < N3; ++idx) {
                int sh = shell_id[idx];
                if (sh >= 1 && sh <= kmax) {
                    (*out_Tff)[sh] += uh[0].r[idx]*ru[0].r[idx] + uh[0].i[idx]*ru[0].i[idx]
                                    + uh[1].r[idx]*ru[1].r[idx] + uh[1].i[idx]*ru[1].i[idx]
                                    + uh[2].r[idx]*ru[2].r[idx] + uh[2].i[idx]*ru[2].i[idx];
                }
            }
        }

        if (has_poly) {
            fft.backward_pair(Ph[0], Ph[1], Psi_r[0], Psi_r[1], wk);
            fft.backward_pair(Ph[2], Ph[3], Psi_r[2], Psi_r[3], wk);
            fft.backward_pair(Ph[4], Ph[5], Psi_r[4], Psi_r[5], wk);

            auto fill_grad_pair = [&](int i1, int j1, int i2, int j2,
                                      std::vector<double>& out1, std::vector<double>& out2) {
                for (int z = 0; z < N; ++z) {
                    double kk2 = k1d[z];
                    for (int y = 0; y < N; ++y) {
                        double kk1 = k1d[y];
                        size_t row = ((size_t)z * N + y) * N;
                        for (int x = 0; x < N; ++x) {
                            double kv[3] = {(double)k1d[x], kk1, kk2};
                            size_t idx = row + x;
                            double a1 = kv[j1], a2 = kv[j2];
                            g_hat[0].r[idx] = -a1 * uh[i1].i[idx]; g_hat[0].i[idx] = a1 * uh[i1].r[idx];
                            g_hat[1].r[idx] = -a2 * uh[i2].i[idx]; g_hat[1].i[idx] = a2 * uh[i2].r[idx];
                        }
                    }
                }
                fft.backward_pair(g_hat[0], g_hat[1], out1, out2, wk);
            };
            fill_grad_pair(0, 0, 0, 1, G_r[0], G_r[1]);
            fill_grad_pair(0, 2, 1, 0, G_r[2], G_r[3]);
            fill_grad_pair(1, 1, 1, 2, G_r[4], G_r[5]);
            fill_grad_pair(2, 0, 2, 1, G_r[6], G_r[7]);
            for (size_t i = 0; i < N3; ++i) G_r[8][i] = -(G_r[0][i] + G_r[4][i]);

            double lam_min_C = 1e30, sum_trC = 0.0, sum_eps_p = 0.0;
            double inv_tau = 1.0 / P.tau_p;
            bool is_fene = (P.Lmax > 0.0);
            double Lmax2 = P.Lmax * P.Lmax;
            double coef_stress = P.nu_p / P.tau_p;
            bool want_Ep = (out_Ep_shell != nullptr);

            #pragma omp parallel for reduction(min:lam_min_C) reduction(+:sum_trC,sum_eps_p) schedule(static)
            for (size_t i = 0; i < N3; ++i) {
                double pv[6] = {Psi_r[0][i], Psi_r[1][i], Psi_r[2][i],
                                Psi_r[3][i], Psi_r[4][i], Psi_r[5][i]};
                double w[3], R[3][3];
                sym3_eigh(pv, w, R);
                for (int m = 0; m < 3; ++m) {
                    if (w[m] > 12.0) w[m] = 12.0;
                    if (w[m] < -12.0) w[m] = -12.0;
                }
                double c_ev[3] = {std::exp(w[0]), std::exp(w[1]), std::exp(w[2])};
                double trC = c_ev[0] + c_ev[1] + c_ev[2];
                double lmin = std::min(c_ev[0], std::min(c_ev[1], c_ev[2]));
                if (lmin < lam_min_C) lam_min_C = lmin;
                sum_trC += trC;

                double Pf = 1.0;
                if (is_fene) {
                    double denom = std::max(Lmax2 - trC, 0.05 * Lmax2);
                    Pf = (Lmax2 - 3.0) / denom;
                }
                sum_eps_p += (P.nu_p / (2.0 * P.tau_p * P.tau_p)) * (Pf * trC - 3.0);

                double C00 = R[0][0]*R[0][0]*c_ev[0] + R[0][1]*R[0][1]*c_ev[1] + R[0][2]*R[0][2]*c_ev[2];
                double C11 = R[1][0]*R[1][0]*c_ev[0] + R[1][1]*R[1][1]*c_ev[1] + R[1][2]*R[1][2]*c_ev[2];
                double C22 = R[2][0]*R[2][0]*c_ev[0] + R[2][1]*R[2][1]*c_ev[1] + R[2][2]*R[2][2]*c_ev[2];
                double C01 = R[0][0]*R[1][0]*c_ev[0] + R[0][1]*R[1][1]*c_ev[1] + R[0][2]*R[1][2]*c_ev[2];
                double C02 = R[0][0]*R[2][0]*c_ev[0] + R[0][1]*R[2][1]*c_ev[1] + R[0][2]*R[2][2]*c_ev[2];
                double C12 = R[1][0]*R[2][0]*c_ev[0] + R[1][1]*R[2][1]*c_ev[1] + R[1][2]*R[2][2]*c_ev[2];
                T_r[0][i] = Pf*C00 - 1.0; T_r[1][i] = Pf*C11 - 1.0; T_r[2][i] = Pf*C22 - 1.0;
                T_r[3][i] = Pf*C01;       T_r[4][i] = Pf*C02;       T_r[5][i] = Pf*C12;

                if (want_Ep) {
                    double b_ev[3] = {std::sqrt(c_ev[0]), std::sqrt(c_ev[1]), std::sqrt(c_ev[2])};
                    B_r[0][i] = R[0][0]*R[0][0]*b_ev[0] + R[0][1]*R[0][1]*b_ev[1] + R[0][2]*R[0][2]*b_ev[2];
                    B_r[1][i] = R[1][0]*R[1][0]*b_ev[0] + R[1][1]*R[1][1]*b_ev[1] + R[1][2]*R[1][2]*b_ev[2];
                    B_r[2][i] = R[2][0]*R[2][0]*b_ev[0] + R[2][1]*R[2][1]*b_ev[1] + R[2][2]*R[2][2]*b_ev[2];
                    B_r[3][i] = R[0][0]*R[1][0]*b_ev[0] + R[0][1]*R[1][1]*b_ev[1] + R[0][2]*R[1][2]*b_ev[2];
                    B_r[4][i] = R[0][0]*R[2][0]*b_ev[0] + R[0][1]*R[2][1]*b_ev[1] + R[0][2]*R[2][2]*b_ev[2];
                    B_r[5][i] = R[1][0]*R[2][0]*b_ev[0] + R[1][1]*R[2][1]*b_ev[1] + R[1][2]*R[2][2]*b_ev[2];
                }

                double G[3][3] = {
                    {G_r[0][i], G_r[1][i], G_r[2][i]},
                    {G_r[3][i], G_r[4][i], G_r[5][i]},
                    {G_r[6][i], G_r[7][i], G_r[8][i]}
                };
                double GR[3][3], Gt[3][3];
                for (int r = 0; r < 3; ++r)
                    for (int c = 0; c < 3; ++c)
                        GR[r][c] = G[r][0]*R[0][c] + G[r][1]*R[1][c] + G[r][2]*R[2][c];
                for (int r = 0; r < 3; ++r)
                    for (int c = 0; c < 3; ++c)
                        Gt[r][c] = R[0][r]*GR[0][c] + R[1][r]*GR[1][c] + R[2][r]*GR[2][c];

                double Lt[3][3];
                // Exact analytical exponential integration of the stiff relaxation term d(c_m)/dt = -(Pf*c_m - 1)/tau_p:
                // Eliminates exp(-psi) stiffness completely while matching (1/c_m - Pf)/tau_p to O(dt) everywhere!
                double c_rel[3] = {c_ev[0], c_ev[1], c_ev[2]};
                int nsub = is_fene ? 4 : 1;
                double dts = P.dt / (double)nsub;
                for (int sb = 0; sb < nsub; ++sb) {
                    double tr_s = c_rel[0] + c_rel[1] + c_rel[2];
                    double Pfs = 1.0;
                    if (is_fene) {
                        double dn = std::max(Lmax2 - tr_s, 0.05 * Lmax2);
                        Pfs = (Lmax2 - 3.0) / dn;
                    }
                    double ex = std::exp(-Pfs * dts * inv_tau);
                    double add = (1.0 - ex) / Pfs;
                    for (int m = 0; m < 3; ++m) c_rel[m] = ex * c_rel[m] + add;
                }
                double inv_dt = 1.0 / P.dt;
                Lt[0][0] = 2.0*Gt[0][0] + (std::log(c_rel[0]) - w[0]) * inv_dt;
                Lt[1][1] = 2.0*Gt[1][1] + (std::log(c_rel[1]) - w[1]) * inv_dt;
                Lt[2][2] = 2.0*Gt[2][2] + (std::log(c_rel[2]) - w[2]) * inv_dt;
                Lt[0][1] = Lt[1][0] = fk_offdiag(w[0], w[1], Gt[0][1], Gt[1][0]);
                Lt[0][2] = Lt[2][0] = fk_offdiag(w[0], w[2], Gt[0][2], Gt[2][0]);
                Lt[1][2] = Lt[2][1] = fk_offdiag(w[1], w[2], Gt[1][2], Gt[2][1]);

                double RLt[3][3];
                for (int r = 0; r < 3; ++r)
                    for (int c = 0; c < 3; ++c)
                        RLt[r][c] = R[r][0]*Lt[0][c] + R[r][1]*Lt[1][c] + R[r][2]*Lt[2][c];
                rP_r[0][i] = RLt[0][0]*R[0][0] + RLt[0][1]*R[0][1] + RLt[0][2]*R[0][2];
                rP_r[1][i] = RLt[1][0]*R[1][0] + RLt[1][1]*R[1][1] + RLt[1][2]*R[1][2];
                rP_r[2][i] = RLt[2][0]*R[2][0] + RLt[2][1]*R[2][1] + RLt[2][2]*R[2][2];
                rP_r[3][i] = RLt[0][0]*R[1][0] + RLt[0][1]*R[1][1] + RLt[0][2]*R[1][2];
                rP_r[4][i] = RLt[0][0]*R[2][0] + RLt[0][1]*R[2][1] + RLt[0][2]*R[2][2];
                rP_r[5][i] = RLt[1][0]*R[2][0] + RLt[1][1]*R[2][1] + RLt[1][2]*R[2][2];
            }
            if (out_eps_p_dir) *out_eps_p_dir = sum_eps_p / (double)N3;
            if (out_lam_min_C) *out_lam_min_C = lam_min_C;
            if (out_mean_trC) *out_mean_trC = sum_trC / (double)N3;

            if (want_Ep) {
                FieldC Bh[6];
                for (int c = 0; c < 6; ++c) Bh[c].resize(N3);
                fft.forward_pair(B_r[0], B_r[1], Bh[0], Bh[1], wk);
                fft.forward_pair(B_r[2], B_r[3], Bh[2], Bh[3], wk);
                fft.forward_pair(B_r[4], B_r[5], Bh[4], Bh[5], wk);
                out_Ep_shell->assign(kmax + 2, 0.0);
                double pref = P.nu_p / (2.0 * P.tau_p);
                for (size_t idx = 0; idx < N3; ++idx) {
                    int sh = shell_id[idx];
                    if (sh >= 1 && sh <= kmax) {
                        double b2 = Bh[0].r[idx]*Bh[0].r[idx]+Bh[0].i[idx]*Bh[0].i[idx]
                                  + Bh[1].r[idx]*Bh[1].r[idx]+Bh[1].i[idx]*Bh[1].i[idx]
                                  + Bh[2].r[idx]*Bh[2].r[idx]+Bh[2].i[idx]*Bh[2].i[idx]
                                  + 2.0*(Bh[3].r[idx]*Bh[3].r[idx]+Bh[3].i[idx]*Bh[3].i[idx]
                                       + Bh[4].r[idx]*Bh[4].r[idx]+Bh[4].i[idx]*Bh[4].i[idx]
                                       + Bh[5].r[idx]*Bh[5].r[idx]+Bh[5].i[idx]*Bh[5].i[idx]);
                        (*out_Ep_shell)[sh] += pref * b2;
                    }
                }
            }

            fft.forward_pair(rP_r[0], rP_r[1], rP[0], rP[1], wk);
            fft.forward_pair(rP_r[2], rP_r[3], rP[2], rP[3], wk);
            fft.forward_pair(rP_r[4], rP_r[5], rP[4], rP[5], wk);

            for (int cp = 0; cp < 3; ++cp) {
                int c0 = 2 * cp, c1 = 2 * cp + 1;
                for (int d = 0; d < 3; ++d) {
                    const double* ud = u_r[d].data();
                    const double* p0 = Psi_r[c0].data();
                    const double* p1 = Psi_r[c1].data();
                    for (size_t i = 0; i < N3; ++i) { flux_r[0][i] = ud[i]*p0[i]; flux_r[1][i] = ud[i]*p1[i]; }
                    fft.forward_pair(flux_r[0], flux_r[1], g_hat[0], g_hat[1], wk);
                    for (int z = 0; z < N; ++z) {
                        double kz = k1d[z];
                        for (int y = 0; y < N; ++y) {
                            double ky = k1d[y];
                            size_t row = ((size_t)z * N + y) * N;
                            for (int x = 0; x < N; ++x) {
                                size_t idx = row + x;
                                if (!dealiased[idx]) continue;
                                double kd = (d == 0) ? (double)k1d[x] : ((d == 1) ? ky : kz);
                                // (-i kd) * (ar + i ai) = +kd * ai - i * kd * ar
                                rP[c0].r[idx] += kd * g_hat[0].i[idx];
                                rP[c0].i[idx] -= kd * g_hat[0].r[idx];
                                rP[c1].r[idx] += kd * g_hat[1].i[idx];
                                rP[c1].i[idx] -= kd * g_hat[1].r[idx];
                            }
                        }
                    }
                }
            }
            for (int c = 0; c < 6; ++c)
                for (size_t idx = 0; idx < N3; ++idx)
                    if (!dealiased[idx]) { rP[c].r[idx] = 0.0; rP[c].i[idx] = 0.0; }

            fft.forward_pair(T_r[0], T_r[1], T_hat[0], T_hat[1], wk);
            fft.forward_pair(T_r[2], T_r[3], T_hat[2], T_hat[3], wk);
            fft.forward_pair(T_r[4], T_r[5], T_hat[4], T_hat[5], wk);

            for (int z = 0; z < N; ++z) {
                double kz = k1d[z];
                for (int y = 0; y < N; ++y) {
                    double ky = k1d[y];
                    size_t row = ((size_t)z * N + y) * N;
                    for (int x = 0; x < N; ++x) {
                        size_t idx = row + x;
                        if (!dealiased[idx] || k2_arr[idx] == 0.0) {
                            pdiv[0].r[idx]=pdiv[0].i[idx]=pdiv[1].r[idx]=pdiv[1].i[idx]=pdiv[2].r[idx]=pdiv[2].i[idx]=0.0;
                            continue;
                        }
                        double kx = k1d[x], ik2 = 1.0 / k2_arr[idx];
                        // i * coef_stress * (k . T)
                        double a0r = kx*T_hat[0].r[idx] + ky*T_hat[3].r[idx] + kz*T_hat[4].r[idx];
                        double a0i = kx*T_hat[0].i[idx] + ky*T_hat[3].i[idx] + kz*T_hat[4].i[idx];
                        double a1r = kx*T_hat[3].r[idx] + ky*T_hat[1].r[idx] + kz*T_hat[5].r[idx];
                        double a1i = kx*T_hat[3].i[idx] + ky*T_hat[1].i[idx] + kz*T_hat[5].i[idx];
                        double a2r = kx*T_hat[4].r[idx] + ky*T_hat[5].r[idx] + kz*T_hat[2].r[idx];
                        double a2i = kx*T_hat[4].i[idx] + ky*T_hat[5].i[idx] + kz*T_hat[2].i[idx];
                        double f0r = -coef_stress*a0i, f0i = coef_stress*a0r;
                        double f1r = -coef_stress*a1i, f1i = coef_stress*a1r;
                        double f2r = -coef_stress*a2i, f2i = coef_stress*a2r;
                        double kdr = kx*f0r + ky*f1r + kz*f2r;
                        double kdi = kx*f0i + ky*f1i + kz*f2i;
                        pdiv[0].r[idx] = f0r - kdr*kx*ik2; pdiv[0].i[idx] = f0i - kdi*kx*ik2;
                        pdiv[1].r[idx] = f1r - kdr*ky*ik2; pdiv[1].i[idx] = f1i - kdi*ky*ik2;
                        pdiv[2].r[idx] = f2r - kdr*kz*ik2; pdiv[2].i[idx] = f2i - kdi*kz*ik2;
                        ru[0].r[idx] += pdiv[0].r[idx]; ru[0].i[idx] += pdiv[0].i[idx];
                        ru[1].r[idx] += pdiv[1].r[idx]; ru[1].i[idx] += pdiv[1].i[idx];
                        ru[2].r[idx] += pdiv[2].r[idx]; ru[2].i[idx] += pdiv[2].i[idx];
                    }
                }
            }
            if (out_Tfp) {
                out_Tfp->assign(kmax + 2, 0.0);
                for (size_t idx = 0; idx < N3; ++idx) {
                    int sh = shell_id[idx];
                    if (sh >= 1 && sh <= kmax) {
                        (*out_Tfp)[sh] += uh[0].r[idx]*pdiv[0].r[idx] + uh[0].i[idx]*pdiv[0].i[idx]
                                        + uh[1].r[idx]*pdiv[1].r[idx] + uh[1].i[idx]*pdiv[1].i[idx]
                                        + uh[2].r[idx]*pdiv[2].r[idx] + uh[2].i[idx]*pdiv[2].i[idx];
                    }
                }
            }
        } else {
            if (out_Tfp) out_Tfp->assign(kmax + 2, 0.0);
            if (out_Ep_shell) out_Ep_shell->assign(kmax + 2, 0.0);
        }

        // Constant-power isotropic forcing on 1 <= |k| <= 2
        double Ef_band = 0.0;
        for (size_t idx = 0; idx < N3; ++idx) {
            int sh = shell_id[idx];
            if (sh == 1 || sh == 2)
                Ef_band += 0.5 * (uh[0].r[idx]*uh[0].r[idx]+uh[0].i[idx]*uh[0].i[idx]
                                + uh[1].r[idx]*uh[1].r[idx]+uh[1].i[idx]*uh[1].i[idx]
                                + uh[2].r[idx]*uh[2].r[idx]+uh[2].i[idx]*uh[2].i[idx]);
        }
        double f_coef = (Ef_band > 1e-12) ? (P.eps_inj / (2.0 * Ef_band)) : 0.0;
        if (out_F) out_F->assign(kmax + 2, 0.0);
        for (size_t idx = 0; idx < N3; ++idx) {
            int sh = shell_id[idx];
            if (sh == 1 || sh == 2) {
                for (int d = 0; d < 3; ++d) {
                    ru[d].r[idx] += f_coef * uh[d].r[idx];
                    ru[d].i[idx] += f_coef * uh[d].i[idx];
                }
                if (out_F)
                    (*out_F)[sh] += f_coef * (uh[0].r[idx]*uh[0].r[idx]+uh[0].i[idx]*uh[0].i[idx]
                                            + uh[1].r[idx]*uh[1].r[idx]+uh[1].i[idx]*uh[1].i[idx]
                                            + uh[2].r[idx]*uh[2].r[idx]+uh[2].i[idx]*uh[2].i[idx]);
            }
        }
    };

    // Band-to-band triad transfer matrix on 8 bands
    const int NBANDS = 8;
    std::vector<int> band_lo(NBANDS), band_hi(NBANDS);
    {
        int edges[9]; edges[0] = 1; edges[8] = kmax + 1;
        for (int b = 1; b < 8; ++b) {
            int e = (int)std::lround(1.0 + (double)kmax * std::pow((double)b / 8.0, 1.35));
            if (e <= edges[b - 1]) e = edges[b - 1] + 1;
            if (e > kmax - (8 - b) + 1) e = kmax - (8 - b) + 1;
            edges[b] = e;
        }
        for (int b = 0; b < NBANDS; ++b) { band_lo[b] = edges[b]; band_hi[b] = edges[b + 1] - 1; }
    }

    auto compute_band_matrix = [&](const FieldC uh[3], std::vector<double>& Tmat) {
        std::vector<double> up[3], dummy(N3);
        for (int d = 0; d < 3; ++d) up[d].resize(N3);
        FieldC ztmp(N3), tmp0(N3), tmp1(N3);
        fft.backward_pair(uh[0], uh[1], up[0], up[1], wk);
        fft.backward_pair(uh[2], ztmp, up[2], dummy, wk);

        std::vector<std::vector<double>> uB(NBANDS * 3, std::vector<double>(N3));
        for (int b = 0; b < NBANDS; ++b) {
            for (size_t idx = 0; idx < N3; ++idx) {
                int sh = shell_id[idx];
                bool in = (sh >= band_lo[b] && sh <= band_hi[b]);
                tmp0.r[idx] = in ? uh[0].r[idx] : 0.0; tmp0.i[idx] = in ? uh[0].i[idx] : 0.0;
                tmp1.r[idx] = in ? uh[1].r[idx] : 0.0; tmp1.i[idx] = in ? uh[1].i[idx] : 0.0;
            }
            fft.backward_pair(tmp0, tmp1, uB[b*3+0], uB[b*3+1], wk);
            for (size_t idx = 0; idx < N3; ++idx) {
                int sh = shell_id[idx];
                bool in = (sh >= band_lo[b] && sh <= band_hi[b]);
                tmp0.r[idx] = in ? uh[2].r[idx] : 0.0; tmp0.i[idx] = in ? uh[2].i[idx] : 0.0;
            }
            fft.backward_pair(tmp0, ztmp, uB[b*3+2], dummy, wk);
        }

        Tmat.assign(NBANDS * NBANDS, 0.0);
        std::vector<double> advQ[3], gx(N3), gy(N3), gz(N3);
        for (int d = 0; d < 3; ++d) advQ[d].resize(N3);
        for (int Q = 0; Q < NBANDS; ++Q) {
            for (int d = 0; d < 3; ++d) {
                for (int z = 0; z < N; ++z)
                    for (int y = 0; y < N; ++y) {
                        double ky = k1d[y];
                        size_t row = ((size_t)z * N + y) * N;
                        for (int x = 0; x < N; ++x) {
                            size_t idx = row + x;
                            int sh = shell_id[idx];
                            if (sh >= band_lo[Q] && sh <= band_hi[Q]) {
                                double kx = k1d[x];
                                tmp0.r[idx] = -kx*uh[d].i[idx]; tmp0.i[idx] = kx*uh[d].r[idx];
                                tmp1.r[idx] = -ky*uh[d].i[idx]; tmp1.i[idx] = ky*uh[d].r[idx];
                            } else {
                                tmp0.r[idx]=tmp0.i[idx]=tmp1.r[idx]=tmp1.i[idx]=0.0;
                            }
                        }
                    }
                fft.backward_pair(tmp0, tmp1, gx, gy, wk);
                for (int z = 0; z < N; ++z) {
                    double kz = k1d[z];
                    for (int y = 0; y < N; ++y) {
                        size_t row = ((size_t)z * N + y) * N;
                        for (int x = 0; x < N; ++x) {
                            size_t idx = row + x;
                            int sh = shell_id[idx];
                            if (sh >= band_lo[Q] && sh <= band_hi[Q]) {
                                tmp0.r[idx] = -kz*uh[d].i[idx]; tmp0.i[idx] = kz*uh[d].r[idx];
                            } else { tmp0.r[idx] = tmp0.i[idx] = 0.0; }
                        }
                    }
                }
                fft.backward_pair(tmp0, ztmp, gz, dummy, wk);
                for (size_t i = 0; i < N3; ++i)
                    advQ[d][i] = -(up[0][i]*gx[i] + up[1][i]*gy[i] + up[2][i]*gz[i]);
            }
            for (int K = 0; K < NBANDS; ++K) {
                double acc = 0.0;
                for (size_t i = 0; i < N3; ++i)
                    acc += uB[K*3+0][i]*advQ[0][i] + uB[K*3+1][i]*advQ[1][i] + uB[K*3+2][i]*advQ[2][i];
                Tmat[Q*NBANDS + K] = acc / (double)N3;
            }
        }
    };

    std::vector<double> acc_Ef(kmax+2,0), acc_Ep(kmax+2,0), acc_Tff(kmax+2,0), acc_Tfp(kmax+2,0);
    std::vector<double> acc_Df(kmax+2,0), acc_F(kmax+2,0), acc_Pif_neg(kmax+2,0);
    std::vector<double> acc_re2(kmax+2,0), acc_re4(kmax+2,0), acc_u2(kmax+2,0), acc_u4(kmax+2,0), acc_mcnt(kmax+2,0);
    std::vector<double> acc_Tmat(NBANDS*NBANDS, 0.0);
    int n_stat = 0, n_mat = 0;
    double acc_E=0, acc_eps_f=0, acc_eps_p_exch=0, acc_eps_p_dir=0, acc_trC=0;
    double lam_min_global=1e30, max_div_u=0, max_Tff_sum=0, max_Tmat_asym=0, acc_gu2=0, acc_gu4=0;

    std::vector<double> ef_u(N3), ef_u2(N3), ef_P(N3), ef_P2(N3);
    for (size_t i = 0; i < N3; ++i) {
        ef_u[i] = std::exp(-visc_rate[i] * P.dt);
        ef_u2[i] = ef_u[i] * ef_u[i];
        ef_P[i] = std::exp(-poly_diff_rate[i] * P.dt);
        ef_P2[i] = ef_P[i] * ef_P[i];
    }

    auto t0 = std::chrono::steady_clock::now();
    std::vector<double> Tff_s, Tfp_s, F_s, Ep_s;

    // Integrating-Factor Adams-Bashforth 2 (1 RHS eval per step -> 2x faster than RK2, 2nd-order accurate!)
    for (int step = 0; step < P.nsteps; ++step) {
        bool do_stat = (step >= P.start_stat && ((step - P.start_stat) % P.stat_every == 0));
        double eps_p_dir = 0.0, lam_min = 1e30, mean_trC = 3.0;

        compute_rhs(u_hat, Psi_hat, rhs_u, rhs_P,
                    do_stat ? &Tff_s : nullptr,
                    do_stat ? &Tfp_s : nullptr,
                    do_stat ? &F_s : nullptr,
                    (do_stat && has_poly) ? &Ep_s : nullptr,
                    &eps_p_dir, &lam_min, &mean_trC);
        if (has_poly && lam_min < lam_min_global) lam_min_global = lam_min;

        if (do_stat) {
            n_stat++;
            double E_now=0, ef_now=0, ep_ex=0, Tff_sum=0;
            for (int k = 1; k <= kmax; ++k) {
                acc_Tff[k] += Tff_s[k]; acc_Tfp[k] += Tfp_s[k]; acc_F[k] += F_s[k];
                if (has_poly) acc_Ep[k] += Ep_s[k];
                Tff_sum += Tff_s[k]; ep_ex -= Tfp_s[k];
            }
            max_Tff_sum = std::max(max_Tff_sum, std::abs(Tff_sum));
            double cum = 0.0;
            for (int k = 1; k <= kmax; ++k) { cum -= Tff_s[k]; if (cum < 0.0) acc_Pif_neg[k] += 1.0; }

            for (int z = 0; z < N; ++z) {
                double kz = k1d[z];
                for (int y = 0; y < N; ++y) {
                    double ky = k1d[y];
                    size_t row = ((size_t)z * N + y) * N;
                    for (int x = 0; x < N; ++x) {
                        size_t idx = row + x;
                        int sh = shell_id[idx];
                        if (sh < 1 || sh > kmax) continue;
                        double k2 = k2_arr[idx];
                        double u0r=u_hat[0].r[idx], u0i=u_hat[0].i[idx];
                        double u1r=u_hat[1].r[idx], u1i=u_hat[1].i[idx];
                        double u2r=u_hat[2].r[idx], u2i=u_hat[2].i[idx];
                        double kx = k1d[x];
                        double dr = kx*u0r + ky*u1r + kz*u2r, di = kx*u0i + ky*u1i + kz*u2i;
                        double divv = std::sqrt(dr*dr + di*di);
                        if (divv > max_div_u) max_div_u = divv;

                        double u2 = u0r*u0r + u0i*u0i + u1r*u1r + u1i*u1i + u2r*u2r + u2i*u2i;
                        double ef_m = 0.5 * u2;
                        if (use_synth) {
                            double df_solv = 2.0 * P.nu_s * k2 * ef_m;
                            double tfp_sy = -2.0 * (visc_rate[idx] - P.nu_s * k2) * ef_m;
                            acc_Df[sh] += df_solv; acc_Tfp[sh] += tfp_sy;
                            ef_now += df_solv; ep_ex -= tfp_sy;
                        } else {
                            double df_m = 2.0 * visc_rate[idx] * ef_m;
                            acc_Df[sh] += df_m; ef_now += df_m;
                        }
                        acc_Ef[sh] += ef_m; E_now += ef_m;
                        acc_re2[sh] += (u0r*u0r + u1r*u1r + u2r*u2r) / 3.0;
                        acc_re4[sh] += (u0r*u0r*u0r*u0r + u1r*u1r*u1r*u1r + u2r*u2r*u2r*u2r) / 3.0;
                        acc_u2[sh] += u2; acc_u4[sh] += u2*u2; acc_mcnt[sh] += 1.0;
                    }
                }
            }
            acc_E += E_now; acc_eps_f += ef_now; acc_eps_p_exch += ep_ex;
            acc_eps_p_dir += eps_p_dir; acc_trC += mean_trC;

            // Real-space gradient flatness
            for (int z = 0; z < N; ++z)
                for (int y = 0; y < N; ++y) {
                    size_t row = ((size_t)z * N + y) * N;
                    for (int x = 0; x < N; ++x) {
                        double kx = k1d[x];
                        wk.r[row+x] = -kx * u_hat[0].i[row+x];
                        wk.i[row+x] =  kx * u_hat[0].r[row+x];
                    }
                }
            fft.backward(wk);
            double s2 = 0.0, s4 = 0.0;
            for (size_t i = 0; i < N3; ++i) { double g = wk.r[i]; double g2 = g*g; s2 += g2; s4 += g2*g2; }
            acc_gu2 += s2 / (double)N3; acc_gu4 += s4 / (double)N3;

            if ((n_stat - 1) % 6 == 0) {
                std::vector<double> tm;
                compute_band_matrix(u_hat, tm);
                n_mat++;
                for (int q = 0; q < NBANDS; ++q)
                    for (int k = 0; k < NBANDS; ++k) {
                        acc_Tmat[q*NBANDS + k] += tm[q*NBANDS + k];
                        double asym = std::abs(tm[q*NBANDS + k] + tm[k*NBANDS + q]);
                        if (asym > max_Tmat_asym) max_Tmat_asym = asym;
                    }
            }
        }

        // IF-AB2 advance (step 0 uses IF-Euler)
        if (step == 0) {
            for (size_t i = 0; i < N3; ++i) {
                double eu = ef_u[i];
                for (int d = 0; d < 3; ++d) {
                    u_hat[d].r[i] = eu * (u_hat[d].r[i] + P.dt * rhs_u[d].r[i]);
                    u_hat[d].i[i] = eu * (u_hat[d].i[i] + P.dt * rhs_u[d].i[i]);
                    prev_u[d].r[i] = rhs_u[d].r[i]; prev_u[d].i[i] = rhs_u[d].i[i];
                }
                if (has_poly) {
                    double eP = ef_P[i];
                    for (int c = 0; c < 6; ++c) {
                        Psi_hat[c].r[i] = eP * (Psi_hat[c].r[i] + P.dt * rhs_P[c].r[i]);
                        Psi_hat[c].i[i] = eP * (Psi_hat[c].i[i] + P.dt * rhs_P[c].i[i]);
                        prev_P[c].r[i] = rhs_P[c].r[i]; prev_P[c].i[i] = rhs_P[c].i[i];
                    }
                }
            }
        } else {
            double c1 = 1.5 * P.dt, c2 = 0.5 * P.dt;
            for (size_t i = 0; i < N3; ++i) {
                double eu = ef_u[i], eu2 = ef_u2[i];
                for (int d = 0; d < 3; ++d) {
                    double nr = rhs_u[d].r[i], ni = rhs_u[d].i[i];
                    u_hat[d].r[i] = eu * (u_hat[d].r[i] + c1 * nr) - c2 * eu2 * prev_u[d].r[i];
                    u_hat[d].i[i] = eu * (u_hat[d].i[i] + c1 * ni) - c2 * eu2 * prev_u[d].i[i];
                    prev_u[d].r[i] = nr; prev_u[d].i[i] = ni;
                }
                if (has_poly) {
                    double eP = ef_P[i], eP2 = ef_P2[i];
                    for (int c = 0; c < 6; ++c) {
                        double nr = rhs_P[c].r[i], ni = rhs_P[c].i[i];
                        Psi_hat[c].r[i] = eP * (Psi_hat[c].r[i] + c1 * nr) - c2 * eP2 * prev_P[c].r[i];
                        Psi_hat[c].i[i] = eP * (Psi_hat[c].i[i] + c1 * ni) - c2 * eP2 * prev_P[c].i[i];
                        prev_P[c].r[i] = nr; prev_P[c].i[i] = ni;
                    }
                }
            }
        }

        if ((step + 1) % std::max(1, P.nsteps / 5) == 0) {
            double E_chk = 0.0;
            for (size_t i = 0; i < N3; ++i)
                E_chk += 0.5 * (u_hat[0].r[i]*u_hat[0].r[i]+u_hat[0].i[i]*u_hat[0].i[i]
                              + u_hat[1].r[i]*u_hat[1].r[i]+u_hat[1].i[i]*u_hat[1].i[i]
                              + u_hat[2].r[i]*u_hat[2].r[i]+u_hat[2].i[i]*u_hat[2].i[i]);
            double elap = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            std::printf("  [%s] step %5d/%d (%.1fs): E=%.4f trC=%.2f lam_min_C=%.3e\n",
                        P.out_prefix.c_str(), step + 1, P.nsteps, elap, E_chk, mean_trC, lam_min_global);
        }
    }

    double inv_n = 1.0 / (double)std::max(1, n_stat);
    double E_avg = acc_E * inv_n, eps_f_avg = acc_eps_f * inv_n;
    double eps_p_exch_avg = acc_eps_p_exch * inv_n, eps_p_dir_avg = acc_eps_p_dir * inv_n;
    double trC_avg = acc_trC * inv_n;
    double urms = std::sqrt(2.0 * E_avg / 3.0);
    double tau_L = (2.0 * PI) / urms;
    double De_eff = has_poly ? (P.tau_p / tau_L) : 0.0;
    double eps_tot = eps_f_avg + eps_p_exch_avg;
    double eta = std::pow(P.nu_s*P.nu_s*P.nu_s / std::max(eps_f_avg, 1e-12), 0.25);
    double lam = std::sqrt(15.0 * P.nu_s * urms * urms / std::max(eps_f_avg, 1e-12));
    double Re_lam = urms * lam / P.nu_s;
    double grad_flat = (acc_gu4 * inv_n) / std::pow(acc_gu2 * inv_n, 2.0);

    std::ofstream fspec(P.out_prefix + "_spectra.dat");
    fspec << "# k Ef Ep Tff Tfp Df F Pif P_cum Df_cum nu_eff gamma_p Kurt_re Flat_u2 P_Pif_neg\n";
    double Pif_cum = 0.0, P_cum = 0.0, Df_cum = 0.0, P_max = -1e30;
    int k_rev = 0;
    for (int k = 1; k <= kmax; ++k) {
        double Ef = acc_Ef[k]*inv_n, Ep = acc_Ep[k]*inv_n;
        double Tff = acc_Tff[k]*inv_n, Tfp = acc_Tfp[k]*inv_n;
        double Df = acc_Df[k]*inv_n, Fk = acc_F[k]*inv_n;
        Pif_cum -= Tff; P_cum -= Tfp; Df_cum += Df;
        if (P_cum > P_max) { P_max = P_cum; k_rev = k; }
        double gp = (Ef > 1e-30) ? (-Tfp / (2.0 * Ef)) : 0.0;
        double nueff = P.nu_s + gp / (double)(k * k);
        double cnt = std::max(1.0, acc_mcnt[k]);
        double m_re2 = acc_re2[k]/cnt, m_re4 = acc_re4[k]/cnt;
        double m_u2 = acc_u2[k]/cnt, m_u4 = acc_u4[k]/cnt;
        double Kurt = (m_re2 > 1e-30) ? (m_re4 / (m_re2*m_re2)) : 0.0;
        double Flat = (m_u2 > 1e-30) ? (m_u4 / (m_u2*m_u2)) : 0.0;
        double pneg = acc_Pif_neg[k] * inv_n;
        fspec << k << " " << Ef << " " << Ep << " " << Tff << " " << Tfp << " "
              << Df << " " << Fk << " " << Pif_cum << " " << P_cum << " " << Df_cum << " "
              << nueff << " " << gp << " " << Kurt << " " << Flat << " " << pneg << "\n";
    }
    fspec.close();

    std::ofstream fmat(P.out_prefix + "_triads.dat");
    fmat << "# band k_lo k_hi Pi_fwd Pi_bwd Pi_net Theta_eq(bwd/fwd)\n";
    double inv_m = 1.0 / (double)std::max(1, n_mat);
    for (int b = 0; b < NBANDS - 1; ++b) {
        double fwd = 0.0, bwd = 0.0;
        for (int Q = 0; Q <= b; ++Q)
            for (int K = b + 1; K < NBANDS; ++K) {
                double val = acc_Tmat[Q*NBANDS + K] * inv_m;
                if (val > 0.0) fwd += val; else bwd += (-val);
            }
        double theta = (fwd > 1e-30) ? (bwd / fwd) : 0.0;
        fmat << b << " " << band_lo[b] << " " << band_hi[b] << " "
             << fwd << " " << bwd << " " << (fwd - bwd) << " " << theta << "\n";
    }
    fmat.close();

    if (!P.save_u_file.empty()) {
        std::ofstream fout(P.save_u_file, std::ios::binary);
        for (int d = 0; d < 3; ++d) {
            fout.write(reinterpret_cast<const char*>(u_hat[d].r.data()), N3 * sizeof(double));
            fout.write(reinterpret_cast<const char*>(u_hat[d].i.data()), N3 * sizeof(double));
        }
        std::printf("[SAVE] Saved velocity checkpoint to %s\n", P.save_u_file.c_str());
    }

    double delta_P_back = P_max - eps_p_exch_avg;
    std::printf("[SUMMARY %s] N=%d nu_p=%.4g tau_p=%.3g De_eff=%.3f Re_lam=%.1f urms=%.3f eta=%.4f kmax*eta=%.2f\n",
                P.out_prefix.c_str(), N, P.nu_p, P.tau_p, De_eff, Re_lam, urms, eta, kmax * eta);
    std::printf("  eps_f=%.4f eps_p_exch=%.4f eps_p_dir=%.4f eps_tot=%.4f ep/et=%.3f trC=%.2f grad_flat=%.2f\n",
                eps_f_avg, eps_p_exch_avg, eps_p_dir_avg, eps_tot,
                eps_p_exch_avg / std::max(eps_tot, 1e-12), trC_avg, grad_flat);
    std::printf("  P_max=%.4f at k_rev=%d, Delta_P_back=%.4f (%.1f%% of eps_f), max_div=%.2e max_Tff_sum=%.2e max_Tmat_asym=%.2e lam_min_C=%.2e\n",
                P_max, k_rev, delta_P_back, 100.0 * delta_P_back / std::max(eps_f_avg, 1e-12),
                max_div_u, max_Tff_sum, max_Tmat_asym, lam_min_global);
    return 0;
}
