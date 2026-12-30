// gaussian_closure.cpp
// Exact Equal-Time 2D Incompressible Correlated-Gaussian (OU / Kraichnan) Triplet Closure Benchmark.
// Reads the exact DNS isotropic spectrum E(k) from eulerian_spec.csv (or generates pure K41/mixed k^-5/3)
// and evolves an exact 2D incompressible Gaussian Markov velocity field with identical equal-time
// two-point correlation tensor B_{ab}(r) (hence identical S2^{u_par}, S2^{u_perp}, S2^theta) and
// scale-dependent Ornstein-Uhlenbeck correlation time tau_c(k) = c_tau * (eps * k^2)^(-1/3)
// (or Kraichnan small-tau limit), tracking equilateral triplets from the exact same 6 initial sizes l0.
//
// Compile: g++ -O3 -march=native -ffast-math -std=c++17 gaussian_closure.cpp -o gaussian_closure -ldl -lm

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <dlfcn.h>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static constexpr double PI = 3.141592653589793238462643383279502884;
static constexpr double TWO_PI = 2.0 * PI;

struct Cplxf {
    float r, i;
    inline Cplxf() : r(0), i(0) {}
    inline Cplxf(float re, float im) : r(re), i(im) {}
    inline Cplxf conj() const { return {r, -i}; }
};

struct FFTW3f2D {
    typedef float fftwf_complex[2];
    typedef void* fftwf_plan;
    int N, NH;
    void* lib = nullptr;
    fftwf_plan plan_c2r = nullptr;
    void (*exec_c2r)(fftwf_plan, fftwf_complex*, float*) = nullptr;
    void (*destroy_plan)(fftwf_plan) = nullptr;
    std::vector<Cplxf> ctmp;

    explicit FFTW3f2D(int n) : N(n), NH(n / 2 + 1) {
        for (const char* cand : {"libfftw3f.so.3", "libfftw3f.so", "libfftw3f.dylib", "/opt/homebrew/lib/libfftw3f.dylib"}) {
            lib = dlopen(cand, RTLD_LAZY | RTLD_GLOBAL);
            if (lib) break;
        }
        if (!lib) { std::cerr << "dlopen failed for libfftw3f\n"; std::exit(1); }
        auto mk_c2r = (fftwf_plan(*)(int,int,fftwf_complex*,float*,unsigned))dlsym(lib, "fftwf_plan_dft_c2r_2d");
        exec_c2r = (void(*)(fftwf_plan,fftwf_complex*,float*))dlsym(lib, "fftwf_execute_dft_c2r");
        destroy_plan = (void(*)(fftwf_plan))dlsym(lib, "fftwf_destroy_plan");
        ctmp.resize(static_cast<size_t>(N) * NH);
        std::vector<float> rtmp(static_cast<size_t>(N) * N, 0.0f);
        plan_c2r = mk_c2r(N, N, reinterpret_cast<fftwf_complex*>(ctmp.data()), rtmp.data(), 64);
    }
    ~FFTW3f2D() { if (destroy_plan && plan_c2r) destroy_plan(plan_c2r); }
    void c2r(std::vector<Cplxf>& in, std::vector<float>& out) const {
        exec_c2r(plan_c2r, reinterpret_cast<fftwf_complex*>(in.data()), out.data());
    }
};

struct PeriodicCubicSpline2D {
    int N;
    double dx, inv_dx, sm_denom;
    std::vector<double> cprime, inv_denom, q_vec;

    explicit PeriodicCubicSpline2D(int n) : N(n), dx(TWO_PI / n), inv_dx(n / TWO_PI) {
        const double a = 1.0/6.0, b = 2.0/3.0, c = 1.0/6.0, gamma = -b;
        std::vector<double> diag(N, b);
        diag[0] = b - gamma; diag[N-1] = b - (a*c)/gamma;
        cprime.resize(N); inv_denom.resize(N);
        inv_denom[0] = 1.0 / diag[0]; cprime[0] = c * inv_denom[0];
        for (int i = 1; i < N; ++i) {
            double d = diag[i] - a * cprime[i-1];
            inv_denom[i] = 1.0 / d;
            cprime[i] = (i < N-1) ? (c * inv_denom[i]) : 0.0;
        }
        q_vec.assign(N, 0.0); q_vec[0] = gamma; q_vec[N-1] = c;
        solve_tridiag(q_vec.data());
        sm_denom = 1.0 + q_vec[0] - 0.25 * q_vec[N-1];
    }
    inline void solve_tridiag(double* x) const {
        const double a = 1.0/6.0;
        x[0] *= inv_denom[0];
        for (int i = 1; i < N; ++i) x[i] = (x[i] - a * x[i-1]) * inv_denom[i];
        for (int i = N-2; i >= 0; --i) x[i] -= cprime[i] * x[i+1];
    }
    inline void solve_1d(double* x) const {
        solve_tridiag(x);
        double fact = (x[0] - 0.25 * x[N-1]) / sm_denom;
        for (int i = 0; i < N; ++i) x[i] -= fact * q_vec[i];
    }
    void prefilter_pair(const std::vector<float>& ux, const std::vector<float>& uy,
                        std::vector<double>& cx, std::vector<double>& cy) const {
        cx.resize(static_cast<size_t>(N)*N); cy.resize(static_cast<size_t>(N)*N);
        for (int y = 0; y < N; ++y) {
            double *rx = &cx[static_cast<size_t>(y)*N], *ry = &cy[static_cast<size_t>(y)*N];
            const float *sx = &ux[static_cast<size_t>(y)*N], *sy = &uy[static_cast<size_t>(y)*N];
            for (int x = 0; x < N; ++x) { rx[x] = sx[x]; ry[x] = sy[x]; }
            solve_1d(rx); solve_1d(ry);
        }
        std::vector<double> colx(N), coly(N);
        for (int x = 0; x < N; ++x) {
            for (int y = 0; y < N; ++y) { colx[y] = cx[static_cast<size_t>(y)*N+x]; coly[y] = cy[static_cast<size_t>(y)*N+x]; }
            solve_1d(colx.data()); solve_1d(coly.data());
            for (int y = 0; y < N; ++y) { cx[static_cast<size_t>(y)*N+x] = colx[y]; cy[static_cast<size_t>(y)*N+x] = coly[y]; }
        }
    }
    inline void eval_vel(const double* cx, const double* cy, double x, double y, double& ux, double& uy) const {
        double gx = x * inv_dx, gy = y * inv_dx;
        double fx = std::floor(gx), fy = std::floor(gy);
        double sx = gx - fx, sy = gy - fy;
        int mask = N - 1;
        int ix = static_cast<int>(static_cast<long long>(fx) & mask);
        int iy = static_cast<int>(static_cast<long long>(fy) & mask);
        double sx2 = sx*sx, sx3 = sx2*sx, ox = 1.0 - sx;
        double wx[4] = {(ox*ox*ox)/6.0, (3*sx3 - 6*sx2 + 4)/6.0, (-3*sx3 + 3*sx2 + 3*sx + 1)/6.0, sx3/6.0};
        double sy2 = sy*sy, sy3 = sy2*sy, oy = 1.0 - sy;
        double wy[4] = {(oy*oy*oy)/6.0, (3*sy3 - 6*sy2 + 4)/6.0, (-3*sy3 + 3*sy2 + 3*sy + 1)/6.0, sy3/6.0};
        int jx[4] = {(ix-1)&mask, ix, (ix+1)&mask, (ix+2)&mask};
        double vx = 0, vy = 0;
        for (int a = 0; a < 4; ++a) {
            size_t row = static_cast<size_t>((iy+a-1)&mask) * N;
            vx += wy[a] * (wx[0]*cx[row+jx[0]] + wx[1]*cx[row+jx[1]] + wx[2]*cx[row+jx[2]] + wx[3]*cx[row+jx[3]]);
            vy += wy[a] * (wx[0]*cy[row+jx[0]] + wx[1]*cy[row+jx[1]] + wx[2]*cy[row+jx[2]] + wx[3]*cy[row+jx[3]]);
        }
        ux = vx; uy = vy;
    }
};

struct TripletGeom { double S, chi, z, R_rms; };
inline TripletGeom compute_geom(double x1, double y1, double x2, double y2, double x3, double y3) {
    double xc = (x1+x2+x3)/3.0, yc = (y1+y2+y3)/3.0;
    double dx1=x1-xc, dy1=y1-yc, dx2=x2-xc, dy2=y2-yc, dx3=x3-xc, dy3=y3-yc;
    double c11=(dx1*dx1+dx2*dx2+dx3*dx3)/3.0, c22=(dy1*dy1+dy2*dy2+dy3*dy3)/3.0, c12=(dx1*dy1+dx2*dy2+dx3*dy3)/3.0;
    double tr=c11+c22, diff=c11-c22, disc=std::sqrt(diff*diff + 4.0*c12*c12);
    double lmax=0.5*(tr+disc), lmin=std::max(0.0, 0.5*(tr-disc));
    double chi=(lmax>1e-30) ? std::min(1.0, lmin/lmax) : 1.0;
    return {tr, chi, 2.0*std::sqrt(chi)/(1.0+chi), std::sqrt(3.0*tr)};
}

int main(int argc, char** argv) {
    int N = 256, n_releases = 3, n_trip = 6000;
    std::string spec_csv = "", outdir = ".";
    std::string spec_mode = "dns"; // "dns" or "k41"
    double eps = 0.35, c_tau = 0.5, tau_const = 0.0; // if tau_const > 0, Kraichnan short-time mode
    double dt = 0.004, T_trip = 8.0, eta_K = 0.01;
    uint64_t seed = 9994610ULL;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto nx = [&]() { return std::string(argv[++i]); };
        if (a == "--N") N = std::stoi(nx());
        else if (a == "--spec") spec_csv = nx();
        else if (a == "--outdir") outdir = nx();
        else if (a == "--spec-mode") spec_mode = nx();
        else if (a == "--eps") eps = std::stod(nx());
        else if (a == "--c-tau") c_tau = std::stod(nx());
        else if (a == "--tau-const") tau_const = std::stod(nx());
        else if (a == "--eta") eta_K = std::stod(nx());
        else if (a == "--dt") dt = std::stod(nx());
        else if (a == "--T-trip") T_trip = std::stod(nx());
        else if (a == "--n-releases") n_releases = std::stoi(nx());
        else if (a == "--n-trip") n_trip = std::stoi(nx());
        else if (a == "--seed") seed = std::stoull(nx());
    }

    int NH = N / 2 + 1, kmax = N / 3;
    size_t NN = static_cast<size_t>(N) * N, NS = static_cast<size_t>(N) * NH;
    double dx = TWO_PI / N;

    // Load DNS shell spectrum E(k)
    std::vector<double> Ek_shell(kmax + 2, 0.0);
    if (!spec_csv.empty()) {
        std::ifstream f(spec_csv);
        std::string line;
        std::getline(f, line);
        while (std::getline(f, line)) {
            int k = 0; double ek = 0;
            if (std::sscanf(line.c_str(), "%d,%lf", &k, &ek) == 2) {
                if (k >= 1 && k <= kmax) Ek_shell[k] = ek;
            }
        }
    }
    if (spec_mode == "k41") {
        // Pure mixed/K41 spectrum matching total energy of DNS for k >= 2, with viscous cutoff at eta_K
        double E_dns_tot = 0.0;
        for (int k = 1; k <= kmax; ++k) E_dns_tot += Ek_shell[k];
        if (E_dns_tot <= 0.0) E_dns_tot = 3.0;
        double sum_k = 0.0;
        std::vector<double> raw(kmax + 2, 0.0);
        for (int k = 1; k <= kmax; ++k) {
            // Smooth low-k peak at k_I ~ 2.2, pure k^-5/3 inertial range, viscous rolloff
            double e = std::pow(static_cast<double>(k), -5.0/3.0) / (1.0 + std::pow(2.2 / k, 4.0))
                     * std::exp(-2.0 * std::pow(k * eta_K, 2.0));
            raw[k] = e; sum_k += e;
        }
        for (int k = 1; k <= kmax; ++k) Ek_shell[k] = raw[k] * (E_dns_tot / sum_k);
    }

    // Count weighted modes per shell so (1/2) sum_{shell} w_sym * sigma_mode^2 = Ek_shell[k]
    std::vector<int> shell_wcnt(kmax + 2, 0);
    for (int iy = 0; iy < N; ++iy) {
        int ky = (iy <= N/2) ? iy : (iy - N);
        for (int kx = 0; kx < NH; ++kx) {
            double km = std::sqrt(static_cast<double>(kx*kx + ky*ky));
            if (km <= 0.0 || km > kmax) continue;
            int kb = static_cast<int>(std::floor(km + 0.5));
            int ws = (kx == 0 || kx == N/2) ? 1 : 2;
            if (kb >= 1 && kb <= kmax) shell_wcnt[kb] += ws;
        }
    }

    struct OUMode {
        size_t id;
        int conj_id; // >= 0 only for kx == 0
        float decay; // exp(-dt / tau_k)
        float noise; // sqrt(var_k * (1 - decay^2)) / sqrt(2)
        float sigma; // sqrt(var_k) / sqrt(2)
        float kx_invk, ky_invk;
    };
    std::vector<OUMode> modes;
    for (int iy = 0; iy < N; ++iy) {
        int ky = (iy <= N/2) ? iy : (iy - N);
        for (int kx = 0; kx < NH; ++kx) {
            if (kx == 0 && ky <= 0) continue;
            double km = std::sqrt(static_cast<double>(kx*kx + ky*ky));
            if (km <= 0.0 || km > kmax) continue;
            int kb = static_cast<int>(std::floor(km + 0.5));
            if (kb < 1 || kb > kmax || shell_wcnt[kb] == 0) continue;
            double var_mode = 2.0 * Ek_shell[kb] / shell_wcnt[kb]; // E[|th_k|^2]
            double tau_k = (tau_const > 0.0) ? tau_const
                         : (c_tau * std::pow(eps, -1.0/3.0) * std::pow(km, -2.0/3.0));
            double dec = std::exp(-dt / tau_k);
            double sig = std::sqrt(0.5 * var_mode);
            double noi = sig * std::sqrt(std::max(0.0, 1.0 - dec * dec));
            size_t id = static_cast<size_t>(iy) * NH + kx;
            int cid = (kx == 0) ? ((N - iy) * NH) : -1;
            modes.push_back({id, cid, static_cast<float>(dec), static_cast<float>(noi),
                             static_cast<float>(sig), static_cast<float>(kx/km), static_cast<float>(ky/km)});
        }
    }

    FFTW3f2D fft(N);
    PeriodicCubicSpline2D spline(N);
    std::vector<Cplxf> th_h(NS, {0,0}), ctmp(NS, {0,0});
    std::vector<float> ux_p(NN), uy_p(NN);
    std::vector<double> spl_cx, spl_cy;
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> N01(0.0, 1.0);
    std::uniform_real_distribution<double> U2pi(0.0, TWO_PI);

    auto init_field = [&]() {
        std::fill(th_h.begin(), th_h.end(), Cplxf{0,0});
        for (const auto& m : modes) {
            Cplxf v = {static_cast<float>(m.sigma * N01(rng)), static_cast<float>(m.sigma * N01(rng))};
            th_h[m.id] = v;
            if (m.conj_id >= 0) th_h[m.conj_id] = v.conj();
        }
    };
    auto step_ou = [&]() {
        for (const auto& m : modes) {
            Cplxf v = {m.decay * th_h[m.id].r + static_cast<float>(m.noise * N01(rng)),
                       m.decay * th_h[m.id].i + static_cast<float>(m.noise * N01(rng))};
            th_h[m.id] = v;
            if (m.conj_id >= 0) th_h[m.conj_id] = v.conj();
        }
    };
    auto build_vel_spline = [&]() {
        std::fill(ctmp.begin(), ctmp.end(), Cplxf{0,0});
        for (const auto& m : modes) {
            Cplxf t = th_h[m.id];
            ctmp[m.id] = {-m.ky_invk * t.i, m.ky_invk * t.r};
            if (m.conj_id >= 0) ctmp[m.conj_id] = ctmp[m.id].conj();
        }
        fft.c2r(ctmp, ux_p);
        std::fill(ctmp.begin(), ctmp.end(), Cplxf{0,0});
        for (const auto& m : modes) {
            Cplxf t = th_h[m.id];
            ctmp[m.id] = {m.kx_invk * t.i, -m.kx_invk * t.r};
            if (m.conj_id >= 0) ctmp[m.conj_id] = ctmp[m.id].conj();
        }
        fft.c2r(ctmp, uy_p);
        spline.prefilter_pair(ux_p, uy_p, spl_cx, spl_cy);
    };

    const std::array<double, 6> mult_dx = {0.5, 1.0, 2.0, 4.0, 8.0, 16.0};
    std::array<double, 6> l0_list;
    for (int s = 0; s < 6; ++s) l0_list[s] = mult_dx[s] * dx;
    const int NSZ = 6, NT = n_trip, TOTAL = NSZ * NT;
    int n_steps = static_cast<int>(std::round(T_trip / dt));

    std::vector<int> sample_steps;
    for (int k : {1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128}) if (k <= n_steps) sample_steps.push_back(k);
    double cur = 160.0;
    while (static_cast<int>(std::round(cur)) <= n_steps) {
        int st = static_cast<int>(std::round(cur));
        if (sample_steps.empty() || st > sample_steps.back()) sample_steps.push_back(st);
        cur *= 1.15;
    }
    if (sample_steps.empty() || sample_steps.back() != n_steps) sample_steps.push_back(n_steps);
    const int NTIMES = static_cast<int>(sample_steps.size());

    std::array<double, 6> hist_t_targets = {0.05, 0.15, 0.4, 1.0, 2.5, T_trip};
    std::array<int, 6> hist_steps;
    for (int h = 0; h < 6; ++h) hist_steps[h] = std::max(1, std::min(n_steps, static_cast<int>(std::round(hist_t_targets[h]/dt))));

    struct MomAcc {
        double S1=0, S2=0, lnS=0, lnS2=0, chi1=0, chi2=0, z1=0, p_col05=0, omc2=0, cov=0;
        long long cnt=0;
    };
    std::vector<std::vector<MomAcc>> mom(NSZ, std::vector<MomAcc>(NTIMES));
    constexpr int NB_CHI = 50, NB_LNS = 90;
    const double LNS_MIN = -16.0, LNS_MAX = 4.0;
    std::vector<long long> hist_chi(NSZ*6*NB_CHI, 0), hist_lns(NSZ*6*NB_LNS, 0);

    const double GAM_FSLE = std::sqrt(2.0);
    std::vector<double> R_thresh;
    for (double r = 0.75 * dx; r <= 2.5; r *= GAM_FSLE) R_thresh.push_back(r);
    const int NTH = static_cast<int>(R_thresh.size());
    std::vector<std::vector<double>> exit_tau(NSZ, std::vector<double>(NTH, 0.0)), exit_chi(NSZ, std::vector<double>(NTH, 0.0));
    std::vector<std::vector<long long>> exit_tcnt(NSZ, std::vector<long long>(NTH, 0)), exit_cnt(NSZ, std::vector<long long>(NTH, 0));

    std::vector<double> px(TOTAL*3), py(TOTAL*3), vx1(TOTAL*3), vy1(TOTAL*3);

    for (int rel = 0; rel < n_releases; ++rel) {
        init_field();
        for (int sz = 0; sz < NSZ; ++sz) {
            double a0 = l0_list[sz] / std::sqrt(3.0);
            for (int j = 0; j < NT; ++j) {
                double xc = U2pi(rng), yc = U2pi(rng), phi = U2pi(rng);
                size_t b = static_cast<size_t>(sz*NT + j) * 3;
                for (int v = 0; v < 3; ++v) {
                    double ang = phi + v * (TWO_PI / 3.0);
                    px[b+v] = xc + a0 * std::cos(ang);
                    py[b+v] = yc + a0 * std::sin(ang);
                }
            }
        }
        std::vector<int> next_th(TOTAL, 0);
        std::vector<double> prev_t(TOTAL, -1.0);
        for (int sz = 0; sz < NSZ; ++sz) {
            int k0 = 0; while (k0 < NTH && R_thresh[k0] <= l0_list[sz]*1.0001) ++k0;
            for (int j = 0; j < NT; ++j) next_th[sz*NT + j] = k0;
        }
        build_vel_spline();
        int ptr = 0;
        for (int s = 1; s <= n_steps; ++s) {
            double t_now = s * dt;
            // Heun / RK2 synchronized with exact Gaussian OU field step
            for (size_t p = 0; p < px.size(); ++p) spline.eval_vel(spl_cx.data(), spl_cy.data(), px[p], py[p], vx1[p], vy1[p]);
            step_ou();
            build_vel_spline();
            for (size_t p = 0; p < px.size(); ++p) {
                double vx2, vy2;
                spline.eval_vel(spl_cx.data(), spl_cy.data(), px[p] + dt*vx1[p], py[p] + dt*vy1[p], vx2, vy2);
                px[p] += 0.5 * dt * (vx1[p] + vx2);
                py[p] += 0.5 * dt * (vy1[p] + vy2);
            }
            if (s <= 400 || s % 4 == 0) {
                for (int sz = 0; sz < NSZ; ++sz)
                    for (int j = 0; j < NT; ++j) {
                        int tid = sz*NT + j, k = next_th[tid];
                        if (k >= NTH) continue;
                        size_t b = static_cast<size_t>(tid)*3;
                        auto g = compute_geom(px[b], py[b], px[b+1], py[b+1], px[b+2], py[b+2]);
                        while (k < NTH && g.R_rms >= R_thresh[k]) {
                            exit_chi[sz][k] += g.chi; exit_cnt[sz][k] += 1;
                            if (prev_t[tid] >= 0.0 && k > 0) { exit_tau[sz][k-1] += (t_now - prev_t[tid]); exit_tcnt[sz][k-1] += 1; }
                            prev_t[tid] = t_now; ++k;
                        }
                        next_th[tid] = k;
                    }
            }
            if (ptr < NTIMES && s == sample_steps[ptr]) {
                for (int sz = 0; sz < NSZ; ++sz) {
                    auto& acc = mom[sz][ptr];
                    for (int j = 0; j < NT; ++j) {
                        size_t b = static_cast<size_t>(sz*NT + j)*3;
                        auto g = compute_geom(px[b], py[b], px[b+1], py[b+1], px[b+2], py[b+2]);
                        double lns = std::log(std::max(g.S, 1e-30));
                        acc.S1 += g.S; acc.S2 += g.S*g.S; acc.lnS += lns; acc.lnS2 += lns*lns;
                        acc.chi1 += g.chi; acc.chi2 += g.chi*g.chi; acc.z1 += g.z;
                        if (g.chi < 0.05) acc.p_col05 += 1.0;
                        acc.omc2 += (1.0 - g.chi)*(1.0 - g.chi);
                        acc.cov += lns * g.chi;
                        acc.cnt += 1;
                    }
                }
                ++ptr;
            }
            for (int h = 0; h < 6; ++h) if (s == hist_steps[h]) {
                for (int sz = 0; sz < NSZ; ++sz)
                    for (int j = 0; j < NT; ++j) {
                        size_t b = static_cast<size_t>(sz*NT + j)*3;
                        auto g = compute_geom(px[b], py[b], px[b+1], py[b+1], px[b+2], py[b+2]);
                        int bc = std::min(NB_CHI-1, std::max(0, static_cast<int>(g.chi*NB_CHI)));
                        double lns = std::log(std::max(g.S, 1e-30));
                        int bs = std::min(NB_LNS-1, std::max(0, static_cast<int>((lns-LNS_MIN)/(LNS_MAX-LNS_MIN)*NB_LNS)));
                        hist_chi[(sz*6+h)*NB_CHI + bc] += 1;
                        hist_lns[(sz*6+h)*NB_LNS + bs] += 1;
                    }
            }
        }
    }

    // Write outputs
    {
        std::ofstream f(outdir + "/gauss_moments.csv");
        f << std::setprecision(10) << "size_idx,l0,S0,t,S1,S2,lnS_mean,lnS_var,chi_mean,chi_var,z_mean,p_col05,omc2_mean,corr_lnS_chi\n";
        for (int sz = 0; sz < NSZ; ++sz) {
            double S0 = l0_list[sz]*l0_list[sz]/3.0;
            for (int ti = 0; ti < NTIMES; ++ti) {
                const auto& a = mom[sz][ti];
                double inv = 1.0 / std::max(1LL, a.cnt);
                double lm = a.lnS*inv, lv = std::max(0.0, a.lnS2*inv - lm*lm);
                double cm = a.chi1*inv, cv = std::max(0.0, a.chi2*inv - cm*cm);
                double cr = (lv > 1e-20 && cv > 1e-20) ? (a.cov*inv - lm*cm)/std::sqrt(lv*cv) : 0.0;
                f << sz << "," << l0_list[sz] << "," << S0 << "," << sample_steps[ti]*dt << ","
                  << a.S1*inv << "," << a.S2*inv << "," << lm << "," << lv << ","
                  << cm << "," << cv << "," << a.z1*inv << "," << a.p_col05*inv << "," << a.omc2*inv << "," << cr << "\n";
            }
        }
    }
    {
        std::ofstream f(outdir + "/gauss_hist_shape.csv");
        f << std::setprecision(10) << "size_idx,l0,snap_idx,t,bin,chi_mid,p_chi\n";
        double dchi = 1.0 / NB_CHI;
        for (int sz = 0; sz < NSZ; ++sz)
            for (int h = 0; h < 6; ++h) {
                long long tot = 0; for (int b = 0; b < NB_CHI; ++b) tot += hist_chi[(sz*6+h)*NB_CHI+b];
                double inv = 1.0 / (std::max(1LL, tot) * dchi);
                for (int b = 0; b < NB_CHI; ++b)
                    f << sz << "," << l0_list[sz] << "," << h << "," << hist_steps[h]*dt << ","
                      << b << "," << (b+0.5)*dchi << "," << hist_chi[(sz*6+h)*NB_CHI+b]*inv << "\n";
            }
    }
    {
        std::ofstream f(outdir + "/gauss_hist_lns.csv");
        f << std::setprecision(10) << "size_idx,l0,snap_idx,t,bin,lns_mid,p_lns\n";
        double dlns = (LNS_MAX - LNS_MIN) / NB_LNS;
        for (int sz = 0; sz < NSZ; ++sz)
            for (int h = 0; h < 6; ++h) {
                long long tot = 0; for (int b = 0; b < NB_LNS; ++b) tot += hist_lns[(sz*6+h)*NB_LNS+b];
                double inv = 1.0 / (std::max(1LL, tot) * dlns);
                for (int b = 0; b < NB_LNS; ++b)
                    f << sz << "," << l0_list[sz] << "," << h << "," << hist_steps[h]*dt << ","
                      << b << "," << LNS_MIN + (b+0.5)*dlns << "," << hist_lns[(sz*6+h)*NB_LNS+b]*inv << "\n";
            }
    }
    {
        std::ofstream f(outdir + "/gauss_fsle.csv");
        f << std::setprecision(10) << "size_idx,l0,k_idx,R_thresh,cnt_cross,chi_mean,cnt_tau,tau_mean,fsle\n";
        for (int sz = 0; sz < NSZ; ++sz)
            for (int k = 0; k < NTH; ++k) {
                long long cc = exit_cnt[sz][k], ct = exit_tcnt[sz][k];
                double tm = ct ? exit_tau[sz][k]/ct : 0.0;
                f << sz << "," << l0_list[sz] << "," << k << "," << R_thresh[k] << ","
                  << cc << "," << (cc ? exit_chi[sz][k]/cc : 0.0) << ","
                  << ct << "," << tm << "," << (tm > 1e-12 ? std::log(GAM_FSLE)/tm : 0.0) << "\n";
            }
    }
    std::cout << "Gaussian closure (" << spec_mode << ", c_tau=" << c_tau << ", tau_const=" << tau_const << ") DONE.\n";
    return 0;
}
