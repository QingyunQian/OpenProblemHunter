#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <complex>
#include <string>
#include <random>
#include <algorithm>
#include <chrono>
#include <omp.h>

using cd = std::complex<double>;
constexpr double PI = 3.14159265358979323846;
constexpr double TWO_PI = 2.0 * PI;

// ============================================================================
// 1. ZERO-DEPENDENCY MIXED-RADIX (2, 3, 5) STOCKHAM 1D & OPENMP 3D FFT
// ============================================================================
struct FFT1DPlan {
    int N;
    std::vector<int> radices;
    FFT1DPlan(int n = 1) : N(n) {
        int m = n;
        for (int r : {5, 3, 2}) {
            while (m % r == 0) { radices.push_back(r); m /= r; }
        }
        if (m != 1) {
            std::fprintf(stderr, "ERROR: N=%d has prime factor outside {2,3,5}\n", n);
            std::exit(1);
        }
    }
    void exec(cd *in, cd *buf, int sign) const {
        cd *src = in, *dst = buf;
        int s = 1;
        for (int r : radices) {
            int q = N / (r * s);
            int rs = r * s;
            double ang_rs = sign * TWO_PI / rs;
            double ang_r  = sign * TWO_PI / r;
            if (r == 2) {
                for (int m = 0; m < s; ++m) {
                    double th = ang_rs * m;
                    cd w1(std::cos(th), std::sin(th));
                    for (int j = 0; j < q; ++j) {
                        cd a0 = src[j * s + m];
                        cd a1 = w1 * src[(j + q) * s + m];
                        dst[j * rs + m]     = a0 + a1;
                        dst[j * rs + s + m] = a0 - a1;
                    }
                }
            } else if (r == 3) {
                double c1 = std::cos(ang_r), s1 = std::sin(ang_r);
                cd wr1(c1, s1), wr2(c1, -s1);
                for (int m = 0; m < s; ++m) {
                    double th = ang_rs * m;
                    cd w1(std::cos(th), std::sin(th));
                    cd w2 = w1 * w1;
                    for (int j = 0; j < q; ++j) {
                        cd a0 = src[j * s + m];
                        cd a1 = w1 * src[(j + q) * s + m];
                        cd a2 = w2 * src[(j + 2 * q) * s + m];
                        dst[j * rs + m]         = a0 + a1 + a2;
                        dst[j * rs + s + m]     = a0 + wr1 * a1 + wr2 * a2;
                        dst[j * rs + 2 * s + m] = a0 + wr2 * a1 + wr1 * a2;
                    }
                }
            } else if (r == 5) {
                cd wr[5];
                for (int k = 0; k < 5; ++k) wr[k] = cd(std::cos(ang_r * k), std::sin(ang_r * k));
                for (int m = 0; m < s; ++m) {
                    double th = ang_rs * m;
                    cd w1(std::cos(th), std::sin(th));
                    cd w2 = w1 * w1, w3 = w2 * w1, w4 = w2 * w2;
                    for (int j = 0; j < q; ++j) {
                        cd a0 = src[j * s + m];
                        cd a1 = w1 * src[(j + q) * s + m];
                        cd a2 = w2 * src[(j + 2 * q) * s + m];
                        cd a3 = w3 * src[(j + 3 * q) * s + m];
                        cd a4 = w4 * src[(j + 4 * q) * s + m];
                        dst[j * rs + m]         = a0 + a1 + a2 + a3 + a4;
                        dst[j * rs + s + m]     = a0 + wr[1]*a1 + wr[2]*a2 + wr[3]*a3 + wr[4]*a4;
                        dst[j * rs + 2 * s + m] = a0 + wr[2]*a1 + wr[4]*a2 + wr[1]*a3 + wr[3]*a4;
                        dst[j * rs + 3 * s + m] = a0 + wr[3]*a1 + wr[1]*a2 + wr[4]*a3 + wr[2]*a4;
                        dst[j * rs + 4 * s + m] = a0 + wr[4]*a1 + wr[3]*a2 + wr[2]*a3 + wr[1]*a4;
                    }
                }
            }
            s = rs;
            std::swap(src, dst);
        }
        if (src != in) std::memcpy(in, src, sizeof(cd) * N);
    }
};

void fft3d_inplace(std::vector<cd> &data, int N, int sign) {
    FFT1DPlan plan(N);
    size_t NN = (size_t)N * N;
    #pragma omp parallel
    {
        std::vector<cd> buf(N);
        #pragma omp for schedule(static)
        for (int xy = 0; xy < N * N; ++xy)
            plan.exec(&data[(size_t)xy * N], buf.data(), sign);
    }
    #pragma omp parallel
    {
        std::vector<cd> line(N), buf(N);
        #pragma omp for schedule(static)
        for (int x = 0; x < N; ++x)
            for (int z = 0; z < N; ++z) {
                for (int y = 0; y < N; ++y) line[y] = data[((size_t)x * N + y) * N + z];
                plan.exec(line.data(), buf.data(), sign);
                for (int y = 0; y < N; ++y) data[((size_t)x * N + y) * N + z] = line[y];
            }
    }
    #pragma omp parallel
    {
        std::vector<cd> line(N), buf(N);
        #pragma omp for schedule(static)
        for (int y = 0; y < N; ++y)
            for (int z = 0; z < N; ++z) {
                for (int x = 0; x < N; ++x) line[x] = data[((size_t)x * N + y) * N + z];
                plan.exec(line.data(), buf.data(), sign);
                for (int x = 0; x < N; ++x) data[((size_t)x * N + y) * N + z] = line[x];
            }
    }
    if (sign > 0) {
        double inv = 1.0 / ((double)N * NN);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < (size_t)N * NN; ++i) data[i] *= inv;
    }
}

// ============================================================================
// 2. EXACT 1D VORTEX PROFILE & BOUND MODE SOLVER
// ============================================================================
struct Vortex1D {
    double beta;
    int M;
    double dr;
    std::vector<double> r, f, a, fp, ap, psi, psip, phi_m, a_m;
    double wb = 0.88174542;
    double mu_over_v2 = TWO_PI;

    double eval(const std::vector<double> &arr, double rv, double tail) const {
        if (rv <= 0.0) return arr[0];
        double idx = rv / dr;
        int i = (int)idx;
        if (i >= M) return tail;
        double t = idx - i;
        return arr[i] * (1.0 - t) + arr[i + 1] * t;
    }
    double eval_f(double rv) const { return eval(f, rv, 1.0); }
    double eval_a(double rv) const { return eval(a, rv, 1.0); }
    double eval_fp(double rv) const { return eval(fp, rv, 0.0); }
    double eval_ap(double rv) const { return eval(ap, rv, 0.0); }
    double eval_psi(double rv) const { return eval(psi, rv, 0.0); }
    double eval_phim(double rv) const { return eval(phi_m, rv, 0.0); }
    double eval_am(double rv) const { return eval(a_m, rv, 0.0); }
};

Vortex1D build_vortex_1d(double beta, double rmax = 60.0, int M = 3000) {
    Vortex1D v;
    v.beta = beta; v.M = M; v.dr = rmax / M;
    v.r.resize(M + 1); v.f.resize(M + 1); v.a.resize(M + 1);
    v.fp.resize(M + 1); v.ap.resize(M + 1);
    double h = v.dr, h2 = h * h;

    if (beta < 1e-3) {
        for (int i = 0; i <= M; ++i) {
            v.r[i] = i * h; v.f[i] = std::tanh(0.6 * v.r[i]); v.a[i] = 0.0;
        }
        v.f[0] = 0.0; v.f[M] = 1.0;
        int K = M - 1;
        std::vector<double> dl(K), d(K), du(K), rhs(K);
        for (int it = 0; it < 25; ++it) {
            double maxr = 0.0;
            for (int k = 0; k < K; ++k) {
                int i = k + 1;
                double x = v.r[i], fi = v.f[i];
                double res = (v.f[i+1]-2*fi+v.f[i-1])/h2 + (v.f[i+1]-v.f[i-1])/(2*h*x) - fi/(x*x) - 0.5*(fi*fi-1.0)*fi;
                maxr = std::max(maxr, std::fabs(res));
                dl[k] = 1/h2 - 1/(2*h*x); d[k] = -2/h2 - 1/(x*x) - 1.5*fi*fi + 0.5;
                du[k] = 1/h2 + 1/(2*h*x); rhs[k] = -res;
            }
            if (maxr < 1e-12) break;
            for (int k = 1; k < K; ++k) { double w = dl[k]/d[k-1]; d[k] -= w*du[k-1]; rhs[k] -= w*rhs[k-1]; }
            std::vector<double> df(K);
            df[K-1] = rhs[K-1]/d[K-1];
            for (int k = K-2; k >= 0; --k) df[k] = (rhs[k] - du[k]*df[k+1])/d[k];
            for (int k = 0; k < K; ++k) v.f[k+1] = std::clamp(v.f[k+1]+df[k], 0.0, 1.0);
        }
    } else {
        double rv = 1.0 / std::sqrt(beta);
        for (int i = 0; i <= M; ++i) {
            v.r[i] = i * h; v.f[i] = std::tanh(0.8 * v.r[i]);
            v.a[i] = 1.0 - std::exp(-v.r[i]*v.r[i]/(2.0*rv*rv));
        }
        v.f[0] = 0.0; v.a[0] = 0.0; v.f[M] = 1.0; v.a[M] = 1.0;
        int K = M - 1;
        std::vector<double> A(4*K), B(4*K), C(4*K), R(2*K), dxv(2*K), Cp(4*K), Rp(2*K);
        auto inv2 = [](double m00, double m01, double m10, double m11, double out[4]) {
            double det = m00*m11 - m01*m10;
            out[0] = m11/det; out[1] = -m01/det; out[2] = -m10/det; out[3] = m00/det;
        };
        for (int it = 0; it < 35; ++it) {
            double maxr = 0.0;
            for (int k = 0; k < K; ++k) {
                int i = k + 1;
                double x = v.r[i], fi = v.f[i], ai = v.a[i];
                double rf = (v.f[i+1]-2*fi+v.f[i-1])/h2 + (v.f[i+1]-v.f[i-1])/(2*h*x) - std::pow((1-ai)/x,2)*fi - 0.5*(fi*fi-1)*fi;
                double ra = (v.a[i+1]-2*ai+v.a[i-1])/h2 - (v.a[i+1]-v.a[i-1])/(2*h*x) + beta*(1-ai)*fi*fi;
                R[2*k] = -rf; R[2*k+1] = -ra;
                maxr = std::max(maxr, std::max(std::fabs(rf), std::fabs(ra)));
                A[4*k]=1/h2-1/(2*h*x); A[4*k+1]=0; A[4*k+2]=0; A[4*k+3]=1/h2+1/(2*h*x);
                B[4*k]=-2/h2-std::pow((1-ai)/x,2)-1.5*fi*fi+0.5; B[4*k+1]=2*(1-ai)/(x*x)*fi;
                B[4*k+2]=2*beta*(1-ai)*fi; B[4*k+3]=-2/h2-beta*fi*fi;
                C[4*k]=1/h2+1/(2*h*x); C[4*k+1]=0; C[4*k+2]=0; C[4*k+3]=1/h2-1/(2*h*x);
            }
            if (maxr < 1e-12) break;
            for (int k = 0; k < K; ++k) {
                double M00=B[4*k], M01=B[4*k+1], M10=B[4*k+2], M11=B[4*k+3];
                double r0=R[2*k], r1=R[2*k+1];
                if (k > 0) {
                    double a00=A[4*k], a01=A[4*k+1], a10=A[4*k+2], a11=A[4*k+3];
                    double c00=Cp[4*(k-1)], c01=Cp[4*(k-1)+1], c10=Cp[4*(k-1)+2], c11=Cp[4*(k-1)+3];
                    M00 -= a00*c00+a01*c10; M01 -= a00*c01+a01*c11;
                    M10 -= a10*c00+a11*c10; M11 -= a10*c01+a11*c11;
                    r0 -= a00*Rp[2*(k-1)]+a01*Rp[2*(k-1)+1]; r1 -= a10*Rp[2*(k-1)]+a11*Rp[2*(k-1)+1];
                }
                double iv[4]; inv2(M00, M01, M10, M11, iv);
                Rp[2*k] = iv[0]*r0+iv[1]*r1; Rp[2*k+1] = iv[2]*r0+iv[3]*r1;
                if (k < K-1) {
                    double c00=C[4*k], c01=C[4*k+1], c10=C[4*k+2], c11=C[4*k+3];
                    Cp[4*k]=iv[0]*c00+iv[1]*c10; Cp[4*k+1]=iv[0]*c01+iv[1]*c11;
                    Cp[4*k+2]=iv[2]*c00+iv[3]*c10; Cp[4*k+3]=iv[2]*c01+iv[3]*c11;
                }
            }
            dxv[2*(K-1)] = Rp[2*(K-1)]; dxv[2*(K-1)+1] = Rp[2*(K-1)+1];
            for (int k = K-2; k >= 0; --k) {
                dxv[2*k]   = Rp[2*k]   - Cp[4*k]*dxv[2*(k+1)]   - Cp[4*k+1]*dxv[2*(k+1)+1];
                dxv[2*k+1] = Rp[2*k+1] - Cp[4*k+2]*dxv[2*(k+1)] - Cp[4*k+3]*dxv[2*(k+1)+1];
            }
            for (int k = 0; k < K; ++k) {
                v.f[k+1] = std::clamp(v.f[k+1]+dxv[2*k], 0.0, 1.0);
                v.a[k+1] = std::clamp(v.a[k+1]+dxv[2*k+1], 0.0, 1.0);
            }
        }
    }
    v.fp[0] = (v.f[1]-v.f[0])/h; v.ap[0] = 0.0;
    for (int i = 1; i < M; ++i) { v.fp[i] = (v.f[i+1]-v.f[i-1])/(2*h); v.ap[i] = (v.a[i+1]-v.a[i-1])/(2*h); }
    v.fp[M] = 0.0; v.ap[M] = 0.0;

    double mu = 0.0;
    for (int i = 1; i <= M; ++i) {
        double x = v.r[i];
        double eD = v.fp[i]*v.fp[i] + std::pow((1.0-v.a[i])/x * v.f[i], 2);
        double eB = (beta >= 1e-3) ? (1.0/beta)*std::pow(v.ap[i]/x, 2) : 0.0;
        double eV = 0.25*std::pow(v.f[i]*v.f[i]-1.0, 2);
        mu += TWO_PI * x * h * (eD + eB + eV);
    }
    v.mu_over_v2 = mu;

    v.psi.assign(M+1, 0.0); v.psip.assign(M+1, 0.0);
    v.phi_m.assign(M+1, 0.0); v.a_m.assign(M+1, 0.0);
    if (std::fabs(beta - 1.0) < 1e-3) {
        int M2 = std::min(M, (int)(18.0 / h));
        auto shoot = [&](double w2, bool store) -> double {
            double p = 1.0 - 0.25*w2*h*h, dp = -0.5*w2*h;
            if (store) { v.psi[0]=1.0; v.psip[0]=0.0; v.psi[1]=p; v.psip[1]=dp; }
            for (int i = 1; i < M2; ++i) {
                double x = v.r[i], f2 = v.f[i]*v.f[i];
                double f2h = 0.25*std::pow(v.f[i]+v.f[i+1],2), f2n = v.f[i+1]*v.f[i+1];
                auto rhs = [](double rv, double f2v, double w2v, double pv, double dpv) { return -dpv/rv + (f2v-w2v)*pv; };
                double k1p=dp, k1d=rhs(x,f2,w2,p,dp);
                double k2p=dp+0.5*h*k1d, k2d=rhs(x+0.5*h,f2h,w2,p+0.5*h*k1p,dp+0.5*h*k1d);
                double k3p=dp+0.5*h*k2d, k3d=rhs(x+0.5*h,f2h,w2,p+0.5*h*k2p,dp+0.5*h*k2d);
                double k4p=dp+h*k3d, k4d=rhs(x+h,f2n,w2,p+h*k3p,dp+h*k3d);
                p += h/6.0*(k1p+2*k2p+2*k3p+k4p); dp += h/6.0*(k1d+2*k2d+2*k3d+k4d);
                if (store) { v.psi[i+1]=p; v.psip[i+1]=dp; }
                if (!store) { if (p < 0.0) return -1.0; if (p > 10.0) return 1.0; }
            }
            return p;
        };
        double lo = 0.5, hi = 0.99;
        for (int it = 0; it < 80; ++it) { double mid = 0.5*(lo+hi); if (shoot(mid, false) > 0.0) lo = mid; else hi = mid; }
        double w2 = 0.5*(lo+hi); v.wb = std::sqrt(w2);
        shoot(w2, true);
        int icut = M2;
        for (int i = 100; i <= M2; ++i) if (std::fabs(v.psi[i]) > std::fabs(v.psi[i-1]) && v.r[i] > 7.0) { icut = i; break; }
        for (int i = icut; i <= M; ++i) { v.psi[i] = 0.0; v.psip[i] = 0.0; }
        double norm = 0.0;
        for (int i = 1; i <= M2; ++i) norm += TWO_PI * v.r[i] * v.psi[i]*v.psi[i] * h;
        double s = 1.0 / std::sqrt(norm);
        for (int i = 0; i <= M2; ++i) {
            v.psi[i]*=s; v.psip[i]*=s;
            v.phi_m[i] = v.f[i]*v.psi[i]/v.wb; v.a_m[i] = -v.psip[i]/v.wb;
        }
    }
    return v;
}

// ============================================================================
// 3. EXACT 3D PERIODIC EUCLIDEAN DISTANCE TRANSFORM
// ============================================================================
static void dt1d_periodic(const double *f, double *d, int n) {
    int m = 2 * n;
    std::vector<int> v(m);
    std::vector<double> z(m + 1);
    int k = 0;
    v[0] = 0; z[0] = -1e30; z[1] = +1e30;
    for (int q = 1; q < m; ++q) {
        double fq = f[q % n];
        double s;
        while (true) {
            double fvk = f[v[k] % n];
            s = ((fq + (double)q*q) - (fvk + (double)v[k]*v[k])) / (2.0 * (q - v[k]));
            if (s <= z[k]) {
                --k;
                if (k < 0) { k = 0; v[0] = q; z[0] = -1e30; z[1] = +1e30; break; }
            } else {
                ++k; v[k] = q; z[k] = s; z[k + 1] = +1e30; break;
            }
        }
    }
    k = 0;
    int off = n / 2;
    for (int q = off; q < off + n; ++q) {
        while (z[k + 1] < q) ++k;
        double diff = q - v[k];
        d[q % n] = diff * diff + f[v[k] % n];
    }
}

void compute_3d_distance_sq(const std::vector<uint8_t> &seed, std::vector<double> &dist2, int N) {
    size_t N3 = (size_t)N * N * N;
    const double INF = 1e12;
    dist2.resize(N3);
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < N3; ++i) dist2[i] = seed[i] ? 0.0 : INF;

    #pragma omp parallel
    {
        std::vector<double> f(N), d(N);
        #pragma omp for schedule(static)
        for (int xy = 0; xy < N * N; ++xy) {
            size_t base = (size_t)xy * N;
            for (int z = 0; z < N; ++z) f[z] = dist2[base + z];
            dt1d_periodic(f.data(), d.data(), N);
            for (int z = 0; z < N; ++z) dist2[base + z] = d[z];
        }
    }
    #pragma omp parallel
    {
        std::vector<double> f(N), d(N);
        #pragma omp for schedule(static)
        for (int x = 0; x < N; ++x)
            for (int z = 0; z < N; ++z) {
                for (int y = 0; y < N; ++y) f[y] = dist2[((size_t)x * N + y) * N + z];
                dt1d_periodic(f.data(), d.data(), N);
                for (int y = 0; y < N; ++y) dist2[((size_t)x * N + y) * N + z] = d[y];
            }
    }
    #pragma omp parallel
    {
        std::vector<double> f(N), d(N);
        #pragma omp for schedule(static)
        for (int y = 0; y < N; ++y)
            for (int z = 0; z < N; ++z) {
                for (int x = 0; x < N; ++x) f[x] = dist2[((size_t)x * N + y) * N + z];
                dt1d_periodic(f.data(), d.data(), N);
                for (int x = 0; x < N; ++x) dist2[((size_t)x * N + y) * N + z] = d[x];
            }
    }
}

static inline double smootherstep(double t) {
    if (t <= 0.0) return 0.0;
    if (t >= 1.0) return 1.0;
    return t * t * t * (10.0 + t * (-15.0 + 6.0 * t));
}
static inline double dsmootherstep(double t) {
    if (t <= 0.0 || t >= 1.0) return 0.0;
    return 30.0 * t * t * (1.0 - t) * (1.0 - t);
}

static inline double wrap_pi(double x) {
    while (x >  PI) x -= TWO_PI;
    while (x <= -PI) x += TWO_PI;
    return x;
}
static inline int sym_idx(int i, int j) {
    if (i > j) std::swap(i, j);
    static const int lut[3][3] = {{0,1,2},{1,3,4},{2,4,5}};
    return lut[i][j];
}

// ============================================================================
// 4. CONFIGURATION & OPTIMIZED 3D LATTICE STATE (CACHED LINKS & PLAQUETTES)
// ============================================================================
struct Config {
    std::string mode = "rd_network";
    std::string ic   = "quantum";
    std::string mask_type = "tube";
    std::string tij_type  = "centered";
    std::string out_prefix = "run";

    int N = 96;
    double dx = 0.5;
    double dt = 0.1;
    int nsteps = 400;
    int snap_every = 80;
    int mask_every = 5;
    int gw_start_step = 0;
    int diff_steps = 0;
    double diff_dt = 0.02;

    double beta = 1.0;
    double ms_code = 1.0;
    double prs_s = 1.0;
    bool expanding = false;
    double tau0 = 1.0;

    double Rc = 3.5;
    double taper = 1.0;

    double R0 = 10.0;
    double ellip = 0.0;
    double v_boost = 0.5;
    double amp_mode = 0.15;
    int bm_kind = 0;
    double l_corr = 4.0;
    double q_kcut = 0.0;
    double q_amp = 1.0;
    int seed = 42;
    int track_ng = 1;
    int threads = 16;
};

struct LatticeSim {
    Config cfg;
    int N;
    size_t N3;
    double dx, dt, inv_dx, inv_dx2;
    double kappa_g2;
    bool has_gauge;

    std::vector<double> phi_r, phi_i, pi_r, pi_i;
    std::vector<double> th[3], piA[3];
    std::vector<double> Ur[3], Ui[3];   // cached cos(th), -sin(th) so U = Ur + i Ui = e^{-i th}!
    std::vector<double> sinP[3];        // cached sin(P_01), sin(P_12), sin(P_20)

    static constexpr int NCH = 5;       // 0:core_S, 1:core_G, 2:rad_S, 3:rad_G, 4:NG
    std::vector<double> u_gw[NCH][6], du_gw[NCH][6];

    std::vector<double> w_core;
    std::vector<uint8_t> string_seed;
    std::vector<int8_t> wind[3];

    double tau = 1.0, a_cur = 1.0, H_cur = 0.0;
    Vortex1D v1d;

    inline size_t idx(int x, int y, int z) const { return ((size_t)x * N + y) * N + z; }

    LatticeSim(const Config &c) : cfg(c), N(c.N), N3((size_t)c.N * c.N * c.N),
        dx(c.dx), dt(c.dt), inv_dx(1.0/c.dx), inv_dx2(1.0/(c.dx*c.dx)) {
        kappa_g2 = 0.5 * cfg.beta * cfg.ms_code * cfg.ms_code;
        has_gauge = (cfg.beta > 1e-12);
        phi_r.assign(N3, 1.0); phi_i.assign(N3, 0.0);
        pi_r.assign(N3, 0.0);  pi_i.assign(N3, 0.0);
        for (int d = 0; d < 3; ++d) {
            th[d].assign(N3, 0.0); piA[d].assign(N3, 0.0);
            Ur[d].assign(N3, 1.0); Ui[d].assign(N3, 0.0);
            sinP[d].assign(N3, 0.0);
            wind[d].assign(N3, 0);
        }
        int nch_alloc = cfg.track_ng ? NCH : 4;
        for (int ch = 0; ch < nch_alloc; ++ch)
            for (int c6 = 0; c6 < 6; ++c6) {
                u_gw[ch][c6].assign(N3, 0.0);
                du_gw[ch][c6].assign(N3, 0.0);
            }
        w_core.assign(N3, 0.0);
        string_seed.assign(N3, 0);
        tau = cfg.expanding ? cfg.tau0 : 0.0;
        update_scale_factor(tau);
        v1d = build_vortex_1d(cfg.beta, 60.0, 3000);
    }

    void update_scale_factor(double t_val) {
        if (!cfg.expanding) { a_cur = 1.0; H_cur = 0.0; }
        else { a_cur = t_val / cfg.tau0; H_cur = 1.0 / t_val; }
    }
    double scale_factor_at(double t_val) const { return cfg.expanding ? (t_val / cfg.tau0) : 1.0; }

    void refresh_links_and_plaquettes() {
        if (!has_gauge) return;
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < N3; ++i) {
            Ur[0][i] = std::cos(th[0][i]); Ui[0][i] = -std::sin(th[0][i]);
            Ur[1][i] = std::cos(th[1][i]); Ui[1][i] = -std::sin(th[1][i]);
            Ur[2][i] = std::cos(th[2][i]); Ui[2][i] = -std::sin(th[2][i]);
        }
        #pragma omp parallel for collapse(3) schedule(static)
        for (int x = 0; x < N; ++x)
            for (int y = 0; y < N; ++y)
                for (int z = 0; z < N; ++z) {
                    size_t i0 = idx(x, y, z);
                    size_t ix = idx((x+1)%N, y, z), iy = idx(x, (y+1)%N, z), iz = idx(x, y, (z+1)%N);
                    sinP[0][i0] = std::sin(th[0][i0] + th[1][ix] - th[0][iy] - th[1][i0]);
                    sinP[1][i0] = std::sin(th[1][i0] + th[2][iy] - th[1][iz] - th[2][i0]);
                    sinP[2][i0] = std::sin(th[2][i0] + th[0][iz] - th[2][ix] - th[0][i0]);
                }
    }

    void solve_initial_gauss_law() {
        if (!has_gauge) return;
        std::vector<cd> rho_k(N3);
        double avg_rho = 0.0;
        #pragma omp parallel for reduction(+:avg_rho) schedule(static)
        for (size_t i = 0; i < N3; ++i) {
            double r = 2.0 * kappa_g2 * (phi_r[i] * pi_i[i] - phi_i[i] * pi_r[i]);
            rho_k[i] = cd(r, 0.0);
            avg_rho += r;
        }
        avg_rho /= (double)N3;
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < N3; ++i) rho_k[i] -= avg_rho;
        fft3d_inplace(rho_k, N, -1);

        std::vector<cd> buf(N3);
        for (int dir = 0; dir < 3; ++dir) {
            #pragma omp parallel for collapse(3) schedule(static)
            for (int kx = 0; kx < N; ++kx)
                for (int ky = 0; ky < N; ++ky)
                    for (int kz = 0; kz < N; ++kz) {
                        size_t id = idx(kx, ky, kz);
                        if (kx == 0 && ky == 0 && kz == 0) { buf[id] = cd(0,0); continue; }
                        double sx = std::sin(PI * kx / N), sy = std::sin(PI * ky / N), sz = std::sin(PI * kz / N);
                        double denom = 4.0 * (sx*sx + sy*sy + sz*sz);
                        int kd = (dir == 0 ? kx : (dir == 1 ? ky : kz));
                        double ang = PI * kd / N;
                        cd mult(0.0, -2.0 * std::sin(ang));
                        mult *= cd(std::cos(ang), std::sin(ang));
                        buf[id] = (dx * dx / denom) * mult * rho_k[id];
                    }
            fft3d_inplace(buf, N, +1);
            #pragma omp parallel for schedule(static)
            for (size_t i = 0; i < N3; ++i) piA[dir][i] = buf[i].real();
        }
    }

    double max_gauss_error() const {
        if (!has_gauge) return 0.0;
        double max_err = 0.0;
        #pragma omp parallel for collapse(3) reduction(max:max_err) schedule(static)
        for (int x = 0; x < N; ++x)
            for (int y = 0; y < N; ++y)
                for (int z = 0; z < N; ++z) {
                    size_t id = idx(x, y, z);
                    double divE = ((piA[0][id] - piA[0][idx((x+N-1)%N, y, z)])
                                 + (piA[1][id] - piA[1][idx(x, (y+N-1)%N, z)])
                                 + (piA[2][id] - piA[2][idx(x, y, (z+N-1)%N)])) * inv_dx2;
                    double j0 = 2.0 * kappa_g2 * (phi_r[id] * pi_i[id] - phi_i[id] * pi_r[id]);
                    max_err = std::max(max_err, std::fabs(divE - j0));
                }
        return max_err;
    }

    int detect_strings_and_mask() {
        int n_pierced = 0;
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < N3; ++i) string_seed[i] = 0;

        // Precompute link phase differences alpha_d = arg(Phi_a^* U_d Phi_b) ONCE per link (3x fewer atan2!)
        std::vector<double> dph[3];
        for (int d = 0; d < 3; ++d) dph[d].resize(N3);
        #pragma omp parallel for collapse(3) schedule(static)
        for (int x = 0; x < N; ++x)
            for (int y = 0; y < N; ++y)
                for (int z = 0; z < N; ++z) {
                    size_t id = idx(x, y, z);
                    size_t nb[3] = {idx((x+1)%N,y,z), idx(x,(y+1)%N,z), idx(x,y,(z+1)%N)};
                    for (int d = 0; d < 3; ++d) {
                        double ubr = Ur[d][id]*phi_r[nb[d]] - Ui[d][id]*phi_i[nb[d]];
                        double ubi = Ur[d][id]*phi_i[nb[d]] + Ui[d][id]*phi_r[nb[d]];
                        double re = phi_r[id]*ubr + phi_i[id]*ubi;
                        double im = phi_r[id]*ubi - phi_i[id]*ubr;
                        dph[d][id] = std::atan2(im, re);
                    }
                }

        #pragma omp parallel for collapse(3) reduction(+:n_pierced) schedule(static)
        for (int x = 0; x < N; ++x)
            for (int y = 0; y < N; ++y)
                for (int z = 0; z < N; ++z) {
                    int xp=(x+1)%N, yp=(y+1)%N, zp=(z+1)%N;
                    size_t i000=idx(x,y,z), i100=idx(xp,y,z), i010=idx(x,yp,z), i001=idx(x,y,zp);
                    size_t i110=idx(xp,yp,z), i011=idx(x,yp,zp), i101=idx(xp,y,zp);
                    // xy -> wind[2]
                    {
                        double p = th[0][i000] + th[1][i100] - th[0][i010] - th[1][i000];
                        double s = dph[0][i000] + dph[1][i100] - dph[0][i010] - dph[1][i000] + wrap_pi(p);
                        int w = (int)std::llround(s / TWO_PI);
                        wind[2][i000] = (int8_t)w;
                        if (w != 0) { ++n_pierced; string_seed[i000]=1; string_seed[i100]=1; string_seed[i010]=1; string_seed[i110]=1; }
                    }
                    // yz -> wind[0]
                    {
                        double p = th[1][i000] + th[2][i010] - th[1][i001] - th[2][i000];
                        double s = dph[1][i000] + dph[2][i010] - dph[1][i001] - dph[2][i000] + wrap_pi(p);
                        int w = (int)std::llround(s / TWO_PI);
                        wind[0][i000] = (int8_t)w;
                        if (w != 0) { ++n_pierced; string_seed[i000]=1; string_seed[i010]=1; string_seed[i001]=1; string_seed[i011]=1; }
                    }
                    // zx -> wind[1]
                    {
                        double p = th[2][i000] + th[0][i001] - th[2][i100] - th[0][i000];
                        double s = dph[2][i000] + dph[0][i001] - dph[2][i100] - dph[0][i000] + wrap_pi(p);
                        int w = (int)std::llround(s / TWO_PI);
                        wind[1][i000] = (int8_t)w;
                        if (w != 0) { ++n_pierced; string_seed[i000]=1; string_seed[i001]=1; string_seed[i100]=1; string_seed[i101]=1; }
                    }
                }

        if (cfg.mask_type == "higgs") {
            #pragma omp parallel for schedule(static)
            for (size_t i = 0; i < N3; ++i) {
                double p2 = phi_r[i]*phi_r[i] + phi_i[i]*phi_i[i];
                w_core[i] = std::clamp(1.0 - p2, 0.0, 1.0);
            }
        } else {
            if (n_pierced == 0) {
                #pragma omp parallel for schedule(static)
                for (size_t i = 0; i < N3; ++i) w_core[i] = 0.0;
            } else {
                std::vector<double> dist2;
                compute_3d_distance_sq(string_seed, dist2, N);
                double phys_dx_ms = std::pow(a_cur, cfg.prs_s) * cfg.ms_code * dx;
                double r_in = std::max(0.0, cfg.Rc - cfg.taper);
                double r_out = cfg.Rc + cfg.taper;
                double inv_2t = 1.0 / std::max(1e-6, 2.0 * cfg.taper);
                #pragma omp parallel for schedule(static)
                for (size_t i = 0; i < N3; ++i) {
                    double r_phys = std::sqrt(dist2[i]) * phys_dx_ms;
                    if (r_phys <= r_in) w_core[i] = 1.0;
                    else if (r_phys >= r_out) w_core[i] = 0.0;
                    else w_core[i] = 0.5 * (1.0 + std::cos(PI * (r_phys - r_in) * inv_2t));
                }
            }
        }
        return n_pierced;
    }

    void matter_kick(double dt_kick, double a_eval) {
        double a2 = a_eval * a_eval;
        double a2s = std::pow(a_eval, 2.0 * cfg.prs_s);
        double a2_pot = a2 * a2s * 0.5 * cfg.ms_code * cfg.ms_code;
        double inv_a2_g = std::pow(a_eval, 2.0 * (1.0 - cfg.prs_s));
        double j_pref = 2.0 * a2 * kappa_g2;

        #pragma omp parallel for collapse(3) schedule(static)
        for (int x = 0; x < N; ++x)
            for (int y = 0; y < N; ++y)
                for (int z = 0; z < N; ++z) {
                    size_t id = idx(x, y, z);
                    size_t xp = idx((x+1)%N,y,z), xm = idx((x+N-1)%N,y,z);
                    size_t yp = idx(x,(y+1)%N,z), ym = idx(x,(y+N-1)%N,z);
                    size_t zp = idx(x,y,(z+1)%N), zm = idx(x,y,(z+N-1)%N);
                    double pr0 = phi_r[id], pi0 = phi_i[id];

                    // U = Ur + i Ui = e^{-i th}. U* = Ur - i Ui = e^{+i th}.
                    double ux_r = Ur[0][id]*phi_r[xp] - Ui[0][id]*phi_i[xp];
                    double ux_i = Ur[0][id]*phi_i[xp] + Ui[0][id]*phi_r[xp];
                    double uy_r = Ur[1][id]*phi_r[yp] - Ui[1][id]*phi_i[yp];
                    double uy_i = Ur[1][id]*phi_i[yp] + Ui[1][id]*phi_r[yp];
                    double uz_r = Ur[2][id]*phi_r[zp] - Ui[2][id]*phi_i[zp];
                    double uz_i = Ur[2][id]*phi_i[zp] + Ui[2][id]*phi_r[zp];

                    double lap_r = ux_r + uy_r + uz_r
                                 + (Ur[0][xm]*phi_r[xm] + Ui[0][xm]*phi_i[xm])
                                 + (Ur[1][ym]*phi_r[ym] + Ui[1][ym]*phi_i[ym])
                                 + (Ur[2][zm]*phi_r[zm] + Ui[2][zm]*phi_i[zm])
                                 - 6.0 * pr0;
                    double lap_i = ux_i + uy_i + uz_i
                                 + (Ur[0][xm]*phi_i[xm] - Ui[0][xm]*phi_r[xm])
                                 + (Ur[1][ym]*phi_i[ym] - Ui[1][ym]*phi_r[ym])
                                 + (Ur[2][zm]*phi_i[zm] - Ui[2][zm]*phi_r[zm])
                                 - 6.0 * pi0;

                    double pot_fac = a2_pot * (pr0*pr0 + pi0*pi0 - 1.0);
                    pi_r[id] += dt_kick * (a2 * inv_dx2 * lap_r - pot_fac * pr0);
                    pi_i[id] += dt_kick * (a2 * inv_dx2 * lap_i - pot_fac * pi0);

                    if (has_gauge) {
                        double f0 = j_pref * (pr0*ux_i - pi0*ux_r)
                                  - inv_a2_g * inv_dx2 * ((sinP[0][id] - sinP[0][ym]) - (sinP[2][id] - sinP[2][zm]));
                        double f1 = j_pref * (pr0*uy_i - pi0*uy_r)
                                  - inv_a2_g * inv_dx2 * ((sinP[1][id] - sinP[1][zm]) - (sinP[0][id] - sinP[0][xm]));
                        double f2 = j_pref * (pr0*uz_i - pi0*uz_r)
                                  - inv_a2_g * inv_dx2 * ((sinP[2][id] - sinP[2][xm]) - (sinP[1][id] - sinP[1][ym]));
                        piA[0][id] += dt_kick * f0;
                        piA[1][id] += dt_kick * f1;
                        piA[2][id] += dt_kick * f2;
                    }
                }
    }

    void matter_drift(double dt_drift, double a_eval) {
        double inv_a2 = 1.0 / (a_eval * a_eval);
        double inv_a2g = 1.0 / std::pow(a_eval, 2.0 * (1.0 - cfg.prs_s));
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < N3; ++i) {
            phi_r[i] += dt_drift * inv_a2 * pi_r[i];
            phi_i[i] += dt_drift * inv_a2 * pi_i[i];
            if (has_gauge) {
                th[0][i] += dt_drift * inv_a2g * piA[0][i];
                th[1][i] += dt_drift * inv_a2g * piA[1][i];
                th[2][i] += dt_drift * inv_a2g * piA[2][i];
            }
        }
        refresh_links_and_plaquettes();
    }

    void diffuse_step(double dtau_diff) {
        refresh_links_and_plaquettes();
        double a2 = a_cur * a_cur;
        double a2s = std::pow(a_cur, 2.0 * cfg.prs_s);
        double pot_c = a2s * 0.5 * cfg.ms_code * cfg.ms_code;
        double j_pref = 2.0 * a2 * kappa_g2;
        std::vector<double> npr(N3), npi(N3), nth0, nth1, nth2;
        if (has_gauge) { nth0.resize(N3); nth1.resize(N3); nth2.resize(N3); }
        #pragma omp parallel for collapse(3) schedule(static)
        for (int x = 0; x < N; ++x)
            for (int y = 0; y < N; ++y)
                for (int z = 0; z < N; ++z) {
                    size_t id = idx(x, y, z);
                    size_t xp = idx((x+1)%N,y,z), xm = idx((x+N-1)%N,y,z);
                    size_t yp = idx(x,(y+1)%N,z), ym = idx(x,(y+N-1)%N,z);
                    size_t zp = idx(x,y,(z+1)%N), zm = idx(x,y,(z+N-1)%N);
                    double pr0 = phi_r[id], pi0 = phi_i[id];
                    double ux_r = Ur[0][id]*phi_r[xp] - Ui[0][id]*phi_i[xp];
                    double ux_i = Ur[0][id]*phi_i[xp] + Ui[0][id]*phi_r[xp];
                    double uy_r = Ur[1][id]*phi_r[yp] - Ui[1][id]*phi_i[yp];
                    double uy_i = Ur[1][id]*phi_i[yp] + Ui[1][id]*phi_r[yp];
                    double uz_r = Ur[2][id]*phi_r[zp] - Ui[2][id]*phi_i[zp];
                    double uz_i = Ur[2][id]*phi_i[zp] + Ui[2][id]*phi_r[zp];
                    double lap_r = ux_r + uy_r + uz_r
                                 + (Ur[0][xm]*phi_r[xm] + Ui[0][xm]*phi_i[xm])
                                 + (Ur[1][ym]*phi_r[ym] + Ui[1][ym]*phi_i[ym])
                                 + (Ur[2][zm]*phi_r[zm] + Ui[2][zm]*phi_i[zm]) - 6.0*pr0;
                    double lap_i = ux_i + uy_i + uz_i
                                 + (Ur[0][xm]*phi_i[xm] - Ui[0][xm]*phi_r[xm])
                                 + (Ur[1][ym]*phi_i[ym] - Ui[1][ym]*phi_r[ym])
                                 + (Ur[2][zm]*phi_i[zm] - Ui[2][zm]*phi_r[zm]) - 6.0*pi0;
                    double pf = pot_c * (pr0*pr0 + pi0*pi0 - 1.0);
                    npr[id] = pr0 + dtau_diff * (inv_dx2 * lap_r - pf * pr0);
                    npi[id] = pi0 + dtau_diff * (inv_dx2 * lap_i - pf * pi0);
                    if (has_gauge) {
                        nth0[id] = th[0][id] + dtau_diff * (j_pref*(pr0*ux_i - pi0*ux_r) - inv_dx2*((sinP[0][id]-sinP[0][ym]) - (sinP[2][id]-sinP[2][zm])));
                        nth1[id] = th[1][id] + dtau_diff * (j_pref*(pr0*uy_i - pi0*uy_r) - inv_dx2*((sinP[1][id]-sinP[1][zm]) - (sinP[0][id]-sinP[0][xm])));
                        nth2[id] = th[2][id] + dtau_diff * (j_pref*(pr0*uz_i - pi0*uz_r) - inv_dx2*((sinP[2][id]-sinP[2][xm]) - (sinP[1][id]-sinP[1][ym])));
                    }
                }
        phi_r.swap(npr); phi_i.swap(npi);
        if (has_gauge) { th[0].swap(nth0); th[1].swap(nth1); th[2].swap(nth2); }
        refresh_links_and_plaquettes();
    }

    // ========================================================================
    // 5. FAST 5-CHANNEL STRESS TENSOR & GW EVOLUTION
    // ========================================================================
    void gw_step(double t_eval, double dt_step, bool do_gw) {
        if (!do_gw) return;
        double a_now = scale_factor_at(t_eval);
        double a_half = scale_factor_at(t_eval + 0.5 * dt_step);
        double a2_now = a_now * a_now;
        double a2_half = a_half * a_half;
        double inv_a2_g = has_gauge ? (std::pow(a_now, 2.0*(1.0 - cfg.prs_s)) / (a2_now * kappa_g2)) : 0.0;
        double e_conv = inv_dx / std::pow(a_now, 2.0*(1.0 - cfg.prs_s));

        std::vector<double> ng_src[6];
        if (cfg.track_ng) {
            for (int c6 = 0; c6 < 6; ++c6) ng_src[c6].assign(N3, 0.0);
            if (cfg.mode == "circular_loop" && std::fabs(cfg.ellip) < 1e-12) {
                double arg = t_eval / cfg.R0;
                if (arg < 0.5 * PI - 1e-3) {
                    double R_ng = cfg.R0 * std::cos(arg);
                    double vr   = -std::sin(arg);
                    double gam  = 1.0 / std::cos(arg);
                    double mu_ng = v1d.mu_over_v2;
                    int nseg = std::max(256, (int)(TWO_PI * R_ng / (0.25 * dx)));
                    double ds = TWO_PI * R_ng / nseg;
                    double Lhalf = 0.5 * N * dx;
                    double inv_dv = 1.0 / (dx * dx * dx);
                    for (int s = 0; s < nseg; ++s) {
                        double ang = TWO_PI * (s + 0.5) / nseg;
                        double ca = std::cos(ang), sa = std::sin(ang);
                        double px = Lhalf + R_ng * ca, py = Lhalf + R_ng * sa, pz = Lhalf;
                        double vx = vr * ca, vy = vr * sa, tx = -sa, ty = ca;
                        double fac = mu_ng * ds * inv_dv;
                        double sxx = fac * (gam*vx*vx - tx*tx/gam);
                        double sxy = fac * (gam*vx*vy - tx*ty/gam);
                        double syy = fac * (gam*vy*vy - ty*ty/gam);
                        double fx = px*inv_dx - 0.5, fy = py*inv_dx - 0.5, fz = pz*inv_dx - 0.5;
                        int ix0 = ((int)std::floor(fx) % N + N) % N;
                        int iy0 = ((int)std::floor(fy) % N + N) % N;
                        int iz0 = ((int)std::floor(fz) % N + N) % N;
                        double wx1 = fx - std::floor(fx), wx0 = 1.0 - wx1;
                        double wy1 = fy - std::floor(fy), wy0 = 1.0 - wy1;
                        double wz1 = fz - std::floor(fz), wz0 = 1.0 - wz1;
                        for (int ox = 0; ox < 2; ++ox) {
                            int ix = (ix0+ox)%N; double wx = ox?wx1:wx0;
                            for (int oy = 0; oy < 2; ++oy) {
                                int iy = (iy0+oy)%N; double wy = oy?wy1:wy0;
                                for (int oz = 0; oz < 2; ++oz) {
                                    double w = wx * wy * (oz?wz1:wz0);
                                    size_t id = idx(ix, iy, (iz0+oz)%N);
                                    ng_src[0][id] += w * sxx;
                                    ng_src[1][id] += w * sxy;
                                    ng_src[3][id] += w * syy;
                                }
                            }
                        }
                    }
                }
            } else {
                double mu_ng = v1d.mu_over_v2;
                double manhattan = 2.0 / 3.0;
                double inv_a2_p = 1.0 / a2_now;
                double pot_c = 0.25 * std::pow(a_now, 2.0*cfg.prs_s) * cfg.ms_code * cfg.ms_code;
                #pragma omp parallel for collapse(3) schedule(static)
                for (int x = 0; x < N; ++x)
                    for (int y = 0; y < N; ++y)
                        for (int z = 0; z < N; ++z) {
                            size_t id = idx(x, y, z);
                            int w0 = wind[0][id], w1 = wind[1][id], w2 = wind[2][id];
                            if (w0 == 0 && w1 == 0 && w2 == 0) continue;
                            double tx = 0, ty = 0, tz = 0;
                            double Px = 0, Py = 0, Pz = 0, Etot = 0;
                            for (int dx_i = -1; dx_i <= 1; ++dx_i) {
                                int nx = (x + dx_i + N) % N;
                                for (int dy_i = -1; dy_i <= 1; ++dy_i) {
                                    int ny = (y + dy_i + N) % N;
                                    for (int dz_i = -1; dz_i <= 1; ++dz_i) {
                                        int nz = (z + dz_i + N) % N;
                                        size_t nb = idx(nx, ny, nz);
                                        tx += wind[0][nb]; ty += wind[1][nb]; tz += wind[2][nb];
                                        size_t nxp=idx((nx+1)%N,ny,nz), nxm=idx((nx+N-1)%N,ny,nz);
                                        size_t nyp=idx(nx,(ny+1)%N,nz), nym=idx(nx,(ny+N-1)%N,nz);
                                        size_t nzp=idx(nx,ny,(nz+1)%N), nzm=idx(nx,ny,(nz+N-1)%N);
                                        double dxr = 0.5*inv_dx*((Ur[0][nb]*phi_r[nxp]-Ui[0][nb]*phi_i[nxp]) - (Ur[0][nxm]*phi_r[nxm]+Ui[0][nxm]*phi_i[nxm]));
                                        double dxi = 0.5*inv_dx*((Ur[0][nb]*phi_i[nxp]+Ui[0][nb]*phi_r[nxp]) - (Ur[0][nxm]*phi_i[nxm]-Ui[0][nxm]*phi_r[nxm]));
                                        double dyr = 0.5*inv_dx*((Ur[1][nb]*phi_r[nyp]-Ui[1][nb]*phi_i[nyp]) - (Ur[1][nym]*phi_r[nym]+Ui[1][nym]*phi_i[nym]));
                                        double dyi = 0.5*inv_dx*((Ur[1][nb]*phi_i[nyp]+Ui[1][nb]*phi_r[nyp]) - (Ur[1][nym]*phi_i[nym]-Ui[1][nym]*phi_r[nym]));
                                        double dzr = 0.5*inv_dx*((Ur[2][nb]*phi_r[nzp]-Ui[2][nb]*phi_i[nzp]) - (Ur[2][nzm]*phi_r[nzm]+Ui[2][nzm]*phi_i[nzm]));
                                        double dzi = 0.5*inv_dx*((Ur[2][nb]*phi_i[nzp]+Ui[2][nb]*phi_r[nzp]) - (Ur[2][nzm]*phi_i[nzm]-Ui[2][nzm]*phi_r[nzm]));
                                        double pr = inv_a2_p*pi_r[nb], pi = inv_a2_p*pi_i[nb];
                                        Px += -2.0*(pr*dxr + pi*dxi); Py += -2.0*(pr*dyr + pi*dyi); Pz += -2.0*(pr*dzr + pi*dzi);
                                        double p2 = phi_r[nb]*phi_r[nb] + phi_i[nb]*phi_i[nb];
                                        Etot += pr*pr+pi*pi + dxr*dxr+dxi*dxi + dyr*dyr+dyi*dyi + dzr*dzr+dzi*dzi + pot_c*(p2-1)*(p2-1);
                                        if (has_gauge) {
                                            double Ex = 0.5*e_conv*(piA[0][nb]+piA[0][nxm]);
                                            double Ey = 0.5*e_conv*(piA[1][nb]+piA[1][nym]);
                                            double Ez = 0.5*e_conv*(piA[2][nb]+piA[2][nzm]);
                                            double Bx = 0.25*inv_dx2*(sinP[1][nb]+sinP[1][nym]+sinP[1][nzm]+sinP[1][idx(nx,(ny+N-1)%N,(nz+N-1)%N)]);
                                            double By = 0.25*inv_dx2*(sinP[2][nb]+sinP[2][nzm]+sinP[2][nxm]+sinP[2][idx((nx+N-1)%N,ny,(nz+N-1)%N)]);
                                            double Bz = 0.25*inv_dx2*(sinP[0][nb]+sinP[0][nxm]+sinP[0][nym]+sinP[0][idx((nx+N-1)%N,(ny+N-1)%N,nz)]);
                                            Px += -inv_a2_g*(Ey*Bz - Ez*By); Py += -inv_a2_g*(Ez*Bx - Ex*Bz); Pz += -inv_a2_g*(Ex*By - Ey*Bx);
                                            Etot += 0.5*inv_a2_g*(Ex*Ex+Ey*Ey+Ez*Ez+Bx*Bx+By*By+Bz*Bz);
                                        }
                                    }
                                }
                            }
                            double tnorm = std::sqrt(tx*tx+ty*ty+tz*tz);
                            if (tnorm < 1e-6) { tx=w0; ty=w1; tz=w2; tnorm=std::sqrt(tx*tx+ty*ty+tz*tz); }
                            tx/=tnorm; ty/=tnorm; tz/=tnorm;
                            double vx=0, vy=0, vz=0;
                            if (Etot > 1e-12) {
                                vx=Px/Etot; vy=Py/Etot; vz=Pz/Etot;
                                double vt = vx*tx+vy*ty+vz*tz;
                                vx-=vt*tx; vy-=vt*ty; vz-=vt*tz;
                                double v2 = vx*vx+vy*vy+vz*vz;
                                if (v2 > 0.90) { double sc = std::sqrt(0.90/v2); vx*=sc; vy*=sc; vz*=sc; }
                            }
                            double gam = 1.0 / std::sqrt(std::max(0.05, 1.0 - (vx*vx+vy*vy+vz*vz)));
                            double ds_com = (std::abs(w0)+std::abs(w1)+std::abs(w2)) * manhattan * dx;
                            double fac = mu_ng * ds_com * inv_dx * inv_dx * inv_dx;
                            double vv[3] = {vx,vy,vz}, tv[3] = {tx,ty,tz};
                            for (int i = 0; i < 3; ++i)
                                for (int j = i; j < 3; ++j)
                                    ng_src[sym_idx(i,j)][id] = fac * (gam*vv[i]*vv[j] - tv[i]*tv[j]/gam);
                        }
            }
        }

        bool use_fwd = (cfg.tij_type == "forward");
        int nch_active = cfg.track_ng ? NCH : 4;
        #pragma omp parallel for collapse(3) schedule(static)
        for (int x = 0; x < N; ++x)
            for (int y = 0; y < N; ++y)
                for (int z = 0; z < N; ++z) {
                    size_t id = idx(x, y, z);
                    size_t xp = idx((x+1)%N,y,z), xm = idx((x+N-1)%N,y,z);
                    size_t yp = idx(x,(y+1)%N,z), ym = idx(x,(y+N-1)%N,z);
                    size_t zp = idx(x,y,(z+1)%N), zm = idx(x,y,(z+N-1)%N);
                    double dpr[3], dpi[3];
                    size_t nbp[3] = {xp,yp,zp}, nbm[3] = {xm,ym,zm};
                    if (use_fwd) {
                        for (int d = 0; d < 3; ++d) {
                            dpr[d] = ((Ur[d][id]*phi_r[nbp[d]] - Ui[d][id]*phi_i[nbp[d]]) - phi_r[id]) * inv_dx;
                            dpi[d] = ((Ur[d][id]*phi_i[nbp[d]] + Ui[d][id]*phi_r[nbp[d]]) - phi_i[id]) * inv_dx;
                        }
                    } else {
                        for (int d = 0; d < 3; ++d) {
                            double fpr = Ur[d][id]*phi_r[nbp[d]] - Ui[d][id]*phi_i[nbp[d]];
                            double fpi = Ur[d][id]*phi_i[nbp[d]] + Ui[d][id]*phi_r[nbp[d]];
                            double bmr = Ur[d][nbm[d]]*phi_r[nbm[d]] + Ui[d][nbm[d]]*phi_i[nbm[d]];
                            double bmi = Ur[d][nbm[d]]*phi_i[nbm[d]] - Ui[d][nbm[d]]*phi_r[nbm[d]];
                            dpr[d] = 0.5 * inv_dx * (fpr - bmr);
                            dpi[d] = 0.5 * inv_dx * (fpi - bmi);
                        }
                    }
                    double E[3]={0,0,0}, B[3]={0,0,0};
                    if (has_gauge) {
                        if (use_fwd) {
                            E[0]=e_conv*piA[0][id]; E[1]=e_conv*piA[1][id]; E[2]=e_conv*piA[2][id];
                            B[0]=inv_dx2*sinP[1][id]; B[1]=inv_dx2*sinP[2][id]; B[2]=inv_dx2*sinP[0][id];
                        } else {
                            E[0]=0.5*e_conv*(piA[0][id]+piA[0][xm]);
                            E[1]=0.5*e_conv*(piA[1][id]+piA[1][ym]);
                            E[2]=0.5*e_conv*(piA[2][id]+piA[2][zm]);
                            B[0]=0.25*inv_dx2*(sinP[1][id]+sinP[1][ym]+sinP[1][zm]+sinP[1][idx(x,(y+N-1)%N,(z+N-1)%N)]);
                            B[1]=0.25*inv_dx2*(sinP[2][id]+sinP[2][zm]+sinP[2][xm]+sinP[2][idx((x+N-1)%N,y,(z+N-1)%N)]);
                            B[2]=0.25*inv_dx2*(sinP[0][id]+sinP[0][xm]+sinP[0][ym]+sinP[0][idx((x+N-1)%N,(y+N-1)%N,z)]);
                        }
                    }
                    double wc = w_core[id], wr = 1.0 - wc;
                    for (int i = 0; i < 3; ++i)
                        for (int j = i; j < 3; ++j) {
                            int c6 = sym_idx(i, j);
                            double s_sc = 2.0 * (dpr[i]*dpr[j] + dpi[i]*dpi[j]);
                            double s_ga = has_gauge ? (-inv_a2_g * (E[i]*E[j] + B[i]*B[j])) : 0.0;
                            double src[NCH] = {wc*s_sc, wc*s_ga, wr*s_sc, wr*s_ga, cfg.track_ng ? ng_src[c6][id] : 0.0};
                            for (int ch = 0; ch < nch_active; ++ch) {
                                const auto &u = u_gw[ch][c6];
                                double lap = (u[xp]+u[xm]+u[yp]+u[ym]+u[zp]+u[zm] - 6.0*u[id]) * inv_dx2;
                                du_gw[ch][c6][id] += dt_step * a2_now * (lap + src[ch]);
                            }
                        }
                }
        double coeff = dt_step / a2_half;
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < N3; ++i)
            for (int ch = 0; ch < nch_active; ++ch)
                for (int c6 = 0; c6 < 6; ++c6)
                    u_gw[ch][c6][i] += coeff * du_gw[ch][c6][i];
    }

    // ========================================================================
    // 6. FULL 5x5 CROSS-SPECTRAL MATRIX & DIAGNOSTICS
    // ========================================================================
    struct SnapshotDiagnostics {
        double tau, a, H, ln_ms_H;
        int n_pierced;
        double xi_str, gauss_err;
        double E_tot, E_core, E_rad, E_core_S, E_core_G, E_rad_S, E_rad_G;
        double E_pi, E_D, E_V, E_E, E_B;
        double v2_lag, core_vol_frac;
        int nbins;
        std::vector<double> k_phys_over_ms;
        std::vector<std::vector<double>> Xspec;
        std::vector<double> dn_s_dlnk, dn_AL_dlnk, dn_AT_dlnk;
    };

    static inline int ch_pair_idx(int a, int b) {
        if (a > b) std::swap(a, b);
        static const int lut[5][5] = {{0,1,2,3,4},{1,5,6,7,8},{2,6,9,10,11},{3,7,10,12,13},{4,8,11,13,14}};
        return lut[a][b];
    }

    SnapshotDiagnostics measure_snapshot() {
        SnapshotDiagnostics snap;
        snap.tau = tau; snap.a = a_cur; snap.H = H_cur;
        double H_phys = cfg.expanding ? (H_cur / a_cur) : 1.0;
        double ms_phys = cfg.ms_code * std::pow(a_cur, cfg.prs_s - 1.0);
        snap.ln_ms_H = cfg.expanding ? std::log(ms_phys / H_phys) : 0.0;
        snap.n_pierced = detect_strings_and_mask();
        snap.gauss_err = max_gauss_error();

        double com_L_str = (2.0 / 3.0) * snap.n_pierced * dx;
        double V_com = std::pow(N * dx, 3);
        snap.xi_str = cfg.expanding ? (com_L_str * (0.25 * tau * tau) / V_com) : com_L_str;

        double e_pi=0, e_D=0, e_V=0, e_E=0, e_B=0, ec_S=0, ec_G=0, er_S=0, er_G=0, lwE=0, lwL=0, volC=0;
        double a2 = a_cur * a_cur;
        double a2s = std::pow(a_cur, 2.0 * cfg.prs_s);
        double inv_a2_g_e = has_gauge ? (std::pow(a_cur, 2.0*(1.0 - cfg.prs_s)) / (a2 * kappa_g2)) : 0.0;
        double e_conv = inv_dx / std::pow(a_cur, 2.0*(1.0 - cfg.prs_s));

        #pragma omp parallel for collapse(3) reduction(+:e_pi,e_D,e_V,e_E,e_B,ec_S,ec_G,er_S,er_G,lwE,lwL,volC) schedule(static)
        for (int x = 0; x < N; ++x)
            for (int y = 0; y < N; ++y)
                for (int z = 0; z < N; ++z) {
                    size_t id = idx(x, y, z);
                    size_t xp = idx((x+1)%N,y,z), yp = idx(x,(y+1)%N,z), zp = idx(x,y,(z+1)%N);
                    double pr = pi_r[id]/a2, pi = pi_i[id]/a2;
                    double k_s = pr*pr + pi*pi;
                    double g_s = 0.0;
                    size_t nb[3] = {xp,yp,zp};
                    for (int d = 0; d < 3; ++d) {
                        double ur = Ur[d][id]*phi_r[nb[d]] - Ui[d][id]*phi_i[nb[d]] - phi_r[id];
                        double ui = Ur[d][id]*phi_i[nb[d]] + Ui[d][id]*phi_r[nb[d]] - phi_i[id];
                        g_s += (ur*ur + ui*ui) * inv_dx2;
                    }
                    double p2 = phi_r[id]*phi_r[id] + phi_i[id]*phi_i[id];
                    double v_s = 0.25 * a2s * cfg.ms_code * cfg.ms_code * (p2-1.0)*(p2-1.0);
                    double eg = 0.0, bg = 0.0;
                    if (has_gauge) {
                        for (int d = 0; d < 3; ++d) { double ev = e_conv*piA[d][id]; eg += 0.5*inv_a2_g_e*ev*ev; }
                        double p01 = th[0][id]+th[1][xp]-th[0][yp]-th[1][id];
                        double p12 = th[1][id]+th[2][yp]-th[1][zp]-th[2][id];
                        double p20 = th[2][id]+th[0][zp]-th[2][xp]-th[0][id];
                        bg = inv_a2_g_e * inv_dx2 * inv_dx2 * ((1-std::cos(p01))+(1-std::cos(p12))+(1-std::cos(p20)));
                    }
                    e_pi += k_s; e_D += g_s; e_V += v_s; e_E += eg; e_B += bg;
                    double wc = w_core[id], wr = 1.0 - wc;
                    volC += wc;
                    ec_S += wc*(k_s+g_s+v_s); ec_G += wc*(eg+bg);
                    er_S += wr*(k_s+g_s+v_s); er_G += wr*(eg+bg);
                    double e_loc = k_s+g_s+v_s+eg+bg, l_loc = k_s-g_s-v_s+eg-bg;
                    if (l_loc < 0.0) { lwE += (-l_loc)*e_loc; lwL += (-l_loc)*l_loc; }
                }
        double d3x = dx*dx*dx;
        snap.E_pi=e_pi*d3x; snap.E_D=e_D*d3x; snap.E_V=e_V*d3x; snap.E_E=e_E*d3x; snap.E_B=e_B*d3x;
        snap.E_core_S=ec_S*d3x; snap.E_core_G=ec_G*d3x; snap.E_rad_S=er_S*d3x; snap.E_rad_G=er_G*d3x;
        snap.E_core = snap.E_core_S + snap.E_core_G;
        snap.E_rad  = snap.E_rad_S  + snap.E_rad_G;
        snap.E_tot  = snap.E_core   + snap.E_rad;
        snap.core_vol_frac = volC / (double)N3;
        snap.v2_lag = (lwE > 1e-12) ? (1.0 + lwL/lwE) : 0.0;

        int nch_active = cfg.track_ng ? NCH : 4;
        int nbins = N/2 + 1;
        snap.nbins = nbins;
        snap.k_phys_over_ms.assign(nbins, 0.0);
        double dk = TWO_PI / (N * dx);
        double k_to_phys_ms = 1.0 / (std::pow(a_cur, cfg.prs_s) * cfg.ms_code);
        for (int b = 0; b < nbins; ++b) snap.k_phys_over_ms[b] = b * dk * k_to_phys_ms;
        for (int p = 0; p < 15; ++p) snap.Xspec.push_back(std::vector<double>(nbins, 0.0));

        std::vector<cd> hp[NCH], hx[NCH];
        for (int ch = 0; ch < nch_active; ++ch) { hp[ch].assign(N3, cd(0,0)); hx[ch].assign(N3, cd(0,0)); }
        std::vector<cd> comp_k[6];
        for (int c6 = 0; c6 < 6; ++c6) comp_k[c6].resize(N3);
        double inv_a2 = 1.0 / a2;

        for (int ch = 0; ch < nch_active; ++ch) {
            if ((ch == 1 || ch == 3) && !has_gauge) continue;
            for (int c6 = 0; c6 < 6; ++c6) {
                #pragma omp parallel for schedule(static)
                for (size_t i = 0; i < N3; ++i) comp_k[c6][i] = cd(du_gw[ch][c6][i] * inv_a2, 0.0);
                fft3d_inplace(comp_k[c6], N, -1);
            }
            #pragma omp parallel for collapse(3) schedule(static)
            for (int kx = 0; kx < N; ++kx)
                for (int ky = 0; ky < N; ++ky)
                    for (int kz = 0; kz < N; ++kz) {
                        size_t id = idx(kx, ky, kz);
                        int ix=(kx<=N/2)?kx:kx-N, iy=(ky<=N/2)?ky:ky-N, iz=(kz<=N/2)?kz:kz-N;
                        if (ix==0 && iy==0 && iz==0) continue;
                        double qx=2*inv_dx*std::sin(PI*ix/N), qy=2*inv_dx*std::sin(PI*iy/N), qz=2*inv_dx*std::sin(PI*iz/N);
                        double qn = std::sqrt(qx*qx+qy*qy+qz*qz);
                        double kh[3] = {qx/qn, qy/qn, qz/qn}, e1[3], e2[3];
                        if (std::fabs(kh[2]) < 0.9) { double n1=std::sqrt(kh[0]*kh[0]+kh[1]*kh[1]); e1[0]=-kh[1]/n1; e1[1]=kh[0]/n1; e1[2]=0; }
                        else { double n1=std::sqrt(kh[1]*kh[1]+kh[2]*kh[2]); e1[0]=0; e1[1]=-kh[2]/n1; e1[2]=kh[1]/n1; }
                        e2[0]=kh[1]*e1[2]-kh[2]*e1[1]; e2[1]=kh[2]*e1[0]-kh[0]*e1[2]; e2[2]=kh[0]*e1[1]-kh[1]*e1[0];
                        const double is2 = 0.7071067811865475244;
                        cd u00=comp_k[0][id], u01=comp_k[1][id], u02=comp_k[2][id], u11=comp_k[3][id], u12=comp_k[4][id], u22=comp_k[5][id];
                        auto con = [&](const double a[3], const double b[3]) -> cd {
                            return u00*(a[0]*b[0])+u11*(a[1]*b[1])+u22*(a[2]*b[2])
                                 + u01*(a[0]*b[1]+a[1]*b[0]) + u02*(a[0]*b[2]+a[2]*b[0]) + u12*(a[1]*b[2]+a[2]*b[1]);
                        };
                        hp[ch][id] = is2 * (con(e1,e1) - con(e2,e2));
                        hx[ch][id] = is2 * (con(e1,e2) + con(e2,e1));
                    }
        }

        std::vector<double> bin_cnt(nbins, 0.0), bin_km(nbins, 0.0);
        std::vector<std::vector<double>> bin_sum(15, std::vector<double>(nbins, 0.0));
        #pragma omp parallel
        {
            std::vector<double> l_cnt(nbins, 0.0), l_km(nbins, 0.0);
            std::vector<std::vector<double>> l_sum(15, std::vector<double>(nbins, 0.0));
            #pragma omp for collapse(3) schedule(static)
            for (int kx = 0; kx < N; ++kx)
                for (int ky = 0; ky < N; ++ky)
                    for (int kz = 0; kz < N; ++kz) {
                        int ix=(kx<=N/2)?kx:kx-N, iy=(ky<=N/2)?ky:ky-N, iz=(kz<=N/2)?kz:kz-N;
                        double kn = std::sqrt((double)(ix*ix+iy*iy+iz*iz));
                        int b = (int)std::llround(kn);
                        if (b <= 0 || b >= nbins) continue;
                        size_t id = idx(kx, ky, kz);
                        l_cnt[b] += 1.0; l_km[b] += kn * dk;
                        for (int c1 = 0; c1 < nch_active; ++c1) {
                            cd p1 = hp[c1][id], x1 = hx[c1][id];
                            for (int c2 = c1; c2 < nch_active; ++c2) {
                                int pid = ch_pair_idx(c1, c2);
                                l_sum[pid][b] += (p1.real()*hp[c2][id].real() + p1.imag()*hp[c2][id].imag())
                                               + (x1.real()*hx[c2][id].real() + x1.imag()*hx[c2][id].imag());
                            }
                        }
                    }
            #pragma omp critical
            {
                for (int b = 0; b < nbins; ++b) {
                    bin_cnt[b] += l_cnt[b]; bin_km[b] += l_km[b];
                    for (int p = 0; p < 15; ++p) bin_sum[p][b] += l_sum[p][b];
                }
            }
        }
        double d6x = d3x * d3x;
        for (int b = 1; b < nbins; ++b) {
            if (bin_cnt[b] <= 0.0) continue;
            double km = bin_km[b] / bin_cnt[b];
            snap.k_phys_over_ms[b] = km * k_to_phys_ms;
            double pref = cfg.expanding
                ? ((32.0/3.0)*(km*km*km)*d6x / (V_com*H_cur*H_cur))
                : ((1.0/(PI*PI*PI))*(km*km*km)*d6x);
            for (int p = 0; p < 15; ++p) snap.Xspec[p][b] = pref * (bin_sum[p][b] / bin_cnt[b]);
        }

        // Particle spectra (2507.00685 Eqs. 24-25)
        snap.dn_s_dlnk.assign(nbins, 0.0); snap.dn_AL_dlnk.assign(nbins, 0.0); snap.dn_AT_dlnk.assign(nbins, 0.0);
        {
            std::vector<cd> rsk(N3);
            #pragma omp parallel for schedule(static)
            for (size_t i = 0; i < N3; ++i) rsk[i] = cd((phi_r[i]*pi_r[i] + phi_i[i]*pi_i[i]) * inv_a2, 0.0);
            fft3d_inplace(rsk, N, -1);

            std::vector<cd> Ek[3], Epk[3];
            if (has_gauge) {
                for (int d = 0; d < 3; ++d) { Ek[d].resize(N3); Epk[d].resize(N3); }
                #pragma omp parallel for schedule(static)
                for (size_t i = 0; i < N3; ++i) {
                    double amp = std::sqrt(phi_r[i]*phi_r[i] + phi_i[i]*phi_i[i]);
                    for (int d = 0; d < 3; ++d) {
                        double ev = e_conv * piA[d][i];
                        Ek[d][i] = cd(ev, 0.0); Epk[d][i] = cd(ev*amp, 0.0);
                    }
                }
                for (int d = 0; d < 3; ++d) { fft3d_inplace(Ek[d], N, -1); fft3d_inplace(Epk[d], N, -1); }
            }
            std::vector<double> bs_s(nbins,0), bs_L(nbins,0), bs_T(nbins,0);
            double mv_phys = std::sqrt(cfg.beta) * ms_phys;
            #pragma omp parallel
            {
                std::vector<double> ls(nbins,0), lL(nbins,0), lT(nbins,0);
                #pragma omp for collapse(3) schedule(static)
                for (int kx = 0; kx < N; ++kx)
                    for (int ky = 0; ky < N; ++ky)
                        for (int kz = 0; kz < N; ++kz) {
                            int ix=(kx<=N/2)?kx:kx-N, iy=(ky<=N/2)?ky:ky-N, iz=(kz<=N/2)?kz:kz-N;
                            double kn = std::sqrt((double)(ix*ix+iy*iy+iz*iz));
                            int b = (int)std::llround(kn);
                            if (b <= 0 || b >= nbins) continue;
                            size_t id = idx(kx, ky, kz);
                            double km = kn * dk;
                            ls[b] += std::norm(rsk[id]);
                            if (has_gauge) {
                                double q[3] = {ix*dk, iy*dk, iz*dk};
                                cd kdotE = q[0]*Ek[0][id]+q[1]*Ek[1][id]+q[2]*Ek[2][id];
                                cd kdotEp = (q[0]*Epk[0][id]+q[1]*Epk[1][id]+q[2]*Epk[2][id]) / km;
                                double Ep2 = std::norm(Epk[0][id])+std::norm(Epk[1][id])+std::norm(Epk[2][id]);
                                double EpL2 = std::norm(kdotEp);
                                double EpT2 = std::max(0.0, Ep2 - EpL2);
                                double inv_kg2 = 1.0 / kappa_g2;
                                lL[b] += inv_kg2 * (2.0*std::norm(kdotE)/(a2*mv_phys*mv_phys) + EpL2);
                                lT[b] += inv_kg2 * EpT2;
                            }
                        }
                #pragma omp critical
                { for (int b = 1; b < nbins; ++b) { bs_s[b]+=ls[b]; bs_L[b]+=lL[b]; bs_T[b]+=lT[b]; } }
            }
            for (int b = 1; b < nbins; ++b) {
                if (bin_cnt[b] <= 0.0) continue;
                double km = bin_km[b] / bin_cnt[b], kphys = km / a_cur;
                double Es = std::sqrt(kphys*kphys + ms_phys*ms_phys);
                double Ev = std::sqrt(kphys*kphys + mv_phys*mv_phys);
                double fac = (km*km*km) * d6x / (TWO_PI * PI * V_com);
                snap.dn_s_dlnk[b]  = fac * (bs_s[b]/bin_cnt[b]) / (a2*Es) * (a_cur*a2);
                snap.dn_AL_dlnk[b] = has_gauge ? (fac * (bs_L[b]/bin_cnt[b]) / (a2*a2*Ev) * (a_cur*a2)) : 0.0;
                snap.dn_AT_dlnk[b] = has_gauge ? (fac * (bs_T[b]/bin_cnt[b]) / (a2*a2*Ev) * (a_cur*a2)) : 0.0;
            }
        }
        return snap;
    }

    // ========================================================================
    // 7. CLEAN ZERO-RADIATION INITIAL CONDITIONS
    // ========================================================================
    // Smooth periodic dipole envelope h(r): = 1 inside r_in, = 0 outside r_out
    // With A = h * A_core + phase_dip * grad(h), OUTSIDE vortex core (where A_core = grad(phase_dip)):
    //   D Phi = (grad(h*phase_dip) - A) Phi = 0 IDENTICALLY, and curl(A) = curl(grad(h*phase_dip)) = 0 IDENTICALLY!
    void init_circular_loop() {
        double L = N * dx;
        double cx = 0.5*L, cy = 0.5*L, cz = 0.5*L;
        double R0 = cfg.R0, eps = cfg.ellip;
        // Cutoff radii: r_in well outside core (R0 + 3.5), r_out inside box half-side (0.48*L)
        double r_max_box = 0.48 * L;
        double r_in  = std::min(r_max_box - 2.0, R0 * (1.0 + std::fabs(eps)) + 3.5);
        double r_out = r_max_box;

        auto eval_pt = [&](double px, double py, double pz, double &pr, double &pi_v, double &Ax, double &Ay, double &Az) {
            double x = px - cx, y = py - cy, z = pz - cz;
            double rc = std::sqrt(x*x + y*y);
            double rad3 = std::sqrt(x*x + y*y + z*z);
            double phi = std::atan2(y, x);
            double Rloc = R0 * (1.0 + eps * std::cos(2.0 * phi));
            double zloc = 0.5 * eps * R0 * std::sin(2.0 * phi);
            double dz = z - zloc;
            double rho1 = std::sqrt((rc - Rloc)*(rc - Rloc) + dz*dz);
            double rho2 = std::sqrt((rc + Rloc)*(rc + Rloc) + dz*dz);
            double th1 = std::atan2(dz, rc - Rloc);
            double th2 = std::atan2(dz, rc + Rloc);
            double phase_dip = wrap_pi(th1 - th2);

            double t_env = (rad3 - r_in) / std::max(1e-6, r_out - r_in);
            double h = 1.0 - smootherstep(t_env);
            double dh_dr = -dsmootherstep(t_env) / std::max(1e-6, r_out - r_in);

            double famp = v1d.eval_f(rho1) * v1d.eval_f(rho2);
            double ph = h * phase_dip;
            pr = famp * std::cos(ph);
            pi_v = famp * std::sin(ph);

            double a1 = v1d.eval_a(rho1), a2 = v1d.eval_a(rho2);
            double Ar_c = 0.0, Az_c = 0.0;
            if (rho1 > 1e-6) { Ar_c += a1 * (-dz)/(rho1*rho1); Az_c += a1 * (rc - Rloc)/(rho1*rho1); }
            if (rho2 > 1e-6) { Ar_c -= a2 * (-dz)/(rho2*rho2); Az_c -= a2 * (rc + Rloc)/(rho2*rho2); }
            double Ax_c = (rc > 1e-8) ? (Ar_c * x / rc) : 0.0;
            double Ay_c = (rc > 1e-8) ? (Ar_c * y / rc) : 0.0;
            double gx = (rad3 > 1e-8) ? (dh_dr * x / rad3) : 0.0;
            double gy = (rad3 > 1e-8) ? (dh_dr * y / rad3) : 0.0;
            double gz = (rad3 > 1e-8) ? (dh_dr * z / rad3) : 0.0;

            Ax = h * Ax_c + phase_dip * gx;
            Ay = h * Ay_c + phase_dip * gy;
            Az = h * Az_c + phase_dip * gz;
        };

        #pragma omp parallel for collapse(3) schedule(static)
        for (int ix = 0; ix < N; ++ix)
            for (int iy = 0; iy < N; ++iy)
                for (int iz = 0; iz < N; ++iz) {
                    size_t id = idx(ix, iy, iz);
                    double px = (ix+0.5)*dx, py = (iy+0.5)*dx, pz = (iz+0.5)*dx;
                    double d1, d2, ax, ay, az, d3, d4;
                    eval_pt(px, py, pz, phi_r[id], phi_i[id], ax, ay, az);
                    if (has_gauge) {
                        eval_pt(px + 0.5*dx, py, pz, d1, d2, ax, d3, d4);
                        th[0][id] = dx * ax;
                        eval_pt(px, py + 0.5*dx, pz, d1, d2, d3, ay, d4);
                        th[1][id] = dx * ay;
                        eval_pt(px, py, pz + 0.5*dx, d1, d2, d3, d4, az);
                        th[2][id] = dx * az;
                    }
                }
        refresh_links_and_plaquettes();
        for (int s = 0; s < cfg.diff_steps; ++s) diffuse_step(cfg.diff_dt);
    }

    // Exact zero-radiation periodic straight vortex-antivortex pair (static, boosted, or bound-mode excited!)
    void init_vortex_pair(bool boosted, bool excite_bm) {
        double L = N * dx;
        double cx = 0.5*L, cy = 0.5*L;
        double sep = 0.22 * L; // vortex at cx - sep, antivortex at cx + sep
        double r_out = 0.48 * L;
        double r_in = std::min(r_out - 1.2, sep + 3.5);
        double vb = boosted ? cfg.v_boost : 0.0;
        double gam = 1.0 / std::sqrt(1.0 - vb * vb);
        double amp = excite_bm ? cfg.amp_mode : 0.0;

        auto eval_2d = [&](double px, double py, double &pr, double &pi_v, double &Ax, double &Ay, double &Az,
                           double &dpr, double &dpi_v) {
            double x = px - cx, y = py - cy;
            double r2d = std::sqrt(x*x + y*y);
            double dx1 = x + sep, dy1 = y * gam;
            double dx2 = x - sep, dy2 = y * gam;
            double r1 = std::sqrt(dx1*dx1 + dy1*dy1);
            double r2 = std::sqrt(dx2*dx2 + dy2*dy2);
            double t1 = std::atan2(dy1, dx1);
            double t2 = std::atan2(dy2, dx2);
            // Smooth dipole phase (branch cut ONLY on segment between -sep and +sep, = 0 at infinity!)
            double phase_dip = wrap_pi(t1 - t2);

            double t_env = (r2d - r_in) / std::max(1e-6, r_out - r_in);
            double h = 1.0 - smootherstep(t_env);
            double dh_dr = -dsmootherstep(t_env) / std::max(1e-6, r_out - r_in);

            double f1 = v1d.eval_f(r1) + (excite_bm && cfg.bm_kind == 0 ? amp * v1d.eval_phim(r1) : 0.0);
            double f2 = v1d.eval_f(r2) + (excite_bm && cfg.bm_kind == 0 ? amp * v1d.eval_phim(r2) : 0.0);
            double ph = h * phase_dip;
            pr = f1 * f2 * std::cos(ph);
            pi_v = f1 * f2 * std::sin(ph);

            double a1 = v1d.eval_a(r1) + (excite_bm && cfg.bm_kind == 0 ? amp * r1 * v1d.eval_am(r1) : 0.0);
            double a2 = v1d.eval_a(r2) + (excite_bm && cfg.bm_kind == 0 ? amp * r2 * v1d.eval_am(r2) : 0.0);
            double axc = 0.0, ayc = 0.0;
            if (r1 > 1e-6) { axc += -a1 * dy1 / (r1*r1); ayc += +gam * a1 * dx1 / (r1*r1); }
            if (r2 > 1e-6) { axc += +a2 * dy2 / (r2*r2); ayc += -gam * a2 * dx2 / (r2*r2); }
            double gx = (r2d > 1e-8) ? (dh_dr * x / r2d) : 0.0;
            double gy = (r2d > 1e-8) ? (dh_dr * y / r2d) : 0.0;
            Ax = h * axc + phase_dip * gx;
            Ay = h * ayc + phase_dip * gy;
            Az = (excite_bm && cfg.bm_kind == 1) ? (amp * (v1d.eval_psi(r1) - v1d.eval_psi(r2))) : 0.0;

            dpr = 0.0; dpi_v = 0.0;
            if (boosted && vb > 1e-8) {
                auto v_dt = [&](double dxv, double dyv, double rv, double fv, double av, int sgn, double vdir) -> cd {
                    if (rv < 1e-6) return cd(0,0);
                    double fp = v1d.eval_fp(rv);
                    return cd(-gam*vdir*fp*(dyv/rv), -gam*vdir*sgn*(1.0-av)*fv*(dxv/(rv*rv)));
                };
                cd d1 = v_dt(dx1, dy1, r1, f1, v1d.eval_a(r1), +1, +vb);
                cd d2 = v_dt(dx2, dy2, r2, f2, v1d.eval_a(r2), -1, -vb);
                cd pt = h * (d1 * f2 + d2 * f1) * cd(std::cos(ph), std::sin(ph));
                dpr = pt.real(); dpi_v = pt.imag();
            }
        };

        #pragma omp parallel for collapse(3) schedule(static)
        for (int ix = 0; ix < N; ++ix)
            for (int iy = 0; iy < N; ++iy)
                for (int iz = 0; iz < N; ++iz) {
                    size_t id = idx(ix, iy, iz);
                    double px = (ix+0.5)*dx, py = (iy+0.5)*dx;
                    double ax, ay, az, d1, d2, d3, d4, d5, d6;
                    eval_2d(px, py, phi_r[id], phi_i[id], ax, ay, az, pi_r[id], pi_i[id]);
                    if (has_gauge) {
                        eval_2d(px + 0.5*dx, py, d1, d2, ax, d3, d4, d5, d6);
                        th[0][id] = dx * ax;
                        eval_2d(px, py + 0.5*dx, d1, d2, d3, ay, d4, d5, d6);
                        th[1][id] = dx * ay;
                        th[2][id] = dx * az;
                    }
                }
        refresh_links_and_plaquettes();
        if (has_gauge && boosted && vb > 1e-8) solve_initial_gauss_law();
        for (int s = 0; s < cfg.diff_steps; ++s) diffuse_step(cfg.diff_dt);
    }

    // Oscillating non-self-intersecting Type-I loop (Matsunami et al. / BBFL 2408.02364)
    void init_type1_loop() {
        double L = N * dx;
        double a_off = 0.16 * L, b_off = 0.08 * L;
        double v1 = 0.60, v2 = 0.35;
        double s_ang = 0.4, c_ang = std::sqrt(1.0 - s_ang * s_ang);
        double g1 = 1.0 / std::sqrt(1.0 - v1*v1), g2 = 1.0 / std::sqrt(1.0 - v2*v2);
        double r_in = 0.32 * L, r_out = 0.48 * L;

        auto eval_pair = [&](double u, double w, double vmag, double gam, double sa, double ca,
                             double a_s, double b_s, cd &phi_out, cd &dphi_out, double &Au, double &Aw) {
            double uL = u - 0.5*L, wL = w - 0.5*L;
            double r2d = std::sqrt(uL*uL + wL*wL);
            double t_env = (r2d - r_in) / std::max(1e-6, r_out - r_in);
            double h = 1.0 - smootherstep(t_env);
            double dh_dr = -dsmootherstep(t_env) / std::max(1e-6, r_out - r_in);

            auto one_v = [&](double du, double dw, double vs, int sgn,
                             double &fo, double &tho, double &dfdt, double &dthdt, double &au, double &aw, double &a0) {
                double dot = sa*du + ca*dw;
                double xp = du + (gam-1.0)*dot*sa, yp = dw + (gam-1.0)*dot*ca;
                double r = std::sqrt(xp*xp + yp*yp);
                fo = v1d.eval_f(r); tho = sgn * std::atan2(yp, xp);
                double av = v1d.eval_a(r), fp = v1d.eval_fp(r);
                double axp = (r>1e-6)?(-sgn*av*yp/(r*r)):0.0, ayp = (r>1e-6)?(+sgn*av*xp/(r*r)):0.0;
                double adot = sa*axp + ca*ayp;
                a0 = -gam*vs*adot;
                au = axp + (gam-1.0)*adot*sa; aw = ayp + (gam-1.0)*adot*ca;
                double dxp = -gam*vs*sa, dyp = -gam*vs*ca;
                dfdt = (r>1e-6)?(fp*(xp*dxp + yp*dyp)/r):0.0;
                dthdt = (r>1e-6)?(sgn*(xp*dyp - yp*dxp)/(r*r)):0.0;
            };
            double f1, t1, df1, dt1, au1, aw1, a01, f2, t2, df2, dt2, au2, aw2, a02;
            one_v(uL + a_s, wL + b_s, +vmag, +1, f1, t1, df1, dt1, au1, aw1, a01);
            one_v(uL - a_s, wL - b_s, -vmag, -1, f2, t2, df2, dt2, au2, aw2, a02);
            double phase_dip = wrap_pi(t1 + t2);
            double ph = h * phase_dip;
            double f = f1 * f2;
            phi_out = cd(f*std::cos(ph), f*std::sin(ph));
            double dth_tot = h*(dt1 + dt2) - h*(a01 + a02);
            dphi_out = cd(df1*f2 + f1*df2, f*dth_tot) * cd(std::cos(ph), std::sin(ph));
            double gu = (r2d>1e-8)?(dh_dr*uL/r2d):0.0, gw = (r2d>1e-8)?(dh_dr*wL/r2d):0.0;
            Au = h*(au1 + au2) + phase_dip * gu;
            Aw = h*(aw1 + aw2) + phase_dip * gw;
        };

        #pragma omp parallel for collapse(3) schedule(static)
        for (int ix = 0; ix < N; ++ix)
            for (int iy = 0; iy < N; ++iy)
                for (int iz = 0; iz < N; ++iz) {
                    size_t id = idx(ix, iy, iz);
                    double px=(ix+0.5)*dx, py=(iy+0.5)*dx, pz=(iz+0.5)*dx;
                    cd p1, dp1, p2, dp2; double ax1, ay1, az2, ay2;
                    eval_pair(px, py, v1, g1, +s_ang, c_ang, a_off, b_off, p1, dp1, ax1, ay1);
                    eval_pair(pz, py, v2, g2, -s_ang, c_ang, a_off, b_off, p2, dp2, az2, ay2);
                    cd pt = p1*p2, dpt = dp1*p2 + p1*dp2;
                    phi_r[id]=pt.real(); phi_i[id]=pt.imag(); pi_r[id]=dpt.real(); pi_i[id]=dpt.imag();
                    if (has_gauge) {
                        cd t1, t2; double axm, ay1m, ay2m, azm, dum;
                        eval_pair(px+0.5*dx, py, v1, g1, +s_ang, c_ang, a_off, b_off, t1, t2, axm, dum);
                        eval_pair(px, py+0.5*dx, v1, g1, +s_ang, c_ang, a_off, b_off, t1, t2, dum, ay1m);
                        eval_pair(pz, py+0.5*dx, v2, g2, -s_ang, c_ang, a_off, b_off, t1, t2, dum, ay2m);
                        eval_pair(pz+0.5*dx, py, v2, g2, -s_ang, c_ang, a_off, b_off, t1, t2, azm, dum);
                        th[0][id] = dx*axm; th[1][id] = dx*(ay1m + ay2m); th[2][id] = dx*azm;
                    }
                }
        refresh_links_and_plaquettes();
        if (has_gauge) solve_initial_gauss_law();
    }

    void init_network() {
        std::mt19937_64 rng(cfg.seed);
        std::normal_distribution<double> normal(0.0, 1.0);
        double dk = TWO_PI / (N * dx);
        double V_com = std::pow(N * dx, 3);
        double ms0 = cfg.ms_code;

        if (cfg.ic == "quantum") {
            std::vector<cd> fk[2], pk[2];
            for (int c = 0; c < 2; ++c) { fk[c].assign(N3, cd(0,0)); pk[c].assign(N3, cd(0,0)); }
            double kcut = (cfg.q_kcut > 0.0) ? cfg.q_kcut : 1e9;
            for (int c = 0; c < 2; ++c) {
                for (int kx = 0; kx < N; ++kx) {
                    int mx = (N - kx) % N;
                    for (int ky = 0; ky < N; ++ky) {
                        int my = (N - ky) % N;
                        for (int kz = 0; kz < N; ++kz) {
                            int mz = (N - kz) % N;
                            size_t id = idx(kx,ky,kz), mid = idx(mx,my,mz);
                            if (id > mid) continue;
                            int ix=(kx<=N/2)?kx:kx-N, iy=(ky<=N/2)?ky:ky-N, iz=(kz<=N/2)?kz:kz-N;
                            double km = std::sqrt((double)(ix*ix+iy*iy+iz*iz)) * dk;
                            if (km > kcut) continue;
                            double wk = std::sqrt(km*km + ms0*ms0);
                            double sf = std::sqrt(1.0 / (2.0*wk*V_com));
                            double sp = std::sqrt(wk / (2.0*V_com));
                            if (id == mid) {
                                fk[c][id] = cd(normal(rng)*sf*std::sqrt(2.0), 0.0);
                                pk[c][id] = cd(normal(rng)*sp*std::sqrt(2.0), 0.0);
                            } else {
                                cd zf(normal(rng)*sf, normal(rng)*sf), zp(normal(rng)*sp, normal(rng)*sp);
                                fk[c][id]=zf; fk[c][mid]=std::conj(zf);
                                pk[c][id]=zp; pk[c][mid]=std::conj(zp);
                            }
                        }
                    }
                }
                fft3d_inplace(fk[c], N, +1);
                fft3d_inplace(pk[c], N, +1);
            }
            double sum_f2 = 0.0;
            for (size_t i = 0; i < N3; ++i) sum_f2 += fk[0][i].real()*fk[0][i].real() + fk[1][i].real()*fk[1][i].real();
            double scale_f = cfg.q_amp / std::max(1e-12, std::sqrt(sum_f2 / N3));
            #pragma omp parallel for schedule(static)
            for (size_t i = 0; i < N3; ++i) {
                phi_r[i] = fk[0][i].real()*scale_f; phi_i[i] = fk[1][i].real()*scale_f;
                pi_r[i]  = pk[0][i].real()*scale_f*(a_cur*a_cur);
                pi_i[i]  = pk[1][i].real()*scale_f*(a_cur*a_cur);
            }
            refresh_links_and_plaquettes();
            solve_initial_gauss_law();
        } else {
            std::vector<cd> fk[2];
            for (int c = 0; c < 2; ++c) {
                fk[c].assign(N3, cd(0,0));
                for (int kx = 0; kx < N; ++kx) {
                    int mx = (N - kx) % N;
                    for (int ky = 0; ky < N; ++ky) {
                        int my = (N - ky) % N;
                        for (int kz = 0; kz < N; ++kz) {
                            int mz = (N - kz) % N;
                            size_t id = idx(kx,ky,kz), mid = idx(mx,my,mz);
                            if (id > mid) continue;
                            int ix=(kx<=N/2)?kx:kx-N, iy=(ky<=N/2)?ky:ky-N, iz=(kz<=N/2)?kz:kz-N;
                            double km = std::sqrt((double)(ix*ix+iy*iy+iz*iz)) * dk;
                            double amp = std::exp(-0.25*km*km*cfg.l_corr*cfg.l_corr);
                            if (id == mid) fk[c][id] = cd(normal(rng)*amp*std::sqrt(2.0), 0.0);
                            else { cd z(normal(rng)*amp, normal(rng)*amp); fk[c][id]=z; fk[c][mid]=std::conj(z); }
                        }
                    }
                }
                fft3d_inplace(fk[c], N, +1);
            }
            double sum_f2 = 0.0;
            for (size_t i = 0; i < N3; ++i) sum_f2 += fk[0][i].real()*fk[0][i].real() + fk[1][i].real()*fk[1][i].real();
            double inv_rms = 1.0 / std::sqrt(sum_f2 / N3);
            #pragma omp parallel for schedule(static)
            for (size_t i = 0; i < N3; ++i) {
                double pr = fk[0][i].real()*inv_rms, pi_v = fk[1][i].real()*inv_rms;
                if (cfg.ic == "phase_only") { double r = std::sqrt(pr*pr+pi_v*pi_v); if (r>1e-12){pr/=r; pi_v/=r;} }
                phi_r[i]=pr; phi_i[i]=pi_v; pi_r[i]=0; pi_i[i]=0;
            }
            refresh_links_and_plaquettes();
            for (int s = 0; s < cfg.diff_steps; ++s) diffuse_step(cfg.diff_dt);
        }
    }

    void dump_snapshot(FILE *fp_sum, FILE *fp_spec, int step, const SnapshotDiagnostics &s) {
        std::fprintf(fp_sum,
            "step=%d tau=%.4f a=%.4f ln_ms_H=%.4f n_pierced=%d xi=%.5f gauss=%.3e "
            "Etot=%.4f Ecore=%.4f Erad=%.4f EcS=%.4f EcG=%.4f ErS=%.4f ErG=%.4f "
            "Epi=%.4f ED=%.4f EV=%.4f EE=%.4f EB=%.4f v2L=%.4f volC=%.5f\n",
            step, s.tau, s.a, s.ln_ms_H, s.n_pierced, s.xi_str, s.gauss_err,
            s.E_tot, s.E_core, s.E_rad, s.E_core_S, s.E_core_G, s.E_rad_S, s.E_rad_G,
            s.E_pi, s.E_D, s.E_V, s.E_E, s.E_B, s.v2_lag, s.core_vol_frac);
        std::fflush(fp_sum);

        std::fprintf(fp_spec, "# SNAP step=%d tau=%.6f a=%.6f H=%.6f ln_ms_H=%.6f xi=%.6f n_pierced=%d\n",
                     step, s.tau, s.a, s.H, s.ln_ms_H, s.xi_str, s.n_pierced);
        for (int b = 1; b < s.nbins; ++b) {
            double c00=s.Xspec[ch_pair_idx(0,0)][b], c01=s.Xspec[ch_pair_idx(0,1)][b], c02=s.Xspec[ch_pair_idx(0,2)][b], c03=s.Xspec[ch_pair_idx(0,3)][b], c04=s.Xspec[ch_pair_idx(0,4)][b];
            double c11=s.Xspec[ch_pair_idx(1,1)][b], c12=s.Xspec[ch_pair_idx(1,2)][b], c13=s.Xspec[ch_pair_idx(1,3)][b], c14=s.Xspec[ch_pair_idx(1,4)][b];
            double c22=s.Xspec[ch_pair_idx(2,2)][b], c23=s.Xspec[ch_pair_idx(2,3)][b], c24=s.Xspec[ch_pair_idx(2,4)][b];
            double c33=s.Xspec[ch_pair_idx(3,3)][b], c34=s.Xspec[ch_pair_idx(3,4)][b], c44=s.Xspec[ch_pair_idx(4,4)][b];
            double S_tot = c00+c22+2*c02, G_tot = c11+c33+2*c13, SG_x = 2*(c01+c03+c12+c23);
            double core_tot = c00+c11+2*c01, rad_tot = c22+c33+2*c23, CR_x = 2*(c02+c03+c12+c13);
            double tot = core_tot + rad_tot + CR_x;
            double core_m_NG = core_tot + c44 - 2*(c04+c14);
            double tot_m_NG  = tot + c44 - 2*(c04+c14+c24+c34);
            std::fprintf(fp_spec,
                "%d %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e\n",
                b, s.k_phys_over_ms[b], tot, S_tot, G_tot, SG_x, core_tot, rad_tot, CR_x,
                c00, c11, c22, c33, c44, core_m_NG, tot_m_NG, s.dn_s_dlnk[b], s.dn_AL_dlnk[b], s.dn_AT_dlnk[b]);
        }
        std::fflush(fp_spec);
    }

    void run() {
        auto t0_wall = std::chrono::steady_clock::now();
        if (cfg.mode == "vortex_test") init_vortex_pair(cfg.v_boost > 1e-6, false);
        else if (cfg.mode == "bound_mode") init_vortex_pair(false, true);
        else if (cfg.mode == "circular_loop") init_circular_loop();
        else if (cfg.mode == "type1_loop") init_type1_loop();
        else init_network();

        FILE *fp_sum = std::fopen((cfg.out_prefix + "_summary.txt").c_str(), "w");
        FILE *fp_spec = std::fopen((cfg.out_prefix + "_spectra.txt").c_str(), "w");
        std::fprintf(fp_spec, "# COLS: bin k_over_ms tot S_tot G_tot SG_x core_tot rad_tot CR_x cS cG rS rG NG core_m_NG tot_m_NG dn_s dn_AL dn_AT\n");

        auto snap0 = measure_snapshot();
        dump_snapshot(fp_sum, fp_spec, 0, snap0);
        std::printf("[%s] step=0 tau=%.3f a=%.3f ln(ms/H)=%.3f n_p=%d xi=%.4f gauss=%.2e E=%.3f (core=%.3f rad=%.3f)\n",
                    cfg.out_prefix.c_str(), snap0.tau, snap0.a, snap0.ln_ms_H, snap0.n_pierced,
                    snap0.xi_str, snap0.gauss_err, snap0.E_tot, snap0.E_core, snap0.E_rad);
        std::fflush(stdout);

        matter_kick(0.5 * dt, scale_factor_at(tau));
        for (int step = 1; step <= cfg.nsteps; ++step) {
            matter_drift(dt, scale_factor_at(tau + 0.5 * dt));
            tau += dt;
            update_scale_factor(tau);

            bool do_gw = (step >= cfg.gw_start_step);
            if (do_gw && (step == cfg.gw_start_step || step % cfg.mask_every == 0))
                detect_strings_and_mask();

            matter_kick(0.5 * dt, scale_factor_at(tau));
            gw_step(tau, dt, do_gw);

            if (step % cfg.snap_every == 0 || step == cfg.nsteps) {
                auto snap = measure_snapshot();
                dump_snapshot(fp_sum, fp_spec, step, snap);
                double elap = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0_wall).count();
                std::printf("[%s] step=%d/%d tau=%.3f a=%.3f ln(ms/H)=%.3f n_p=%d xi=%.4f gauss=%.2e E=%.3f (cS=%.2f cG=%.2f rS=%.2f rG=%.2f) [%.1fs]\n",
                            cfg.out_prefix.c_str(), step, cfg.nsteps, snap.tau, snap.a, snap.ln_ms_H, snap.n_pierced,
                            snap.xi_str, snap.gauss_err, snap.E_tot,
                            snap.E_core_S, snap.E_core_G, snap.E_rad_S, snap.E_rad_G, elap);
                std::fflush(stdout);
            }
            if (step < cfg.nsteps) matter_kick(0.5 * dt, scale_factor_at(tau));
        }
        std::fclose(fp_sum); std::fclose(fp_spec);
    }
};

void run_self_test() {
    for (int N : {16, 24, 30, 32, 48}) {
        size_t N3 = (size_t)N * N * N;
        std::vector<cd> a(N3), b(N3);
        std::mt19937_64 rng(1234 + N);
        std::uniform_real_distribution<double> u(-1.0, 1.0);
        double er = 0.0;
        for (size_t i = 0; i < N3; ++i) { a[i] = cd(u(rng), u(rng)); b[i] = a[i]; er += std::norm(a[i]); }
        fft3d_inplace(b, N, -1);
        double ek = 0.0; for (size_t i = 0; i < N3; ++i) ek += std::norm(b[i]);
        fft3d_inplace(b, N, +1);
        double mi = 0.0; for (size_t i = 0; i < N3; ++i) mi = std::max(mi, std::abs(b[i] - a[i]));
        std::printf("FFT3D self-test N=%2d: parseval_rel_err=%.3e, inv_max_err=%.3e\n", N, std::fabs(ek/N3 - er)/er, mi);
    }
}

int main(int argc, char **argv) {
    Config cfg;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next_s = [&]() -> std::string { return (i + 1 < argc) ? std::string(argv[++i]) : ""; };
        auto next_d = [&]() -> double { return std::atof(next_s().c_str()); };
        auto next_i = [&]() -> int { return std::atoi(next_s().c_str()); };
        if (a == "--mode") cfg.mode = next_s();
        else if (a == "--ic") cfg.ic = next_s();
        else if (a == "--mask") cfg.mask_type = next_s();
        else if (a == "--tij") cfg.tij_type = next_s();
        else if (a == "--out") cfg.out_prefix = next_s();
        else if (a == "--N") cfg.N = next_i();
        else if (a == "--dx") cfg.dx = next_d();
        else if (a == "--dt") cfg.dt = next_d();
        else if (a == "--nsteps") cfg.nsteps = next_i();
        else if (a == "--snap") cfg.snap_every = next_i();
        else if (a == "--mask_every") cfg.mask_every = next_i();
        else if (a == "--gw_start") cfg.gw_start_step = next_i();
        else if (a == "--diff_steps") cfg.diff_steps = next_i();
        else if (a == "--diff_dt") cfg.diff_dt = next_d();
        else if (a == "--beta") cfg.beta = next_d();
        else if (a == "--ms") cfg.ms_code = next_d();
        else if (a == "--prs_s") cfg.prs_s = next_d();
        else if (a == "--expanding") cfg.expanding = (next_i() != 0);
        else if (a == "--tau0") cfg.tau0 = next_d();
        else if (a == "--Rc") cfg.Rc = next_d();
        else if (a == "--taper") cfg.taper = next_d();
        else if (a == "--R0") cfg.R0 = next_d();
        else if (a == "--ellip") cfg.ellip = next_d();
        else if (a == "--vboost") cfg.v_boost = next_d();
        else if (a == "--amp_mode") cfg.amp_mode = next_d();
        else if (a == "--bm_kind") cfg.bm_kind = next_i();
        else if (a == "--lcorr") cfg.l_corr = next_d();
        else if (a == "--qkcut") cfg.q_kcut = next_d();
        else if (a == "--qamp") cfg.q_amp = next_d();
        else if (a == "--seed") cfg.seed = next_i();
        else if (a == "--track_ng") cfg.track_ng = next_i();
        else if (a == "--threads") cfg.threads = next_i();
    }
    omp_set_num_threads(cfg.threads);
    if (cfg.mode == "self_test") { run_self_test(); return 0; }
    LatticeSim sim(cfg);
    sim.run();
    return 0;
}
