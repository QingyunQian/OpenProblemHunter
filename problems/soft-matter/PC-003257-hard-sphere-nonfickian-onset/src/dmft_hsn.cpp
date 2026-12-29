#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>
#include <omp.h>

// Exact d -> infinity Newtonian Hard-Sphere DMFT solver (Manacorda, Schehr, Zamponi, JCP 152, 164506 (2020))
// Eqs. (38)-(39), (53)-(54):
//   ddot{h}(t) + zeta_0 dot{h}(t) = 1 - int_0^t du M_reg(t-u) dot{h}(u) + Xi(t),  h >= 0 reflecting
//   <Xi(t) Xi(u)> = 2 zeta_0 delta(t-u) + M_reg(t-u),  zeta_0 = sqrt(2/pi) * phi_hat
//   h(0) = 0,  g(0) = dot{h}(0) ~ P(g_0) = sqrt(2/pi) g_0^2 exp(-g_0^2/2) theta(g_0)
//   M_reg(n dt) = (phi_hat / 2) * (1 / (N_P * dt)) * sum_p 2 |g_{n-1}^{(p)}| C_n^{(p)}
//   ddot{Delta}(t) + zeta_0 dot{Delta}(t) = 1 - int_0^t du M_reg(t-u) dot{Delta}(u), Delta(0)=0, dot{Delta}(0)=0

struct Rng {
    uint64_t s[4];
    static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    void seed(uint64_t x) {
        for (int i = 0; i < 4; ++i) {
            x += 0x9e3779b97f4a7c15ULL;
            uint64_t z = x;
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            s[i] = z ^ (z >> 31);
        }
    }
    inline uint64_t next() {
        const uint64_t res = rotl(s[1] * 5, 7) * 9;
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return res;
    }
    inline double uniform() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
    inline double normal() {
        double u1 = std::max(1e-15, uniform());
        double u2 = uniform();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * M_PI * u2);
    }
};

// Radix-2 Cooley-Tukey FFT
void fft(std::vector<std::complex<double>>& a, bool invert) {
    size_t n = a.size();
    for (size_t i = 1, j = 0; i < n; ++i) {
        size_t bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(a[i], a[j]);
    }
    for (size_t len = 2; len <= n; len <<= 1) {
        double ang = 2.0 * M_PI / len * (invert ? -1.0 : 1.0);
        std::complex<double> wlen(std::cos(ang), std::sin(ang));
        for (size_t i = 0; i < n; i += len) {
            std::complex<double> w(1.0, 0.0);
            for (size_t j = 0; j < len / 2; ++j) {
                auto u = a[i + j], v = a[i + j + len / 2] * w;
                a[i + j] = u + v;
                a[i + j + len / 2] = u - v;
                w *= wlen;
            }
        }
    }
    if (invert) for (auto& x : a) x /= (double)n;
}

void solve_hsn_dmft(double phi_hat, double dt, int Ns, int Np, int n_iters) {
    double zeta0 = std::sqrt(2.0 / M_PI) * phi_hat;
    std::vector<double> M(Ns, 0.0);
    // Size for circulant embedding of stationary Gaussian noise with covariance M_{|n-m|}
    int Nf = 1;
    while (Nf < 2 * Ns) Nf <<= 1;

    for (int it = 0; it < n_iters; ++it) {
        // Compute power spectrum of M_reg on circulant embedding of length Nf
        std::vector<std::complex<double>> spec(Nf, 0.0);
        spec[0] = M[0];
        for (int k = 1; k < Ns; ++k) {
            spec[k] = M[k];
            spec[Nf - k] = M[k];
        }
        fft(spec, false);
        std::vector<double> sqrt_psd(Nf, 0.0);
        for (int k = 0; k < Nf; ++k) sqrt_psd[k] = std::sqrt(std::max(0.0, spec[k].real()));

        std::vector<double> M_new(Ns, 0.0);
        double sw = std::sqrt(2.0 * zeta0 / dt);

        #pragma omp parallel
        {
            int tid = omp_get_thread_num();
            Rng rng;
            rng.seed(987654321ULL + (uint64_t)(phi_hat * 10000) * 131ULL + it * 1009ULL + tid * 7919ULL);
            std::vector<double> M_loc(Ns, 0.0);
            std::vector<double> dh(Ns, 0.0);
            std::vector<std::complex<double>> z(Nf);

            #pragma omp for schedule(static)
            for (int p = 0; p < Np; ++p) {
                // Generate colored noise chi_n via circulant embedding (real part gives 1 realization, imag gives another? Just use real part with Hermitian symmetry or 1/sqrt(2) scaling!)
                // For complex Gaussian Z_k ~ CN(0, 1) (Re, Im ~ N(0, 1)), FFT gives Re(chi_n) with covariance (1/Nf) * sum_k |sqrt_psd[k]|^2 e^{i w_k n} = M[n]!
                // Check: E[Re( (1/sqrt(Nf)) sum_k sqrt(S_k) * (A_k + i B_k) e^{-2pi i k n / Nf} ) * Re(...) ]
                // If A_k, B_k ~ N(0, 1) independent: E[(A_k+i B_k)(A_l-i B_l)] = 2 delta_{kl}, E[(A_k+iB_k)(A_l+iB_l)] = 0.
                // So E[Re(X_n) Re(X_m)] = (1/2) Re E[X_n X_m^*] = (1/2) * (2/Nf) sum_k S_k cos(2pi k(n-m)/Nf) = M[n-m]!
                // Using std fft(invert=false) sums without 1/Nf, so divide by sqrt(Nf)!
                double inv_sqrt_Nf = 1.0 / std::sqrt((double)Nf);
                if (it > 0) {
                    for (int k = 0; k < Nf; ++k) {
                        z[k] = std::complex<double>(rng.normal() * sqrt_psd[k] * inv_sqrt_Nf,
                                                    rng.normal() * sqrt_psd[k] * inv_sqrt_Nf);
                    }
                    fft(z, false);
                }

                // Initial condition: h_0 = 0, g_0 ~ chi(3)
                double a1 = rng.normal(), a2 = rng.normal(), a3 = rng.normal();
                double g = std::sqrt(a1 * a1 + a2 * a2 + a3 * a3);
                double h = 0.0;

                for (int n = 0; n < Ns - 1; ++n) {
                    double I_n = 0.0;
                    if (it > 0) {
                        for (int m = 0; m < n; ++m) I_n += M[n - m] * dh[m];
                    }
                    double xi = sw * rng.normal() + (it > 0 ? z[n].real() : 0.0);
                    double f_n = 1.0 - zeta0 * g - I_n + xi;
                    double g_half = g + 0.5 * f_n * dt;
                    double h_try = h + g_half * dt;
                    if (h_try < 0.0) {
                        // Collision!
                        double h_next = -h_try;
                        dh[n] = h_next - h;
                        M_loc[n + 1] += 2.0 * std::fabs(g); // precollisional |g_n|
                        h = h_next;
                        g = -g; // elastic reflection
                    } else {
                        dh[n] = h_try - h;
                        h = h_try;
                        // Second half-kick with same noise (Verlet)
                        double f_next = 1.0 - zeta0 * g_half - I_n + xi;
                        g = g_half + 0.5 * f_next * dt;
                    }
                }
            }
            #pragma omp critical
            {
                for (int n = 0; n < Ns; ++n) M_new[n] += M_loc[n];
            }
        }
        double pref = (0.5 * phi_hat) / ((double)Np * dt);
        for (int n = 0; n < Ns; ++n) M_new[n] *= pref;
        M_new[0] = 0.0;
        // Relax update slightly for stability
        double eta_old = 0.0, eta_new = 0.0;
        for (int n = 0; n < Ns; ++n) { eta_old += M[n] * dt; eta_new += M_new[n] * dt; }
        for (int n = 0; n < Ns; ++n) M[n] = (it == 0) ? M_new[n] : (0.5 * M[n] + 0.5 * M_new[n]);
        if (it == n_iters - 1) {
            // Integrate MSD equation: ddot{Delta} + zeta0 * dot{Delta} = 1 - int_0^t M(t-u) dot{Delta}(u) du
            std::vector<double> v(Ns, 0.0), D(Ns, 0.0);
            for (int n = 0; n < Ns - 1; ++n) {
                double conv = 0.0;
                for (int m = 0; m <= n; ++m) {
                    double w = (m == 0 || m == n) ? 0.5 : 1.0;
                    conv += w * M[n - m] * v[m] * dt;
                }
                double a_n = 1.0 - zeta0 * v[n] - conv;
                // Predictor-corrector
                double v_p = v[n] + a_n * dt;
                double conv_p = 0.0;
                for (int m = 0; m <= n; ++m) {
                    double w = (m == 0) ? 0.5 : 1.0;
                    conv_p += w * M[n + 1 - m] * v[m] * dt;
                }
                conv_p += 0.5 * M[0] * v_p * dt;
                double a_p = 1.0 - zeta0 * v_p - conv_p;
                v[n + 1] = v[n] + 0.5 * (a_n + a_p) * dt;
                D[n + 1] = D[n] + 0.5 * (v[n] + v[n + 1]) * dt;
            }
            // Compute VACF Z(t) = dv/dt, first moment M1 = int t M(t) dt, and nu(t) = t*v(t)/D(t)
            double M0 = 0.0, M1 = 0.0, Zmin = 1.0;
            for (int n = 0; n < Ns; ++n) {
                double t = n * dt;
                double w = (n == 0 || n == Ns - 1) ? 0.5 : 1.0;
                M0 += w * M[n] * dt;
                M1 += w * t * M[n] * dt;
            }
            for (int n = 1; n + 1 < Ns; ++n) {
                double Z = (v[n + 1] - v[n - 1]) / (2.0 * dt);
                if (Z < Zmin) Zmin = Z;
            }
            double nu_min = 10.0, t_min = 0.0;
            for (int n = 5; n < Ns; ++n) {
                double t = n * dt;
                double nu = (t * v[n]) / D[n];
                if (nu < nu_min) { nu_min = nu; t_min = t; }
            }
            double D_inf = 1.0 / (zeta0 + M0);
            printf("DMFT_HSN phi_hat=%.3f zeta0=%.4f M0=%.5f M1=%.5f Zmin=%+.5f D_inf=%.5f nu_min=%.5f t_min=%.4f\n",
                   phi_hat, zeta0, M0, M1, Zmin, D_inf, nu_min, t_min);
            fflush(stdout);
        }
    }
}

int main(int argc, char** argv) {
    bool fast = (argc > 1 && std::string(argv[1]) == "--verify");
    if (fast) {
        std::vector<double> phis = {0.80, 1.00, 1.40, 1.50, 1.60, 2.00};
        for (double ph : phis) {
            solve_hsn_dmft(ph, 0.055, 460, 9000, 4);
        }
    } else {
        std::vector<double> phis = {0.80, 1.00, 1.20, 1.40, 1.50, 1.60, 1.70, 1.80, 2.00, 2.50};
        for (double ph : phis) {
            solve_hsn_dmft(ph, 0.04, 800, 30000, 5);
        }
    }
    return 0;
}
