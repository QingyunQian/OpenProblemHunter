#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <dlfcn.h>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <vector>

using Complex = std::complex<double>;
constexpr double PI = 3.14159265358979323846;

// =========================================================================
// Portable 3D FFT backend:
//   - Automatically uses libfftw3f.so.3 (or .dylib) via dlopen when present
//   - Falls back cleanly to a built-in double-precision mixed-radix (2,3,5)
//     Cooley-Tukey 3D FFT with zero external header dependencies.
// =========================================================================
typedef float fftwf_complex[2];
typedef void* fftwf_plan;
typedef fftwf_plan (*p_plan_dft_3d)(int, int, int, fftwf_complex*, fftwf_complex*, int, unsigned);
typedef fftwf_plan (*p_plan_r2c_3d)(int, int, int, float*, fftwf_complex*, unsigned);
typedef fftwf_plan (*p_plan_c2r_3d)(int, int, int, fftwf_complex*, float*, unsigned);
typedef void (*p_execute)(fftwf_plan);
typedef void (*p_destroy)(fftwf_plan);

struct MixedRadixFFT1D {
    int n = 0;
    std::vector<Complex> tmp;

    void init(int N) {
        n = N;
        tmp.resize(N);
    }

    static void dft_rec(const Complex* in, Complex* out, int N, int stride, bool inv) {
        if (N == 1) {
            out[0] = in[0];
            return;
        }
        int r = N;
        for (int p : {2, 3, 5, 7}) {
            if (N % p == 0) { r = p; break; }
        }
        int m = N / r;
        double sign = inv ? 2.0 * PI : -2.0 * PI;
        if (r == N) {
            // Prime base case
            for (int k = 0; k < N; ++k) {
                Complex sum(0.0, 0.0);
                for (int j = 0; j < N; ++j) {
                    double ang = sign * (double)((j * k) % N) / (double)N;
                    sum += in[j * stride] * Complex(std::cos(ang), std::sin(ang));
                }
                out[k] = sum;
            }
            return;
        }
        std::vector<Complex> sub(N);
        for (int j = 0; j < r; ++j) {
            dft_rec(in + j * stride, sub.data() + j * m, m, stride * r, inv);
        }
        for (int k = 0; k < m; ++k) {
            for (int q = 0; q < r; ++q) {
                Complex sum(0.0, 0.0);
                int idx = k + q * m;
                for (int j = 0; j < r; ++j) {
                    double ang = sign * (double)(j * idx) / (double)N;
                    sum += sub[j * m + k] * Complex(std::cos(ang), std::sin(ang));
                }
                out[idx] = sum;
            }
        }
    }

    void run(Complex* a, bool inv) {
        // Fast iterative radix-2 path when N is a power of 2
        if ((n & (n - 1)) == 0) {
            int logn = 0;
            while ((1 << logn) < n) ++logn;
            for (int i = 0; i < n; ++i) {
                int j = 0;
                for (int b = 0; b < logn; ++b)
                    if (i & (1 << b)) j |= (1 << (logn - 1 - b));
                if (i < j) std::swap(a[i], a[j]);
            }
            double sign = inv ? 2.0 * PI : -2.0 * PI;
            for (int len = 2; len <= n; len <<= 1) {
                int half = len >> 1;
                double ang = sign / len;
                Complex wlen(std::cos(ang), std::sin(ang));
                for (int i = 0; i < n; i += len) {
                    Complex w(1.0, 0.0);
                    for (int j = 0; j < half; ++j) {
                        Complex u = a[i + j];
                        Complex v = a[i + j + half] * w;
                        a[i + j] = u + v;
                        a[i + j + half] = u - v;
                        w *= wlen;
                    }
                }
            }
        } else {
            dft_rec(a, tmp.data(), n, 1, inv);
            std::copy(tmp.begin(), tmp.end(), a);
        }
        if (inv) {
            double inv_n = 1.0 / (double)n;
            for (int i = 0; i < n; ++i) a[i] *= inv_n;
        }
    }
};

struct FFTBackend {
    int Nx = 0, Ny = 0, Nz = 0, Ntot = 0, Nhalf = 0;
    bool use_fftw = false;
    void* lib = nullptr;
    p_execute exec = nullptr;
    p_destroy destroy = nullptr;
    fftwf_plan pf = nullptr, pb = nullptr, pr = nullptr, pc = nullptr;
    std::vector<std::complex<float>> cbuf, hbuf;
    std::vector<float> rbuf;
    MixedRadixFFT1D fx, fy, fz;
    std::vector<Complex> bufx, bufy, dbl_work;

    void init(int nx, int ny, int nz, bool force_double = false) {
        Nx = nx; Ny = ny; Nz = nz; Ntot = nx * ny * nz; Nhalf = nx * ny * (nz / 2 + 1);
        if (!force_double) {
            const char* paths[] = {
                "/usr/lib/x86_64-linux-gnu/libfftw3f.so.3",
                "libfftw3f.so.3",
                "libfftw3f.dylib",
                "/opt/homebrew/lib/libfftw3f.dylib",
                "/usr/local/lib/libfftw3f.dylib"
            };
            for (const char* p : paths) {
                lib = dlopen(p, RTLD_NOW);
                if (lib) break;
            }
        }
        if (lib) {
            auto plan_dft = (p_plan_dft_3d)dlsym(lib, "fftwf_plan_dft_3d");
            auto plan_r2c = (p_plan_r2c_3d)dlsym(lib, "fftwf_plan_dft_r2c_3d");
            auto plan_c2r = (p_plan_c2r_3d)dlsym(lib, "fftwf_plan_dft_c2r_3d");
            exec = (p_execute)dlsym(lib, "fftwf_execute");
            destroy = (p_destroy)dlsym(lib, "fftwf_destroy_plan");
            if (plan_dft && plan_r2c && plan_c2r && exec && destroy) {
                use_fftw = true;
                cbuf.resize(Ntot);
                rbuf.resize(Ntot);
                hbuf.resize(Nhalf);
                pf = plan_dft(Nx, Ny, Nz, reinterpret_cast<fftwf_complex*>(cbuf.data()),
                              reinterpret_cast<fftwf_complex*>(cbuf.data()), -1, 64);
                pb = plan_dft(Nx, Ny, Nz, reinterpret_cast<fftwf_complex*>(cbuf.data()),
                              reinterpret_cast<fftwf_complex*>(cbuf.data()), +1, 64);
                pr = plan_r2c(Nx, Ny, Nz, rbuf.data(),
                              reinterpret_cast<fftwf_complex*>(hbuf.data()), 64);
                pc = plan_c2r(Nx, Ny, Nz, reinterpret_cast<fftwf_complex*>(hbuf.data()),
                              rbuf.data(), 64);
            }
        }
        if (!use_fftw) {
            fx.init(Nx); fy.init(Ny); fz.init(Nz);
            bufx.resize(Nx); bufy.resize(Ny); dbl_work.resize(Ntot);
        }
    }

    ~FFTBackend() {
        if (use_fftw && destroy) {
            if (pf) destroy(pf); if (pb) destroy(pb);
            if (pr) destroy(pr); if (pc) destroy(pc);
        }
    }

    void c2c_double(Complex* data, bool inv) {
        for (int ix = 0; ix < Nx; ++ix)
            for (int iy = 0; iy < Ny; ++iy)
                fz.run(data + (ix * Ny + iy) * Nz, inv);
        for (int ix = 0; ix < Nx; ++ix) {
            int bx = ix * Ny * Nz;
            for (int iz = 0; iz < Nz; ++iz) {
                for (int iy = 0; iy < Ny; ++iy) bufy[iy] = data[bx + iy * Nz + iz];
                fy.run(bufy.data(), inv);
                for (int iy = 0; iy < Ny; ++iy) data[bx + iy * Nz + iz] = bufy[iy];
            }
        }
        int sx = Ny * Nz;
        for (int iy = 0; iy < Ny; ++iy)
            for (int iz = 0; iz < Nz; ++iz) {
                int off = iy * Nz + iz;
                for (int ix = 0; ix < Nx; ++ix) bufx[ix] = data[ix * sx + off];
                fx.run(bufx.data(), inv);
                for (int ix = 0; ix < Nx; ++ix) data[ix * sx + off] = bufx[ix];
            }
    }

    void apply_k_complex(std::vector<Complex>& psi, const std::vector<Complex>& mult) {
        if (use_fftw) {
            for (int i = 0; i < Ntot; ++i)
                cbuf[i] = std::complex<float>((float)psi[i].real(), (float)psi[i].imag());
            exec(pf);
            double invN = 1.0 / (double)Ntot;
            for (int i = 0; i < Ntot; ++i) {
                double re = cbuf[i].real(), im = cbuf[i].imag();
                double mr = mult[i].real() * invN, mi = mult[i].imag() * invN;
                cbuf[i] = std::complex<float>((float)(re * mr - im * mi), (float)(re * mi + im * mr));
            }
            exec(pb);
            for (int i = 0; i < Ntot; ++i) psi[i] = Complex((double)cbuf[i].real(), (double)cbuf[i].imag());
        } else {
            c2c_double(psi.data(), false);
            for (int i = 0; i < Ntot; ++i) psi[i] *= mult[i];
            c2c_double(psi.data(), true);
        }
    }

    void convolve_real_full(const std::vector<double>& dens, const std::vector<double>& U_full, std::vector<double>& out) {
        if (use_fftw) {
            for (int i = 0; i < Ntot; ++i) rbuf[i] = (float)dens[i];
            exec(pr);
            double invN = 1.0 / (double)Ntot;
            int Nzh = Nz / 2 + 1;
            for (int ix = 0; ix < Nx; ++ix) {
                for (int iy = 0; iy < Ny; ++iy) {
                    int base_f = (ix * Ny + iy) * Nz;
                    int base_h = (ix * Ny + iy) * Nzh;
                    for (int iz = 0; iz < Nzh; ++iz) {
                        float u = (float)(U_full[base_f + iz] * invN);
                        hbuf[base_h + iz] *= u;
                    }
                }
            }
            exec(pc);
            for (int i = 0; i < Ntot; ++i) out[i] = (double)rbuf[i];
        } else {
            for (int i = 0; i < Ntot; ++i) dbl_work[i] = Complex(dens[i], 0.0);
            c2c_double(dbl_work.data(), false);
            for (int i = 0; i < Ntot; ++i) dbl_work[i] *= U_full[i];
            c2c_double(dbl_work.data(), true);
            for (int i = 0; i < Ntot; ++i) out[i] = dbl_work[i].real();
        }
    }

    double kinetic_energy(const std::vector<Complex>& psi, const std::vector<double>& K2, double kin_pref, double dV) {
        if (use_fftw) {
            for (int i = 0; i < Ntot; ++i)
                cbuf[i] = std::complex<float>((float)psi[i].real(), (float)psi[i].imag());
            exec(pf);
            double E = 0.0, fac = dV / (double)Ntot;
            for (int i = 0; i < Ntot; ++i) {
                double re = cbuf[i].real(), im = cbuf[i].imag();
                E += kin_pref * K2[i] * (re * re + im * im) * fac;
            }
            return E;
        } else {
            dbl_work = psi;
            c2c_double(dbl_work.data(), false);
            double E = 0.0, fac = dV / (double)Ntot;
            for (int i = 0; i < Ntot; ++i) E += kin_pref * K2[i] * std::norm(dbl_work[i]) * fac;
            return E;
        }
    }

    void project_k(std::vector<Complex>& field, const std::vector<uint8_t>& mask) {
        if (use_fftw) {
            for (int i = 0; i < Ntot; ++i)
                cbuf[i] = std::complex<float>((float)field[i].real(), (float)field[i].imag());
            exec(pf);
            float invN = 1.0f / (float)Ntot;
            for (int i = 0; i < Ntot; ++i) cbuf[i] *= (mask[i] ? invN : 0.0f);
            exec(pb);
            for (int i = 0; i < Ntot; ++i) field[i] = Complex((double)cbuf[i].real(), (double)cbuf[i].imag());
        } else {
            c2c_double(field.data(), false);
            for (int i = 0; i < Ntot; ++i) if (!mask[i]) field[i] = Complex(0.0, 0.0);
            c2c_double(field.data(), true);
        }
    }
};

// =========================================================================
// 164Dy TeGPE parameters (arXiv:2610.28621 exact convention)
// Units: length = 1 um, energy = hbar * omega_z0 (nu_z0 = 150 Hz),
//        time = 1 / omega_z0 = 1.0610329539 ms
// =========================================================================
struct DyParams {
    static constexpr double hbar = 1.054571817e-34;
    static constexpr double kB = 1.380649e-23;
    static constexpr double u_mass = 1.66053906660e-27;
    static constexpr double mass = 163.9291748 * u_mass;
    static constexpr double a0_SI = 5.29177210903e-11;
    static constexpr double add_a0 = 131.0;
    static constexpr double nu_z0 = 150.0;
    static constexpr double omega_z0 = 2.0 * PI * nu_z0;
    static constexpr double l0_SI = 1e-6;
    static constexpr double t0_ms = 1e3 / omega_z0;
    static constexpr double E0_SI = hbar * omega_z0;

    double lz2_um2;
    double kin_pref;
    double kBT_E0_per_nK;

    double N_atoms = 200000.0;
    double nu_x = 40.0, nu_y = 20.0, nu_z = 150.0;
    double T_nK = 60.0;

    DyParams() {
        lz2_um2 = (hbar / (mass * omega_z0)) / (l0_SI * l0_SI);
        kin_pref = 0.5 * lz2_um2;
        kBT_E0_per_nK = (kB * 1e-9) / E0_SI;
    }

    double g_dimless(double as_a0) const { return 4.0 * PI * (as_a0 * a0_SI / l0_SI) * lz2_um2; }
    double Cdd_dimless() const { return 12.0 * PI * (add_a0 * a0_SI / l0_SI) * lz2_um2; }
    double gammaQ_dimless(double as_a0) const {
        double g = g_dimless(as_a0), as_um = as_a0 * a0_SI / l0_SI, edd = add_a0 / as_a0;
        return (32.0 / 3.0) * g * std::sqrt(as_um * as_um * as_um / PI) * (1.0 + 1.5 * edd * edd);
    }
    double HT_A(double as_a0, double T) const {
        if (T <= 0.0) return 0.0;
        constexpr double zeta32 = 2.6123753486854883;
        double lam = std::sqrt(2.0 * PI * hbar * hbar / (mass * kB * T * 1e-9));
        return g_dimless(as_a0) * (zeta32 / (lam * lam * lam)) * 1e-18;
    }
    double HT_B(double as_a0, double T) const {
        if (T <= 0.0) return 0.0;
        return 0.9534743100 / (0.0035215891 * T + 0.7497704408 * std::sqrt(T) + 0.0059303580)
             + 1.93304483e-5 * std::exp(0.0354523907 * as_a0);
    }
};

struct Obs {
    double C_del, C_1d, M_rot, R_struct, rho_tri, n_max, E_tot, mu;
    int n_peaks, n_str_y;
};

struct Solver3D {
    int Nx, Ny, Nz, Ntot;
    double Lx, Ly, Lz, dx, dy, dz, dV;
    DyParams P;
    FFTBackend fft;

    std::vector<double> x, y, z, kx, ky, kz;
    std::vector<double> Vtrap, K2, Uzz, Uxx, Uxz, Udd, dens, phi_dd, space_mask;
    std::vector<uint8_t> k_mask;
    std::vector<Complex> psi, noise_buf, k_mult;
    MixedRadixFFT1D f256;

    Solver3D(int nx, int ny, int nz, double lx, double ly, double lz, DyParams p, bool force_double = false)
        : Nx(nx), Ny(ny), Nz(nz), Ntot(nx * ny * nz), Lx(lx), Ly(ly), Lz(lz),
          dx(lx / nx), dy(ly / ny), dz(lz / nz), dV((lx / nx) * (ly / ny) * (lz / nz)), P(p) {
        fft.init(Nx, Ny, Nz, force_double);
        f256.init(256);
        x.resize(Nx); y.resize(Ny); z.resize(Nz);
        for (int i = 0; i < Nx; ++i) x[i] = (i - Nx / 2) * dx;
        for (int j = 0; j < Ny; ++j) y[j] = (j - Ny / 2) * dy;
        for (int k = 0; k < Nz; ++k) z[k] = (k - Nz / 2) * dz;
        kx.resize(Nx); ky.resize(Ny); kz.resize(Nz);
        for (int i = 0; i < Nx; ++i) kx[i] = 2.0 * PI * (i < Nx / 2 ? i : i - Nx) / Lx;
        for (int j = 0; j < Ny; ++j) ky[j] = 2.0 * PI * (j < Ny / 2 ? j : j - Ny) / Ly;
        for (int k = 0; k < Nz; ++k) kz[k] = 2.0 * PI * (k < Nz / 2 ? k : k - Nz) / Lz;

        Vtrap.resize(Ntot); K2.resize(Ntot);
        Uzz.resize(Ntot); Uxx.resize(Ntot); Uxz.resize(Ntot); Udd.resize(Ntot);
        dens.resize(Ntot); phi_dd.resize(Ntot); space_mask.resize(Ntot);
        k_mask.resize(Ntot, 1);
        psi.resize(Ntot); noise_buf.resize(Ntot); k_mult.resize(Ntot);

        double wx2 = (P.nu_x / P.nu_z0) * (P.nu_x / P.nu_z0) / (2.0 * P.lz2_um2);
        double wy2 = (P.nu_y / P.nu_z0) * (P.nu_y / P.nu_z0) / (2.0 * P.lz2_um2);
        double wz2 = (P.nu_z / P.nu_z0) * (P.nu_z / P.nu_z0) / (2.0 * P.lz2_um2);
        double Cdd = P.Cdd_dimless();
        double Zc = 0.5 * Lz;

        for (int i = 0; i < Nx; ++i) {
            double kxi = kx[i];
            for (int j = 0; j < Ny; ++j) {
                double kyj = ky[j];
                double kr2 = kxi * kxi + kyj * kyj, kr = std::sqrt(kr2);
                double exp_kZ = std::exp(-kr * Zc);
                for (int k = 0; k < Nz; ++k) {
                    int idx = (i * Ny + j) * Nz + k;
                    double kzk = kz[k], k2 = kr2 + kzk * kzk;
                    Vtrap[idx] = wx2 * x[i] * x[i] + wy2 * y[j] * y[j] + wz2 * z[k] * z[k];
                    K2[idx] = k2;
                    space_mask[idx] = 0.5 * (1.0 - std::tanh((Vtrap[idx] - 14.0) / 2.0));
                    if (kr < 1e-12) {
                        Uzz[idx] = Cdd;
                        Uxx[idx] = 0.0;
                        Uxz[idx] = 0.0;
                    } else {
                        double cZ = std::cos(kzk * Zc), sZ = std::sin(kzk * Zc);
                        double Ie = 2.0 * (kr - exp_kZ * (kr * cZ - kzk * sZ)) / k2;
                        double Io = 2.0 * (kzk - exp_kZ * (kzk * cZ + kr * sZ)) / k2;
                        Uzz[idx] = Cdd * (1.0 - 0.5 * kr * Ie);
                        Uxx[idx] = Cdd * (0.5 * (kxi * kxi / kr) * Ie);
                        Uxz[idx] = (i == Nx / 2 || k == Nz / 2) ? 0.0 : Cdd * (kxi * Io);
                    }
                }
            }
        }
        set_kcut(2.8);
        set_alpha(0.0);
    }

    void set_kcut(double kcut) {
        double kc2 = kcut * kcut;
        for (int i = 0; i < Ntot; ++i) k_mask[i] = (K2[i] <= kc2) ? 1 : 0;
    }

    void update_space_mask(double mu_ref) {
        double Ecut = std::max(4.0, mu_ref + 2.5);
        for (int i = 0; i < Ntot; ++i)
            space_mask[i] = 0.5 * (1.0 - std::tanh((Vtrap[i] - Ecut) / 2.0));
    }

    void set_alpha(double alpha_deg) {
        double a = alpha_deg * PI / 180.0;
        double sa = std::sin(a), ca = std::cos(a);
        double c2 = ca * ca, s2 = sa * sa, sc = sa * ca;
        double off = P.Cdd_dimless() / 3.0;
        for (int i = 0; i < Ntot; ++i)
            Udd[i] = c2 * Uzz[i] + s2 * Uxx[i] + sc * Uxz[i] - off;
    }

    void normalize() {
        double s = 0.0;
        for (int i = 0; i < Ntot; ++i) s += std::norm(psi[i]);
        double sc = std::sqrt(P.N_atoms / (s * dV));
        for (int i = 0; i < Ntot; ++i) psi[i] *= sc;
    }

    void init_gaussian(uint64_t seed, double noise_rel = 5e-3) {
        std::mt19937_64 rng(seed);
        std::normal_distribution<double> nd(0.0, 1.0);
        for (int i = 0; i < Nx; ++i)
            for (int j = 0; j < Ny; ++j)
                for (int k = 0; k < Nz; ++k) {
                    int idx = (i * Ny + j) * Nz + k;
                    double env = std::exp(-0.5 * (x[i] * x[i] / 20.0 + y[j] * y[j] / 70.0 + z[k] * z[k] / 2.5));
                    psi[idx] = Complex(env * (1.0 + noise_rel * nd(rng)), env * noise_rel * nd(rng));
                }
        normalize();
    }

    void add_thermal_seed(uint64_t seed, double T_seed_nK, double quantum_half = 0.5) {
        std::mt19937_64 rng(seed);
        std::normal_distribution<double> nd(0.0, 1.0);
        for (int i = 0; i < Ntot; ++i) {
            double m = space_mask[i];
            noise_buf[i] = Complex(m * nd(rng), m * nd(rng)) / std::sqrt(2.0 * dV);
        }
        double kBT = P.kBT_E0_per_nK * T_seed_nK;
        for (int i = 0; i < Ntot; ++i) {
            if (!k_mask[i]) { k_mult[i] = Complex(0.0, 0.0); continue; }
            double Ek = P.kin_pref * K2[i];
            double eps_k = std::sqrt(Ek * (Ek + 10.0) + 1.0);
            double bose = (T_seed_nK > 0.0) ? (1.0 / std::expm1(std::min(50.0, eps_k / (kBT + 1e-12)))) : 0.0;
            k_mult[i] = Complex(std::sqrt(bose + quantum_half), 0.0);
        }
        fft.apply_k_complex(noise_buf, k_mult);
        for (int i = 0; i < Ntot; ++i) psi[i] += space_mask[i] * noise_buf[i];
        normalize();
    }

    void compute_phi_dd() {
        for (int i = 0; i < Ntot; ++i) dens[i] = std::norm(psi[i]);
        fft.convolve_real_full(dens, Udd, phi_dd);
    }

    double compute_energy_mu(double as_a0, double& mu_out) {
        compute_phi_dd();
        double g = P.g_dimless(as_a0), gQ = P.gammaQ_dimless(as_a0);
        double A = P.HT_A(as_a0, P.T_nK), B = P.HT_B(as_a0, P.T_nK);
        double Ekin = fft.kinetic_energy(psi, K2, P.kin_pref, dV);
        double Etrap = 0, Ec = 0, Edd = 0, EQ = 0, ET = 0, mu_int = 0, Ncur = 0;
        for (int i = 0; i < Ntot; ++i) {
            double n = dens[i], sn = std::sqrt(n);
            double ht = (A > 0.0) ? A * std::exp(-B * sn) : 0.0;
            double eT = (A > 0.0 && B > 0.0) ? (2.0 * A / (B * B)) * (1.0 - (1.0 + B * sn) * std::exp(-B * sn)) : 0.0;
            Etrap += Vtrap[i] * n;
            Ec += 0.5 * g * n * n;
            Edd += 0.5 * phi_dd[i] * n;
            EQ += 0.4 * gQ * n * n * sn;
            ET += eT;
            mu_int += (Vtrap[i] + g * n + phi_dd[i] + gQ * n * sn + ht) * n;
            Ncur += n;
        }
        mu_out = (Ekin + mu_int * dV) / (Ncur * dV);
        return Ekin + (Etrap + Ec + Edd + EQ + ET) * dV;
    }

    void imag_time(double as_a0, double dt_max, int max_steps) {
        double g = P.g_dimless(as_a0), gQ = P.gammaQ_dimless(as_a0);
        double A = P.HT_A(as_a0, P.T_nK), B = P.HT_B(as_a0, P.T_nK);
        std::vector<double> Vbuf(Ntot);
        double mu = 0.0, E_prev = compute_energy_mu(as_a0, mu);
        double dt = std::min(dt_max, 0.012), last_k_dt = -1.0, nmax_prev = 0.0;

        auto update_k = [&](double d) {
            if (std::abs(d - last_k_dt) > 1e-12) {
                for (int i = 0; i < Ntot; ++i) k_mult[i] = Complex(std::exp(-P.kin_pref * K2[i] * d), 0.0);
                last_k_dt = d;
            }
        };

        for (int s = 1; s <= max_steps; ++s) {
            compute_phi_dd();
            double nmax_cur = 0.0;
            for (int i = 0; i < Ntot; ++i) if (dens[i] > nmax_cur) nmax_cur = dens[i];
            double Vref = 0.0, nsum = 0.0, Vmin = 1e30, Vmax = -1e30;
            for (int i = 0; i < Ntot; ++i) {
                double n = dens[i], sn = std::sqrt(n);
                double V = Vtrap[i] + g * n + phi_dd[i] + gQ * n * sn
                         + ((A > 0.0) ? A * std::exp(-B * sn) : 0.0);
                Vbuf[i] = V;
                if (n > 0.05 * nmax_cur) { Vmin = std::min(Vmin, V); Vmax = std::max(Vmax, V); }
                Vref += V * n; nsum += n;
            }
            Vref /= (nsum + 1e-30);
            double Vspan = std::max(5.0, Vmax - Vmin);
            double dt_safe = std::min(dt, 0.50 / Vspan);
            update_k(dt_safe);
            for (int i = 0; i < Ntot; ++i) {
                double arg = std::clamp(-0.5 * dt_safe * (Vbuf[i] - Vref), -15.0, 2.5);
                psi[i] *= std::exp(arg);
            }
            fft.apply_k_complex(psi, k_mult);
            for (int i = 0; i < Ntot; ++i) {
                double arg = std::clamp(-0.5 * dt_safe * (Vbuf[i] - Vref), -15.0, 2.5);
                psi[i] *= std::exp(arg);
            }
            normalize();

            if (s % 25 == 0) {
                double E_now = compute_energy_mu(as_a0, mu);
                double dn_rel = std::abs(nmax_cur - nmax_prev) / (nmax_cur + 1e-12);
                nmax_prev = nmax_cur;
                if (E_now > E_prev + 1e-8 * std::abs(E_prev)) {
                    dt = std::max(0.001, dt * 0.5);
                } else {
                    double dE = std::abs(E_prev - E_now) / (std::abs(E_now) + 1e-30);
                    if (s >= 250 && dE < 1e-8 && dn_rel < 2e-4) break;
                    dt = std::min(dt_max, dt * 1.15);
                }
                E_prev = E_now;
            }
        }
    }

    void run_realtime(double t_total_ms, double dt_ms,
                      double as_start, double as_end,
                      double al_start, double al_end,
                      double gamma, double T_noise_nK, uint64_t seed,
                      int log_every, const std::string& tag, FILE* fp) {
        int nsteps = std::max(1, (int)std::round(t_total_ms / dt_ms));
        double dt = (t_total_ms / nsteps) / P.t0_ms;
        std::mt19937_64 rng(seed);
        std::normal_distribution<double> nd(0.0, 1.0);
        std::vector<double> Vbuf(Ntot);

        bool ramp_al = (std::abs(al_end - al_start) > 1e-9);
        set_alpha(al_start);
        double mu_init = 0.0;
        compute_energy_mu(as_start, mu_init);
        update_space_mask(mu_init);

        for (int i = 0; i < Ntot; ++i) {
            double ek = P.kin_pref * K2[i] * dt;
            double damp = (gamma > 0.0) ? std::exp(-gamma * ek) : 1.0;
            k_mult[i] = Complex(damp * std::cos(ek), -damp * std::sin(ek));
        }

        double noise_amp = (gamma > 0.0 && T_noise_nK > 0.0)
            ? std::sqrt(2.0 * gamma * (P.kBT_E0_per_nK * T_noise_nK) * dt / dV) / std::sqrt(2.0)
            : 0.0;

        auto pot_evolve = [&](double as_now, double hdt) {
            compute_phi_dd();
            double g = P.g_dimless(as_now), gQ = P.gammaQ_dimless(as_now);
            double A = P.HT_A(as_now, P.T_nK), B = P.HT_B(as_now, P.T_nK);
            double num = 0.0, den = 0.0;
            for (int i = 0; i < Ntot; ++i) {
                double n = dens[i], sn = std::sqrt(n);
                double V = Vtrap[i] + g * n + phi_dd[i] + gQ * n * sn
                         + ((A > 0.0) ? A * std::exp(-B * sn) : 0.0);
                Vbuf[i] = V; num += V * n; den += n;
            }
            double mu_shift = num / (den + 1e-30);
            for (int i = 0; i < Ntot; ++i) {
                double V = Vbuf[i];
                double ph = -hdt * V;
                double damp = (gamma > 0.0) ? std::exp(std::clamp(-gamma * hdt * (V - mu_shift), -20.0, 10.0)) : 1.0;
                psi[i] *= Complex(damp * std::cos(ph), damp * std::sin(ph));
            }
        };

        auto log_state = [&](double t_ms, double as_now, double al_now) {
            Obs o = measure_obs(as_now);
            fprintf(fp, "%s %.3f %.4f %.3f %.5f %.5f %.5f %.5f %.5f %.2f %.4f %.4f %d %d\n",
                    tag.c_str(), t_ms, as_now, al_now, o.C_del, o.C_1d, o.M_rot,
                    o.R_struct, o.rho_tri, o.n_max, o.E_tot / P.N_atoms, o.mu, o.n_peaks, o.n_str_y);
            fflush(fp);
        };

        log_state(0.0, as_start, al_start);
        pot_evolve(as_start, 0.5 * dt);
        for (int s = 1; s <= nsteps; ++s) {
            double frac = (double)s / (double)nsteps;
            double t_ms = frac * t_total_ms;
            double as_now = as_start + frac * (as_end - as_start);
            double al_now = al_start + frac * (al_end - al_start);
            if (ramp_al) set_alpha(al_now);

            fft.apply_k_complex(psi, k_mult);

            if (noise_amp > 0.0) {
                for (int i = 0; i < Ntot; ++i) {
                    double m = space_mask[i];
                    noise_buf[i] = (m > 1e-4) ? Complex(noise_amp * m * nd(rng), noise_amp * m * nd(rng))
                                              : Complex(0.0, 0.0);
                }
                fft.project_k(noise_buf, k_mask);
                for (int i = 0; i < Ntot; ++i) psi[i] += noise_buf[i];
            }

            bool do_log = (s == nsteps) || (log_every > 0 && (s % log_every == 0));
            if (do_log) {
                pot_evolve(as_now, 0.5 * dt);
                if (gamma > 0.0) normalize();
                log_state(t_ms, as_now, al_now);
                if (s < nsteps) pot_evolve(as_now, 0.5 * dt);
            } else {
                pot_evolve(as_now, dt);
                if (gamma > 0.0) normalize();
            }
        }
    }

    Obs measure_obs(double as_a0) {
        Obs o{};
        o.E_tot = compute_energy_mu(as_a0, o.mu);
        int kz0 = Nz / 2;
        std::vector<double> n2d(Nx * Ny);
        double nmax = 0.0;
        for (int i = 0; i < Nx; ++i)
            for (int j = 0; j < Ny; ++j) {
                double nv = std::norm(psi[(i * Ny + j) * Nz + kz0]);
                n2d[i * Ny + j] = nv;
                if (nv > nmax) nmax = nv;
            }
        o.n_max = nmax;

        struct Peak { double x, y, n; };
        std::vector<Peak> raw;
        double thr = 0.30 * nmax;
        for (int i = 1; i < Nx - 1; ++i)
            for (int j = 1; j < Ny - 1; ++j) {
                double v = n2d[i * Ny + j];
                if (v < thr) continue;
                bool mx = true;
                for (int di = -1; di <= 1 && mx; ++di)
                    for (int dj = -1; dj <= 1 && mx; ++dj)
                        if ((di || dj) && n2d[(i + di) * Ny + (j + dj)] > v) mx = false;
                if (mx) raw.push_back({x[i], y[j], v});
            }
        std::sort(raw.begin(), raw.end(), [](const Peak& a, const Peak& b) { return a.n > b.n; });
        std::vector<Peak> pks;
        for (auto& pk : raw) {
            bool close = false;
            for (auto& f : pks) if (std::hypot(pk.x - f.x, pk.y - f.y) < 1.2) { close = true; break; }
            if (!close) pks.push_back(pk);
        }
        o.n_peaks = (int)pks.size();

        auto interp = [&](double xp, double yp) {
            double fi = xp / dx + Nx / 2.0, fj = yp / dy + Ny / 2.0;
            int i0 = std::clamp((int)std::floor(fi), 0, Nx - 2);
            int j0 = std::clamp((int)std::floor(fj), 0, Ny - 2);
            double tx = fi - i0, ty = fj - j0;
            return (1 - tx) * (1 - ty) * n2d[i0 * Ny + j0] + tx * (1 - ty) * n2d[(i0 + 1) * Ny + j0]
                 + (1 - tx) * ty * n2d[i0 * Ny + j0 + 1] + tx * ty * n2d[(i0 + 1) * Ny + j0 + 1];
        };

        double sum_c = 0.0; int cnt_c = 0;
        int np = (int)pks.size();
        for (int a = 0; a < np; ++a) {
            for (int b = a + 1; b < np; ++b) {
                double dxab = pks[b].x - pks[a].x, dyab = pks[b].y - pks[a].y;
                double dist = std::hypot(dxab, dyab);
                if (dist > 7.0 || std::abs(dyab) <= 0.5 * dist) continue;
                double mx = 0.5 * (pks[a].x + pks[b].x), my = 0.5 * (pks[a].y + pks[b].y);
                double r2 = 0.25 * dist * dist;
                bool empty = true;
                for (int c = 0; c < np; ++c) {
                    if (c == a || c == b) continue;
                    double d2 = (pks[c].x - mx) * (pks[c].x - mx) + (pks[c].y - my) * (pks[c].y - my);
                    if (d2 < r2 * 0.999) { empty = false; break; }
                }
                if (!empty) continue;
                double nmin = 1e30;
                for (int s = 1; s < 32; ++s) {
                    double t = s / 32.0;
                    nmin = std::min(nmin, interp(pks[a].x + t * dxab, pks[a].y + t * dyab));
                }
                double nbar = 0.5 * (pks[a].n + pks[b].n);
                sum_c += std::max(0.0, (nbar - nmin) / (nbar + nmin + 1e-30));
                ++cnt_c;
            }
        }
        o.C_del = (cnt_c > 0) ? (sum_c / cnt_c) : 0.0;

        int ix0 = Nx / 2;
        std::vector<double> ny_prof(Ny);
        for (int j = 0; j < Ny; ++j)
            ny_prof[j] = (n2d[(ix0 - 1) * Ny + j] + n2d[ix0 * Ny + j] + n2d[(ix0 + 1) * Ny + j]) / 3.0;
        double ymax_v = *std::max_element(ny_prof.begin(), ny_prof.end());
        std::vector<int> ypks;
        for (int j = 1; j < Ny - 1; ++j)
            if (ny_prof[j] >= 0.20 * ymax_v && ny_prof[j] >= ny_prof[j - 1] && ny_prof[j] > ny_prof[j + 1])
                ypks.push_back(j);
        o.n_str_y = (int)ypks.size();
        if (ypks.size() >= 2) {
            double sc = 0.0;
            for (size_t p = 0; p + 1 < ypks.size(); ++p) {
                double nmin = 1e30;
                for (int j = ypks[p]; j <= ypks[p + 1]; ++j) nmin = std::min(nmin, ny_prof[j]);
                double nbar = 0.5 * (ny_prof[ypks[p]] + ny_prof[ypks[p + 1]]);
                sc += std::max(0.0, (nbar - nmin) / (nbar + nmin + 1e-30));
            }
            o.C_1d = sc / (ypks.size() - 1);
        }

        const int P2 = 256;
        std::vector<Complex> pad(P2 * P2, Complex(0.0, 0.0));
        for (int i = 0; i < Nx; ++i)
            for (int j = 0; j < Ny; ++j)
                pad[i * P2 + j] = Complex(n2d[i * Ny + j], 0.0);
        for (int i = 0; i < Nx; ++i) f256.run(pad.data() + i * P2, false);
        std::vector<Complex> col(P2);
        for (int j = 0; j < P2; ++j) {
            for (int i = 0; i < P2; ++i) col[i] = pad[i * P2 + j];
            f256.run(col.data(), false);
            for (int i = 0; i < P2; ++i) pad[i * P2 + j] = col[i];
        }
        double dkx = 2.0 * PI / (P2 * dx), dky = 2.0 * PI / (P2 * dy);
        double S_low = 0.0, S_rot = 0.0, P_str = 0.0, P_obl = 0.0;
        struct KP { double S, kr, th; };
        std::vector<KP> cands;
        for (int i = 0; i < P2; ++i) {
            int ii = (i < P2 / 2) ? i : i - P2;
            double kxv = ii * dkx;
            for (int j = 0; j < P2; ++j) {
                int jj = (j < P2 / 2) ? j : j - P2;
                double kyv = jj * dky;
                double kr = std::hypot(kxv, kyv);
                double S = std::norm(pad[i * P2 + j]);
                if (kr < 0.6) S_low += S;
                if (kr >= 1.1 && kr <= 2.7) {
                    S_rot += S;
                    double th = std::atan2(kyv, kxv) * 180.0 / PI;
                    if (th >= 35.0 && th <= 155.0) cands.push_back({S, kr, th});
                    if (th >= 0.0) {
                        if (std::abs(th - 90.0) <= 20.0) P_str += S;
                        else if (std::abs(th - 30.0) <= 20.0 || std::abs(th - 150.0) <= 20.0) P_obl += S;
                    }
                }
            }
        }
        o.M_rot = std::sqrt(S_rot / (S_low + 1e-30));
        o.rho_tri = P_obl / (P_str + P_obl + 1e-30);
        std::sort(cands.begin(), cands.end(), [](const KP& a, const KP& b) { return a.S > b.S; });
        if (!cands.empty() && cands[0].S > 0.0) {
            double S1 = cands[0].S, kr1 = cands[0].kr, th1 = cands[0].th, S2 = 0.0;
            for (size_t idx = 1; idx < cands.size(); ++idx) {
                double dth = std::abs(cands[idx].th - th1), dkr = std::abs(cands[idx].kr - kr1);
                if (dth >= 25.0 || (dkr >= 0.6 && dth >= 6.0)) { S2 = cands[idx].S; break; }
            }
            o.R_struct = S2 / S1;
        }
        return o;
    }

    void save_state(const std::string& path) const {
        std::ofstream f(path, std::ios::binary);
        f.write(reinterpret_cast<const char*>(psi.data()), Ntot * sizeof(Complex));
    }
    bool load_state(const std::string& path) {
        std::ifstream f(path, std::ios::binary);
        if (!f) return false;
        f.read(reinterpret_cast<char*>(psi.data()), Ntot * sizeof(Complex));
        return (bool)f;
    }
};

static std::string get_arg(int argc, char** argv, const std::string& key, const std::string& def) {
    for (int i = 1; i + 1 < argc; ++i) if (std::string(argv[i]) == key) return argv[i + 1];
    return def;
}

int main(int argc, char** argv) {
    setbuf(stdout, NULL);
    std::string mode = get_arg(argc, argv, "--mode", "eq_as");
    int Nx = std::stoi(get_arg(argc, argv, "--nx", "48"));
    int Ny = std::stoi(get_arg(argc, argv, "--ny", "80"));
    int Nz = std::stoi(get_arg(argc, argv, "--nz", "24"));
    double Lx = std::stod(get_arg(argc, argv, "--lx", "24.0"));
    double Ly = std::stod(get_arg(argc, argv, "--ly", "38.0"));
    double Lz = std::stod(get_arg(argc, argv, "--lz", "12.0"));
    double T_nK = std::stod(get_arg(argc, argv, "--T", "60.0"));
    double alpha = std::stod(get_arg(argc, argv, "--alpha", "0.0"));
    double as_val = std::stod(get_arg(argc, argv, "--as", "92.0"));
    double as_hi = std::stod(get_arg(argc, argv, "--as_hi", "95.0"));
    double as_lo = std::stod(get_arg(argc, argv, "--as_lo", "89.5"));
    double das = std::stod(get_arg(argc, argv, "--das", "0.5"));
    double al_lo = std::stod(get_arg(argc, argv, "--al_lo", "44.0"));
    double al_hi = std::stod(get_arg(argc, argv, "--al_hi", "74.0"));
    double dal = std::stod(get_arg(argc, argv, "--dal", "3.0"));
    double rate = std::stod(get_arg(argc, argv, "--rate", "0.1"));
    double t_hold = std::stod(get_arg(argc, argv, "--thold", "140.0"));
    double dt_ms = std::stod(get_arg(argc, argv, "--dt", "0.04"));
    double gamma = std::stod(get_arg(argc, argv, "--gamma", "0.015"));
    double kcut = std::stod(get_arg(argc, argv, "--kcut", "2.8"));
    double T_noise = std::stod(get_arg(argc, argv, "--Tnoise", "60.0"));
    double T_seed = std::stod(get_arg(argc, argv, "--Tseed", "60.0"));
    uint64_t seed = std::stoull(get_arg(argc, argv, "--seed", "101"));
    std::string init_file = get_arg(argc, argv, "--init", "");
    std::string save_hi = get_arg(argc, argv, "--save_hi", "");
    std::string save_lo = get_arg(argc, argv, "--save_lo", "");
    std::string dir = get_arg(argc, argv, "--dir", "in");
    std::string out_file = get_arg(argc, argv, "--out", "");
    int log_every = std::stoi(get_arg(argc, argv, "--log_every", "25"));
    int imsteps = std::stoi(get_arg(argc, argv, "--imsteps", "900"));
    double imdt = std::stod(get_arg(argc, argv, "--imdt", "0.04"));
    bool force_dbl = (get_arg(argc, argv, "--double", "0") == "1");

    DyParams P;
    P.T_nK = T_nK;
    Solver3D S(Nx, Ny, Nz, Lx, Ly, Lz, P, force_dbl);
    S.set_kcut(kcut);
    FILE* fp = out_file.empty() ? stdout : fopen(out_file.c_str(), "w");
    setbuf(fp, NULL);

    if (mode == "eq_as") {
        S.set_alpha(alpha);
        S.init_gaussian(seed, 5e-3);
        S.imag_time(as_hi, imdt, imsteps + 150);
        if (!save_hi.empty()) S.save_state(save_hi);
        fprintf(fp, "# eq_as alpha=%.1f T=%.1f grid=(%d,%d,%d) fftw=%d\n", alpha, T_nK, Nx, Ny, Nz, (int)S.fft.use_fftw);
        for (double a = as_hi; a >= as_lo - 1e-6; a -= das) {
            S.add_thermal_seed(seed + (uint64_t)(a * 100), 0.0, 2e-3);
            S.imag_time(a, imdt, imsteps);
            Obs o = S.measure_obs(a);
            fprintf(fp, "IN  %.3f %.5f %.5f %.5f %.5f %.5f %.2f %.5f %.5f %d %d\n",
                    a, o.C_del, o.C_1d, o.M_rot, o.R_struct, o.rho_tri, o.n_max, o.E_tot / P.N_atoms, o.mu, o.n_peaks, o.n_str_y);
        }
        if (!save_lo.empty()) S.save_state(save_lo);
        for (double a = as_lo; a <= as_hi + 1e-6; a += das) {
            S.imag_time(a, imdt, imsteps);
            Obs o = S.measure_obs(a);
            fprintf(fp, "OUT %.3f %.5f %.5f %.5f %.5f %.5f %.2f %.5f %.5f %d %d\n",
                    a, o.C_del, o.C_1d, o.M_rot, o.R_struct, o.rho_tri, o.n_max, o.E_tot / P.N_atoms, o.mu, o.n_peaks, o.n_str_y);
        }
    } else if (mode == "eq_alpha") {
        S.set_alpha(al_lo);
        S.init_gaussian(seed, 5e-3);
        S.imag_time(as_val, imdt, imsteps + 150);
        if (!save_lo.empty()) S.save_state(save_lo);
        fprintf(fp, "# eq_alpha as=%.2f T=%.1f grid=(%d,%d,%d)\n", as_val, T_nK, Nx, Ny, Nz);
        for (double al = al_lo; al <= al_hi + 1e-6; al += dal) {
            S.set_alpha(al);
            S.imag_time(as_val, imdt, imsteps);
            Obs o = S.measure_obs(as_val);
            fprintf(fp, "UP   %.2f %.5f %.5f %.5f %.5f %.5f %.2f %.5f %.5f %d %d\n",
                    al, o.C_del, o.C_1d, o.M_rot, o.R_struct, o.rho_tri, o.n_max, o.E_tot / P.N_atoms, o.mu, o.n_peaks, o.n_str_y);
        }
        if (!save_hi.empty()) S.save_state(save_hi);
        for (double al = al_hi; al >= al_lo - 1e-6; al -= dal) {
            S.set_alpha(al);
            S.imag_time(as_val, imdt, imsteps);
            Obs o = S.measure_obs(as_val);
            fprintf(fp, "DOWN %.2f %.5f %.5f %.5f %.5f %.5f %.2f %.5f %.5f %d %d\n",
                    al, o.C_del, o.C_1d, o.M_rot, o.R_struct, o.rho_tri, o.n_max, o.E_tot / P.N_atoms, o.mu, o.n_peaks, o.n_str_y);
        }
    } else if (mode == "ramp_as") {
        S.set_alpha(alpha);
        double a0 = (dir == "in") ? as_hi : as_lo;
        double a1 = (dir == "in") ? as_lo : as_hi;
        if (init_file.empty() || !S.load_state(init_file)) {
            S.init_gaussian(seed, 5e-3);
            S.imag_time(a0, imdt, imsteps);
        }
        double mtmp = 0.0;
        S.compute_energy_mu(a0, mtmp);
        S.update_space_mask(mtmp);
        if (T_seed > 0.0 || gamma == 0.0) S.add_thermal_seed(seed, T_seed, 0.5);
        double t_tot = std::abs(a1 - a0) / rate;
        fprintf(fp, "# ramp_as dir=%s alpha=%.1f as=%.2f->%.2f rate=%.4f T=%.1f Tnoise=%.1f Tseed=%.1f gamma=%.4f seed=%llu\n",
                dir.c_str(), alpha, a0, a1, rate, T_nK, T_noise, T_seed, gamma, (unsigned long long)seed);
        S.run_realtime(t_tot, dt_ms, a0, a1, alpha, alpha, gamma, T_noise, seed + 99991, log_every, dir, fp);
    } else if (mode == "ramp_alpha") {
        double al0 = (dir == "up") ? al_lo : al_hi;
        double al1 = (dir == "up") ? al_hi : al_lo;
        S.set_alpha(al0);
        if (init_file.empty() || !S.load_state(init_file)) {
            S.init_gaussian(seed, 5e-3);
            S.imag_time(as_val, imdt, imsteps);
        }
        double mtmp = 0.0;
        S.compute_energy_mu(as_val, mtmp);
        S.update_space_mask(mtmp);
        if (T_seed > 0.0 || gamma == 0.0) S.add_thermal_seed(seed, T_seed, 0.5);
        double t_tot = std::abs(al1 - al0) / rate;
        fprintf(fp, "# ramp_alpha dir=%s as=%.2f al=%.1f->%.1f rate=%.4f T=%.1f Tnoise=%.1f gamma=%.4f seed=%llu\n",
                dir.c_str(), as_val, al0, al1, rate, T_nK, T_noise, gamma, (unsigned long long)seed);
        S.run_realtime(t_tot, dt_ms, as_val, as_val, al0, al1, gamma, T_noise, seed + 99991, log_every, dir, fp);
    } else if (mode == "hold_as") {
        S.set_alpha(alpha);
        double a0 = (dir == "in") ? as_hi : as_lo;
        if (init_file.empty() || !S.load_state(init_file)) {
            S.init_gaussian(seed, 5e-3);
            S.imag_time(a0, imdt, imsteps);
        }
        double mtmp = 0.0;
        S.compute_energy_mu(a0, mtmp);
        S.update_space_mask(mtmp);
        if (T_seed > 0.0 || gamma == 0.0) S.add_thermal_seed(seed, T_seed, 0.5);
        double t_ramp = std::abs(as_val - a0) / rate;
        fprintf(fp, "# hold_as dir=%s alpha=%.1f a0=%.2f->ahold=%.2f tramp=%.2f thold=%.2f T=%.1f Tnoise=%.1f gamma=%.4f seed=%llu\n",
                dir.c_str(), alpha, a0, as_val, t_ramp, t_hold, T_nK, T_noise, gamma, (unsigned long long)seed);
        if (t_ramp > 0.1)
            S.run_realtime(t_ramp, dt_ms, a0, as_val, alpha, alpha, gamma, T_noise, seed + 10007, log_every, "RAMP", fp);
        S.run_realtime(t_hold, dt_ms, as_val, as_val, alpha, alpha, gamma, T_noise, seed + 99991, log_every, "HOLD", fp);
    } else if (mode == "hold_alpha") {
        double al0 = (dir == "up") ? al_lo : al_hi;
        S.set_alpha(al0);
        if (init_file.empty() || !S.load_state(init_file)) {
            S.init_gaussian(seed, 5e-3);
            S.imag_time(as_val, imdt, imsteps);
        }
        double mtmp = 0.0;
        S.compute_energy_mu(as_val, mtmp);
        S.update_space_mask(mtmp);
        if (T_seed > 0.0 || gamma == 0.0) S.add_thermal_seed(seed, T_seed, 0.5);
        double t_ramp = std::abs(alpha - al0) / rate;
        fprintf(fp, "# hold_alpha dir=%s as=%.2f al0=%.1f->alhold=%.1f tramp=%.2f thold=%.2f T=%.1f Tnoise=%.1f gamma=%.4f seed=%llu\n",
                dir.c_str(), as_val, al0, alpha, t_ramp, t_hold, T_nK, T_noise, gamma, (unsigned long long)seed);
        if (t_ramp > 0.1)
            S.run_realtime(t_ramp, dt_ms, as_val, as_val, al0, alpha, gamma, T_noise, seed + 10007, log_every, "RAMP", fp);
        S.run_realtime(t_hold, dt_ms, as_val, as_val, alpha, alpha, gamma, T_noise, seed + 99991, log_every, "HOLD", fp);
    } else if (mode == "check_cons") {
        S.set_alpha(alpha);
        if (init_file.empty() || !S.load_state(init_file)) {
            S.init_gaussian(seed, 5e-3);
            S.imag_time(as_val, imdt, imsteps);
        }
        double mtmp = 0.0;
        S.compute_energy_mu(as_val, mtmp);
        S.update_space_mask(mtmp);
        S.add_thermal_seed(seed + 1, 20.0, 0.5);
        double mu0 = 0, E0 = S.compute_energy_mu(as_val, mu0);
        double N0 = 0; for (auto& v : S.psi) N0 += std::norm(v) * S.dV;
        S.run_realtime(20.0, dt_ms, as_val, as_val, alpha, alpha, 0.0, 0.0, seed, 250, "CONS", fp);
        double mu1 = 0, E1 = S.compute_energy_mu(as_val, mu1);
        double N1 = 0; for (auto& v : S.psi) N1 += std::norm(v) * S.dV;
        fprintf(fp, "# CONS_SUMMARY dE_rel=%.3e dN_rel=%.3e E0=%.6f E1=%.6f\n",
                std::abs(E1 - E0) / std::abs(E0), std::abs(N1 - N0) / N0, E0 / P.N_atoms, E1 / P.N_atoms);
    }

    if (fp != stdout) fclose(fp);
    return 0;
}
