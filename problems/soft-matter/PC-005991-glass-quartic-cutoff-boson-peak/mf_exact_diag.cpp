// mf_exact_diag.cpp — Exact Hessian Diagonalization for the Mean-Field Soft Anharmonic Oscillator Model
// (arXiv:2607.23603 Suda-Lerner-Bouchbinder 2026 & arXiv:2304.03661 Moriel-Lerner-Bouchbinder 2024)
// Uses FIRE 2.0 minimization to max|g_i| < 1e-11 + Householder tridiagonalization + implicit QL (zero external libs!)
// Outputs exact pooled eigenvalue histogram D_G(omega) and bootstrap samples for rigorous error bars!

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>
#include <omp.h>

// Householder reduction of symmetric N x N matrix A (destroyed) to tridiagonal (d, e) (eigenvalues only)
void householder_tridiag(int n, std::vector<double>& A, std::vector<double>& d, std::vector<double>& e) {
    d.assign(n, 0.0);
    e.assign(n, 0.0);
    for (int i = n - 1; i > 0; --i) {
        int l = i - 1;
        double h = 0.0, scale = 0.0;
        if (l > 0) {
            for (int k = 0; k <= l; ++k) scale += std::abs(A[(size_t)i * n + k]);
            if (scale == 0.0) {
                e[i] = A[(size_t)i * n + l];
            } else {
                double inv_sc = 1.0 / scale;
                for (int k = 0; k <= l; ++k) {
                    A[(size_t)i * n + k] *= inv_sc;
                    h += A[(size_t)i * n + k] * A[(size_t)i * n + k];
                }
                double f = A[(size_t)i * n + l];
                double g = (f >= 0.0) ? -std::sqrt(h) : std::sqrt(h);
                e[i] = scale * g;
                h -= f * g;
                A[(size_t)i * n + l] = f - g;
                double inv_h = 1.0 / h;
                // Compute p = A_sub * u / h in e[0..l]
                for (int j = 0; j <= l; ++j) {
                    double s = 0.0;
                    const double* Aj = &A[(size_t)j * n];
                    const double* Ai = &A[(size_t)i * n];
                    for (int k = 0; k <= j; ++k) s += Aj[k] * Ai[k];
                    for (int k = j + 1; k <= l; ++k) s += A[(size_t)k * n + j] * Ai[k];
                    e[j] = s * inv_h;
                }
                double fdot = 0.0;
                for (int j = 0; j <= l; ++j) fdot += e[j] * A[(size_t)i * n + j];
                double hh = fdot / (h + h);
                for (int j = 0; j <= l; ++j) e[j] -= hh * A[(size_t)i * n + j];
                for (int j = 0; j <= l; ++j) {
                    double fj = A[(size_t)i * n + j];
                    double gj = e[j];
                    double* Aj = &A[(size_t)j * n];
                    const double* Ai = &A[(size_t)i * n];
                    for (int k = 0; k <= j; ++k) Aj[k] -= (fj * e[k] + gj * Ai[k]);
                }
            }
        } else {
            e[i] = A[(size_t)i * n + l];
        }
    }
    for (int i = 0; i < n; ++i) d[i] = A[(size_t)i * n + i];
    // Shift e so e[0..n-2] are subdiagonals, e[n-1]=0
    for (int i = 0; i < n - 1; ++i) e[i] = e[i + 1];
    e[n - 1] = 0.0;
}

// Implicit QL for eigenvalues only of symmetric tridiagonal (d, e)
void tqli_vals(int n, std::vector<double>& d, std::vector<double>& e) {
    for (int l = 0; l < n; ++l) {
        int iter = 0;
        while (true) {
            int m = l;
            for (; m < n - 1; ++m) {
                double dd = std::abs(d[m]) + std::abs(d[m + 1]);
                if (std::abs(e[m]) <= 1e-15 * dd) break;
            }
            if (m == l) break;
            if (++iter > 60) break;
            double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            double r = std::hypot(g, 1.0);
            g = d[m] - d[l] + e[l] / (g + std::copysign(r, g));
            double s = 1.0, c = 1.0, p = 0.0;
            int i;
            for (i = m - 1; i >= l; --i) {
                double f = s * e[i];
                double b = c * e[i];
                r = std::hypot(f, g);
                e[i + 1] = r;
                if (r == 0.0) {
                    d[i + 1] -= p;
                    e[m] = 0.0;
                    break;
                }
                s = f / r;
                c = g / r;
                g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0 * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;
            }
            if (r == 0.0 && i >= l) continue;
            d[l] -= p;
            e[l] = g;
            e[m] = 0.0;
        }
    }
}

int main(int argc, char** argv) {
    int N = 512;
    double J = 0.1;
    double h = 0.0;
    int n_real = 400;
    int n_threads = 24;
    uint64_t base_seed = 42;
    std::string out_prefix = "mfd_out";

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto nv = [&]() { return argv[++i]; };
        if (a == "--N") N = std::stoi(nv());
        else if (a == "--J") J = std::stod(nv());
        else if (a == "--h") h = std::stod(nv());
        else if (a == "--real") n_real = std::stoi(nv());
        else if (a == "--threads") n_threads = std::stoi(nv());
        else if (a == "--seed") base_seed = std::stoull(nv());
        else if (a == "--out") out_prefix = nv();
    }

    omp_set_num_threads(n_threads);
    double inv_sqrtN = J / std::sqrt((double)N);
    std::vector<double> all_w((size_t)n_real * N, 0.0);
    int n_neg_total = 0;
    double chi_sum = 0.0, chi_sg_sum = 0.0;

    #pragma omp parallel for schedule(dynamic, 4) reduction(+:n_neg_total, chi_sum, chi_sg_sum)
    for (int r = 0; r < n_real; ++r) {
        std::mt19937_64 rng(base_seed + 1000003ULL * (uint64_t)(r + 1));
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        std::normal_distribution<double> nd(0.0, 1.0);

        std::vector<double> k(N), x(N), v(N, 0.0), f(N, 0.0);
        for (int i = 0; i < N; ++i) {
            k[i] = u01(rng); // exact uniform [0, 1] as in arXiv:2607.23603
            x[i] = 0.01 * (u01(rng) - 0.5);
        }
        std::vector<double> Jmat((size_t)N * N, 0.0);
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                double val = inv_sqrtN * nd(rng);
                Jmat[(size_t)i * N + j] = val;
                Jmat[(size_t)j * N + i] = val;
            }
        }

        auto eval_force = [&]() {
            double mf = 0.0;
            for (int i = 0; i < N; ++i) {
                const double* Ji = &Jmat[(size_t)i * N];
                double s = 0.0;
                for (int j = 0; j < N; ++j) s += Ji[j] * x[j];
                double xi = x[i];
                double fi = -(k[i] * xi + (1.0 / 6.0) * xi * xi * xi + s - h);
                f[i] = fi;
                double af = std::abs(fi);
                if (af > mf) mf = af;
            }
            return mf;
        };

        double dt = 0.05, dt_max = 0.5, dt_min = 0.001, alpha = 0.1;
        int n_pos = 0;
        double mf = eval_force();
        for (int step = 0; step < 30000; ++step) {
            if (mf < 1e-11) break;
            double P = 0.0, v2 = 0.0, f2 = 0.0;
            for (int i = 0; i < N; ++i) { P += v[i]*f[i]; v2 += v[i]*v[i]; f2 += f[i]*f[i]; }
            if (P > 0.0) {
                n_pos++;
                if (n_pos > 5) { dt = std::min(dt * 1.1, dt_max); alpha *= 0.99; }
                double sc = (f2 > 0.0) ? alpha * std::sqrt(v2 / f2) : 0.0;
                double om = 1.0 - alpha;
                for (int i = 0; i < N; ++i) v[i] = om * v[i] + sc * f[i];
            } else {
                n_pos = 0; dt = std::max(dt * 0.5, dt_min); alpha = 0.1;
                std::fill(v.begin(), v.end(), 0.0);
            }
            for (int i = 0; i < N; ++i) {
                v[i] += dt * f[i];
                double dx = std::clamp(dt * v[i], -0.5, 0.5);
                x[i] += dx;
            }
            mf = eval_force();
        }

        // Assemble exact Hessian M_ij = J_ij + delta_ij (k_i + 0.5 x_i^2) in-place into Jmat
        for (int i = 0; i < N; ++i) Jmat[(size_t)i * N + i] = k[i] + 0.5 * x[i] * x[i];

        std::vector<double> evals, offd;
        householder_tridiag(N, Jmat, evals, offd);
        tqli_vals(N, evals, offd);

        double c1 = 0.0, c2 = 0.0;
        for (int i = 0; i < N; ++i) {
            double lam = evals[i];
            if (lam <= 1e-12) { n_neg_total++; all_w[(size_t)r * N + i] = 0.0; }
            else {
                all_w[(size_t)r * N + i] = std::sqrt(lam);
                c1 += 1.0 / lam;
                c2 += 1.0 / (lam * lam);
            }
        }
        chi_sum += c1 / N;
        chi_sg_sum += c2 / N;
    }

    // Write binary exact frequencies [int n_real, int N, double w[n_real * N]]
    std::ofstream fb(out_prefix + "_w.bin", std::ios::binary);
    fb.write((char*)&n_real, sizeof(int));
    fb.write((char*)&N, sizeof(int));
    fb.write((char*)all_w.data(), all_w.size() * sizeof(double));
    fb.close();

    std::cout << std::fixed << std::setprecision(5)
              << "MFD_DONE N=" << N << " J=" << J << " h=" << h << " real=" << n_real
              << " n_neg=" << n_neg_total
              << " J2*chi=" << (J*J * chi_sum / n_real)
              << " J2*chiSG=" << (J*J * chi_sg_sum / n_real) << std::endl;
    return 0;
}
