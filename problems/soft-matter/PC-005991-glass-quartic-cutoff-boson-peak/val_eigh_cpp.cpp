#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;

void householder_tridiag(int n, std::vector<double>& A, std::vector<double>& d, std::vector<double>& e) {
    d.assign(n, 0.0); e.assign(n, 0.0);
    for (int i = n - 1; i > 0; --i) {
        int l = i - 1;
        double h = 0.0, scale = 0.0;
        if (l > 0) {
            for (int k = 0; k <= l; ++k) scale += std::abs(A[(size_t)i * n + k]);
            if (scale == 0.0) { e[i] = A[(size_t)i * n + l]; }
            else {
                double inv_sc = 1.0 / scale;
                for (int k = 0; k <= l; ++k) {
                    A[(size_t)i * n + k] *= inv_sc;
                    h += A[(size_t)i * n + k] * A[(size_t)i * n + k];
                }
                double f = A[(size_t)i * n + l];
                double g = (f >= 0.0) ? -std::sqrt(h) : std::sqrt(h);
                e[i] = scale * g; h -= f * g; A[(size_t)i * n + l] = f - g;
                double inv_h = 1.0 / h;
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
                    double fj = A[(size_t)i * n + j], gj = e[j];
                    double* Aj = &A[(size_t)j * n];
                    const double* Ai = &A[(size_t)i * n];
                    for (int k = 0; k <= j; ++k) Aj[k] -= (fj * e[k] + gj * Ai[k]);
                }
            }
        } else { e[i] = A[(size_t)i * n + l]; }
    }
    for (int i = 0; i < n; ++i) d[i] = A[(size_t)i * n + i];
    for (int i = 0; i < n - 1; ++i) e[i] = e[i + 1];
    e[n - 1] = 0.0;
}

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
                double f = s * e[i], b = c * e[i];
                r = std::hypot(f, g); e[i + 1] = r;
                if (r == 0.0) { d[i + 1] -= p; e[m] = 0.0; break; }
                s = f / r; c = g / r; g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0 * c * b; p = s * r;
                d[i + 1] = g + p; g = c * r - b;
            }
            if (r == 0.0 && i >= l) continue;
            d[l] -= p; e[l] = g; e[m] = 0.0;
        }
    }
}

int main(int argc, char** argv) {
    if (argc < 2) return 1;
    std::string pref = argv[1];
    std::ifstream fh(pref + "_hess.bin", std::ios::binary);
    int Nact = 0, nnz = 0; double L = 0;
    fh.read((char*)&Nact, 4); fh.read((char*)&nnz, 4); fh.read((char*)&L, 8);
    std::vector<int> rp(Nact + 1), ci(nnz);
    std::vector<double> vals(9 * nnz);
    fh.read((char*)rp.data(), 4 * (Nact + 1));
    fh.read((char*)ci.data(), 4 * nnz);
    fh.read((char*)vals.data(), 8 * 9 * nnz);
    int dim = 3 * Nact;
    std::vector<double> H((size_t)dim * dim, 0.0);
    for (int i = 0; i < Nact; ++i)
        for (int p = rp[i]; p < rp[i + 1]; ++p) {
            int j = ci[p];
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b)
                    H[(size_t)(3*i+a)*dim + (3*j+b)] = vals[9*p + 3*a + b];
        }
    double sym_err = 0.0;
    for (int i = 0; i < dim; ++i)
        for (int j = i + 1; j < dim; ++j)
            sym_err = std::max(sym_err, std::abs(H[(size_t)i*dim+j] - H[(size_t)j*dim+i]));
    std::vector<double> d, e;
    householder_tridiag(dim, H, d, e);
    tqli_vals(dim, d, e);
    std::sort(d.begin(), d.end());
    int n_neg = 0;
    for (double v : d) if (v < -1e-7) n_neg++;
    std::cout << std::setprecision(8) << "Nact=" << Nact << " dim=" << dim << " L=" << L
              << " sym_err=" << sym_err << " n_neg=" << n_neg << "\n";
    std::cout << "Lowest 3 zero modes: " << d[0] << " " << d[1] << " " << d[2] << "\n";
    std::vector<double> w_ex;
    for (int k = 3; k < dim; ++k) w_ex.push_back(std::sqrt(std::max(0.0, d[k])));

    // Read Born-Huang cT from summary
    std::ifstream fs(pref + "_summary.csv");
    std::string hline, rline;
    std::getline(fs, hline); std::getline(fs, rline);
    std::stringstream rss(rline); std::string tok; std::vector<double> sv;
    while (std::getline(rss, tok, ',')) sv.push_back(std::stod(tok));
    double cT = sv[10];
    std::cout << "Born-Huang cT=" << cT << " -> predicted 1st transverse phonon w1 = 2*pi*cT/L = "
              << (2.0 * PI * cT / L) << "\n";

    std::ifstream fe(pref + "_eigs.csv");
    std::string line; std::getline(fe, line);
    double max_eig_err = 0.0; int ne = 0;
    while (std::getline(fe, line)) {
        std::stringstream ss(line); std::string t; std::vector<double> v;
        while (std::getline(ss, t, ',')) v.push_back(std::stod(t));
        if (v.size() >= 4 && ne < (int)w_ex.size()) {
            double err = std::abs(v[2] - w_ex[ne]) / std::max(1e-12, w_ex[ne]);
            max_eig_err = std::max(max_eig_err, err);
            if (ne < 12) {
                std::cout << "  mode " << ne << ": exact=" << w_ex[ne] << " lanczos=" << v[2]
                          << " PR=" << v[3] << " rel_err=" << err << "\n";
            }
            ne++;
        }
    }
    std::cout << "Max rel error across " << ne << " Lanczos modes vs dense QL: " << max_eig_err << "\n";

    std::ifstream fk(pref + "_kpm.bin", std::ios::binary);
    int ns = 0, M = 0; double lmax = 0;
    fk.read((char*)&ns, 4); fk.read((char*)&M, 4); fk.read((char*)&lmax, 8);
    std::vector<double> mu(M); fk.read((char*)mu.data(), 8 * M);
    std::vector<double> g(M);
    double a = PI / (M + 1.0), cota = 1.0 / std::tan(a);
    for (int m = 0; m < M; ++m) g[m] = ((M - m + 1.0)*std::cos(a*m) + std::sin(a*m)*cota) / (M + 1.0);
    int ng = 4000; double wmax = std::sqrt(lmax) * 0.999; double dw = wmax / ng;
    double cdf_kpm = 0.0, max_cdf_err = 0.0, prev_d = 0.0;
    for (int i = 1; i <= ng; ++i) {
        double w = i * dw; double x = 2.0 * w * w / lmax - 1.0;
        double b1 = 0, b2 = 0;
        for (int m = M - 1; m >= 1; --m) { double b0 = 2*x*b1 - b2 + 2*g[m]*mu[m]; b2 = b1; b1 = b0; }
        double D = (2.0 / (PI * std::sqrt(std::max(1e-12, lmax - w*w)))) * (g[0]*mu[0] + x*b1 - b2);
        cdf_kpm += 0.5 * (prev_d + D) * dw; prev_d = D;
        if (i % 100 == 0) {
            auto it = std::upper_bound(w_ex.begin(), w_ex.end(), w);
            double cdf_ex = (double)(it - w_ex.begin()) / (double)w_ex.size();
            max_cdf_err = std::max(max_cdf_err, std::abs(cdf_kpm - cdf_ex));
        }
    }
    std::cout << "Max Kolmogorov-Smirnov |F_KPM - F_exact| (M=" << M << "): " << max_cdf_err << "\n";
    return 0;
}
