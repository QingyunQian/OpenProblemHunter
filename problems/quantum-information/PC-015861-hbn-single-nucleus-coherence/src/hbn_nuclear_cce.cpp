// PC-15861. Thermally traced four-level gCCE pair approximation, secular echo and diffusion models.
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

using cplx = std::complex<double>;
constexpr double PI = 3.14159265358979323846264338327950288;
// Dipolar prefactor (mu_0 / 4pi) * h in MHz * Angstrom^3 / (MHz/T)^2
constexpr double DIP_CONST = 6.62607015e-5;
constexpr double GAMMA_E   = 28024.9514242; // MHz/T (H_e = +GAMMA_E * B . S)
constexpr double GAMMA_13C = 10.7084;       // MHz/T (H_n = -gamma_n * B . I)
constexpr double GAMMA_11B = 13.660;        // MHz/T (I = 3/2, 80.1%, C_Q = 3.004 MHz)
constexpr double GAMMA_10B = 4.575;         // MHz/T (I = 3,   19.9%, C_Q = 6.260 MHz)
constexpr double GAMMA_14N = 3.077;         // MHz/T (I = 1,   99.63%, C_Q = 0.230 MHz)
constexpr double GAMMA_15N = -4.316;        // MHz/T (I = 1/2, 0.37%, C_Q = 0)
constexpr double A_HBN = 2.504;             // Angstrom (in-plane lattice constant)
constexpr double C_HBN = 6.661;             // Angstrom (c-axis AA-prime lattice constant)

struct Mat3 {
    double m[3][3] = {{0}};
    double& operator()(int i, int j) { return m[i][j]; }
    double operator()(int i, int j) const { return m[i][j]; }
};
Mat3 diag3(double a, double b, double c) { Mat3 T; T(0,0)=a; T(1,1)=b; T(2,2)=c; return T; }
Mat3 scale3(const Mat3& A, double s) { Mat3 T; for(int i=0;i<3;++i) for(int j=0;j<3;++j) T(i,j)=A(i,j)*s; return T; }

struct Vec3 {
    double x = 0, y = 0, z = 0;
    Vec3() = default;
    Vec3(double a, double b, double c) : x(a), y(b), z(c) {}
    Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    double norm() const { return std::sqrt(x * x + y * y + z * z); }
};

struct CMat {
    int n = 0;
    std::vector<cplx> d;
    CMat() = default;
    explicit CMat(int n_) : n(n_), d(n_ * n_, cplx(0.0, 0.0)) {}
    cplx& operator()(int i, int j) { return d[i * n + j]; }
    const cplx& operator()(int i, int j) const { return d[i * n + j]; }
    void zero() { std::fill(d.begin(), d.end(), cplx(0.0, 0.0)); }
};

// Exact complex Hermitian Householder tridiagonalization + implicit shifted QL
void hermitian_eigh(const CMat& A, std::vector<double>& eval, CMat& V) {
    int n = A.n;
    eval.assign(n, 0.0);
    V = A;
    if (n == 1) { eval[0] = A(0, 0).real(); V(0, 0) = cplx(1.0, 0.0); return; }
    std::vector<double> diag(n, 0.0), sub(n, 0.0);
    std::vector<cplx> tau(n, cplx(0.0, 0.0)), p(n, cplx(0.0, 0.0));
    for (int i = 0; i < n - 2; ++i) {
        double norm2 = 0.0;
        for (int k = i + 1; k < n; ++k) norm2 += std::norm(V(k, i));
        double norm = std::sqrt(norm2);
        if (norm < 1e-300) { sub[i + 1] = 0.0; tau[i] = cplx(0.0, 0.0); V(i, i + 1) = cplx(0.0, 0.0); continue; }
        cplx alpha = V(i + 1, i);
        double abs_alpha = std::abs(alpha);
        cplx phase = (abs_alpha > 1e-300) ? (alpha / abs_alpha) : cplx(1.0, 0.0);
        cplx beta = -phase * norm, v0 = alpha - beta;
        double vnorm2 = 1.0;
        for (int k = i + 2; k < n; ++k) { V(k, i) /= v0; vnorm2 += std::norm(V(k, i)); }
        V(i + 1, i) = cplx(1.0, 0.0);
        double tau_r = 2.0 / vnorm2; tau[i] = cplx(tau_r, 0.0);
        for (int k = i + 1; k < n; ++k) p[k] = cplx(0.0, 0.0);
        for (int col = i + 1; col < n; ++col) {
            cplx vc = V(col, i);
            p[col] += V(col, col).real() * vc;
            for (int row = col + 1; row < n; ++row) {
                cplx a_rc = V(row, col);
                p[row] += a_rc * vc;
                p[col] += std::conj(a_rc) * V(row, i);
            }
        }
        cplx vHp(0.0, 0.0);
        for (int k = i + 1; k < n; ++k) { p[k] *= tau_r; vHp += std::conj(V(k, i)) * p[k]; }
        double alpha_w = 0.5 * tau_r * vHp.real();
        for (int k = i + 1; k < n; ++k) p[k] -= alpha_w * V(k, i);
        for (int col = i + 1; col < n; ++col) {
            cplx vc = V(col, i), pc = p[col];
            for (int row = col; row < n; ++row)
                V(row, col) -= V(row, i) * std::conj(pc) + p[row] * std::conj(vc);
            V(col, col) = cplx(V(col, col).real(), 0.0);
        }
        V(i, i + 1) = beta;
    }
    for (int i = 0; i < n; ++i) diag[i] = V(i, i).real();
    std::vector<cplx> ec(n, cplx(0.0, 0.0));
    for (int i = 0; i < n - 2; ++i) ec[i + 1] = V(i, i + 1);
    if (n >= 2) ec[n - 1] = V(n - 1, n - 2);
    CMat Q(n); for (int i = 0; i < n; ++i) Q(i, i) = cplx(1.0, 0.0);
    for (int i = n - 3; i >= 0; --i) {
        double tau_r = tau[i].real(); if (tau_r == 0.0) continue;
        for (int col = i + 1; col < n; ++col) {
            cplx dot(0.0, 0.0);
            for (int row = i + 1; row < n; ++row) {
                cplx vr = (row == i + 1) ? cplx(1.0, 0.0) : V(row, i);
                dot += std::conj(vr) * Q(row, col);
            }
            dot *= tau_r;
            for (int row = i + 1; row < n; ++row) {
                cplx vr = (row == i + 1) ? cplx(1.0, 0.0) : V(row, i);
                Q(row, col) -= vr * dot;
            }
        }
    }
    std::vector<cplx> D(n, cplx(1.0, 0.0)); sub[0] = 0.0;
    for (int k = 1; k < n; ++k) {
        double mag = std::abs(ec[k]); sub[k] = mag;
        D[k] = (mag > 1e-300) ? (D[k - 1] * (ec[k] / mag)) : D[k - 1];
    }
    for (int row = 0; row < n; ++row) for (int col = 0; col < n; ++col) Q(row, col) *= D[col];
    std::vector<double> e(n, 0.0); for (int i = 0; i < n - 1; ++i) e[i] = sub[i + 1];
    std::vector<double> Z(n * n, 0.0); for (int i = 0; i < n; ++i) Z[i * n + i] = 1.0;
    for (int l = 0; l < n; ++l) {
        int iter = 0;
        while (true) {
            int m = l;
            for (; m < n - 1; ++m) {
                double dd = std::abs(diag[m]) + std::abs(diag[m + 1]);
                if (std::abs(e[m]) <= 1e-15 * dd || std::abs(e[m]) < 1e-300) break;
            }
            if (m == l || ++iter > 150) break;
            double g = (diag[l + 1] - diag[l]) / (2.0 * e[l]);
            double r = std::hypot(g, 1.0);
            g = diag[m] - diag[l] + e[l] / (g + std::copysign(r, g));
            double s = 1.0, c = 1.0, p_ql = 0.0; bool broke = false;
            for (int i = m - 1; i >= l; --i) {
                double f = s * e[i], b = c * e[i], rr = std::hypot(f, g);
                e[i + 1] = rr;
                if (rr < 1e-300) { diag[i + 1] -= p_ql; e[m] = 0.0; broke = true; break; }
                s = f / rr; c = g / rr; g = diag[i + 1] - p_ql;
                double t = (diag[i] - g) * s + 2.0 * c * b;
                p_ql = s * t; diag[i + 1] = g + p_ql; g = c * t - b;
                for (int k = 0; k < n; ++k) {
                    double z1 = Z[k * n + (i + 1)], z0 = Z[k * n + i];
                    Z[k * n + (i + 1)] = s * z0 + c * z1; Z[k * n + i] = c * z0 - s * z1;
                }
            }
            if (!broke) { diag[l] -= p_ql; e[l] = g; e[m] = 0.0; }
        }
    }
    std::vector<int> idx(n); std::iota(idx.begin(), idx.end(), 0);
    std::sort(idx.begin(), idx.end(), [&](int a, int b) { return diag[a] < diag[b]; });
    for (int j = 0; j < n; ++j) eval[j] = diag[idx[j]];
    V.zero();
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            int jj = idx[j]; cplx sum(0.0, 0.0);
            for (int k = 0; k < n; ++k) sum += Q(i, k) * Z[k * n + jj];
            V(i, j) = sum;
        }
}

void real_sym_eigh(const std::vector<double>& A_in, int n, std::vector<double>& eval, std::vector<double>& V) {
    eval.assign(n, 0.0); V.assign(n * n, 0.0);
    for (int i = 0; i < n; ++i) V[i * n + i] = 1.0;
    if (n == 1) { eval[0] = A_in[0]; return; }
    std::vector<double> A = A_in;
    for (int sweep = 0; sweep < 60; ++sweep) {
        double off = 0.0;
        for (int p = 0; p < n; ++p) for (int q = p + 1; q < n; ++q) off += std::abs(A[p * n + q]);
        if (off < 1e-14) break;
        for (int p = 0; p < n; ++p)
            for (int q = p + 1; q < n; ++q) {
                double apq = A[p * n + q]; if (std::abs(apq) < 1e-16) continue;
                double app = A[p * n + p], aqq = A[q * n + q];
                double tau = (aqq - app) / (2.0 * apq);
                double t = (tau >= 0.0) ? (1.0 / (tau + std::hypot(1.0, tau))) : (-1.0 / (-tau + std::hypot(1.0, tau)));
                double c = 1.0 / std::hypot(1.0, t), s = t * c;
                A[p * n + p] = app - t * apq; A[q * n + q] = aqq + t * apq;
                A[p * n + q] = A[q * n + p] = 0.0;
                for (int r = 0; r < n; ++r) {
                    if (r == p || r == q) continue;
                    double arp = A[r * n + p], arq = A[r * n + q];
                    A[r * n + p] = A[p * n + r] = c * arp - s * arq;
                    A[r * n + q] = A[q * n + r] = s * arp + c * arq;
                }
                for (int r = 0; r < n; ++r) {
                    double vrp = V[r * n + p], vrq = V[r * n + q];
                    V[r * n + p] = c * vrp - s * vrq; V[r * n + q] = s * vrp + c * vrq;
                }
            }
    }
    for (int i = 0; i < n; ++i) eval[i] = A[i * n + i];
}

struct SpinOps {
    int dim; double S; CMat Sx, Sy, Sz;
    explicit SpinOps(double S_) : dim(static_cast<int>(std::round(2.0 * S_ + 1.0))), S(S_),
                                  Sx(dim), Sy(dim), Sz(dim) {
        for (int i = 0; i < dim; ++i) {
            double m = S - i; Sz(i, i) = cplx(m, 0.0);
            if (i + 1 < dim) {
                double val = std::sqrt(S * (S + 1.0) - m * (m - 1.0));
                Sx(i, i + 1) = cplx(0.5 * val, 0.0); Sx(i + 1, i) = cplx(0.5 * val, 0.0);
                Sy(i, i + 1) = cplx(0.0, -0.5 * val); Sy(i + 1, i) = cplx(0.0, 0.5 * val);
            }
        }
    }
    const CMat& op(int axis) const { return axis == 0 ? Sx : (axis == 1 ? Sy : Sz); }
};

struct BathSpin {
    int id = 0; std::string species; Vec3 pos;
    double I = 0.5; int dim = 2;
    double gamma = 0.0, cq = 0.0;
    Mat3 A_e, D_0;
};

Mat3 dipolar_tensor(const Vec3& r_vec, double g1, double g2, double sign_pref) {
    Mat3 T; double r = r_vec.norm(); if (r < 1e-9) return T;
    double c = sign_pref * DIP_CONST * g1 * g2 / (r * r * r);
    double n[3] = {r_vec.x / r, r_vec.y / r, r_vec.z / r};
    for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) T(a, b) = c * ((a == b ? 1.0 : 0.0) - 3.0 * n[a] * n[b]);
    return T;
}

double dip_zz(const Vec3& r_vec, double g1, double g2) {
    double r = r_vec.norm(); if (r < 1e-9) return 0.0;
    double nz = r_vec.z / r;
    return DIP_CONST * g1 * g2 / (r * r * r) * (1.0 - 3.0 * nz * nz);
}

std::vector<BathSpin> build_hbn_defect(
    const std::string& defect, double R_bath, bool monolayer,
    const std::string& isot_mode, uint64_t seed,
    double cq_11B = 3.004, double cq_10B = 6.260, double cq_14N = 0.230
) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    double d_bn = A_HBN / std::sqrt(3.0);
    bool is_cbon = (defect == "CBON");
    bool is_vb   = (defect == "VB");
    Vec3 origin = (is_cbon || is_vb) ? Vec3(0,0,0) : Vec3(0, d_bn, 0);
    int nxy = static_cast<int>(std::ceil(R_bath / (A_HBN * 0.85))) + 3;
    int nz = monolayer ? 0 : static_cast<int>(std::ceil(R_bath / C_HBN)) + 1;
    std::vector<BathSpin> bath;

    auto add_atom = [&](const Vec3& raw, bool is_B) {
        Vec3 p = raw - origin; double r = p.norm();
        if (r < 1e-4 || r > R_bath) return;
        if (is_cbon && !is_B && (p - Vec3(0.0, d_bn, 0.0)).norm() < 0.1) return;
        BathSpin sp; sp.pos = p; double u = u01(rng);
        if (is_B) {
            bool is_10B = (isot_mode == "nat") ? (u < 0.199) : (isot_mode == "10B14N" || isot_mode == "10B15N");
            if (is_10B) { sp.species="10B"; sp.I=3.0; sp.dim=7; sp.gamma=GAMMA_10B; sp.cq=cq_10B; }
            else        { sp.species="11B"; sp.I=1.5; sp.dim=4; sp.gamma=GAMMA_11B; sp.cq=cq_11B; }
        } else {
            bool is_15N = (isot_mode == "nat") ? (u < 0.0037) : (isot_mode == "11B15N" || isot_mode == "10B15N");
            if (is_15N) { sp.species="15N"; sp.I=0.5; sp.dim=2; sp.gamma=GAMMA_15N; sp.cq=0.0; }
            else        { sp.species="14N"; sp.I=1.0; sp.dim=3; sp.gamma=GAMMA_14N; sp.cq=cq_14N; }
        }
        sp.D_0 = dipolar_tensor(p, GAMMA_13C, sp.gamma, +1.0);
        sp.A_e = dipolar_tensor(p, GAMMA_E, sp.gamma, -1.0);
        bath.push_back(sp);
    };
    for (int iz = -nz; iz <= nz; ++iz) {
        double z0 = iz * C_HBN;
        for (int i = -nxy; i <= nxy; ++i)
            for (int j = -nxy; j <= nxy; ++j) {
                double x0 = i * A_HBN + j * 0.5 * A_HBN, y0 = j * 0.5 * std::sqrt(3.0) * A_HBN;
                add_atom(Vec3(x0, y0, z0), true); add_atom(Vec3(x0, y0 + d_bn, z0), false);
                if (!monolayer) {
                    double z1 = z0 + 0.5 * C_HBN;
                    if (std::abs(z1) <= R_bath + 1e-6) { add_atom(Vec3(x0, y0, z1), false); add_atom(Vec3(x0, y0 + d_bn, z1), true); }
                }
            }
    }
    std::sort(bath.begin(), bath.end(), [](const BathSpin& a, const BathSpin& b) { return a.pos.norm() < b.pos.norm(); });
    for (size_t i = 0; i < bath.size(); ++i) bath[i].id = static_cast<int>(i);

    // Assign exact Gao et al. (Nature 643, 943, 2025) SI Tables S4 (CBON+ HSE) / S6 (CBCN+ HSE) hyperfine tensors
    if (is_cbon) {
        for (auto& sp : bath) {
            if (std::abs(sp.pos.z) > 0.1) continue;
            double r = sp.pos.norm(), ang = std::atan2(sp.pos.y, sp.pos.x) * 180.0 / PI;
            bool is_B = (sp.species == "11B" || sp.species == "10B");
            double sf = is_B ? (sp.gamma / GAMMA_11B) : (sp.gamma / GAMMA_14N);
            if (!is_B && std::abs(r - d_bn) < 0.1) sp.A_e = scale3(diag3(-8.37, -9.36, 2.63), sf);
            else if (is_B && std::abs(r - A_HBN) < 0.1) {
                if (std::abs(ang - 60.0) < 10.0 || std::abs(ang - 120.0) < 10.0) sp.A_e = scale3(diag3(-1.74, -1.91, 0.84), sf);
                else if (std::abs(ang) < 10.0 || std::abs(std::abs(ang) - 180.0) < 10.0) sp.A_e = scale3(diag3(1.83, -1.32, 7.35), sf);
                else sp.A_e = scale3(diag3(0.32, 1.70, -2.34), sf);
            } else if (!is_B && std::abs(r - 2.0 * d_bn) < 0.1) {
                if (std::abs(ang + 90.0) < 10.0) sp.A_e = scale3(diag3(0.13, -0.28, 2.50), sf);
                else sp.A_e = scale3(diag3(-0.03, -0.47, 1.07), sf);
            } else if (!is_B && std::abs(r - std::sqrt(7.0) * d_bn) < 0.15 && sp.pos.y > 0) sp.A_e = scale3(diag3(-0.18, -0.20, -0.06), sf);
            else if (is_B && std::abs(r - 3.0 * d_bn) < 0.15 && std::abs(ang - 90.0) < 10.0) sp.A_e = scale3(diag3(-0.36, -0.39, 0.40), sf);
        }
    } else if (defect == "CBCN") {
        for (auto& sp : bath) {
            if (std::abs(sp.pos.z) > 0.1) continue;
            double r = sp.pos.norm(), ang = std::atan2(sp.pos.y, sp.pos.x) * 180.0 / PI;
            bool is_B = (sp.species == "11B" || sp.species == "10B");
            double sf = is_B ? (sp.gamma / GAMMA_11B) : (sp.gamma / GAMMA_14N);
            if (is_B && std::abs(r - d_bn) < 0.1) {
                if (std::abs(ang + 90.0) < 10.0) sp.A_e = scale3(diag3(-18.87, -18.42, -23.76), sf);
                else sp.A_e = scale3(diag3(-18.69, -15.21, -24.68), sf);
            } else if (!is_B && std::abs(r - A_HBN) < 0.1) {
                if (std::abs(ang - 60.0) < 10.0 || std::abs(ang - 120.0) < 10.0) sp.A_e = scale3(diag3(0.11, -0.52, 6.82), sf);
                else if (std::abs(ang) < 10.0 || std::abs(std::abs(ang) - 180.0) < 10.0) sp.A_e = scale3(diag3(0.03, -0.59, 3.03), sf);
                else sp.A_e = scale3(diag3(-0.05, 0.10, -0.63), sf);
            } else if (is_B && std::abs(r - 2.0 * d_bn) < 0.1) {
                if (std::abs(ang - 90.0) < 10.0) sp.A_e = scale3(diag3(-1.35, -0.87, -2.70), sf);
                else sp.A_e = scale3(diag3(-2.37, -2.64, -1.22), sf);
            }
        }
    }
    return bath;
}

void add_single_op(CMat& H, const std::vector<int>& dims, int slot, const CMat& M) {
    int nl = 1, nr = 1;
    for (int i = 0; i < slot; ++i) nl *= dims[i];
    for (size_t i = slot + 1; i < dims.size(); ++i) nr *= dims[i];
    int dk = dims[slot];
    for (int l = 0; l < nl; ++l) {
        int bl = l * dk * nr;
        for (int a = 0; a < dk; ++a) for (int b = 0; b < dk; ++b) {
            cplx v = M(a, b); if (std::abs(v) < 1e-30) continue;
            int r0 = bl + a * nr, c0 = bl + b * nr;
            for (int r = 0; r < nr; ++r) H(r0 + r, c0 + r) += v;
        }
    }
}

void add_two_spin_op(CMat& H, const std::vector<int>& dims, int s1, const SpinOps& op1, int s2, const SpinOps& op2, const Mat3& T) {
    int d1 = dims[s1], d2 = dims[s2], nl = 1, nm = 1, nr = 1;
    for (int i = 0; i < s1; ++i) nl *= dims[i];
    for (int i = s1 + 1; i < s2; ++i) nm *= dims[i];
    for (size_t i = s2 + 1; i < dims.size(); ++i) nr *= dims[i];
    int d12 = d1 * d2; std::vector<cplx> M2(d12 * d12, cplx(0.0, 0.0));
    for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) {
        double tab = T(a, b); if (std::abs(tab) < 1e-30) continue;
        const CMat& A = op1.op(a); const CMat& B = op2.op(b);
        for (int i1 = 0; i1 < d1; ++i1) for (int j1 = 0; j1 < d1; ++j1) {
            cplx va = A(i1, j1) * tab; if (std::abs(va) < 1e-30) continue;
            for (int i2 = 0; i2 < d2; ++i2) for (int j2 = 0; j2 < d2; ++j2) {
                cplx vb = B(i2, j2); if (std::abs(vb) < 1e-30) continue;
                M2[(i1 * d2 + i2) * d12 + (j1 * d2 + j2)] += va * vb;
            }
        }
    }
    int sl = d1 * nm * d2 * nr, s_1 = nm * d2 * nr, sm = d2 * nr;
    for (int i1 = 0; i1 < d1; ++i1) for (int i2 = 0; i2 < d2; ++i2) {
        int r12 = i1 * d2 + i2;
        for (int j1 = 0; j1 < d1; ++j1) for (int j2 = 0; j2 < d2; ++j2) {
            cplx val = M2[r12 * d12 + (j1 * d2 + j2)]; if (std::abs(val) < 1e-30) continue;
            for (int l = 0; l < nl; ++l) {
                int bl = l * sl;
                for (int m = 0; m < nm; ++m) {
                    int r0 = bl + i1 * s_1 + m * sm + i2 * nr;
                    int c0 = bl + j1 * s_1 + m * sm + j2 * nr;
                    for (int r = 0; r < nr; ++r) H(r0 + r, c0 + r) += val;
                }
            }
        }
    }
}

CMat build_single_bath_H(const BathSpin& sp, const Vec3& B, const SpinOps& ops) {
    CMat H(sp.dim);
    for (int i = 0; i < sp.dim; ++i)
        for (int j = 0; j < sp.dim; ++j)
            H(i, j) = -sp.gamma * (B.x * ops.Sx(i, j) + B.y * ops.Sy(i, j) + B.z * ops.Sz(i, j));
    if (sp.I > 0.51 && std::abs(sp.cq) > 1e-15) {
        double qp = sp.cq / (4.0 * sp.I * (2.0 * sp.I - 1.0)), II1 = sp.I * (sp.I + 1.0);
        for (int i = 0; i < sp.dim; ++i) { double m = sp.I - i; H(i, i) += qp * (3.0 * m * m - II1); }
    }
    return H;
}

struct CentralQubit4 { CMat Hc, U_pi; std::array<cplx, 4> ket_a, ket_b, ket_psi; };

CentralQubit4 build_cq4(const Vec3& B, const Mat3& A0) {
    SpinOps op(0.5); CMat Hc(4); std::vector<int> dims = {2, 2};
    CMat He(2), Hn(2);
    for(int i=0;i<2;++i) for(int j=0;j<2;++j) {
        He(i,j) = GAMMA_E * (B.x*op.Sx(i,j) + B.y*op.Sy(i,j) + B.z*op.Sz(i,j));
        Hn(i,j) = -GAMMA_13C * (B.x*op.Sx(i,j) + B.y*op.Sy(i,j) + B.z*op.Sz(i,j));
    }
    add_single_op(Hc, dims, 0, He); add_single_op(Hc, dims, 1, Hn);
    add_two_spin_op(Hc, dims, 0, op, 1, op, A0);
    std::vector<double> ev; CMat V; hermitian_eigh(Hc, ev, V);
    CentralQubit4 cq; cq.Hc = Hc; cq.U_pi = CMat(4);
    for (int k = 0; k < 4; ++k) { cq.ket_a[k] = V(k, 0); cq.ket_b[k] = V(k, 1); cq.ket_psi[k] = (V(k, 0) + V(k, 1)) / std::sqrt(2.0); }
    for (int r = 0; r < 4; ++r) for (int c = 0; c < 4; ++c)
        cq.U_pi(r, c) = V(r,0)*std::conj(V(c,1)) + V(r,1)*std::conj(V(c,0))
                      + V(r,2)*std::conj(V(c,2)) + V(r,3)*std::conj(V(c,3));
    return cq;
}

std::vector<cplx> cluster_gcce4(const CMat& H_tot, int db, const CentralQubit4& cq, const std::vector<double>& times_us) {
    int D = 4 * db;
    std::vector<double> ev; CMat V; hermitian_eigh(H_tot, ev, V);
    std::vector<cplx> X1(D * db, 0.0), Ya(db * D, 0.0), Yb(db * D, 0.0);
    for (int k = 0; k < D; ++k) for (int j = 0; j < db; ++j) {
        cplx s(0,0); for (int c = 0; c < 4; ++c) s += std::conj(V(c*db+j, k)) * cq.ket_psi[c];
        X1[k*db+j] = s;
    }
    for (int i = 0; i < db; ++i) for (int k = 0; k < D; ++k) {
        cplx sa(0,0), sb(0,0);
        for (int c = 0; c < 4; ++c) { cplx vk = V(c*db+i, k); sa += std::conj(cq.ket_a[c])*vk; sb += std::conj(cq.ket_b[c])*vk; }
        Ya[i*D+k] = sa; Yb[i*D+k] = sb;
    }
    std::vector<cplx> UV(D*D, 0.0);
    for (int c1=0;c1<4;++c1) for(int c2=0;c2<4;++c2) {
        cplx u = cq.U_pi(c1,c2); if (std::abs(u) < 1e-30) continue;
        for (int j=0;j<db;++j) { int ro=c1*db+j, ri=c2*db+j; for(int k=0;k<D;++k) UV[ro*D+k] += u*V(ri,k); }
    }
    struct Entry { int col; cplx val; };
    std::vector<std::vector<Entry>> Mpi(D);
    for (int i=0;i<D;++i) for(int j=0;j<D;++j) {
        cplx s(0,0); for(int r=0;r<D;++r) s += std::conj(V(r,i))*UV[r*D+j];
        if (std::norm(s) > 1e-22) Mpi[i].push_back({j, s});
    }
    std::vector<cplx> L(times_us.size(), 0.0), ph(D), X2(D*db), X4(D*db);
    for (size_t ti = 0; ti < times_us.size(); ++ti) {
        double hw = PI * times_us[ti];
        for (int k=0;k<D;++k) ph[k] = std::polar(1.0, -hw * ev[k]);
        for (int k=0;k<D;++k) for(int j=0;j<db;++j) X2[k*db+j] = ph[k] * X1[k*db+j];
        for (int i=0;i<D;++i) {
            cplx phi = ph[i];
            for (int j=0;j<db;++j) {
                cplx s(0,0); for (const auto& e : Mpi[i]) s += e.val * X2[e.col*db+j];
                X4[i*db+j] = phi * s;
            }
        }
        cplx tr(0,0);
        for (int i=0;i<db;++i) for(int j=0;j<db;++j) {
            cplx aij(0,0), bij(0,0);
            for (int k=0;k<D;++k) { cplx x = X4[k*db+j]; aij += Ya[i*D+k]*x; bij += Yb[i*D+k]*x; }
            tr += aij * std::conj(bij);
        }
        L[ti] = (2.0 / db) * tr;
    }
    return L;
}

// M-block exact secular CCE-2 (for VB- benchmark & S=0 nuclear storage, thermal or pure-state MC-CCE-2)
std::vector<cplx> eval_pair_mblock(
    const BathSpin& si, const BathSpin& sj, double ci, double cj, double hi, double hj,
    const std::vector<double>& times_us, int pure_ia = -1, int pure_ib = -1
) {
    int di = si.dim, dj = sj.dim, nt = static_cast<int>(times_us.size());
    double Ii = si.I, Ij = sj.I;
    double dzz = dip_zz(sj.pos - si.pos, si.gamma, sj.gamma);
    double b_ff = -0.25 * dzz;
    double qpi = (Ii > 0.51) ? (si.cq / (4.0 * Ii * (2.0 * Ii - 1.0))) : 0.0;
    double qpj = (Ij > 0.51) ? (sj.cq / (4.0 * Ij * (2.0 * Ij - 1.0))) : 0.0;
    int s_lo = (pure_ia >= 0) ? (pure_ia + pure_ib) : 0;
    int s_hi = (pure_ia >= 0) ? (pure_ia + pure_ib) : (di + dj - 2);
    double norm_d = (pure_ia >= 0) ? 1.0 : static_cast<double>(di * dj);
    std::vector<cplx> tr_tot(nt, cplx(0.0, 0.0));
    for (int s = s_lo; s <= s_hi; ++s) {
        int ia_min = std::max(0, s - (dj - 1)), ia_max = std::min(di - 1, s);
        int nb = ia_max - ia_min + 1;
        if (nb == 1) { for (int ti = 0; ti < nt; ++ti) tr_tot[ti] += cplx(1.0, 0.0); continue; }
        std::vector<double> H0(nb * nb, 0.0), H1(nb * nb, 0.0);
        for (int k = 0; k < nb; ++k) {
            int ia = ia_min + k, ib = s - ia;
            double mi = Ii - ia, mj = Ij - ib;
            double dc = hi * mi + hj * mj + dzz * mi * mj
                      + qpi * (3.0 * mi * mi - Ii * (Ii + 1.0)) + qpj * (3.0 * mj * mj - Ij * (Ij + 1.0));
            double dh = 0.5 * (ci * mi + cj * mj);
            H0[k * nb + k] = dc - dh; H1[k * nb + k] = dc + dh;
            if (k + 1 < nb) {
                double off = b_ff * std::sqrt((Ii * (Ii + 1.0) - mi * (mi - 1.0)) * (Ij * (Ij + 1.0) - mj * (mj + 1.0)));
                H0[k * nb + (k + 1)] = H0[(k + 1) * nb + k] = off;
                H1[k * nb + (k + 1)] = H1[(k + 1) * nb + k] = off;
            }
        }
        std::vector<double> e0, e1, V0, V1;
        real_sym_eigh(H0, nb, e0, V0); real_sym_eigh(H1, nb, e1, V1);
        std::vector<double> O(nb * nb, 0.0);
        for (int i = 0; i < nb; ++i) for (int j = 0; j < nb; ++j) {
            double sm = 0; for (int k = 0; k < nb; ++k) sm += V0[k*nb+i] * V1[k*nb+j];
            O[i*nb+j] = sm;
        }
        if (pure_ia >= 0) {
            int k0 = pure_ia - ia_min;
            std::vector<cplx> ph0(nb), ph1(nb), w0(nb), w1(nb), u01(nb), u10(nb);
            for (int ti = 0; ti < nt; ++ti) {
                double hw = PI * times_us[ti];
                for (int k = 0; k < nb; ++k) { ph0[k] = std::polar(1.0, -hw*e0[k]); ph1[k] = std::polar(1.0, -hw*e1[k]); }
                for (int c = 0; c < nb; ++c) { w0[c] = V0[k0*nb+c]*ph0[c]; w1[c] = V1[k0*nb+c]*ph1[c]; }
                for (int a = 0; a < nb; ++a) { cplx sm(0,0); for (int c=0;c<nb;++c) sm += O[c*nb+a]*w0[c]; u10[a] = ph1[a]*sm; }
                for (int c = 0; c < nb; ++c) { cplx sm(0,0); for (int a=0;a<nb;++a) sm += O[c*nb+a]*w1[a]; u01[c] = ph0[c]*sm; }
                cplx ip(0,0); for (int c=0;c<nb;++c) for(int a=0;a<nb;++a) ip += std::conj(u01[c])*O[c*nb+a]*u10[a];
                tr_tot[ti] += ip;
            }
        } else {
            std::vector<cplx> ph0(nb), ph1(nb);
            for (int ti = 0; ti < nt; ++ti) {
                double hw = PI * times_us[ti];
                for (int c = 0; c < nb; ++c) { ph0[c] = std::polar(1.0, -hw*e0[c]); ph1[c] = std::polar(1.0, hw*e1[c]); }
                cplx tb(0,0);
                for (int b = 0; b < nb; ++b) for (int a = 0; a < nb; ++a) {
                    cplx mba(0,0); for (int c = 0; c < nb; ++c) mba += O[c*nb+b]*ph0[c]*O[c*nb+a];
                    tb += ph1[a] * std::conj(ph1[b]) * std::norm(mba);
                }
                tr_tot[ti] += tb;
            }
        }
    }
    for (int ti = 0; ti < nt; ++ti) tr_tot[ti] /= norm_d;
    return tr_tot;
}

std::tuple<double, double, double> fit_decay(const std::vector<double>& times, const std::vector<double>& labs) {
    double t1e = -1.0, inv_e = std::exp(-1.0);
    for (size_t i = 1; i < times.size(); ++i)
        if (labs[i-1] >= inv_e && labs[i] <= inv_e) {
            double y0 = std::log(std::max(labs[i-1], 1e-12)), y1 = std::log(std::max(labs[i], 1e-12));
            t1e = times[i-1] + ((-1.0 - y0)/(y1 - y0))*(times[i] - times[i-1]);
            break;
        }
    double sx=0, sy=0, sxx=0, sxy=0; int cnt=0;
    for (size_t i = 0; i < times.size(); ++i)
        if (times[i] > 0.0 && labs[i] > 0.12 && labs[i] < 0.92) {
            double x = std::log(times[i]), y = std::log(-std::log(labs[i]));
            sx+=x; sy+=y; sxx+=x*x; sxy+=x*y; cnt++;
        }
    double t2f = t1e, nf = 0.0;
    if (cnt >= 3 && std::abs(cnt*sxx - sx*sx) > 1e-12) {
        nf = (cnt*sxy - sx*sy)/(cnt*sxx - sx*sx);
        t2f = std::exp(-(sy - nf*sx)/(cnt*nf));
    }
    return {t1e, t2f, nf};
}

// 1. Unit test Hermitian eigensolver (n=2..64) + export 64x64 tilted gCCE-2 pair Hamiltonian for SciPy expm check
void run_unit_and_export(const std::string& export_path) {
    std::mt19937_64 rng(42); std::normal_distribution<double> nd(0.0, 1.0);
    double max_res = 0.0, max_unit = 0.0;
    for (int n : {2, 4, 9, 16, 28, 49, 64}) {
        CMat H(n);
        for (int i = 0; i < n; ++i) {
            H(i, i) = cplx(nd(rng), 0.0);
            for (int j = i + 1; j < n; ++j) { cplx v(nd(rng), nd(rng)); H(i, j) = v; H(j, i) = std::conj(v); }
        }
        std::vector<double> ev; CMat V; hermitian_eigh(H, ev, V);
        double ee = 0, nh = 0, eu = 0;
        for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
            nh += std::norm(H(i,j)); cplx hv(0,0), uu(0,0);
            for (int k = 0; k < n; ++k) { hv += H(i,k)*V(k,j); uu += std::conj(V(k,i))*V(k,j); }
            ee += std::norm(hv - V(i,j)*ev[j]);
            eu += std::norm(uu - (i==j ? cplx(1,0) : cplx(0,0)));
        }
        max_res = std::max(max_res, std::sqrt(ee / nh));
        max_unit = std::max(max_unit, std::sqrt(eu));
    }
    std::cout << std::scientific << std::setprecision(3)
              << "UNIT_EIGH max_res=" << max_res << " max_unit=" << max_unit << std::endl;

    // Export 64x64 4-level gCCE-2 Hamiltonian for CBON+ pair (106,397) at B0=71.8mT, th=5deg
    auto bath = build_hbn_defect("CBON", 10.0, false, "nat", 2000);
    double th = 5.0 * PI / 180.0;
    Vec3 Bvec(0.0718 * std::sin(th), 0.0, 0.0718 * std::cos(th));
    Mat3 A0 = diag3(53.38, 53.07, 313.82);
    auto cqm = build_cq4(Bvec, A0);
    SpinOps op_half(0.5), op_11B(1.5);
    const auto& si = bath[106]; const auto& sj = bath[397];
    int db = si.dim * sj.dim; std::vector<int> dims = {2, 2, si.dim, sj.dim};
    CMat H12(4 * db);
    for (int r=0;r<4;++r) for(int c=0;c<4;++c) for(int k=0;k<db;++k) H12(r*db+k, c*db+k) += cqm.Hc(r,c);
    add_single_op(H12, dims, 2, build_single_bath_H(si, Bvec, op_11B));
    add_single_op(H12, dims, 3, build_single_bath_H(sj, Bvec, op_11B));
    add_two_spin_op(H12, dims, 0, op_half, 2, op_11B, si.A_e);
    add_two_spin_op(H12, dims, 0, op_half, 3, op_11B, sj.A_e);
    add_two_spin_op(H12, dims, 1, op_half, 2, op_11B, si.D_0);
    add_two_spin_op(H12, dims, 1, op_half, 3, op_11B, sj.D_0);
    add_two_spin_op(H12, dims, 2, op_11B, 3, op_11B, dipolar_tensor(sj.pos - si.pos, si.gamma, sj.gamma, +1.0));
    std::vector<double> times = {0.0, 500.0, 1000.0, 2000.0, 4000.0};
    auto L12 = cluster_gcce4(H12, db, cqm, times);
    std::cout << std::fixed << std::setprecision(14) << "GCCE64_CPP";
    for (size_t i = 0; i < times.size(); ++i) std::cout << " " << std::abs(L12[i]);
    std::cout << std::endl;

    std::ofstream f(export_path);
    f << std::setprecision(16) << H12.n << "\n";
    for (int r=0;r<4;++r) f << cqm.ket_a[r].real() << " " << cqm.ket_a[r].imag() << "\n";
    for (int r=0;r<4;++r) f << cqm.ket_b[r].real() << " " << cqm.ket_b[r].imag() << "\n";
    for (int r=0;r<H12.n;++r) for(int c=0;c<H12.n;++c) f << H12(r,c).real() << " " << H12(r,c).imag() << "\n";
}

// 2. VB- literature benchmark (Monolayer nat-hBN NO Q / WITH Q vs Ye-Seo-Galli 2019 & Lee-Park-Seo 2022)
void run_vb_bench(const std::string& tag, bool monolayer, const std::string& isot, bool with_Q, double R_bath, double r_dip) {
    std::vector<double> times;
    double tmax = (isot == "10B14N") ? 200.0 : (monolayer ? 120.0 : 80.0);
    for (int i = 0; i <= 50; ++i) times.push_back(tmax * i / 50.0);
    auto bath = build_hbn_defect("VB", R_bath, monolayer, isot, 1000, with_Q ? 3.004 : 0.0, with_Q ? 6.260 : 0.0, with_Q ? 0.230 : 0.0);
    int nb = static_cast<int>(bath.size());
    std::vector<std::pair<int, int>> pairs;
    for (int i = 0; i < nb; ++i) for (int j = i + 1; j < nb; ++j)
        if (bath[i].species == bath[j].species && (bath[i].pos - bath[j].pos).norm() <= r_dip) pairs.emplace_back(i, j);
    std::vector<cplx> logL(times.size(), 0.0);
    #pragma omp parallel
    {
        std::vector<cplx> loc(times.size(), 0.0);
        #pragma omp for schedule(dynamic, 32)
        for (size_t pi = 0; pi < pairs.size(); ++pi) {
            int i = pairs[pi].first, j = pairs[pi].second;
            // S=1 VB- qubit |0> <-> |+1>: central-state shift is c_i = A_e(2,2), common offset h_i = 0.5*A_e(2,2)
            auto Lp = eval_pair_mblock(bath[i], bath[j], bath[i].A_e(2,2), bath[j].A_e(2,2),
                                       0.5*bath[i].A_e(2,2), 0.5*bath[j].A_e(2,2), times);
            for (size_t ti = 0; ti < times.size(); ++ti) loc[ti] += std::log(Lp[ti]);
        }
        #pragma omp critical
        { for (size_t ti = 0; ti < times.size(); ++ti) logL[ti] += loc[ti]; }
    }
    std::vector<double> labs(times.size());
    for (size_t ti = 0; ti < times.size(); ++ti) labs[ti] = std::abs(std::exp(logL[ti]));
    auto [t1e, t2f, nf] = fit_decay(times, labs);
    std::cout << std::fixed << std::setprecision(2) << "BENCH " << tag << " T2_us=" << t2f << " n=" << nf << std::endl;
}

// 3. S=0 Decoupled CCE-2 & MC-CCE-2 verification
void run_s0_verif(const std::string& tag, const std::string& defect, const std::string& isot, bool with_Q, double tmax_us, int n_mc) {
    std::vector<double> times;
    for (int i = 0; i <= 40; ++i) times.push_back(tmax_us * i / 40.0);
    auto bath = build_hbn_defect(defect, 14.0, false, isot, 4000, with_Q?3.004:0.0, with_Q?6.260:0.0, with_Q?0.230:0.0);
    int nb = static_cast<int>(bath.size());
    std::vector<std::pair<int, int>> pairs;
    for (int i = 0; i < nb; ++i) for (int j = i + 1; j < nb; ++j)
        if (bath[i].species == bath[j].species && (bath[i].pos - bath[j].pos).norm() <= 5.5) pairs.emplace_back(i, j);
    std::vector<cplx> logL(times.size(), 0.0);
    #pragma omp parallel
    {
        std::vector<cplx> loc(times.size(), 0.0);
        #pragma omp for schedule(dynamic, 32)
        for (size_t pi = 0; pi < pairs.size(); ++pi) {
            int i = pairs[pi].first, j = pairs[pi].second;
            auto Lp = eval_pair_mblock(bath[i], bath[j], bath[i].D_0(2,2), bath[j].D_0(2,2), 0.0, 0.0, times);
            for (size_t ti = 0; ti < times.size(); ++ti) loc[ti] += std::log(Lp[ti]);
        }
        #pragma omp critical
        { for (size_t ti = 0; ti < times.size(); ++ti) logL[ti] += loc[ti]; }
    }
    std::vector<double> l2(times.size());
    for (size_t ti = 0; ti < times.size(); ++ti) l2[ti] = std::abs(std::exp(logL[ti]));
    auto [t1e2, t2f2, n2] = fit_decay(times, l2);

    // Pure-state MC-CCE-2
    std::vector<std::vector<std::pair<int, double>>> mf_nbrs(nb);
    for (int i = 0; i < nb; ++i) for (int j = i + 1; j < nb; ++j)
        if ((bath[i].pos - bath[j].pos).norm() <= 10.0) {
            double d = dip_zz(bath[j].pos - bath[i].pos, bath[i].gamma, bath[j].gamma);
            mf_nbrs[i].emplace_back(j, d); mf_nbrs[j].emplace_back(i, d);
        }
    std::mt19937_64 mrng(90000);
    std::vector<std::vector<int>> states(n_mc, std::vector<int>(nb));
    for (int m = 0; m < n_mc; ++m) for (int i = 0; i < nb; ++i) states[m][i] = static_cast<int>(mrng() % bath[i].dim);
    std::vector<cplx> Lmc(times.size(), 0.0);
    #pragma omp parallel
    {
        std::vector<cplx> lsum(times.size(), 0.0);
        #pragma omp for schedule(dynamic, 1)
        for (int m = 0; m < n_mc; ++m) {
            std::vector<double> mv(nb), ht(nb, 0.0);
            for (int i = 0; i < nb; ++i) mv[i] = bath[i].I - states[m][i];
            for (int i = 0; i < nb; ++i) for (auto [j, d] : mf_nbrs[i]) ht[i] += d * mv[j];
            std::vector<cplx> ll(times.size(), 0.0);
            for (size_t pi = 0; pi < pairs.size(); ++pi) {
                int i = pairs[pi].first, j = pairs[pi].second;
                double dij = dip_zz(bath[j].pos - bath[i].pos, bath[i].gamma, bath[j].gamma);
                auto Lp = eval_pair_mblock(bath[i], bath[j], bath[i].D_0(2,2), bath[j].D_0(2,2),
                                           ht[i] - dij*mv[j], ht[j] - dij*mv[i], times, states[m][i], states[m][j]);
                for (size_t ti = 0; ti < times.size(); ++ti) ll[ti] += std::log(Lp[ti]);
            }
            for (size_t ti = 0; ti < times.size(); ++ti) lsum[ti] += std::exp(ll[ti]) / static_cast<double>(n_mc);
        }
        #pragma omp critical
        { for (size_t ti = 0; ti < times.size(); ++ti) Lmc[ti] += lsum[ti]; }
    }
    std::vector<double> lmc_abs(times.size());
    for (size_t ti = 0; ti < times.size(); ++ti) lmc_abs[ti] = std::abs(Lmc[ti]);
    auto [t1em, t2fm, nm] = fit_decay(times, lmc_abs);
    std::cout << std::fixed << std::setprecision(1)
              << "S0_VERIF " << tag << " CCE2_us=" << t2f2 << " MC_CCE2_us=" << t2fm << std::endl;
}

// 4. Model of 3D lattice conserved-magnetization spin-diffusion solver (frozen-core & S=0 cross-check)
struct LatticeM2 { double M2_11B_Q, M2_11B_noQ, M2_10B_Q, M2_14N_Q; };
LatticeM2 compute_m2(const std::string& isot, bool monolayer) {
    double f11 = (isot == "nat") ? 0.801 : ((isot == "11B14N" || isot == "11B15N") ? 1.0 : 0.0);
    double f10 = 1.0 - f11, f14 = (isot == "nat") ? 0.9963 : ((isot == "11B14N" || isot == "10B14N") ? 1.0 : 0.0);
    double f15 = 1.0 - f14, d_bn = A_HBN / std::sqrt(3.0);
    auto calc = [&](bool cB, double gc, double qr, bool wQ) {
        Vec3 org = cB ? Vec3(0,0,0) : Vec3(0, d_bn, 0);
        double m2 = 0.0; int nz = monolayer ? 0 : 3;
        auto add = [&](Vec3 raw, bool is_B) {
            Vec3 p = raw - org; double r = p.norm(); if (r < 1e-4 || r > 16.0) return;
            auto ct = [&](double pr, double Ij, double gj, bool same) {
                if (pr <= 0) return; double dk = dip_zz(p, gc, gj) * 1e3;
                double fvv = same ? (wQ ? (1.0 + 1.25 * qr) : 2.25) : 1.0;
                m2 += pr * (Ij*(Ij+1.0)/3.0) * fvv * dk * dk;
            };
            if (is_B) { ct(f11, 1.5, GAMMA_11B, cB && std::abs(gc-GAMMA_11B)<0.1); ct(f10, 3.0, GAMMA_10B, cB && std::abs(gc-GAMMA_10B)<0.1); }
            else      { ct(f14, 1.0, GAMMA_14N, !cB && std::abs(gc-GAMMA_14N)<0.1); ct(f15, 0.5, GAMMA_15N, !cB && std::abs(gc-GAMMA_15N)<0.1); }
        };
        for (int iz=-nz; iz<=nz; ++iz) for(int i=-10;i<=10;++i) for(int j=-10;j<=10;++j) {
            double x0=i*A_HBN+j*0.5*A_HBN, y0=j*0.5*std::sqrt(3.0)*A_HBN, z0=iz*C_HBN;
            add(Vec3(x0,y0,z0),true); add(Vec3(x0,y0+d_bn,z0),false);
            if (!monolayer) { add(Vec3(x0,y0,z0+0.5*C_HBN),false); add(Vec3(x0,y0+d_bn,z0+0.5*C_HBN),true); }
        }
        return m2;
    };
    return {calc(true, GAMMA_11B, 0.34, true), calc(true, GAMMA_11B, 1.0, false), calc(true, GAMMA_10B, 1120.0/6272.0, true), calc(false, GAMMA_14N, 0.5, true)};
}

void run_spindiff_verif(const std::string& tag, const std::string& defect, const std::string& isot,
                        bool monolayer, double mS, double B0_T, double A0_perp, bool with_Q,
                        double R_bath, double Tmax_ms, double rate_scale = 1.0) {
    auto m2 = compute_m2(isot, monolayer);
    double d_bn = A_HBN / std::sqrt(3.0);
    bool is_cbon = (defect == "CBON");
    Vec3 origin = is_cbon ? Vec3(0,0,0) : Vec3(0, d_bn, 0);
    double omega_e = GAMMA_E * B0_T;
    double alpha_par = (std::abs(mS) > 1e-9 && omega_e > 1e-6) ? ((A0_perp * A0_perp)/(4.0*omega_e*omega_e)) : 0.0;
    double f11 = (isot == "nat") ? 0.801 : ((isot == "11B14N" || isot == "11B15N") ? 1.0 : 0.0);
    double f10 = 1.0 - f11, f14 = (isot == "nat") ? 0.9963 : ((isot == "11B14N" || isot == "10B14N") ? 1.0 : 0.0);

    int nxy = static_cast<int>(std::ceil(R_bath / (A_HBN * 0.85))) + 3;
    int nz = monolayer ? 0 : static_cast<int>(std::ceil(R_bath / C_HBN)) + 1;
    std::vector<Vec3> B_pos, N_pos;
    for (int iz=-nz; iz<=nz; ++iz) for(int i=-nxy;i<=nxy;++i) for(int j=-nxy;j<=nxy;++j) {
        double x0=i*A_HBN+j*0.5*A_HBN, y0=j*0.5*std::sqrt(3.0)*A_HBN, z0=iz*C_HBN;
        auto push = [&](Vec3 raw, bool is_B) {
            Vec3 p = raw - origin; double r = p.norm();
            if (r < 1e-4 || r > R_bath) return;
            if (is_cbon && !is_B && (p - Vec3(0, d_bn, 0)).norm() < 0.1) return;
            if (is_B) B_pos.push_back(p); else N_pos.push_back(p);
        };
        push(Vec3(x0,y0,z0),true); push(Vec3(x0,y0+d_bn,z0),false);
        if (!monolayer && std::abs(z0+0.5*C_HBN) <= R_bath+1e-6) { push(Vec3(x0,y0,z0+0.5*C_HBN),false); push(Vec3(x0,y0+d_bn,z0+0.5*C_HBN),true); }
    }
    int N_tau = 320; double dtau = Tmax_ms / N_tau;
    auto solve_sp = [&](const std::vector<Vec3>& pos, double prob, double Isp, double gam, double qr, double M2k) {
        std::vector<double> Ct(N_tau + 1, 0.0);
        if (prob <= 1e-9 || pos.empty()) return Ct;
        int ns = static_cast<int>(pos.size());
        double iz2 = Isp*(Isp+1.0)/3.0, qf = with_Q ? qr : 1.0, r_hop = 4.5;
        std::vector<double> wk(ns), hk(ns);
        for (int i=0;i<ns;++i) {
            double d0 = dip_zz(pos[i], GAMMA_13C, gam), ae = -dip_zz(pos[i], GAMMA_E, gam);
            wk[i] = 2.0*PI*(d0 + alpha_par*ae)*1e3; hk[i] = mS*ae*1e3;
        }
        double M2_zq = 2.0 * M2k * (2.0*PI)*(2.0*PI), sig = std::sqrt(std::max(M2_zq, 1e-9));
        double pref = (rate_scale<0 ? 1. : rate_scale * prob * (4.0/3.0) * Isp*(Isp+1.0)) * qf * std::sqrt(0.5*PI) / sig;
        std::vector<std::vector<std::pair<int, double>>> adj(ns);
        std::map<std::tuple<int,int,int>, std::vector<int>> grid;
        for (int i=0;i<ns;++i) grid[{(int)std::floor(pos[i].x/r_hop),(int)std::floor(pos[i].y/r_hop),(int)std::floor(pos[i].z/r_hop)}].push_back(i);
        for (const auto& kv : grid) {
            auto [gx,gy,gz] = kv.first;
            for(int dx=-1;dx<=1;++dx) for(int dy=-1;dy<=1;++dy) for(int dz=-1;dz<=1;++dz) {
                auto it = grid.find({gx+dx,gy+dy,gz+dz}); if (it == grid.end()) continue;
                for (int i : kv.second) for (int j : it->second) {
                    if (j <= i) continue; double r = (pos[j]-pos[i]).norm(); if (r > r_hop) continue;
                    double om = 2.0*PI*(-0.25*dip_zz(pos[j]-pos[i], gam, gam)*1e3);
                    double dw = 2.0*PI*(hk[i]-hk[j]), expo = (dw*dw)/(2.0*M2_zq); if (expo > 40.0) continue;
                    double W = pref * om * om * std::exp(-expo);
                    if (W > 1e-12) { adj[i].emplace_back(j, W); adj[j].emplace_back(i, W); }
                }
            }
        }
        std::vector<int> rp(ns+1, 0); std::vector<double> dL(ns, 0.0); double md = 0; int nnz = 0;
        for (int i=0;i<ns;++i) { rp[i]=nnz; for (auto& kv : adj[i]) dL[i]+=kv.second; md=std::max(md, dL[i]); nnz+=static_cast<int>(adj[i].size()); }
        rp[ns]=nnz; std::vector<int> ci(nnz); std::vector<double> vl(nnz);
        for (int i=0;i<ns;++i) { int p=rp[i]; for (auto& kv : adj[i]) { ci[p]=kv.first; vl[p]=kv.second; ++p; } }
        int nsub = std::max(1, static_cast<int>(std::ceil(md * dtau / 0.8))); double h = dtau / nsub;
        std::vector<double> u = wk, k1(ns), k2(ns), k3(ns), k4(ns), tmp(ns);
        auto app = [&](const std::vector<double>& in, std::vector<double>& out) {
            for (int i=0;i<ns;++i) { double s = -dL[i]*in[i]; for(int p=rp[i];p<rp[i+1];++p) s+=vl[p]*in[ci[p]]; out[i]=s; }
        };
        for (int ti=0; ti<=N_tau; ++ti) {
            double dot = 0; for(int i=0;i<ns;++i) dot += wk[i]*u[i];
            Ct[ti] = prob * iz2 * dot;
            if (ti < N_tau) for(int sb=0;sb<nsub;++sb) {
                app(u,k1); for(int i=0;i<ns;++i) tmp[i]=u[i]+0.5*h*k1[i];
                app(tmp,k2); for(int i=0;i<ns;++i) tmp[i]=u[i]+0.5*h*k2[i];
                app(tmp,k3); for(int i=0;i<ns;++i) tmp[i]=u[i]+h*k3[i];
                app(tmp,k4); for(int i=0;i<ns;++i) u[i]+=(h/6.0)*(k1[i]+2*k2[i]+2*k3[i]+k4[i]);
            }
        }
        return Ct;
    };
    auto C11 = solve_sp(B_pos, f11, 1.5, GAMMA_11B, 0.3400, with_Q?m2.M2_11B_Q:m2.M2_11B_noQ);
    auto C10 = solve_sp(B_pos, f10, 3.0, GAMMA_10B, 1120.0/6272.0, m2.M2_10B_Q);
    auto C14 = solve_sp(N_pos, f14, 1.0, GAMMA_14N, 0.5000, m2.M2_14N_Q);
    auto evc = [&](const std::vector<double>& C, int mT) {
        int hf = mT/2; double T = mT*dtau, sm = 0;
        for(int k=0;k<=mT;++k) { double u=k*dtau; sm += ((k==0||k==mT)?0.5:1.0)*C[k]*((k<=hf)?(T-3*u):-(T-u))*dtau; }
        return std::max(0.0, sm);
    };
    std::vector<double> Tg, ct, c11, c10, c14;
    for (int m=2; m<=N_tau; m+=4) {
        double a=evc(C11,m), b=evc(C10,m), c=evc(C14,m);
        Tg.push_back(m*dtau); c11.push_back(a); c10.push_back(b); c14.push_back(c); ct.push_back(a+b+c);
    }
    double t2 = -1.0; size_t idx = Tg.size()-1;
    for (size_t i=1;i<Tg.size();++i) if(ct[i-1]<=1.0 && ct[i]>=1.0) { t2 = Tg[i-1]+((1.0-ct[i-1])/(ct[i]-ct[i-1]))*(Tg[i]-Tg[i-1]); idx=i; break; }
    double tot = std::max(ct[idx], 1e-12);
    std::cout << std::fixed << std::setprecision(2)
              << "DIFF_VERIF " << tag << " T2_ms=" << t2
              << " share11B=" << std::setprecision(1) << (100.0*c11[idx]/tot)
              << "% share10B=" << (100.0*c10[idx]/tot) << "% share14N=" << (100.0*c14[idx]/tot) << "%" << std::endl;
}

// 5. 4-level gCCE-2 tilt ablation & B0 scaling verification
void run_tilt_verif(const std::string& tag, double B0_T, double th_deg, bool iso_A0, bool with_Q, double tmax_us) {
    std::vector<double> times = {0.0};
    for (int i = 1; i <= 16; ++i) times.push_back(25.0 * std::pow(tmax_us / 25.0, (double)(i - 1) / 15.0));
    double th = th_deg * PI / 180.0;
    Vec3 Bvec(B0_T * std::sin(th), 0.0, B0_T * std::cos(th));
    Mat3 A0 = iso_A0 ? diag3(313.82, 313.82, 313.82) : diag3(53.38, 53.07, 313.82);
    auto cqm = build_cq4(Bvec, A0);
    SpinOps op_half(0.5);
    std::map<int, SpinOps> ops;
    ops.emplace(2, SpinOps(0.5)); ops.emplace(3, SpinOps(1.0)); ops.emplace(4, SpinOps(1.5)); ops.emplace(7, SpinOps(3.0));
    auto bath = build_hbn_defect("CBON", 10.0, false, "nat", 5000, with_Q?3.004:0.0, with_Q?6.260:0.0, with_Q?0.230:0.0);
    int nb = static_cast<int>(bath.size());
    std::vector<std::vector<cplx>> L1(nb);
    #pragma omp parallel for schedule(dynamic, 4)
    for (int i = 0; i < nb; ++i) {
        const auto& si = bath[i]; std::vector<int> dims = {2, 2, si.dim}; CMat H(4 * si.dim);
        for(int r=0;r<4;++r) for(int c=0;c<4;++c) for(int k=0;k<si.dim;++k) H(r*si.dim+k, c*si.dim+k) += cqm.Hc(r,c);
        add_single_op(H, dims, 2, build_single_bath_H(si, Bvec, ops.at(si.dim)));
        add_two_spin_op(H, dims, 0, op_half, 2, ops.at(si.dim), si.A_e);
        add_two_spin_op(H, dims, 1, op_half, 2, ops.at(si.dim), si.D_0);
        L1[i] = cluster_gcce4(H, si.dim, cqm, times);
    }
    std::vector<std::pair<int, int>> pairs;
    for (int i = 0; i < nb; ++i) for (int j = i + 1; j < nb; ++j) {
        if ((bath[i].pos - bath[j].pos).norm() > 4.5) continue;
        bool inner = (bath[i].pos.norm() < 4.8 && bath[j].pos.norm() < 4.8);
        if (!inner && bath[i].species != bath[j].species) continue;
        if (bath[i].dim == 7 && bath[j].dim == 7) continue;
        pairs.emplace_back(i, j);
    }
    std::vector<cplx> logL(times.size(), 0.0);
    for (int i = 0; i < nb; ++i) for (size_t ti = 0; ti < times.size(); ++ti) logL[ti] += std::log(L1[i][ti]);
    #pragma omp parallel
    {
        std::vector<cplx> loc(times.size(), 0.0);
        #pragma omp for schedule(dynamic, 8)
        for (size_t pi = 0; pi < pairs.size(); ++pi) {
            int i = pairs[pi].first, j = pairs[pi].second;
            const auto& si = bath[i]; const auto& sj = bath[j];
            int db = si.dim * sj.dim; std::vector<int> dims = {2, 2, si.dim, sj.dim}; CMat H(4 * db);
            for(int r=0;r<4;++r) for(int c=0;c<4;++c) for(int k=0;k<db;++k) H(r*db+k, c*db+k) += cqm.Hc(r,c);
            add_single_op(H, dims, 2, build_single_bath_H(si, Bvec, ops.at(si.dim)));
            add_single_op(H, dims, 3, build_single_bath_H(sj, Bvec, ops.at(sj.dim)));
            add_two_spin_op(H, dims, 0, op_half, 2, ops.at(si.dim), si.A_e);
            add_two_spin_op(H, dims, 0, op_half, 3, ops.at(sj.dim), sj.A_e);
            add_two_spin_op(H, dims, 1, op_half, 2, ops.at(si.dim), si.D_0);
            add_two_spin_op(H, dims, 1, op_half, 3, ops.at(sj.dim), sj.D_0);
            add_two_spin_op(H, dims, 2, ops.at(si.dim), 3, ops.at(sj.dim), dipolar_tensor(sj.pos - si.pos, si.gamma, sj.gamma, +1.0));
            auto L12 = cluster_gcce4(H, db, cqm, times);
            for (size_t ti = 0; ti < times.size(); ++ti) loc[ti] += std::log(L12[ti] / (L1[i][ti] * L1[j][ti]));
        }
        #pragma omp critical
        { for (size_t ti = 0; ti < times.size(); ++ti) logL[ti] += loc[ti]; }
    }
    std::vector<double> labs(times.size());
    for (size_t ti = 0; ti < times.size(); ++ti) labs[ti] = std::abs(std::exp(logL[ti]));
    auto [t1e, t2f, nf] = fit_decay(times, labs);
    std::cout << std::fixed << std::setprecision(1)
              << "TILT_VERIF " << tag << " T2_1e_us=" << t1e << " L_end=" << std::setprecision(4) << labs.back() << std::endl;
}

void sample(int seed, int th_deg) {
    double B0_T=.0718,tmax_us=18000; bool iso_A0=false,with_Q=true;
    std::vector<double> times = {0.0};
    for (int i = 1; i <= 25; ++i) times.push_back(25.0 * std::pow(tmax_us / 25.0, (double)(i - 1) / 24.0));
    double th = th_deg * PI / 180.0;
    Vec3 Bvec(B0_T * std::sin(th), 0.0, B0_T * std::cos(th));
    Mat3 A0 = iso_A0 ? diag3(313.82, 313.82, 313.82) : diag3(53.38, 53.07, 313.82);
    auto cqm = build_cq4(Bvec, A0);
    SpinOps op_half(0.5);
    std::map<int, SpinOps> ops;
    ops.emplace(2, SpinOps(0.5)); ops.emplace(3, SpinOps(1.0)); ops.emplace(4, SpinOps(1.5)); ops.emplace(7, SpinOps(3.0));
    auto bath = build_hbn_defect("CBON", 12.0, false, "nat", seed, with_Q?3.004:0.0, with_Q?6.260:0.0, with_Q?0.230:0.0);
    int nb = static_cast<int>(bath.size());
    std::vector<std::vector<cplx>> L1(nb);
    #pragma omp parallel for schedule(dynamic, 4)
    for (int i = 0; i < nb; ++i) {
        const auto& si = bath[i]; std::vector<int> dims = {2, 2, si.dim}; CMat H(4 * si.dim);
        for(int r=0;r<4;++r) for(int c=0;c<4;++c) for(int k=0;k<si.dim;++k) H(r*si.dim+k, c*si.dim+k) += cqm.Hc(r,c);
        add_single_op(H, dims, 2, build_single_bath_H(si, Bvec, ops.at(si.dim)));
        add_two_spin_op(H, dims, 0, op_half, 2, ops.at(si.dim), si.A_e);
        add_two_spin_op(H, dims, 1, op_half, 2, ops.at(si.dim), si.D_0);
        L1[i] = cluster_gcce4(H, si.dim, cqm, times);
    }
    std::vector<std::pair<int, int>> pairs;
    for (int i = 0; i < nb; ++i) for (int j = i + 1; j < nb; ++j) {
        if ((bath[i].pos - bath[j].pos).norm() > 4.5) continue;
        bool inner = (bath[i].pos.norm() < 4.8 && bath[j].pos.norm() < 4.8);
        if (!inner && bath[i].species != bath[j].species) continue;
        if (bath[i].dim == 7 && bath[j].dim == 7) continue;
        pairs.emplace_back(i, j);
    }
    std::vector<std::vector<cplx>> logs(pairs.size(),std::vector<cplx>(times.size()));
    #pragma omp parallel for schedule(dynamic, 4)
    for (size_t pi = 0; pi < pairs.size(); ++pi) {
            int i = pairs[pi].first, j = pairs[pi].second;
            const auto& si = bath[i]; const auto& sj = bath[j];
            int db = si.dim * sj.dim; std::vector<int> dims = {2, 2, si.dim, sj.dim}; CMat H(4 * db);
            for(int r=0;r<4;++r) for(int c=0;c<4;++c) for(int k=0;k<db;++k) H(r*db+k, c*db+k) += cqm.Hc(r,c);
            add_single_op(H, dims, 2, build_single_bath_H(si, Bvec, ops.at(si.dim)));
            add_single_op(H, dims, 3, build_single_bath_H(sj, Bvec, ops.at(sj.dim)));
            add_two_spin_op(H, dims, 0, op_half, 2, ops.at(si.dim), si.A_e);
            add_two_spin_op(H, dims, 0, op_half, 3, ops.at(sj.dim), sj.A_e);
            add_two_spin_op(H, dims, 1, op_half, 2, ops.at(si.dim), si.D_0);
            add_two_spin_op(H, dims, 1, op_half, 3, ops.at(sj.dim), sj.D_0);
            add_two_spin_op(H, dims, 2, ops.at(si.dim), 3, ops.at(sj.dim), dipolar_tensor(sj.pos - si.pos, si.gamma, sj.gamma, +1.0));
            auto L12 = cluster_gcce4(H, db, cqm, times);
            for (size_t ti = 0; ti < times.size(); ++ti) logs[pi][ti] = std::log(L12[ti] / (L1[i][ti] * L1[j][ti]));
        }

    for(int R : {8,10,12}){
        std::vector<cplx> sum(times.size());
        for(int i=0;i<nb;i++) if (bath[i].pos.norm()<=R)
            for(size_t t=0;t<times.size();t++) sum[t]+=std::log(L1[i][t]);
        for(size_t k=0;k<pairs.size();k++) {
            auto [i,j]=pairs[k];
            if (bath[i].pos.norm()>R || bath[j].pos.norm()>R) continue;
            for(size_t t=0;t<times.size();t++)sum[t]+=logs[k][t];
        }
        std::cout<<seed<<" "<<th_deg<<" "<<R;
        for(auto z:sum)std::cout<<" "<<std::setprecision(11)<<std::abs(std::exp(z));
        std::cout<<std::endl;
    }
}

int main(int argc, char** argv) {
    if (argc>1 && std::string(argv[1])=="--ensemble"){
        for (int seed=5000;seed<5008;seed++) for(int theta:{2,5})sample(seed,theta);
        return 0;
    }
    if (argc>1 && std::string(argv[1])=="--rates"){
        for(auto defect:{"CBON","CBCN"})for(double rate:{-1.,.5,1.,2.})
            run_spindiff_verif(std::string(defect)+"_"+std::to_string(rate),defect,"nat",false,-.5,3.,defect[1]=='B' && defect[2]=='O'?53.2:-6.1,true,35.,25.,rate);
        return 0;
    }
    int nthr = 28;
    if (argc >= 2) nthr = std::max(1, std::min(28, std::atoi(argv[1])));
    std::string export_path = (argc >= 3) ? argv[2] : "gcce64_H.txt";
    omp_set_num_threads(nthr);

    run_unit_and_export(export_path);
    run_vb_bench("VB_Mono_nat_NOQ",   true,  "nat", false, 24.0, 5.5);
    run_vb_bench("VB_Mono_nat_WITHQ", true,  "nat", true,  24.0, 5.5);
    run_s0_verif("CBON0_nat_Q",       "CBON", "nat",    true,  2500.0, 24);
    run_s0_verif("CBON0_nat_NOQ",     "CBON", "nat",    false, 2000.0, 24);
    run_s0_verif("CBCN0_nat_Q",       "CBCN", "nat",    true,  1500.0, 24);
    run_s0_verif("CBON0_10B14N_Q",    "CBON", "10B14N", true,  10000.0, 24);

    // Parallelized 3D lattice conserved-magnetization spin-diffusion suite
    struct DJ { std::string t, d, iso; bool m; double mS, B, Ap; bool Q; double R, Tm, sc; };
    std::vector<DJ> djobs = {
        {"CBON0_S0_nat_Q",           "CBON", "nat",    false,  0.0, 3.0,    0.0, true,  18.0,   6.0, 1.0},
        {"CBCN0_S0_nat_Q",           "CBCN", "nat",    false,  0.0, 3.0,    0.0, true,  18.0,   3.0, 1.0},
        {"CBON0_S0_10B14N_Q",        "CBON", "10B14N", false,  0.0, 3.0,    0.0, true,  18.0,  10.0, 1.0},
        {"CBON_mS05_nat_3T_Q",       "CBON", "nat",    false, -0.5, 3.0,   53.2, true,  35.0,  25.0, 1.0},
        {"CBON_mS05_nat_3T_NOQ",     "CBON", "nat",    false, -0.5, 3.0,   53.2, false, 35.0,  18.0, 1.0},
        {"CBON_mS05_nat_3T_W05",     "CBON", "nat",    false, -0.5, 3.0,   53.2, true,  35.0,  25.0, 0.5},
        {"CBON_mS05_nat_3T_W20",     "CBON", "nat",    false, -0.5, 3.0,   53.2, true,  35.0,  25.0, 2.0},
        {"CBON_mS05_nat_71mT_Q",     "CBON", "nat",    false, -0.5, 0.0718,53.2, true,  35.0,  30.0, 1.0},
        {"CBCN_mS05_nat_3T_Q",       "CBCN", "nat",    false, -0.5, 3.0,   -6.1, true,  35.0,  25.0, 1.0},
        {"CBON_mS05_10B14N_3T_Q",    "CBON", "10B14N", false, -0.5, 3.0,   53.2, true,  35.0, 120.0, 1.0},
        {"CBON_mS05_nat_MONO_3T_Q",  "CBON", "nat",    true,  -0.5, 3.0,   53.2, true,  50.0,  40.0, 1.0},
        {"CBON_mS05_10B_MONO_3T_Q",  "CBON", "10B14N", true,  -0.5, 3.0,   53.2, true,  50.0, 200.0, 1.0},
        {"CBON_mS10_nat_3T_Q",       "CBON", "nat",    false, -1.0, 3.0,   53.2, true,  35.0,  35.0, 1.0},
    };
    #pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < djobs.size(); ++i) {
        const auto& j = djobs[i];
        run_spindiff_verif(j.t, j.d, j.iso, j.m, j.mS, j.B, j.Ap, j.Q, j.R, j.Tm, j.sc);
    }

    // 4-level gCCE-2 tilt ablation & high-field suppression verification
    run_tilt_verif("CBON_71mT_th0_FULL",     0.0718, 0.0,  false, true,  15000.0);
    run_tilt_verif("CBON_71mT_th5_FULL",     0.0718, 5.0,  false, true,  15000.0);
    run_tilt_verif("CBON_71mT_th5_ISO_A0",   0.0718, 5.0,  true,  true,  15000.0);
    run_tilt_verif("CBON_71mT_th5_NOQ",      0.0718, 5.0,  false, false, 15000.0);
    run_tilt_verif("CBON_71mT_th45_FULL",    0.0718, 45.0, false, true,  15000.0);
    run_tilt_verif("CBON_71mT_th90_FULL",    0.0718, 90.0, false, true,  15000.0);
    run_tilt_verif("CBON_3T_th5_FULL",       3.0,    5.0,  false, true,  25000.0);
    return 0;
}
