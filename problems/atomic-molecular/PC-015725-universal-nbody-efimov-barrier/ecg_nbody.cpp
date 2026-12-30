#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>

static constexpr double PI = 3.1415926535897932384626433832795;
static constexpr double HBAR2_M_HE = 12.11928;
static constexpr double BOHR_TO_ANG = 0.529177210903;
static constexpr double HARTREE_TO_K = 315775.02480407;

enum PotType {
    POT_LM2M2, POT_TTY, POT_HFDB, POT_HFDHE2,
    POT_LJ12, POT_LJ10, POT_LJ8, POT_LJ7,
    POT_SOFT6, POT_EXP6, POT_SOFTREP
};

struct Potential {
    PotType type = POT_LJ12;
    double param = 0.9197277;
    double param2 = 0.0;
    double vcap = 5000.0;
    double rvdw0_A = 2.68848, Evdw0_K = 1.6767, scale_r = 1.0, scale_E = 1.0;
    double tty_C[13] = {0};

    void init(const std::string &name, double p1, double p2 = 0.0, double vcap_in = 5000.0) {
        param = p1; param2 = p2; vcap = vcap_in;
        tty_C[3] = 1.461; tty_C[4] = 14.11; tty_C[5] = 183.5;
        for (int n = 6; n <= 12; ++n) {
            double r = tty_C[n-1] / tty_C[n-2];
            tty_C[n] = r * r * r * tty_C[n-3];
        }
        auto set_he = [&](double c6_KA6) {
            rvdw0_A = 0.5 * std::pow(c6_KA6 / HBAR2_M_HE, 0.25);
            Evdw0_K = HBAR2_M_HE / (rvdw0_A * rvdw0_A);
            scale_r = rvdw0_A * std::pow(param, 0.25);
            scale_E = Evdw0_K / std::sqrt(param);
        };
        if (name == "LM2M2") { type = POT_LM2M2; set_he(10.97 * 1.34687065 * std::pow(2.9695, 6)); }
        else if (name == "TTY") { type = POT_TTY; set_he(HARTREE_TO_K * 1.461 * std::pow(BOHR_TO_ANG, 6)); }
        else if (name == "HFD-B") { type = POT_HFDB; set_he(10.948 * 1.36745214 * std::pow(2.963, 6)); }
        else if (name == "HFD-HE2") { type = POT_HFDHE2; set_he(10.8 * 1.3732412 * std::pow(2.9673, 6)); }
        else if (name == "LJ12") type = POT_LJ12;
        else if (name == "LJ10") type = POT_LJ10;
        else if (name == "LJ8") type = POT_LJ8;
        else if (name == "LJ7") type = POT_LJ7;
        else if (name == "Soft6") type = POT_SOFT6;
        else if (name == "Exp6") type = POT_EXP6;
        else if (name == "SoftRep") type = POT_SOFTREP;
        else { std::cerr << "Unknown pot: " << name << "\n"; std::exit(1); }
    }

    static double V_aziz(double rA, double eps, double rm, double A, double alpha, double beta,
                         double C6, double C8, double C10, double D,
                         double Aa = 0.0, double z1 = 0.0, double z2 = 0.0) {
        double x = rA / rm;
        if (x < 0.15) return 1e9;
        double ea = -alpha * x + beta * x * x;
        double vrep = (ea > -700.0) ? A * std::exp(ea) : 0.0;
        double F = 1.0;
        if (x < D) { double d = D / x - 1.0; F = (d*d < 700.0) ? std::exp(-d*d) : 0.0; }
        double ix2 = 1.0 / (x * x), ix6 = ix2 * ix2 * ix2;
        double vdisp = -(C6 + C8 * ix2 + C10 * ix2 * ix2) * ix6 * F;
        double va = 0.0;
        if (Aa != 0.0 && x >= z1 && x <= z2)
            va = Aa * (std::sin(2.0 * PI * (x - z1) / (z2 - z1) - 0.5 * PI) + 1.0);
        return eps * (vrep + vdisp + va);
    }

    double V_tty_K(double rA) const {
        double x = rA / BOHR_TO_ANG;
        if (x < 0.8) return 1e9;
        double beta = 1.3443, D = 7.449, p = 7.0 / (2.0 * beta) - 1.0;
        double vex = D * std::pow(x, p) * std::exp(-2.0 * beta * x);
        double bx = (2.0 * beta - p / x) * x;
        double eb = (bx < 700.0) ? std::exp(-bx) : 0.0;
        double vdisp = 0.0, s = 1.0, term = 1.0; int kcur = 0;
        double ix2 = 1.0 / (x * x), ix2n = ix2 * ix2;
        for (int n = 3; n <= 12; ++n) {
            ix2n *= ix2;
            while (kcur < 2 * n) { ++kcur; term *= bx / kcur; s += term; }
            vdisp -= tty_C[n] * (1.0 - eb * s) * ix2n;
        }
        return HARTREE_TO_K * (vex + vdisp);
    }

    double operator()(double r) const {
        double val = 0.0;
        switch (type) {
            case POT_LM2M2:
                val = param * V_aziz(r * scale_r, 10.97, 2.9695, 189635.353, 10.70203539,
                                     -1.90740649, 1.34687065, 0.41308398, 0.17060159, 1.4088,
                                     0.0026, 1.003535949, 1.454790369) / scale_E;
                break;
            case POT_TTY:
                val = param * V_tty_K(r * scale_r) / scale_E;
                break;
            case POT_HFDB:
                val = param * V_aziz(r * scale_r, 10.948, 2.963, 184431.01, 10.43329537,
                                     -2.27965105, 1.36745214, 0.42123807, 0.17473318, 1.4826) / scale_E;
                break;
            case POT_HFDHE2:
                val = param * V_aziz(r * scale_r, 10.8, 2.9673, 544850.4, 13.353384,
                                     0.0, 1.3732412, 0.4253785, 0.178100, 1.241314) / scale_E;
                break;
            case POT_LJ12: {
                if (r < 0.25) return vcap;
                double r2 = r*r, ir6 = 1.0/(r2*r2*r2), s6 = std::pow(param, 6);
                val = 16.0 * (s6 * ir6 * ir6 - ir6);
                break;
            }
            case POT_LJ10: {
                if (r < 0.20) return vcap;
                double r2 = r*r, ir6 = 1.0/(r2*r2*r2), s4 = std::pow(param, 4);
                val = 16.0 * (s4 * ir6 / (r2*r2) - ir6);
                break;
            }
            case POT_LJ8: {
                if (r < 0.15) return vcap;
                double r2 = r*r, ir6 = 1.0/(r2*r2*r2);
                val = 16.0 * (param*param * ir6 / r2 - ir6);
                break;
            }
            case POT_LJ7: {
                if (r < 0.10) return vcap;
                double r2 = r*r, ir6 = 1.0/(r2*r2*r2);
                val = 16.0 * (param * ir6 / r - ir6);
                break;
            }
            case POT_SOFT6: {
                double r2 = r*r, s2 = param*param;
                val = -16.0 / (r2*r2*r2 + s2*s2*s2);
                break;
            }
            case POT_EXP6: {
                if (r < 0.05 * param) return 0.0;
                double sr = param / r, sr2 = sr*sr, q = sr2*sr2*sr2;
                val = (q > 700.0) ? 0.0 : -(16.0 / std::pow(r, 6)) * std::exp(-q);
                break;
            }
            case POT_SOFTREP: {
                double r2 = r*r, s2 = param*param;
                val = param2 * std::exp(-r2 / 0.36) - 16.0 / (r2*r2*r2 + s2*s2*s2);
                break;
            }
        }
        return (val > vcap) ? vcap : val;
    }
};

// Gauss-Legendre nodes/weights on [-1, 1]
static void gauss_legendre(int n, std::vector<double> &x, std::vector<double> &w) {
    x.resize(n); w.resize(n);
    int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(PI * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 20; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2; p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            double z1 = z;
            z = z1 - p1 / pp;
            if (std::fabs(z - z1) < 1e-15) break;
        }
        x[i] = -z; x[n - 1 - i] = z;
        w[i] = w[n - 1 - i] = 2.0 / ((1.0 - z * z) * pp * pp);
    }
}

// Pre-tabulated exact 1D Gaussian pair integral I_V(q) = sqrt(2/pi) int_0^inf u^2 exp(-u^2/2) V(u*sqrt(q)) du
struct PotIntegralTable {
    static constexpr int M = 2400;
    double lq_min = -10.0, lq_max = 22.0, dlq = 0.0, inv_dlq = 0.0;
    std::vector<double> val, d2; // natural cubic spline

    void build(const Potential &V) {
        dlq = (lq_max - lq_min) / (M - 1);
        inv_dlq = 1.0 / dlq;
        val.resize(M);
        std::vector<double> gx, gw;
        gauss_legendre(48, gx, gw);
        // Piecewise intervals in r: [0, 0.5], [0.5, 0.85], [0.85, 1.3], [1.3, 2.2], [2.2, 4.0], [4.0, 8.0], [8.0, 20.0], [20.0, 80.0], [80.0, 400.0]
        double r_breaks[] = {0.0, 0.35, 0.65, 0.85, 1.05, 1.4, 2.0, 3.2, 5.5, 10.0, 22.0, 60.0, 200.0, 800.0};
        int nseg = 13;
        double pre = std::sqrt(2.0 / PI);
        for (int k = 0; k < M; ++k) {
            double q = std::exp(lq_min + k * dlq);
            double inv_q = 1.0 / q;
            double inv_q32 = inv_q * std::sqrt(inv_q);
            double sum = 0.0;
            double r_hi_eff = 10.0 * std::sqrt(q);
            for (int s = 0; s < nseg; ++s) {
                double a = r_breaks[s], b = std::min(r_breaks[s + 1], r_hi_eff);
                if (b <= a) continue;
                double mid = 0.5 * (a + b), half = 0.5 * (b - a);
                for (int gi = 0; gi < 48; ++gi) {
                    double r = mid + half * gx[gi];
                    double arg = 0.5 * r * r * inv_q;
                    if (arg > 60.0) continue;
                    sum += half * gw[gi] * r * r * std::exp(-arg) * V(r);
                }
            }
            val[k] = pre * inv_q32 * sum;
        }
        // Build natural cubic spline second derivatives
        d2.assign(M, 0.0);
        std::vector<double> u(M, 0.0);
        for (int i = 1; i < M - 1; ++i) {
            double p = 0.5 * d2[i - 1] + 2.0;
            d2[i] = -0.5 / p;
            u[i] = (val[i + 1] - 2.0 * val[i] + val[i - 1]) / (dlq * dlq);
            u[i] = (6.0 * u[i] / 2.0 - 0.5 * u[i - 1]) / p;
        }
        for (int i = M - 2; i >= 0; --i) d2[i] = d2[i] * d2[i + 1] + u[i];
    }

    inline double eval(double q) const {
        double lq = std::log(q);
        if (lq <= lq_min) return val[0];
        if (lq >= lq_max - dlq) {
            // Asymptotic scaling ~ q^{-3/2} for short-range integral
            double qm = std::exp(lq_max - dlq);
            return val[M - 2] * std::pow(qm / q, 1.5);
        }
        double t = (lq - lq_min) * inv_dlq;
        int i = static_cast<int>(t);
        double b = t - i, a = 1.0 - b;
        return a * val[i] + b * val[i + 1] + ((a*a*a - a) * d2[i] + (b*b*b - b) * d2[i + 1]) * (dlq * dlq / 6.0);
    }
};

// Small n x n symmetric matrix helpers (n <= 4, i.e., N <= 5)
static constexpr int MAX_n = 4;

struct Mat {
    double a[MAX_n][MAX_n];
    Mat() { std::memset(a, 0, sizeof(a)); }
};

// Cholesky M = L L^T; returns false if not SPD; computes det(M) and M^{-1}
static inline bool chol_inv(int n, const Mat &M, double &det, Mat &Minv) {
    double L[MAX_n][MAX_n] = {{0}};
    det = 1.0;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= i; ++j) {
            double s = M.a[i][j];
            for (int k = 0; k < j; ++k) s -= L[i][k] * L[j][k];
            if (i == j) {
                if (s <= 1e-18) return false;
                L[i][i] = std::sqrt(s);
                det *= s;
            } else {
                L[i][j] = s / L[j][j];
            }
        }
    }
    // Invert L -> Linv
    double Li[MAX_n][MAX_n] = {{0}};
    for (int i = 0; i < n; ++i) {
        Li[i][i] = 1.0 / L[i][i];
        for (int j = 0; j < i; ++j) {
            double s = 0.0;
            for (int k = j; k < i; ++k) s -= L[i][k] * Li[k][j];
            Li[i][j] = s * Li[i][i];
        }
    }
    // Minv = Li^T * Li
    for (int i = 0; i < n; ++i) {
        for (int j = i; j < n; ++j) {
            double s = 0.0;
            for (int k = j; k < n; ++k) s += Li[k][i] * Li[k][j];
            Minv.a[i][j] = Minv.a[j][i] = s;
        }
    }
    return true;
}

// Jacobi symmetric eigenvalues for small n <= 4
static void sym_eigs_small(int n, Mat A, double evals[MAX_n]) {
    for (int it = 0; it < 40; ++it) {
        int p = 0, q = 1;
        double mx = 0.0;
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j)
                if (std::fabs(A.a[i][j]) > mx) { mx = std::fabs(A.a[i][j]); p = i; q = j; }
        if (mx < 1e-14) break;
        double diff = A.a[q][q] - A.a[p][p];
        double t = (std::fabs(diff) < 1e-30) ? 1.0 : (A.a[p][q] / (0.5 * diff + std::copysign(std::sqrt(0.25*diff*diff + A.a[p][q]*A.a[p][q]), diff)));
        double c = 1.0 / std::sqrt(1.0 + t * t), s = t * c;
        double app = A.a[p][p], aqq = A.a[q][q], apq = A.a[p][q];
        A.a[p][p] = c*c*app - 2*s*c*apq + s*s*aqq;
        A.a[q][q] = s*s*app + 2*s*c*apq + c*c*aqq;
        A.a[p][q] = A.a[q][p] = 0.0;
        for (int k = 0; k < n; ++k) {
            if (k == p || k == q) continue;
            double akp = A.a[k][p], akq = A.a[k][q];
            A.a[k][p] = A.a[p][k] = c * akp - s * akq;
            A.a[k][q] = A.a[q][k] = s * akp + c * akq;
        }
    }
    for (int i = 0; i < n; ++i) evals[i] = A.a[i][i];
}

// Symmetric dense Jacobi eigensolver for generalized problem H c = E S c (via Cholesky of S)
static bool solve_gen_eig(int m, const std::vector<double> &H, const std::vector<double> &S,
                          std::vector<double> &evals, std::vector<double> &evecs, double reg = 1e-11) {
    // Cholesky S = L L^T
    std::vector<double> L(m * m, 0.0);
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j <= i; ++j) {
            double s = S[i * m + j];
            for (int k = 0; k < j; ++k) s -= L[i * m + k] * L[j * m + k];
            if (i == j) {
                if (s <= reg) return false;
                L[i * m + i] = std::sqrt(s);
            } else {
                L[i * m + j] = s / L[j * m + j];
            }
        }
    }
    // Invert L -> Li (lower triangular)
    std::vector<double> Li(m * m, 0.0);
    for (int i = 0; i < m; ++i) {
        Li[i * m + i] = 1.0 / L[i * m + i];
        for (int j = 0; j < i; ++j) {
            double s = 0.0;
            for (int k = j; k < i; ++k) s -= L[i * m + k] * Li[k * m + j];
            Li[i * m + j] = s * Li[i * m + i];
        }
    }
    // B = Li * H * Li^T
    std::vector<double> T(m * m, 0.0), B(m * m, 0.0);
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < m; ++j) {
            double s = 0.0;
            for (int k = 0; k <= i; ++k) s += Li[i * m + k] * H[k * m + j];
            T[i * m + j] = s;
        }
    for (int i = 0; i < m; ++i)
        for (int j = i; j < m; ++j) {
            double s = 0.0;
            for (int k = 0; k <= j; ++k) s += T[i * m + k] * Li[j * m + k];
            B[i * m + j] = B[j * m + i] = s;
        }
    // Classical cyclic Jacobi on B (m <= 300 -> super fast!)
    std::vector<double> V(m * m, 0.0);
    for (int i = 0; i < m; ++i) V[i * m + i] = 1.0;
    for (int sweep = 0; sweep < 60; ++sweep) {
        double off = 0.0;
        for (int p = 0; p < m; ++p)
            for (int q = p + 1; q < m; ++q)
                off += B[p * m + q] * B[p * m + q];
        if (off < 1e-26) break;
        double thresh = (sweep < 3) ? (0.2 * std::sqrt(off) / (m * m)) : 0.0;
        for (int p = 0; p < m; ++p) {
            for (int q = p + 1; q < m; ++q) {
                double apq = B[p * m + q];
                if (std::fabs(apq) <= thresh) continue;
                if (std::fabs(apq) < 1e-16 * (std::fabs(B[p*m+p]) + std::fabs(B[q*m+q]) + 1e-30)) {
                    B[p*m+q] = B[q*m+p] = 0.0; continue;
                }
                double diff = B[q*m+q] - B[p*m+p];
                double tau = diff / (2.0 * apq);
                double t = (tau >= 0.0) ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                                        : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
                double c = 1.0 / std::sqrt(1.0 + t * t), s = t * c;
                double h = t * apq;
                B[p*m+p] -= h; B[q*m+q] += h;
                B[p*m+q] = B[q*m+p] = 0.0;
                for (int k = 0; k < p; ++k) {
                    double bkp = B[k*m+p], bkq = B[k*m+q];
                    B[k*m+p] = B[p*m+k] = c * bkp - s * bkq;
                    B[k*m+q] = B[q*m+k] = s * bkp + c * bkq;
                }
                for (int k = p + 1; k < q; ++k) {
                    double bpk = B[p*m+k], bkq = B[k*m+q];
                    B[p*m+k] = B[k*m+p] = c * bpk - s * bkq;
                    B[k*m+q] = B[q*m+k] = s * bpk + c * bkq;
                }
                for (int k = q + 1; k < m; ++k) {
                    double bpk = B[p*m+k], bqk = B[q*m+k];
                    B[p*m+k] = B[k*m+p] = c * bpk - s * bqk;
                    B[q*m+k] = B[k*m+q] = s * bpk + c * bqk;
                }
                for (int k = 0; k < m; ++k) {
                    double vkp = V[k*m+p], vkq = V[k*m+q];
                    V[k*m+p] = c * vkp - s * vkq;
                    V[k*m+q] = s * vkp + c * vkq;
                }
            }
        }
    }
    // Sort eigenvalues ascending
    std::vector<int> idx(m);
    std::iota(idx.begin(), idx.end(), 0);
    std::sort(idx.begin(), idx.end(), [&](int a, int b){ return B[a*m+a] < B[b*m+b]; });
    evals.resize(m);
    evecs.assign(m * m, 0.0);
    for (int col = 0; col < m; ++col) {
        int c0 = idx[col];
        evals[col] = B[c0 * m + c0];
        // Back-transform c = Li^T * v
        for (int i = 0; i < m; ++i) {
            double s = 0.0;
            for (int k = i; k < m; ++k) s += Li[k * m + i] * V[k * m + c0];
            evecs[col * m + i] = s; // row col stores eigenvector col!
        }
    }
    return true;
}

// Fast rank-1 lowest-eigenvalue preview using current eigenbasis (O(m^2) per candidate!)
// Given orthonormalized current eigenpairs (evals[k], c_k) where c_k^T S c_l = delta_kl, c_k^T H c_l = E_k delta_kl,
// adding new basis vector with overlaps s_vec (len m), self-overlap s_nn, H_vec (len m), h_nn:
// In orthonormal basis {c_0,...,c_{m-1}, e_new}:
//   alpha_k = c_k^T s_vec, beta_k = c_k^T H_vec
//   norm2 = s_nn - sum alpha_k^2
//   new orthogonal vector u = (e_new - sum alpha_k c_k) / sqrt(norm2)
//   diagonal entry d_new = (h_nn - 2 sum alpha_k beta_k + sum alpha_k^2 E_k) / norm2
//   off-diag coupling z_k = (beta_k - alpha_k E_k) / sqrt(norm2)
// Secular equation for new eigenvalue E < E_0 (or between E_0 and E_1):
//   f(E) = d_new - E - sum_k z_k^2 / (E_k - E) = 0!
static double secular_eig(int m, const std::vector<double> &E, const std::vector<double> &z,
                          double d_new, int target_state) {
    auto f = [&](double lam) {
        double s = d_new - lam;
        for (int k = 0; k < m; ++k) s -= (z[k] * z[k]) / (E[k] - lam);
        return s;
    };
    if (target_state == 0) {
        double hi = E[0] - 1e-12;
        if (f(hi) >= 0.0) return E[0]; // zero coupling
        double lo = std::min(E[0], d_new) - 1.0;
        while (f(lo) < 0.0 && lo > -1e6) lo -= std::max(1.0, std::fabs(lo));
        for (int it = 0; it < 45; ++it) {
            double mid = 0.5 * (lo + hi);
            if (f(mid) > 0.0) lo = mid; else hi = mid;
        }
        return 0.5 * (lo + hi);
    } else {
        // target_state = 1 (between E[0] and E[1])
        if (m < 2) return E[0];
        double lo = E[0] + 1e-11 * (E[1] - E[0] + 1e-6);
        double hi = E[1] - 1e-11 * (E[1] - E[0] + 1e-6);
        if (lo >= hi) return E[1];
        double flo = f(lo), fhi = f(hi);
        if (flo <= 0.0 && fhi >= 0.0) {
            for (int it = 0; it < 45; ++it) {
                double mid = 0.5 * (lo + hi);
                if (f(mid) < 0.0) lo = mid; else hi = mid;
            }
            return 0.5 * (lo + hi);
        }
        return E[1];
    }
}

// Modified Bessel function I_1(x) * exp(-|x|) * 2 / x  (completely overflow-free for all x >= 0!)
static double scaled_2I1_over_x(double x) {
    x = std::fabs(x);
    if (x < 1e-6) return 1.0 - x + 0.625 * x * x; // wait: 2 I1(x)/x = 1 + x^2/8 + ... times exp(-x)
    // Better: compute 2*I1(x)/x * exp(-x) directly via series for x <= 12 and asymptotic for x > 12!
    if (x <= 15.0) {
        // I1(x) = (x/2) sum_{k=0}^inf (x^2/4)^k / (k! (k+1)!)
        double term = 1.0, sum = 1.0;
        double x2_4 = 0.25 * x * x;
        for (int k = 1; k <= 40; ++k) {
            term *= x2_4 / (k * (k + 1));
            sum += term;
            if (term < 1e-16 * sum) break;
        }
        return sum * std::exp(-x);
    } else {
        // Asymptotic expansion of exp(-x) * I1(x) ~ (1/sqrt(2*pi*x)) * (1 - 3/(8x) - 15/(128 x^2) - 105/(1024 x^3) - ...)
        double inv = 1.0 / x;
        double poly = 1.0 - 0.375 * inv - 0.1171875 * inv * inv
                    - 0.1025390625 * inv * inv * inv
                    - 0.144195556640625 * inv * inv * inv * inv
                    - 0.2775764465332031 * inv * inv * inv * inv * inv;
        return (2.0 / x) * (poly / std::sqrt(2.0 * PI * x));
    }
}

// g(a, b) = (8/pi) int_0^1 sqrt(u(1-u)) exp(-a u - b(1-u)) du
//         = exp(-min(a,b)) * scaled_2I1_over_x(|a-b|/2)
static inline double beta32_laplace(double a, double b) {
    double mn = std::min(a, b);
    double d = 0.5 * std::fabs(a - b);
    return std::exp(-mn) * scaled_2I1_over_x(d);
}

int main(int argc, char **argv) {
    if (argc < 5) {
        std::cerr << "Usage: ecg_nbody <pot_name> <param1> <N> <nbasis> [n_states] [out_prefix] [param2] [vcap]\n";
        return 1;
    }
    std::string pot_name = argv[1];
    double param1 = std::stod(argv[2]);
    int N = std::stoi(argv[3]);
    int nbasis_target = std::stoi(argv[4]);
    int n_states_opt = (argc > 5) ? std::stoi(argv[5]) : 1; // 1 = ground only, 2 = ground + 1st excited
    std::string out_prefix = (argc > 6) ? argv[6] : "";
    double param2 = (argc > 7) ? std::stod(argv[7]) : 0.0;
    double vcap = (argc > 8) ? std::stod(argv[8]) : 5000.0;

    int n = N - 1;
    int npairs = N * (N - 1) / 2;

    Potential pot;
    pot.init(pot_name, param1, param2, vcap);
    PotIntegralTable Vtab;
    Vtab.build(pot);

    // Build Jacobi matrix J (n x N): x_k = sqrt(2k/(k+1)) (r_{k+1} - (1/k) sum_{j<=k} r_j)
    std::vector<std::vector<double>> J(n, std::vector<double>(N, 0.0));
    for (int k = 1; k <= n; ++k) {
        double c = std::sqrt(2.0 * k / (k + 1.0));
        for (int j = 0; j < k; ++j) J[k - 1][j] = -c / k;
        J[k - 1][k] = c;
    }
    // Pair vectors w_{ij} = 0.5 * J * (e_i - e_j)
    std::vector<std::vector<double>> Wpair;
    for (int i = 0; i < N; ++i)
        for (int j = i + 1; j < N; ++j) {
            std::vector<double> w(n, 0.0);
            for (int a = 0; a < n; ++a) w[a] = 0.5 * (J[a][i] - J[a][j]);
            Wpair.push_back(w);
        }
    // All N! permutation orthogonal matrices U_P = 0.5 * J * P * J^T
    std::vector<int> perm(N);
    std::iota(perm.begin(), perm.end(), 0);
    std::vector<Mat> Uperms;
    do {
        Mat U;
        for (int a = 0; a < n; ++a)
            for (int b = 0; b < n; ++b) {
                double s = 0.0;
                for (int i = 0; i < N; ++i) s += J[a][i] * J[b][perm[i]];
                U.a[a][b] = 0.5 * s;
            }
        Uperms.push_back(U);
    } while (std::next_permutation(perm.begin(), perm.end()));
    int nperm = (int)Uperms.size();

    auto conj_perm = [&](const Mat &A, const Mat &U) -> Mat {
        // Return U^T * A * U
        Mat T, R;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                double s = 0.0;
                for (int k = 0; k < n; ++k) s += A.a[i][k] * U.a[k][j];
                T.a[i][j] = s;
            }
        for (int i = 0; i < n; ++i)
            for (int j = i; j < n; ++j) {
                double s = 0.0;
                for (int k = 0; k < n; ++k) s += U.a[k][i] * T.a[k][j];
                R.a[i][j] = R.a[j][i] = s;
            }
        return R;
    };

    double pre_2pi = std::pow(2.0 * PI, 1.5 * n);

    // Symmetrized matrix element <A | (1, H) | B_sym>
    auto mat_elem = [&](const Mat &A, const std::vector<Mat> &B_perms, double &s_out, double &h_out) {
        double ss = 0.0, hh = 0.0;
        for (int p = 0; p < nperm; ++p) {
            const Mat &Bp = B_perms[p];
            Mat M;
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j) M.a[i][j] = A.a[i][j] + Bp.a[i][j];
            double det; Mat Mi;
            if (!chol_inv(n, M, det, Mi)) continue;
            double s = pre_2pi / (det * std::sqrt(det));
            // Kinetic: 3 * Tr(A * Mi * Bp) * s
            // Compute AMi = A * Mi
            double tr = 0.0;
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j) {
                    double am = 0.0;
                    for (int k = 0; k < n; ++k) am += A.a[i][k] * Mi.a[k][j];
                    tr += am * Bp.a[j][i];
                }
            double t = 3.0 * tr;
            double v = 0.0;
            for (int pr = 0; pr < npairs; ++pr) {
                const auto &w = Wpair[pr];
                double q = 0.0;
                for (int i = 0; i < n; ++i)
                    for (int j = 0; j < n; ++j) q += w[i] * Mi.a[i][j] * w[j];
                v += Vtab.eval(q);
            }
            ss += s;
            hh += (t + v) * s;
        }
        s_out = ss;
        h_out = hh;
    };

    // Random candidate generator (mix of compact droplet, pair-correlated, and (N-1)+1 halo channels!)
    std::mt19937_64 rng(20261230ULL + 97 * N);
    std::uniform_real_distribution<double> ud(0.0, 1.0);

    auto gen_cand = [&](int mode) -> Mat {
        Mat A;
        if (mode == 0) {
            // Pairwise widths: compact + intermediate
            double bmin = 0.35, bmax = 18.0;
            for (int pr = 0; pr < npairs; ++pr) {
                double b = bmin * std::pow(bmax / bmin, ud(rng));
                double alp = 1.0 / (b * b);
                for (int i = 0; i < n; ++i)
                    for (int j = 0; j < n; ++j) A.a[i][j] += alp * Wpair[pr][i] * Wpair[pr][j];
            }
        } else if (mode == 1) {
            // (N-1)+1 halo channel: tight (N-1) subcluster + wide last Jacobi coord x_{n-1}
            double bcore_min = 0.4, bcore_max = 12.0;
            for (int pr = 0; pr < npairs; ++pr) {
                // pairs inside first N-1 particles have Wpair[pr][n-1] == 0
                if (std::fabs(Wpair[pr][n - 1]) < 1e-12) {
                    double b = bcore_min * std::pow(bcore_max / bcore_min, ud(rng));
                    double alp = 1.0 / (b * b);
                    for (int i = 0; i < n - 1; ++i)
                        for (int j = 0; j < n - 1; ++j) A.a[i][j] += alp * Wpair[pr][i] * Wpair[pr][j];
                }
            }
            double bhalo = 1.5 * std::pow(100.0 / 1.5, ud(rng));
            A.a[n - 1][n - 1] += 1.0 / (bhalo * bhalo);
            // Small random coupling to outer atom
            if (ud(rng) < 0.4) {
                int pr = npairs - 1 - (int)(ud(rng) * (N - 1));
                double b = 1.5 * std::pow(30.0 / 1.5, ud(rng));
                double alp = 1.0 / (b * b);
                for (int i = 0; i < n; ++i)
                    for (int j = 0; j < n; ++j) A.a[i][j] += alp * Wpair[pr][i] * Wpair[pr][j];
            }
        } else {
            // Broad global hyperradius + 1 tight pair (captures short-range correlation hole & cusp!)
            double bglob = 1.0 * std::pow(25.0, ud(rng));
            double ag = 1.0 / (bglob * bglob);
            for (int i = 0; i < n; ++i) A.a[i][i] = ag;
            int nt = 1 + (int)(ud(rng) * std::min(3, npairs));
            for (int t = 0; t < nt; ++t) {
                int pr = (int)(ud(rng) * npairs);
                double b = 0.25 * std::pow(6.0 / 0.25, ud(rng));
                double alp = 1.0 / (b * b);
                for (int i = 0; i < n; ++i)
                    for (int j = 0; j < n; ++j) A.a[i][j] += alp * Wpair[pr][i] * Wpair[pr][j];
            }
        }
        return A;
    };

    std::vector<Mat> basis;
    std::vector<std::vector<Mat>> basis_perms;
    std::vector<double> Hmat, Smat, evals, evecs;

    // Seed with 1st basis function (best of 30)
    {
        double bestE = 1e9; Mat bestA;
        for (int t = 0; t < 30; ++t) {
            Mat A = gen_cand(t % 3);
            std::vector<Mat> Ap(nperm);
            for (int p = 0; p < nperm; ++p) Ap[p] = conj_perm(A, Uperms[p]);
            double s, h; mat_elem(A, Ap, s, h);
            if (s > 1e-18 && h / s < bestE) { bestE = h / s; bestA = A; }
        }
        basis.push_back(bestA);
        std::vector<Mat> Ap(nperm);
        for (int p = 0; p < nperm; ++p) Ap[p] = conj_perm(bestA, Uperms[p]);
        basis_perms.push_back(Ap);
        double s, h; mat_elem(bestA, Ap, s, h);
        Smat = {s}; Hmat = {h};
        solve_gen_eig(1, Hmat, Smat, evals, evecs);
    }

    // Competitive SVM basis growth!
    int ntry = (N <= 4) ? 50 : 35;
    for (int m = 1; m < nbasis_target; ++m) {
        int tgt = (n_states_opt >= 2 && m >= 12 && (m % 2 == 1)) ? 1 : 0;
        double best_score = 1e9;
        Mat bestA;
        std::vector<Mat> bestAp;
        std::vector<double> best_svec(m), best_hvec(m);
        double best_snn = 0.0, best_hnn = 0.0;

        for (int tr = 0; tr < ntry; ++tr) {
            int mode = (tgt == 1) ? ((tr % 3 == 0) ? 0 : 1) : (tr % 3);
            Mat A = gen_cand(mode);
            std::vector<Mat> Ap(nperm);
            for (int p = 0; p < nperm; ++p) Ap[p] = conj_perm(A, Uperms[p]);
            double snn, hnn;
            mat_elem(A, Ap, snn, hnn);
            if (snn <= 1e-20 || !std::isfinite(hnn)) continue;
            // Normalize scale: scale s_vec, h_vec relative to sqrt(snn)
            std::vector<double> svec(m), hvec(m);
            for (int k = 0; k < m; ++k) mat_elem(basis[k], Ap, svec[k], hvec[k]);

            // Check linear independence via norm2 = snn - sum alpha_k^2
            std::vector<double> alpha(m), beta(m);
            double sum_a2 = 0.0;
            for (int k = 0; k < m; ++k) {
                double ak = 0.0, bk = 0.0;
                for (int i = 0; i < m; ++i) {
                    double cki = evecs[k * m + i];
                    ak += cki * svec[i];
                    bk += cki * hvec[i];
                }
                alpha[k] = ak; beta[k] = bk;
                sum_a2 += ak * ak;
            }
            double norm2 = snn - sum_a2;
            if (norm2 <= 1e-6 * snn) continue; // reject linearly dependent candidate!
            double inv_norm = 1.0 / std::sqrt(norm2);
            double d_new = hnn;
            std::vector<double> z(m);
            for (int k = 0; k < m; ++k) {
                d_new += -2.0 * alpha[k] * beta[k] + alpha[k] * alpha[k] * evals[k];
                z[k] = (beta[k] - alpha[k] * evals[k]) * inv_norm;
            }
            d_new /= norm2;
            double score = secular_eig(m, evals, z, d_new, tgt);
            if (score < best_score) {
                best_score = score;
                bestA = A;
                bestAp.swap(Ap);
                best_svec.swap(svec);
                best_hvec.swap(hvec);
                best_snn = snn;
                best_hnn = hnn;
            }
        }
        if (best_score > 1e8) break;
        // Append bestA to basis and update Hmat, Smat
        int m1 = m + 1;
        std::vector<double> Hnew(m1 * m1), Snew(m1 * m1);
        for (int i = 0; i < m; ++i)
            for (int j = 0; j < m; ++j) {
                Hnew[i * m1 + j] = Hmat[i * m + j];
                Snew[i * m1 + j] = Smat[i * m + j];
            }
        for (int i = 0; i < m; ++i) {
            Hnew[i * m1 + m] = Hnew[m * m1 + i] = best_hvec[i];
            Snew[i * m1 + m] = Snew[m * m1 + i] = best_svec[i];
        }
        Hnew[m * m1 + m] = best_hnn;
        Snew[m * m1 + m] = best_snn;
        std::vector<double> ev_new, ec_new;
        if (!solve_gen_eig(m1, Hnew, Snew, ev_new, ec_new, 1e-12)) continue;
        basis.push_back(bestA);
        basis_perms.push_back(std::move(bestAp));
        Hmat.swap(Hnew); Smat.swap(Snew);
        evals.swap(ev_new); evecs.swap(ec_new);
    }

    int mb = (int)basis.size();
    std::cout << std::fixed << std::setprecision(6);
    std::cout << "ECG_SUMMARY pot=" << pot_name << " param=" << param1 << " N=" << N
              << " mb=" << mb << " E0=" << evals[0];
    if (mb > 1) std::cout << " E1=" << evals[1];
    if (mb > 2) std::cout << " E2=" << evals[2];
    std::cout << std::endl;

    // Exact analytic hyperradial density P_N^{(v)}(R) and U_N^{(v)}(R) = E_v + f_v''/f_v!
    if (!out_prefix.empty()) {
        int nst = std::min(n_states_opt, mb);
        // Precompute eigenvalues of M = A_a + P^T A_b P for all pairs (a, b, p)
        // Normalization factor: 2 * pi^{3n/2} / Gamma(3n/2)
        double pre_R = 2.0 * std::pow(PI, 1.5 * n) / std::tgamma(1.5 * n);
        std::vector<double> gx, gw;
        const int NG = 20;
        gauss_legendre(NG, gx, gw);
        std::vector<double> gs(NG), gwt(NG);
        for (int i = 0; i < NG; ++i) {
            gs[i] = 0.5 * (gx[i] + 1.0);
            gwt[i] = 0.5 * gw[i];
        }

        // Precompute (weight_ab_state, eigvals[n]) for all pairs
        struct Term {
            double c_st[2];
            double lam[MAX_n];
        };
        std::vector<Term> terms;
        terms.reserve((size_t)mb * (mb + 1) / 2 * nperm);
        for (int a = 0; a < mb; ++a) {
            for (int b = a; b < mb; ++b) {
                double sym_fac = (a == b) ? 1.0 : 2.0;
                double w0 = sym_fac * evecs[0 * mb + a] * evecs[0 * mb + b];
                double w1 = (nst > 1) ? (sym_fac * evecs[1 * mb + a] * evecs[1 * mb + b]) : 0.0;
                if (std::fabs(w0) < 1e-16 && std::fabs(w1) < 1e-16) continue;
                for (int p = 0; p < nperm; ++p) {
                    Mat M;
                    for (int i = 0; i < n; ++i)
                        for (int j = 0; j < n; ++j) M.a[i][j] = basis[a].a[i][j] + basis_perms[b][p].a[i][j];
                    Term tm;
                    tm.c_st[0] = w0;
                    tm.c_st[1] = w1;
                    sym_eigs_small(n, M, tm.lam);
                    terms.push_back(tm);
                }
            }
        }

        int NR = 120;
        double Rmin = 0.4, Rmax = 16.0;
        double dR = (Rmax - Rmin) / (NR - 1);
        std::vector<double> Rgrid(NR);
        std::vector<std::vector<double>> P_st(nst, std::vector<double>(NR, 0.0));

        for (int ir = 0; ir < NR; ++ir) {
            double R = Rmin + ir * dR;
            Rgrid[ir] = R;
            double halfR2 = 0.5 * R * R;
            double pref = pre_R * std::pow(R, 3 * n - 1);
            double sum0 = 0.0, sum1 = 0.0;
            for (const auto &tm : terms) {
                double E_dir = 0.0;
                if (n == 2) {
                    E_dir = beta32_laplace(halfR2 * tm.lam[0], halfR2 * tm.lam[1]);
                } else if (n == 3) {
                    // Smooth substitution 1-s = t^2 removes sqrt(1-s) endpoint singularity:
                    // (105/16) s^2 sqrt(1-s) ds = (105/8) (1-t^2)^2 t^2 dt on t in [0,1]
                    double acc = 0.0;
                    for (int gi = 0; gi < NG; ++gi) {
                        double t = gs[gi], t2 = t * t, s = 1.0 - t2;
                        double wt = gwt[gi] * 13.125 * s * s * t2;
                        acc += wt * beta32_laplace(halfR2 * s * tm.lam[0], halfR2 * s * tm.lam[1])
                                  * std::exp(-halfR2 * t2 * tm.lam[2]);
                    }
                    E_dir = acc;
                } else if (n == 4) {
                    // s = t1+t2 ~ Beta(3, 3): density = 30 s^2 (1-s)^2 (C^infty on [0,1])
                    double acc = 0.0;
                    for (int gi = 0; gi < NG; ++gi) {
                        double s = gs[gi];
                        double wt = gwt[gi] * 30.0 * s * s * (1.0 - s) * (1.0 - s);
                        acc += wt * beta32_laplace(halfR2 * s * tm.lam[0], halfR2 * s * tm.lam[1])
                                  * beta32_laplace(halfR2 * (1.0 - s) * tm.lam[2], halfR2 * (1.0 - s) * tm.lam[3]);
                    }
                    E_dir = acc;
                }
                sum0 += tm.c_st[0] * E_dir;
                if (nst > 1) sum1 += tm.c_st[1] * E_dir;
            }
            P_st[0][ir] = pref * sum0;
            if (nst > 1) P_st[1][ir] = pref * sum1;
        }

        // Write P(R) and exact U_N(R) = E + f''/f for each state
        for (int st = 0; st < nst; ++st) {
            std::ofstream fout(out_prefix + "_v" + std::to_string(st) + ".dat");
            fout << std::setprecision(10);
            fout << "# pot=" << pot_name << " param=" << param1 << " N=" << N << " v=" << st << " E=" << evals[st] << "\n";
            fout << "# R  P(R)  f(R)  U_N(R)\n";
            // Always use positive square root f(R) = sqrt(P(R)) > 0: by Theorem 1,
            // multichannel coupling prevents exact zeros of P_N^{(v)}(R) for v >= 1,
            // and f''(R)/f(R) captures the exact nonadiabatic Fisher spike smoothly.
            std::vector<double> f(NR, 0.0);
            double norm_chk = 0.0, R2_chk = 0.0;
            for (int ir = 0; ir < NR; ++ir) {
                double p = std::max(0.0, P_st[st][ir]);
                f[ir] = std::sqrt(p);
                norm_chk += p * dR;
                R2_chk += p * Rgrid[ir] * Rgrid[ir] * dR;
            }
            double Rrms = std::sqrt(R2_chk / std::max(1e-30, norm_chk));
            std::cout << "ECG_DENS v=" << st << " norm=" << norm_chk << " R_rms=" << Rrms << "\n";
            for (int ir = 2; ir < NR - 2; ++ir) {
                double fpp = (-f[ir + 2] + 16.0 * f[ir + 1] - 30.0 * f[ir] + 16.0 * f[ir - 1] - f[ir - 2]) / (12.0 * dR * dR);
                double U = (std::fabs(f[ir]) > 1e-7) ? (evals[st] + fpp / f[ir]) : 1e9;
                fout << Rgrid[ir] << " " << P_st[st][ir] << " " << f[ir] << " " << U << "\n";
            }
        }
    }
    return 0;
}
