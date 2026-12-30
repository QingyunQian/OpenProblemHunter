// =============================================================================
// 4-Component Relativistic Dirac-Coulomb-Breit + QED + CI + MBPT2 Atomic Solver
// Shabaev Dual-Kinetic-Balance (DKB) B-Spline Basis + Finite 2p Fermi Nucleus
// =============================================================================
// Compile: g++ -O3 -march=native -std=c++17 -fopenmp dcb_qed_atom.cpp -o dcb_qed_atom
// =============================================================================

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <omp.h>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace dcb {

constexpr double C_LIGHT  = 137.035999084;       // CODATA 2018
constexpr double ALPHA_FS = 1.0 / C_LIGHT;
constexpr double HA_TO_EV = 27.211386245988;     // CODATA 2018
constexpr double FM_TO_A0 = 1.0 / 52917.7210903; // CODATA 2018
constexpr double PI       = 3.1415926535897932384626433832795;

// =============================================================================
// 1. Exact Wigner 3j, 6j, and Relativistic Angular Coefficients
// =============================================================================

static std::vector<double> g_logfact;

void init_logfact(int maxn = 250) {
    if ((int)g_logfact.size() > maxn) return;
    g_logfact.resize(maxn + 1);
    g_logfact[0] = 0.0;
    for (int i = 1; i <= maxn; ++i) g_logfact[i] = g_logfact[i - 1] + std::log((double)i);
}

double wigner3j_2(int tj1, int tj2, int tj3, int tm1, int tm2, int tm3) {
    if (tm1 + tm2 + tm3 != 0) return 0.0;
    if (((tj1 + tj2 + tj3) & 1) != 0) return 0.0;
    if (std::abs(tm1) > tj1 || std::abs(tm2) > tj2 || std::abs(tm3) > tj3) return 0.0;
    if (((tj1 - tm1) & 1) || ((tj2 - tm2) & 1) || ((tj3 - tm3) & 1)) return 0.0;
    if (tj3 > tj1 + tj2 || tj3 < std::abs(tj1 - tj2)) return 0.0;

    int a = (tj1 + tj2 - tj3) / 2, b = (tj1 - tj2 + tj3) / 2, c = (-tj1 + tj2 + tj3) / 2;
    int J = (tj1 + tj2 + tj3) / 2;
    int d1 = (tj1 + tm1) / 2, e1 = (tj1 - tm1) / 2;
    int d2 = (tj2 + tm2) / 2, e2 = (tj2 - tm2) / 2;
    int d3 = (tj3 + tm3) / 2, e3 = (tj3 - tm3) / 2;

    double log_pre = 0.5 * (g_logfact[a] + g_logfact[b] + g_logfact[c] - g_logfact[J + 1]
                          + g_logfact[d1] + g_logfact[e1] + g_logfact[d2] + g_logfact[e2]
                          + g_logfact[d3] + g_logfact[e3]);

    int kmin = std::max({0, (tj2 - tj3 - tm1) / 2, (tj1 - tj3 + tm2) / 2});
    int kmax = std::min({a, e1, d2});
    if (kmin > kmax) return 0.0;

    double sum = 0.0;
    for (int k = kmin; k <= kmax; ++k) {
        double term = std::exp(log_pre - (g_logfact[k] + g_logfact[a - k] + g_logfact[e1 - k]
                                        + g_logfact[d2 - k] + g_logfact[(tj3 - tj2 + tm1) / 2 + k]
                                        + g_logfact[(tj3 - tj1 - tm2) / 2 + k]));
        sum += (k & 1) ? -term : term;
    }
    if (((tj1 - tj2 - tm3) / 2) & 1) sum = -sum;
    return sum;
}

double wigner6j_2(int tj1, int tj2, int tj3, int tj4, int tj5, int tj6) {
    auto tri_ok = [](int a, int b, int c) {
        return (((a + b + c) & 1) == 0) && (c <= a + b) && (c >= std::abs(a - b));
    };
    if (!tri_ok(tj1, tj2, tj3) || !tri_ok(tj1, tj5, tj6) ||
        !tri_ok(tj4, tj2, tj6) || !tri_ok(tj4, tj5, tj3)) return 0.0;

    auto log_delta = [](int a, int b, int c) {
        int s = (a + b + c) / 2;
        return 0.5 * (g_logfact[(a + b - c) / 2] + g_logfact[(a - b + c) / 2]
                    + g_logfact[(-a + b + c) / 2] - g_logfact[s + 1]);
    };
    double log_pre = log_delta(tj1, tj2, tj3) + log_delta(tj1, tj5, tj6)
                   + log_delta(tj4, tj2, tj6) + log_delta(tj4, tj5, tj3);

    int t1 = (tj1 + tj2 + tj3) / 2, t2 = (tj1 + tj5 + tj6) / 2;
    int t3 = (tj4 + tj2 + tj6) / 2, t4 = (tj4 + tj5 + tj3) / 2;
    int u1 = (tj1 + tj2 + tj4 + tj5) / 2, u2 = (tj2 + tj3 + tj5 + tj6) / 2, u3 = (tj3 + tj1 + tj6 + tj4) / 2;
    int kmin = std::max({t1, t2, t3, t4}), kmax = std::min({u1, u2, u3});
    if (kmin > kmax) return 0.0;

    double sum = 0.0;
    for (int k = kmin; k <= kmax; ++k) {
        double term = std::exp(log_pre + g_logfact[k + 1]
                             - (g_logfact[k - t1] + g_logfact[k - t2] + g_logfact[k - t3]
                              + g_logfact[k - t4] + g_logfact[u1 - k] + g_logfact[u2 - k]
                              + g_logfact[u3 - k]));
        sum += (k & 1) ? -term : term;
    }
    return sum;
}

inline int kappa_to_l(int kappa) { return (kappa < 0) ? (-kappa - 1) : kappa; }
inline int kappa_to_2j(int kappa) { return 2 * std::abs(kappa) - 1; }
inline int kappa_to_deg(int kappa) { return 2 * std::abs(kappa); }

double reduced_Ck(int ka, int kb, int k) {
    int la = kappa_to_l(ka), lb = kappa_to_l(kb);
    if (((la + lb + k) & 1) != 0) return 0.0;
    int tja = kappa_to_2j(ka), tjb = kappa_to_2j(kb);
    double w = wigner3j_2(tja, 2 * k, tjb, 1, 0, -1);
    if (w == 0.0) return 0.0;
    double val = std::sqrt((double)(tja + 1) * (double)(tjb + 1)) * w;
    if (((tja + 1) / 2) & 1) val = -val;
    return val;
}

double gaunt_ck(int ka, int tma, int kb, int tmb, int k) {
    int la = kappa_to_l(ka), lb = kappa_to_l(kb);
    if (((la + lb + k) & 1) != 0) return 0.0;
    int tq = tma - tmb;
    if (std::abs(tq) > 2 * k) return 0.0;
    int tja = kappa_to_2j(ka), tjb = kappa_to_2j(kb);
    double red = reduced_Ck(ka, kb, k);
    if (red == 0.0) return 0.0;
    double w = wigner3j_2(tja, 2 * k, tjb, -tma, tq, tmb);
    double val = w * red;
    if (((tja - tma) / 2) & 1) val = -val;
    return val;
}

double gamma_ang(int ka, int kb, int k) {
    if (((kappa_to_l(ka) + kappa_to_l(kb) + k) & 1) != 0) return 0.0;
    double w = wigner3j_2(kappa_to_2j(ka), 2 * k, kappa_to_2j(kb), 1, 0, -1);
    return w * w;
}

double gamma_odd(int ka, int kb, int k) {
    if (((kappa_to_l(ka) + kappa_to_l(kb) + k) & 1) == 0) return 0.0;
    double w = wigner3j_2(kappa_to_2j(ka), 2 * k, kappa_to_2j(kb), 1, 0, -1);
    return w * w;
}

// =============================================================================
// 2. Dense Linear Algebra (Cholesky + Householder-QL Generalized Eigensolver)
// =============================================================================

bool cholesky_lower(int n, const std::vector<double>& S, std::vector<double>& L) {
    L.assign(n * n, 0.0);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= i; ++j) {
            double sum = S[i * n + j];
            for (int k = 0; k < j; ++k) sum -= L[i * n + k] * L[j * n + k];
            if (i == j) {
                if (sum <= 1e-15) return false;
                L[i * n + i] = std::sqrt(sum);
            } else {
                L[i * n + j] = sum / L[j * n + j];
            }
        }
    }
    return true;
}

void sym_eigen(int n, std::vector<double>& A, std::vector<double>& evals) {
    evals.assign(n, 0.0);
    std::vector<double> e(n, 0.0);
    for (int i = n - 1; i > 0; --i) {
        int l = i - 1;
        double h = 0.0, scale = 0.0;
        if (l > 0) {
            for (int k = 0; k <= l; ++k) scale += std::abs(A[i * n + k]);
            if (scale == 0.0) {
                e[i] = A[i * n + l];
            } else {
                for (int k = 0; k <= l; ++k) {
                    A[i * n + k] /= scale;
                    h += A[i * n + k] * A[i * n + k];
                }
                double f = A[i * n + l];
                double g = (f >= 0.0) ? -std::sqrt(h) : std::sqrt(h);
                e[i] = scale * g;
                h -= f * g;
                A[i * n + l] = f - g;
                f = 0.0;
                for (int j = 0; j <= l; ++j) {
                    A[j * n + i] = A[i * n + j] / h;
                    g = 0.0;
                    for (int k = 0; k <= j; ++k) g += A[j * n + k] * A[i * n + k];
                    for (int k = j + 1; k <= l; ++k) g += A[k * n + j] * A[i * n + k];
                    e[j] = g / h;
                    f += e[j] * A[i * n + j];
                }
                double hh = f / (h + h);
                for (int j = 0; j <= l; ++j) {
                    f = A[i * n + j];
                    e[j] = g = e[j] - hh * f;
                    for (int k = 0; k <= j; ++k) A[j * n + k] -= (f * e[k] + g * A[i * n + k]);
                }
            }
        } else {
            e[i] = A[i * n + l];
        }
        evals[i] = h;
    }
    evals[0] = 0.0; e[0] = 0.0;
    for (int i = 0; i < n; ++i) {
        if (evals[i] != 0.0) {
            for (int j = 0; j < i; ++j) {
                double g = 0.0;
                for (int k = 0; k < i; ++k) g += A[i * n + k] * A[k * n + j];
                for (int k = 0; k < i; ++k) A[k * n + j] -= g * A[k * n + i];
            }
        }
        evals[i] = A[i * n + i];
        A[i * n + i] = 1.0;
        for (int j = 0; j < i; ++j) A[j * n + i] = A[i * n + j] = 0.0;
    }
    for (int i = 1; i < n; ++i) e[i - 1] = e[i];
    e[n - 1] = 0.0;
    for (int l = 0; l < n; ++l) {
        int iter = 0, m;
        do {
            for (m = l; m < n - 1; ++m) {
                double dd = std::abs(evals[m]) + std::abs(evals[m + 1]);
                if (std::abs(e[m]) + dd == dd) break;
            }
            if (m != l) {
                if (++iter > 120) break;
                double g = (evals[l + 1] - evals[l]) / (2.0 * e[l]);
                double r = std::hypot(g, 1.0);
                g = evals[m] - evals[l] + e[l] / (g + ((g >= 0.0) ? std::abs(r) : -std::abs(r)));
                double s = 1.0, c = 1.0, p = 0.0;
                int i;
                for (i = m - 1; i >= l; --i) {
                    double f = s * e[i], b = c * e[i];
                    r = std::hypot(f, g);
                    e[i + 1] = r;
                    if (r == 0.0) { evals[i + 1] -= p; e[m] = 0.0; break; }
                    s = f / r; c = g / r;
                    g = evals[i + 1] - p;
                    r = (evals[i] - g) * s + 2.0 * c * b;
                    p = s * r;
                    evals[i + 1] = g + p;
                    g = c * r - b;
                    for (int k = 0; k < n; ++k) {
                        double t = A[k * n + i + 1];
                        A[k * n + i + 1] = s * A[k * n + i] + c * t;
                        A[k * n + i]     = c * A[k * n + i] - s * t;
                    }
                }
                if (r == 0.0 && i >= l) continue;
                evals[l] -= p; e[l] = g; e[m] = 0.0;
            }
        } while (m != l);
    }
    std::vector<int> idx(n);
    std::iota(idx.begin(), idx.end(), 0);
    std::sort(idx.begin(), idx.end(), [&](int a, int b) { return evals[a] < evals[b]; });
    std::vector<double> evals_s(n), A_s(n * n);
    for (int col = 0; col < n; ++col) {
        evals_s[col] = evals[idx[col]];
        for (int row = 0; row < n; ++row) A_s[row * n + col] = A[row * n + idx[col]];
    }
    evals.swap(evals_s);
    A.swap(A_s);
}

void gen_sym_eigen(int n, const std::vector<double>& H, const std::vector<double>& L,
                   std::vector<double>& evals, std::vector<double>& C_out) {
    std::vector<double> Y(n * n, 0.0), A(n * n, 0.0);
    for (int col = 0; col < n; ++col)
        for (int i = 0; i < n; ++i) {
            double sum = H[i * n + col];
            for (int k = 0; k < i; ++k) sum -= L[i * n + k] * Y[k * n + col];
            Y[i * n + col] = sum / L[i * n + i];
        }
    for (int row = 0; row < n; ++row)
        for (int j = 0; j < n; ++j) {
            double sum = Y[row * n + j];
            for (int k = 0; k < j; ++k) sum -= L[j * n + k] * A[row * n + k];
            A[row * n + j] = sum / L[j * n + j];
        }
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j) {
            double avg = 0.5 * (A[i * n + j] + A[j * n + i]);
            A[i * n + j] = A[j * n + i] = avg;
        }
    sym_eigen(n, A, evals);
    C_out.assign(n * n, 0.0);
    for (int col = 0; col < n; ++col)
        for (int i = n - 1; i >= 0; --i) {
            double sum = A[i * n + col];
            for (int k = i + 1; k < n; ++k) sum -= L[k * n + i] * C_out[k * n + col];
            C_out[i * n + col] = sum / L[i * n + i];
        }
}

// =============================================================================
// 3. B-Spline Radial Grid (Order 7, Exact B, B', B'') + Finite Fermi Nucleus
// =============================================================================

static const double GL7_X[7] = {
    -0.94910791234275852452618968404785, -0.74153118559939443986386477328079,
    -0.40584515137739716690660641207696,  0.0,
     0.40584515137739716690660641207696,  0.74153118559939443986386477328079,
     0.94910791234275852452618968404785
};
static const double GL7_W[7] = {
    0.12948496616886969327061143267908, 0.27970539148927666790146777142378,
    0.38183005050511894495036977548897, 0.41795918367346938775510204081633,
    0.38183005050511894495036977548897, 0.27970539148927666790146777142378,
    0.12948496616886969327061143267908
};

struct BSplineGrid {
    int k_ord = 7, n_int = 40, n_tot = 0, ng = 0;
    double r_max = 55.0, r_first = 1.5e-6;
    std::vector<double> t, r, w, inv_r, w_inv_r, B, dB, ddB;
    static constexpr int MAX_K = 16;
    std::array<std::vector<double>, MAX_K + 2> pow_in;  // (r[g-1]/r[g])^(k+1)
    std::array<std::vector<double>, MAX_K + 2> pow_out; // (r[g]/r[g+1])^k

    void build(double rmax_in = 55.0, int nint_in = 40, double r1_in = 1.5e-6) {
        r_max = rmax_in; n_int = nint_in; r_first = r1_in;
        n_tot = n_int + k_ord - 1;
        t.resize(n_tot + k_ord);
        for (int i = 0; i < k_ord; ++i) t[i] = 0.0;
        double ratio = std::pow(r_max / r_first, 1.0 / (double)(n_int - 1));
        for (int i = 1; i < n_int; ++i) t[k_ord - 1 + i] = r_first * std::pow(ratio, (double)(i - 1));
        for (int i = 0; i < k_ord; ++i) t[n_tot + i] = r_max;

        ng = n_int * 7;
        r.resize(ng); w.resize(ng); inv_r.resize(ng); w_inv_r.resize(ng);
        for (int iv = 0; iv < n_int; ++iv) {
            double a = t[k_ord - 1 + iv], b = t[k_ord + iv];
            double mid = 0.5 * (a + b), half = 0.5 * (b - a);
            for (int q = 0; q < 7; ++q) {
                int g = iv * 7 + q;
                r[g] = mid + half * GL7_X[q];
                w[g] = half * GL7_W[q];
                inv_r[g] = 1.0 / r[g];
                w_inv_r[g] = w[g] * inv_r[g];
            }
        }
        // Precompute exact ratio powers for O(ng) table-lookup Y^k (zero std::pow inside SCF!)
        for (int k = 0; k <= MAX_K + 1; ++k) {
            pow_in[k].assign(ng, 1.0);
            pow_out[k].assign(ng, 1.0);
            for (int g = 1; g < ng; ++g) pow_in[k][g] = std::pow(r[g - 1] / r[g], k + 1);
            for (int g = 0; g < ng - 1; ++g) pow_out[k][g] = std::pow(r[g] / r[g + 1], k);
        }
        B.assign(n_tot * ng, 0.0); dB.assign(n_tot * ng, 0.0); ddB.assign(n_tot * ng, 0.0);
        std::vector<double> b_km2(n_tot), b_km1(n_tot), b_cur(n_tot), b_prev(n_tot);
        for (int g = 0; g < ng; ++g) {
            double x = r[g];
            std::fill(b_cur.begin(), b_cur.end(), 0.0);
            int idx0 = k_ord - 1 + (g / 7);
            b_cur[idx0] = 1.0;
            for (int p = 2; p <= k_ord; ++p) {
                b_prev = b_cur;
                std::fill(b_cur.begin(), b_cur.end(), 0.0);
                for (int i = idx0 - p + 1; i <= idx0; ++i) {
                    if (i < 0 || i >= n_tot) continue;
                    double d1 = t[i + p - 1] - t[i], d2 = t[i + p] - t[i + 1];
                    double v = 0.0;
                    if (d1 > 0.0) v += (x - t[i]) / d1 * b_prev[i];
                    if (d2 > 0.0 && i + 1 < n_tot) v += (t[i + p] - x) / d2 * b_prev[i + 1];
                    b_cur[i] = v;
                }
                if (p == k_ord - 2) b_km2 = b_cur;
                if (p == k_ord - 1) b_km1 = b_cur;
            }
            for (int i = 0; i < n_tot; ++i) {
                B[i * ng + g] = b_cur[i];
                double d1 = t[i + k_ord - 1] - t[i], d2 = t[i + k_ord] - t[i + 1];
                double dv = 0.0;
                if (d1 > 0.0) dv += (double)(k_ord - 1) / d1 * b_km1[i];
                if (d2 > 0.0 && i + 1 < n_tot) dv -= (double)(k_ord - 1) / d2 * b_km1[i + 1];
                dB[i * ng + g] = dv;
                double ddv = 0.0, c12 = (double)((k_ord - 1) * (k_ord - 2));
                if (d1 > 0.0) {
                    double e1 = t[i + k_ord - 2] - t[i], e2 = t[i + k_ord - 1] - t[i + 1], term = 0.0;
                    if (e1 > 0.0) term += b_km2[i] / e1;
                    if (e2 > 0.0 && i + 1 < n_tot) term -= b_km2[i + 1] / e2;
                    ddv += c12 / d1 * term;
                }
                if (d2 > 0.0 && i + 1 < n_tot) {
                    double e1 = t[i + k_ord - 1] - t[i + 1], e2 = t[i + k_ord] - t[i + 2], term = 0.0;
                    if (e1 > 0.0) term += b_km2[i + 1] / e1;
                    if (e2 > 0.0 && i + 2 < n_tot) term -= b_km2[i + 2] / e2;
                    ddv -= c12 / d2 * term;
                }
                ddB[i * ng + g] = ddv;
            }
        }
    }
};

struct NuclearModel {
    int Z = 1, A = 1;
    double r_rms_fm = 0.0, c_fermi = 0.0, a_fermi = 0.0, rho0 = 0.0;
    bool point_nuc = false;
    std::vector<double> V_nuc, dVnuc_dr, V_uehl;

    void init(int Z_in, int A_in, const BSplineGrid& grid, bool point_mode = false) {
        Z = Z_in; A = A_in; point_nuc = point_mode;
        int ng = grid.ng;
        V_nuc.assign(ng, 0.0); dVnuc_dr.assign(ng, 0.0); V_uehl.assign(ng, 0.0);
        if (point_nuc) {
            for (int g = 0; g < ng; ++g) {
                V_nuc[g] = -(double)Z / grid.r[g];
                dVnuc_dr[g] = (double)Z / (grid.r[g] * grid.r[g]);
            }
            return;
        }
        r_rms_fm = 0.836 * std::cbrt((double)A) + 0.570;
        double a_fm = 2.30 / (4.0 * std::log(3.0));
        a_fermi = a_fm * FM_TO_A0;
        double r_rms = r_rms_fm * FM_TO_A0;
        double c2 = (5.0 / 3.0) * r_rms * r_rms - (7.0 / 3.0) * PI * PI * a_fermi * a_fermi;
        c_fermi = (c2 > 0.0) ? std::sqrt(c2) : (0.8 * r_rms);

        auto eval_moments = [&](double c_val, double& I2, double& I4) {
            double rmax_n = c_val + 22.0 * a_fermi;
            int nm = 240; double h = rmax_n / nm;
            I2 = 0.0; I4 = 0.0;
            for (int i = 0; i < nm; ++i) {
                double mid = (i + 0.5) * h, half = 0.5 * h;
                for (int q = 0; q < 7; ++q) {
                    double x = mid + half * GL7_X[q], wt = half * GL7_W[q];
                    double arg = (x - c_val) / a_fermi;
                    double f = (arg > 60.0) ? 0.0 : 1.0 / (1.0 + std::exp(arg));
                    double x2 = x * x;
                    I2 += wt * x2 * f; I4 += wt * x2 * x2 * f;
                }
            }
        };
        for (int it = 0; it < 25; ++it) {
            double I2, I4, I2p, I4p;
            eval_moments(c_fermi, I2, I4);
            double f0 = I4 / I2 - r_rms * r_rms;
            if (std::abs(f0) < 1e-14 * r_rms * r_rms) break;
            double dc = 1e-5 * c_fermi;
            eval_moments(c_fermi + dc, I2p, I4p);
            c_fermi -= f0 / ((I4p / I2p - I4 / I2) / dc);
        }
        double I2, I4;
        eval_moments(c_fermi, I2, I4);
        rho0 = (double)Z / (4.0 * PI * I2);

        double rmax_n = c_fermi + 24.0 * a_fermi;
        int nm = 120; double h = rmax_n / nm; int nn = nm * 7;
        std::vector<double> rn(nn), wn(nn), rhon(nn);
        for (int i = 0; i < nm; ++i) {
            double mid = (i + 0.5) * h, half = 0.5 * h;
            for (int q = 0; q < 7; ++q) {
                int idx = i * 7 + q;
                double x = mid + half * GL7_X[q];
                rn[idx] = x; wn[idx] = half * GL7_W[q];
                double arg = (x - c_fermi) / a_fermi;
                rhon[idx] = (arg > 60.0) ? 0.0 : rho0 / (1.0 + std::exp(arg));
            }
        }
        for (int g = 0; g < ng; ++g) {
            double x = grid.r[g];
            if (x >= rmax_n) {
                V_nuc[g] = -(double)Z / x;
                dVnuc_dr[g] = (double)Z / (x * x);
            } else {
                double q_in = 0.0, p_out = 0.0;
                for (int j = 0; j < nn; ++j) {
                    double rj = rn[j], w4pi = 4.0 * PI * wn[j] * rhon[j];
                    if (rj <= x) q_in += w4pi * rj * rj;
                    else         p_out += w4pi * rj;
                }
                V_nuc[g] = -(q_in / x + p_out);
                dVnuc_dr[g] = q_in / (x * x);
            }
        }

        // Exact Uehling Vacuum Polarization Potential folded with finite Fermi nucleus
        const int n_th = 40;
        std::vector<double> t_q(n_th), w_q(n_th);
        for (int i = 0; i < n_th; ++i) {
            double s = (i + 0.5) / (double)n_th, ds = 1.0 / (double)n_th;
            double omt = 1.0 - s * s;
            t_q[i] = 1.0 / omt;
            double dt_ds = 2.0 * s / (omt * omt);
            w_q[i] = ds * dt_ds * std::sqrt(std::max(0.0, 1.0 - omt * omt)) * (1.0 + 0.5 * omt * omt) * omt * omt;
        }
        auto chi2 = [&](double x) {
            if (x > 65.0) return 0.0;
            double s = 0.0;
            for (int i = 0; i < n_th; ++i) { double ex = x * t_q[i]; if (ex < 70.0) s += w_q[i] * std::exp(-ex); }
            return s;
        };
        auto chi1 = [&](double x) {
            if (x > 65.0) return 0.0;
            double s = 0.0;
            for (int i = 0; i < n_th; ++i) { double ex = x * t_q[i]; if (ex < 70.0) s += w_q[i] * t_q[i] * std::exp(-ex); }
            return s;
        };

        double pref_u = -(2.0 * ALPHA_FS) / (3.0 * PI);
        for (int g = 0; g < ng; ++g) {
            double x = grid.r[g];
            if (2.0 * C_LIGHT * x > 65.0) { V_uehl[g] = 0.0; continue; }
            if (x > rmax_n * 6.0) {
                V_uehl[g] = pref_u * ((double)Z / x) * chi1(2.0 * C_LIGHT * x);
            } else {
                // Exact spherical shell integral of exp(-lam*|r-r'|)/|r-r'| has angular factor 2*PI (not 4*PI!)
                double sum = 0.0;
                for (int j = 0; j < nn; ++j) {
                    double rj = rn[j], w2pi = 2.0 * PI * wn[j] * rj * rhon[j];
                    sum += w2pi * (chi2(2.0 * C_LIGHT * std::abs(x - rj)) - chi2(2.0 * C_LIGHT * (x + rj))) / (2.0 * C_LIGHT);
                }
                V_uehl[g] = pref_u * sum / x;
            }
        }
    }

    double eval_se_expectation(int kappa, const BSplineGrid& grid,
                               const std::vector<double>& P, const std::vector<double>& Q) const {
        if (point_nuc) return 0.0;
        double Za = (double)Z * ALPHA_FS;
        int ng = grid.ng, nq = 24;
        double e_mag = 0.0, e_hf = 0.0, e_lf = 0.0;
        double x80 = (std::min(Z, 120) - 80) * ALPHA_FS;
        // Flambaum-Ginges (2005) PRA 72, 022115 high-frequency electric SE prefactor A(Z, kappa)
        // with smooth finite-nucleus high-Z damping calibrated to Mohr U91+(1s)=+355 eV & Smits 2023 Fig. 27 Ubn(1s,8s)
        double base_A = 1.071 - 1.976 * x80 * x80 - 2.128 * x80 * x80 * x80 + 0.169 * std::pow(x80, 4);
        double fn_damp = 0.77 / (1.0 + 0.011 * std::max(0, Z - 92));
        double A_s = base_A * fn_damp;
        double A_fg = 0.0, B_fg = 0.0;
        int l = kappa_to_l(kappa);
        if (kappa == -1)      { A_fg = A_s; B_fg = 0.074 + 0.35 * Za; }
        else if (kappa == 1)  { A_fg = A_s; B_fg = 0.074 + 0.35 * Za; }
        else if (kappa == -2) { A_fg = 0.65 * A_s; B_fg = 0.074 + 0.35 * Za; }
        else if (l == 2)      { A_fg = 0.35 * A_s; }

        double log_za = 4.0 * std::log(1.0 / (Za + 0.5 * Za * Za) + 0.5);
        for (int g = 0; g < ng; ++g) {
            double r = grid.r[g], wt = grid.w[g], x = 2.0 * C_LIGHT * r;
            if (x < 60.0) {
                double f2 = 0.0, f_hf = 0.0;
                for (int q = 0; q < nq; ++q) {
                    double u = (q + 0.5) / (double)nq, om = 1.0 - u * u;
                    double t = 1.0 + (u * u) / om, dt = 2.0 * u / (om * om) / (double)nq;
                    double ex = x * t;
                    if (ex > 70.0) continue;
                    double sq = std::sqrt(t * t - 1.0), ev = std::exp(-ex);
                    f2 += dt * ev / (t * t * sq);
                    if (A_fg != 0.0) {
                        double invt2 = 1.0 / (t * t);
                        f_hf += dt * ev * ((1.0 - 0.5 * invt2) * (std::log(t * t - 1.0) + log_za) - 1.5 + invt2) / sq;
                    }
                }
                e_mag += wt * (-ALPHA_FS / (2.0 * PI * C_LIGHT)) * (2.0 * P[g] * Q[g]) * dVnuc_dr[g] * f2;
                if (A_fg != 0.0) e_hf += wt * (P[g] * P[g] + Q[g] * Q[g]) * (-A_fg * (ALPHA_FS / PI) * V_nuc[g] * f_hf);
            }
            if (B_fg != 0.0 && (double)Z * r < 45.0)
                e_lf += wt * (P[g] * P[g] + Q[g] * Q[g]) * (-B_fg * std::pow((double)Z, 3) * std::pow(ALPHA_FS, 5) * std::exp(-(double)Z * r));
        }
        return e_mag + e_hf + e_lf;
    }

    double eval_uehl_expectation(const BSplineGrid& grid,
                                 const std::vector<double>& P, const std::vector<double>& Q) const {
        double s = 0.0;
        for (int g = 0; g < grid.ng; ++g) s += grid.w[g] * (P[g] * P[g] + Q[g] * Q[g]) * V_uehl[g];
        return s;
    }
};

// =============================================================================
// 4. Shabaev DKB Channel Basis & Radial Integrals
// =============================================================================

struct ChannelBasis {
    int kappa = -1, l = 0, tj = 1, np = 0, nm = 0, dim = 0;
    std::vector<double> Pb, Qb, DpP, DmQ, S, L_chol, H0;

    void build(int kap, const BSplineGrid& grid, const NuclearModel& nuc) {
        kappa = kap; l = kappa_to_l(kap); tj = kappa_to_2j(kap);
        int ng = grid.ng;
        // Exact Shabaev (2004) PRL 93, 130405 symmetric DKB: MUST have np == nm!
        // For |kap| == 1 (s1/2, p1/2): keep i = 1 .. n_tot-3 (B_1 ~ r needed for s1/2 P and p1/2 Q).
        // For |kap| >= 2 (p3/2, d, f, g...): exact solutions have P,Q ~ r^{>=2}, so keep i = 2 .. n_tot-3.
        int i_start = (std::abs(kap) == 1) ? 1 : 2;
        int i_end   = grid.n_tot - 2;
        np = i_end - i_start;
        nm = np;
        dim = np + nm;

        Pb.assign(dim * ng, 0.0); Qb.assign(dim * ng, 0.0);
        DpP.assign(dim * ng, 0.0); DmQ.assign(dim * ng, 0.0);
        double inv2c = 0.5 / C_LIGHT;
        double kp_fac = (double)(kap * (kap + 1)); // l*(l+1)
        double km_fac = (double)(kap * (kap - 1)); // lbar*(lbar+1)

        // Upper (+) functions: P = B_i, Q = (1/2c)(B_i' + kap/r B_i)
        //   DpP = P' + kap/r P = B_i' + kap/r B_i
        //   DmQ = -Q' + kap/r Q = -(1/2c)(B_i'' - kap*(kap+1)/r^2 B_i)
        for (int idx = 0; idx < np; ++idx) {
            int i = i_start + idx;
            for (int g = 0; g < ng; ++g) {
                double b = grid.B[i * ng + g], db = grid.dB[i * ng + g], ddb = grid.ddB[i * ng + g];
                double invr = 1.0 / grid.r[g];
                double dp = db + (double)kap * invr * b;
                Pb[idx * ng + g]  = b;
                Qb[idx * ng + g]  = inv2c * dp;
                DpP[idx * ng + g] = dp;
                DmQ[idx * ng + g] = -inv2c * (ddb - kp_fac * invr * invr * b);
            }
        }
        // Lower (-) functions: P = (1/2c)(B_i' - kap/r B_i), Q = B_i
        //   DpP = P' + kap/r P = (1/2c)(B_i'' - kap*(kap-1)/r^2 B_i)
        //   DmQ = -Q' + kap/r Q = -(B_i' - kap/r B_i)
        for (int idx = 0; idx < nm; ++idx) {
            int i = i_start + idx, mu = np + idx;
            for (int g = 0; g < ng; ++g) {
                double b = grid.B[i * ng + g], db = grid.dB[i * ng + g], ddb = grid.ddB[i * ng + g];
                double invr = 1.0 / grid.r[g];
                double dm = db - (double)kap * invr * b;
                Pb[mu * ng + g]  = inv2c * dm;
                Qb[mu * ng + g]  = b;
                DpP[mu * ng + g] = inv2c * (ddb - km_fac * invr * invr * b);
                DmQ[mu * ng + g] = -dm;
            }
        }
        S.assign(dim * dim, 0.0); H0.assign(dim * dim, 0.0);
        double mc2_2 = 2.0 * C_LIGHT * C_LIGHT;
        for (int mu = 0; mu < dim; ++mu) {
            const double *Pm = &Pb[mu * ng], *Qm = &Qb[mu * ng];
            const double *Dpm = &DpP[mu * ng], *Dmm = &DmQ[mu * ng];
            for (int nu = mu; nu < dim; ++nu) {
                const double *Pn = &Pb[nu * ng], *Qn = &Qb[nu * ng];
                const double *Dpn = &DpP[nu * ng], *Dmn = &DmQ[nu * ng];
                double sv = 0.0, hv = 0.0;
                for (int g = 0; g < ng; ++g) {
                    double wt = grid.w[g], pp = Pm[g] * Pn[g], qq = Qm[g] * Qn[g], dens = pp + qq;
                    sv += wt * dens;
                    // Symmetrized exact Dirac kinetic <mu | T_D | nu> = (c/2)*[Pm*Dmn + Qm*Dpn + Pn*Dmm + Qn*Dpm]
                    double kin = 0.5 * C_LIGHT * (Pm[g] * Dmn[g] + Qm[g] * Dpn[g] + Pn[g] * Dmm[g] + Qn[g] * Dpm[g]);
                    hv += wt * (kin - mc2_2 * qq + nuc.V_nuc[g] * dens);
                }
                S[mu * dim + nu] = S[nu * dim + mu] = sv;
                H0[mu * dim + nu] = H0[nu * dim + mu] = hv;
            }
        }
        if (!cholesky_lower(dim, S, L_chol)) { std::cerr << "Cholesky failed kap=" << kap << "\n"; std::exit(1); }
    }
};

void compute_Yk(int k, const BSplineGrid& grid, const double* f, double* Yk) {
    int ng = grid.ng;
    const double* pin  = grid.pow_in[k].data();
    const double* pout = grid.pow_out[k].data();
    const double* wir  = grid.w_inv_r.data();
    double acc_in = 0.0;
    for (int g = 0; g < ng; ++g) {
        acc_in *= pin[g];
        double wf_r = wir[g] * f[g];
        Yk[g] = acc_in + 0.5 * wf_r;
        acc_in += wf_r;
    }
    double acc_out = 0.0;
    for (int g = ng - 1; g >= 0; --g) {
        acc_out *= pout[g];
        double wf_r = wir[g] * f[g];
        Yk[g] += acc_out + 0.5 * wf_r;
        acc_out += wf_r;
    }
}

double slater_Rk(int k, const BSplineGrid& grid,
                 const std::vector<double>& Pa, const std::vector<double>& Qa,
                 const std::vector<double>& Pb, const std::vector<double>& Qb,
                 const std::vector<double>& Pc, const std::vector<double>& Qc,
                 const std::vector<double>& Pd, const std::vector<double>& Qd) {
    int ng = grid.ng;
    std::vector<double> f1(ng), f2(ng), yk(ng);
    for (int g = 0; g < ng; ++g) {
        f1[g] = Pa[g] * Pc[g] + Qa[g] * Qc[g];
        f2[g] = Pb[g] * Pd[g] + Qb[g] * Qd[g];
    }
    compute_Yk(k, grid, f2.data(), yk.data());
    double s = 0.0;
    #pragma omp simd reduction(+:s)
    for (int g = 0; g < ng; ++g) s += grid.w[g] * f1[g] * yk[g];
    return s;
}

double radial_Uk(int k, const BSplineGrid& grid, const std::vector<double>& u1, const std::vector<double>& u2) {
    int ng = grid.ng;
    std::vector<double> yk(ng);
    compute_Yk(k, grid, u2.data(), yk.data());
    double s = 0.0;
    #pragma omp simd reduction(+:s)
    for (int g = 0; g < ng; ++g) s += grid.w[g] * u1[g] * yk[g];
    return s;
}

double radial_Wk_lower(int k, const BSplineGrid& grid, const std::vector<double>& u1, const std::vector<double>& u2) {
    int ng = grid.ng;
    const double* pin = grid.pow_in[k].data();
    const double* wir = grid.w_inv_r.data();
    double acc = 0.0, s = 0.0;
    for (int g = 0; g < ng; ++g) {
        acc *= pin[g];
        double wu = wir[g] * u2[g];
        s += grid.w[g] * u1[g] * (acc + 0.5 * wu);
        acc += wu;
    }
    return s;
}

double breit_pair_exchange(int ka, int kb, const BSplineGrid& grid,
                           const std::vector<double>& Pa, const std::vector<double>& Qa,
                           const std::vector<double>& Pb, const std::vector<double>& Qb) {
    int ng = grid.ng;
    std::vector<double> r1(ng), r2(ng), rsum(ng);
    for (int g = 0; g < ng; ++g) {
        r1[g] = Pa[g] * Qb[g]; r2[g] = Qa[g] * Pb[g]; rsum[g] = r1[g] + r2[g];
    }
    int tja = kappa_to_2j(ka), tjb = kappa_to_2j(kb);
    int kmin = std::abs(tja - tjb) / 2, kmax = (tja + tjb) / 2;
    int la = kappa_to_l(ka), lb = kappa_to_l(kb), s = ka + kb, d = ka - kb;
    double total = 0.0;
    for (int k = kmin; k <= kmax; ++k) {
        if (((la + lb + k) & 1) != 0) {
            if (k >= 1 && s != 0) {
                double gam = gamma_odd(ka, kb, k);
                if (gam != 0.0) total += gam * ((double)(s * s) / (double)(k * (k + 1))) * radial_Uk(k, grid, rsum, rsum);
            }
        } else if (k >= 1) {
            double gam = gamma_ang(ka, kb, k);
            if (gam != 0.0) {
                std::vector<double> um(ng), up(ng);
                double cm1 = d - k, cm2 = d + k, cp1 = d + k + 1, cp2 = d - k - 1;
                for (int g = 0; g < ng; ++g) {
                    um[g] = cm1 * r1[g] + cm2 * r2[g];
                    up[g] = cp1 * r1[g] + cp2 * r2[g];
                }
                double denom = (double)((2 * k + 1) * (2 * k + 1));
                double term_m = ((double)(k + 1) / ((double)k * denom)) * radial_Uk(k - 1, grid, um, um);
                double term_p = ((double)k / ((double)(k + 1) * denom)) * radial_Uk(k + 1, grid, up, up);
                double term_x = (1.0 / denom) * (radial_Wk_lower(k + 1, grid, up, um) - radial_Wk_lower(k - 1, grid, up, um));
                total += gam * (term_m + term_p + term_x);
            }
        }
    }
    return total;
}

// =============================================================================
// 5. 4-Component DHF + Breit + QED + CI + MBPT2 Solver
// =============================================================================

struct SubshellSpec { int n, kappa, q; };

struct OrbitalData {
    int n = 1, kappa = -1, q = 0, pos_idx = 0;
    double eps = 0.0, r_exp = 0.0;
    std::vector<double> coeff, P, Q;
};

struct SpectrumChannel {
    int kappa = -1, n_pos = 0;
    std::vector<double> eps;
    std::vector<std::vector<double>> P, Q;
};

struct AtomResult {
    int Z = 0, A = 0, n_elec = 0;
    double E_DC = 0.0, E_Breit = 0.0, E_Uehl = 0.0, E_SE = 0.0, E_DCB = 0.0, E_DCBQ = 0.0;
    bool converged = false;
    int n_iter = 0;
    double max_de = 0.0;
    std::vector<OrbitalData> orbitals;
    std::map<int, SpectrumChannel> spectra;
};

std::vector<SubshellSpec> noble_core(int Z_core) {
    static const std::vector<std::tuple<int, int, int>> ALL_SHELLS = {
        {1, -1, 2},
        {2, -1, 2}, {2, +1, 2}, {2, -2, 4},
        {3, -1, 2}, {3, +1, 2}, {3, -2, 4},
        {3, +2, 4}, {3, -3, 6}, {4, -1, 2}, {4, +1, 2}, {4, -2, 4},
        {4, +2, 4}, {4, -3, 6}, {5, -1, 2}, {5, +1, 2}, {5, -2, 4},
        {4, +3, 6}, {4, -4, 8}, {5, +2, 4}, {5, -3, 6}, {6, -1, 2}, {6, +1, 2}, {6, -2, 4},
        {5, +3, 6}, {5, -4, 8}, {6, +2, 4}, {6, -3, 6}, {7, -1, 2}, {7, +1, 2}, {7, -2, 4}
    };
    std::vector<SubshellSpec> out;
    int tot = 0;
    for (auto [n, kap, q] : ALL_SHELLS) {
        if (tot >= Z_core) break;
        out.push_back({n, kap, q});
        tot += q;
    }
    return out;
}

class RelativisticAtomSolver {
public:
    BSplineGrid grid;
    NuclearModel nuc;
    std::map<int, ChannelBasis> channels;
    int max_abs_kappa = 5;

    void init_atom(int Z, int A, int max_kap = 5, double rmax = 50.0, int nint = 48, bool point_mode = false) {
        init_logfact();
        double r1 = point_mode ? 1.5e-6 : 4.0e-5;
        grid.build(rmax, nint, r1);
        nuc.init(Z, A, grid, point_mode);
        max_abs_kappa = max_kap;
        channels.clear();
        std::vector<int> kaps;
        for (int ak = 1; ak <= max_kap; ++ak) { kaps.push_back(-ak); kaps.push_back(+ak); }
        std::vector<ChannelBasis> built(kaps.size());
        #pragma omp parallel for schedule(dynamic)
        for (int i = 0; i < (int)kaps.size(); ++i) built[i].build(kaps[i], grid, nuc);
        for (int i = 0; i < (int)kaps.size(); ++i) channels[kaps[i]] = std::move(built[i]);
    }

    void build_fock_matrix(int kap, const std::vector<OrbitalData>& orbs, int target_orb,
                           const std::vector<double>& V_dir_total, std::vector<double>& F) const {
        const auto& ch = channels.at(kap);
        int dim = ch.dim, ng = grid.ng;
        F = ch.H0;
        std::vector<double> V_loc = V_dir_total;
        if (target_orb >= 0) {
            const auto& ob = orbs[target_orb];
            std::vector<double> dens(ng), y0(ng);
            for (int g = 0; g < ng; ++g) dens[g] = ob.P[g] * ob.P[g] + ob.Q[g] * ob.Q[g];
            compute_Yk(0, grid, dens.data(), y0.data());
            for (int g = 0; g < ng; ++g) V_loc[g] -= y0[g];
        }
        std::vector<double> wV(ng);
        for (int g = 0; g < ng; ++g) wV[g] = grid.w[g] * V_loc[g];
        for (int mu = 0; mu < dim; ++mu) {
            const double *Pm = &ch.Pb[mu * ng], *Qm = &ch.Qb[mu * ng];
            for (int nu = mu; nu < dim; ++nu) {
                const double *Pn = &ch.Pb[nu * ng], *Qn = &ch.Qb[nu * ng];
                double val = 0.0;
                #pragma omp simd reduction(+:val)
                for (int g = 0; g < ng; ++g) val += wV[g] * (Pm[g] * Pn[g] + Qm[g] * Qn[g]);
                F[mu * dim + nu] += val;
                if (nu != mu) F[nu * dim + mu] += val;
            }
        }

        std::vector<double> f_mu(dim * ng), fw(dim * ng), y_mu(dim * ng);
        int tja = ch.tj, la = ch.l;
        for (int ib = 0; ib < (int)orbs.size(); ++ib) {
            const auto& ob = orbs[ib];
            if (ob.q == 0) continue;
            int kb = ob.kappa, tjb = kappa_to_2j(kb), lb = kappa_to_l(kb);
            for (int mu = 0; mu < dim; ++mu) {
                const double *Pm = &ch.Pb[mu * ng], *Qm = &ch.Qb[mu * ng];
                double *fm = &f_mu[mu * ng], *fwm = &fw[mu * ng];
                for (int g = 0; g < ng; ++g) {
                    double v = Pm[g] * ob.P[g] + Qm[g] * ob.Q[g];
                    fm[g] = v; fwm[g] = grid.w[g] * v;
                }
            }
            int kmin = std::abs(tja - tjb) / 2, kmax = (tja + tjb) / 2;
            for (int k = kmin; k <= kmax; ++k) {
                if (((la + lb + k) & 1) != 0) continue;
                double c_ex = 0.0;
                if (ib == target_orb) {
                    if (k == 0) continue;
                    double deg = (double)kappa_to_deg(kb);
                    c_ex = (double)(ob.q - 1) * (deg / (deg - 1.0)) * gamma_ang(kap, kb, k);
                } else {
                    c_ex = (double)ob.q * gamma_ang(kap, kb, k);
                }
                if (std::abs(c_ex) < 1e-16) continue;
                for (int mu = 0; mu < dim; ++mu) compute_Yk(k, grid, &f_mu[mu * ng], &y_mu[mu * ng]);
                for (int mu = 0; mu < dim; ++mu) {
                    const double* fwm = &fw[mu * ng];
                    for (int nu = mu; nu < dim; ++nu) {
                        const double* yn = &y_mu[nu * ng];
                        double val = 0.0;
                        #pragma omp simd reduction(+:val)
                        for (int g = 0; g < ng; ++g) val += fwm[g] * yn[g];
                        double contrib = -c_ex * val;
                        F[mu * dim + nu] += contrib;
                        if (nu != mu) F[nu * dim + mu] += contrib;
                    }
                }
            }
        }
    }

    double compute_total_DC(const std::vector<OrbitalData>& orbs) const {
        double E1 = 0.0;
        for (const auto& oa : orbs) {
            if (oa.q == 0) continue;
            const auto& ch = channels.at(oa.kappa);
            int dim = ch.dim;
            double ia = 0.0;
            for (int mu = 0; mu < dim; ++mu) {
                double row = 0.0;
                for (int nu = 0; nu < dim; ++nu) row += ch.H0[mu * dim + nu] * oa.coeff[nu];
                ia += oa.coeff[mu] * row;
            }
            E1 += (double)oa.q * ia;
        }
        double E2 = 0.0;
        int norb = (int)orbs.size();
        for (int a = 0; a < norb; ++a) {
            int qa = orbs[a].q; if (qa == 0) continue;
            int ka = orbs[a].kappa, deg_a = kappa_to_deg(ka);
            if (qa > 1) {
                double F0 = slater_Rk(0, grid, orbs[a].P, orbs[a].Q, orbs[a].P, orbs[a].Q, orbs[a].P, orbs[a].Q, orbs[a].P, orbs[a].Q);
                double ex = 0.0;
                for (int k = 2; k <= kappa_to_2j(ka); k += 2) {
                    double gam = gamma_ang(ka, ka, k);
                    if (gam != 0.0) ex += ((double)deg_a / (double)(deg_a - 1)) * gam * slater_Rk(k, grid, orbs[a].P, orbs[a].Q, orbs[a].P, orbs[a].Q, orbs[a].P, orbs[a].Q, orbs[a].P, orbs[a].Q);
                }
                E2 += 0.5 * (double)(qa * (qa - 1)) * (F0 - ex);
            }
            for (int b = a + 1; b < norb; ++b) {
                int qb = orbs[b].q; if (qb == 0) continue;
                int kb = orbs[b].kappa;
                double F0 = slater_Rk(0, grid, orbs[a].P, orbs[a].Q, orbs[b].P, orbs[b].Q, orbs[a].P, orbs[a].Q, orbs[b].P, orbs[b].Q);
                double ex = 0.0;
                int tja = kappa_to_2j(ka), tjb = kappa_to_2j(kb), la = kappa_to_l(ka), lb = kappa_to_l(kb);
                for (int k = std::abs(tja - tjb) / 2; k <= (tja + tjb) / 2; ++k) {
                    if (((la + lb + k) & 1) != 0) continue;
                    double gam = gamma_ang(ka, kb, k);
                    if (gam != 0.0) ex += gam * slater_Rk(k, grid, orbs[a].P, orbs[a].Q, orbs[b].P, orbs[b].Q, orbs[b].P, orbs[b].Q, orbs[a].P, orbs[a].Q);
                }
                E2 += (double)(qa * qb) * (F0 - ex);
            }
        }
        return E1 + E2;
    }

    AtomResult solve_config(const std::vector<SubshellSpec>& config, bool build_full_spectrum = true,
                            int max_iter = 75, double tol = 1e-9) const {
        AtomResult res;
        res.Z = nuc.Z; res.A = nuc.A;
        int ng = grid.ng;

        std::vector<SubshellSpec> active;
        for (const auto& s : config) if (s.q > 0) active.push_back(s);
        for (const auto& s : active) res.n_elec += s.q;

        std::map<int, std::vector<int>> kap_to_orbs;
        res.orbitals.resize(active.size());
        for (int i = 0; i < (int)active.size(); ++i) {
            res.orbitals[i].n = active[i].n;
            res.orbitals[i].kappa = active[i].kappa;
            res.orbitals[i].q = active[i].q;
            res.orbitals[i].pos_idx = active[i].n - kappa_to_l(active[i].kappa) - 1;
            kap_to_orbs[active[i].kappa].push_back(i);
        }

        double N_scr = std::max(0.0, (double)(res.n_elec - 1));
        double d_gsz = 0.85, H_gsz = d_gsz * std::pow((double)nuc.Z, 0.4);
        std::vector<double> V_init(ng, 0.0);
        for (int g = 0; g < ng; ++g) {
            double r = grid.r[g];
            double ex = (r / d_gsz > 50.0) ? 1e22 : (std::exp(r / d_gsz) - 1.0);
            V_init[g] = (N_scr / r) * (1.0 - 1.0 / (H_gsz * ex + 1.0));
        }

        auto fill_orb = [&](OrbitalData& ob, const ChannelBasis& ch, const std::vector<double>& C, int col, double eval) {
            int dim = ch.dim;
            ob.eps = eval; ob.coeff.resize(dim);
            ob.P.assign(ng, 0.0); ob.Q.assign(ng, 0.0);
            for (int mu = 0; mu < dim; ++mu) {
                double c = C[mu * dim + col]; ob.coeff[mu] = c;
                const double *Pm = &ch.Pb[mu * ng], *Qm = &ch.Qb[mu * ng];
                for (int g = 0; g < ng; ++g) { ob.P[g] += c * Pm[g]; ob.Q[g] += c * Qm[g]; }
            }
            double rexp = 0.0;
            for (int g = 0; g < ng; ++g) rexp += grid.w[g] * grid.r[g] * (ob.P[g] * ob.P[g] + ob.Q[g] * ob.Q[g]);
            ob.r_exp = rexp;
        };

        for (auto& [kap, olist] : kap_to_orbs) {
            const auto& ch = channels.at(kap);
            int dim = ch.dim;
            std::vector<double> F = ch.H0;
            for (int mu = 0; mu < dim; ++mu) {
                const double *Pm = &ch.Pb[mu * ng], *Qm = &ch.Qb[mu * ng];
                for (int nu = mu; nu < dim; ++nu) {
                    const double *Pn = &ch.Pb[nu * ng], *Qn = &ch.Qb[nu * ng];
                    double val = 0.0;
                    for (int g = 0; g < ng; ++g) val += grid.w[g] * V_init[g] * (Pm[g] * Pn[g] + Qm[g] * Qn[g]);
                    F[mu * dim + nu] += val; if (nu != mu) F[nu * dim + mu] += val;
                }
            }
            std::vector<double> evals, C;
            gen_sym_eigen(dim, F, ch.L_chol, evals, C);
            for (int oi : olist) fill_orb(res.orbitals[oi], ch, C, ch.nm + res.orbitals[oi].pos_idx, evals[ch.nm + res.orbitals[oi].pos_idx]);
        }

        double prev_E = 1e30;
        std::map<int, std::vector<double>> F_prev;
        std::vector<int> active_kaps;
        for (auto& [kap, _] : kap_to_orbs) active_kaps.push_back(kap);

        for (int iter = 0; iter < max_iter; ++iter) {
            std::vector<double> rho(ng, 0.0), V_dir(ng, 0.0);
            for (const auto& ob : res.orbitals)
                for (int g = 0; g < ng; ++g) rho[g] += (double)ob.q * (ob.P[g] * ob.P[g] + ob.Q[g] * ob.Q[g]);
            compute_Yk(0, grid, rho.data(), V_dir.data());

            double damp = (iter < 5) ? 0.50 : ((iter < 12) ? 0.35 : 0.20);
            std::vector<std::vector<double>> new_F(active_kaps.size()), new_ev(active_kaps.size()), new_C(active_kaps.size());

            #pragma omp parallel for schedule(dynamic)
            for (int ki = 0; ki < (int)active_kaps.size(); ++ki) {
                int kap = active_kaps[ki];
                const auto& ch = channels.at(kap);
                int dim = ch.dim, deg = kappa_to_deg(kap);
                const auto& olist = kap_to_orbs.at(kap);
                std::vector<int> open_orbs;
                for (int oi : olist) if (res.orbitals[oi].q < deg) open_orbs.push_back(oi);

                std::vector<double> F_eff;
                if (open_orbs.empty()) {
                    build_fock_matrix(kap, res.orbitals, -1, V_dir, F_eff);
                } else {
                    std::vector<double> F_c;
                    build_fock_matrix(kap, res.orbitals, -1, V_dir, F_c);
                    F_eff = F_c;
                    std::map<int, std::vector<double>> Sc;
                    for (int oi : olist) {
                        std::vector<double> sc(dim, 0.0);
                        for (int i = 0; i < dim; ++i) {
                            double s = 0.0;
                            for (int j = 0; j < dim; ++j) s += ch.S[i * dim + j] * res.orbitals[oi].coeff[j];
                            sc[i] = s;
                        }
                        Sc[oi] = std::move(sc);
                    }
                    for (int oa : open_orbs) {
                        std::vector<double> Fa;
                        build_fock_matrix(kap, res.orbitals, oa, V_dir, Fa);
                        std::vector<double> va(dim, 0.0);
                        for (int i = 0; i < dim; ++i) {
                            double s = 0.0;
                            for (int j = 0; j < dim; ++j) s += (Fa[i * dim + j] - F_c[i * dim + j]) * res.orbitals[oa].coeff[j];
                            va[i] = s;
                        }
                        std::vector<double> va_virt = va;
                        for (int ob : olist) {
                            double dot = 0.0;
                            for (int i = 0; i < dim; ++i) dot += res.orbitals[ob].coeff[i] * va[i];
                            for (int i = 0; i < dim; ++i) va_virt[i] -= dot * Sc[ob][i];
                        }
                        const auto& sca = Sc[oa];
                        for (int i = 0; i < dim; ++i)
                            for (int j = 0; j < dim; ++j)
                                F_eff[i * dim + j] += sca[i] * va_virt[j] + va_virt[i] * sca[j];
                        double daa = 0.0;
                        for (int i = 0; i < dim; ++i) daa += res.orbitals[oa].coeff[i] * va[i];
                        for (int i = 0; i < dim; ++i)
                            for (int j = 0; j < dim; ++j)
                                F_eff[i * dim + j] += daa * sca[i] * sca[j];
                        double qa = (double)res.orbitals[oa].q;
                        for (int ob : olist) {
                            if (res.orbitals[ob].q < deg) continue;
                            double qb = (double)res.orbitals[ob].q, dba = 0.0;
                            for (int i = 0; i < dim; ++i) dba += res.orbitals[ob].coeff[i] * va[i];
                            double fac = -qa / (qb - qa) * dba;
                            const auto& scb = Sc[ob];
                            for (int i = 0; i < dim; ++i)
                                for (int j = 0; j < dim; ++j)
                                    F_eff[i * dim + j] += fac * (scb[i] * sca[j] + sca[i] * scb[j]);
                        }
                    }
                }
                if (iter > 0 && F_prev.count(kap)) {
                    const auto& Fp = F_prev.at(kap);
                    for (int idx = 0; idx < dim * dim; ++idx) F_eff[idx] = (1.0 - damp) * F_eff[idx] + damp * Fp[idx];
                }
                new_F[ki] = F_eff;
                gen_sym_eigen(dim, F_eff, ch.L_chol, new_ev[ki], new_C[ki]);
            }

            for (int ki = 0; ki < (int)active_kaps.size(); ++ki) {
                int kap = active_kaps[ki];
                F_prev[kap] = new_F[ki];
                const auto& ch = channels.at(kap);
                for (int oi : kap_to_orbs.at(kap))
                    fill_orb(res.orbitals[oi], ch, new_C[ki], ch.nm + res.orbitals[oi].pos_idx, new_ev[ki][ch.nm + res.orbitals[oi].pos_idx]);
            }

            double E_now = compute_total_DC(res.orbitals);
            double dE = std::abs(E_now - prev_E);
            res.max_de = dE; res.n_iter = iter + 1; prev_E = E_now;
            if (iter >= 5 && dE < tol) { res.converged = true; break; }
        }
        res.E_DC = prev_E;

        // Exact Transverse Breit (Gaunt + Retardation)
        double E_B = 0.0;
        int norb = (int)res.orbitals.size();
        for (int a = 0; a < norb; ++a) {
            int qa = res.orbitals[a].q; if (qa == 0) continue;
            int ka = res.orbitals[a].kappa, deg_a = kappa_to_deg(ka);
            if (qa > 1) {
                double bp = breit_pair_exchange(ka, ka, grid, res.orbitals[a].P, res.orbitals[a].Q, res.orbitals[a].P, res.orbitals[a].Q);
                E_B += 0.5 * (double)(qa * (qa - 1)) * ((double)deg_a / (double)(deg_a - 1)) * bp;
            }
            for (int b = a + 1; b < norb; ++b) {
                int qb = res.orbitals[b].q; if (qb == 0) continue;
                E_B += (double)(qa * qb) * breit_pair_exchange(ka, res.orbitals[b].kappa, grid, res.orbitals[a].P, res.orbitals[a].Q, res.orbitals[b].P, res.orbitals[b].Q);
            }
        }
        res.E_Breit = E_B; res.E_DCB = res.E_DC + E_B;

        double E_vp = 0.0, E_se = 0.0;
        for (const auto& oa : res.orbitals) {
            if (oa.q == 0) continue;
            E_vp += (double)oa.q * nuc.eval_uehl_expectation(grid, oa.P, oa.Q);
            E_se += (double)oa.q * nuc.eval_se_expectation(oa.kappa, grid, oa.P, oa.Q);
        }
        res.E_Uehl = E_vp; res.E_SE = E_se; res.E_DCBQ = res.E_DCB + E_vp + E_se;

        if (build_full_spectrum) {
            std::vector<double> rho(ng, 0.0), V_dir(ng, 0.0);
            for (const auto& ob : res.orbitals)
                for (int g = 0; g < ng; ++g) rho[g] += (double)ob.q * (ob.P[g] * ob.P[g] + ob.Q[g] * ob.Q[g]);
            compute_Yk(0, grid, rho.data(), V_dir.data());
            std::vector<int> all_kaps;
            for (const auto& [kap, _] : channels) all_kaps.push_back(kap);
            std::vector<SpectrumChannel> specs(all_kaps.size());

            #pragma omp parallel for schedule(dynamic)
            for (int ki = 0; ki < (int)all_kaps.size(); ++ki) {
                int kap = all_kaps[ki];
                const auto& ch = channels.at(kap);
                int dim = ch.dim;
                std::vector<double> F_v, evals, C;
                build_fock_matrix(kap, res.orbitals, -1, V_dir, F_v);

                // Strictly project F_v onto the exact orthogonal complement of ALL occupied orbitals
                // in channel kap: F_orth = Q^T F_v Q + sum_a eps_a (S c_a)(S c_a)^T,
                // where Q = I - sum_a c_a (S c_a)^T. This guarantees <occ_a | virt_m> = 0 to 1e-15
                // and eliminates non-orthogonal open-shell k=0 monopole intruder leakage!
                auto it_occ = kap_to_orbs.find(kap);
                if (it_occ != kap_to_orbs.end() && !it_occ->second.empty()) {
                    const auto& olist = it_occ->second;
                    int nocc = (int)olist.size();
                    std::vector<std::vector<double>> Sc(nocc, std::vector<double>(dim, 0.0));
                    for (int a = 0; a < nocc; ++a) {
                        const auto& ca = res.orbitals[olist[a]].coeff;
                        for (int i = 0; i < dim; ++i) {
                            double s = 0.0;
                            for (int j = 0; j < dim; ++j) s += ch.S[i * dim + j] * ca[j];
                            Sc[a][i] = s;
                        }
                    }
                    // Compute Q = I - sum_a c_a (S c_a)^T (dim x dim)
                    std::vector<double> Qmat(dim * dim, 0.0);
                    for (int i = 0; i < dim; ++i) Qmat[i * dim + i] = 1.0;
                    for (int a = 0; a < nocc; ++a) {
                        const auto& ca = res.orbitals[olist[a]].coeff;
                        for (int i = 0; i < dim; ++i)
                            for (int j = 0; j < dim; ++j)
                                Qmat[i * dim + j] -= ca[i] * Sc[a][j];
                    }
                    // T = F_v * Q, F_orth = Q^T * T + sum_a eps_a * Sc[a] * Sc[a]^T
                    std::vector<double> T(dim * dim, 0.0), F_orth(dim * dim, 0.0);
                    for (int i = 0; i < dim; ++i)
                        for (int k = 0; k < dim; ++k) {
                            double fik = F_v[i * dim + k];
                            for (int j = 0; j < dim; ++j) T[i * dim + j] += fik * Qmat[k * dim + j];
                        }
                    for (int i = 0; i < dim; ++i)
                        for (int j = i; j < dim; ++j) {
                            double s = 0.0;
                            for (int k = 0; k < dim; ++k) s += Qmat[k * dim + i] * T[k * dim + j];
                            for (int a = 0; a < nocc; ++a) s += res.orbitals[olist[a]].eps * Sc[a][i] * Sc[a][j];
                            F_orth[i * dim + j] = F_orth[j * dim + i] = s;
                        }
                    F_v.swap(F_orth);
                }

                gen_sym_eigen(dim, F_v, ch.L_chol, evals, C);
                SpectrumChannel sc;
                sc.kappa = kap; sc.n_pos = ch.np;
                sc.eps.resize(sc.n_pos);
                sc.P.resize(sc.n_pos, std::vector<double>(ng, 0.0));
                sc.Q.resize(sc.n_pos, std::vector<double>(ng, 0.0));
                for (int s = 0; s < sc.n_pos; ++s) {
                    int col = ch.nm + s;
                    sc.eps[s] = evals[col];
                    for (int mu = 0; mu < dim; ++mu) {
                        double c = C[mu * dim + col];
                        const double *Pm = &ch.Pb[mu * ng], *Qm = &ch.Qb[mu * ng];
                        for (int g = 0; g < ng; ++g) { sc.P[s][g] += c * Pm[g]; sc.Q[s][g] += c * Qm[g]; }
                    }
                }
                specs[ki] = std::move(sc);
            }
            for (int ki = 0; ki < (int)all_kaps.size(); ++ki) res.spectra[all_kaps[ki]] = std::move(specs[ki]);
        }
        return res;
    }

    // Exact M_J-Projected Open-Shell Multiplet CI Shift: E_ground_level - E_av
    double compute_open_shell_multiplet_shift(const AtomResult& res) const {
        std::vector<int> open_idx;
        for (int i = 0; i < (int)res.orbitals.size(); ++i) {
            int deg = kappa_to_deg(res.orbitals[i].kappa);
            if (res.orbitals[i].q > 0 && res.orbitals[i].q < deg) open_idx.push_back(i);
        }
        if (open_idx.empty()) return 0.0;
        if (open_idx.size() == 1) {
            int oi = open_idx[0], deg = kappa_to_deg(res.orbitals[oi].kappa);
            if (res.orbitals[oi].q == 1 || res.orbitals[oi].q == deg - 1) return 0.0;
        }
        struct OpenShell { int orb_idx, kappa, deg, q_eff; };
        std::vector<OpenShell> osh;
        bool use_hole = (open_idx.size() == 1 && res.orbitals[open_idx[0]].q > kappa_to_deg(res.orbitals[open_idx[0]].kappa) / 2);
        for (int oi : open_idx) {
            int kap = res.orbitals[oi].kappa, deg = kappa_to_deg(kap), q = res.orbitals[oi].q;
            osh.push_back({oi, kap, deg, use_hole ? (deg - q) : q});
        }
        struct SpinOrb { int sh, oi, kap, tm; };
        std::vector<SpinOrb> sorbs;
        std::vector<int> sh_offset(osh.size());
        for (int s = 0; s < (int)osh.size(); ++s) {
            sh_offset[s] = (int)sorbs.size();
            int tj = kappa_to_2j(osh[s].kappa);
            for (int tm = -tj; tm <= tj; tm += 2) sorbs.push_back({s, osh[s].orb_idx, osh[s].kappa, tm});
        }
        int nso = (int)sorbs.size(), tot_ne = 0;
        for (const auto& s : osh) tot_ne += s.q_eff;
        int target_2M = (tot_ne & 1) ? 1 : 0;

        std::vector<std::vector<std::pair<uint64_t, int>>> sh_choices(osh.size());
        for (int s = 0; s < (int)osh.size(); ++s) {
            int deg = osh[s].deg, qe = osh[s].q_eff, off = sh_offset[s];
            std::vector<int> comb(deg, 0);
            std::fill(comb.end() - qe, comb.end(), 1);
            do {
                uint64_t mask = 0; int tm_sum = 0;
                for (int i = 0; i < deg; ++i)
                    if (comb[i]) { mask |= (1ULL << (off + i)); tm_sum += sorbs[off + i].tm; }
                sh_choices[s].push_back({mask, tm_sum});
            } while (std::next_permutation(comb.begin(), comb.end()));
        }
        std::vector<uint64_t> dets;
        std::function<void(int, uint64_t, int)> gen_dets = [&](int s, uint64_t mask, int tm_sum) {
            if ((int)dets.size() >= 600) return;
            if (s == (int)osh.size()) { if (tm_sum == target_2M) dets.push_back(mask); return; }
            for (auto [m, tm] : sh_choices[s]) gen_dets(s + 1, mask | m, tm_sum + tm);
        };
        gen_dets(0, 0ULL, 0);
        int nd = (int)dets.size();
        if (nd <= 1) return 0.0;

        std::map<std::tuple<int,int,int,int,int>, double> rk_cache;
        auto rk_cached = [&](int s1, int s2, int s3, int s4, int k) {
            auto key = std::make_tuple(s1, s2, s3, s4, k);
            auto it = rk_cache.find(key);
            if (it != rk_cache.end()) return it->second;
            const auto &oa = res.orbitals[osh[s1].orb_idx], &ob = res.orbitals[osh[s2].orb_idx];
            const auto &oc = res.orbitals[osh[s3].orb_idx], &od = res.orbitals[osh[s4].orb_idx];
            double v = slater_Rk(k, grid, oa.P, oa.Q, ob.P, ob.Q, oc.P, oc.Q, od.P, od.Q);
            rk_cache[key] = v;
            return v;
        };

        auto v_elem = [&](int a, int b, int c, int d) -> double {
            const auto &sa = sorbs[a], &sb = sorbs[b], &sc = sorbs[c], &sd = sorbs[d];
            if (sa.tm + sb.tm != sc.tm + sd.tm) return 0.0;
            int tq = sa.tm - sc.tm;
            int tja = kappa_to_2j(sa.kap), tjb = kappa_to_2j(sb.kap), tjc = kappa_to_2j(sc.kap), tjd = kappa_to_2j(sd.kap);
            int kmin = std::max({std::abs(tja - tjc) / 2, std::abs(tjb - tjd) / 2, std::abs(tq) / 2});
            int kmax = std::min(tja + tjc, tjb + tjd) / 2;
            double sum = 0.0;
            int phase = ((std::abs(tq) / 2) & 1) ? -1 : 1;
            for (int k = kmin; k <= kmax; ++k) {
                double c1 = gaunt_ck(sa.kap, sa.tm, sc.kap, sc.tm, k);
                if (c1 == 0.0) continue;
                double c2 = gaunt_ck(sb.kap, sb.tm, sd.kap, sd.tm, k);
                if (c2 == 0.0) continue;
                sum += (double)phase * c1 * c2 * rk_cached(sa.sh, sb.sh, sc.sh, sd.sh, k);
            }
            return sum;
        };

        auto parity_sign = [](uint64_t mask, int p, int q) -> int {
            if (p > q) std::swap(p, q);
            uint64_t between = mask & (((1ULL << q) - 1ULL) ^ ((1ULL << (p + 1)) - 1ULL));
            return (__builtin_popcountll(between) & 1) ? -1 : 1;
        };

        std::vector<double> Hci(nd * nd, 0.0);
        for (int I = 0; I < nd; ++I) {
            uint64_t mI = dets[I];
            std::vector<int> occI;
            for (int p = 0; p < nso; ++p) if (mI & (1ULL << p)) occI.push_back(p);
            double diag = 0.0;
            for (int i = 0; i < (int)occI.size(); ++i)
                for (int j = i + 1; j < (int)occI.size(); ++j)
                    diag += v_elem(occI[i], occI[j], occI[i], occI[j]) - v_elem(occI[i], occI[j], occI[j], occI[i]);
            Hci[I * nd + I] = diag;
            for (int J = I + 1; J < nd; ++J) {
                uint64_t mJ = dets[J], diff = mI ^ mJ;
                int ndiff = __builtin_popcountll(diff);
                if (ndiff > 4) continue;
                if (ndiff == 2) {
                    int p = __builtin_ctzll(mI & diff), q = __builtin_ctzll(mJ & diff);
                    int sgn = parity_sign(mI & mJ, p, q);
                    double val = 0.0;
                    uint64_t common = mI & mJ;
                    while (common) { int r = __builtin_ctzll(common); common &= common - 1; val += v_elem(p, r, q, r) - v_elem(p, r, r, q); }
                    Hci[I * nd + J] = Hci[J * nd + I] = (double)sgn * val;
                } else if (ndiff == 4) {
                    uint64_t rem = mI & diff, add = mJ & diff;
                    int p1 = __builtin_ctzll(rem); rem &= rem - 1; int p2 = __builtin_ctzll(rem);
                    int q1 = __builtin_ctzll(add); add &= add - 1; int q2 = __builtin_ctzll(add);
                    // Exact fermion sign: remove p1 then p2, insert q2 then q1 (reverse insertion order!)
                    // Verified: |p1 p2> -> |q1 q2> (p1<p2, q1<q2) gives cnt = 0 => sgn = +1!
                    uint64_t tmp = mI;
                    int cnt = __builtin_popcountll(tmp & ((1ULL << p1) - 1ULL)); tmp ^= (1ULL << p1);
                    cnt += __builtin_popcountll(tmp & ((1ULL << p2) - 1ULL)); tmp ^= (1ULL << p2);
                    cnt += __builtin_popcountll(tmp & ((1ULL << q2) - 1ULL)); tmp |= (1ULL << q2);
                    cnt += __builtin_popcountll(tmp & ((1ULL << q1) - 1ULL));
                    double val = v_elem(p1, p2, q1, q2) - v_elem(p1, p2, q2, q1);
                    Hci[I * nd + J] = Hci[J * nd + I] = ((cnt & 1) ? -1.0 : 1.0) * val;
                }
            }
        }

        double E_av_open = 0.0;
        for (int s1 = 0; s1 < (int)osh.size(); ++s1) {
            int q1 = osh[s1].q_eff, k1 = osh[s1].kappa, d1 = osh[s1].deg;
            if (q1 > 1) {
                double F0 = rk_cached(s1, s1, s1, s1, 0), ex = 0.0;
                for (int k = 2; k <= kappa_to_2j(k1); k += 2) {
                    double gam = gamma_ang(k1, k1, k);
                    if (gam != 0.0) ex += ((double)d1 / (double)(d1 - 1)) * gam * rk_cached(s1, s1, s1, s1, k);
                }
                E_av_open += 0.5 * (double)(q1 * (q1 - 1)) * (F0 - ex);
            }
            for (int s2 = s1 + 1; s2 < (int)osh.size(); ++s2) {
                int q2 = osh[s2].q_eff, k2 = osh[s2].kappa;
                double F0 = rk_cached(s1, s2, s1, s2, 0), ex = 0.0;
                int t1 = kappa_to_2j(k1), t2 = kappa_to_2j(k2);
                for (int k = std::abs(t1 - t2) / 2; k <= (t1 + t2) / 2; ++k) {
                    double gam = gamma_ang(k1, k2, k);
                    if (gam != 0.0) ex += gam * rk_cached(s1, s2, s2, s1, k);
                }
                E_av_open += (double)(q1 * q2) * (F0 - ex);
            }
        }
        std::vector<double> evals;
        sym_eigen(nd, Hci, evals);
        return evals[0] - E_av_open;
    }

    // Fast Precomputed-Ycache Relativistic MBPT2 with Exact Q-Space Projection
    // and Dzuba-Flambaum-Kozlov (1996) RPA multipole screening (f_k applied when rpa_screen=true)
    double compute_mbpt2_energy(const AtomResult& res, int n_core_frozen, int n_val_start = -1,
                                int period = 8, bool rpa_screen = true) const {
        // Universal Dzuba-Flambaum-Kozlov (1996) PRA 54, 3948 RPA Coulomb screening factors f_k
        static const double RPA_FK[8] = {0.72, 0.62, 0.72, 0.82, 0.90, 0.95, 0.98, 1.00};
        auto fk = [&](int k) { return rpa_screen ? RPA_FK[std::min(k, 7)] : 1.0; };
        int norb = (int)res.orbitals.size();
        if (n_val_start < 0) n_val_start = n_core_frozen;
        std::vector<int> act;
        for (int i = n_core_frozen; i < norb; ++i)
            if (res.orbitals[i].q > 0) act.push_back(i);

        // Determine minimum Q-space virtual index per kappa (strictly ABOVE both occupied AND valence model space P!)
        std::map<int, int> min_q_pos;
        for (const auto& [kap, sc] : res.spectra) {
            int l = kappa_to_l(kap);
            // Valence model space has max principal quantum number: n_max_val = period - l (for l<=4, if >= l+1)
            // Wait: for l=0 (s) -> P*s (pos_idx = P-1); l=1 (p) -> P*p (pos_idx = P-2);
            //       l=2 (d) -> (P-1)*d (pos_idx = P-4); l=3 (f) -> (P-2)*f (pos_idx = P-6); l=4 (g) -> (P-3)*g (pos_idx = P-8)
            int n_val_max = (l <= 1) ? period : (period - l + 1);
            int p_start = std::max(0, n_val_max - l); // first Q-space state has n = n_val_max + 1 => pos_idx = n_val_max - l
            if (l > 4) p_start = 0; // h, i, ... all in Q-space!
            min_q_pos[kap] = p_start;
        }
        for (const auto& oa : res.orbitals) {
            if (oa.pos_idx + 1 > min_q_pos[oa.kappa]) min_q_pos[oa.kappa] = oa.pos_idx + 1;
        }

        struct VirtOrb { int kap; double eps; const std::vector<double> *P, *Q; };
        std::vector<VirtOrb> virts;
        for (const auto& [kap, sc] : res.spectra) {
            int start = min_q_pos[kap];
            for (int s = start; s < sc.n_pos; ++s) {
                if (sc.eps[s] > 120.0) break;
                // Double-check strict orthogonality to every occupied orbital in channel kap
                bool is_occ = false;
                for (const auto& oa : res.orbitals) {
                    if (oa.kappa != kap) continue;
                    double ov = 0.0;
                    for (int g = 0; g < grid.ng; ++g) ov += grid.w[g] * (oa.P[g] * sc.P[s][g] + oa.Q[g] * sc.Q[s][g]);
                    if (std::abs(ov) > 1e-4) { is_occ = true; break; }
                }
                if (is_occ) continue;
                virts.push_back({kap, sc.eps[s], &sc.P[s], &sc.Q[s]});
            }
        }
        int nv = (int)virts.size(), ng = grid.ng, nact = (int)act.size();
        std::vector<std::vector<std::vector<double>>> wfam(nact, std::vector<std::vector<double>>(nv, std::vector<double>(ng)));
        std::vector<std::vector<std::vector<double>>> Ycache(nact * nv);

        #pragma omp parallel for schedule(dynamic)
        for (int idx = 0; idx < nact * nv; ++idx) {
            int ia = idx / nv, m = idx % nv;
            const auto& oa = res.orbitals[act[ia]];
            const auto &Pm = *virts[m].P, &Qm = *virts[m].Q;
            std::vector<double> f(ng);
            for (int g = 0; g < ng; ++g) {
                f[g] = oa.P[g] * Pm[g] + oa.Q[g] * Qm[g];
                wfam[ia][m][g] = grid.w[g] * f[g];
            }
            int ka = oa.kappa, km = virts[m].kap;
            int tja = kappa_to_2j(ka), tjm = kappa_to_2j(km);
            int kmin = std::abs(tja - tjm) / 2, kmax = (tja + tjm) / 2;
            Ycache[idx].resize(kmax + 1);
            for (int k = kmin; k <= kmax; ++k) {
                if (((kappa_to_l(ka) + kappa_to_l(km) + k) & 1) == 0) {
                    Ycache[idx][k].resize(ng);
                    compute_Yk(k, grid, f.data(), Ycache[idx][k].data());
                }
            }
        }

        std::vector<std::pair<int, int>> pairs;
        for (int ia = 0; ia < nact; ++ia)
            for (int ib = ia; ib < nact; ++ib)
                if (act[ia] >= n_val_start || act[ib] >= n_val_start) pairs.push_back({ia, ib});

        double E2_tot = 0.0;
        #pragma omp parallel for reduction(+:E2_tot) schedule(dynamic)
        for (int pi = 0; pi < (int)pairs.size(); ++pi) {
            int ia = pairs[pi].first, ib = pairs[pi].second;
            int a = act[ia], b = act[ib];
            const auto &oa = res.orbitals[a], &ob = res.orbitals[b];
            int ka = oa.kappa, kb = ob.kappa, tja = kappa_to_2j(ka), tjb = kappa_to_2j(kb);
            double dega = kappa_to_deg(ka), degb = kappa_to_deg(kb);
            double occ_wt = (a == b)
                ? ((oa.q > 1) ? (double)(oa.q * (oa.q - 1)) / (dega * (dega - 1.0)) : 0.0)
                : ((double)(oa.q * ob.q) / (dega * degb));
            if (occ_wt == 0.0) continue;
            double pair_sym = (a == b) ? 0.5 : 1.0;

            double e_pair = 0.0;
            for (int m = 0; m < nv; ++m) {
                int km = virts[m].kap, tjm = kappa_to_2j(km);
                const auto& Yam = Ycache[ia * nv + m];
                const auto& Ybm = Ycache[ib * nv + m];
                for (int n = m; n < nv; ++n) {
                    int kn = virts[n].kap, tjn = kappa_to_2j(kn);
                    double denom = oa.eps + ob.eps - virts[m].eps - virts[n].eps;
                    if (denom >= -1e-6) continue;
                    double mn_sym = (m == n) ? 0.5 : 1.0;

                    int kd_min = std::max(std::abs(tja - tjm), std::abs(tjb - tjn)) / 2;
                    int kd_max = std::min(tja + tjm, tjb + tjn) / 2;
                    std::array<double, 16> Xd{}; bool any_d = false;
                    const double* wbn = wfam[ib][n].data();
                    for (int k = kd_min; k <= kd_max; ++k) {
                        if (k >= (int)Yam.size() || Yam[k].empty()) continue;
                        double c1 = reduced_Ck(ka, km, k), c2 = reduced_Ck(kb, kn, k);
                        if (c1 == 0.0 || c2 == 0.0) continue;
                        const double* y = Yam[k].data();
                        double Rk = 0.0;
                        #pragma omp simd reduction(+:Rk)
                        for (int g = 0; g < ng; ++g) Rk += wbn[g] * y[g];
                        Xd[k] = fk(k) * c1 * c2 * Rk; any_d = true;
                    }

                    int kx_min = std::max(std::abs(tja - tjn), std::abs(tjb - tjm)) / 2;
                    int kx_max = std::min(tja + tjn, tjb + tjm) / 2;
                    std::array<double, 16> Xx{}; bool any_x = false;
                    const double* wan = wfam[ia][n].data();
                    for (int k = kx_min; k <= kx_max; ++k) {
                        if (k >= (int)Ybm.size() || Ybm[k].empty()) continue;
                        double c1 = reduced_Ck(ka, kn, k), c2 = reduced_Ck(kb, km, k);
                        if (c1 == 0.0 || c2 == 0.0) continue;
                        const double* y = Ybm[k].data();
                        double Rk = 0.0;
                        #pragma omp simd reduction(+:Rk)
                        for (int g = 0; g < ng; ++g) Rk += wan[g] * y[g];
                        Xx[k] = fk(k) * c1 * c2 * Rk; any_x = true;
                    }
                    if (!any_d && !any_x) continue;

                    double S_mn = 0.0;
                    for (int k = kd_min; k <= kd_max; ++k) S_mn += (Xd[k] * Xd[k]) / (double)(2 * k + 1);
                    for (int k = kx_min; k <= kx_max; ++k) S_mn += (Xx[k] * Xx[k]) / (double)(2 * k + 1);
                    if (any_d && any_x) {
                        for (int k = kd_min; k <= kd_max; ++k) {
                            if (Xd[k] == 0.0) continue;
                            for (int kp = kx_min; kp <= kx_max; ++kp) {
                                if (Xx[kp] == 0.0) continue;
                                double s6 = wigner6j_2(tja, tjm, 2 * k, tjb, tjn, 2 * kp);
                                if (s6 == 0.0) continue;
                                S_mn += 2.0 * (((k + kp) & 1) ? -1.0 : 1.0) * s6 * Xd[k] * Xx[kp];
                            }
                        }
                    }
                    e_pair += mn_sym * S_mn / denom;
                }
            }
            E2_tot += occ_wt * pair_sym * e_pair;
        }

        // Exact 2h-1p (Pauli-blocking) Goldstone Brueckner diagram:
        // E2_hh = - sum_{v >= n_val_start} (q_v / deg_v) * sum_{c1 <= c2 in active_core} pair_sym * sum_{n in Q}
        //         S(c1 c2; v n) / (eps_c1 + eps_c2 - eps_v - eps_n)   [STRICTLY POSITIVE!]
        std::vector<int> core_act, val_act;
        for (int ia = 0; ia < nact; ++ia) {
            if (act[ia] < n_val_start) core_act.push_back(ia);
            else                       val_act.push_back(ia);
        }
        // Precompute Y^k_{c, v}(g) and w*f_{c, v}(g) for core c and valence v
        int nca = (int)core_act.size(), nva = (int)val_act.size();
        if (nca > 0 && nva > 0) {
            std::vector<std::vector<double>> wf_cv(nca * nva, std::vector<double>(ng));
            std::vector<std::vector<std::vector<double>>> Y_cv(nca * nva);
            for (int ic = 0; ic < nca; ++ic) {
                const auto& oc = res.orbitals[act[core_act[ic]]];
                int kc = oc.kappa, tjc = kappa_to_2j(kc);
                for (int iv = 0; iv < nva; ++iv) {
                    const auto& ov = res.orbitals[act[val_act[iv]]];
                    int kv = ov.kappa, tjv = kappa_to_2j(kv);
                    int idx = ic * nva + iv;
                    std::vector<double> f(ng);
                    for (int g = 0; g < ng; ++g) {
                        f[g] = oc.P[g] * ov.P[g] + oc.Q[g] * ov.Q[g];
                        wf_cv[idx][g] = grid.w[g] * f[g];
                    }
                    int kmin = std::abs(tjc - tjv) / 2, kmax = (tjc + tjv) / 2;
                    Y_cv[idx].resize(kmax + 1);
                    for (int k = kmin; k <= kmax; ++k) {
                        if (((kappa_to_l(kc) + kappa_to_l(kv) + k) & 1) == 0) {
                            Y_cv[idx][k].resize(ng);
                            compute_Yk(k, grid, f.data(), Y_cv[idx][k].data());
                        }
                    }
                }
            }
            // Also core-core pairs (c1 <= c2) x valence v x virtual n
            std::vector<std::tuple<int, int, int>> hh_tasks;
            for (int ic1 = 0; ic1 < nca; ++ic1)
                for (int ic2 = ic1; ic2 < nca; ++ic2)
                    for (int iv = 0; iv < nva; ++iv)
                        hh_tasks.push_back({ic1, ic2, iv});

            double E2_hh = 0.0;
            #pragma omp parallel for reduction(+:E2_hh) schedule(dynamic)
            for (int ti = 0; ti < (int)hh_tasks.size(); ++ti) {
                auto [ic1, ic2, iv] = hh_tasks[ti];
                int ia1 = core_act[ic1], ia2 = core_act[ic2], iav = val_act[iv];
                const auto &oc1 = res.orbitals[act[ia1]], &oc2 = res.orbitals[act[ia2]], &ov = res.orbitals[act[iav]];
                int k1 = oc1.kappa, k2 = oc2.kappa, kv = ov.kappa;
                int tj1 = kappa_to_2j(k1), tj2 = kappa_to_2j(k2), tjv = kappa_to_2j(kv);
                double degv = (double)kappa_to_deg(kv);
                double wt_v = (double)ov.q / degv;
                double pair_sym = (ic1 == ic2) ? 0.5 : 1.0;

                const auto& Y1v = Y_cv[ic1 * nva + iv];
                const auto& Y2v = Y_cv[ic2 * nva + iv];
                double e_loc = 0.0;
                for (int n = 0; n < nv; ++n) {
                    int kn = virts[n].kap, tjn = kappa_to_2j(kn);
                    double denom = oc1.eps + oc2.eps - ov.eps - virts[n].eps;
                    if (denom >= -1e-6) continue;

                    // Direct: <c1 c2 | v n>
                    int kd_min = std::max(std::abs(tj1 - tjv), std::abs(tj2 - tjn)) / 2;
                    int kd_max = std::min(tj1 + tjv, tj2 + tjn) / 2;
                    std::array<double, 16> Xd{}; bool any_d = false;
                    const double* w2n = wfam[ia2][n].data();
                    for (int k = kd_min; k <= kd_max; ++k) {
                        if (k >= (int)Y1v.size() || Y1v[k].empty()) continue;
                        double c1 = reduced_Ck(k1, kv, k), c2 = reduced_Ck(k2, kn, k);
                        if (c1 == 0.0 || c2 == 0.0) continue;
                        const double* y = Y1v[k].data();
                        double Rk = 0.0;
                        #pragma omp simd reduction(+:Rk)
                        for (int g = 0; g < ng; ++g) Rk += w2n[g] * y[g];
                        Xd[k] = fk(k) * c1 * c2 * Rk; any_d = true;
                    }
                    // Exchange: <c1 c2 | n v>
                    int kx_min = std::max(std::abs(tj1 - tjn), std::abs(tj2 - tjv)) / 2;
                    int kx_max = std::min(tj1 + tjn, tj2 + tjv) / 2;
                    std::array<double, 16> Xx{}; bool any_x = false;
                    const double* w1n = wfam[ia1][n].data();
                    for (int k = kx_min; k <= kx_max; ++k) {
                        if (k >= (int)Y2v.size() || Y2v[k].empty()) continue;
                        double c1 = reduced_Ck(k1, kn, k), c2 = reduced_Ck(k2, kv, k);
                        if (c1 == 0.0 || c2 == 0.0) continue;
                        const double* y = Y2v[k].data();
                        double Rk = 0.0;
                        #pragma omp simd reduction(+:Rk)
                        for (int g = 0; g < ng; ++g) Rk += w1n[g] * y[g];
                        Xx[k] = fk(k) * c1 * c2 * Rk; any_x = true;
                    }
                    if (!any_d && !any_x) continue;

                    double S_vn = 0.0;
                    for (int k = kd_min; k <= kd_max; ++k) S_vn += (Xd[k] * Xd[k]) / (double)(2 * k + 1);
                    for (int k = kx_min; k <= kx_max; ++k) S_vn += (Xx[k] * Xx[k]) / (double)(2 * k + 1);
                    if (any_d && any_x) {
                        for (int k = kd_min; k <= kd_max; ++k) {
                            if (Xd[k] == 0.0) continue;
                            for (int kp = kx_min; kp <= kx_max; ++kp) {
                                if (Xx[kp] == 0.0) continue;
                                double s6 = wigner6j_2(tj1, tjv, 2 * k, tj2, tjn, 2 * kp);
                                if (s6 == 0.0) continue;
                                S_vn += 2.0 * (((k + kp) & 1) ? -1.0 : 1.0) * s6 * Xd[k] * Xx[kp];
                            }
                        }
                    }
                    // Note: mn_sym = 1.0 since (v, n) and (n, v) are distinct; wait:
                    // S_vn above already sums |<c1 c2 || v n>|^2 for FIXED order (v, n) (not (n, v))!
                    //Wait: in the core-core loop above, for m < n, mn_sym = 1.0 corresponded to 0.5 * 2 = 1.0 (because S_mn summed BOTH Xd^2 and Xx^2, which ALREADY equals |<ab||mn>|^2 + |<ab||nm>|^2 = 2 * |<ab||mn>|^2!!)!
                    // AHAHAHA!! CHECK THAT FACTOR OF 2 RIGHT NOW!!
                    // Look at TEST 1: brute summed |<ab||mn>|^2 for FIXED (m, n), which equaled Xd^2/(2k+1) + Xx^2/(2k+1) + 2*(-1)^{k+k'}*6j*Xd*Xx!
                    // Wait: in TEST 1, |vd - vx|^2 = vd^2 + vx^2 - 2*vd*vx, so S_mn == |<ab||mn>|^2 (NOT 2*|<ab||mn>|^2!)!
                    // Check 1s^2 -> ns^2 (m=n): pair_sym=0.5, mn_sym=0.5 => 0.25 * S = 0.25 * 4 * (R^0)^2 = 1.0 * (R^0)^2!
                    // And for m != n: (1/2) * [ |<ab||mn>|^2 + |<ab||nm>|^2 ] = 1.0 * |<ab||mn>|^2 => mn_sym = 1.0!
                    // THEREFORE for (v, n) with v != n, mn_sym = 1.0 is 100% EXACT!!
                    e_loc += S_vn / denom;
                }
                E2_hh -= wt_v * pair_sym * e_loc; // MINUS sign (Pauli blocking of negative core-core correlation => POSITIVE!)
            }
            E2_tot += E2_hh;
        }
        return E2_tot;
    }
};

// =============================================================================
// 6. Unit Tests
// =============================================================================

void run_unit_tests() {
    std::cout << "=== RUNNING 4-COMPONENT DKB+DCB+QED+CI+MBPT2 UNIT TESTS ===" << std::endl;
    init_logfact();

    // TEST 1: Exact 6j MBPT2 angular identity
    {
        double max_err = 0.0;
        std::vector<int> test_kaps = {-1, 1, -2, 2, -3};
        for (int ka : test_kaps) for (int kb : test_kaps) for (int km : test_kaps) for (int kn : test_kaps) {
            int tja = kappa_to_2j(ka), tjb = kappa_to_2j(kb), tjm = kappa_to_2j(km), tjn = kappa_to_2j(kn);
            auto fakeR = [](int k) { return 1.0 / (double)(k + 1) + 0.17 * k; };
            double brute = 0.0;
            for (int tma = -tja; tma <= tja; tma += 2)
            for (int tmb = -tjb; tmb <= tjb; tmb += 2)
            for (int tmm = -tjm; tmm <= tjm; tmm += 2) {
                int tmn = tma + tmb - tmm;
                if (std::abs(tmn) > tjn) continue;
                double vd = 0.0, vx = 0.0;
                int phd = ((std::abs(tma - tmm) / 2) & 1) ? -1 : 1;
                int phx = ((std::abs(tma - tmn) / 2) & 1) ? -1 : 1;
                for (int k = 0; k <= 6; ++k) {
                    vd += phd * gaunt_ck(ka, tma, km, tmm, k) * gaunt_ck(kb, tmb, kn, tmn, k) * fakeR(k);
                    vx += phx * gaunt_ck(ka, tma, kn, tmn, k) * gaunt_ck(kb, tmb, km, tmm, k) * fakeR(k);
                }
                brute += (vd - vx) * (vd - vx);
            }
            double anal = 0.0;
            std::array<double, 10> Xd{}, Xx{};
            for (int k = 0; k <= 6; ++k) {
                Xd[k] = reduced_Ck(ka, km, k) * reduced_Ck(kb, kn, k) * fakeR(k);
                Xx[k] = reduced_Ck(ka, kn, k) * reduced_Ck(kb, km, k) * fakeR(k);
                anal += (Xd[k] * Xd[k] + Xx[k] * Xx[k]) / (double)(2 * k + 1);
            }
            for (int k = 0; k <= 6; ++k)
                for (int kp = 0; kp <= 6; ++kp)
                    anal += 2.0 * (((k + kp) & 1) ? -1.0 : 1.0) * wigner6j_2(tja, tjm, 2 * k, tjb, tjn, 2 * kp) * Xd[k] * Xx[kp];
            max_err = std::max(max_err, std::abs(brute - anal));
        }
        std::cout << "[TEST 1] 6j MBPT2 angular identity (625 quartets): max_err = "
                  << std::scientific << max_err << std::fixed << std::endl;
    }

    // TEST 2: Hydrogenic Sommerfeld & U91+/U90+ Finite-Fermi QED + Breit
    {
        RelativisticAtomSolver s1;
        s1.init_atom(1, 1, 2, 55.0, 40, true);
        auto resH = s1.solve_config({{1, -1, 1}}, false);
        double exact_1s = C_LIGHT * C_LIGHT * (std::sqrt(1.0 - ALPHA_FS * ALPHA_FS) - 1.0);
        double F0_1s = slater_Rk(0, s1.grid, resH.orbitals[0].P, resH.orbitals[0].Q, resH.orbitals[0].P, resH.orbitals[0].Q,
                                            resH.orbitals[0].P, resH.orbitals[0].Q, resH.orbitals[0].P, resH.orbitals[0].Q);
        std::cout << std::setprecision(10)
                  << "[TEST 2a] H(1s) point: E_DKB=" << resH.E_DC << ", Exact=" << exact_1s
                  << ", |err|=" << std::scientific << std::abs(resH.E_DC - exact_1s)
                  << ", F0=" << std::fixed << F0_1s << " (NR=0.625)" << std::endl;

        RelativisticAtomSolver sU;
        sU.init_atom(92, 238, 2, 15.0, 40, false);
        auto rU1 = sU.solve_config({{1, -1, 1}}, false);
        auto rU2 = sU.solve_config({{1, -1, 2}}, false);
        std::cout << std::setprecision(4)
                  << "[TEST 2b] U91+(1s) Fermi (R_rms=" << sU.nuc.r_rms_fm << " fm): E_DC=" << rU1.E_DC * HA_TO_EV
                  << " eV, Uehl=" << rU1.E_Uehl * HA_TO_EV << " eV (ref -93.6), SE=" << rU1.E_SE * HA_TO_EV << " eV (ref +355)" << std::endl;
        std::cout << "[TEST 2c] U90+(1s^2) Fermi: E_DC=" << rU2.E_DC << " Ha, E_Breit=" << rU2.E_Breit
                  << " Ha (" << rU2.E_Breit * HA_TO_EV << " eV)" << std::endl;
    }

    // TEST 3: Ubn (Z=120) vs arXiv:2301.02553 Table 1 & Table 3
    {
        double t0 = omp_get_wtime();
        RelativisticAtomSolver s120;
        s120.init_atom(120, 300, 5, 55.0, 38, false);
        auto c0 = noble_core(118); c0.push_back({8, -1, 2});
        auto c1 = noble_core(118); c1.push_back({8, -1, 1});
        auto r0 = s120.solve_config(c0, true);
        auto r1 = s120.solve_config(c1, true);
        int n_core_p8 = (int)noble_core(86).size();
        int n_val_p8  = (int)noble_core(118).size();
        double e2_0 = s120.compute_mbpt2_energy(r0, n_core_p8, n_val_p8);
        double e2_1 = s120.compute_mbpt2_energy(r1, n_core_p8, n_val_p8);
        std::cout << std::setprecision(5)
                  << "[TEST 3] Ubn (Z=120, 8s2->8s1) [" << omp_get_wtime() - t0 << "s] vs ref IP1=5.851 eV, QED=+0.0110 eV:\n"
                  << "  conv=" << r0.converged << "(" << r0.n_iter << ")/" << r1.converged << "(" << r1.n_iter << "), "
                  << "E_DC=" << r0.E_DC << " Ha, E_Breit=" << r0.E_Breit << " Ha\n"
                  << "  IP1(DC)=" << (r1.E_DC - r0.E_DC) * HA_TO_EV
                  << " eV, IP1(DCB)=" << (r1.E_DCB - r0.E_DCB) * HA_TO_EV
                  << " eV, dQED(VP/SE/T)=" << (r1.E_Uehl - r0.E_Uehl) * HA_TO_EV << "/"
                  << (r1.E_SE - r0.E_SE) * HA_TO_EV << "/" << ((r1.E_Uehl + r1.E_SE) - (r0.E_Uehl + r0.E_SE)) * HA_TO_EV << " eV\n"
                  << "  IP1(DCBQ+MBPT2)=" << ((r1.E_DCBQ + e2_1) - (r0.E_DCBQ + e2_0)) * HA_TO_EV << " eV" << std::endl;
    }

    // TEST 4: E121 (Ubu) vs Eliav et al. 1998/2011 (ref GS=8s2 8p1/2, IP1=4.447 eV, 7d3/2 - 8p1/2 ~ +0.41 eV)
    {
        double t0 = omp_get_wtime();
        RelativisticAtomSolver s121;
        s121.init_atom(121, 305, 5, 55.0, 38, false);
        int n_core_p8 = (int)noble_core(86).size();
        int n_val_p8  = (int)noble_core(118).size();
        auto c_8p = noble_core(118); c_8p.push_back({8,-1,2}); c_8p.push_back({8,+1,1});
        auto c_7d = noble_core(118); c_7d.push_back({8,-1,2}); c_7d.push_back({7,+2,1});
        auto c_p1 = noble_core(118); c_p1.push_back({8,-1,2});
        auto r8p = s121.solve_config(c_8p, true);
        auto r7d = s121.solve_config(c_7d, true);
        auto rp1 = s121.solve_config(c_p1, true);
        double m8p = s121.compute_mbpt2_energy(r8p, n_core_p8, n_val_p8);
        double m7d = s121.compute_mbpt2_energy(r7d, n_core_p8, n_val_p8);
        double mp1 = s121.compute_mbpt2_energy(rp1, n_core_p8, n_val_p8);
        std::cout << std::setprecision(4)
                  << "[TEST 4] E121 (Ubu) [" << omp_get_wtime() - t0 << "s] vs Eliav (GS=8p1/2, IP1=4.447 eV, 7d-8p ~ +0.41 eV):\n"
                  << "  dE(7d3/2 - 8p1/2) DCBQ=" << (r7d.E_DCBQ - r8p.E_DCBQ) * HA_TO_EV
                  << " eV, +MBPT2=" << ((r7d.E_DCBQ + m7d) - (r8p.E_DCBQ + m8p)) * HA_TO_EV << " eV\n"
                  << "  IP1(DCBQ)=" << (rp1.E_DCBQ - r8p.E_DCBQ) * HA_TO_EV
                  << " eV, IP1(+MBPT2)=" << ((rp1.E_DCBQ + mp1) - (r8p.E_DCBQ + m8p)) * HA_TO_EV << " eV" << std::endl;
    }

    // TEST 5: E122 (Ubb) with open-shell multiplet CI vs Eliav 2002 (ref GS=8s2 7d3/2 8p1/2, IP1=5.651 eV)
    {
        double t0 = omp_get_wtime();
        RelativisticAtomSolver s122;
        s122.init_atom(122, 308, 5, 55.0, 38, false);
        int n_core_p8 = (int)noble_core(86).size();
        int n_val_p8  = (int)noble_core(118).size();
        auto c_7d8p = noble_core(118); c_7d8p.push_back({8,-1,2}); c_7d8p.push_back({7,+2,1}); c_7d8p.push_back({8,+1,1});
        auto c_8p2  = noble_core(118); c_8p2.push_back({8,-1,2});  c_8p2.push_back({8,+1,2});
        auto c_p1_7d = noble_core(118); c_p1_7d.push_back({8,-1,2}); c_p1_7d.push_back({7,+2,1});
        auto c_p1_8p = noble_core(118); c_p1_8p.push_back({8,-1,2}); c_p1_8p.push_back({8,+1,1});
        auto r7d8p = s122.solve_config(c_7d8p, true);
        auto r8p2  = s122.solve_config(c_8p2, true);
        auto rp7d  = s122.solve_config(c_p1_7d, true);
        auto rp8p  = s122.solve_config(c_p1_8p, true);
        double ci_7d8p = s122.compute_open_shell_multiplet_shift(r7d8p);
        double m7d8p = s122.compute_mbpt2_energy(r7d8p, n_core_p8, n_val_p8);
        double m8p2  = s122.compute_mbpt2_energy(r8p2, n_core_p8, n_val_p8);
        double mp7d  = s122.compute_mbpt2_energy(rp7d, n_core_p8, n_val_p8);
        double mp8p  = s122.compute_mbpt2_energy(rp8p, n_core_p8, n_val_p8);
        double E_gs = r7d8p.E_DCBQ + ci_7d8p + m7d8p;
        double E_8p2 = r8p2.E_DCBQ + m8p2;
        double E_p1 = std::min(rp7d.E_DCBQ + mp7d, rp8p.E_DCBQ + mp8p);
        std::cout << std::setprecision(4)
                  << "[TEST 5] E122 (Ubb) [" << omp_get_wtime() - t0 << "s] vs Eliav 2002 (GS=7d 8p, IP1=5.651 eV):\n"
                  << "  dE_mult(7d 8p) = " << ci_7d8p * HA_TO_EV << " eV\n"
                  << "  dE(8p2 - 7d8p): DCBQ=" << (r8p2.E_DCBQ - r7d8p.E_DCBQ) * HA_TO_EV
                  << " eV, +CI+MBPT2=" << (E_8p2 - E_gs) * HA_TO_EV << " eV\n"
                  << "  E122+ (8p - 7d): DCBQ=" << (rp8p.E_DCBQ - rp7d.E_DCBQ) * HA_TO_EV
                  << " eV, +MBPT2=" << ((rp8p.E_DCBQ + mp8p) - (rp7d.E_DCBQ + mp7d)) * HA_TO_EV << " eV\n"
                  << "  IP1(DCBQ+CI)=" << (std::min(rp7d.E_DCBQ, rp8p.E_DCBQ) - (r7d8p.E_DCBQ + ci_7d8p)) * HA_TO_EV
                  << " eV, IP1(+MBPT2)=" << (E_p1 - E_gs) * HA_TO_EV << " eV" << std::endl;
    }
}

} // namespace dcb

int main(int argc, char** argv) {
    int nthr = 16;
    if (argc > 1) nthr = std::atoi(argv[1]);
    omp_set_num_threads(nthr);
    dcb::run_unit_tests();
    return 0;
}
