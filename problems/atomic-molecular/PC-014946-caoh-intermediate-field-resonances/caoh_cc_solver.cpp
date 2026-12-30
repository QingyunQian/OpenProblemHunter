// SPDX-License-Identifier: Apache-2.0
// Close-coupling Manolopoulos (1986) log-derivative quantum scattering solver
// for identical bosonic CaOH(X^2 Sigma^+ (010), N=1) molecules (PC-014946).
#include <array>
#include <tuple>
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <map>
#include <omp.h>
#include <sstream>
#include <string>
#include <vector>

using cdouble = std::complex<double>;


#ifdef USE_SCIPY_BLAS
#define LAP_DSYEVD scipy_dsyevd_
#define LAP_DSYTRF scipy_dsytrf_
#define LAP_DSYTRI scipy_dsytri_
#define LAP_ZSYTRF scipy_zsytrf_
#define LAP_ZSYTRI scipy_zsytri_
#define LAP_ZGETRF scipy_zgetrf_
#define LAP_ZGETRS scipy_zgetrs_
#define LAP_ZGETRI scipy_zgetri_
#define LAP_ZGEMM  scipy_zgemm_
#else
#define LAP_DSYEVD dsyevd_
#define LAP_DSYTRF dsytrf_
#define LAP_DSYTRI dsytri_
#define LAP_ZSYTRF zsytrf_
#define LAP_ZSYTRI zsytri_
#define LAP_ZGETRF zgetrf_
#define LAP_ZGETRS zgetrs_
#define LAP_ZGETRI zgetri_
#define LAP_ZGEMM  zgemm_
#endif

extern "C" {
void LAP_DSYEVD(const char* jobz, const char* uplo, const int* n, double* a, const int* lda,
                   double* w, double* work, const int* lwork, int* iwork, const int* liwork, int* info);
void LAP_ZSYTRF(const char* uplo, const int* n, cdouble* a, const int* lda, int* ipiv,
                   cdouble* work, const int* lwork, int* info);
void LAP_ZSYTRI(const char* uplo, const int* n, cdouble* a, const int* lda, int* ipiv,
                   cdouble* work, int* info);
void LAP_ZGETRF(const int* m, const int* n, cdouble* a, const int* lda, int* ipiv, int* info);
void LAP_ZGETRS(const char* trans, const int* n, const int* nrhs, const cdouble* a, const int* lda,
                   const int* ipiv, cdouble* b, const int* ldb, int* info);
void LAP_ZGETRI(const int* n, cdouble* a, const int* lda, const int* ipiv,
                   cdouble* work, const int* lwork, int* info);
void LAP_ZGEMM(const char* transa, const char* transb, const int* m, const int* n, const int* k,
                  const cdouble* alpha, const cdouble* a, const int* lda, const cdouble* b, const int* ldb,
                  const cdouble* beta, cdouble* c, const int* ldc);
}

static constexpr double PI = 3.1415926535897932384626433832795;
static constexpr double EH_TO_MHZ = 6.579683920502e9;
static constexpr double EH_TO_UK = 3.1577502480407e11;
static constexpr double KB_MK_TO_MHZ = 20.836619123327574;
static constexpr double DEBYE_TO_AU = 0.393430307;
static constexpr double DEBYE_VCM_TO_MHZ = 0.5034116567542709;
static constexpr double AMU_TO_ME = 1822.888486209;
static constexpr double AU_RATE_TO_CM3_S = 6.12621891e-9;
static constexpr double G_S_MUB_MHZ_G = 2.80249514242;

static constexpr double D_DIPOLE_DEBYE = 1.465;
static constexpr double D_DIPOLE_AU = D_DIPOLE_DEBYE * DEBYE_TO_AU;
static constexpr double GAMMA_SR_MHZ = 35.5;
static constexpr double Q_ELL_MHZ = 21.5;
static constexpr double B_F_MHZ = 2.45;
static constexpr double C_DIP_MHZ = 2.6;
static constexpr double ALPHA_PAR = 142.6;
static constexpr double ALPHA_PERP = 234.6;
static constexpr double ALPHA0 = (ALPHA_PAR + 2.0 * ALPHA_PERP) / 3.0;
static constexpr double ALPHA2 = (2.0 / 3.0) * (ALPHA_PAR - ALPHA_PERP);
static constexpr double RATIO_A2_A0 = ALPHA2 / ALPHA0;
static constexpr double MASS_CAOH_AMU = 56.965331;
static constexpr double MU_AU = 0.5 * MASS_CAOH_AMU * AMU_TO_ME;

static double FACT[64];
static void init_fact() {
    FACT[0] = 1.0;
    for (int i = 1; i < 64; ++i) FACT[i] = FACT[i - 1] * i;
}

static double w3j_2(int j1, int j2, int j3, int m1, int m2, int m3) {
    if (m1 + m2 + m3 != 0) return 0.0;
    if (std::abs(m1) > j1 || std::abs(m2) > j2 || std::abs(m3) > j3) return 0.0;
    if (j3 < std::abs(j1 - j2) || j3 > j1 + j2) return 0.0;
    if (((j1 + j2 + j3) & 1) != 0) return 0.0;
    if (((j1 + m1) & 1) != 0 || ((j2 + m2) & 1) != 0 || ((j3 + m3) & 1) != 0) return 0.0;
    int a = (j1 + j2 - j3) / 2, b = (j1 - j2 + j3) / 2, c = (-j1 + j2 + j3) / 2, d = (j1 + j2 + j3) / 2 + 1;
    double tri = std::sqrt(FACT[a] * FACT[b] * FACT[c] / FACT[d]);
    double pref = std::sqrt(FACT[(j1 + m1) / 2] * FACT[(j1 - m1) / 2] *
                            FACT[(j2 + m2) / 2] * FACT[(j2 - m2) / 2] *
                            FACT[(j3 + m3) / 2] * FACT[(j3 - m3) / 2]);
    int tmin = std::max({0, (j2 - j3 - m1) / 2, (j1 - j3 + m2) / 2});
    int tmax = std::min({a, (j1 - m1) / 2, (j2 + m2) / 2});
    double s = 0.0;
    for (int t = tmin; t <= tmax; ++t) {
        double den = FACT[t] * FACT[(j3 - j2 + m1) / 2 + t] * FACT[(j3 - j1 - m2) / 2 + t] *
                     FACT[a - t] * FACT[(j1 - m1) / 2 - t] * FACT[(j2 + m2) / 2 - t];
        s += ((t & 1) ? -1.0 : 1.0) / den;
    }
    int ph = (j1 - j2 - m3) / 2;
    return ((ph & 1) ? -1.0 : 1.0) * tri * pref * s;
}
static inline double w3j_int(int j1, int j2, int j3, int m1, int m2, int m3) {
    return w3j_2(2 * j1, 2 * j2, 2 * j3, 2 * m1, 2 * m2, 2 * m3);
}

// Supports both with_hf = false (12 states, |ell, mN, mS2>, I=0) and with_hf = true (24 states, I=1/2)
struct MonState {
    int ell, mN, mS2, mI2; // mI2 = 0 if with_hf=false
    int m2() const { return 2 * mN + mS2 + mI2; } // 2*M_J (odd, 12-state) or 2*M_F (even, 24-state)
};

struct MonomerModel {
    bool with_hf;
    int NB;
    std::vector<MonState> basis;
    std::vector<double> H_ld, H_sr, H_IS, H_dip, Sz, Ry;
    std::vector<double> C1[3], C2[5];

    static double Ckq(int k, int q, int e1, int m1, int e2, int m2) {
        if (e1 != e2) return 0.0;
        int ph = std::abs(m1 - e1);
        return ((ph & 1) ? -1.0 : 1.0) * 3.0 * w3j_int(1, k, 1, -e1, 0, e2) * w3j_int(1, k, 1, -m1, q, m2);
    }
    static double Ssph(int q, int a2, int b2) {
        if (q == 0) return (a2 == b2) ? 0.5 * a2 : 0.0;
        if (q == 1) return (a2 == 1 && b2 == -1) ? -1.0 / std::sqrt(2.0) : 0.0;
        if (q == -1) return (a2 == -1 && b2 == 1) ? 1.0 / std::sqrt(2.0) : 0.0;
        return 0.0;
    }
    static double Nsph(int q, int a, int b) {
        if (q == 0) return (a == b) ? double(a) : 0.0;
        if (q == 1) return (a == b + 1) ? -1.0 : 0.0;
        if (q == -1) return (a == b - 1) ? 1.0 : 0.0;
        return 0.0;
    }

    explicit MonomerModel(bool hf) : with_hf(hf) {
        if (hf) {
            for (int ell : {-1, 1})
                for (int mN : {-1, 0, 1})
                    for (int mS2 : {-1, 1})
                        for (int mI2 : {-1, 1})
                            basis.push_back({ell, mN, mS2, mI2});
        } else {
            for (int ell : {-1, 1})
                for (int mN : {-1, 0, 1})
                    for (int mS2 : {-1, 1})
                        basis.push_back({ell, mN, mS2, 0});
        }
        NB = basis.size();
        H_ld.assign(NB * NB, 0.0); H_sr.assign(NB * NB, 0.0);
        H_IS.assign(NB * NB, 0.0); H_dip.assign(NB * NB, 0.0);
        Sz.assign(NB * NB, 0.0); Ry.assign(NB * NB, 0.0);
        for (int q = 0; q < 3; ++q) C1[q].assign(NB * NB, 0.0);
        for (int q = 0; q < 5; ++q) C2[q].assign(NB * NB, 0.0);

        for (int i = 0; i < NB; ++i) {
            auto [e1, n1, s1, i1] = basis[i];
            Sz[i * NB + i] = 0.5 * s1;
            for (int j = 0; j < NB; ++j) {
                auto [e2, n2, s2, i2] = basis[j];
                if (e1 == -e2 && n1 == n2 && s1 == s2 && i1 == i2) H_ld[i * NB + j] = 1.0;
                if (e1 == e2 && i1 == i2) {
                    double v = 0.0;
                    for (int q = -1; q <= 1; ++q) {
                        double sgn = (std::abs(q) & 1) ? -1.0 : 1.0;
                        v += sgn * Nsph(q, n1, n2) * Ssph(-q, s1, s2);
                        v -= e1 * sgn * Ckq(1, q, e1, n1, e2, n2) * Ssph(-q, s1, s2);
                    }
                    H_sr[i * NB + j] = v;
                }
                if (hf && e1 == e2 && n1 == n2) {
                    double v = 0.0;
                    for (int q = -1; q <= 1; ++q) {
                        double sgn = (std::abs(q) & 1) ? -1.0 : 1.0;
                        v += sgn * Ssph(q, i1, i2) * Ssph(-q, s1, s2);
                    }
                    H_IS[i * NB + j] = v;
                }
                if (hf && e1 == e2) {
                    double v = 0.0;
                    for (int p = -2; p <= 2; ++p) {
                        double c2 = Ckq(2, -p, e1, n1, e2, n2);
                        if (std::abs(c2) < 1e-15) continue;
                        double t2 = 0.0;
                        for (int q1 = -1; q1 <= 1; ++q1) {
                            int q2 = p - q1;
                            if (std::abs(q2) > 1) continue;
                            double cg = ((std::abs(p) & 1) ? -1.0 : 1.0) * std::sqrt(5.0) * w3j_int(1, 1, 2, q1, q2, -p);
                            t2 += cg * Ssph(q1, i1, i2) * Ssph(q2, s1, s2);
                        }
                        v += (std::sqrt(6.0) / 3.0) * ((std::abs(p) & 1) ? -1.0 : 1.0) * c2 * t2;
                    }
                    H_dip[i * NB + j] = v;
                }
                if (e1 == e2 && s1 == s2 && i1 == i2) {
                    for (int q = -1; q <= 1; ++q) C1[q + 1][i * NB + j] = Ckq(1, q, e1, n1, e2, n2);
                    for (int q = -2; q <= 2; ++q) C2[q + 2][i * NB + j] = Ckq(2, q, e1, n1, e2, n2);
                }
                // R_y for 24-state (integer F): R_y^2 = +1; for 12-state (half-integer J): R_y^2 = -1, but R_y1 * R_y2 has (R_y1 R_y2)^2 = +1!
                if (e2 == -e1 && n2 == -n1 && s2 == -s1 && i2 == -i1) {
                    if (hf) {
                        int mF = basis[i].m2() / 2;
                        Ry[j * NB + i] = (std::abs(mF) & 1) ? -1.0 : 1.0;
                    } else {
                        // C_{2y} |N=1,mN> |1/2,mS>: (-1)^{(1-mN) + (1/2 - mS)} = (-1)^{1-mN + (1-s1)/2}
                        int ph = (1 - n1) + (1 - s1) / 2;
                        Ry[j * NB + i] = (std::abs(ph) & 1) ? -1.0 : 1.0;
                    }
                }
            }
        }
    }

    struct DressedMonomer {
        int NB;
        bool with_hf;
        std::vector<double> eval_au;
        std::vector<double> U;       // NB x NB, U[orig * NB + eig]
        std::vector<double> dq[3];   // dq[q+1][a * NB + b]
        std::vector<int> pm, ry, m2_exact, ry_partner;
        std::vector<double> ry_phase; // R_y |k> = ry_phase[k] |ry_partner[k]>
    };

    DressedMonomer solve(double E_vcm, double B_G, double U0_mK, int pol_mode) const {
        DressedMonomer dm;
        dm.NB = NB; dm.with_hf = with_hf;
        std::vector<double> H(NB * NB, 0.0);
        double U0_MHz = U0_mK * KB_MK_TO_MHZ;
        for (int i = 0; i < NB; ++i) {
            for (int j = 0; j < NB; ++j) {
                double val = GAMMA_SR_MHZ * H_sr[i * NB + j] + Q_ELL_MHZ * H_ld[i * NB + j] +
                             (with_hf ? (B_F_MHZ * H_IS[i * NB + j] + C_DIP_MHZ * H_dip[i * NB + j]) : 0.0) -
                             D_DIPOLE_DEBYE * DEBYE_VCM_TO_MHZ * E_vcm * C1[1][i * NB + j] +
                             G_S_MUB_MHZ_G * B_G * Sz[i * NB + j];
                if (pol_mode == 1 && U0_mK != 0.0) {
                    double c2x = -0.5 * C2[2][i * NB + j] + (std::sqrt(6.0) / 4.0) * (C2[4][i * NB + j] + C2[0][i * NB + j]);
                    val -= U0_MHz * RATIO_A2_A0 * c2x;
                } else if (pol_mode == 2 && U0_mK != 0.0) {
                    val -= U0_MHz * RATIO_A2_A0 * (-0.5 * C2[2][i * NB + j]);
                } else if (pol_mode == 3 && U0_mK != 0.0) {
                    val -= U0_MHz * RATIO_A2_A0 * C2[2][i * NB + j];
                }
                H[i * NB + j] = val;
            }
        }

        struct EigItem { double E; std::vector<double> vec; int pm, ry, m2; };
        std::vector<EigItem> items;

        if (pol_mode != 1) {
            // Exact m2 conservation! Diagonalize each m2 block; for -m2, obtain eigenvector DIRECTLY via R_y from +m2 so R_y partner phase is exact +1!
            int m2_min = with_hf ? -4 : -3;
            int m2_max = with_hf ? 4 : 3;
            int step = 2;
            for (int m2 = 0; m2 <= m2_max; m2 += step) {
                if (!with_hf && m2 == 0) { m2 = 1; }
                std::vector<int> idx;
                for (int i = 0; i < NB; ++i) if (basis[i].m2() == m2) idx.push_back(i);
                int n = idx.size();
                if (n == 0) continue;
                std::vector<double> A(n * n), W(n);
                for (int a = 0; a < n; ++a)
                    for (int b = 0; b < n; ++b)
                        A[a + b * n] = H[idx[a] * NB + idx[b]];
                int lwork = 1 + 6 * n + 2 * n * n, liwork = 3 + 5 * n, info = 0;
                std::vector<double> work(lwork); std::vector<int> iwork(liwork);
                char jobz = 'V', uplo = 'U';
                LAP_DSYEVD(&jobz, &uplo, &n, A.data(), &n, W.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
                for (int k = 0; k < n; ++k) {
                    std::vector<double> v(NB, 0.0);
                    for (int a = 0; a < n; ++a) v[idx[a]] = A[a + k * n];
                    if (m2 == 0) {
                        double rv = 0.0;
                        for (int a = 0; a < NB; ++a)
                            for (int b = 0; b < NB; ++b)
                                rv += v[a] * Ry[a * NB + b] * v[b];
                        items.push_back({W[k], v, 1, (rv >= 0 ? 1 : -1), 0});
                    } else {
                        int pm_v = ((std::abs(m2 / 2) & 1) ? -1 : 1);
                        items.push_back({W[k], v, pm_v, 0, m2});
                        // Construct exact R_y partner for -m2 (at B=0 exact eigenstate with SAME energy!)
                        if (std::abs(B_G) < 1e-12) {
                            std::vector<double> vm(NB, 0.0);
                            for (int a = 0; a < NB; ++a)
                                for (int b = 0; b < NB; ++b)
                                    vm[a] += Ry[a * NB + b] * v[b];
                            items.push_back({W[k], vm, pm_v, 0, -m2});
                        }
                    }
                }
                if (std::abs(B_G) >= 1e-12 && m2 > 0) {
                    // Solve -m2 block separately when B != 0
                    std::vector<int> idxm;
                    for (int i = 0; i < NB; ++i) if (basis[i].m2() == -m2) idxm.push_back(i);
                    int nm = idxm.size();
                    std::vector<double> Am(nm * nm), Wm(nm);
                    for (int a = 0; a < nm; ++a)
                        for (int b = 0; b < nm; ++b)
                            Am[a + b * nm] = H[idxm[a] * NB + idxm[b]];
                    LAP_DSYEVD(&jobz, &uplo, &nm, Am.data(), &nm, Wm.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
                    for (int k = 0; k < nm; ++k) {
                        std::vector<double> v(NB, 0.0);
                        for (int a = 0; a < nm; ++a) v[idxm[a]] = Am[a + k * nm];
                        items.push_back({Wm[k], v, ((std::abs(m2 / 2) & 1) ? -1 : 1), 0, -m2});
                    }
                }
            }
        } else {
            // Full pol=X (exact C2v for 24-state!)
            for (int pm_s : {-1, 1}) {
                std::vector<int> idx;
                for (int i = 0; i < NB; ++i) {
                    int p = with_hf ? (((std::abs(basis[i].m2() / 2)) & 1) ? -1 : 1)
                                    : (((basis[i].m2() + 3) / 2) & 1 ? -1 : 1);
                    if (p == pm_s) idx.push_back(i);
                }
                int n = idx.size();
                if (!with_hf) {
                    // For 12-state, m2 in {-3,+1} and {-1,+3} are two exact 6x6 blocks!
                    std::vector<double> A(n * n), W(n);
                    for (int a = 0; a < n; ++a)
                        for (int b = 0; b < n; ++b)
                            A[a + b * n] = H[idx[a] * NB + idx[b]];
                    int lwork = 1 + 6 * n + 2 * n * n, liwork = 3 + 5 * n, info = 0;
                    std::vector<double> work(lwork); std::vector<int> iwork(liwork);
                    char jobz = 'V', uplo = 'U';
                    LAP_DSYEVD(&jobz, &uplo, &n, A.data(), &n, W.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
                    for (int k = 0; k < n; ++k) {
                        std::vector<double> v(NB, 0.0);
                        for (int a = 0; a < n; ++a) v[idx[a]] = A[a + k * n];
                        items.push_back({W[k], v, pm_s, 0, 0});
                    }
                } else {
                    std::vector<double> Rsub(n * n), Rw(n);
                    for (int a = 0; a < n; ++a)
                        for (int b = 0; b < n; ++b)
                            Rsub[a + b * n] = Ry[idx[a] * NB + idx[b]];
                    int lwork = 1 + 6 * n + 2 * n * n, liwork = 3 + 5 * n, info = 0;
                    std::vector<double> work(lwork); std::vector<int> iwork(liwork);
                    char jobz = 'V', uplo = 'U';
                    LAP_DSYEVD(&jobz, &uplo, &n, Rsub.data(), &n, Rw.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
                    for (int ry_s : {-1, 1}) {
                        std::vector<int> cols;
                        for (int k = 0; k < n; ++k) if ((Rw[k] > 0 ? 1 : -1) == ry_s) cols.push_back(k);
                        int m = cols.size();
                        std::vector<std::vector<double>> Q(m, std::vector<double>(NB, 0.0));
                        for (int c = 0; c < m; ++c)
                            for (int a = 0; a < n; ++a)
                                Q[c][idx[a]] = Rsub[a + cols[c] * n];
                        std::vector<double> A(m * m, 0.0), W(m);
                        for (int c1 = 0; c1 < m; ++c1)
                            for (int c2 = 0; c2 < m; ++c2) {
                                double s = 0.0;
                                for (int a = 0; a < NB; ++a)
                                    if (Q[c1][a] != 0.0)
                                        for (int b = 0; b < NB; ++b)
                                            s += Q[c1][a] * H[a * NB + b] * Q[c2][b];
                                A[c1 + c2 * m] = s;
                            }
                        int lw2 = 1 + 6 * m + 2 * m * m, liw2 = 3 + 5 * m;
                        std::vector<double> w2(lw2); std::vector<int> iw2(liw2);
                        LAP_DSYEVD(&jobz, &uplo, &m, A.data(), &m, W.data(), w2.data(), &lw2, iw2.data(), &liw2, &info);
                        for (int k = 0; k < m; ++k) {
                            std::vector<double> v(NB, 0.0);
                            for (int c = 0; c < m; ++c)
                                for (int a = 0; a < NB; ++a)
                                    v[a] += Q[c][a] * A[c + k * m];
                            items.push_back({W[k], v, pm_s, ry_s, 0});
                        }
                    }
                }
            }
        }

        std::sort(items.begin(), items.end(), [](const EigItem& a, const EigItem& b) {
            if (std::abs(a.E - b.E) > 1e-10) return a.E < b.E;
            if (a.m2 != b.m2) return a.m2 < b.m2;
            if (a.pm != b.pm) return a.pm < b.pm;
            return a.ry < b.ry;
        });

        dm.eval_au.resize(NB); dm.U.assign(NB * NB, 0.0);
        dm.pm.resize(NB); dm.ry.resize(NB); dm.m2_exact.resize(NB);
        dm.ry_partner.assign(NB, -1); dm.ry_phase.assign(NB, 0.0);
        double E0 = items[0].E;
        for (int k = 0; k < NB; ++k) {
            dm.eval_au[k] = (items[k].E - E0) / EH_TO_MHZ;
            dm.pm[k] = items[k].pm;
            dm.ry[k] = items[k].ry;
            dm.m2_exact[k] = items[k].m2;
            for (int a = 0; a < NB; ++a) dm.U[a * NB + k] = items[k].vec[a];
        }
        // Determine exact R_y partner and phase for every dressed eigenstate
        for (int k = 0; k < NB; ++k) {
            std::vector<double> rvk(NB, 0.0);
            for (int a = 0; a < NB; ++a)
                for (int b = 0; b < NB; ++b)
                    rvk[a] += Ry[a * NB + b] * dm.U[b * NB + k];
            double best = 0.0; int bp = -1;
            for (int l = 0; l < NB; ++l) {
                double ov = 0.0;
                for (int a = 0; a < NB; ++a) ov += dm.U[a * NB + l] * rvk[a];
                if (std::abs(ov) > std::abs(best)) { best = ov; bp = l; }
            }
            dm.ry_partner[k] = bp;
            dm.ry_phase[k] = (best >= 0 ? 1.0 : -1.0);
        }

        for (int q = 0; q < 3; ++q) {
            dm.dq[q].assign(NB * NB, 0.0);
            std::vector<double> tmp(NB * NB, 0.0);
            for (int a = 0; a < NB; ++a)
                for (int b = 0; b < NB; ++b) {
                    double s = 0.0;
                    for (int c = 0; c < NB; ++c) s += C1[q][a * NB + c] * dm.U[c * NB + b];
                    tmp[a * NB + b] = s;
                }
            for (int a = 0; a < NB; ++a)
                for (int b = 0; b < NB; ++b) {
                    double s = 0.0;
                    for (int c = 0; c < NB; ++c) s += dm.U[c * NB + a] * tmp[c * NB + b];
                    dm.dq[q][a * NB + b] = s;
                }
        }
        return dm;
    }
};

static void riccati_jn(int Lmax, double z, std::vector<double>& jh, std::vector<double>& jhp,
                       std::vector<double>& nh, std::vector<double>& nhp) {
    jh.assign(Lmax + 1, 0.0); jhp.assign(Lmax + 1, 0.0);
    nh.assign(Lmax + 1, 0.0); nhp.assign(Lmax + 1, 0.0);
    nh[0] = -std::cos(z);
    if (Lmax >= 1) nh[1] = -std::cos(z) / z - std::sin(z);
    for (int l = 1; l < Lmax; ++l) nh[l + 1] = ((2 * l + 1) / z) * nh[l] - nh[l - 1];
    int Lstart = std::max(Lmax + 40, (int)(z + 50));
    std::vector<double> tmp(Lstart + 2, 0.0);
    tmp[Lstart] = 1e-100;
    for (int l = Lstart; l >= 1; --l) {
        tmp[l - 1] = ((2 * l + 1) / z) * tmp[l] - tmp[l + 1];
        if (std::abs(tmp[l - 1]) > 1e100)
            for (int k = l - 1; k <= Lstart; ++k) tmp[k] *= 1e-100;
    }
    double scale = std::sin(z) / tmp[0];
    for (int l = 0; l <= Lmax; ++l) jh[l] = tmp[l] * scale;
    jhp[0] = std::cos(z); nhp[0] = std::sin(z);
    for (int l = 1; l <= Lmax; ++l) {
        jhp[l] = jh[l - 1] - (l / z) * jh[l];
        nhp[l] = nh[l - 1] - (l / z) * nh[l];
    }
}

static double riccati_k_logderiv(int L, double z) {
    if (L == 0) return -1.0;
    double r = 1.0 + 1.0 / z;
    for (int l = 1; l < L; ++l) r = (2 * l + 1) / z + 1.0 / r;
    return -1.0 / r - double(L) / z;
}

static inline int manifold_id(int mon_idx, bool with_hf) { return with_hf ? (mon_idx / 4) : (mon_idx / 2); }

// Raw channel in Mtot basis (before optional R_y symmetrization for Mtot=0)
struct RawCh { int a, b, L, ML; double Eth; };

// Symmetrized channel (can be single raw state or linear combination of 2 R_y-partner raw states!)
struct SymCh {
    int n_terms;
    int a[2], b[2], L, ML[2];
    double coeff[2];
    double Eth;
    bool is_init;
    int m1, m2; // manifold ids (m1 <= m2)
};

struct ScatterConfig {
    bool with_hf = true;
    double E_vcm = 60.0;
    double B_G = 0.0;
    double U0_mK = 4.5;
    int pol_mode = 2;       // 0:none(U0=0), 1:full X (C2v), 2:diagX (Mtot exact), 3:Z (Mtot exact)
    int Lmax = 4;
    int ML_cut = 3;
    int target_Mtot = 0;    // integer Mtot (since 2*m1 + 2*m2 is always even!)
    bool use_ry_sym = true; // split Mtot=0 by R_y = +1/-1
    int target_ry = 1;      // +1 or -1 when Mtot=0 and use_ry_sym=true
    int target_pm = 1;      // for pol_mode=1 (C2v)
    double Ec_uK = 100.0;
    double r0 = 30.0;
    double rm = 4000.0;
    double dlnr = 0.030;    // geometric step factor! (~170 sectors from 30 to 5000)
    double y_SR = 1.0;
    double phi_SR = 0.0;
    double C6_bg = 0.0;
    int init_mon_a = 15, init_mon_b = 15; // for 24-state: 15,15; for 12-state: d is states 6,7 (mJ=-1/2,+1/2)!
    uint64_t ablate_mask = 0;
    bool ablate_closed_only = false;
};

struct ScatterResult {
    int Nch = 0, Nopen = 0, Ninc = 0, Nsec = 0;
    double k_el = 0.0, k_inel = 0.0, k_SR = 0.0, k_qu = 0.0;
    double max_unitarity_err = 0.0;
    double k_by_man[6][6]{};
    double k_qu_by_L[20]{}, k_inel_by_L[20]{}, k_SR_by_L[20]{}, k_el_by_L[20]{};
    cdouble S00 = 0.0;
    double sum_S_inel_L0 = 0.0, P_SR_L0 = 0.0;
};

static double pair_T2p(const MonomerModel::DressedMonomer& dm, int a1, int b1, int a2, int b2, int p) {
    int NB = dm.NB;
    auto raw = [&](int x1, int y1, int x2, int y2) -> double {
        double s = 0.0;
        for (int p1 = -1; p1 <= 1; ++p1) {
            int p2 = -p - p1;
            if (std::abs(p2) > 1) continue;
            s += w3j_int(1, 1, 2, p1, p2, p) * dm.dq[p1 + 1][x1 * NB + x2] * dm.dq[p2 + 1][y1 * NB + y2];
        }
        return s;
    };
    if (a1 == b1 && a2 == b2) return raw(a1, b1, a2, b2);
    if (a1 == b1 && a2 != b2) return std::sqrt(2.0) * raw(a1, b1, a2, b2);
    if (a1 != b1 && a2 == b2) return std::sqrt(2.0) * raw(a1, b1, a2, b2);
    return raw(a1, b1, a2, b2) + raw(a1, b1, b2, a2);
}

static double angular_C2p_raw(int L1, int M1, int L2, int M2, int p) {
    if (-M1 + p + M2 != 0) return 0.0;
    double ph = (std::abs(M1) & 1) ? -1.0 : 1.0;
    return ph * std::sqrt(double((2 * L1 + 1) * (2 * L2 + 1))) *
           w3j_int(L1, 2, L2, 0, 0, 0) * w3j_int(L1, 2, L2, -M1, p, M2);
}

// Build exact symmetrized channels and C3 matrix (Mtot conserved with optional R_y splitting for Mtot=0!)
static void build_Mtot_channels(const MonomerModel::DressedMonomer& dm, const ScatterConfig& cfg,
                                std::vector<SymCh>& chs, std::vector<double>& C3_mat) {
    chs.clear();
    int NB = dm.NB;
    double E_init_th = dm.eval_au[cfg.init_mon_a] + dm.eval_au[cfg.init_mon_b];
    double E_tot = E_init_th + cfg.Ec_uK / EH_TO_UK;

    auto pair_excluded = [&](int a, int b, double Eth) -> bool {
        int m1 = manifold_id(a, cfg.with_hf), m2 = manifold_id(b, cfg.with_hf);
        if (m1 > m2) std::swap(m1, m2);
        bool masked = (cfg.ablate_mask == ~0ULL) || (((cfg.ablate_mask >> (m1 * 6 + m2)) & 1ULL) != 0);
        if (!masked) return false;
        return cfg.ablate_closed_only ? (Eth > E_tot) : true;
    };

    std::vector<RawCh> raw;
    for (int a = 0; a < NB; ++a) {
        for (int b = a; b < NB; ++b) {
            double Eth = dm.eval_au[a] + dm.eval_au[b];
            if (pair_excluded(a, b, Eth)) continue;
            int Mpair = (dm.m2_exact[a] + dm.m2_exact[b]) / 2;
            int ML = cfg.target_Mtot - Mpair;
            if (std::abs(ML) > cfg.ML_cut) continue;
            for (int L = 0; L <= cfg.Lmax; L += 2) {
                if (std::abs(ML) > L) continue;
                raw.push_back({a, b, L, ML, Eth});
            }
        }
    }

    if (cfg.target_Mtot == 0 && cfg.use_ry_sym && std::abs(cfg.B_G) < 1e-12) {
        // Apply exact total reflection R_y = R_{y,1} R_{y,2} R_{y,L} (satisfies R_y^2 = +1 for BOTH 12- and 24-state!)
        // On |a, b>_s |L, ML>: R_y |a,b>_s |L,ML> = (ry_phase[a]*ry_phase[b]*(-1)^ML) |pa, pb>_s |L, -ML>
        // (Note: exchange of pa, pb for bosonic pair has +1 phase!)
        std::map<std::tuple<int, int, int, int>, int> rmap;
        for (int i = 0; i < (int)raw.size(); ++i) rmap[{raw[i].a, raw[i].b, raw[i].L, raw[i].ML}] = i;
        std::vector<bool> used(raw.size(), false);
        for (int i = 0; i < (int)raw.size(); ++i) {
            if (used[i]) continue;
            const auto& r = raw[i];
            int pa = dm.ry_partner[r.a], pb = dm.ry_partner[r.b];
            if (pa > pb) std::swap(pa, pb);
            double ph = dm.ry_phase[r.a] * dm.ry_phase[r.b] * ((std::abs(r.ML) & 1) ? -1.0 : 1.0);
            int j = rmap[{pa, pb, r.L, -r.ML}];
            int m1 = manifold_id(r.a, cfg.with_hf), m2 = manifold_id(r.b, cfg.with_hf);
            if (m1 > m2) std::swap(m1, m2);
            bool is_in = (r.a == cfg.init_mon_a && r.b == cfg.init_mon_b);
            if (j == i) {
                used[i] = true;
                int eig = (ph > 0) ? 1 : -1;
                if (eig == cfg.target_ry) {
                    SymCh sc{};
                    sc.n_terms = 1; sc.a[0] = r.a; sc.b[0] = r.b; sc.L = r.L; sc.ML[0] = r.ML;
                    sc.coeff[0] = 1.0; sc.Eth = r.Eth; sc.is_init = is_in; sc.m1 = m1; sc.m2 = m2;
                    chs.push_back(sc);
                }
            } else {
                used[i] = used[j] = true;
                // |sym> = (|i> + target_ry * ph * |j>) / sqrt(2) -> R_y |sym> = target_ry * |sym>!
                // Verify: R_y |i> = ph |j>, R_y |j> = (1/ph) |i> = ph |i> (since R_y^2 = +1 on two molecules!)
                // Wait: check if R_y^2 = +1 on two fermions (12-state): R_y1^2 = -1, R_y2^2 = -1 => (R_y1 R_y2)^2 = (-1)(-1) = +1!
                // Wait: check ph_j! When pa = ry_partner[a], dm.ry_phase[pa] = -dm.ry_phase[a] for 12-state!
                // Wait: then ph_i * ph_j = (-1)*(-1) = +1 => ph_j = ph_i! So R_y |j> = ph |i>! EXACT!
                bool is_in2 = is_in || (raw[j].a == cfg.init_mon_a && raw[j].b == cfg.init_mon_b);
                SymCh sc{};
                sc.n_terms = 2;
                sc.a[0] = r.a; sc.b[0] = r.b; sc.ML[0] = r.ML; sc.coeff[0] = 1.0 / std::sqrt(2.0);
                sc.a[1] = raw[j].a; sc.b[1] = raw[j].b; sc.ML[1] = raw[j].ML;
                sc.coeff[1] = double(cfg.target_ry) * ph / std::sqrt(2.0);
                sc.L = r.L; sc.Eth = r.Eth; sc.is_init = is_in2; sc.m1 = m1; sc.m2 = m2;
                chs.push_back(sc);
            }
        }
    } else {
        for (const auto& r : raw) {
            int m1 = manifold_id(r.a, cfg.with_hf), m2 = manifold_id(r.b, cfg.with_hf);
            if (m1 > m2) std::swap(m1, m2);
            SymCh sc{};
            sc.n_terms = 1; sc.a[0] = r.a; sc.b[0] = r.b; sc.L = r.L; sc.ML[0] = r.ML;
            sc.coeff[0] = 1.0; sc.Eth = r.Eth;
            sc.is_init = (r.a == cfg.init_mon_a && r.b == cfg.init_mon_b);
            sc.m1 = m1; sc.m2 = m2;
            chs.push_back(sc);
        }
    }

    int N = chs.size();
    C3_mat.assign(size_t(N) * size_t(N), 0.0);
    double pref = -std::sqrt(30.0) * D_DIPOLE_AU * D_DIPOLE_AU;

    // Precompute T2p for all (a<=b) pairs present
    std::map<std::pair<int, int>, int> pmap;
    std::vector<std::pair<int, int>> pairs;
    auto get_pid = [&](int a, int b) {
        auto key = std::make_pair(a, b);
        auto it = pmap.find(key);
        if (it != pmap.end()) return it->second;
        int id = pairs.size(); pmap[key] = id; pairs.push_back(key); return id;
    };
    std::vector<std::array<int, 2>> ch_pid(N);
    for (int i = 0; i < N; ++i)
        for (int t = 0; t < chs[i].n_terms; ++t)
            ch_pid[i][t] = get_pid(chs[i].a[t], chs[i].b[t]);
    int NP = pairs.size();
    std::vector<double> T2(5ULL * NP * NP, 0.0);
    for (int p = -2; p <= 2; ++p)
        for (int i = 0; i < NP; ++i)
            for (int j = 0; j < NP; ++j)
                T2[((p + 2) * NP + i) * NP + j] = pair_T2p(dm, pairs[i].first, pairs[i].second, pairs[j].first, pairs[j].second, p);

    for (int i = 0; i < N; ++i) {
        const auto& ci = chs[i];
        for (int j = i; j < N; ++j) {
            const auto& cj = chs[j];
            if (std::abs(ci.L - cj.L) > 2) continue;
            if (ci.L == 0 && cj.L == 0) continue;
            double sum = 0.0;
            for (int ti = 0; ti < ci.n_terms; ++ti) {
                for (int tj = 0; tj < cj.n_terms; ++tj) {
                    int p = ci.ML[ti] - cj.ML[tj];
                    if (std::abs(p) > 2) continue;
                    double ang = angular_C2p_raw(ci.L, ci.ML[ti], cj.L, cj.ML[tj], p);
                    if (ang == 0.0) continue;
                    sum += ci.coeff[ti] * cj.coeff[tj] * ang * T2[((p + 2) * NP + ch_pid[i][ti]) * NP + ch_pid[j][tj]];
                }
            }
            double val = pref * sum;
            C3_mat[size_t(i) * N + j] = val;
            C3_mat[size_t(j) * N + i] = val;
        }
    }
}

// Fast Manolopoulos propagator
static ScatterResult run_block(const MonomerModel& mon, const ScatterConfig& cfg) {
    ScatterResult res{};
    auto dm = mon.solve(cfg.E_vcm, cfg.B_G, cfg.U0_mK, cfg.pol_mode);
    std::vector<SymCh> chs;
    std::vector<double> C3;
    build_Mtot_channels(dm, cfg, chs, C3);
    int N = chs.size();
    res.Nch = N;
    if (N == 0) return res;

    double E_init_th = dm.eval_au[cfg.init_mon_a] + dm.eval_au[cfg.init_mon_b];
    double E_tot = E_init_th + cfg.Ec_uK / EH_TO_UK;

    std::vector<int> open_idx, closed_idx, inc_open_pos;
    for (int i = 0; i < N; ++i) {
        if (E_tot > chs[i].Eth) {
            int pos = open_idx.size();
            open_idx.push_back(i);
            if (chs[i].is_init) inc_open_pos.push_back(pos);
        } else {
            closed_idx.push_back(i);
        }
    }
    res.Nopen = open_idx.size();
    res.Ninc = inc_open_pos.size();
    if (res.Ninc == 0) return res;

    // Geometric radial grid r_{k+1} = r_k * exp(dlnr), capped at max step in asymptotic tail!
    std::vector<double> r_grid;
    {
        double r = cfg.r0;
        r_grid.push_back(r);
        double fac = std::exp(cfg.dlnr);
        while (r < cfg.rm - 1e-9) {
            double r_next = r * fac;
            if (r_next - r < 0.35) r_next = r + 0.35; // floor at very small r? no, keep geometric small!
            r_next = r * fac;
            if (r_next - r > 150.0) r_next = r + 150.0;
            if (r_next > cfg.rm) r_next = cfg.rm;
            r = r_next;
            r_grid.push_back(r);
        }
    }
    res.Nsec = (int)r_grid.size() - 1;

    std::vector<cdouble> Y(size_t(N) * size_t(N), cdouble(0.0, 0.0));
    double r0_inv2 = 1.0 / (cfg.r0 * cfg.r0), r0_inv3 = r0_inv2 / cfg.r0, r0_inv6 = r0_inv3 * r0_inv3;
    cdouble r_ref = -((1.0 - cfg.y_SR) / (1.0 + cfg.y_SR)) * std::exp(cdouble(0.0, 2.0 * cfg.phi_SR));
    cdouble qdt_fac = cdouble(0.0, -1.0) * (cdouble(1.0, 0.0) - r_ref) / (cdouble(1.0, 0.0) + r_ref);
    if (cfg.y_SR == 0.0 && std::abs(std::sin(cfg.phi_SR)) < 1e-12) qdt_fac = cdouble(1e6, 0.0);
    for (int i = 0; i < N; ++i) {
        double V_ii = chs[i].Eth + double(chs[i].L * (chs[i].L + 1)) / (2.0 * MU_AU) * r0_inv2 +
                      C3[size_t(i) * N + i] * r0_inv3 - cfg.C6_bg * r0_inv6;
        double W_ii = 2.0 * MU_AU * (V_ii - E_tot);
        Y[size_t(i) * N + i] = (W_ii < 0.0) ? (std::sqrt(-W_ii) * qdt_fac) : cdouble(std::sqrt(W_ii), 0.0);
    }

    bool use_sym = (N < 420);
    int info = 0;
    char uplo = 'U';
    int lwork = -1;
    cdouble wkopt;
    std::vector<int> ipiv(N);
    if (use_sym) LAP_ZSYTRF(&uplo, &N, Y.data(), &N, ipiv.data(), &wkopt, &lwork, &info);
    else LAP_ZGETRI(&N, Y.data(), &N, ipiv.data(), &wkopt, &lwork, &info);
    lwork = std::max(N, (int)std::real(wkopt));
    std::vector<cdouble> work(lwork);
    std::vector<cdouble> M(size_t(N) * size_t(N));
    std::vector<double> y1_0(N), y2_0(N), diag_a(N), diag_b(N);

    auto invert_M = [&]() {
        if (use_sym) {
            LAP_ZSYTRF(&uplo, &N, M.data(), &N, ipiv.data(), work.data(), &lwork, &info);
            LAP_ZSYTRI(&uplo, &N, M.data(), &N, ipiv.data(), work.data(), &info);
        } else {
            // Mirror upper triangle to lower for ZGETRF
            for (int j = 0; j < N; ++j)
                for (int i = 0; i < j; ++i)
                    M[size_t(i) * N + j] = M[size_t(j) * N + i];
            LAP_ZGETRF(&N, &N, M.data(), &N, ipiv.data(), &info);
            LAP_ZGETRI(&N, M.data(), &N, ipiv.data(), work.data(), &lwork, &info);
        }
        if (info != 0) { fprintf(stderr, "LAPACK invert failed info=%d\n", info); std::exit(1); }
    };

    for (size_t s = 0; s + 1 < r_grid.size(); ++s) {
        double ra = r_grid[s], rb = r_grid[s + 1];
        double delta = 0.5 * (rb - ra), rc = 0.5 * (ra + rb);
        double inv2_a = 1.0 / (ra * ra), inv3_a = inv2_a / ra, inv6_a = inv3_a * inv3_a;
        double inv2_c = 1.0 / (rc * rc), inv3_c = inv2_c / rc, inv6_c = inv3_c * inv3_c;
        double inv2_b = 1.0 / (rb * rb), inv3_b = inv2_b / rb, inv6_b = inv3_b * inv3_b;

        for (int i = 0; i < N; ++i) {
            double c3ii = C3[size_t(i) * N + i], Lfac = double(chs[i].L * (chs[i].L + 1));
            double Eshift = 2.0 * MU_AU * (chs[i].Eth - E_tot);
            double wc = Eshift + Lfac * inv2_c + 2.0 * MU_AU * (c3ii * inv3_c - cfg.C6_bg * inv6_c);
            double wa = Eshift + Lfac * inv2_a + 2.0 * MU_AU * (c3ii * inv3_a - cfg.C6_bg * inv6_a);
            double wb = Eshift + Lfac * inv2_b + 2.0 * MU_AU * (c3ii * inv3_b - cfg.C6_bg * inv6_b);
            diag_a[i] = wa - wc; diag_b[i] = wb - wc;
            if (wc > 1e-20) {
                double p = std::sqrt(wc), pd = p * delta;
                if (pd > 30.0) { y1_0[i] = p; y2_0[i] = 0.0; }
                else { y1_0[i] = p / std::tanh(pd); y2_0[i] = p / std::sinh(pd); }
            } else if (wc < -1e-20) {
                double p = std::sqrt(-wc), pd = p * delta;
                y1_0[i] = p / std::tan(pd); y2_0[i] = p / std::sin(pd);
            } else {
                y1_0[i] = 1.0 / delta; y2_0[i] = 1.0 / delta;
            }
        }

        double coeff_a = (delta / 3.0) * (2.0 * MU_AU * inv3_a);
        double coeff_c2 = (4.0 * delta / 3.0) * (2.0 * MU_AU * inv3_c);
        double coeff_b = (delta / 3.0) * (2.0 * MU_AU * inv3_b);

        for (int j = 0; j < N; ++j) {
            size_t col = size_t(j) * N;
            for (int i = 0; i < j; ++i) M[col + i] = Y[col + i] + coeff_a * C3[col + i];
            M[col + j] = Y[col + j] + (y1_0[j] + (delta / 3.0) * diag_a[j]);
        }
        invert_M();

        for (int j = 0; j < N; ++j) {
            size_t col = size_t(j) * N; double y2j = y2_0[j];
            for (int i = 0; i < j; ++i) M[col + i] = coeff_c2 * C3[col + i] - (y2_0[i] * y2j) * M[col + i];
            M[col + j] = 2.0 * y1_0[j] - (y2j * y2j) * M[col + j];
        }
        invert_M();

        for (int j = 0; j < N; ++j) {
            size_t col = size_t(j) * N; double y2j = y2_0[j];
            for (int i = 0; i < j; ++i) Y[col + i] = coeff_b * C3[col + i] - (y2_0[i] * y2j) * M[col + i];
            Y[col + j] = (y1_0[j] + (delta / 3.0) * diag_b[j]) - (y2j * y2j) * M[col + j];
        }
    }

    for (int j = 0; j < N; ++j)
        for (int i = 0; i < j; ++i)
            Y[size_t(i) * N + j] = Y[size_t(j) * N + i];

    int No = open_idx.size(), Nc = closed_idx.size();
    std::vector<cdouble> Yeff(size_t(No) * size_t(No));
    for (int j = 0; j < No; ++j)
        for (int i = 0; i < No; ++i)
            Yeff[size_t(j) * No + i] = Y[size_t(open_idx[j]) * N + open_idx[i]];

    if (Nc > 0) {
        std::vector<cdouble> Ycc(size_t(Nc) * Nc), Yco(size_t(Nc) * No), Yoc(size_t(No) * Nc);
        for (int j = 0; j < Nc; ++j) {
            int cj = closed_idx[j];
            for (int i = 0; i < Nc; ++i) Ycc[size_t(j) * Nc + i] = Y[size_t(cj) * N + closed_idx[i]];
            double kap = std::sqrt(2.0 * MU_AU * (chs[cj].Eth - E_tot));
            Ycc[size_t(j) * Nc + j] -= kap * riccati_k_logderiv(chs[cj].L, kap * cfg.rm);
        }
        for (int j = 0; j < No; ++j)
            for (int i = 0; i < Nc; ++i) Yco[size_t(j) * Nc + i] = Y[size_t(open_idx[j]) * N + closed_idx[i]];
        for (int j = 0; j < Nc; ++j)
            for (int i = 0; i < No; ++i) Yoc[size_t(j) * No + i] = Y[size_t(closed_idx[j]) * N + open_idx[i]];
        std::vector<int> ipiv_c(Nc);
        LAP_ZGETRF(&Nc, &Nc, Ycc.data(), &Nc, ipiv_c.data(), &info);
        char trans = 'N';
        LAP_ZGETRS(&trans, &Nc, &No, Ycc.data(), &Nc, ipiv_c.data(), Yco.data(), &Nc, &info);
        cdouble alpha(-1.0, 0.0), beta(1.0, 0.0);
        LAP_ZGEMM(&trans, &trans, &No, &No, &Nc, &alpha, Yoc.data(), &No, Yco.data(), &Nc, &beta, Yeff.data(), &No);
    }

    std::vector<cdouble> Hp(No), Hpp(No), Hm(No), Hmp(No);
    std::vector<double> jh, jhp, nh, nhp;
    for (int i = 0; i < No; ++i) {
        int ch = open_idx[i], L = chs[ch].L;
        double k = std::sqrt(2.0 * MU_AU * (E_tot - chs[ch].Eth));
        riccati_jn(L, k * cfg.rm, jh, jhp, nh, nhp);
        double inv_sqk = 1.0 / std::sqrt(k), sqk = std::sqrt(k);
        Hp[i] = cdouble(-nh[L], jh[L]) * inv_sqk;
        Hpp[i] = cdouble(-nhp[L], jhp[L]) * sqk;
        Hm[i] = std::conj(Hp[i]); Hmp[i] = std::conj(Hpp[i]);
    }
    std::vector<cdouble> A(size_t(No) * No), B(size_t(No) * No);
    for (int j = 0; j < No; ++j) {
        for (int i = 0; i < No; ++i) {
            cdouble yij = Yeff[size_t(j) * No + i];
            A[size_t(j) * No + i] = yij * Hp[j];
            B[size_t(j) * No + i] = yij * Hm[j];
        }
        A[size_t(j) * No + j] -= Hpp[j];
        B[size_t(j) * No + j] -= Hmp[j];
    }
    std::vector<int> ipiv_o(No);
    LAP_ZGETRF(&No, &No, A.data(), &No, ipiv_o.data(), &info);
    char trans = 'N';
    LAP_ZGETRS(&trans, &No, &No, A.data(), &No, ipiv_o.data(), B.data(), &No, &info);

    double k_inc = std::sqrt(2.0 * MU_AU * (cfg.Ec_uK / EH_TO_UK));
    double v_inc = k_inc / MU_AU;
    double rate_pref = v_inc * (2.0 * PI / (k_inc * k_inc)) * AU_RATE_TO_CM3_S;

    for (int p_in : inc_open_pos) {
        int ch_in = open_idx[p_in], Lin = chs[ch_in].L;
        double sum_all = 0.0, sum_el_sq = 0.0, sum_el_1mS = 0.0, sum_inel_sq = 0.0;
        for (int p_out = 0; p_out < No; ++p_out) {
            cdouble s_val = B[size_t(p_in) * No + p_out];
            double prob = std::norm(s_val);
            sum_all += prob;
            int ch_out = open_idx[p_out];
            if (chs[ch_out].is_init) {
                sum_el_sq += prob;
                cdouble diff = ((p_out == p_in) ? cdouble(1.0, 0.0) : cdouble(0.0, 0.0)) - s_val;
                sum_el_1mS += std::norm(diff);
            } else {
                sum_inel_sq += prob;
                res.k_by_man[chs[ch_out].m1][chs[ch_out].m2] += rate_pref * prob;
            }
        }
        double p_sr = 1.0 - sum_all, p_qu = 1.0 - sum_el_sq;
        res.k_el += rate_pref * sum_el_1mS;
        res.k_inel += rate_pref * sum_inel_sq;
        res.k_SR += rate_pref * p_sr;
        res.k_qu += rate_pref * p_qu;
        if (Lin < 20) {
            res.k_el_by_L[Lin] += rate_pref * sum_el_1mS;
            res.k_inel_by_L[Lin] += rate_pref * sum_inel_sq;
            res.k_SR_by_L[Lin] += rate_pref * p_sr;
            res.k_qu_by_L[Lin] += rate_pref * p_qu;
        }
        if (cfg.y_SR == 0.0) res.max_unitarity_err = std::max(res.max_unitarity_err, std::abs(sum_all - 1.0));
        if (Lin == 0) { res.S00 = B[size_t(p_in) * No + p_in]; res.sum_S_inel_L0 = sum_inel_sq; res.P_SR_L0 = p_sr; }
    }
    return res;
}

static ScatterResult run_total(const MonomerModel& mon, ScatterConfig base) {
    ScatterResult tot{};
    // For incoming d3+d3 (m_pair = 0), sum Mtot = 0 (Ry=+1 ONLY since d3+d3 has Ry=+1!) and Mtot = 1..Mmax (x2 for +-M)
    int Mmax = std::min(base.Lmax, base.ML_cut);
    for (int M = 0; M <= Mmax; ++M) {
        double mult = (M == 0) ? 1.0 : 2.0;
        ScatterConfig c = base;
        c.target_Mtot = M;
        c.use_ry_sym = (M == 0 && base.use_ry_sym);
        c.target_ry = (base.with_hf ? 1 : -1); // d3+d3 (a=b=15) has ry=+1, ML=0 has ry=+1 -> ONLY ry=+1 contains incoming d3+d3 at Mtot=0!
        auto r = run_block(mon, c);
        tot.Nch += r.Nch; tot.Nopen += r.Nopen; tot.Ninc += r.Ninc * int(mult); tot.Nsec = r.Nsec;
        tot.k_el += mult * r.k_el; tot.k_inel += mult * r.k_inel;
        tot.k_SR += mult * r.k_SR; tot.k_qu += mult * r.k_qu;
        tot.max_unitarity_err = std::max(tot.max_unitarity_err, r.max_unitarity_err);
        for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) tot.k_by_man[i][j] += mult * r.k_by_man[i][j];
        for (int l = 0; l < 20; ++l) {
            tot.k_el_by_L[l] += mult * r.k_el_by_L[l];
            tot.k_inel_by_L[l] += mult * r.k_inel_by_L[l];
            tot.k_SR_by_L[l] += mult * r.k_SR_by_L[l];
            tot.k_qu_by_L[l] += mult * r.k_qu_by_L[l];
        }
        if (M == 0) { tot.S00 = r.S00; tot.sum_S_inel_L0 = r.sum_S_inel_L0; tot.P_SR_L0 = r.P_SR_L0; }
    }
    return tot;
}

static uint64_t parse_ablate(const std::string& s) {
    uint64_t mask = 0;
    if (s.empty() || s == "none") return 0;
    if (s == "ALL") return ~0ULL;
    std::stringstream ss(s); std::string tok;
    while (std::getline(ss, tok, ',')) {
        if (tok.size() == 3 && tok[1] == '+') {
            int m1 = tok[0] - 'a', m2 = tok[2] - 'a';
            if (m1 > m2) std::swap(m1, m2);
            if (m1 >= 0 && m1 < 6 && m2 >= 0 && m2 < 6) mask |= (1ULL << (m1 * 6 + m2));
        }
    }
    return mask;
}

int main(int argc, char** argv) {
    init_fact();
    if (argc < 2) return 1;
    std::string mode = argv[1];

    if (mode == "unit_test") {
        MonomerModel mon24(true), mon12(false);
        // Test 1: 12-state (I=0) exact unitarity + R_y symmetry check (Mtot=0 with vs without R_y!)
        double t0 = omp_get_wtime();
        ScatterConfig c12;
        c12.with_hf = false; c12.init_mon_a = 6; c12.init_mon_b = 7; // d(mJ=-1/2)+d(mJ=+1/2) has Mpair=0!
        c12.E_vcm = 60.0; c12.Lmax = 6; c12.ML_cut = 3; c12.pol_mode = 2; c12.U0_mK = 4.5;
        c12.y_SR = 0.0; c12.phi_SR = 0.4; c12.target_Mtot = 0; c12.use_ry_sym = true; c12.target_ry = -1;
        auto r12_ry = run_block(mon12, c12);
        c12.use_ry_sym = false;
        auto r12_full = run_block(mon12, c12);
        printf("[TEST 1: 12-state Lmax=6 Mtot=0 y_SR=0] (%.2fs)\n", omp_get_wtime() - t0);
        printf("  Ry-sym: Nch=%d Nsec=%d unitarity_err=%.3e k_inel=%.6e k_el=%.6e\n",
               r12_ry.Nch, r12_ry.Nsec, r12_ry.max_unitarity_err, r12_ry.k_inel, r12_ry.k_el);
        printf("  No-Ry : Nch=%d Nsec=%d unitarity_err=%.3e k_inel=%.6e k_el=%.6e\n",
               r12_full.Nch, r12_full.Nsec, r12_full.max_unitarity_err, r12_full.k_inel, r12_full.k_el);
        fflush(stdout);

        // Test 2: 24-state (full hyperfine!) Mtot=0 Ry-sym vs No-Ry, AND step-size dlnr=0.03 vs 0.015, AND rm=5000 vs 10000!
        t0 = omp_get_wtime();
        ScatterConfig c24;
        c24.with_hf = true; c24.init_mon_a = 15; c24.init_mon_b = 15;
        c24.E_vcm = 60.0; c24.Lmax = 4; c24.ML_cut = 3; c24.pol_mode = 2; c24.U0_mK = 4.5;
        c24.y_SR = 0.0; c24.phi_SR = 0.4; c24.target_Mtot = 0; c24.use_ry_sym = true; c24.target_ry = 1;
        auto r24_u = run_block(mon24, c24);
        printf("[TEST 2: 24-state Lmax=4 Mtot=0 Ry=+1 y_SR=0] Nch=%d Nsec=%d unitarity_err=%.3e (%.2fs)\n",
               r24_u.Nch, r24_u.Nsec, r24_u.max_unitarity_err, omp_get_wtime() - t0);
        fflush(stdout);

        t0 = omp_get_wtime();
        c24.y_SR = 1.0; c24.dlnr = 0.030; c24.rm = 5000.0;
        auto r24_std = run_block(mon24, c24);
        c24.dlnr = 0.015;
        auto r24_fine = run_block(mon24, c24);
        c24.dlnr = 0.030; c24.rm = 10000.0;
        auto r24_rm10 = run_block(mon24, c24);
        printf("[TEST 3: 24-state Lmax=4 Mtot=0 Ry=+1 y_SR=1 E=60] (%.2fs)\n", omp_get_wtime() - t0);
        printf("  dlnr=0.030 rm=5000 : Nch=%d Nsec=%d k_qu=%.6e k_inel=%.6e k_SR=%.6e k_el=%.6e\n",
               r24_std.Nch, r24_std.Nsec, r24_std.k_qu, r24_std.k_inel, r24_std.k_SR, r24_std.k_el);
        printf("  dlnr=0.015 rm=5000 : Nch=%d Nsec=%d k_qu=%.6e rel_diff=%.3e\n",
               r24_fine.Nch, r24_fine.Nsec, r24_fine.k_qu, std::abs(r24_fine.k_qu - r24_std.k_qu) / r24_std.k_qu);
        printf("  dlnr=0.030 rm=10000: Nch=%d Nsec=%d k_qu=%.6e rel_diff=%.3e\n",
               r24_rm10.Nch, r24_rm10.Nsec, r24_rm10.k_qu, std::abs(r24_rm10.k_qu - r24_std.k_qu) / r24_std.k_qu);
        fflush(stdout);
        return 0;
    }

    if (mode == "sweep") {
        // sweep <with_hf:0|1> <Emin> <Emax> <nE> <Ec_uK> <Lmax> <pol_mode> <U0_mK> <ML_cut> <y_SR> <phi_SR> <ablate> <closed_only> <dlnr> [Mtot_only:-1=all]
        bool with_hf = (std::atoi(argv[2]) != 0);
        double Emin = std::atof(argv[3]), Emax = std::atof(argv[4]);
        int nE = std::atoi(argv[5]);
        ScatterConfig base;
        base.with_hf = with_hf;
        base.init_mon_a = with_hf ? 15 : 6;
        base.init_mon_b = with_hf ? 15 : 7;
        base.Ec_uK = std::atof(argv[6]);
        base.Lmax = std::atoi(argv[7]);
        base.pol_mode = std::atoi(argv[8]);
        base.U0_mK = std::atof(argv[9]);
        base.ML_cut = std::atoi(argv[10]);
        base.y_SR = std::atof(argv[11]);
        base.phi_SR = std::atof(argv[12]);
        base.ablate_mask = parse_ablate(argv[13]);
        base.ablate_closed_only = (std::atoi(argv[14]) != 0);
        base.dlnr = std::atof(argv[15]);
        int mtot_only = (argc > 16) ? std::atoi(argv[16]) : -1;

        MonomerModel mon(with_hf);
        std::vector<double> Es(nE);
        for (int i = 0; i < nE; ++i) Es[i] = (nE > 1) ? Emin + (Emax - Emin) * i / (nE - 1) : Emin;
        std::vector<ScatterResult> results(nE);

        double t0 = omp_get_wtime();
        #pragma omp parallel for schedule(dynamic, 1)
        for (int i = 0; i < nE; ++i) {
            ScatterConfig c = base;
            c.E_vcm = Es[i];
            if (mtot_only >= 0) {
                c.target_Mtot = mtot_only;
                c.use_ry_sym = (mtot_only == 0);
                c.target_ry = (base.with_hf ? 1 : -1);
                results[i] = run_block(mon, c);
            } else {
                results[i] = run_total(mon, c);
            }
        }
        fprintf(stderr, "Sweep nE=%d finished in %.2fs\n", nE, omp_get_wtime() - t0);

        printf("# E_vcm k_qu k_inel k_SR k_el k_L0 k_L2 k_L4 S00_re S00_im P_inel_L0 P_SR_L0 top_exits\n");
        const char* mnames = "abcdef";
        for (int i = 0; i < nE; ++i) {
            const auto& r = results[i];
            std::vector<std::pair<double, std::string>> ex;
            for (int m1 = 0; m1 < 6; ++m1)
                for (int m2 = m1; m2 < 6; ++m2)
                    if (r.k_by_man[m1][m2] > 0.0) {
                        std::string nm; nm += mnames[m1]; nm += '+'; nm += mnames[m2];
                        ex.push_back({r.k_by_man[m1][m2], nm});
                    }
            std::sort(ex.begin(), ex.end(), [](auto& a, auto& b) { return a.first > b.first; });
            printf("%.4f %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e",
                   Es[i], r.k_qu, r.k_inel, r.k_SR, r.k_el,
                   r.k_qu_by_L[0], r.k_qu_by_L[2], r.k_qu_by_L[4],
                   std::real(r.S00), std::imag(r.S00), r.sum_S_inel_L0, r.P_SR_L0);
            for (int k = 0; k < std::min<int>(5, ex.size()); ++k)
                printf(" %s:%.3e", ex[k].second.c_str(), ex[k].first);
            printf("\n");
        }
        fflush(stdout);
        return 0;
    }

    if (mode == "grid2d") {
        // grid2d <with_hf> <pairs_file> <Lmax> <pol_mode> <U0_mK> <ML_cut> <y_SR> <phi_SR> <dlnr> <Mtot_only:-1=all>
        bool with_hf = (std::atoi(argv[2]) != 0);
        std::string pfile = argv[3];
        ScatterConfig base;
        base.with_hf = with_hf;
        base.init_mon_a = with_hf ? 15 : 6;
        base.init_mon_b = with_hf ? 15 : 7;
        base.Lmax = std::atoi(argv[4]);
        base.pol_mode = std::atoi(argv[5]);
        base.U0_mK = std::atof(argv[6]);
        base.ML_cut = std::atoi(argv[7]);
        base.y_SR = std::atof(argv[8]);
        base.phi_SR = std::atof(argv[9]);
        base.dlnr = std::atof(argv[10]);
        int mtot_only = std::atoi(argv[11]);

        std::vector<std::pair<double,double>> tasks;
        FILE* fp = fopen(pfile.c_str(), "r");
        if (!fp) { fprintf(stderr, "Cannot open %s\n", pfile.c_str()); return 1; }
        double ev, ec;
        while (fscanf(fp, "%lf %lf", &ev, &ec) == 2) tasks.push_back({ev, ec});
        fclose(fp);

        MonomerModel mon(with_hf);
        int NT = tasks.size();
        std::vector<ScatterResult> results(NT);
        double t0 = omp_get_wtime();
        #pragma omp parallel for schedule(dynamic, 1)
        for (int i = 0; i < NT; ++i) {
            ScatterConfig c = base;
            c.E_vcm = tasks[i].first;
            c.Ec_uK = tasks[i].second;
            if (mtot_only >= 0) {
                c.target_Mtot = mtot_only;
                c.use_ry_sym = (mtot_only == 0);
                c.target_ry = (base.with_hf ? 1 : -1);
                results[i] = run_block(mon, c);
            } else {
                results[i] = run_total(mon, c);
            }
        }
        fprintf(stderr, "grid2d NT=%d finished in %.2fs\n", NT, omp_get_wtime() - t0);
        printf("# E_vcm Ec_uK k_qu k_inel k_SR k_el k_L0 k_L2 k_L4 S00_re S00_im P_inel_L0 P_SR_L0 top_exits\n");
        const char* mnames = "abcdef";
        for (int i = 0; i < NT; ++i) {
            const auto& r = results[i];
            std::vector<std::pair<double, std::string>> ex;
            for (int m1 = 0; m1 < 6; ++m1)
                for (int m2 = m1; m2 < 6; ++m2)
                    if (r.k_by_man[m1][m2] > 0.0) {
                        std::string nm; nm += mnames[m1]; nm += '+'; nm += mnames[m2];
                        ex.push_back({r.k_by_man[m1][m2], nm});
                    }
            std::sort(ex.begin(), ex.end(), [](auto& a, auto& b) { return a.first > b.first; });
            printf("%.4f %.4f %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e",
                   tasks[i].first, tasks[i].second, r.k_qu, r.k_inel, r.k_SR, r.k_el,
                   r.k_qu_by_L[0], r.k_qu_by_L[2], r.k_qu_by_L[4],
                   std::real(r.S00), std::imag(r.S00), r.sum_S_inel_L0, r.P_SR_L0);
            for (int k = 0; k < std::min<int>(5, ex.size()); ++k)
                printf(" %s:%.3e", ex[k].second.c_str(), ex[k].first);
            printf("\n");
        }
        fflush(stdout);
        return 0;
    }
    return 0;
}
