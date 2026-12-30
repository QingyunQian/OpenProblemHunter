// SPDX-License-Identifier: Apache-2.0
// Exact adiabatic dipolar pair-potential diagonalizer and Johnson (1978)
// multichannel Q-space bound-state solver for CaOH(010, N=1) (PC-014946).
#include <algorithm>
#include <array>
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
#include <tuple>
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
void LAP_DSYTRF(const char* uplo, const int* n, double* a, const int* lda, int* ipiv,
                   double* work, const int* lwork, int* info);
void LAP_DSYTRI(const char* uplo, const int* n, double* a, const int* lda, int* ipiv,
                   double* work, int* info);
}

static constexpr double PI = 3.1415926535897932384626433832795;
static constexpr double EH_TO_MHZ = 6.579683920502e9;
static constexpr double EH_TO_UK = 3.1577502480407e11;
static constexpr double KB_MK_TO_MHZ = 20.836619123327574;
static constexpr double DEBYE_TO_AU = 0.393430307;
static constexpr double DEBYE_VCM_TO_MHZ = 0.5034116567542709;
static constexpr double AMU_TO_ME = 1822.888486209;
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
static void init_fact() { FACT[0] = 1.0; for (int i = 1; i < 64; ++i) FACT[i] = FACT[i - 1] * i; }

static double w3j_2(int j1, int j2, int j3, int m1, int m2, int m3) {
    if (m1 + m2 + m3 != 0 || std::abs(m1) > j1 || std::abs(m2) > j2 || std::abs(m3) > j3) return 0.0;
    if (j3 < std::abs(j1 - j2) || j3 > j1 + j2 || ((j1 + j2 + j3) & 1) != 0) return 0.0;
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

struct MonState { int ell, mN, mS2, mI2; int mF() const { return mN + (mS2 + mI2) / 2; } };

struct Monomer24 {
    static constexpr int NB = 24;
    std::vector<MonState> basis;
    double H_ld[NB][NB]{}, H_sr[NB][NB]{}, H_IS[NB][NB]{}, H_dip[NB][NB]{}, Ry[NB][NB]{};
    double C1[3][NB][NB]{}, C2[5][NB][NB]{};

    static double Ckq(int k, int q, int e1, int m1, int e2, int m2) {
        if (e1 != e2) return 0.0;
        return ((std::abs(m1 - e1) & 1) ? -1.0 : 1.0) * 3.0 * w3j_int(1, k, 1, -e1, 0, e2) * w3j_int(1, k, 1, -m1, q, m2);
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

    Monomer24() {
        for (int ell : {-1, 1})
            for (int mN : {-1, 0, 1})
                for (int mS2 : {-1, 1})
                    for (int mI2 : {-1, 1})
                        basis.push_back({ell, mN, mS2, mI2});
        for (int i = 0; i < NB; ++i) {
            auto [e1, n1, s1, i1] = basis[i];
            for (int j = 0; j < NB; ++j) {
                auto [e2, n2, s2, i2] = basis[j];
                if (e1 == -e2 && n1 == n2 && s1 == s2 && i1 == i2) H_ld[i][j] = 1.0;
                if (e1 == e2 && i1 == i2) {
                    double v = 0.0;
                    for (int q = -1; q <= 1; ++q) {
                        double sgn = (std::abs(q) & 1) ? -1.0 : 1.0;
                        v += sgn * Nsph(q, n1, n2) * Ssph(-q, s1, s2);
                        v -= e1 * sgn * Ckq(1, q, e1, n1, e2, n2) * Ssph(-q, s1, s2);
                    }
                    H_sr[i][j] = v;
                }
                if (e1 == e2 && n1 == n2) {
                    double v = 0.0;
                    for (int q = -1; q <= 1; ++q)
                        v += ((std::abs(q) & 1) ? -1.0 : 1.0) * Ssph(q, i1, i2) * Ssph(-q, s1, s2);
                    H_IS[i][j] = v;
                }
                if (e1 == e2) {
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
                    H_dip[i][j] = v;
                }
                if (e1 == e2 && s1 == s2 && i1 == i2) {
                    for (int q = -1; q <= 1; ++q) C1[q + 1][i][j] = Ckq(1, q, e1, n1, e2, n2);
                    for (int q = -2; q <= 2; ++q) C2[q + 2][i][j] = Ckq(2, q, e1, n1, e2, n2);
                }
                if (e2 == -e1 && n2 == -n1 && s2 == -s1 && i2 == -i1)
                    Ry[j][i] = (std::abs(basis[i].mF()) & 1) ? -1.0 : 1.0;
            }
        }
    }

    struct Dressed {
        double eval_au[NB]{};
        double U[NB][NB]{};
        double dq[3][NB][NB]{};
        int mF[NB]{}, ry_partner[NB]{};
        double ry_phase[NB]{};
    };

    Dressed solve_diagX(double E_vcm, double U0_mK) const {
        Dressed dm{};
        double H[NB][NB]{};
        double U0_MHz = U0_mK * KB_MK_TO_MHZ;
        for (int i = 0; i < NB; ++i)
            for (int j = 0; j < NB; ++j)
                H[i][j] = GAMMA_SR_MHZ * H_sr[i][j] + Q_ELL_MHZ * H_ld[i][j] +
                          B_F_MHZ * H_IS[i][j] + C_DIP_MHZ * H_dip[i][j] -
                          D_DIPOLE_DEBYE * DEBYE_VCM_TO_MHZ * E_vcm * C1[1][i][j] -
                          U0_MHz * RATIO_A2_A0 * (-0.5 * C2[2][i][j]);

        struct Item { double E; std::vector<double> v; int mF; };
        std::vector<Item> items;
        for (int m = 0; m <= 2; ++m) {
            std::vector<int> idx;
            for (int i = 0; i < NB; ++i) if (basis[i].mF() == m) idx.push_back(i);
            int n = idx.size();
            std::vector<double> A(n * n), W(n);
            for (int a = 0; a < n; ++a)
                for (int b = 0; b < n; ++b)
                    A[a + b * n] = H[idx[a]][idx[b]];
            int lwork = 1 + 6 * n + 2 * n * n, liwork = 3 + 5 * n, info = 0;
            std::vector<double> work(lwork); std::vector<int> iwork(liwork);
            char jobz = 'V', uplo = 'U';
            LAP_DSYEVD(&jobz, &uplo, &n, A.data(), &n, W.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
            for (int k = 0; k < n; ++k) {
                std::vector<double> v(NB, 0.0);
                for (int a = 0; a < n; ++a) v[idx[a]] = A[a + k * n];
                items.push_back({W[k], v, m});
                if (m > 0) {
                    std::vector<double> vm(NB, 0.0);
                    for (int a = 0; a < NB; ++a)
                        for (int b = 0; b < NB; ++b)
                            vm[a] += Ry[a][b] * v[b];
                    items.push_back({W[k], vm, -m});
                }
            }
        }
        std::sort(items.begin(), items.end(), [](const Item& a, const Item& b) {
            if (std::abs(a.E - b.E) > 1e-10) return a.E < b.E;
            return a.mF < b.mF;
        });
        double E0 = items[0].E;
        for (int k = 0; k < NB; ++k) {
            dm.eval_au[k] = (items[k].E - E0) / EH_TO_MHZ;
            dm.mF[k] = items[k].mF;
            for (int a = 0; a < NB; ++a) dm.U[a][k] = items[k].v[a];
        }
        for (int k = 0; k < NB; ++k) {
            double rvk[NB]{};
            for (int a = 0; a < NB; ++a)
                for (int b = 0; b < NB; ++b) rvk[a] += Ry[a][b] * dm.U[b][k];
            double best = 0.0; int bp = -1;
            for (int l = 0; l < NB; ++l) {
                double ov = 0.0;
                for (int a = 0; a < NB; ++a) ov += dm.U[a][l] * rvk[a];
                if (std::abs(ov) > std::abs(best)) { best = ov; bp = l; }
            }
            dm.ry_partner[k] = bp;
            dm.ry_phase[k] = (best >= 0 ? 1.0 : -1.0);
        }
        for (int q = 0; q < 3; ++q) {
            double tmp[NB][NB]{};
            for (int a = 0; a < NB; ++a)
                for (int b = 0; b < NB; ++b) {
                    double s = 0.0;
                    for (int c = 0; c < NB; ++c) s += C1[q][a][c] * dm.U[c][b];
                    tmp[a][b] = s;
                }
            for (int a = 0; a < NB; ++a)
                for (int b = 0; b < NB; ++b) {
                    double s = 0.0;
                    for (int c = 0; c < NB; ++c) s += dm.U[c][a] * tmp[c][b];
                    dm.dq[q][a][b] = s;
                }
        }
        return dm;
    }
};

struct SymCh {
    int n_terms, a[2], b[2], L, ML[2];
    double coeff[2], Eth;
    int m1, m2;
};

static double pair_T2p(const Monomer24::Dressed& dm, int a1, int b1, int a2, int b2, int p) {
    auto raw = [&](int x1, int y1, int x2, int y2) -> double {
        double s = 0.0;
        for (int p1 = -1; p1 <= 1; ++p1) {
            int p2 = -p - p1;
            if (std::abs(p2) > 1) continue;
            s += w3j_int(1, 1, 2, p1, p2, p) * dm.dq[p1 + 1][x1][x2] * dm.dq[p2 + 1][y1][y2];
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

static void build_M0_Ry1(const Monomer24::Dressed& dm, int Lmax, int ML_cut,
                         std::vector<SymCh>& chs, std::vector<double>& C3_mat) {
    chs.clear();
    struct Raw { int a, b, L, ML; double Eth; };
    std::vector<Raw> raw;
    for (int a = 0; a < 24; ++a)
        for (int b = a; b < 24; ++b) {
            int ML = -(dm.mF[a] + dm.mF[b]);
            if (std::abs(ML) > ML_cut) continue;
            double Eth = dm.eval_au[a] + dm.eval_au[b];
            for (int L = 0; L <= Lmax; L += 2)
                if (std::abs(ML) <= L) raw.push_back({a, b, L, ML, Eth});
        }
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
        int m1 = r.a / 4, m2 = r.b / 4;
        if (j == i) {
            used[i] = true;
            if (ph > 0) {
                SymCh sc{}; sc.n_terms = 1; sc.a[0] = r.a; sc.b[0] = r.b; sc.L = r.L; sc.ML[0] = r.ML;
                sc.coeff[0] = 1.0; sc.Eth = r.Eth; sc.m1 = m1; sc.m2 = m2; chs.push_back(sc);
            }
        } else {
            used[i] = used[j] = true;
            SymCh sc{}; sc.n_terms = 2;
            sc.a[0] = r.a; sc.b[0] = r.b; sc.ML[0] = r.ML; sc.coeff[0] = 1.0 / std::sqrt(2.0);
            sc.a[1] = raw[j].a; sc.b[1] = raw[j].b; sc.ML[1] = raw[j].ML; sc.coeff[1] = ph / std::sqrt(2.0);
            sc.L = r.L; sc.Eth = r.Eth; sc.m1 = m1; sc.m2 = m2; chs.push_back(sc);
        }
    }
    int N = chs.size();
    C3_mat.assign(size_t(N) * N, 0.0);
    double pref = -std::sqrt(30.0) * D_DIPOLE_AU * D_DIPOLE_AU;
    std::map<std::pair<int, int>, int> pmap;
    std::vector<std::pair<int, int>> pairs;
    auto gid = [&](int a, int b) {
        auto k = std::make_pair(a, b); auto it = pmap.find(k);
        if (it != pmap.end()) return it->second;
        int id = pairs.size(); pmap[k] = id; pairs.push_back(k); return id;
    };
    std::vector<std::array<int, 2>> pid(N);
    for (int i = 0; i < N; ++i) for (int t = 0; t < chs[i].n_terms; ++t) pid[i][t] = gid(chs[i].a[t], chs[i].b[t]);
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
            if (std::abs(ci.L - cj.L) > 2 || (ci.L == 0 && cj.L == 0)) continue;
            double sum = 0.0;
            for (int ti = 0; ti < ci.n_terms; ++ti)
                for (int tj = 0; tj < cj.n_terms; ++tj) {
                    int p = ci.ML[ti] - cj.ML[tj];
                    if (std::abs(p) > 2) continue;
                    double ang = angular_C2p_raw(ci.L, ci.ML[ti], cj.L, cj.ML[tj], p);
                    if (ang != 0.0) sum += ci.coeff[ti] * cj.coeff[tj] * ang * T2[((p + 2) * NP + pid[i][ti]) * NP + pid[j][tj]];
                }
            C3_mat[size_t(i) * N + j] = C3_mat[size_t(j) * N + i] = pref * sum;
        }
    }
}

static double riccati_k_logderiv(int L, double z) {
    if (L == 0) return -1.0;
    double r = 1.0 + 1.0 / z;
    for (int l = 1; l < L; ++l) r = (2 * l + 1) / z + 1.0 / r;
    return -1.0 / r - double(L) / z;
}

static void invert_real_sym(int N, std::vector<double>& M, std::vector<int>& ipiv, std::vector<double>& work, int lwork) {
    char uplo = 'U'; int info = 0;
    LAP_DSYTRF(&uplo, &N, M.data(), &N, ipiv.data(), work.data(), &lwork, &info);
    if (info != 0) { fprintf(stderr, "dsytrf info=%d\n", info); std::exit(1); }
    LAP_DSYTRI(&uplo, &N, M.data(), &N, ipiv.data(), work.data(), &info);
    if (info != 0) { fprintf(stderr, "dsytri info=%d\n", info); std::exit(1); }
    for (int j = 0; j < N; ++j)
        for (int i = 0; i < j; ++i)
            M[size_t(i) * N + j] = M[size_t(j) * N + i];
}

struct QSystem {
    int NQ;
    std::vector<SymCh> qchs;
    std::vector<double> C3Q;
    std::vector<double> r_out, r_in;
    double phi_SR = 0.0;
};

static void eval_MQ(const QSystem& qs, double E_trial, std::vector<double>& MQ,
                    bool save_G = false, std::vector<std::vector<double>>* G_out_list = nullptr,
                    std::vector<std::vector<double>>* G_in_list = nullptr) {
    int N = qs.NQ;
    std::vector<int> ipiv(N);
    int lwork = -1, info = 0; double wkopt; char uplo = 'U';
    std::vector<double> tmp(N * N, 0.0);
    LAP_DSYTRF(&uplo, &N, tmp.data(), &N, ipiv.data(), &wkopt, &lwork, &info);
    lwork = std::max(N * 4, (int)wkopt);
    std::vector<double> work(lwork);
    std::vector<double> M(N * N), y1_0(N), y2_0(N), diag_a(N), diag_b(N);

    auto propagate_dir = [&](const std::vector<double>& rgrid, bool outward, std::vector<double>& Y,
                             std::vector<std::vector<double>>* Glist) {
        Y.assign(size_t(N) * N, 0.0);
        double r_start = rgrid.front();
        if (outward) {
            double inv2 = 1.0 / (r_start * r_start), inv3 = inv2 / r_start;
            for (int i = 0; i < N; ++i) {
                double Vii = qs.qchs[i].Eth + double(qs.qchs[i].L * (qs.qchs[i].L + 1)) / (2.0 * MU_AU) * inv2 +
                             qs.C3Q[size_t(i) * N + i] * inv3;
                double Wii = 2.0 * MU_AU * (Vii - E_trial);
                if (std::abs(std::sin(qs.phi_SR)) < 1e-12) Y[size_t(i) * N + i] = 1e6;
                else if (Wii < 0.0) Y[size_t(i) * N + i] = std::sqrt(-Wii) / std::tan(qs.phi_SR);
                else Y[size_t(i) * N + i] = std::sqrt(Wii);
            }
        } else {
            for (int i = 0; i < N; ++i) {
                double dE = std::max(1e-12, qs.qchs[i].Eth - E_trial);
                double kap = std::sqrt(2.0 * MU_AU * dE);
                Y[size_t(i) * N + i] = -kap * riccati_k_logderiv(qs.qchs[i].L, kap * r_start);
            }
        }
        if (Glist) Glist->clear();
        for (size_t s = 0; s + 1 < rgrid.size(); ++s) {
            double ra = rgrid[s], rb = rgrid[s + 1];
            double delta = 0.5 * std::abs(rb - ra), rc = 0.5 * (ra + rb);
            double inv2_a = 1.0 / (ra * ra), inv3_a = inv2_a / ra;
            double inv2_c = 1.0 / (rc * rc), inv3_c = inv2_c / rc;
            double inv2_b = 1.0 / (rb * rb), inv3_b = inv2_b / rb;
            for (int i = 0; i < N; ++i) {
                double c3ii = qs.C3Q[size_t(i) * N + i], Lfac = double(qs.qchs[i].L * (qs.qchs[i].L + 1));
                double Esh = 2.0 * MU_AU * (qs.qchs[i].Eth - E_trial);
                double wc = Esh + Lfac * inv2_c + 2.0 * MU_AU * c3ii * inv3_c;
                double wa = Esh + Lfac * inv2_a + 2.0 * MU_AU * c3ii * inv3_a;
                double wb = Esh + Lfac * inv2_b + 2.0 * MU_AU * c3ii * inv3_b;
                diag_a[i] = wa - wc; diag_b[i] = wb - wc;
                if (wc > 1e-20) {
                    double p = std::sqrt(wc), pd = p * delta;
                    if (pd > 30.0) { y1_0[i] = p; y2_0[i] = 0.0; }
                    else { y1_0[i] = p / std::tanh(pd); y2_0[i] = p / std::sinh(pd); }
                } else if (wc < -1e-20) {
                    double p = std::sqrt(-wc), pd = p * delta;
                    y1_0[i] = p / std::tan(pd); y2_0[i] = p / std::sin(pd);
                } else { y1_0[i] = 1.0 / delta; y2_0[i] = 1.0 / delta; }
            }
            double ca = (delta / 3.0) * (2.0 * MU_AU * inv3_a);
            double cc2 = (4.0 * delta / 3.0) * (2.0 * MU_AU * inv3_c);
            double cb = (delta / 3.0) * (2.0 * MU_AU * inv3_b);

            for (int j = 0; j < N; ++j) {
                size_t col = size_t(j) * N;
                for (int i = 0; i < j; ++i) M[col + i] = Y[col + i] + ca * qs.C3Q[col + i];
                M[col + j] = Y[col + j] + (y1_0[j] + (delta / 3.0) * diag_a[j]);
            }
            invert_real_sym(N, M, ipiv, work, lwork);
            std::vector<double> G1;
            if (Glist) {
                G1.resize(size_t(N) * N);
                for (int j = 0; j < N; ++j)
                    for (int i = 0; i < N; ++i)
                        G1[size_t(j) * N + i] = M[size_t(j) * N + i] * y2_0[j];
            }
            for (int j = 0; j < N; ++j) {
                size_t col = size_t(j) * N; double y2j = y2_0[j];
                for (int i = 0; i < j; ++i) M[col + i] = cc2 * qs.C3Q[col + i] - (y2_0[i] * y2j) * M[col + i];
                M[col + j] = 2.0 * y1_0[j] - (y2j * y2j) * M[col + j];
            }
            invert_real_sym(N, M, ipiv, work, lwork);
            if (Glist) {
                std::vector<double> G2(size_t(N) * N), Gtot(size_t(N) * N, 0.0);
                for (int j = 0; j < N; ++j)
                    for (int i = 0; i < N; ++i)
                        G2[size_t(j) * N + i] = M[size_t(j) * N + i] * y2_0[j];
                for (int j = 0; j < N; ++j)
                    for (int k = 0; k < N; ++k) {
                        double g2kj = G2[size_t(j) * N + k];
                        for (int i = 0; i < N; ++i)
                            Gtot[size_t(j) * N + i] += G1[size_t(k) * N + i] * g2kj;
                    }
                Glist->push_back(std::move(Gtot));
            }
            for (int j = 0; j < N; ++j) {
                size_t col = size_t(j) * N; double y2j = y2_0[j];
                for (int i = 0; i < j; ++i) Y[col + i] = cb * qs.C3Q[col + i] - (y2_0[i] * y2j) * M[col + i];
                Y[col + j] = (y1_0[j] + (delta / 3.0) * diag_b[j]) - (y2j * y2j) * M[col + j];
            }
            for (int j = 0; j < N; ++j)
                for (int i = 0; i < j; ++i) Y[size_t(i) * N + j] = Y[size_t(j) * N + i];
        }
    };

    std::vector<double> Yout, Zin;
    propagate_dir(qs.r_out, true, Yout, save_G ? G_out_list : nullptr);
    propagate_dir(qs.r_in, false, Zin, save_G ? G_in_list : nullptr);
    MQ.resize(size_t(N) * N);
    for (size_t k = 0; k < MQ.size(); ++k) MQ[k] = Yout[k] + Zin[k];
}

int main(int argc, char** argv) {
    init_fact();
    Monomer24 mon;
    if (argc < 2) return 1;
    std::string mode = argv[1];

    if (mode == "adiab") {
        double E_vcm = std::atof(argv[2]), U0_mK = std::atof(argv[3]);
        int Lmax = std::atoi(argv[4]);
        auto dm = mon.solve_diagX(E_vcm, U0_mK);
        std::vector<SymCh> chs; std::vector<double> C3;
        build_M0_Ry1(dm, Lmax, 3, chs, C3);
        int N = chs.size();
        double E_dd = 2.0 * dm.eval_au[15];
        printf("# Adiabatic curves at E=%.2f V/cm (U0=%.2f mK, Lmax=%d, N=%d)\n", E_vcm, U0_mK, Lmax, N);
        const char* mnames = "abcdef";
        std::vector<double> Rs = {150, 200, 250, 300, 350, 400, 450, 500, 600, 750, 1000, 1500};
        int lwork = 1 + 6 * N + 2 * N * N, liwork = 3 + 5 * N, info = 0;
        std::vector<double> work(lwork), A(size_t(N) * N), W(N);
        std::vector<int> iwork(liwork);
        for (double R : Rs) {
            double inv2 = 1.0 / (R * R), inv3 = inv2 / R;
            for (int j = 0; j < N; ++j)
                for (int i = 0; i < N; ++i)
                    A[size_t(j) * N + i] = C3[size_t(j) * N + i] * inv3;
            for (int i = 0; i < N; ++i)
                A[size_t(i) * N + i] += chs[i].Eth + double(chs[i].L * (chs[i].L + 1)) / (2.0 * MU_AU) * inv2;
            char jobz = 'V', uplo = 'U';
            LAP_DSYEVD(&jobz, &uplo, &N, A.data(), &N, W.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
            printf("R=%6.1f a0:\n", R);
            int shown = 0;
            for (int k = 0; k < N; ++k) {
                double e_uK = (W[k] - E_dd) * EH_TO_UK;
                if (e_uK >= -150.0 && e_uK <= 300.0) {
                    double p_man[6][6]{}, p_L[10]{};
                    for (int i = 0; i < N; ++i) {
                        double p = A[size_t(k) * N + i] * A[size_t(k) * N + i];
                        p_man[chs[i].m1][chs[i].m2] += p;
                        if (chs[i].L < 10) p_L[chs[i].L] += p;
                    }
                    std::vector<std::pair<double, std::string>> top;
                    for (int m1 = 0; m1 < 6; ++m1)
                        for (int m2 = m1; m2 < 6; ++m2)
                            if (p_man[m1][m2] > 0.05) {
                                std::string s; s += mnames[m1]; s += '+'; s += mnames[m2];
                                top.push_back({p_man[m1][m2], s});
                            }
                    std::sort(top.begin(), top.end(), [](auto& x, auto& y){ return x.first > y.first; });
                    printf("  nu=%3d: E=%+7.2f uK | L0=%.2f L2=%.2f L4=%.2f |", k, e_uK, p_L[0], p_L[2], p_L[4]);
                    for (int t = 0; t < std::min<int>(3, top.size()); ++t)
                        printf(" %s:%.0f%%", top[t].second.c_str(), top[t].first * 100.0);
                    printf("\n");
                    if (++shown >= 22) break;
                }
            }
        }
        fflush(stdout);
        return 0;
    }

    if (mode == "qbound") {
        double E_vcm = std::atof(argv[2]), U0_mK = std::atof(argv[3]);
        int Lmax = std::atoi(argv[4]);
        std::string qmode = argv[5];
        double phi_SR = std::atof(argv[6]);
        double Emin_uK = std::atof(argv[7]), Emax_uK = std::atof(argv[8]);
        int nscan = std::atoi(argv[9]);
        double Ecut_uK = (argc >= 11) ? std::atof(argv[10]) : Emax_uK;

        auto dm = mon.solve_diagX(E_vcm, U0_mK);
        std::vector<SymCh> all_chs; std::vector<double> all_C3;
        build_M0_Ry1(dm, Lmax, 3, all_chs, all_C3);
        double E_dd = 2.0 * dm.eval_au[15];
        double E_ref_open = E_dd + Ecut_uK / EH_TO_UK;

        std::vector<int> qidx;
        for (int i = 0; i < (int)all_chs.size(); ++i) {
            if (all_chs[i].Eth <= E_ref_open + 1e-12) continue;
            int m1 = all_chs[i].m1, m2 = all_chs[i].m2;
            bool keep = false;
            if (qmode == "all") keep = true;
            else if (qmode == "ce") keep = (m1 == 2 && m2 == 4);
            else if (qmode == "cf") keep = (m1 == 2 && m2 == 5);
            else if (qmode == "ce_cf") keep = (m1 == 2 && (m2 == 4 || m2 == 5));
            else if (qmode == "cross") keep = ((m1 == 1 || m1 == 2) && (m2 == 4 || m2 == 5));
            if (keep) qidx.push_back(i);
        }
        int NQ = qidx.size();
        printf("# Q-space bound states at E=%.2f V/cm (qmode=%s, NQ=%d, phi_SR=%.3f, range=[%.1f, %.1f] uK)\n",
               E_vcm, qmode.c_str(), NQ, phi_SR, Emin_uK, Emax_uK);
        if (NQ == 0) return 0;

        QSystem qs;
        qs.NQ = NQ; qs.phi_SR = phi_SR;
        qs.qchs.resize(NQ); qs.C3Q.resize(size_t(NQ) * NQ);
        int Nall = all_chs.size();
        double min_Eth_uK = 1e9;
        for (int i = 0; i < NQ; ++i) {
            qs.qchs[i] = all_chs[qidx[i]];
            min_Eth_uK = std::min(min_Eth_uK, (qs.qchs[i].Eth - E_dd) * EH_TO_UK);
            for (int j = 0; j < NQ; ++j)
                qs.C3Q[size_t(i) * NQ + j] = all_C3[size_t(qidx[i]) * Nall + qidx[j]];
        }
        printf("# Lowest Q-space threshold: %+.2f uK above d3+d3 (Ecut=%.1f uK)\n", min_Eth_uK, Ecut_uK);
        if (Emax_uK > min_Eth_uK - 0.5) {
            Emax_uK = min_Eth_uK - 0.5;
            if (Emax_uK <= Emin_uK) { printf("# Scan window above lowest Q threshold.\n"); return 0; }
        }

        double r_match = 280.0;
        {
            double r = 30.0; qs.r_out.push_back(r);
            while (r < r_match - 1e-9) { r = std::min(r_match, r * std::exp(0.035)); qs.r_out.push_back(r); }
            r = 3000.0; qs.r_in.push_back(r);
            while (r > r_match + 1e-9) { r = std::max(r_match, r * std::exp(-0.040)); qs.r_in.push_back(r); }
        }

        int lwork = 1 + 6 * NQ + 2 * NQ * NQ, liwork = 3 + 5 * NQ, info = 0;
        std::vector<double> work(lwork), MQ, W(NQ);
        std::vector<int> iwork(liwork);
        auto count_neg = [&](double e_uK, std::vector<double>& evals, std::vector<double>& M_out) -> int {
            eval_MQ(qs, E_dd + e_uK / EH_TO_UK, M_out, false);
            std::vector<double> A = M_out;
            char jobz = 'N', uplo = 'U';
            LAP_DSYEVD(&jobz, &uplo, &NQ, A.data(), &NQ, evals.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
            int neg = 0;
            for (double v : evals) if (v < 0.0) ++neg;
            return neg;
        };

        std::vector<double> Egrid(nscan);
        std::vector<int> neg_grid(nscan, 0);
        for (int i = 0; i < nscan; ++i) Egrid[i] = Emin_uK + (Emax_uK - Emin_uK) * i / std::max(1, nscan - 1);
        #pragma omp parallel for schedule(dynamic)
        for (int i = 0; i < nscan; ++i) {
            std::vector<double> M_loc, W_loc(NQ), wk(lwork);
            std::vector<int> iwk(liwork);
            eval_MQ(qs, E_dd + Egrid[i] / EH_TO_UK, M_loc, false);
            char jz = 'N', up = 'U'; int inf = 0;
            LAP_DSYEVD(&jz, &up, &NQ, M_loc.data(), &NQ, W_loc.data(), wk.data(), &lwork, iwk.data(), &liwork, &inf);
            int neg = 0;
            for (double v : W_loc) if (v < 0.0) ++neg;
            neg_grid[i] = neg;
        }
        std::vector<std::tuple<double, double, int, int>> brackets;
        for (int i = 1; i < nscan; ++i) {
            if (neg_grid[i] > neg_grid[i - 1]) brackets.push_back({Egrid[i - 1], Egrid[i], neg_grid[i - 1], neg_grid[i]});
        }
        std::vector<double> roots;
        for (auto [lo, hi, n_lo, n_hi] : brackets) {
            for (int target = n_lo + 1; target <= n_hi; ++target) {
                double a = lo, c = hi;
                for (int it = 0; it < 26; ++it) {
                    double mid = 0.5 * (a + c);
                    if (count_neg(mid, W, MQ) >= target) c = mid; else a = mid;
                }
                roots.push_back(0.5 * (a + c));
            }
        }
        printf("# Found %zu exact coupled-channel Q-space bound states in [%.1f, %.1f] uK:\n", roots.size(), Emin_uK, Emax_uK);
        const char* mnames = "abcdef";
        for (size_t idx = 0; idx < roots.size(); ++idx) {
            double Er_uK = roots[idx];
            double Er_au = E_dd + Er_uK / EH_TO_UK;
            std::vector<std::vector<double>> G_out, G_in;
            eval_MQ(qs, Er_au, MQ, true, &G_out, &G_in);
            std::vector<double> A = MQ;
            char jobz = 'V', uplo = 'U';
            LAP_DSYEVD(&jobz, &uplo, &NQ, A.data(), &NQ, W.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
            int best_k = 0;
            for (int k = 1; k < NQ; ++k) if (std::abs(W[k]) < std::abs(W[best_k])) best_k = k;
            std::vector<double> v0(NQ);
            for (int i = 0; i < NQ; ++i) v0[i] = A[size_t(best_k) * NQ + i];

            int n_out = qs.r_out.size(), n_in = qs.r_in.size();
            std::vector<std::vector<double>> psi_out(n_out, std::vector<double>(NQ, 0.0));
            std::vector<std::vector<double>> psi_in(n_in, std::vector<double>(NQ, 0.0));
            psi_out[n_out - 1] = v0;
            for (int s = n_out - 2; s >= 0; --s)
                for (int i = 0; i < NQ; ++i) {
                    double sum = 0.0;
                    for (int j = 0; j < NQ; ++j) sum += G_out[s][size_t(j) * NQ + i] * psi_out[s + 1][j];
                    psi_out[s][i] = sum;
                }
            psi_in[n_in - 1] = v0;
            for (int s = n_in - 2; s >= 0; --s)
                for (int i = 0; i < NQ; ++i) {
                    double sum = 0.0;
                    for (int j = 0; j < NQ; ++j) sum += G_in[s][size_t(j) * NQ + i] * psi_in[s + 1][j];
                    psi_in[s][i] = sum;
                }
            std::vector<double> Rall;
            std::vector<std::vector<double>> Pall;
            for (int s = 0; s < n_out; ++s) { Rall.push_back(qs.r_out[s]); Pall.push_back(psi_out[s]); }
            for (int s = n_in - 2; s >= 0; --s) { Rall.push_back(qs.r_in[s]); Pall.push_back(psi_in[s]); }

            double norm = 0.0, avgR = 0.0, avgR2 = 0.0, p_gt150 = 0.0, p_gt300 = 0.0;
            double p_man[6][6]{}, p_L[10]{};
            std::vector<double> p_ch(NQ, 0.0);
            for (size_t s = 0; s + 1 < Rall.size(); ++s) {
                double dr = Rall[s + 1] - Rall[s], rmid = 0.5 * (Rall[s] + Rall[s + 1]);
                double d0 = 0.0, d1 = 0.0;
                for (int i = 0; i < NQ; ++i) {
                    double w0 = Pall[s][i] * Pall[s][i], w1 = Pall[s + 1][i] * Pall[s + 1][i];
                    double w = 0.5 * (w0 + w1) * dr;
                    d0 += w0; d1 += w1;
                    p_man[qs.qchs[i].m1][qs.qchs[i].m2] += w;
                    p_ch[i] += w;
                    if (qs.qchs[i].L < 10) p_L[qs.qchs[i].L] += w;
                }
                double wtot = 0.5 * (d0 + d1) * dr;
                norm += wtot; avgR += wtot * rmid; avgR2 += wtot * rmid * rmid;
                if (rmid > 150.0) p_gt150 += wtot;
                if (rmid > 300.0) p_gt300 += wtot;
            }
            avgR /= norm; avgR2 /= norm; p_gt150 /= norm; p_gt300 /= norm;
            std::vector<std::pair<double, std::string>> top;
            for (int m1 = 0; m1 < 6; ++m1)
                for (int m2 = m1; m2 < 6; ++m2)
                    if (p_man[m1][m2] / norm > 0.02) {
                        std::string s; s += mnames[m1]; s += '+'; s += mnames[m2];
                        top.push_back({p_man[m1][m2] / norm, s});
                    }
            std::sort(top.begin(), top.end(), [](auto& x, auto& y){ return x.first > y.first; });
            printf("  State %2zu: E_r=%+7.2f uK (E_b=%6.2f uK) | <R>=%6.1f rms=%6.1f P(>150)=%.2f P(>300)=%.2f | L0=%.2f L2=%.2f L4=%.2f |",
                   idx, Er_uK, min_Eth_uK - Er_uK, avgR, std::sqrt(avgR2), p_gt150, p_gt300,
                   p_L[0] / norm, p_L[2] / norm, p_L[4] / norm);
            for (int t = 0; t < std::min<int>(3, top.size()); ++t)
                printf(" %s:%.1f%%", top[t].second.c_str(), top[t].first * 100.0);
            std::map<std::string, double> hf_w;
            for (int i = 0; i < NQ; ++i) {
                char hb[32];
                snprintf(hb, sizeof(hb), "%c%d+%c%d", mnames[qs.qchs[i].m1], (qs.qchs[i].a[0] % 4) + 1,
                         mnames[qs.qchs[i].m2], (qs.qchs[i].b[0] % 4) + 1);
                hf_w[hb] += p_ch[i] / norm;
            }
            std::vector<std::pair<double, std::string>> hfv;
            for (auto& kv : hf_w) hfv.push_back({kv.second, kv.first});
            std::sort(hfv.rbegin(), hfv.rend());
            printf(" | HF:");
            for (int t = 0; t < std::min(3, (int)hfv.size()); ++t)
                if (hfv[t].first >= 0.05) printf(" %s:%.0f%%", hfv[t].second.c_str(), 100.0 * hfv[t].first);
            printf(" | |lam|=%.1e\n", std::abs(W[best_k]));
        }
        fflush(stdout);
        return 0;
    }
    return 0;
}
