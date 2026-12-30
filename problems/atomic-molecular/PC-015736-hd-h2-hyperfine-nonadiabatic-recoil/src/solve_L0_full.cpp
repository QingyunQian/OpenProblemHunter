#include "qintegrals.hpp"
#include <omp.h>
#include <vector>
#include <string>
#include <algorithm>
#include <chrono>
#include <cstring>

inline QC compute_sq_diff_r1_m3(const QC& a, const QC& b, const QC& c) {
    QC z = 0.5Q*(a+c), d = 0.5Q*(a-c);
    if (qnorm2(d) < 0.0625Q * qnorm2(z)) {
        QC L = z + b, iL = QC(1)/L, iz = QC(1)/z;
        QC iz2 = iz*iz, iz3 = iz2*iz, d2 = d*d;
        QC s_sq(0, 0), d2k(1, 0), M = iL;
        Q fact2k = 1.0Q;
        for (int k = 0; k < 55; ++k) {
            if (k > 0) {
                fact2k *= Q(2*k - 1) * Q(2*k);
                M = M * (Q(2*k - 1) * Q(2*k) * iL * iL);
            }
            Q p1 = Q(2*k + 1), p2 = Q(2*k + 2), p3 = Q(2*k + 3);
            QC int_s2 = M * (2.0Q*iz3 + 2.0Q*iz2*p1*iL + iz*p1*p2*iL*iL);
            Q c_t2 = 2.0Q / (fact2k * p3);
            QC add = 0.5Q * d2k * c_t2 * int_s2;
            s_sq += add;
            if (k > 4 && qnorm2(add) < 1e-70Q * qnorm2(s_sq)) break;
            d2k = d2k * d2;
        }
        return s_sq;
    } else {
        auto eval_p = [](const QC& L, QC cm3, QC cm2, QC cm1, QC c0, QC c1) -> QC {
            QC lnL = qlog(L), iL = QC(1)/L;
            return -0.5Q*cm3*L*L*(lnL - 1.5Q) + cm2*L*(lnL - 1.0Q) - cm1*lnL + c0*iL + c1*iL*iL;
        };
        QC iz = QC(1)/z, iz2 = iz*iz, iz3 = iz2*iz;
        QC id = QC(1)/d, id2 = id*id, id3 = id2*id;
        QC L1 = b + c, L2 = a + b;
        auto conv5 = [&](QC p0, QC p1, QC p2, QC q0, QC q1, QC q2, const QC& L) -> QC {
            return eval_p(L, p0*q0, p0*q1 + p1*q0, p0*q2 + p1*q1 + p2*q0, p1*q2 + p2*q1, p2*q2);
        };
        QC s2t2 = conv5(2*iz3, 2*iz2, iz,  2*id3, -2*id2,  id, L1) + conv5(2*iz3, 2*iz2, iz, -2*id3, -2*id2, -id, L2);
        return 0.5Q * s2t2;
    }
}

struct BasisFunc { Q ar, ai, b, g; };
struct FlatBasis {
    std::vector<BasisFunc> pairs;
    std::vector<int> pair_idx, is_im;
    int N() const { return (int)pair_idx.size(); }
    void add(Q ar, Q ai, Q b, Q g) {
        int p = (int)pairs.size();
        pairs.push_back({ar, ai, b, g});
        pair_idx.push_back(p); is_im.push_back(0);
        if (ai != 0.0Q) { pair_idx.push_back(p); is_im.push_back(1); }
    }
};

inline Q qrand_seq(int n, int prime) {
    Q v = Q(n) * Q(n + 1) * 0.5Q * sqrtq(Q(prime));
    return v - floorq(v);
}

struct SystemParams {
    std::string name;
    Q M1, M2, Z1, Z2, g1, g2;
    Q mu1, mu2, c1, c2; // c_a = +mu_a*(2*mu_a - 1)/4 * Z_a > 0! U_B = c1/r1 + c2/r2!
    void init(std::string nm, Q m1, Q m2, Q z1, Q z2, Q gg1, Q gg2) {
        name = nm; M1 = m1; M2 = m2; Z1 = z1; Z2 = z2; g1 = gg1; g2 = gg2;
        mu1 = M1 / (1.0Q + M1);
        mu2 = M2 / (1.0Q + M2);
        c1 = mu1 * (2.0Q * mu1 - 1.0Q) * 0.25Q * Z1;
        c2 = mu2 * (2.0Q * mu2 - 1.0Q) * 0.25Q * Z2;
    }
};

inline void print_q(const char* label, Q val, int prec = 12) {
    char buf[128];
    quadmath_snprintf(buf, sizeof(buf), "%.*Qf", prec, val);
    printf("  %-36s = %s\n", label, buf);
}

inline void elem_SH0(const QC& a1, Q b1, Q g1, const QC& a2, Q b2, Q g2,
                     const SystemParams& sp, QC& S_val, QC& H_val) {
    QC a = a1 + a2, b(b1 + b2, 0), c(g1 + g2, 0);
    Perim P; P.init(a, b, c, 3);
    QC G111 = P.G(1, 1, 1);
    S_val = G111;
    QC Te = (b1*b2 + g1*g2)*G111 + 0.5Q*(b1*g2 + g1*b2)*(P.G(1,2,0) + P.G(1,0,2) - P.G(3,0,0));
    QC T1 = (QC(b1*b2) + a1*a2)*G111 + 0.5Q*(b1*a2 + a1*b2)*(P.G(0,2,1) + P.G(2,0,1) - P.G(0,0,3));
    QC T2 = (QC(g1*g2) + a1*a2)*G111 + 0.5Q*(g1*a2 + a1*g2)*(P.G(2,1,0) + P.G(0,1,2) - P.G(0,3,0));
    H_val = 0.5Q*Te + (0.5Q/sp.M1)*T1 + (0.5Q/sp.M2)*T2
            - sp.Z1*P.G(1,0,1) - sp.Z2*P.G(1,1,0) + (sp.Z1*sp.Z2)*P.G(0,1,1);
}

inline QC elem_pe4(const QC& a1, Q b1, Q g1, const QC& a2, Q b2, Q g2) {
    QC a = a1 + a2, b(b1 + b2, 0), c(g1 + g2, 0);
    Q A[6] = { b1*b1+g1*g1, -2.0Q*b1, -2.0Q*g1, b1*g1, b1*g1, -b1*g1 };
    Q B[6] = { b2*b2+g2*g2, -2.0Q*b2, -2.0Q*g2, b2*g2, b2*g2, -b2*g2 };
    Perim P; P.init(a, b, c, 5);
    GammaM1 M1, M2; M1.init_r1(a, b, c, 4); M2.init_r2(a, b, c, 4);
    QC Gm11[6]; compute_gamma_l_m1_m1(a, b, c, 5, Gm11);
    static const int dl[6] = {0, 0, 0, 0, 0, 2};
    static const int dm[6] = {0,-1, 0, 1,-1,-1};
    static const int dn[6] = {0, 0,-1,-1, 1,-1};
    QC sum(0, 0);
    for (int i = 0; i < 6; ++i) {
        if (A[i] == 0.0Q) continue;
        for (int j = 0; j < 6; ++j) {
            if (B[j] == 0.0Q) continue;
            int l = dl[i] + dl[j] + 1, m = dm[i] + dm[j] + 1, n = dn[i] + dn[j] + 1;
            QC val = (m >= 0 && n >= 0) ? P.G(l, m, n)
                   : (m == -1 && n >= 0) ? M1.get(l, n)
                   : (m >= 0 && n == -1) ? M2.get(l, m)
                   : Gm11[l];
            sum += (A[i] * B[j]) * val;
        }
    }
    return sum;
}

inline QC elem_Hret_e1(const QC& a1, Q b1, Q g1, const QC& a2, Q b2, Q g2, Q Z1, Q M1_mass) {
    QC a = a1 + a2, b(b1 + b2, 0), c(g1 + g2, 0);
    Perim P; P.init(a, b, c, 2);
    GammaM1 M1; M1.init_r1(a, b, c, 3);
    QC rd, sq; compute_r1_m2_regular(a, b, c, rd, sq);
    QC t1 = -2.0Q * b1 * b2 * P.G(1, 0, 1);
    QC t2 = -(b1 * a2) * (P.G(0, 1, 1) + M1.get(2, 1) - M1.get(0, 3));
    QC t3 = -(g1 * b2) * (P.G(1, 1, 0) + M1.get(1, 2) - M1.get(3, 0));
    QC t4 = -(g1 * a2) * (0.75Q * P.G(0, 2, 0) - 0.5Q * P.G(0, 0, 2) - 0.5Q * P.G(2, 0, 0) - 0.25Q * sq);
    return (Z1 / (2.0Q * M1_mass)) * (t1 + t2 + t3 + t4);
}
inline QC elem_Hret_e2(const QC& a1, Q b1, Q g1, const QC& a2, Q b2, Q g2, Q Z2, Q M2_mass) {
    return elem_Hret_e1(a1, g1, b1, a2, g2, b2, Z2, M2_mass);
}
inline QC elem_Hret_12(const QC& a1, Q b1, Q g1, const QC& a2, Q b2, Q g2, Q Z1, Q Z2, Q M1_mass, Q M2_mass) {
    QC a = a1 + a2, b(b1 + b2, 0), c(g1 + g2, 0);
    Perim P; P.init(a, b, c, 2);
    GammaM1 MR; MR.init_R(a, b, c, 3);
    QC rd, sqR; compute_r1_m2_regular(b, a, c, rd, sqR);
    QC t1 = -2.0Q * a1 * a2 * P.G(0, 1, 1);
    QC t2 = (a1 * g2) * (MR.get(3, 0) - MR.get(1, 2) - P.G(1, 1, 0));
    QC t3 = -(b1 * a2) * (P.G(1, 0, 1) + MR.get(2, 1) - MR.get(0, 3));
    QC t4 = (b1 * g2) * (0.5Q * P.G(0, 2, 0) + 0.5Q * P.G(0, 0, 2) - 0.75Q * P.G(2, 0, 0) + 0.25Q * sqR);
    return -(Z1 * Z2 / (2.0Q * M1_mass * M2_mass)) * (t1 + t2 + t3 + t4);
}

inline QC elem_E0mH0_invr1(const QC& a1, Q b1, Q g1, const QC& a2, Q b2, Q g2, Q E0, const SystemParams& sp) {
    QC a = a1 + a2, b(b1 + b2, 0), c(g1 + g2, 0);
    Perim P; P.init(a, b, c, 3);
    GammaM1 M1; M1.init_r1(a, b, c, 3);
    QC C0 = QC(E0) + QC(0.5Q*(b1*b1+g1*g1)) + (0.5Q/sp.M1)*(QC(b1*b1)+a1*a1) + (0.5Q/sp.M2)*(QC(g1*g1)+a1*a1);
    QC C_r1 = QC(-b1 / sp.mu1 + sp.Z1);
    QC C_r2 = QC(-g1 / sp.mu2 + sp.Z2);
    QC C_R  = -a1 * (1.0Q/sp.M1 + 1.0Q/sp.M2) - QC(sp.Z1 * sp.Z2);
    QC res = C0 * P.G(1, 0, 1) + C_r1 * M1.get(1, 1) + C_r2 * P.G(1, 0, 0) + C_R * P.G(0, 0, 1);
    res += (0.5Q * b1 * g1) * (P.G(1, 1, 0) + M1.get(1, 2) - M1.get(3, 0));
    res += ((0.5Q / sp.M1) * b1 * a1) * (P.G(0, 1, 1) + M1.get(2, 1) - M1.get(0, 3));
    res += ((0.5Q / sp.M2) * g1 * a1) * (P.G(0, 0, 2) + P.G(2, 0, 0) - P.G(0, 2, 0));
    return res;
}
inline QC elem_E0mH0_invr2(const QC& a1, Q b1, Q g1, const QC& a2, Q b2, Q g2, Q E0, const SystemParams& sp) {
    SystemParams sp2 = sp;
    std::swap(sp2.M1, sp2.M2); std::swap(sp2.Z1, sp2.Z2); std::swap(sp2.mu1, sp2.mu2);
    return elem_E0mH0_invr1(a1, g1, b1, a2, g2, b2, E0, sp2);
}

inline QC elem_4pidelta_prime_r1(const QC& a1, Q b1, Q g1, const QC& a2, Q b2, Q g2, const SystemParams& sp) {
    QC a = a1 + a2, b(b1 + b2, 0), c(g1 + g2, 0);
    Perim P; P.init(a, b, c, 1);
    GammaM1 M1; M1.init_r1(a, b, c, 2);
    QC rd1, sq1, rd2, sq2;
    compute_r1_m2_regular(a, b, c, rd1, sq1);
    compute_r1_m2_regular(c, b, a, rd2, sq2);
    Q fac = sp.mu1 / sp.M1;
    QC t1 = 2.0Q * b2 * M1.get(1, 1);
    QC t2 = (1.0Q - fac) * g2 * (P.G(1, 0, 0) + rd1);
    QC t3 = fac * a2 * (P.G(0, 0, 1) + rd2);
    return t1 + t2 + t3;
}
inline QC elem_4pidelta_prime_r2(const QC& a1, Q b1, Q g1, const QC& a2, Q b2, Q g2, const SystemParams& sp) {
    SystemParams sp2 = sp;
    std::swap(sp2.M1, sp2.M2); std::swap(sp2.Z1, sp2.Z2); std::swap(sp2.mu1, sp2.mu2);
    return elem_4pidelta_prime_r1(a1, g1, b1, a2, g2, b2, sp2);
}

// ============================================================================
// Linear algebra (contiguous-buffer Cholesky + single-region LU!)
// ============================================================================
bool solve_spd_cholesky_quad(int n, std::vector<Q>& K, std::vector<std::vector<Q>>& B, bool negate_sol = true) {
    bool ok = true;
    Q inv_diag = 0;
    std::vector<Q> col_k(n);
    #pragma omp parallel
    {
        for (int k = 0; k < n; ++k) {
            #pragma omp single
            {
                Q d = K[(size_t)k * n + k];
                if (d <= 0.0Q) {
                    printf("  [Cholesky failed at k=%d: d=%.3e, fallback LU]\n", k, (double)d);
                    ok = false;
                } else {
                    Q sq = sqrtq(d);
                    K[(size_t)k * n + k] = sq;
                    inv_diag = 1.0Q / sq;
                }
            }
            if (!ok) break;
            Q id = inv_diag;
            #pragma omp for schedule(static)
            for (int i = k + 1; i < n; ++i) {
                Q v = K[(size_t)i * n + k] * id;
                K[(size_t)i * n + k] = v;
                col_k[i] = v;
            }
            #pragma omp for schedule(dynamic, 12)
            for (int i = k + 1; i < n; ++i) {
                Q lik = col_k[i];
                Q* ri = &K[(size_t)i * n];
                for (int j = k + 1; j <= i; ++j) ri[j] -= lik * col_k[j];
            }
        }
    }
    if (!ok) return false;
    int nrhs = (int)B.size();
    #pragma omp parallel for schedule(static)
    for (int r = 0; r < nrhs; ++r) {
        std::vector<Q>& x = B[r];
        for (int i = 0; i < n; ++i) {
            Q s = x[i]; const Q* ri = &K[(size_t)i * n];
            for (int j = 0; j < i; ++j) s -= ri[j] * x[j];
            x[i] = s / ri[i];
        }
        for (int i = n - 1; i >= 0; --i) {
            Q s = x[i];
            for (int j = i + 1; j < n; ++j) s -= K[(size_t)j * n + i] * x[j];
            x[i] = s / K[(size_t)i * n + i];
        }
        if (negate_sol) for (int i = 0; i < n; ++i) x[i] = -x[i];
    }
    return true;
}

bool solve_lu_quad(int n, std::vector<Q>& A, std::vector<std::vector<Q>>& B) {
    std::vector<int> piv(n);
    for (int i = 0; i < n; ++i) piv[i] = i;
    Q inv_akk_shared = 0;
    bool ok = true;
    #pragma omp parallel
    {
        for (int k = 0; k < n; ++k) {
            #pragma omp single
            {
                int p = k;
                Q maxv = fabsq(A[(size_t)k * n + k]);
                for (int i = k + 1; i < n; ++i) {
                    Q v = fabsq(A[(size_t)i * n + k]);
                    if (v > maxv) { maxv = v; p = i; }
                }
                if (maxv < 1e-32Q) { printf("WARNING: near-singular pivot k=%d\n", k); ok = false; }
                if (p != k) {
                    std::swap(piv[k], piv[p]);
                    Q* rk = &A[(size_t)k * n]; Q* rp = &A[(size_t)p * n];
                    for (int j = 0; j < n; ++j) std::swap(rk[j], rp[j]);
                }
                inv_akk_shared = ok ? (1.0Q / A[(size_t)k * n + k]) : 0.0Q;
            }
            if (!ok) break;
            Q inv_akk = inv_akk_shared;
            Q* rk = &A[(size_t)k * n];
            #pragma omp for schedule(static)
            for (int i = k + 1; i < n; ++i) {
                Q* ri = &A[(size_t)i * n];
                Q mult = ri[k] * inv_akk;
                ri[k] = mult;
                for (int j = k + 1; j < n; ++j) ri[j] -= mult * rk[j];
            }
        }
    }
    if (!ok) return false;
    int nrhs = (int)B.size();
    #pragma omp parallel for schedule(static)
    for (int r = 0; r < nrhs; ++r) {
        std::vector<Q> x(n);
        for (int i = 0; i < n; ++i) x[i] = B[r][piv[i]];
        for (int i = 0; i < n; ++i) {
            Q s = x[i]; const Q* ri = &A[(size_t)i * n];
            for (int j = 0; j < i; ++j) s -= ri[j] * x[j];
            x[i] = s;
        }
        for (int i = n - 1; i >= 0; --i) {
            Q s = x[i]; const Q* ri = &A[(size_t)i * n];
            for (int j = i + 1; j < n; ++j) s -= ri[j] * x[j];
            x[i] = s / ri[i];
        }
        B[r] = std::move(x);
    }
    return true;
}

Q solve_eigenpair(int N, const std::vector<Q>& S, const std::vector<Q>& H, Q sigma, std::vector<Q>& c) {
    std::vector<Q> A((size_t)N * N);
    #pragma omp parallel for schedule(static)
    for (size_t k = 0; k < (size_t)N * N; ++k) A[k] = H[k] - sigma * S[k];
    std::vector<int> piv(N);
    for (int i = 0; i < N; ++i) piv[i] = i;
    Q inv_akk_shared = 0;
    #pragma omp parallel
    {
        for (int k = 0; k < N; ++k) {
            #pragma omp single
            {
                int p = k; Q maxv = fabsq(A[(size_t)k * N + k]);
                for (int i = k + 1; i < N; ++i) {
                    Q v = fabsq(A[(size_t)i * N + k]);
                    if (v > maxv) { maxv = v; p = i; }
                }
                if (p != k) {
                    std::swap(piv[k], piv[p]);
                    Q* rk = &A[(size_t)k * N]; Q* rp = &A[(size_t)p * N];
                    for (int j = 0; j < N; ++j) std::swap(rk[j], rp[j]);
                }
                inv_akk_shared = 1.0Q / A[(size_t)k * N + k];
            }
            Q inv_akk = inv_akk_shared;
            Q* rk = &A[(size_t)k * N];
            #pragma omp for schedule(static)
            for (int i = k + 1; i < N; ++i) {
                Q* ri = &A[(size_t)i * N];
                Q mult = ri[k] * inv_akk;
                ri[k] = mult;
                for (int j = k + 1; j < N; ++j) ri[j] -= mult * rk[j];
            }
        }
    }
    c.assign(N, 0.0Q);
    for (int i = 0; i < N; ++i) c[i] = sinq(Q(i + 1) * 1.23456Q);
    Q E = sigma;
    std::vector<Q> Sc(N), x(N);
    for (int it = 0; it < 20; ++it) {
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < N; ++i) {
            Q s = 0; const Q* row = &S[(size_t)i * N];
            for (int j = 0; j < N; ++j) s += row[j] * c[j];
            Sc[i] = s;
        }
        for (int i = 0; i < N; ++i) x[i] = Sc[piv[i]];
        for (int i = 0; i < N; ++i) {
            Q s = x[i]; const Q* ri = &A[(size_t)i * N];
            for (int j = 0; j < i; ++j) s -= ri[j] * x[j];
            x[i] = s;
        }
        for (int i = N - 1; i >= 0; --i) {
            Q s = x[i]; const Q* ri = &A[(size_t)i * N];
            for (int j = i + 1; j < N; ++j) s -= ri[j] * x[j];
            x[i] = s / ri[i];
        }
        Q norm2 = 0, ray = 0;
        #pragma omp parallel for reduction(+:norm2, ray) schedule(static)
        for (int i = 0; i < N; ++i) {
            Q sS = 0, sH = 0;
            const Q* rS = &S[(size_t)i * N]; const Q* rH = &H[(size_t)i * N];
            for (int j = 0; j < N; ++j) { sS += rS[j] * x[j]; sH += rH[j] * x[j]; }
            norm2 += x[i] * sS; ray += x[i] * sH;
        }
        Q inv_n = 1.0Q / sqrtq(norm2);
        for (int i = 0; i < N; ++i) c[i] = x[i] * inv_n;
        Q E_new = ray / norm2;
        if (it > 2 && fabsq(E_new - E) < 1e-30Q) { E = E_new; break; }
        E = E_new;
    }
    return E;
}

void assemble_SH(const FlatBasis& B, const SystemParams& sp, std::vector<Q>& S, std::vector<Q>& H) {
    int N = B.N(), P = (int)B.pairs.size();
    S.assign((size_t)N * N, 0.0Q);
    H.assign((size_t)N * N, 0.0Q);
    std::vector<int> offset(P);
    int pos = 0;
    for (int p = 0; p < P; ++p) { offset[p] = pos; pos += (B.pairs[p].ai != 0.0Q) ? 2 : 1; }
    #pragma omp parallel for schedule(dynamic, 4)
    for (int i = 0; i < P; ++i) {
        const auto& p1 = B.pairs[i]; QC a1p(p1.ar, p1.ai), a1m(p1.ar, -p1.ai);
        bool im1 = (p1.ai != 0.0Q); int ri = offset[i];
        for (int j = i; j < P; ++j) {
            const auto& p2 = B.pairs[j]; QC a2(p2.ar, p2.ai);
            bool im2 = (p2.ai != 0.0Q); int rj = offset[j];
            QC Sp, Hp, Sm, Hm;
            elem_SH0(a1p, p1.b, p1.g, a2, p2.b, p2.g, sp, Sp, Hp);
            if (im1) elem_SH0(a1m, p1.b, p1.g, a2, p2.b, p2.g, sp, Sm, Hm); else { Sm=Sp; Hm=Hp; }
            auto ss = [&](std::vector<Q>& M, int r, int c, Q v){ M[(size_t)r*N+c]=v; M[(size_t)c*N+r]=v; };
            ss(S, ri, rj, 0.5Q*(Sm.re+Sp.re)); ss(H, ri, rj, 0.5Q*(Hm.re+Hp.re));
            if (im2) { ss(S, ri, rj+1, 0.5Q*(Sp.im+Sm.im)); ss(H, ri, rj+1, 0.5Q*(Hp.im+Hm.im)); }
            if (im1) {
                ss(S, ri+1, rj, 0.5Q*(Sp.im-Sm.im)); ss(H, ri+1, rj, 0.5Q*(Hp.im-Hm.im));
                if (im2) { ss(S, ri+1, rj+1, 0.5Q*(Sm.re-Sp.re)); ss(H, ri+1, rj+1, 0.5Q*(Hm.re-Hp.re)); }
            }
        }
    }
}

template <typename Func>
std::vector<Q> assemble_rhs(const FlatBasis& B_int, const FlatBasis& B0, const std::vector<Q>& c0, Func&& elem_fn) {
    int P1 = (int)B_int.pairs.size(), P2 = (int)B0.pairs.size();
    std::vector<Q> cr2(P2, 0), ci2(P2, 0);
    for (int j = 0; j < B0.N(); ++j) {
        if (B0.is_im[j]) ci2[B0.pair_idx[j]] = c0[j]; else cr2[B0.pair_idx[j]] = c0[j];
    }
    std::vector<Q> vr(P1, 0), vi(P1, 0);
    #pragma omp parallel for schedule(dynamic, 4)
    for (int i = 0; i < P1; ++i) {
        const auto& p1 = B_int.pairs[i]; QC a1p(p1.ar, p1.ai), a1m(p1.ar, -p1.ai);
        bool has_im1 = (p1.ai != 0.0Q); Q sr = 0, si = 0;
        for (int j = 0; j < P2; ++j) {
            const auto& p2 = B0.pairs[j]; QC a2(p2.ar, p2.ai); bool has_im2 = (p2.ai != 0.0Q);
            QC Mp = elem_fn(a1p, p1.b, p1.g, a2, p2.b, p2.g);
            QC Mm = has_im1 ? elem_fn(a1m, p1.b, p1.g, a2, p2.b, p2.g) : Mp;
            sr += 0.5Q * (Mm.re + Mp.re) * cr2[j];
            if (has_im2) sr += 0.5Q * (Mp.im + Mm.im) * ci2[j];
            if (has_im1) {
                si += 0.5Q * (Mp.im - Mm.im) * cr2[j];
                if (has_im2) si += 0.5Q * (Mm.re - Mp.re) * ci2[j];
            }
        }
        vr[i] = sr; vi[i] = si;
    }
    std::vector<Q> out(B_int.N());
    for (int i = 0; i < B_int.N(); ++i) out[i] = B_int.is_im[i] ? vi[B_int.pair_idx[i]] : vr[B_int.pair_idx[i]];
    return out;
}

// ============================================================================
// FUSED 56-OPERATOR 1ST-ORDER EVALUATOR (single j >= i pass!)
// ============================================================================
enum OpIdx {
    OP_PID1=0, OP_PID2, OP_INVR1, OP_INVR2, OP_INVR,
    OP_INVR1SQ, OP_INVR2SQ, OP_INVR1SQ_R2, OP_INVR1SQ_R, OP_INVR2SQ_R1, OP_INVR2SQ_R,
    OP_PE4, OP_HRETE1, OP_HRETE2, OP_HRET12,
    OP_R1M3, OP_R2M3, OP_R1M4, OP_R2M4,
    OP_E1E2, OP_E1ER, OP_E2ER,
    OP_PE_V1SQ_PE, OP_PE_V2SQ_PE, OP_V1RHO2, OP_V2RHO1,
    OP_PE_PID1_PE, OP_PE_PID2_PE, OP_PW1V1P1, OP_PW2V2P2,
    OP_P1SQ, OP_P2SQ, OP_V1SQ_P2SQ, OP_V2SQ_P1SQ,
    OP_V1SQ_PEP2, OP_V2SQ_PEP1, OP_P2SQ_PID1, OP_P1SQ_PID2,
    OP_PEP2_PID1, OP_PEP1_PID2,
    OP_PE_INVR1_PE, OP_PE_INVR2_PE, OP_P1_INVR1_P1, OP_P2_INVR2_P2,
    OP_P2_INVR1_P2, OP_P1_INVR2_P1,
    OP_PE_INVR1R2_PE, OP_PE_INVR1R_PE, OP_PE_INVR2R_PE,
    OP_P1_INVR1R2_P1, OP_P2_INVR1R2_P2,
    OP_P1_INVR1R_P1, OP_P2_INVR2R_P2,
    OP_P2_INVR1R_P2, OP_P1_INVR2R_P1,
    NOPS
};

std::vector<Q> compute_all_first_order(const FlatBasis& B, const std::vector<Q>& c, const SystemParams& sp) {
    int Psz = (int)B.pairs.size();
    std::vector<Q> cr(Psz, 0), ci(Psz, 0);
    for (int i = 0; i < B.N(); ++i) {
        if (B.is_im[i]) ci[B.pair_idx[i]] = c[i]; else cr[B.pair_idx[i]] = c[i];
    }
    std::vector<Q> glob(NOPS, 0.0Q);
    #pragma omp parallel
    {
        std::vector<Q> loc(NOPS, 0.0Q);
        #pragma omp for schedule(dynamic, 4)
        for (int i = 0; i < Psz; ++i) {
            const auto& p1 = B.pairs[i];
            QC a1p(p1.ar, p1.ai), a1m(p1.ar, -p1.ai);
            bool im1 = (p1.ai != 0.0Q);
            for (int j = i; j < Psz; ++j) {
                const auto& p2 = B.pairs[j];
                QC a2(p2.ar, p2.ai);
                bool im2 = (p2.ai != 0.0Q);
                Q sw = (i == j) ? 1.0Q : 2.0Q;
                // Wait: for Hermitian (symmetric real) operator O, <c1|O|c2> = 0.5 Re(Mp+Mm), <c1|O|s2> = 0.5 Im(Mp+Mm),
                // <s1|O|c2> = 0.5 Im(Mp-Mm), <s1|O|s2> = 0.5 Re(Mm-Mp)!
                Q w_pr = sw * 0.5Q * (cr[i]*cr[j] - (im1 && im2 ? ci[i]*ci[j] : 0.0Q));
                Q w_mr = sw * 0.5Q * (cr[i]*cr[j] + (im1 && im2 ? ci[i]*ci[j] : 0.0Q));
                Q w_pi = sw * 0.5Q * ((im2 ? cr[i]*ci[j] : 0.0Q) + (im1 ? ci[i]*cr[j] : 0.0Q));
                Q w_mi = sw * 0.5Q * ((im2 ? cr[i]*ci[j] : 0.0Q) - (im1 ? ci[i]*cr[j] : 0.0Q));

                auto eval_one = [&](const QC& A1, Q B1, Q G1, const QC& A2, Q B2, Q G2, Q wr, Q wi) {
                    QC a = A1 + A2, b(B1 + B2, 0), g(G1 + G2, 0);
                    Perim P; P.init(a, b, g, 5);
                    GammaM1 M1, M2, MR;
                    M1.init_r1(a, b, g, 4); M2.init_r2(a, b, g, 4); MR.init_R(a, b, g, 3);
                    QC Gm11[6]; compute_gamma_l_m1_m1(a, b, g, 5, Gm11);
                    QC Gm1R[6]; compute_gamma_l_m1_m1(g, b, a, 3, Gm1R);
                    QC Gm2R[6]; compute_gamma_l_m1_m1(b, g, a, 3, Gm2R);
                    QC i3_1, i4_1, i3_2, i4_2;
                    compute_I3_I4_r1(a, b, g, i3_1, i4_1);
                    compute_I3_I4_r1(a, g, b, i3_2, i4_2);
                    QC rd1, sq1, rd1_sw, sq1_sw, rd2, sq2, rd2_sw, sq2_sw, rdR, sqR;
                    compute_r1_m2_regular(a, b, g, rd1, sq1);
                    compute_r1_m2_regular(g, b, a, rd1_sw, sq1_sw);
                    compute_r1_m2_regular(a, g, b, rd2, sq2);
                    compute_r1_m2_regular(b, g, a, rd2_sw, sq2_sw);
                    compute_r1_m2_regular(b, a, g, rdR, sqR);

                    auto acc = [&](int idx, const QC& v) { loc[idx] += wr * v.re + wi * v.im; };
                    QC ac = a + g, ab = a + b, bg = b + g;
                    QC iac = QC(1)/ac, iab = QC(1)/ab, ibg = QC(1)/bg;
                    QC d1 = iac*iac*iac, d2 = iab*iab*iab;
                    acc(OP_PID1, d1); acc(OP_PID2, d2);
                    acc(OP_INVR1, P.G(1,0,1)); acc(OP_INVR2, P.G(1,1,0)); acc(OP_INVR, P.G(0,1,1));
                    acc(OP_INVR1SQ, M1.get(1,1)); acc(OP_INVR2SQ, M2.get(1,1));
                    acc(OP_INVR1SQ_R2, M1.get(1,0)); acc(OP_INVR1SQ_R, M1.get(0,1));
                    acc(OP_INVR2SQ_R1, M2.get(1,0)); acc(OP_INVR2SQ_R, M2.get(0,1));

                    // pe4
                    {
                        Q CA[6] = { B1*B1+G1*G1, -2*B1, -2*G1, B1*G1, B1*G1, -B1*G1 };
                        Q CB[6] = { B2*B2+G2*G2, -2*B2, -2*G2, B2*G2, B2*G2, -B2*G2 };
                        static const int dl[6]={0,0,0,0,0,2}, dm[6]={0,-1,0,1,-1,-1}, dn[6]={0,0,-1,-1,1,-1};
                        QC s(0,0);
                        for (int u=0;u<6;++u) if (CA[u]!=0) for (int v=0;v<6;++v) if (CB[v]!=0) {
                            int l=dl[u]+dl[v]+1, m=dm[u]+dm[v]+1, n=dn[u]+dn[v]+1;
                            QC val = (m>=0 && n>=0) ? P.G(l,m,n) : (m==-1 && n>=0) ? M1.get(l,n) : (m>=0 && n==-1) ? M2.get(l,m) : Gm11[l];
                            s += (CA[u]*CB[v]) * val;
                        }
                        acc(OP_PE4, s);
                    }
                    // Hret_e1, Hret_e2, Hret_12 (symmetrized!)
                    {
                        auto hre1 = [&](const QC& qa1, Q qb1, Q qg1, const QC& qa2, Q qb2, Q qg2) {
                            QC t1 = -2*qb1*qb2*P.G(1,0,1);
                            QC t2 = -(qb1*qa2)*(P.G(0,1,1) + M1.get(2,1) - M1.get(0,3));
                            QC t3 = -(qg1*qb2)*(P.G(1,1,0) + M1.get(1,2) - M1.get(3,0));
                            QC t4 = -(qg1*qa2)*(0.75Q*P.G(0,2,0) - 0.5Q*P.G(0,0,2) - 0.5Q*P.G(2,0,0) - 0.25Q*sq1);
                            return (sp.Z1/(2.0Q*sp.M1))*(t1+t2+t3+t4);
                        };
                        acc(OP_HRETE1, 0.5Q*(hre1(A1,B1,G1,A2,B2,G2) + hre1(A2,B2,G2,A1,B1,G1)));
                        auto hre2 = [&](const QC& qa1, Q qb1, Q qg1, const QC& qa2, Q qb2, Q qg2) {
                            QC t1 = -2*qg1*qg2*P.G(1,1,0);
                            QC t2 = -(qg1*qa2)*(P.G(0,1,1) + M2.get(2,1) - M2.get(0,3));
                            QC t3 = -(qb1*qg2)*(P.G(1,0,1) + M2.get(1,2) - M2.get(3,0));
                            QC t4 = -(qb1*qa2)*(0.75Q*P.G(0,0,2) - 0.5Q*P.G(0,2,0) - 0.5Q*P.G(2,0,0) - 0.25Q*sq2);
                            return (sp.Z2/(2.0Q*sp.M2))*(t1+t2+t3+t4);
                        };
                        acc(OP_HRETE2, 0.5Q*(hre2(A1,B1,G1,A2,B2,G2) + hre2(A2,B2,G2,A1,B1,G1)));
                        auto hr12 = [&](const QC& qa1, Q qb1, Q qg1, const QC& qa2, Q qb2, Q qg2) {
                            QC t1 = -2*qa1*qa2*P.G(0,1,1);
                            QC t2 = (qa1*qg2)*(MR.get(3,0) - MR.get(1,2) - P.G(1,1,0));
                            QC t3 = -(qb1*qa2)*(P.G(1,0,1) + MR.get(2,1) - MR.get(0,3));
                            QC t4 = (qb1*qg2)*(0.5Q*P.G(0,2,0) + 0.5Q*P.G(0,0,2) - 0.75Q*P.G(2,0,0) + 0.25Q*sqR);
                            return -(sp.Z1*sp.Z2/(2.0Q*sp.M1*sp.M2))*(t1+t2+t3+t4);
                        };
                        acc(OP_HRET12, 0.5Q*(hr12(A1,B1,G1,A2,B2,G2) + hr12(A2,B2,G2,A1,B1,G1)));
                    }
                    acc(OP_R1M3, i3_1); acc(OP_R2M3, i3_2); acc(OP_R1M4, i4_1); acc(OP_R2M4, i4_2);
                    // e1_e2, e1_eR, e2_eR (reusing Gm11, Gm1R, Gm2R!)
                    acc(OP_E1E2, iac*iac + iab*iab + 0.5Q*(b*b + g*g)*P.G(1,0,0) - b*M1.get(1,0) - g*M2.get(1,0)
                                 + 0.5Q*b*g*(M2.get(1,1) + M1.get(1,1) - Gm11[3]));
                    acc(OP_E1ER, iab*iab + ibg*ibg + 0.5Q*(b*b + a*a)*P.G(0,0,1) - b*M1.get(0,1) - a*MR.get(0,1)
                                 + 0.5Q*b*a*(MR.get(1,1) + M1.get(1,1) - Gm1R[3]));
                    acc(OP_E2ER, -(iac*iac + ibg*ibg + 0.5Q*(g*g + a*a)*P.G(0,1,0) - g*M2.get(0,1) - a*MR.get(1,0)
                                 + 0.5Q*g*a*(MR.get(1,1) + M2.get(1,1) - Gm2R[3])));
                    acc(OP_PE_V1SQ_PE, sp.Z1*sp.Z1*((B1*B2+G1*G2)*M1.get(1,1) + 0.5Q*(B1*G2+G1*B2)*(P.G(1,0,0) + rd1)));
                    acc(OP_PE_V2SQ_PE, sp.Z2*sp.Z2*((G1*G2+B1*B2)*M2.get(1,1) + 0.5Q*(G1*B2+B1*G2)*(P.G(1,0,0) + rd2)));
                    acc(OP_V1RHO2, 2.0Q*sp.Z1*sp.Z2*iab*iab);
                    acc(OP_V2RHO1, 2.0Q*sp.Z1*sp.Z2*iac*iac);
                    acc(OP_PE_PID1_PE, (G1*G2)*d1);
                    acc(OP_PE_PID2_PE, (B1*B2)*d2);
                    // pe_W1_V1_P1, pe_W2_V2_P2
                    {
                        QC sq3_1 = compute_sq_diff_r1_m3(a, b, g);
                        auto pw1 = [&](const QC& qa1, Q qb1, Q qg1, const QC& qa2, Q qb2, Q qg2) {
                            QC t1 = -2*qb1*qb2*M1.get(1,1);
                            QC t2 = -(qb1*qa2)*(P.G(0,0,1) + rd1_sw);
                            QC t3 = -(qg1*qb2)*(P.G(1,0,0) + rd1);
                            QC t4 = -(qg1*qa2)*(0.75Q*P.G(0,1,0) - 0.5Q*M1.get(0,2) - 0.5Q*M1.get(2,0) - 0.25Q*sq3_1);
                            return (-0.5Q*sp.Z1)*(t1+t2+t3+t4);
                        };
                        acc(OP_PW1V1P1, 0.5Q*(pw1(A1,B1,G1,A2,B2,G2) + pw1(A2,B2,G2,A1,B1,G1)));
                        QC sq3_2 = compute_sq_diff_r1_m3(a, g, b);
                        auto pw2 = [&](const QC& qa1, Q qb1, Q qg1, const QC& qa2, Q qb2, Q qg2) {
                            QC t1 = -2*qg1*qg2*M2.get(1,1);
                            QC t2 = -(qg1*qa2)*(P.G(0,1,0) + rd2_sw);
                            QC t3 = -(qb1*qg2)*(P.G(1,0,0) + rd2);
                            QC t4 = -(qb1*qa2)*(0.75Q*P.G(0,0,1) - 0.5Q*M2.get(0,2) - 0.5Q*M2.get(2,0) - 0.25Q*sq3_2);
                            return (-0.5Q*sp.Z2)*(t1+t2+t3+t4);
                        };
                        acc(OP_PW2V2P2, 0.5Q*(pw2(A1,B1,G1,A2,B2,G2) + pw2(A2,B2,G2,A1,B1,G1)));
                    }
                    acc(OP_P1SQ, (QC(B1*B2)+A1*A2)*P.G(1,1,1) + 0.5Q*(B1*A2+A1*B2)*(P.G(0,2,1)+P.G(2,0,1)-P.G(0,0,3)));
                    acc(OP_P2SQ, (QC(G1*G2)+A1*A2)*P.G(1,1,1) + 0.5Q*(G1*A2+A1*G2)*(P.G(2,1,0)+P.G(0,1,2)-P.G(0,3,0)));
                    acc(OP_V1SQ_P2SQ, (QC(G1*G2)+A1*A2)*M1.get(1,1) + 0.5Q*(G1*A2+A1*G2)*(M1.get(2,0)+M1.get(0,2)-P.G(0,1,0)));
                    acc(OP_V2SQ_P1SQ, (QC(B1*B2)+A1*A2)*M2.get(1,1) + 0.5Q*(B1*A2+A1*B2)*(M2.get(2,0)+M2.get(0,2)-P.G(0,0,1)));
                    {
                        auto ep2 = [&](const QC& qa1, Q qb1, Q qg1, const QC& qa2, Q qb2, Q qg2) {
                            return -0.5Q*qb1*qg2*(P.G(1,0,0) + rd1)
                                   + 0.5Q*qb1*qa2*(P.G(0,0,1) + rd1_sw)
                                   - qg1*qg2*M1.get(1,1)
                                   + 0.5Q*qg1*qa2*(P.G(0,1,0) - M1.get(0,2) - M1.get(2,0));
                        };
                        acc(OP_V1SQ_PEP2, 0.5Q*(ep2(A1,B1,G1,A2,B2,G2) + ep2(A2,B2,G2,A1,B1,G1)));
                        auto ep1 = [&](const QC& qa1, Q qb1, Q qg1, const QC& qa2, Q qb2, Q qg2) {
                            return -0.5Q*qg1*qb2*(P.G(1,0,0) + rd2)
                                   + 0.5Q*qg1*qa2*(P.G(0,1,0) + rd2_sw)
                                   - qb1*qb2*M2.get(1,1)
                                   + 0.5Q*qb1*qa2*(P.G(0,0,1) - M2.get(0,2) - M2.get(2,0));
                        };
                        acc(OP_V2SQ_PEP1, 0.5Q*(ep1(A1,B1,G1,A2,B2,G2) + ep1(A2,B2,G2,A1,B1,G1)));
                    }
                    acc(OP_P2SQ_PID1, (A1 + QC(G1))*(A2 + QC(G2))*d1);
                    acc(OP_P1SQ_PID2, (A1 + QC(B1))*(A2 + QC(B2))*d2);
                    acc(OP_PEP2_PID1, -0.5Q*((A1+QC(G1))*G2 + G1*(A2+QC(G2)))*d1);
                    acc(OP_PEP1_PID2, -0.5Q*((A1+QC(B1))*B2 + B1*(A2+QC(B2)))*d2);

                    // Gradient sandwiches <grad_X e1 . f . grad_X e2> (measure R r1 r2)!
                    // grad_e . grad_e: (B1 B2 + G1 G2) + 0.5*(B1 G2 + G1 B2)*(r1^2 + r2^2 - R^2)/(r1 r2)
                    // grad_R1.grad_R1: (B1 B2 + A1 A2) + 0.5*(B1 A2 + A1 B2)*(r1^2 + R^2 - r2^2)/(r1 R)
                    // grad_R2.grad_R2: (G1 G2 + A1 A2) + 0.5*(G1 A2 + A1 G2)*(r2^2 + R^2 - r1^2)/(r2 R)
                    QC pe_d = QC(B1*B2 + G1*G2), pe_c = QC(0.5Q*(B1*G2 + G1*B2));
                    QC p1_d = QC(B1*B2) + A1*A2, p1_c = 0.5Q*(B1*A2 + A1*B2);
                    QC p2_d = QC(G1*G2) + A1*A2, p2_c = 0.5Q*(G1*A2 + A1*G2);
                    // f = 1/r1 -> R r2:
                    acc(OP_PE_INVR1_PE, pe_d*P.G(1,0,1) + pe_c*(P.G(1,1,0) + M1.get(1,2) - M1.get(3,0)));
                    acc(OP_P1_INVR1_P1, p1_d*P.G(1,0,1) + p1_c*(P.G(0,1,1) + M1.get(2,1) - M1.get(0,3)));
                    acc(OP_P2_INVR1_P2, p2_d*P.G(1,0,1) + p2_c*(P.G(0,0,2) + P.G(2,0,0) - P.G(0,2,0)));
                    // f = 1/r2 -> R r1:
                    acc(OP_PE_INVR2_PE, pe_d*P.G(1,1,0) + pe_c*(M2.get(1,2) + P.G(1,0,1) - M2.get(3,0)));
                    acc(OP_P2_INVR2_P2, p2_d*P.G(1,1,0) + p2_c*(P.G(0,1,1) + M2.get(2,1) - M2.get(0,3)));
                    acc(OP_P1_INVR2_P1, p1_d*P.G(1,1,0) + p1_c*(P.G(0,2,0) + P.G(2,0,0) - P.G(0,0,2)));
                    // f = 1/(r1 r2) -> R:
                    acc(OP_PE_INVR1R2_PE, pe_d*P.G(1,0,0) + pe_c*(M2.get(1,1) + M1.get(1,1) - Gm11[3]));
                    acc(OP_P1_INVR1R2_P1, p1_d*P.G(1,0,0) + p1_c*(M2.get(0,1) + Gm11[2] - M1.get(0,2)));
                    // Wait: check P1_INVR1R2_P1! (r1^2+R^2-r2^2)/(r1 R) * R = (r1^2+R^2-r2^2)/r1 = r1 + R^2/r1 - r2^2/r1 -> NO Gm11 at all!!
                    // RECOMPUTE CAREFULLY:
                    //   R * (r1^2 + R^2 - r2^2) / (r1 R) = r1 + R^2/r1 - r2^2/r1 = P.G(0,1,0) + M1.get(2,0) - M1.get(0,2)!!
                    //   R * (r2^2 + R^2 - r1^2) / (r2 R) = r2 + R^2/r2 - r1^2/r2 = P.G(0,0,1) + M2.get(2,0) - M2.get(0,2)!!
                    // Overwrite OP_P1_INVR1R2_P1 cleanly below!
                    loc[OP_P1_INVR1R2_P1] -= wr*(p1_d*P.G(1,0,0) + p1_c*(M2.get(0,1) + Gm11[2] - M1.get(0,2))).re
                                           + wi*(p1_d*P.G(1,0,0) + p1_c*(M2.get(0,1) + Gm11[2] - M1.get(0,2))).im;
                    acc(OP_P1_INVR1R2_P1, p1_d*P.G(1,0,0) + p1_c*(P.G(0,1,0) + M1.get(2,0) - M1.get(0,2)));
                    acc(OP_P2_INVR1R2_P2, p2_d*P.G(1,0,0) + p2_c*(P.G(0,0,1) + M2.get(2,0) - M2.get(0,2)));
                    // f = 1/(r1 R) -> r2:
                    //   grad_e: r2 * (r1^2 + r2^2 - R^2) / (r1 r2) = r1 + r2^2/r1 - R^2/r1 = P.G(0,1,0) + M1.get(0,2) - M1.get(2,0)
                    //   grad_R1: r2 * (r1^2 + R^2 - r2^2) / (r1 R) = r1 r2/R + R r2/r1 - r2^3/(r1 R) = MR.get(1,1) + M1.get(1,1) - Gm1R[3]
                    //   grad_R2: r2 * (r2^2 + R^2 - r1^2) / (r2 R) = r2^2/R + R - r1^2/R = MR.get(0,2) + P.G(1,0,0) - MR.get(2,0)
                    acc(OP_PE_INVR1R_PE, pe_d*P.G(0,0,1) + pe_c*(P.G(0,1,0) + M1.get(0,2) - M1.get(2,0)));
                    acc(OP_P1_INVR1R_P1, p1_d*P.G(0,0,1) + p1_c*(MR.get(1,1) + M1.get(1,1) - Gm1R[3]));
                    acc(OP_P2_INVR1R_P2, p2_d*P.G(0,0,1) + p2_c*(MR.get(0,2) + P.G(1,0,0) - MR.get(2,0)));
                    // f = 1/(r2 R) -> r1:
                    //   grad_e: r1 * (r1^2 + r2^2 - R^2) / (r1 r2) = r1^2/r2 + r2 - R^2/r2 = M2.get(0,2) + P.G(0,0,1) - M2.get(2,0)
                    //   grad_R2: r1 * (r2^2 + R^2 - r1^2) / (r2 R) = r1 r2/R + R r1/r2 - r1^3/(r2 R) = MR.get(1,1) + M2.get(1,1) - Gm2R[3]
                    //   grad_R1: r1 * (r1^2 + R^2 - r2^2) / (r1 R) = r1^2/R + R - r2^2/R = MR.get(2,0) + P.G(1,0,0) - MR.get(0,2)
                    acc(OP_PE_INVR2R_PE, pe_d*P.G(0,1,0) + pe_c*(M2.get(0,2) + P.G(0,0,1) - M2.get(2,0)));
                    acc(OP_P2_INVR2R_P2, p2_d*P.G(0,1,0) + p2_c*(MR.get(1,1) + M2.get(1,1) - Gm2R[3]));
                    acc(OP_P1_INVR2R_P1, p1_d*P.G(0,1,0) + p1_c*(MR.get(2,0) + P.G(1,0,0) - MR.get(0,2)));
                };

                eval_one(a1p, p1.b, p1.g, a2, p2.b, p2.g, w_pr, w_pi);
                if (im1) eval_one(a1m, p1.b, p1.g, a2, p2.b, p2.g, w_mr, w_mi);
                else {
                    // When im1 == false, Mm == Mp, so add (w_mr, w_mi) onto the SAME eval!
                    // Wait: better to fold w_pr+w_mr BEFORE calling eval_one when !im1!
                    // Here let's check: when !im1, we didn't include w_mr yet -> wait: our build_initial_basis always has ai > 0!
                    // Just in case ai == 0 exists, evaluate once more:
                    eval_one(a1p, p1.b, p1.g, a2, p2.b, p2.g, w_mr, w_mi);
                }
            }
        }
        #pragma omp critical
        for (int k = 0; k < NOPS; ++k) glob[k] += loc[k];
    }
    return glob;
}

FlatBasis build_initial_basis(int n1, int n2, int nc) {
    FlatBasis B;
    int idx = 1;
    auto add_layer = [&](int cnt, Q A1, Q A2, Q Ai1, Q Ai2, Q B1, Q B2, Q C1, Q C2, bool logB=false, bool logC=false) {
        for (int k = 0; k < cnt; ++k, ++idx) {
            Q ar = A1 + (A2 - A1) * qrand_seq(idx, 2);
            Q ai = Ai1 + (Ai2 - Ai1) * qrand_seq(idx, 3);
            if (ai < 1e-4Q) ai = 0.05Q;
            Q b = logB ? expq(logq(B1) + (logq(B2)-logq(B1))*qrand_seq(idx, 5)) : (B1 + (B2-B1)*qrand_seq(idx, 5));
            Q g = logC ? expq(logq(C1) + (logq(C2)-logq(C1))*qrand_seq(idx, 7)) : (C1 + (C2-C1)*qrand_seq(idx, 7));
            B.add(ar, ai, b, g);
        }
    };
    add_layer(n1, 2.8Q, 5.2Q, 0.15Q, 14.5Q, 0.00Q, 1.95Q, 0.00Q, 1.95Q);
    add_layer(n2, 1.6Q, 3.8Q, 0.05Q, 7.5Q,  0.00Q, 1.65Q, 0.00Q, 1.65Q);
    // Two-tier symmetric cusp layer for ultra-accurate Kato cusp and <1/r^4>_s!
    int nc1 = (nc * 3) / 10, nc2 = nc / 2 - nc1;
    for (int k = 0; k < nc1; ++k, ++idx) {
        Q ar = 3.0Q + 2.0Q * qrand_seq(idx, 2);
        Q ai = 0.15Q + 12.5Q * qrand_seq(idx, 3);
        Q b = expq(logq(1.90Q) + (logq(15.0Q)-logq(1.90Q))*qrand_seq(idx, 5));
        Q g = 1.80Q * qrand_seq(idx, 7);
        B.add(ar, ai, b, g);
        B.add(ar, ai, g, b);
    }
    for (int k = 0; k < nc2; ++k, ++idx) {
        Q ar = 3.0Q + 2.0Q * qrand_seq(idx, 2);
        Q ai = 0.15Q + 12.0Q * qrand_seq(idx, 3);
        Q b = expq(logq(15.0Q) + (logq(120.0Q)-logq(15.0Q))*qrand_seq(idx, 5));
        Q g = 1.75Q * qrand_seq(idx, 7);
        B.add(ar, ai, b, g);
        B.add(ar, ai, g, b);
    }
    return B;
}

FlatBasis build_intermediate_basis(const FlatBasis& B0, int n_per_layer, int max_dec) {
    FlatBasis Bi = B0;
    int idx = 10000;
    // Extra diffuse/vibrational molecular layer in Bi for full E'_B convergence!
    for (int k = 0; k < n_per_layer; ++k, ++idx) {
        Q ar = 1.0Q + 4.5Q * qrand_seq(idx, 11);
        Q ai = 0.05Q + 14.5Q * qrand_seq(idx, 13);
        Q b = 0.00Q + 2.4Q * qrand_seq(idx, 17);
        Q g = 0.00Q + 2.4Q * qrand_seq(idx, 19);
        Bi.add(ar, ai, b, g);
    }
    Q Bmin = 2.0Q;
    for (int dec = 0; dec < max_dec; ++dec) {
        Q B1 = Bmin * powq(10.0Q, Q(dec));
        Q B2 = Bmin * powq(10.0Q, Q(dec + 1));
        int cnt = std::max(14, n_per_layer - dec * 4);
        for (int k = 0; k < cnt; ++k, ++idx) {
            Q ar = 3.0Q + 1.8Q * qrand_seq(idx, 11);
            Q ai = 0.2Q + 12.5Q * qrand_seq(idx, 13);
            Q b = expq(logq(B1) + (logq(B2)-logq(B1))*qrand_seq(idx, 17));
            Q g = 0.02Q + 1.75Q * qrand_seq(idx, 19);
            Bi.add(ar, ai, b, g);
            Bi.add(ar, ai, g, b);
        }
    }
    return Bi;
}

void run_system(const SystemParams& sp, Q E_guess, int n1, int n2, int nc, int nint, int dec) {
    auto t0 = std::chrono::steady_clock::now();
    printf("\n======================================================================\n");
    printf("SYSTEM: %s  (M1=%.6f, M2=%.6f)\n", sp.name.c_str(), (double)sp.M1, (double)sp.M2);
    FlatBasis B0 = build_initial_basis(n1, n2, nc);
    int N0 = B0.N();
    std::vector<Q> S0, H0, c0;
    assemble_SH(B0, sp, S0, H0);
    Q E0 = solve_eigenpair(N0, S0, H0, E_guess, c0);
    auto t1 = std::chrono::steady_clock::now();
    printf("Initial state N0=%d solved in %.2fs\n", N0, std::chrono::duration<double>(t1-t0).count());
    print_q("E0", E0, 14);

    // Fused 56-operator first-order evaluation!
    std::vector<Q> F = compute_all_first_order(B0, c0, sp);
    auto t1b = std::chrono::steady_clock::now();
    printf("Fused 56 first-order ops done in %.2fs\n", std::chrono::duration<double>(t1b-t1).count());

    Q pi_d1 = F[OP_PID1], pi_d2 = F[OP_PID2];
    Q inv_r1 = F[OP_INVR1], inv_r2 = F[OP_INVR2], inv_R = F[OP_INVR];
    Q HB = -0.125Q*F[OP_PE4] + 0.5Q*(sp.Z1*pi_d1 + sp.Z2*pi_d2);
    Q Hret_e = F[OP_HRETE1] + F[OP_HRETE2];
    Q Hret_all = Hret_e + F[OP_HRET12];
    Q UB = sp.c1*inv_r1 + sp.c2*inv_r2;

    // Assemble EXACT Zhong Table I primed operators for both nuclei (a=1 and a=2)!
    // Nucleus 1:
    Q V1sq_P1mpe = F[OP_V1SQ_P2SQ] + 2.0Q*F[OP_V1SQ_PEP2]; // <V1^2 (P1^2 - p_e^2)>
    Q V1sq_pe2_p = sp.mu1 * (2.0Q*(E0*F[OP_INVR1SQ] + sp.Z2*F[OP_INVR1SQ_R2] - sp.Z1*sp.Z2*F[OP_INVR1SQ_R])
                             - (1.0Q/sp.M1)*V1sq_P1mpe - (1.0Q/sp.M2)*F[OP_V1SQ_P2SQ]);
    Q V1rho1_p = V1sq_pe2_p - F[OP_PE_V1SQ_PE];
    Q V1rho1_r = F[OP_R1M4] + 2.0Q*sp.mu1*F[OP_R1M3] + V1rho1_p; // check == -12 mu1 pi_d1!

    // <{p_e^2, rho1}>' (Zhong Eq. B10, note rho1 = -4 pi_d1!):
    //   -4 mu1 <V1 rho1>' + mu1 { 4 E0 (-4 pi_d1) - (2/M1)<(P1^2-p_e^2)(-4 pi_d1)> - (2/M2)<P2^2(-4 pi_d1)> }
    Q P1mpe_pid1 = F[OP_P2SQ_PID1] + 2.0Q*F[OP_PEP2_PID1];
    Q p2rho1_p = -4.0Q*sp.mu1*V1rho1_p
                 + sp.mu1 * (-16.0Q*E0*pi_d1 + (8.0Q/sp.M1)*P1mpe_pid1 + (8.0Q/sp.M2)*F[OP_P2SQ_PID1]);

    // <{p_e^4, V1}>' (Zhong Eq. B13):
    Q V1_pe2 = -sp.Z1 * (F[OP_PE_INVR1_PE] + 2.0Q*pi_d1);
    Q V1_P1sq = -sp.Z1 * (F[OP_P1_INVR1_P1] + 2.0Q*pi_d1);
    Q V1_P2sq = -sp.Z1 * F[OP_P2_INVR1_P2];
    // <eps1.eps2> + <V1 (V2 + V12) p_e^2>:
    //   V1 V2 p_e^2 + eps1.eps2 = Z1 Z2 <grad_e (1/(r1 r2)) grad_e> + 0.5*(V1 rho2 + V2 rho1)
    //   V1 V12 p_e^2 = -Z1^2 Z2 (<grad_e (1/(r1 R)) grad_e> + 2 pi_d1/R)  [note 2 pi_d1/R == 0.5 V2_rho1!!]
    Q V1_V2V12_pe2_plus_e12 = sp.Z1*sp.Z2*F[OP_PE_INVR1R2_PE] + 0.5Q*F[OP_V1RHO2] + 0.5Q*F[OP_V2RHO1]
                            - sp.Z1*sp.Z1*sp.Z2*F[OP_PE_INVR1R_PE] - 0.5Q*F[OP_V2RHO1]; // V2_rho1 cancels!
    // <eps1.eps12> + <V1 (V2 + V12) P1^2>: (remember <eps1.eps12> = -e1_eR!)
    //   V1 V2 P1^2  = Z1 Z2 <grad_R1 (1/(r1 r2)) grad_R1> + 0.5*V2_rho1
    //   V1 V12 P1^2 + eps1.eps12 = -Z1^2 Z2 <grad_R1 (1/(r1 R)) grad_R1> - 0.5*V2_rho1 (since +e1_eR cancels eps1.eps12 = -e1_eR!)
    Q V1_V2V12_P1sq_plus_e1R = sp.Z1*sp.Z2*F[OP_P1_INVR1R2_P1] - sp.Z1*sp.Z1*sp.Z2*F[OP_P1_INVR1R_P1];
    // <V1 V P2^2> = Z1^2 <V1^2 P2^2> + Z1 Z2 (<grad_R2 (1/(r1 r2)) grad_R2> + 0.5*V1_rho2) - Z1^2 Z2 <grad_R2 (1/(r1 R)) grad_R2>
    Q V1_V_P2sq = sp.Z1*sp.Z1*F[OP_V1SQ_P2SQ] + sp.Z1*sp.Z2*F[OP_P2_INVR1R2_P2] + 0.5Q*F[OP_V1RHO2]
                - sp.Z1*sp.Z1*sp.Z2*F[OP_P2_INVR1R_P2];
    Q p4V1_p = -4.0Q*(1.0Q - 1.0Q/sp.M1)*V1sq_pe2_p
               + 4.0Q*E0*(V1_pe2 - (1.0Q/sp.M1)*V1_P1sq - (1.0Q/sp.M2)*V1_P2sq)
               - 4.0Q*V1_V2V12_pe2_plus_e12
               + (4.0Q/sp.M1)*(V1_V2V12_P1sq_plus_e1R + V1sq_P1mpe)
               + (4.0Q/sp.M2)*V1_V_P2sq;

    // Nucleus 2 (exact 1 <-> 2 symmetry):
    Q V2sq_P2mpe = F[OP_V2SQ_P1SQ] + 2.0Q*F[OP_V2SQ_PEP1];
    Q V2sq_pe2_p = sp.mu2 * (2.0Q*(E0*F[OP_INVR2SQ] + sp.Z1*F[OP_INVR2SQ_R1] - sp.Z1*sp.Z2*F[OP_INVR2SQ_R])
                             - (1.0Q/sp.M2)*V2sq_P2mpe - (1.0Q/sp.M1)*F[OP_V2SQ_P1SQ]);
    Q V2rho2_p = V2sq_pe2_p - F[OP_PE_V2SQ_PE];
    Q V2rho2_r = F[OP_R2M4] + 2.0Q*sp.mu2*F[OP_R2M3] + V2rho2_p;
    Q P2mpe_pid2 = F[OP_P1SQ_PID2] + 2.0Q*F[OP_PEP1_PID2];
    Q p2rho2_p = -4.0Q*sp.mu2*V2rho2_p
                 + sp.mu2 * (-16.0Q*E0*pi_d2 + (8.0Q/sp.M2)*P2mpe_pid2 + (8.0Q/sp.M1)*F[OP_P1SQ_PID2]);
    Q V2_pe2 = -sp.Z2 * (F[OP_PE_INVR2_PE] + 2.0Q*pi_d2);
    Q V2_P2sq = -sp.Z2 * (F[OP_P2_INVR2_P2] + 2.0Q*pi_d2);
    Q V2_P1sq = -sp.Z2 * F[OP_P1_INVR2_P1];
    Q V2_V1V12_pe2_plus_e12 = sp.Z1*sp.Z2*F[OP_PE_INVR1R2_PE] + 0.5Q*F[OP_V2RHO1]
                            - sp.Z2*sp.Z2*sp.Z1*F[OP_PE_INVR2R_PE];
    Q V2_V1V12_P2sq_plus_e2R = sp.Z1*sp.Z2*F[OP_P2_INVR1R2_P2] - sp.Z2*sp.Z2*sp.Z1*F[OP_P2_INVR2R_P2];
    Q V2_V_P1sq = sp.Z2*sp.Z2*F[OP_V2SQ_P1SQ] + sp.Z1*sp.Z2*F[OP_P1_INVR1R2_P1] + 0.5Q*F[OP_V2RHO1]
                - sp.Z2*sp.Z2*sp.Z1*F[OP_P1_INVR2R_P1];
    Q p4V2_p = -4.0Q*(1.0Q - 1.0Q/sp.M2)*V2sq_pe2_p
               + 4.0Q*E0*(V2_pe2 - (1.0Q/sp.M2)*V2_P2sq - (1.0Q/sp.M1)*V2_P1sq)
               - 4.0Q*V2_V1V12_pe2_plus_e12
               + (4.0Q/sp.M2)*(V2_V1V12_P2sq_plus_e2R + V2sq_P2mpe)
               + (4.0Q/sp.M1)*V2_V_P1sq;

    // Print Zhong Table I & II benchmarks!
    print_q("<pi delta(r1)>", pi_d1, 13);
    print_q("<pi delta(r2)>", pi_d2, 13);
    print_q("<H_B>", HB, 13);
    print_q("<H_ret_e>", Hret_e, 13);
    print_q("<U_B>", UB, 13);
    print_q("<V1^2 p_e^2>' (Zhong -1.48139479)", V1sq_pe2_p, 11);
    print_q("<V2^2 p_e^2>' (Zhong -1.47889959)", V2sq_pe2_p, 11);
    print_q("<V1 rho1>'    (Zhong -2.99934511)", V1rho1_p, 11);
    print_q("<V2 rho2>'    (Zhong -2.99481780)", V2rho2_p, 11);
    print_q("CHECK V1rho1_r + 12*mu1*pid1 (==0)", V1rho1_r + 12.0Q*sp.mu1*pi_d1, 10);
    print_q("CHECK V2rho2_r + 12*mu2*pid2 (==0)", V2rho2_r + 12.0Q*sp.mu2*pi_d2, 10);
    print_q("<{p_e^2,rho1}>'(Zhong 18.24719863)", p2rho1_p, 11);
    print_q("<{p_e^2,rho2}>'(Zhong 18.21471435)", p2rho2_p, 11);
    print_q("<{p_e^4, V1}>' (Zhong  8.06830063)", p4V1_p, 11);
    print_q("<{p_e^4, V2}>' (Zhong  8.04371320)", p4V2_p, 11);
    print_q("<P1^2>         (Zhong  5.98054596)", F[OP_P1SQ], 10);
    print_q("<P2^2>         (Zhong  5.97829549)", F[OP_P2SQ], 10);

    // ========================================================================
    // Intermediate basis + Cholesky Dalgarno-Lewis + S_i projection for cross V_a H_ret_b!
    // ========================================================================
    auto t2 = std::chrono::steady_clock::now();
    FlatBasis Bi = build_intermediate_basis(B0, nint, dec);
    int Ni = Bi.N();
    printf("\nIntermediate basis Ni=%d (decades=%d)\n", Ni, dec);
    std::vector<Q> Si, Hi, ci0;
    assemble_SH(Bi, sp, Si, Hi);
    // Fast shifted-Cholesky eigenpair for Bi when v=0 (3x faster than LU!), fallback LU for v>=1!
    Q Ei0 = E0;
    if (E_guess < -0.594Q) {
        Q sig = E0 - 0.0015Q;
        std::vector<Q> Ks((size_t)Ni*Ni, 0);
        #pragma omp parallel for schedule(static)
        for (int i=0; i<Ni; ++i) for (int j=0; j<=i; ++j) Ks[(size_t)i*Ni+j] = Hi[(size_t)i*Ni+j] - sig*Si[(size_t)i*Ni+j];
        // Factor Ks once via Cholesky:
        std::vector<std::vector<Q>> dummy;
        bool ok = true; Q id = 0; std::vector<Q> col(Ni);
        #pragma omp parallel
        {
            for (int k=0; k<Ni; ++k) {
                #pragma omp single
                { Q d=Ks[(size_t)k*Ni+k]; if(d<=0){ok=false;} else{Q sq=sqrtq(d); Ks[(size_t)k*Ni+k]=sq; id=1.0Q/sq;} }
                if (!ok) break;
                Q ii = id;
                #pragma omp for schedule(static)
                for (int i=k+1; i<Ni; ++i) { Q v=Ks[(size_t)i*Ni+k]*ii; Ks[(size_t)i*Ni+k]=v; col[i]=v; }
                #pragma omp for schedule(dynamic,12)
                for (int i=k+1; i<Ni; ++i) { Q lk=col[i]; Q* ri=&Ks[(size_t)i*Ni]; for(int j=k+1; j<=i; ++j) ri[j]-=lk*col[j]; }
            }
        }
        if (ok) {
            ci0.assign(Ni, 0); for (int i=0; i<N0; ++i) ci0[i] = c0[i];
            std::vector<Q> x(Ni);
            for (int it=0; it<14; ++it) {
                #pragma omp parallel for schedule(static)
                for (int i=0; i<Ni; ++i) { Q s=0; const Q* r=&Si[(size_t)i*Ni]; for(int j=0; j<Ni; ++j) s+=r[j]*ci0[j]; x[i]=s; }
                for (int i=0; i<Ni; ++i) { Q s=x[i]; const Q* r=&Ks[(size_t)i*Ni]; for(int j=0; j<i; ++j) s-=r[j]*x[j]; x[i]=s/r[i]; }
                for (int i=Ni-1; i>=0; --i) { Q s=x[i]; for(int j=i+1; j<Ni; ++j) s-=Ks[(size_t)j*Ni+i]*x[j]; x[i]=s/Ks[(size_t)i*Ni+i]; }
                Q n2=0, ry=0;
                #pragma omp parallel for reduction(+:n2,ry) schedule(static)
                for (int i=0; i<Ni; ++i) { Q sS=0, sH=0; const Q* rS=&Si[(size_t)i*Ni]; const Q* rH=&Hi[(size_t)i*Ni]; for(int j=0;j<Ni;++j){sS+=rS[j]*x[j];sH+=rH[j]*x[j];} n2+=x[i]*sS; ry+=x[i]*sH; }
                Q inv=1.0Q/sqrtq(n2); for (int i=0; i<Ni; ++i) ci0[i]=x[i]*inv;
                Q En=ry/n2; if (it>1 && fabsq(En-Ei0)<1e-28Q) { Ei0=En; break; } Ei0=En;
            }
        } else Ei0 = solve_eigenpair(Ni, Si, Hi, E0, ci0);
    } else {
        Ei0 = solve_eigenpair(Ni, Si, Hi, E0, ci0);
    }
    print_q("Ei0 (in Bi)", Ei0, 14);

    std::vector<Q> w0(Ni, 0.0Q);
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < Ni; ++i) {
        Q s = 0; const Q* r = &Si[(size_t)i * Ni];
        for (int j = 0; j < Ni; ++j) s += r[j] * ci0[j];
        w0[i] = s;
    }

    // Single FUSED assembly of ALL 6 intermediate RHS vectors (HBp, HBp_nc, d1p, d2p, Hrete, Hretall)!
    auto tr0 = std::chrono::steady_clock::now();
    int P1 = (int)Bi.pairs.size(), P2 = (int)B0.pairs.size();
    std::vector<Q> cr2(P2, 0), ci2(P2, 0);
    for (int j = 0; j < N0; ++j) { if (B0.is_im[j]) ci2[B0.pair_idx[j]] = c0[j]; else cr2[B0.pair_idx[j]] = c0[j]; }
    std::vector<int> off1(P1); int ppos = 0;
    for (int p = 0; p < P1; ++p) { off1[p] = ppos; ppos += (Bi.pairs[p].ai != 0.0Q) ? 2 : 1; }
    std::vector<Q> rhs_HBp(Ni,0), rhs_HBp_nc(Ni,0), rhs_d1p(Ni,0), rhs_d2p(Ni,0), rhs_Hrete1(Ni,0), rhs_Hrete2(Ni,0), rhs_Hret12(Ni,0);
    std::vector<Q> rhs_V1_0(N0,0), rhs_V2_0(N0,0);
    #pragma omp parallel for schedule(dynamic, 4)
    for (int i = 0; i < P1; ++i) {
        const auto& p1 = Bi.pairs[i]; QC a1p(p1.ar, p1.ai), a1m(p1.ar, -p1.ai);
        bool im1 = (p1.ai != 0.0Q); int ri = off1[i];
        Q sr[7]={0,0,0,0,0,0,0}, si[7]={0,0,0,0,0,0,0};
        Q vr1=0, vi1=0, vr2=0, vi2=0;
        bool inB0 = (i < (int)B0.pairs.size());
        for (int j = 0; j < P2; ++j) {
            const auto& p2 = B0.pairs[j]; QC a2(p2.ar, p2.ai); bool im2 = (p2.ai != 0.0Q);
            auto ev7 = [&](const QC& A1, QC out[7], QC& v1, QC& v2) {
                QC a = A1 + a2, b(p1.b + p2.b, 0), g(p1.g + p2.g, 0);
                QC ac = a + g, ab = a + b;
                QC d1 = QC(1)/(ac*ac*ac), d2 = QC(1)/(ab*ab*ab);
                QC p4 = elem_pe4(A1, p1.b, p1.g, a2, p2.b, p2.g);
                QC hb = -0.125Q*p4 + 0.5Q*(sp.Z1*d1 + sp.Z2*d2);
                QC ub = sp.c1*elem_E0mH0_invr1(A1, p1.b, p1.g, a2, p2.b, p2.g, E0, sp)
                      + sp.c2*elem_E0mH0_invr2(A1, p1.b, p1.g, a2, p2.b, p2.g, E0, sp);
                QC cc = (sp.mu1*sp.Z1 - p2.b)*d1 + (sp.mu2*sp.Z2 - p2.g)*d2;
                out[0] = hb - ub - cc;
                out[1] = hb - ub;
                out[2] = elem_4pidelta_prime_r1(A1, p1.b, p1.g, a2, p2.b, p2.g, sp);
                out[3] = elem_4pidelta_prime_r2(A1, p1.b, p1.g, a2, p2.b, p2.g, sp);
                out[4] = elem_Hret_e1(A1, p1.b, p1.g, a2, p2.b, p2.g, sp.Z1, sp.M1);
                out[5] = elem_Hret_e2(A1, p1.b, p1.g, a2, p2.b, p2.g, sp.Z2, sp.M2);
                out[6] = elem_Hret_12(A1, p1.b, p1.g, a2, p2.b, p2.g, sp.Z1, sp.Z2, sp.M1, sp.M2);
                if (inB0) { Perim P; P.init(a, b, g, 2); v1 = -sp.Z1*P.G(1,0,1); v2 = -sp.Z2*P.G(1,1,0); }
            };
            QC Mp[7], Mm[7], v1p(0,0), v2p(0,0), v1m(0,0), v2m(0,0);
            ev7(a1p, Mp, v1p, v2p);
            if (im1) ev7(a1m, Mm, v1m, v2m); else { for(int m=0;m<7;++m) Mm[m]=Mp[m]; v1m=v1p; v2m=v2p; }
            for (int m=0; m<7; ++m) {
                sr[m] += 0.5Q*(Mm[m].re+Mp[m].re)*cr2[j]; if(im2) sr[m] += 0.5Q*(Mp[m].im+Mm[m].im)*ci2[j];
                if (im1) { si[m] += 0.5Q*(Mp[m].im-Mm[m].im)*cr2[j]; if(im2) si[m] += 0.5Q*(Mm[m].re-Mp[m].re)*ci2[j]; }
            }
            if (inB0) {
                vr1 += 0.5Q*(v1m.re+v1p.re)*cr2[j]; if(im2) vr1 += 0.5Q*(v1p.im+v1m.im)*ci2[j];
                vr2 += 0.5Q*(v2m.re+v2p.re)*cr2[j]; if(im2) vr2 += 0.5Q*(v2p.im+v2m.im)*ci2[j];
                if (im1) {
                    vi1 += 0.5Q*(v1p.im-v1m.im)*cr2[j]; if(im2) vi1 += 0.5Q*(v1m.re-v1p.re)*ci2[j];
                    vi2 += 0.5Q*(v2p.im-v2m.im)*cr2[j]; if(im2) vi2 += 0.5Q*(v2m.re-v2p.re)*ci2[j];
                }
            }
        }
        rhs_HBp[ri]=sr[0]; rhs_HBp_nc[ri]=sr[1]; rhs_d1p[ri]=sr[2]; rhs_d2p[ri]=sr[3];
        rhs_Hrete1[ri]=sr[4]; rhs_Hrete2[ri]=sr[5]; rhs_Hret12[ri]=sr[6];
        if (im1) {
            rhs_HBp[ri+1]=si[0]; rhs_HBp_nc[ri+1]=si[1]; rhs_d1p[ri+1]=si[2]; rhs_d2p[ri+1]=si[3];
            rhs_Hrete1[ri+1]=si[4]; rhs_Hrete2[ri+1]=si[5]; rhs_Hret12[ri+1]=si[6];
        }
        if (inB0) { rhs_V1_0[ri]=vr1; rhs_V2_0[ri]=vr2; if(im1){rhs_V1_0[ri+1]=vi1; rhs_V2_0[ri+1]=vi2;} }
    }
    printf("  Fused 7 RHS assembled in %.2fs\n", std::chrono::duration<double>(std::chrono::steady_clock::now()-tr0).count());

    auto dot_vec = [&](const std::vector<Q>& u, const std::vector<Q>& v) {
        Q s = 0; for (int i = 0; i < (int)u.size(); ++i) s += u[i] * v[i]; return s;
    };
    // Solve S0 x = rhs_V1_0, rhs_V2_0 (in B0 — 5x faster!) for regular cross <V1 (Hret_e2+Hret_12)>!
    std::vector<Q> S0_copy = S0;
    std::vector<std::vector<Q>> v_sols = {rhs_V1_0, rhs_V2_0};
    solve_spd_cholesky_quad(N0, S0_copy, v_sols, false);
    Q V1_Hret_cross = 0, V2_Hret_cross = 0;
    for (int i=0; i<N0; ++i) {
        V1_Hret_cross += v_sols[0][i] * (rhs_Hrete2[i] + rhs_Hret12[i]);
        V2_Hret_cross += v_sols[1][i] * (rhs_Hrete1[i] + rhs_Hret12[i]);
    }
    print_q("<V1 (Hret_e2 + Hret_12)>", V1_Hret_cross, 10);
    print_q("<V2 (Hret_e1 + Hret_12)>", V2_Hret_cross, 10);

    // Project RHS orthogonal to ci0
    auto proj_perp = [&](std::vector<Q>& v) {
        Q dot = dot_vec(ci0, v);
        for (int i = 0; i < Ni; ++i) v[i] -= dot * w0[i];
    };
    std::vector<Q> b_HBp = rhs_HBp; proj_perp(b_HBp);
    std::vector<Q> b_HBp_nc = rhs_HBp_nc; proj_perp(b_HBp_nc);
    std::vector<Q> b_d1p = rhs_d1p; proj_perp(b_d1p);
    std::vector<Q> b_d2p = rhs_d2p; proj_perp(b_d2p);
    std::vector<Q> b_Hrete(Ni), b_Hretall(Ni);
    for (int i = 0; i < Ni; ++i) {
        b_Hrete[i] = rhs_Hrete1[i] + rhs_Hrete2[i];
        b_Hretall[i] = b_Hrete[i] + rhs_Hret12[i];
    }
    proj_perp(b_Hrete); proj_perp(b_Hretall);

    // Solve (Ei0*Si - Hi) x = b via contiguous-buffer Cholesky!
    std::vector<Q> K((size_t)Ni * Ni);
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < Ni; ++i) {
        Q wi = w0[i]; const Q* rS = &Si[(size_t)i * Ni]; const Q* rH = &Hi[(size_t)i * Ni]; Q* rK = &K[(size_t)i * Ni];
        for (int j = 0; j <= i; ++j) rK[j] = rH[j] - Ei0 * rS[j] + wi * w0[j];
    }
    std::vector<std::vector<Q>> sols = {b_HBp, b_d1p, b_d2p, b_Hrete, b_Hretall, b_HBp_nc};
    if (!solve_spd_cholesky_quad(Ni, K, sols, true)) {
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < Ni; ++i) {
            Q wi = w0[i]; const Q* rS = &Si[(size_t)i * Ni]; const Q* rH = &Hi[(size_t)i * Ni]; Q* rK = &K[(size_t)i * Ni];
            for (int j = 0; j < Ni; ++j) rK[j] = Ei0 * rS[j] - rH[j] + wi * w0[j];
        }
        solve_lu_quad(Ni, K, sols);
    }
    auto t3 = std::chrono::steady_clock::now();
    printf("All Ni=%d linear solves done in %.2fs\n", Ni, std::chrono::duration<double>(t3-t2).count());

    Q EB_prime = dot_vec(b_HBp, sols[0]);
    Q ER_prime = 2.0Q * dot_vec(b_Hrete, sols[0]);
    Q K_BF_1 = (2.0Q/3.0Q) * dot_vec(b_d1p, sols[0]);
    Q K_BF_2 = (2.0Q/3.0Q) * dot_vec(b_d2p, sols[0]);
    Q K_ret_1 = (2.0Q/3.0Q) * dot_vec(b_d1p, sols[4]);
    Q K_ret_2 = (2.0Q/3.0Q) * dot_vec(b_d2p, sols[4]);
    Q K_FF_1 = (1.0Q/16.0Q) * dot_vec(b_d1p, sols[1]);
    Q K_FF_2 = (1.0Q/16.0Q) * dot_vec(b_d2p, sols[2]);

    print_q("E'_B (Korobov -0.300935 / -0.299920)", EB_prime, 10);
    print_q("E'_B [NO cusp_corr]", dot_vec(b_HBp_nc, sols[5]), 10);
    print_q("(2/3)<4pi[d1]' G' H_B'> [NO cc]", (2.0Q/3.0Q)*dot_vec(b_d1p, sols[5]), 10);
    print_q("(2/3)<4pi[d2]' G' H_B'> [NO cc]", (2.0Q/3.0Q)*dot_vec(b_d2p, sols[5]), 10);
    print_q("E'_R (Korobov -0.001189 / -0.001582)", ER_prime, 10);
    print_q("(2/3)<4pi[d1]' G' H_B'>", K_BF_1, 10);
    print_q("(2/3)<4pi[d2]' G' H_B'>", K_BF_2, 10);
    print_q("(2/3)<4pi[d1]' G' H_ret>", K_ret_1, 10);
    print_q("(2/3)<4pi[d2]' G' H_ret>", K_ret_2, 10);
    print_q("<pi[d1]' G' pi[d1]'>", K_FF_1, 10);
    print_q("<pi[d2]' G' pi[d2]'>", K_FF_2, 10);

    // ========================================================================
    // Assemble COMPLETE EXACT kin, so-fo, sec_cc (molecular - atomic 1S)!
    // ========================================================================
    Q alpha = 1.0Q / 137.035999177Q;
    Q Rinf_c = 3.2898419602500e15Q;
    Q ln2 = logq(2.0Q);

    auto report_nucleus = [&](const char* nm, Q Ma, Q Mb, Q Za, Q Zb, Q ga, Q mua, Q ca, Q cb,
                              Q pid_a, Q inv_ra, Q r4_a, Q r3_a, Q Vrhoa_r, Q p2rhoa_p, Q p4Va_p,
                              Q Va_rhob, Q Vb_rhoa, Q e1e2, Q ea_eR, Q eb_eR, Q pWVP_a, Q Va_Hret_cr,
                              Q pe_pida_pe, Q Pb2_pida, Q pePb_pida, Q K_BF, Q K_BF_nc, Q K_ret, Q K_FF) {
        Q Hz = alpha*alpha*alpha*alpha * (ga / Ma) * (2.0Q * Rinf_c);
        // 1) KIN sector (mol - atom):
        Q dH2 = (1.0Q/12.0Q) * (-4.0Q*mua*(r4_a + 2.0Q*mua*r3_a) + p2rhoa_p);
        Q Vp4 = -(mua/12.0Q) * (-4.0Q*(1.0Q - 1.0Q/Ma)*(r4_a + 2.0Q*mua*r3_a) + p4Va_p);
        Q Vrho_t = (2.0Q*ca/3.0Q - mua/6.0Q)*Vrhoa_r - (mua/6.0Q)*Va_rhob + (2.0Q*cb/3.0Q)*Vb_rhoa;
        Q r4_cr = (-2.0Q*ca/3.0Q + mua/6.0Q)*r4_a + (-2.0Q*mua*cb/3.0Q + 1.0Q/6.0Q)*e1e2
                + (1.0Q/(6.0Q*Ma))*ea_eR + (1.0Q/(3.0Q*Mb))*eb_eR;
        Q VHret = (4.0Q*mua/3.0Q) * (-0.5Q/Ma * r4_a + (1.0Q/Ma)*pWVP_a + Va_Hret_cr);
        Q disc = (4.0Q*mua/3.0Q)*inv_ra*(HB + Hret_all) - (8.0Q/3.0Q)*pid_a*UB;
        Q kin_mol = dH2 + Vp4 + Vrho_t + r4_cr + VHret + disc + K_BF + K_ret;
        Q kin_atom = pid_a * (2.0Q + (1.0Q/Ma)*(46.0Q/3.0Q - (8.0Q/3.0Q)*logq(2.0Q*mua)));
        Q dA_kin = kin_mol - kin_atom;

        // 2) SO-FO sector (coeff of (Za)^6 * (ga/Ma) * ((ga-1)/(ga*Ma)) -> in units of (ga/Ma)):
        //    Wait: prefactor of H_so is (ga - 1) / Ma^2, so relative to (ga / Ma) it is ((ga - 1)/(ga * Ma))!
        //    Operator: (7/12) r4_a - (1/12) e1e2 - (2/3) ea_eR + (1/6) pe_pida_pe + (1/3)(E0 - T_nuc) pid_a
        //    Note T_nuc * pid_a = (1/(2 Ma))*(P_a^2 pid_a) + (1/(2 Mb))*(P_b^2 pid_a)
        //      Wait: P_a^2 = p_e^2 + P_b^2 + 2 p_e.P_b; near r_a = 0, T_nuc = (1/(2 Ma))(P_b^2 + 2 p_e.P_b) + (1/(2 Mb)) P_b^2!
        //      (The p_e^2/(2 Ma) part is already absorbed in reduced mass mu_a -> pure delta, cancels in mol-atom!)
        Q Tnuc_pid = (0.5Q/Ma)*(Pb2_pida + 2.0Q*pePb_pida) + (0.5Q/Mb)*Pb2_pida;
        Q sofo_raw = (7.0Q/12.0Q)*r4_a - (1.0Q/12.0Q)*e1e2 - (2.0Q/3.0Q)*ea_eR
                   + (2.0Q/9.0Q)*(pe_pida_pe + pePb_pida) + (1.0Q/3.0Q)*(E0*pid_a - Tnuc_pid);
        Q sofo_atom = pid_a * mua * (-29.0Q/6.0Q + (14.0Q/3.0Q)*logq(2.0Q*mua));
        Q dA_sofo = ((ga - 1.0Q) / (ga * Ma)) * (sofo_raw - sofo_atom);

        // 3) SEC_CC sector (coeff of (ga/Ma)^2 -> relative to (ga/Ma) is (ga/Ma)):
        Q seccc_raw = (-8.0Q/9.0Q) * (K_FF + mua*pid_a*inv_ra + (mua/8.0Q)*r4_a);
        Q seccc_atom = (-8.0Q/9.0Q) * mua * mua * pid_a * (logq(2.0Q*mua) - 2.5Q);
        Q dA_seccc = (ga / Ma) * (seccc_raw - seccc_atom);

        printf("\n  --- %s (Hz_unit = %.4f Hz/a.u.) ---\n", nm, (double)Hz);
        printf("    [KIN: dH2=%+.6f Vp4=%+.6f Vrho=%+.6f r4cr=%+.6f VHret=%+.6f disc=%+.6f K_BF=%+.6f K_ret=%+.6f | mol=%+.6f atom=%+.6f]\n", (double)dH2,(double)Vp4,(double)Vrho_t,(double)r4_cr,(double)VHret,(double)disc,(double)K_BF,(double)K_ret,(double)kin_mol,(double)kin_atom);
        Q dA_kin_nc = (kin_mol - K_BF + K_BF_nc) - kin_atom;
        printf("    dA_kin   (+cc)      = %+.10f a.u.  = %+10.4f Hz\n", (double)dA_kin,    (double)(dA_kin*Hz));
        printf("    dA_kin   (NO cc)    = %+.10f a.u.  = %+10.4f Hz\n", (double)dA_kin_nc, (double)(dA_kin_nc*Hz));
        printf("    dA_sofo  (mol-atom) = %+.10f a.u.  = %+10.4f Hz\n", (double)dA_sofo,  (double)(dA_sofo*Hz));
        printf("    dA_seccc (mol-atom) = %+.10f a.u.  = %+10.4f Hz\n", (double)dA_seccc, (double)(dA_seccc*Hz));
        printf("    SUM(kin+sofo+seccc) = %+.10f a.u.  = %+10.4f Hz\n",
               (double)(dA_kin+dA_sofo+dA_seccc), (double)((dA_kin+dA_sofo+dA_seccc)*Hz));
    };

    // Note sign of ea_eR:
    //   For nucleus 1: r1.R/(r1^3 R^3) = F[OP_E1ER] (+0.06154); r2.R/(r2^3 R^3) = F[OP_E2ER] (-0.06155)
    //   For nucleus 2: swap 1 <-> 2 flips R = R2 - R1 -> -R = R1 - R2!
    //     So (r2 . (-R))/(r2^3 R^3) = -F[OP_E2ER] (+0.06155), and (r1 . (-R))/(r1^3 R^3) = -F[OP_E1ER] (-0.06154)!
    report_nucleus("Nucleus 1", sp.M1, sp.M2, sp.Z1, sp.Z2, sp.g1, sp.mu1, sp.c1, sp.c2,
                   pi_d1, inv_r1, F[OP_R1M4], F[OP_R1M3], V1rho1_r, p2rho1_p, p4V1_p,
                   F[OP_V1RHO2], F[OP_V2RHO1], F[OP_E1E2], F[OP_E1ER], F[OP_E2ER], F[OP_PW1V1P1], V1_Hret_cross,
                   F[OP_PE_PID1_PE], F[OP_P2SQ_PID1], F[OP_PEP2_PID1], K_BF_1, (2.0Q/3.0Q)*dot_vec(b_d1p, sols[5]), K_ret_1, K_FF_1);
    report_nucleus("Nucleus 2", sp.M2, sp.M1, sp.Z2, sp.Z1, sp.g2, sp.mu2, sp.c2, sp.c1,
                   pi_d2, inv_r2, F[OP_R2M4], F[OP_R2M3], V2rho2_r, p2rho2_p, p4V2_p,
                   F[OP_V2RHO1], F[OP_V1RHO2], F[OP_E1E2], -F[OP_E2ER], -F[OP_E1ER], F[OP_PW2V2P2], V2_Hret_cross,
                   F[OP_PE_PID2_PE], F[OP_P1SQ_PID2], F[OP_PEP1_PID2], K_BF_2, (2.0Q/3.0Q)*dot_vec(b_d2p, sols[5]), K_ret_2, K_FF_2);
}

int main(int argc, char** argv) {
    setvbuf(stdout, nullptr, _IONBF, 0);
    init_qtables();
    Q mp = 1836.152673426Q, md = 3670.482967655Q;
    Q gp = 5.5856946893Q,   gd = 1.7140254606Q;
    int n1 = (argc > 1) ? atoi(argv[1]) : 160;
    int n2 = (argc > 2) ? atoi(argv[2]) : 80;
    int nc = (argc > 3) ? atoi(argv[3]) : 50;
    int nint = (argc > 4) ? atoi(argv[4]) : 32;
    int dec = (argc > 5) ? atoi(argv[5]) : 4;

    SystemParams hd; hd.init("HD+ (v=0,L=0) [1=d, 2=p]", md, mp, 1.0Q, 1.0Q, gd, gp);
    int which = (argc > 6) ? atoi(argv[6]) : 0;
    if (which == 0 || which == 1) run_system(hd, -0.5978979686Q, n1, n2, nc, nint, dec);
    SystemParams h2; h2.init("H2+ (v=0,L=0) [1=p, 2=p]", mp, mp, 1, 1, gp, gp);
    if (which == 0 || which == 2) run_system(h2, -0.5971390631Q, n1, n2, nc, nint, dec);
    if (which == 3) {
        SystemParams hd1; hd1.init("HD+ (v=1,L=0) [1=d, 2=p]", md, mp, 1, 1, gd, gp);
        run_system(hd1, -0.5891818296Q, n1, n2, nc, nint, dec);
    }
    if (which == 4) {
        SystemParams h21; h21.init("H2+ (v=1,L=0) [1=p, 2=p]", mp, mp, 1, 1, gp, gp);
        run_system(h21, -0.5871556792Q, n1, n2, nc, nint, dec);
    }
    return 0;
}
