#include "qintegrals.hpp"
#include <omp.h>
#include <vector>
#include <string>
#include <algorithm>
#include <chrono>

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
    void init(std::string nm, Q m1, Q m2, Q z1, Q z2, Q gg1, Q gg2) {
        name = nm; M1 = m1; M2 = m2; Z1 = z1; Z2 = z2; g1 = gg1; g2 = gg2;
    }
};

inline void print_q(const char* label, Q val, int prec = 12) {
    char buf[128];
    quadmath_snprintf(buf, sizeof(buf), "%.*Qf", prec, val);
    printf("  %-38s = %s\n", label, buf);
}

// Exact integral J_sq_R(a, b, c) = int dR dr1 dr2 [ R * (r2^2 - R^2)^2 / r1^2 ] e^{-aR - b r1 - c r2}
// = (1/4) int_0^inf (e^{-b r}/r^2) [ I_{s,3}(r) I_{t,2}(r) + I_{s,2}(r) I_{t,3}(r) ] dr
inline QC compute_R_sq_diff_r1_m2(const QC& a, const QC& b, const QC& c) {
    QC z = 0.5Q*(a+c), d = 0.5Q*(a-c);
    if (qnorm2(d) < 0.0625Q * qnorm2(z)) {
        // Taylor in d around 0:
        //   I_{t,2}(r) = sum_{k>=0} d^{2k}/(2k)! * 2 r^{2k+3} / (2k+3)
        //   I_{t,3}(r) = sum_{k>=0} -d^{2k+1}/(2k+1)! * 2 r^{2k+5} / (2k+5)
        //   int_0^inf r^m e^{-L r} dr = m! / L^{m+1}
        QC L = z + b, iL = QC(1)/L, iz = QC(1)/z;
        QC iz2 = iz*iz, iz3 = iz2*iz, iz4 = iz3*iz, d2 = d*d;
        QC sum(0, 0), d2k(1, 0);
        // Track M1 = (2k+1)!/L^{2k+2} (for r^{2k+1} = r^{2k+3}/r^2)
        // and   M3 = (2k+3)!/L^{2k+4} (for r^{2k+3} = r^{2k+5}/r^2)!
        QC M1 = iL * iL;               // 1!/L^2
        Q fact2k = 1.0Q;
        for (int k = 0; k < 55; ++k) {
            if (k > 0) {
                fact2k *= Q(2*k - 1) * Q(2*k);
                M1 = M1 * (Q(2*k) * Q(2*k + 1) * iL * iL);
            }
            // int r^{2k+1} I_{s,3}(r) e^{-b r} dr:
            //   I_{s,3}(r) = e^{-z r} * (6/z^4 + 6 r/z^3 + 3 r^2/z^2 + r^3/z)
            Q p2 = Q(2*k + 2), p3 = Q(2*k + 3), p4 = Q(2*k + 4), p5 = Q(2*k + 5);
            QC int_s3 = M1 * (6.0Q*iz4 + 6.0Q*iz3*p2*iL + 3.0Q*iz2*p2*p3*iL*iL + iz*p2*p3*p4*iL*iL*iL);
            // int r^{2k+3} I_{s,2}(r) e^{-b r} dr:
            //   I_{s,2}(r) = e^{-z r} * (2/z^3 + 2 r/z^2 + r^2/z)
            QC M3 = M1 * (p2 * p3 * iL * iL);
            QC int_s2 = M3 * (2.0Q*iz3 + 2.0Q*iz2*p4*iL + iz*p4*p5*iL*iL);
            Q c_t2 = 2.0Q / (fact2k * p3);
            Q c_t3 = -2.0Q / (fact2k * Q(2*k + 1) * p5);
            QC add = 0.25Q * d2k * (c_t2 * int_s3 + c_t3 * d * int_s2);
            sum += add;
            if (k > 4 && qnorm2(add) < 1e-70Q * qnorm2(sum)) break;
            d2k = d2k * d2;
        }
        return sum;
    } else {
        // Exact closed form!
        // I_{s,3}(r) = e^{-zr}*(6/z^4 + 6r/z^3 + 3r^2/z^2 + r^3/z)
        // I_{s,2}(r) = e^{-zr}*(2/z^3 + 2r/z^2 + r^2/z)
        // I_{t,2}(r) = e^{dr}*(2/d^3 - 2r/d^2 + r^2/d) + e^{-dr}*(-2/d^3 - 2r/d^2 - r^2/d)
        // I_{t,3}(r) = e^{dr}*(-6/d^4 + 6r/d^3 - 3r^2/d^2 + r^3/d) + e^{-dr}*(6/d^4 + 6r/d^3 + 3r^2/d^2 + r^3/d)
        // Product divided by r^2 has powers r^{-2}, r^{-1}, r^0, r^1, r^2, r^3!
        // Finite part of int_0^inf r^p e^{-L r} dr (all singular 1/eps and ln(eps) cancel between L1=b+c and L2=a+b!):
        auto eval_p7 = [](const QC& L, const QC c[7]) -> QC {
            // c[0]*r^{-2} + c[1]*r^{-1} + c[2]*r^0 + c[3]*r^1 + c[4]*r^2 + c[5]*r^3 + c[6]*r^4
            QC lnL = qlog(L), iL = QC(1)/L;
            QC iL2 = iL*iL, iL3 = iL2*iL, iL4 = iL3*iL, iL5 = iL4*iL;
            return c[0]*L*(lnL - 1.0Q) - c[1]*lnL + c[2]*iL + c[3]*iL2 + 2.0Q*c[4]*iL3 + 6.0Q*c[5]*iL4 + 24.0Q*c[6]*iL5;
        };
        auto conv4 = [&](const QC p[4], const QC q[4], const QC& L) -> QC {
            QC r[7] = {0,0,0,0,0,0,0};
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j)
                    r[i + j] += p[i] * q[j];
            return eval_p7(L, r);
        };
        QC iz = QC(1)/z, iz2 = iz*iz, iz3 = iz2*iz, iz4 = iz3*iz;
        QC id = QC(1)/d, id2 = id*id, id3 = id2*id, id4 = id3*id;
        QC L1 = b + c, L2 = a + b;
        QC ps3[4] = {6*iz4, 6*iz3, 3*iz2, iz};
        QC ps2[4] = {2*iz3, 2*iz2, iz, 0};
        QC qt2p[4] = { 2*id3, -2*id2,  id, 0};
        QC qt2m[4] = {-2*id3, -2*id2, -id, 0};
        QC qt3p[4] = { 6*id4, -6*id3,  3*id2, -id};
        QC qt3m[4] = {-6*id4, -6*id3, -3*id2, -id};
        QC s3t2 = conv4(ps3, qt2p, L1) + conv4(ps3, qt2m, L2);
        QC s2t3 = conv4(ps2, qt3p, L1) + conv4(ps2, qt3m, L2);
        return 0.25Q * (s3t2 + s2t3);
    }
}

// int (R * Q / r1^2) e^{-a R - b r1 - c r2} dR dr1 dr2
inline QC integral_R_Q_over_r1sq(const QC& a, const QC& b, const QC& c) {
    Perim P; P.init(a, b, c, 3);
    QC J = compute_R_sq_diff_r1_m2(a, b, c);
    return 0.25Q * (2.0Q*P.G(3, 0, 0) + 2.0Q*P.G(1, 0, 2) - P.G(1, 2, 0) - J);
}

// S and H for L=0 initial state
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

// S and H for P^e (L'=1, Pi=+1) basis: e_k = (r1 x r2) exp(-a_k R - b_k r1 - g_k r2)
// Helper: int Q * R^l r1^m r2^n e^{-a R - b r1 - c r2}
inline QC Q_G(const Perim& P, int l, int m, int n) {
    return 0.25Q * (2.0Q*P.G(l+2, m+2, n) + 2.0Q*P.G(l+2, m, n+2) + 2.0Q*P.G(l, m+2, n+2)
                  - P.G(l+4, m, n) - P.G(l, m+4, n) - P.G(l, m, n+4));
}

inline void elem_SH_Pe(const QC& a1, Q b1, Q g1, const QC& a2, Q b2, Q g2,
                       const SystemParams& sp, QC& S_val, QC& H_val) {
    QC a = a1 + a2, b(b1 + b2, 0), c(g1 + g2, 0);
    Perim P; P.init(a, b, c, 7);
    QC S = Q_G(P, 1, 1, 1);
    S_val = S;
    // Exact symmetric IBP kinetic energy for v * phi (v = r1 x r2):
    //   int [ Q (grad_X phi1).(grad_X phi2) - Q*((c1_r/rA) + ...) + 2 r_opp^2 ] R r1 r2
    // Wait: let's verify against direct Laplacian -0.5 * Q * [ b2^2+g2^2 - 4 b2/r1 - 4 g2/r2 + b2 g2 (r1/r2+r2/r1-R^2/(r1 r2)) ]!
    // IBP form (manifestly symmetric in 1 <-> 2!):
    QC Te = (b1*b2 + g1*g2)*S + 0.5Q*(b1*g2 + g1*b2)*(Q_G(P,1,2,0) + Q_G(P,1,0,2) - Q_G(P,3,0,0))
            - (b1 + b2)*Q_G(P,1,0,1) - (g1 + g2)*Q_G(P,1,1,0) + 2.0Q*P.G(3,1,1);
    QC T1 = (QC(b1*b2) + a1*a2)*S + 0.5Q*(b1*a2 + a1*b2)*(Q_G(P,0,2,1) + Q_G(P,2,0,1) - Q_G(P,0,0,3))
            - (b1 + b2)*Q_G(P,1,0,1) - (a1 + a2)*Q_G(P,0,1,1) + 2.0Q*P.G(1,1,3);
    QC T2 = (QC(g1*g2) + a1*a2)*S + 0.5Q*(g1*a2 + a1*g2)*(Q_G(P,2,1,0) + Q_G(P,0,1,2) - Q_G(P,0,3,0))
            - (g1 + g2)*Q_G(P,1,1,0) - (a1 + a2)*Q_G(P,0,1,1) + 2.0Q*P.G(1,3,1);
    QC V = -sp.Z1*Q_G(P,1,0,1) - sp.Z2*Q_G(P,1,1,0) + (sp.Z1*sp.Z2)*Q_G(P,0,1,1);
    H_val = 0.5Q*Te + (0.5Q/sp.M1)*T1 + (0.5Q/sp.M2)*T2 + V;
}

inline QC elem_H_Pe_direct(const QC& a1, Q b1, Q g1, const QC& a2, Q b2, Q g2, const SystemParams& sp) {
    QC a = a1 + a2, b(b1 + b2, 0), c(g1 + g2, 0);
    Perim P; P.init(a, b, c, 7);
    QC S = Q_G(P, 1, 1, 1);
    QC Te = -0.5Q * ((b2*b2+g2*g2)*S - 4*b2*Q_G(P,1,0,1) - 4*g2*Q_G(P,1,1,0)
                     + b2*g2*(Q_G(P,1,2,0) + Q_G(P,1,0,2) - Q_G(P,3,0,0)));
    QC T1 = -(0.5Q/sp.M1) * ((QC(b2*b2)+a2*a2)*S - 4*b2*Q_G(P,1,0,1) - 4*a2*Q_G(P,0,1,1)
                             + b2*a2*(Q_G(P,0,2,1) + Q_G(P,2,0,1) - Q_G(P,0,0,3)));
    QC T2 = -(0.5Q/sp.M2) * ((QC(g2*g2)+a2*a2)*S - 4*g2*Q_G(P,1,1,0) - 4*a2*Q_G(P,0,1,1)
                             + g2*a2*(Q_G(P,2,1,0) + Q_G(P,0,1,2) - Q_G(P,0,3,0)));
    QC V = -sp.Z1*Q_G(P,1,0,1) - sp.Z2*Q_G(P,1,1,0) + (sp.Z1*sp.Z2)*Q_G(P,0,1,1);
    return Te + T1 + T2 + V;
}

// Fast contiguous Cholesky solver for SPD K = H^{Pe} - E0 * S^{Pe} (solves (E0*S - H) x = b, negates!)
bool solve_spd_cholesky(int n, std::vector<Q>& K, std::vector<std::vector<Q>>& B) {
    bool ok = true; Q inv_diag = 0; std::vector<Q> col_k(n);
    #pragma omp parallel
    {
        for (int k = 0; k < n; ++k) {
            #pragma omp single
            {
                Q d = K[(size_t)k*n+k];
                if (d <= 0.0Q) { printf("Cholesky failed at k=%d: d=%.3e\n", k, (double)d); ok = false; }
                else { Q sq = sqrtq(d); K[(size_t)k*n+k] = sq; inv_diag = 1.0Q/sq; }
            }
            if (!ok) break;
            Q id = inv_diag;
            #pragma omp for schedule(static)
            for (int i = k + 1; i < n; ++i) { Q v = K[(size_t)i*n+k]*id; K[(size_t)i*n+k] = v; col_k[i] = v; }
            #pragma omp for schedule(dynamic, 12)
            for (int i = k + 1; i < n; ++i) {
                Q lik = col_k[i]; Q* ri = &K[(size_t)i*n];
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
            Q s = x[i]; const Q* ri = &K[(size_t)i*n];
            for (int j = 0; j < i; ++j) s -= ri[j]*x[j];
            x[i] = s / ri[i];
        }
        for (int i = n - 1; i >= 0; --i) {
            Q s = x[i];
            for (int j = i + 1; j < n; ++j) s -= K[(size_t)j*n+i]*x[j];
            x[i] = s / K[(size_t)i*n+i];
        }
        for (int i = 0; i < n; ++i) x[i] = -x[i];
    }
    return true;
}

Q solve_eigenpair(int N, const std::vector<Q>& S, const std::vector<Q>& H, Q sigma, std::vector<Q>& c) {
    std::vector<Q> A((size_t)N*N);
    #pragma omp parallel for schedule(static)
    for (size_t k = 0; k < (size_t)N*N; ++k) A[k] = H[k] - sigma*S[k];
    std::vector<int> piv(N); for (int i = 0; i < N; ++i) piv[i] = i;
    Q inv_akk_s = 0;
    #pragma omp parallel
    {
        for (int k = 0; k < N; ++k) {
            #pragma omp single
            {
                int p = k; Q mv = fabsq(A[(size_t)k*N+k]);
                for (int i = k+1; i < N; ++i) { Q v = fabsq(A[(size_t)i*N+k]); if (v > mv) { mv = v; p = i; } }
                if (p != k) { std::swap(piv[k], piv[p]); for (int j=0;j<N;++j) std::swap(A[(size_t)k*N+j], A[(size_t)p*N+j]); }
                inv_akk_s = 1.0Q / A[(size_t)k*N+k];
            }
            Q ia = inv_akk_s; Q* rk = &A[(size_t)k*N];
            #pragma omp for schedule(static)
            for (int i = k+1; i < N; ++i) {
                Q* ri = &A[(size_t)i*N]; Q m = ri[k]*ia; ri[k] = m;
                for (int j = k+1; j < N; ++j) ri[j] -= m*rk[j];
            }
        }
    }
    c.assign(N, 0); for (int i = 0; i < N; ++i) c[i] = sinq(Q(i+1)*1.23456Q);
    Q E = sigma; std::vector<Q> Sc(N), x(N);
    for (int it = 0; it < 20; ++it) {
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < N; ++i) { Q s=0; const Q* r=&S[(size_t)i*N]; for (int j=0;j<N;++j) s+=r[j]*c[j]; Sc[i]=s; }
        for (int i = 0; i < N; ++i) x[i] = Sc[piv[i]];
        for (int i = 0; i < N; ++i) { Q s=x[i]; const Q* r=&A[(size_t)i*N]; for (int j=0;j<i;++j) s-=r[j]*x[j]; x[i]=s; }
        for (int i = N-1; i >= 0; --i) { Q s=x[i]; const Q* r=&A[(size_t)i*N]; for (int j=i+1;j<N;++j) s-=r[j]*x[j]; x[i]=s/r[i]; }
        Q n2 = 0, ry = 0;
        #pragma omp parallel for reduction(+:n2,ry) schedule(static)
        for (int i = 0; i < N; ++i) { Q sS=0, sH=0; const Q* rS=&S[(size_t)i*N]; const Q* rH=&H[(size_t)i*N]; for (int j=0;j<N;++j){sS+=rS[j]*x[j];sH+=rH[j]*x[j];} n2+=x[i]*sS; ry+=x[i]*sH; }
        Q inv = 1.0Q/sqrtq(n2); for (int i=0;i<N;++i) c[i] = x[i]*inv;
        Q En = ry/n2; if (it > 2 && fabsq(En-E) < 1e-30Q) { E=En; break; } E = En;
    }
    return E;
}

template <typename ElemSH>
void assemble_SH_gen(const FlatBasis& B, const SystemParams& sp, std::vector<Q>& S, std::vector<Q>& H, ElemSH&& fn) {
    int N = B.N(), P = (int)B.pairs.size();
    S.assign((size_t)N*N, 0); H.assign((size_t)N*N, 0);
    std::vector<int> off(P); int pos = 0;
    for (int p = 0; p < P; ++p) { off[p] = pos; pos += (B.pairs[p].ai != 0.0Q) ? 2 : 1; }
    #pragma omp parallel for schedule(dynamic, 4)
    for (int i = 0; i < P; ++i) {
        const auto& p1 = B.pairs[i]; QC a1p(p1.ar, p1.ai), a1m(p1.ar, -p1.ai);
        bool im1 = (p1.ai != 0.0Q); int ri = off[i];
        for (int j = i; j < P; ++j) {
            const auto& p2 = B.pairs[j]; QC a2(p2.ar, p2.ai); bool im2 = (p2.ai != 0.0Q); int rj = off[j];
            QC Sp, Hp, Sm, Hm;
            fn(a1p, p1.b, p1.g, a2, p2.b, p2.g, sp, Sp, Hp);
            if (im1) fn(a1m, p1.b, p1.g, a2, p2.b, p2.g, sp, Sm, Hm); else { Sm=Sp; Hm=Hp; }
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

void run_Pe(const SystemParams& sp, Q E_guess, int n1, int n2, int nc, int np1, int np_cusp, int dec) {
    auto t0 = std::chrono::steady_clock::now();
    printf("\n======================================================================\n");
    printf("P^e (L'=1, Pi=+1) SPIN-ORBIT SOLVER: %s\n", sp.name.c_str());
    // 1. Initial L=0 state
    FlatBasis B0; int idx = 1;
    for (int k = 0; k < n1; ++k, ++idx) B0.add(2.5Q+2.4Q*qrand_seq(idx,2), 0.2Q+14.0Q*qrand_seq(idx,3), 1.9Q*qrand_seq(idx,5), 1.9Q*qrand_seq(idx,7));
    for (int k = 0; k < n2; ++k, ++idx) B0.add(1.4Q+2.2Q*qrand_seq(idx,2), 0.05Q+7.5Q*qrand_seq(idx,3), 1.65Q*qrand_seq(idx,5), 1.65Q*qrand_seq(idx,7));
    for (int k = 0; k < nc/2; ++k, ++idx) {
        Q ar = 3.0Q+1.8Q*qrand_seq(idx,2), ai = 0.2Q+11.5Q*qrand_seq(idx,3);
        Q b = expq(logq(1.85Q)+(logq(30.0Q)-logq(1.85Q))*qrand_seq(idx,5)), g = 1.70Q*qrand_seq(idx,7);
        B0.add(ar, ai, b, g); B0.add(ar, ai, g, b);
    }
    std::vector<Q> S0, H0, c0;
    assemble_SH_gen(B0, sp, S0, H0, elem_SH0);
    Q E0 = solve_eigenpair(B0.N(), S0, H0, E_guess, c0);
    print_q("E0 (L=0)", E0, 14);

    // 2. Intermediate P^e basis (main molecular + multilayer short-range near r1=0 and r2=0!)
    FlatBasis Bp; int idxp = 5000;
    for (int k = 0; k < np1; ++k, ++idxp) {
        bool lo = (k % 3 == 0);
        Q ar = lo ? (1.4Q + 2.4Q*qrand_seq(idxp, 11)) : (2.6Q + 2.6Q*qrand_seq(idxp, 11));
        Q ai = lo ? (0.05Q + 7.5Q*qrand_seq(idxp, 13)) : (0.15Q + 14.5Q*qrand_seq(idxp, 13));
        Q b = 0.02Q + (lo ? 1.8Q : 2.6Q)*qrand_seq(idxp, 17);
        Q g = 0.02Q + (lo ? 1.8Q : 2.6Q)*qrand_seq(idxp, 19);
        Bp.add(ar, ai, b, g);
    }
    Q Bmin = 2.2Q;
    for (int d = 0; d < dec; ++d) {
        Q B1 = Bmin * powq(10.0Q, Q(d)), B2 = Bmin * powq(10.0Q, Q(d+1));
        int cnt = std::max(14, np_cusp - d*6);
        for (int k = 0; k < cnt; ++k, ++idxp) {
            Q ar = 3.0Q + 1.8Q*qrand_seq(idxp, 11);
            Q ai = 0.2Q + 12.0Q*qrand_seq(idxp, 13);
            Q b = expq(logq(B1) + (logq(B2)-logq(B1))*qrand_seq(idxp, 17));
            Q g = 0.02Q + 1.8Q*qrand_seq(idxp, 19);
            Bp.add(ar, ai, b, g);
            Bp.add(ar, ai, g, b);
        }
    }
    int Np = Bp.N();
    printf("P^e basis Np = %d (decades=%d)\n", Np, dec);
    std::vector<Q> Sp, Hp;
    auto ts0 = std::chrono::steady_clock::now();
    assemble_SH_gen(Bp, sp, Sp, Hp, elem_SH_Pe);
    printf("  SH_Pe assembled in %.2fs\n", std::chrono::duration<double>(std::chrono::steady_clock::now()-ts0).count());

    // 3. Assemble ALL 6 spin-orbit RHS vectors in ONE fused loop!
    //   0: (r1 x nabla_e)/r1^3  -> -g2 * int(R Q / r1^2)
    //   1: (r2 x nabla_e)/r2^3  -> +b2 * int(R Q / r2^2)
    //   2: (r1 x nabla_R1)/r1^3 -> -a2 * int(r2 Q / r1^2)
    //   3: (r2 x nabla_R2)/r2^3 -> +a2 * int(r1 Q / r2^2)
    //   4: (R x nabla_R1)/R^3   -> +b2 * int(r2 Q / R^2)
    //   5: (R x nabla_R2)/R^3   -> +g2 * int(r1 Q / R^2)
    int P1 = (int)Bp.pairs.size(), P2 = (int)B0.pairs.size();
    std::vector<Q> cr2(P2, 0), ci2(P2, 0);
    for (int j = 0; j < B0.N(); ++j) { if (B0.is_im[j]) ci2[B0.pair_idx[j]] = c0[j]; else cr2[B0.pair_idx[j]] = c0[j]; }
    std::vector<std::vector<Q>> rhs(6, std::vector<Q>(Np, 0.0Q));
    std::vector<int> off1(P1); int pos1 = 0;
    for (int p = 0; p < P1; ++p) { off1[p] = pos1; pos1 += (Bp.pairs[p].ai != 0.0Q) ? 2 : 1; }

    #pragma omp parallel for schedule(dynamic, 4)
    for (int i = 0; i < P1; ++i) {
        const auto& p1 = Bp.pairs[i]; QC a1p(p1.ar, p1.ai), a1m(p1.ar, -p1.ai);
        bool im1 = (p1.ai != 0.0Q); int ri = off1[i];
        Q sr[6] = {0,0,0,0,0,0}, si[6] = {0,0,0,0,0,0};
        for (int j = 0; j < P2; ++j) {
            const auto& p2 = B0.pairs[j]; QC a2(p2.ar, p2.ai); bool im2 = (p2.ai != 0.0Q);
            auto eval6 = [&](const QC& A1, QC out[6]) {
                QC a = A1 + a2, b(p1.b + p2.b, 0), g(p1.g + p2.g, 0);
                out[0] = -p2.g * integral_R_Q_over_r1sq(a, b, g);
                out[1] =  p2.b * integral_R_Q_over_r1sq(a, g, b);
                out[2] = -a2   * integral_R_Q_over_r1sq(g, b, a);
                out[3] =  a2   * integral_R_Q_over_r1sq(b, g, a);
                out[4] =  p2.b * integral_R_Q_over_r1sq(g, a, b);
                out[5] =  p2.g * integral_R_Q_over_r1sq(b, a, g);
            };
            QC Mp[6], Mm[6];
            eval6(a1p, Mp);
            if (im1) eval6(a1m, Mm); else for (int m=0;m<6;++m) Mm[m]=Mp[m];
            for (int m = 0; m < 6; ++m) {
                sr[m] += 0.5Q*(Mm[m].re + Mp[m].re)*cr2[j];
                if (im2) sr[m] += 0.5Q*(Mp[m].im + Mm[m].im)*ci2[j];
                if (im1) {
                    si[m] += 0.5Q*(Mp[m].im - Mm[m].im)*cr2[j];
                    if (im2) si[m] += 0.5Q*(Mm[m].re - Mp[m].re)*ci2[j];
                }
            }
        }
        for (int m = 0; m < 6; ++m) {
            rhs[m][ri] = sr[m];
            if (im1) rhs[m][ri+1] = si[m];
        }
    }

    // Build physical spin-orbit RHS vectors (note p = -i nabla -> -i factor gives (-i)*(-i) = +1 in <A G' B>!):
    //   A_S_e  (nonrecoil) = 0.5*(Z1 r1xp_e/r1^3 + Z2 r2xp_e/r2^3)
    //   A_S_e  (full)      = A_S_e(nonrecoil) - (Z1/M1)(r1xP1/r1^3) - (Z2/M2)(r2xP2/r2^3)
    //   A_S_N1 (nonrecoil, per g1/M1) = 0.5*Z1*(r1xp_e/r1^3)
    //   A_S_N1 (full, per g1/M1)      = 0.5*Z1*(r1xp_e/r1^3) - (Z1(g1-1)/(2 g1 M1))*(r1xP1/r1^3 - Z2 RxP1/R^3) - (Z1 Z2/(2 M2))*(RxP2/R^3)
    //   A_S_N2 (nonrecoil, per g2/M2) = 0.5*Z2*(r2xp_e/r2^3)
    //   A_S_N2 (full, per g2/M2)      = 0.5*Z2*(r2xp_e/r2^3) - (Z2(g2-1)/(2 g2 M2))*(r2xP2/r2^3 + Z1 RxP2/R^3) + (Z1 Z2/(2 M1))*(RxP1/R^3)
    //   (CHECK SIGN for nucleus 2: R_2 - R_1 = +R, so E_{1->2} = +Z1 R/R^3 (opposite sign to E_{2->1} = -Z2 R/R^3!)
    //    and B_1(R_2) = Z1 (P1/M1) x (+R/R^3) = -(Z1/M1)(R x P1)/R^3 -> -mu_2.B_1 = +(Z1 Z2 g2/(2 M1 M2)) (R x P1)/R^3!)
    printf("  6 RHS assembled in %.2fs\n", std::chrono::duration<double>(std::chrono::steady_clock::now()-ts0).count());
    std::vector<Q> v_Se_nr(Np), v_Se_full(Np), v_N1_nr(Np), v_N1_full(Np), v_N2_nr(Np), v_N2_full(Np);
    for (int i = 0; i < Np; ++i) {
        v_Se_nr[i]   = 0.5Q*(sp.Z1*rhs[0][i] + sp.Z2*rhs[1][i]);
        v_Se_full[i] = v_Se_nr[i] - (sp.Z1/sp.M1)*rhs[2][i] - (sp.Z2/sp.M2)*rhs[3][i];
        v_N1_nr[i]   = 0.5Q*sp.Z1*rhs[0][i];
        v_N1_full[i] = v_N1_nr[i] - (sp.Z1*(sp.g1-1.0Q)/(2.0Q*sp.g1*sp.M1))*(rhs[2][i] - sp.Z2*rhs[4][i])
                     - (sp.Z1*sp.Z2/(2.0Q*sp.M2))*rhs[5][i];
        v_N2_nr[i]   = 0.5Q*sp.Z2*rhs[1][i];
        v_N2_full[i] = v_N2_nr[i] - (sp.Z2*(sp.g2-1.0Q)/(2.0Q*sp.g2*sp.M2))*(rhs[3][i] + sp.Z1*rhs[5][i])
                     + (sp.Z1*sp.Z2/(2.0Q*sp.M1))*rhs[4][i];
    }

    // Solve (H^{Pe} - E0 * S^{Pe}) (-x) = b via Cholesky!
    std::vector<Q> K((size_t)Np*Np);
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < Np; ++i)
        for (int j = 0; j <= i; ++j)
            K[(size_t)i*Np+j] = Hp[(size_t)i*Np+j] - E0 * Sp[(size_t)i*Np+j];

    std::vector<std::vector<Q>> sols = {v_Se_nr, v_Se_full};
    auto ts2 = std::chrono::steady_clock::now();
    solve_spd_cholesky(Np, K, sols);
    printf("  Cholesky done in %.2fs\n", std::chrono::duration<double>(std::chrono::steady_clock::now()-ts2).count());

    auto dot = [&](const std::vector<Q>& u, const std::vector<Q>& v) {
        Q s = 0; for (int i = 0; i < Np; ++i) s += u[i]*v[i]; return s;
    };
    Q ES0_nr   = 0.25Q * dot(v_Se_nr, sols[0]);
    Q ES0_full = 0.25Q * dot(v_Se_full, sols[1]);
    Q A_soso_1_nr   = (2.0Q/3.0Q) * dot(v_N1_nr, sols[0]);
    Q A_soso_1_full = (2.0Q/3.0Q) * dot(v_N1_full, sols[1]);
    Q A_soso_2_nr   = (2.0Q/3.0Q) * dot(v_N2_nr, sols[0]);
    Q A_soso_2_full = (2.0Q/3.0Q) * dot(v_N2_full, sols[1]);

    Q alpha = 1.0Q / 137.035999177Q, Rinf_c = 3.2898419602500e15Q;
    Q Hz1 = alpha*alpha*alpha*alpha * (sp.g1 / sp.M1) * (2.0Q * Rinf_c);
    Q Hz2 = alpha*alpha*alpha*alpha * (sp.g2 / sp.M2) * (2.0Q * Rinf_c);

    auto t1 = std::chrono::steady_clock::now();
    printf("Solved P^e (Np=%d) in %.2fs\n", Np, std::chrono::duration<double>(t1-t0).count());
    print_q("E_S^(0) nonrecoil", ES0_nr, 10);
    print_q("E_S^(0) FULL (Korobov -0.00858582)", ES0_full, 10);
    printf("  Nucleus 1 (Hz=%.4f):  so-so nonrec = %+.10f (%+9.4f Hz),  FULL = %+.10f (%+9.4f Hz),  recoil = %+8.4f Hz\n",
           (double)Hz1, (double)A_soso_1_nr, (double)(A_soso_1_nr*Hz1),
           (double)A_soso_1_full, (double)(A_soso_1_full*Hz1), (double)((A_soso_1_full - A_soso_1_nr)*Hz1));
    printf("  Nucleus 2 (Hz=%.4f):  so-so nonrec = %+.10f (%+9.4f Hz),  FULL = %+.10f (%+9.4f Hz),  recoil = %+8.4f Hz\n",
           (double)Hz2, (double)A_soso_2_nr, (double)(A_soso_2_nr*Hz2),
           (double)A_soso_2_full, (double)(A_soso_2_full*Hz2), (double)((A_soso_2_full - A_soso_2_nr)*Hz2));
}

int main(int argc, char** argv) {
    setvbuf(stdout, nullptr, _IONBF, 0);
    init_qtables();
    // Self-tests first!
    // Test 1: J_sq_R(a,b,c) == -d/da I_sq_diff(a,b,c) on BOTH branches!
    for (int br = 0; br < 2; ++br) {
        QC a = (br==0) ? QC(1.25Q, 0.05Q) : QC(4.5Q, 7.2Q);
        QC b(1.3Q, 0), c(1.2Q, 0);
        QC J = compute_R_sq_diff_r1_m2(a, b, c);
        Q h = 1e-9Q; QC rd1, sqp, rd2, sqm;
        compute_r1_m2_regular(a+QC(h,0), b, c, rd1, sqp);
        compute_r1_m2_regular(a-QC(h,0), b, c, rd2, sqm);
        QC fd = -(sqp - sqm)/(2.0Q*h);
        printf("Self-test J_sq_R branch %d: rel_err = %.3e\n", br, (double)(qabs(J-fd)/qabs(fd)));
    }
    // Test 2: P^e Hamiltonian IBP == direct Laplacian!
    {
        SystemParams sp; sp.init("test", 3670.48Q, 1836.15Q, 1, 1, 1.71Q, 5.58Q);
        QC a1(4.1Q, 3.2Q), a2(3.8Q, -5.1Q), S, H_ibp;
        elem_SH_Pe(a1, 1.2Q, 0.7Q, a2, 0.9Q, 1.4Q, sp, S, H_ibp);
        QC H_dir = elem_H_Pe_direct(a1, 1.2Q, 0.7Q, a2, 0.9Q, 1.4Q, sp);
        printf("Self-test P^e H_ibp == H_dir: rel_err = %.3e\n", (double)(qabs(H_ibp-H_dir)/qabs(H_dir)));
    }
    Q mp = 1836.152673426Q, md = 3670.482967655Q, gp = 5.5856946893Q, gd = 1.7140254606Q;
    int n1 = (argc>1)?atoi(argv[1]):180, n2 = (argc>2)?atoi(argv[2]):90, nc = (argc>3)?atoi(argv[3]):50;
    int np1 = (argc>4)?atoi(argv[4]):180, npc = (argc>5)?atoi(argv[5]):40, dec = (argc>6)?atoi(argv[6]):4;
    SystemParams hd0; hd0.init("HD+ (v=0,L=0) [1=d, 2=p]", md, mp, 1, 1, gd, gp);
    run_Pe(hd0, -0.5978979686Q, n1, n2, nc, np1, npc, dec);
    SystemParams hd1; hd1.init("HD+ (v=1,L=0) [1=d, 2=p]", md, mp, 1, 1, gd, gp);
    SystemParams h20; h20.init("H2+ (v=0,L=0) [1=p, 2=p]", mp, mp, 1, 1, gp, gp);
    run_Pe(h20, -0.5971390631Q, n1, n2, nc, np1, npc, dec);
    SystemParams h21; h21.init("H2+ (v=1,L=0) [1=p, 2=p]", mp, mp, 1, 1, gp, gp);
    return 0;
}
