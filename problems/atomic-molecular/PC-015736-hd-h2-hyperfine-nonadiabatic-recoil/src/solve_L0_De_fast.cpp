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
inline Q qrand_seq(int n, int prime) { Q v = Q(n)*Q(n+1)*0.5Q*sqrtq(Q(prime)); return v - floorq(v); }
struct SP {
    std::string name;
    Q M1, M2, Z1, Z2, g1, g2, mu1, mu2;
    void init(std::string nm, Q m1, Q m2, Q z1, Q z2, Q gg1, Q gg2) {
        name=nm; M1=m1; M2=m2; Z1=z1; Z2=z2; g1=gg1; g2=gg2;
        mu1=M1/(1+M1); mu2=M2/(1+M2);
    }
};
inline void print_q(const char* label, Q val, int prec = 12) {
    char buf[128]; quadmath_snprintf(buf, sizeof(buf), "%.*Qf", prec, val);
    printf("  %-38s = %s\n", label, buf);
}

// ============================================================================
// Exact integrals for D^e RHS:
//   I_st(a, b, c, pR, pr2, n_st, m_r1) = int R^{pR} r2^{pr2} (r2^2 - R^2)^{n_st} / r1^{m_r1} e^{-aR - br1 - cr2} dR dr1 dr2
// We only need THREE specific finite integrals (all regular at r1=0!):
//   (1) J_22_R(a,b,c) = int R * (r2^2 - R^2)^2 / r1^2 e^{-aR-br1-cr2}
//   (2) J_23_Rr2(a,b,c) = int R * r2 * (r2^2 - R^2)^2 / r1^3 e^{-aR-br1-cr2}  (only in p=1, r1hat!)
//   (3) J_34_R(a,b,c) = int R * (r2^2 - R^2)^3 / r1^4 e^{-aR-br1-cr2}  (only in p=1, r2hat and Rhat!)
// General exact evaluator for int (s^{ps} t^{pt}) / r1^{mr} e^{-z s - d t - b r1} ds dt dr1
// where s = R+r2 in [r1, inf), t = R-r2 in [-r1, r1], Jacobian dR dr2 = 1/2 ds dt!
// Notice:
//   R = (s+t)/2, r2 = (s-t)/2, (r2^2 - R^2) = -s*t, R*r2 = (s^2 - t^2)/4!
// So ALL THREE integrals reduce to ONE unified helper:
//   K_st(z, d, b, ps, pt, mr) = (1/2) int_0^inf (e^{-b r}/r^{mr}) I_{s,ps}(z, r) I_{t,pt}(d, r) dr
// where ps + pt >= mr (Wait: for I_{t,pt}, leading power at r=0 is r^{pt+1} if pt even, r^{pt+2} if pt odd!)
// Check regularity for our 3 integrals:
//   (1) J_22_R:   R*(s t)^2/r^2 = (1/2)(s^3 t^2 + s^2 t^3)/r^2 -> mr=2, pt=2 (O(r^3)/r^2=r^1) and pt=3 (O(r^5)/r^2=r^3)! REGULAR!
//   (2) J_23_Rr2: R*r2*(s t)^2/r^3 = (1/4)(s^4 t^2 - s^2 t^4)/r^3 -> mr=3, pt=2 (O(r^3)/r^3=r^0) and pt=4 (O(r^5)/r^3=r^2)! REGULAR!
//   (3) J_34_R:   -R*(s t)^3/r^4 = -(1/2)(s^4 t^3 + s^3 t^4)/r^4 -> mr=4, pt=3 (O(r^5)/r^4=r^1) and pt=4 (O(r^5)/r^4=r^1)! REGULAR!
//   (4) J_34_r2:  -r2*(s t)^3/r^4 = -(1/2)(s^4 t^3 - s^3 t^4)/r^4 -> SAME K_st calls!
// ============================================================================
inline QC K_st(const QC& z, const QC& d, const QC& b, int ps, int pt, int mr) {
    // (1/2) int_0^inf (e^{-b r} / r^{mr}) I_{s,ps}(z, r) I_{t,pt}(d, r) dr
    // where I_{s,p}(z, r) = int_r^inf s^p e^{-z s} ds = e^{-z r} sum_{j=0}^p (p!/j!) r^j / z^{p+1-j}
    //       I_{t,q}(d, r) = int_{-r}^r t^q e^{-d t} dt
    // Precompute factorials up to 6
    static const Q F[8] = {1, 1, 2, 6, 24, 120, 720, 5040};
    if (qnorm2(d) < 0.0625Q * qnorm2(z)) {
        // Taylor in d: I_{t,q}(d, r) = sum_{k>=0} ((-d)^m / m!) * 2 r^{q+m+1} / (q+m+1) where m has same parity as q!
        int m0 = (pt & 1); // 0 if pt even, 1 if pt odd
        QC L = z + b, iL = QC(1)/L, iz = QC(1)/z;
        QC iz_pow[8]; iz_pow[0] = QC(1,0); for (int j=1; j<=ps+1; ++j) iz_pow[j] = iz_pow[j-1]*iz;
        QC d2 = d*d;
        QC dm = (m0 == 0) ? QC(1,0) : (-d);
        Q fact_m = 1.0Q;
        // Power of r in term k (m = m0 + 2k) is n_base = pt + m + 1 - mr >= 0!
        int n0 = pt + m0 + 1 - mr;
        // M_base = n_base! / L^{n_base + 1}
        QC M = iL;
        for (int p = 1; p <= n0; ++p) M = M * (Q(p) * iL);
        QC sum(0, 0);
        for (int k = 0; k < 55; ++k) {
            int m = m0 + 2*k;
            if (k > 0) {
                fact_m *= Q(m - 1) * Q(m);
                int nb = pt + m + 1 - mr;
                M = M * (Q(nb - 1) * Q(nb) * iL * iL);
            }
            int nb = pt + m + 1 - mr;
            // sum_{j=0}^{ps} (ps!/j!) iz^{ps+1-j} * (nb+j)! / L^{nb+j+1}
            QC inner(0, 0), Mj = M;
            for (int j = 0; j <= ps; ++j) {
                if (j > 0) Mj = Mj * (Q(nb + j) * iL);
                inner += (F[ps] / F[j]) * iz_pow[ps + 1 - j] * Mj;
            }
            QC add = 0.5Q * dm * (2.0Q / (fact_m * Q(pt + m + 1))) * inner;
            sum += add;
            if (k > 4 && qnorm2(add) < 1e-70Q * qnorm2(sum)) break;
            dm = dm * d2;
        }
        return sum;
    } else {
        // Closed form!
        // I_{s,ps}(z, r) = e^{-z r} sum_{j=0}^{ps} p_s[j] r^j
        // I_{t,pt}(d, r) = e^{+d r} sum_{j=0}^{pt} q_p[j] r^j + e^{-d r} sum_{j=0}^{pt} q_m[j] r^j
        // Recall int t^q e^{-d t} dt = -e^{-d t} sum_{j=0}^q (q!/j!) t^j / d^{q+1-j}
        // At t = +r: q_m[j] = -(q!/j!) / d^{q+1-j}
        // At t = -r: q_p[j] = +(q!/j!) (-1)^j / d^{q+1-j}
        QC iz = QC(1)/z, id = QC(1)/d;
        QC izp[8], idp[8]; izp[0] = QC(1,0); idp[0] = QC(1,0);
        for (int j=1; j<=7; ++j) { izp[j]=izp[j-1]*iz; idp[j]=idp[j-1]*id; }
        QC ps_c[6], qp_c[6], qm_c[6];
        for (int j=0; j<=ps; ++j) ps_c[j] = (F[ps]/F[j]) * izp[ps+1-j];
        for (int j=0; j<=pt; ++j) {
            QC base = (F[pt]/F[j]) * idp[pt+1-j];
            qm_c[j] = -base;
            qp_c[j] = ((j & 1) ? -base : base);
        }
        // Product divided by r^{mr}: powers r^{n} for n = -mr .. ps+pt-mr
        // Finite part of int_0^inf r^n e^{-L r} dr (all singular eps terms cancel between L1=z+b-d and L2=z+b+d!):
        //   n >= 0:  n! / L^{n+1}
        //   n = -1:  -ln(L)
        //   n = -2:  +L*(ln(L) - 1)
        //   n = -3:  -(1/2)*L^2*(ln(L) - 3/2)
        //   n = -4:  +(1/6)*L^3*(ln(L) - 11/6)
        auto eval_poly = [&](const QC& L, const QC* q_c) -> QC {
            QC c[12]; for (int i=0; i<12; ++i) c[i] = QC(0,0);
            for (int i=0; i<=ps; ++i) for (int j=0; j<=pt; ++j) c[i+j] += ps_c[i] * q_c[j];
            QC lnL = qlog(L), iL = QC(1)/L, res(0,0);
            for (int idx = 0; idx <= ps+pt; ++idx) {
                int n = idx - mr;
                if (n >= 0) {
                    QC pw = iL; for (int k=0; k<n; ++k) pw = pw * iL;
                    res += c[idx] * F[n] * pw;
                } else if (n == -1) {
                    res += c[idx] * (-lnL);
                } else if (n == -2) {
                    res += c[idx] * (L * (lnL - 1.0Q));
                } else if (n == -3) {
                    res += c[idx] * (-0.5Q * L * L * (lnL - 1.5Q));
                } else if (n == -4) {
                    res += c[idx] * ((1.0Q/6.0Q) * L * L * L * (lnL - 11.0Q/6.0Q));
                }
            }
            return res;
        };
        QC L1 = z + b - d, L2 = z + b + d;
        return 0.5Q * (eval_poly(L1, qp_c) + eval_poly(L2, qm_c));
    }
}

// ============================================================================
// L=0 initial state S, H
// ============================================================================
inline void elem_SH0(const QC& a1, Q b1, Q g1, const QC& a2, Q b2, Q g2, const SP& sp, QC& S, QC& H) {
    QC a=a1+a2, b(b1+b2,0), c(g1+g2,0); Perim P; P.init(a,b,c,3); QC G=P.G(1,1,1); S=G;
    QC Te=(b1*b2+g1*g2)*G+0.5Q*(b1*g2+g1*b2)*(P.G(1,2,0)+P.G(1,0,2)-P.G(3,0,0));
    QC T1=(QC(b1*b2)+a1*a2)*G+0.5Q*(b1*a2+a1*b2)*(P.G(0,2,1)+P.G(2,0,1)-P.G(0,0,3));
    QC T2=(QC(g1*g2)+a1*a2)*G+0.5Q*(g1*a2+a1*g2)*(P.G(2,1,0)+P.G(0,1,2)-P.G(0,3,0));
    H=0.5Q*Te+(0.5Q/sp.M1)*T1+(0.5Q/sp.M2)*T2-sp.Z1*P.G(1,0,1)-sp.Z2*P.G(1,1,0)+(sp.Z1*sp.Z2)*P.G(0,1,1);
}

// ============================================================================
// D^e (L'=2, Pi=+1) 3-channel S and H via EXACT direct Laplacian!
// Helper: int G_{p,q} * R^l r1^m r2^n e^{-a R - b r1 - c r2}
// ============================================================================
inline QC Gpq_int(const Perim& P, int p, int q, int l, int m, int n) {
    if (p > q) std::swap(p, q);
    if (p == 0 && q == 0) return 6.0Q * P.G(l, m+4, n);
    if (p == 1 && q == 1) return 6.0Q * P.G(l, m, n+4);
    if (p == 0 && q == 2) return 3.0Q * (P.G(l, m+4, n) + P.G(l, m+2, n+2) - P.G(l+2, m+2, n));
    if (p == 1 && q == 2) return 3.0Q * (P.G(l, m+2, n+2) + P.G(l, m, n+4) - P.G(l+2, m, n+2));
    // x^2 = (1/4)*(r1^4 + r2^4 + R^4 + 2 r1^2 r2^2 - 2 r1^2 R^2 - 2 r2^2 R^2)
    QC x2 = 0.25Q * (P.G(l, m+4, n) + P.G(l, m, n+4) + P.G(l+4, m, n)
                   + 2.0Q*P.G(l, m+2, n+2) - 2.0Q*P.G(l+2, m+2, n) - 2.0Q*P.G(l+2, m, n+2));
    if (p == 0 && q == 1) return 9.0Q * x2 - 3.0Q * P.G(l, m+2, n+2);
    // p == 2, q == 2:
    return 4.5Q * P.G(l, m+2, n+2) + 1.5Q * x2;
}

inline void elem_SH_De(int p, const QC& a1, Q b1, Q g1, int q, const QC& a2, Q b2, Q g2,
                       const SP& sp, QC& S_val, QC& H_val) {
    QC a = a1 + a2, b(b1 + b2, 0), c(g1 + g2, 0);
    Perim P; P.init(a, b, c, 7);
    auto G = [&](int qq, int l, int m, int n) { return Gpq_int(P, p, qq, l, m, n); };
    QC S = G(q, 1, 1, 1);
    S_val = S;
    // Scalar Laplacian terms: -0.5 * (lap_e phi2) - 0.5/M1 * (lap_1 phi2) - 0.5/M2 * (lap_2 phi2)
    QC lap_e = (b2*b2 + g2*g2)*S - 2.0Q*b2*G(q,1,0,1) - 2.0Q*g2*G(q,1,1,0)
             + b2*g2*(G(q,1,2,0) + G(q,1,0,2) - G(q,3,0,0));
    QC lap_1 = (QC(b2*b2) + a2*a2)*S - 2.0Q*b2*G(q,1,0,1) - 2.0Q*a2*G(q,0,1,1)
             + b2*a2*(G(q,0,2,1) + G(q,2,0,1) - G(q,0,0,3));
    QC lap_2 = (QC(g2*g2) + a2*a2)*S - 2.0Q*g2*G(q,1,1,0) - 2.0Q*a2*G(q,0,1,1)
             + g2*a2*(G(q,2,1,0) + G(q,0,1,2) - G(q,0,3,0));
    // Cross-derivative terms: +2 (grad T^(q)) . (grad phi2)
    QC ce(0,0), c1(0,0), c2(0,0);
    if (q == 0) {
        ce = -4.0Q*b2*G(0,1,0,1) - 4.0Q*g2*G(2,1,1,0);
        c1 = -4.0Q*b2*G(0,1,0,1) - 4.0Q*a2*(G(0,0,1,1) - G(2,0,1,1));
    } else if (q == 1) {
        ce = -4.0Q*g2*G(1,1,1,0) - 4.0Q*b2*G(2,1,0,1);
        c2 = -4.0Q*g2*G(1,1,1,0) - 4.0Q*a2*(G(1,0,1,1) - G(2,0,1,1));
    } else { // q == 2
        ce = -2.0Q*b2*(G(2,1,0,1) + G(0,1,0,1)) - 2.0Q*g2*(G(2,1,1,0) + G(1,1,1,0));
        c1 = -2.0Q*b2*G(2,1,0,1) - 2.0Q*a2*(G(2,0,1,1) - G(1,0,1,1));
        c2 = -2.0Q*g2*G(2,1,1,0) - 2.0Q*a2*(G(2,0,1,1) - G(0,0,1,1));
    }
    QC V = -sp.Z1*G(q,1,0,1) - sp.Z2*G(q,1,1,0) + (sp.Z1*sp.Z2)*G(q,0,1,1);
    H_val = -0.5Q*(lap_e + ce) - (0.5Q/sp.M1)*(lap_1 + c1) - (0.5Q/sp.M2)*(lap_2 + c2) + V;
}

// ============================================================================
// Exact D'_{1,ab} RHS: <T^(p) e1 | D'_{1,ab} | e2> for p = 0, 1, 2!
//   D'_{1,ab} e2 = (mu1/3) * [ -(b2/mu1) v_r1 - g2 v_r2 - (a2/M1) v_R ]
// ============================================================================
inline QC elem_rhs_D1p(int p, const QC& a1, Q b1, Q g1, const QC& a2, Q b2, Q g2, const SP& sp) {
    QC a = a1 + a2, b(b1 + b2, 0), c(g1 + g2, 0);
    Perim P; P.init(a, b, c, 3);
    if (p == 0) {
        QC t_r1 = -6.0Q * P.G(1, 1, 1);
        QC t_r2 = -3.0Q * (P.G(1, 2, 0) + P.G(1, 0, 2) - P.G(3, 0, 0));
        QC t_R  =  3.0Q * (P.G(0, 0, 3) - P.G(2, 0, 1) - P.G(0, 2, 1));
        return (sp.mu1 / 3.0Q) * (-(b2/sp.mu1)*t_r1 - g2*t_r2 - (a2/sp.M1)*t_R);
    }
    QC z = 0.5Q*(a + c), d = 0.5Q*(a - c);
    GammaM1 M1; M1.init_r1(a, b, c, 4);
    if (p == 2) {
        // t_r1 = -3*(P.G(1,1,1) + M1.get(1,3) - M1.get(3,1))
        // Wait: R r1 r2 * (-6 x / r1^2) = -3 R r2 (r1^2 + r2^2 - R^2) / r1 = -3*(P.G(1,1,1) + M1.get(1,3) - M1.get(3,1))!
        QC t_r1 = -3.0Q * (P.G(1, 1, 1) + M1.get(1, 3) - M1.get(3, 1));
        // t_r2: int R r1 r2 * (9 r1^2 r2^2 - 15 x^2) / (r1^3 r2)
        //   = 9 P.G(1, 0, 2) - (15/4)*[ P.G(1, 2, 0) + 2*(P.G(1,0,2) - P.G(3,0,0)) + J_22_R ]
        QC k322 = K_st(z, d, b, 3, 2, 2), k232 = K_st(z, d, b, 2, 3, 2);
        QC J22_R = 0.5Q * (k322 + k232), J22_r2 = 0.5Q * (k322 - k232);
        QC t_r2 = 9.0Q*P.G(1,0,2) - 3.75Q*(P.G(1,2,0) + 2.0Q*P.G(1,0,2) - 2.0Q*P.G(3,0,0) + J22_R);
        QC t_R = 3.75Q*(P.G(0,2,1) + 2.0Q*P.G(0,0,3) - 2.0Q*P.G(2,0,1) + J22_r2)
               - 9.0Q*P.G(0,0,3) - 3.0Q*(P.G(0,2,1) + P.G(0,0,3) - P.G(2,0,1));
        return (sp.mu1 / 3.0Q) * (-(b2/sp.mu1)*t_r1 - g2*t_r2 - (a2/sp.M1)*t_R);
    } else { // p == 1
        // t_r1: int R r1 r2 * (3 r1^2 r2^2 - 9 x^2) / r1^4
        //   = 3 M1.get(1,3) - (9/4)*[ P.G(1,1,1) + 2*(M1.get(1,3) - M1.get(3,1)) + J_23_Rr2 ]
        //   where J_23_Rr2 = int R r2 (r2^2 - R^2)^2 / r1^3 = 0.25*(K_st(z,d,b,4,2,3) - K_st(z,d,b,2,4,3))!
        QC J23_Rr2 = 0.25Q * (K_st(z, d, b, 4, 2, 3) - K_st(z, d, b, 2, 4, 3));
        QC t_r1 = 3.0Q*M1.get(1,3) - 2.25Q*(P.G(1,1,1) + 2.0Q*M1.get(1,3) - 2.0Q*M1.get(3,1) + J23_Rr2);
        // t_r2: int R r1 r2 * [ 12 r2^2 x / (r1^3 r2) - 3 x (9 x^2 - 3 r1^2 r2^2) / (r1^5 r2) ]
        //     = int R * [ 21 r2^2 x / r1^2 - 27 x^3 / r1^4 ]
        //   21 R r2^2 x / r1^2 = (21/2)*[ P.G(1,0,2) + M1.get(1,4)? WAIT: r1^0 * r2^4 / r1^2? NO!! ]
        //   Wait: x = (r1^2 + D)/2 where D = r2^2 - R^2!
        //   21 r2^2 x / r1^2 - 27 x^3 / r1^4
        //   = (21/2) r2^2 + (21/2) r2^2 D / r1^2 - (27/8)*[ r1^2 + 3 D + 3 D^2/r1^2 + D^3/r1^4 ]!
        //   Wait: CHECK THE 1/r1^2 TERM: (21/2) r2^2 D / r1^2!!
        //   At r1->0, D = -s t = O(r1) -> r2^2 D / r1^2 = O(1/r1), times R dR dr2 -> INTEGRATES TO ZERO OVER t in [-r1, r1]!
        //   Compute R * r2^2 * D / r1^2 = -R * r2^2 * (s t) / r1^2 = -(1/8)*(s+t)*(s-t)^2*(s t)/r1^2!
        //   Expand (s+t)(s-t)^2 (s t) = (s^2 - t^2)(s - t)(s t) = (s^3 - s^2 t - s t^2 + t^3)(s t)
        //                             = s^4 t - s^3 t^2 - s^2 t^3 + s t^4!!
        //   WAIT: s^4 t / r1^2 -> pt=1 (odd!), so I_{t,1}(r) = O(r^3) -> O(r^3)/r^2 = O(r^1)! COMPLETELY REGULAR!!
        QC k412 = K_st(z,d,b,4,1,2), k322 = K_st(z,d,b,3,2,2), k232 = K_st(z,d,b,2,3,2), k142 = K_st(z,d,b,1,4,2);
        QC k434 = K_st(z,d,b,4,3,4), k344 = K_st(z,d,b,3,4,4);
        QC R_r2sq_D_m2 = -0.125Q * (k412 - k322 - k232 + k142);
        QC J22_R = 0.5Q * (k322 + k232), J34_R = -0.5Q * (k434 + k344);
        QC t_r2 = 10.5Q*P.G(1,0,2) + 10.5Q*R_r2sq_D_m2
                - (27.0Q/8.0Q)*(P.G(1,2,0) + 3.0Q*(P.G(1,0,2) - P.G(3,0,0)) + 3.0Q*J22_R + J34_R);
        // t_R: int R r1 r2 * (1/R) * [ -12 r2^2 x / r1^3 + (3x - r1^2)(9 x^2 - 3 r1^2 r2^2) / r1^5 ]
        //    = int r2 * [ 27 x^3/r1^4 - 9 x^2/r1^2 - 21 r2^2 x/r1^2 + 3 r2^2 ]
        //   Substitute x = (r1^2 + D)/2:
        //   27 x^3/r1^4 = (27/8)*(r1^2 + 3 D + 3 D^2/r1^2 + D^3/r1^4)
        //   -9 x^2/r1^2 = -(9/4)*(r1^2 + 2 D + D^2/r1^2)
        //   -21 r2^2 x/r1^2 = -(21/2)*r2^2 - (21/2)*r2^2 D/r1^2
        //   +3 r2^2
        //   Combine:
        //     r2*r1^2:     (27/8 - 9/4) = +9/8 -> P.G(0,2,1)
        //     r2*D:        (81/8 - 18/4) = +45/8 -> P.G(0,0,3) - P.G(2,0,1)
        //     r2*r2^2:     (-21/2 + 3) = -15/2 -> P.G(0,0,3)
        //     r2*D^2/r1^2: (81/8 - 9/4) = +63/8 -> J22_r2
        //     r2*D^3/r1^4: +27/8 -> J34_r2 = -0.5*(K_st(4,3,4) - K_st(3,4,4))
        //     r2^3*D/r1^2: -21/2 -> r2_r2sq_D_m2 = -r2^3*(s t)/r1^2 = -(1/8)*(s-t)^3*(s t)/r1^2
        //                  = -(1/8)*(s^4 t - 3 s^3 t^2 + 3 s^2 t^3 - s t^4)/r1^2!
        QC r2_r2sq_D_m2 = -0.125Q * (k412 - 3.0Q*k322 + 3.0Q*k232 - k142);
        QC J22_r2 = 0.5Q * (k322 - k232), J34_r2 = -0.5Q * (k434 - k344);
        QC t_R = 1.125Q*P.G(0,2,1) + (45.0Q/8.0Q)*(P.G(0,0,3) - P.G(2,0,1)) - 7.5Q*P.G(0,0,3)
               + (63.0Q/8.0Q)*J22_r2 + (27.0Q/8.0Q)*J34_r2 - 10.5Q*r2_r2sq_D_m2;
        return (sp.mu1 / 3.0Q) * (-(b2/sp.mu1)*t_r1 - g2*t_r2 - (a2/sp.M1)*t_R);
    }
}

bool solve_spd_chol(int n, std::vector<Q>& K, std::vector<std::vector<Q>>& B) {
    bool ok = true; Q id = 0; std::vector<Q> col(n);
    #pragma omp parallel
    {
        for (int k = 0; k < n; ++k) {
            #pragma omp single
            {
                Q d = K[(size_t)k*n+k];
                if (d <= 0) { ok = false; }
                else { Q sq = sqrtq(d); K[(size_t)k*n+k] = sq; id = 1.0Q/sq; }
            }
            if (!ok) break;
            Q ii = id;
            #pragma omp for schedule(static)
            for (int i = k+1; i < n; ++i) { Q v = K[(size_t)i*n+k]*ii; K[(size_t)i*n+k] = v; col[i] = v; }
            #pragma omp for schedule(dynamic, 12)
            for (int i = k+1; i < n; ++i) { Q lk = col[i]; Q* ri = &K[(size_t)i*n]; for (int j = k+1; j <= i; ++j) ri[j] -= lk*col[j]; }
        }
    }
    if (!ok) return false;
    #pragma omp parallel for schedule(static)
    for (int r = 0; r < (int)B.size(); ++r) {
        auto& x = B[r];
        for (int i = 0; i < n; ++i) { Q s=x[i]; const Q* ri=&K[(size_t)i*n]; for (int j=0; j<i; ++j) s-=ri[j]*x[j]; x[i]=s/ri[i]; }
        for (int i = n-1; i >= 0; --i) { Q s=x[i]; for (int j=i+1; j<n; ++j) s-=K[(size_t)j*n+i]*x[j]; x[i]=s/K[(size_t)i*n+i]; }
        for (int i = 0; i < n; ++i) x[i] = -x[i];
    }
    return true;
}

Q solve_eig(int N, const std::vector<Q>& S, const std::vector<Q>& H, Q sig, std::vector<Q>& c) {
    std::vector<Q> A((size_t)N*N); for (size_t k=0; k<(size_t)N*N; ++k) A[k] = H[k] - sig*S[k];
    std::vector<int> piv(N); for (int i=0; i<N; ++i) piv[i]=i; Q ia=0;
    #pragma omp parallel
    {
        for (int k=0; k<N; ++k) {
            #pragma omp single
            { int p=k; Q mv=fabsq(A[(size_t)k*N+k]); for(int i=k+1;i<N;++i){Q v=fabsq(A[(size_t)i*N+k]); if(v>mv){mv=v;p=i;}} if(p!=k){std::swap(piv[k],piv[p]); for(int j=0;j<N;++j) std::swap(A[(size_t)k*N+j],A[(size_t)p*N+j]);} ia=1/A[(size_t)k*N+k]; }
            Q ii=ia; Q* rk=&A[(size_t)k*N];
            #pragma omp for schedule(static)
            for (int i=k+1; i<N; ++i) { Q* ri=&A[(size_t)i*N]; Q m=ri[k]*ii; ri[k]=m; for(int j=k+1;j<N;++j) ri[j]-=m*rk[j]; }
        }
    }
    c.assign(N, 0); for (int i=0; i<N; ++i) c[i] = sinq(Q(i+1)*1.23456Q);
    Q E = sig; std::vector<Q> Sc(N), x(N);
    for (int it=0; it<20; ++it) {
        for (int i=0; i<N; ++i) { Q s=0; for(int j=0;j<N;++j) s+=S[(size_t)i*N+j]*c[j]; Sc[i]=s; }
        for (int i=0; i<N; ++i) x[i] = Sc[piv[i]];
        for (int i=0; i<N; ++i) { Q s=x[i]; for(int j=0;j<i;++j) s-=A[(size_t)i*N+j]*x[j]; x[i]=s; }
        for (int i=N-1; i>=0; --i) { Q s=x[i]; for(int j=i+1;j<N;++j) s-=A[(size_t)i*N+j]*x[j]; x[i]=s/A[(size_t)i*N+i]; }
        Q n2=0, ry=0; for (int i=0; i<N; ++i) { Q sS=0, sH=0; for(int j=0;j<N;++j){sS+=S[(size_t)i*N+j]*x[j]; sH+=H[(size_t)i*N+j]*x[j];} n2+=x[i]*sS; ry+=x[i]*sH; }
        Q inv = 1/sqrtq(n2); for (int i=0; i<N; ++i) c[i] = x[i]*inv;
        Q En = ry/n2; if (it>2 && fabsq(En-E)<1e-30Q) { E=En; break; } E=En;
    }
    return E;
}


// Fast exact (ch1=3, ch2=3) where T^(3)_{ab} = T^(R)_{ab} = 3 R_a R_b - R^2 delta_{ab} = T^(0) + T^(1) - 2*T^(2)!
// Notice: T^(R) depends ONLY on R = r1 - r2 (independent of r_e!), so:
//   nabla_e T^(R) = 0, nabla_1 T^(R) = -nabla_R T^(R), nabla_2 T^(R) = +nabla_R T^(R).
//   And T^(R)_{ab} T^(R)_{ab} = 6 R^4,
//   (nabla_R T^(R)_{ab}) . (nabla_R T^(R)_{ab}) = 6 * (4 + 6) R^2 = 60 R^2!
//   (Wait: check! T^(R)_{ab} = R^2 * (3 n_a n_b - delta_ab) = R^2 * Y_ab(n).
//    |nabla_R (R^2 Y)|^2 = |2 R n_hat Y|^2 + R^4 |nabla_ang Y|^2 / R^2 = (4 + L(L+1)) R^2 |Y|^2 = (4+6)*6 R^2 = 60 R^2!)
//   Cross: (nabla_R T^(R)_{ab}) . (T^(R)_{ab} nabla_R phi) = (1/2) nabla_R(6 R^4) . nabla_R phi = 12 R^3 (R_hat . nabla_R phi)!
//   Wait: check nabla_1(T^(R) phi1) . nabla_1(T^(R) phi2) with R = r1 - r2:
//     nabla_1 R = -R_hat, nabla_1 r1 = -r1_hat, nabla_1 r2 = 0 ->
//     nabla_1 phi = (+a R_hat + b r1_hat) phi,  nabla_1 T^(R) = -nabla_R T^(R)!
//     So: nabla_1(T^(R) phi1) . nabla_1(T^(R) phi2)
//       = 60 R^2 phi1 phi2 - 12 R^3 [ (R_hat . nabla_1 phi1) phi2 + (R_hat . nabla_1 phi2) phi1 ] + 6 R^4 (nabla_1 phi1 . nabla_1 phi2)!
//   And nabla_2(T^(R) phi1) . nabla_2(T^(R) phi2) with nabla_2 R = +R_hat, nabla_2 r2 = -r2_hat:
//     nabla_2 phi = (-a R_hat + g r2_hat) phi,  nabla_2 T^(R) = +nabla_R T^(R)!
//     So: nabla_2(T^(R) phi1) . nabla_2(T^(R) phi2)
//       = 60 R^2 phi1 phi2 + 12 R^3 [ (R_hat . nabla_2 phi1) phi2 + (R_hat . nabla_2 phi2) phi1 ] + 6 R^4 (nabla_2 phi1 . nabla_2 phi2)!
static void elem_SH_De_RR(const QC& a1, Q b1, Q g1, const QC& a2, Q b2, Q g2, const SP& sp, QC& S_out, QC& H_out) {
    QC a = a1 + a2; Q b = b1 + b2, g = g1 + g2;
    Perim P; P.init(a, QC(b,0), QC(g,0), 8);
    S_out = 6.0Q * P.G(5, 1, 1);
    // R_hat . r1_hat = (R^2 + r1^2 - r2^2)/(2 R r1)
    // R_hat . r2_hat = (r1^2 - R^2 - r2^2)/(2 R r2)  [since R = r1 - r2 => r2 = r1 - R => r1^2 = R^2 + r2^2 + 2 R.r2]
    // r1_hat . r2_hat = (r1^2 + r2^2 - R^2)/(2 r1 r2)
    auto int_R3_Rhat_r1hat = [&]() -> QC { return 0.5Q*(P.G(5,0,1) + P.G(3,2,1) - P.G(3,0,3)); };
    auto int_R3_Rhat_r2hat = [&]() -> QC { return 0.5Q*(P.G(3,3,0) - P.G(5,1,0) - P.G(3,1,2)); };
    // Electron kinetic: 6 R^4 (b1 b2 + g1 g2 + (b1 g2 + g1 b2) r1_hat.r2_hat)
    QC Te = 6.0Q * ((b1*b2 + g1*g2)*P.G(5,1,1) + 0.5Q*(b1*g2 + g1*b2)*(P.G(5,2,0) + P.G(5,0,2) - P.G(7,0,0)));
    // Nucleus 1 kinetic:
    //   R_hat . nabla_1 phi1 = a1 + b1 (R_hat.r1_hat)
    //   nabla_1 phi1 . nabla_1 phi2 = a1 a2 + b1 b2 + (a1 b2 + b1 a2)(R_hat.r1_hat)
    QC R4_Rhat_r1 = 0.5Q*(P.G(6,0,1) + P.G(4,2,1) - P.G(4,0,3));
    QC T1 = 60.0Q*P.G(3,1,1) - 12.0Q*( (a1+a2)*P.G(4,1,1) + (b1+b2)*int_R3_Rhat_r1hat() )
            + 6.0Q*( (a1*a2 + b1*b2)*P.G(5,1,1) + (a1*b2 + b1*a2)*R4_Rhat_r1 );
    // Nucleus 2 kinetic:
    //   R_hat . nabla_2 phi1 = -a1 + g1 (R_hat.r2_hat)
    //   nabla_2 phi1 . nabla_2 phi2 = a1 a2 + g1 g2 - (a1 g2 + g1 a2)(R_hat.r2_hat)
    QC R4_Rhat_r2 = 0.5Q*(P.G(4,3,0) - P.G(6,1,0) - P.G(4,1,2));
    QC T2 = 60.0Q*P.G(3,1,1) + 12.0Q*( -(a1+a2)*P.G(4,1,1) + (g1+g2)*int_R3_Rhat_r2hat() )
            + 6.0Q*( (a1*a2 + g1*g2)*P.G(5,1,1) - (a1*g2 + g1*a2)*R4_Rhat_r2 );
    QC V = 6.0Q * (sp.Z1*sp.Z2*P.G(4,1,1) - sp.Z1*P.G(5,0,1) - sp.Z2*P.G(5,1,0));
    H_out = 0.5Q*Te + (0.5Q/sp.M1)*T1 + (0.5Q/sp.M2)*T2 + V;
}

static void elem_SH_De_ext(int p, const QC& a1, Q b1, Q g1, int q, const QC& a2, Q b2, Q g2, const SP& sp, QC& S_out, QC& H_out) {
    if (p == 3 && q == 3) { elem_SH_De_RR(a1, b1, g1, a2, b2, g2, sp, S_out, H_out); return; }
    static const Q w[3] = {1.0Q, 1.0Q, -2.0Q};
    if (p < 3 && q < 3) { elem_SH_De(p, a1, b1, g1, q, a2, b2, g2, sp, S_out, H_out); return; }
    S_out = QC(0,0); H_out = QC(0,0);
    if (p == 3 && q < 3) {
        for (int k=0; k<3; ++k) { QC s, h; elem_SH_De(k, a1, b1, g1, q, a2, b2, g2, sp, s, h); S_out += w[k]*s; H_out += w[k]*h; }
        return;
    }
    if (p < 3 && q == 3) {
        for (int k=0; k<3; ++k) { QC s, h; elem_SH_De(p, a1, b1, g1, k, a2, b2, g2, sp, s, h); S_out += w[k]*s; H_out += w[k]*h; }
        return;
    }
}

static QC elem_rhs_D1p_ext(int p, const QC& a1, Q b1, Q g1, const QC& a2, Q b2, Q g2, const SP& sp) {
    if (p < 3) return elem_rhs_D1p(p, a1, b1, g1, a2, b2, g2, sp);
    return elem_rhs_D1p(0, a1, b1, g1, a2, b2, g2, sp)
         + elem_rhs_D1p(1, a1, b1, g1, a2, b2, g2, sp)
         - 2.0Q*elem_rhs_D1p(2, a1, b1, g1, a2, b2, g2, sp);
}


static void solve_lu_indef_De(int n, const std::vector<Q>& K_low, std::vector<std::vector<Q>>& rhs) {
    std::vector<Q> A((size_t)n*n);
    for(int i=0;i<n;++i) for(int j=0;j<=i;++j){ A[(size_t)i*n+j]=K_low[(size_t)i*n+j]; A[(size_t)j*n+i]=K_low[(size_t)i*n+j]; }
    std::vector<int> piv(n); for(int i=0;i<n;++i) piv[i]=i;
    for(int k=0;k<n;++k) {
        int mx=k; Q mv=fabsq(A[(size_t)k*n+k]);
        for(int i=k+1;i<n;++i){ Q v=fabsq(A[(size_t)i*n+k]); if(v>mv){mv=v;mx=i;} }
        if(mx!=k){ std::swap(piv[k],piv[mx]); for(int j=0;j<n;++j) std::swap(A[(size_t)k*n+j],A[(size_t)mx*n+j]); }
        Q akk = A[(size_t)k*n+k];
        #pragma omp parallel for schedule(static) if(n-k>64)
        for(int i=k+1;i<n;++i) {
            Q f=A[(size_t)i*n+k]/akk; A[(size_t)i*n+k]=f;
            Q* ri=&A[(size_t)i*n]; const Q* rk=&A[(size_t)k*n];
            for(int j=k+1;j<n;++j) ri[j] -= f*rk[j];
        }
    }
    for (auto& b : rhs) {
        std::vector<Q> x(n); for(int i=0;i<n;++i) x[i]=b[piv[i]];
        for(int i=0;i<n;++i){ Q s=x[i]; const Q* ri=&A[(size_t)i*n]; for(int j=0;j<i;++j) s-=ri[j]*x[j]; x[i]=s; }
        for(int i=n-1;i>=0;--i){ Q s=x[i]; const Q* ri=&A[(size_t)i*n]; for(int j=i+1;j<n;++j) s-=ri[j]*x[j]; x[i]=s/ri[i]; }
        for(int i=0;i<n;++i) b[i] = -x[i];
    }
}

void run_De(const SP& sp, Q E_guess, Q E_L2_guess, int n1, int n2, int nc, int nR, int nE, int ndc, int dec) {
    auto t0 = std::chrono::steady_clock::now();
    printf("\n======================================================================\n");
    printf("D^e (L'=2, Pi=+1) 3-CHANNEL TENSORxTENSOR SOLVER: %s\n", sp.name.c_str());
    // 1. Initial L=0 state
    FlatBasis B0; int idx = 1;
    for (int k=0; k<n1; ++k, ++idx) B0.add(2.5Q+2.5Q*qrand_seq(idx,2), 0.15Q+14.0Q*qrand_seq(idx,3), 1.9Q*qrand_seq(idx,5), 1.9Q*qrand_seq(idx,7));
    for (int k=0; k<n2; ++k, ++idx) B0.add(1.4Q+2.2Q*qrand_seq(idx,2), 0.05Q+7.5Q*qrand_seq(idx,3), 1.65Q*qrand_seq(idx,5), 1.65Q*qrand_seq(idx,7));
    for (int k=0; k<nc/2; ++k, ++idx) {
        Q ar=3.0Q+1.8Q*qrand_seq(idx,2), ai=0.2Q+11.5Q*qrand_seq(idx,3);
        Q b=expq(logq(1.9Q)+(logq(35.0Q)-logq(1.9Q))*qrand_seq(idx,5)), g=1.75Q*qrand_seq(idx,7);
        B0.add(ar,ai,b,g); B0.add(ar,ai,g,b);
    }
    int N0 = B0.N(), P0 = (int)B0.pairs.size();
    std::vector<Q> S0((size_t)N0*N0, 0), H0((size_t)N0*N0, 0), c0;
    std::vector<int> o0(P0); int pos=0; for(int p=0;p<P0;++p){o0[p]=pos; pos+=(B0.pairs[p].ai!=0)?2:1;}
    #pragma omp parallel for schedule(dynamic,4)
    for (int i=0; i<P0; ++i) {
        const auto& p1=B0.pairs[i]; QC a1p(p1.ar,p1.ai), a1m(p1.ar,-p1.ai); bool im1=(p1.ai!=0); int ri=o0[i];
        for (int j=i; j<P0; ++j) {
            const auto& p2=B0.pairs[j]; QC a2(p2.ar,p2.ai); bool im2=(p2.ai!=0); int rj=o0[j];
            QC Sp,Hp,Sm,Hm; elem_SH0(a1p,p1.b,p1.g,a2,p2.b,p2.g,sp,Sp,Hp);
            if(im1) elem_SH0(a1m,p1.b,p1.g,a2,p2.b,p2.g,sp,Sm,Hm); else{Sm=Sp;Hm=Hp;}
            auto ss=[&](std::vector<Q>& M,int r,int c,Q v){M[(size_t)r*N0+c]=v;M[(size_t)c*N0+r]=v;};
            ss(S0,ri,rj,0.5Q*(Sm.re+Sp.re)); ss(H0,ri,rj,0.5Q*(Hm.re+Hp.re));
            if(im2){ss(S0,ri,rj+1,0.5Q*(Sp.im+Sm.im)); ss(H0,ri,rj+1,0.5Q*(Hp.im+Hm.im));}
            if(im1){ss(S0,ri+1,rj,0.5Q*(Sp.im-Sm.im)); ss(H0,ri+1,rj,0.5Q*(Hp.im-Hm.im));
                if(im2){ss(S0,ri+1,rj+1,0.5Q*(Sm.re-Sp.re)); ss(H0,ri+1,rj+1,0.5Q*(Hm.re-Hp.re));}}
        }
    }
    Q E0 = solve_eig(N0, S0, H0, E_guess, c0);
    print_q("E0 (L=0)", E0, 14);

    // 2. Build 3-channel D^e basis:
    //    For D'_1 (singular near r1=0 in ch 0, smooth molecular in ch 0,1,2!):
    struct DFunc { int ch; Q ar, ai, b, g; };
    std::vector<DFunc> dpairs;
    std::vector<int> doff; int Nd = 0;
    auto addD = [&](int ch, Q ar, Q ai, Q b, Q g) {
        dpairs.push_back({ch, ar, ai, b, g});
        doff.push_back(Nd); Nd += (ai != 0.0Q) ? 2 : 1;
    };
    int idxd = 7000;
    // 1) Dense rotational channel ch=3 (T^(R) = T^(0)+T^(1)-2*T^(2)) -> converges E(v, L'=2) to 8+ digits!
    for (int k=0; k<nR; ++k, ++idxd) {
        bool lo = (k % 3 == 0);
        Q ar = lo ? (1.4Q+2.2Q*qrand_seq(idxd,11)) : (2.5Q+2.5Q*qrand_seq(idxd,11));
        Q ai = lo ? (0.05Q+7.5Q*qrand_seq(idxd,13)) : (0.15Q+14.0Q*qrand_seq(idxd,13));
        Q b = 0.02Q + (lo?1.65Q:1.95Q)*qrand_seq(idxd,17), g = 0.02Q + (lo?1.65Q:1.95Q)*qrand_seq(idxd,19);
        addD(3, ar, ai, b, g);
    }
    // 2) Electronic D-wave polarization channels ch=0, 1:
    for (int k=0; k<nE/2; ++k, ++idxd) {
        Q ar = 2.4Q+2.4Q*qrand_seq(idxd,11), ai = 0.15Q+13.0Q*qrand_seq(idxd,13);
        Q b = 0.05Q+2.2Q*qrand_seq(idxd,17), g = 0.05Q+2.2Q*qrand_seq(idxd,19);
        addD(0, ar, ai, b, g);
        addD(1, ar, ai, g, b);
    }
    // 3) Multilayer short-range cusp near r1=0 (ch 0) and r2=0 (ch 1):
    for (int d=0; d<dec; ++d) {
        Q B1 = 2.2Q*powq(10, Q(d)), B2 = 2.2Q*powq(10, Q(d+1));
        int cnt = std::max(8, ndc - d*6);
        for (int k=0; k<cnt; ++k, ++idxd) {
            Q ar=2.8Q+2.0Q*qrand_seq(idxd,11), ai=0.2Q+12.0Q*qrand_seq(idxd,13);
            Q b=expq(logq(B1)+(logq(B2)-logq(B1))*qrand_seq(idxd,17)), g=0.05Q+1.8Q*qrand_seq(idxd,19);
            addD(0, ar, ai, b, g);
            addD(1, ar, ai, g, b);
        }
    }
    int Pd = (int)dpairs.size();
    printf("D^e 3-channel basis Nd = %d (pairs=%d, dec=%d)\n", Nd, Pd, dec);
    auto ts0 = std::chrono::steady_clock::now();
    std::vector<Q> Sd((size_t)Nd*Nd, 0), Hd((size_t)Nd*Nd, 0);
    #pragma omp parallel for schedule(dynamic, 4)
    for (int i=0; i<Pd; ++i) {
        const auto& p1=dpairs[i]; QC a1p(p1.ar,p1.ai), a1m(p1.ar,-p1.ai); bool im1=(p1.ai!=0); int ri=doff[i];
        for (int j=i; j<Pd; ++j) {
            const auto& p2=dpairs[j]; QC a2(p2.ar,p2.ai); bool im2=(p2.ai!=0); int rj=doff[j];
            QC Sp,Hp,Sm,Hm; elem_SH_De_ext(p1.ch, a1p, p1.b, p1.g, p2.ch, a2, p2.b, p2.g, sp, Sp, Hp);
            if(im1) elem_SH_De_ext(p1.ch, a1m, p1.b, p1.g, p2.ch, a2, p2.b, p2.g, sp, Sm, Hm); else{Sm=Sp;Hm=Hp;}
            auto ss=[&](std::vector<Q>& M,int r,int c,Q v){M[(size_t)r*Nd+c]=v;M[(size_t)c*Nd+r]=v;};
            ss(Sd,ri,rj,0.5Q*(Sm.re+Sp.re)); ss(Hd,ri,rj,0.5Q*(Hm.re+Hp.re));
            if(im2){ss(Sd,ri,rj+1,0.5Q*(Sp.im+Sm.im)); ss(Hd,ri,rj+1,0.5Q*(Hp.im+Hm.im));}
            if(im1){ss(Sd,ri+1,rj,0.5Q*(Sp.im-Sm.im)); ss(Hd,ri+1,rj,0.5Q*(Hp.im-Hm.im));
                if(im2){ss(Sd,ri+1,rj+1,0.5Q*(Sm.re-Sp.re)); ss(Hd,ri+1,rj+1,0.5Q*(Hm.re-Hp.re));}}
        }
    }
    printf("  SH_De assembled in %.2fs\n", std::chrono::duration<double>(std::chrono::steady_clock::now()-ts0).count());

    // 3. Assemble RHS for D'_1 AND D'_2 (swapped 1 <-> 2!) in ONE loop!
    SP sp2 = sp; std::swap(sp2.M1, sp2.M2); std::swap(sp2.Z1, sp2.Z2); std::swap(sp2.mu1, sp2.mu2);
    std::vector<Q> cr2(P0,0), ci2(P0,0);
    for (int j=0; j<N0; ++j) { if(B0.is_im[j]) ci2[B0.pair_idx[j]]=c0[j]; else cr2[B0.pair_idx[j]]=c0[j]; }
    std::vector<Q> rhs1(Nd, 0.0Q), rhs2(Nd, 0.0Q);
    #pragma omp parallel for schedule(dynamic, 4)
    for (int i=0; i<Pd; ++i) {
        const auto& p1=dpairs[i]; QC a1p(p1.ar,p1.ai), a1m(p1.ar,-p1.ai); bool im1=(p1.ai!=0); int ri=doff[i];
        int ch_sw = (p1.ch == 0) ? 1 : (p1.ch == 1) ? 0 : p1.ch;
        Q sr1=0, si1=0, sr2=0, si2=0;
        for (int j=0; j<P0; ++j) {
            const auto& p2=B0.pairs[j]; QC a2(p2.ar,p2.ai); bool im2=(p2.ai!=0);
            QC M1p = elem_rhs_D1p_ext(p1.ch, a1p, p1.b, p1.g, a2, p2.b, p2.g, sp);
            QC M1m = im1 ? elem_rhs_D1p_ext(p1.ch, a1m, p1.b, p1.g, a2, p2.b, p2.g, sp) : M1p;
            QC M2p = elem_rhs_D1p_ext(ch_sw, a1p, p1.g, p1.b, a2, p2.g, p2.b, sp2);
            QC M2m = im1 ? elem_rhs_D1p_ext(ch_sw, a1m, p1.g, p1.b, a2, p2.g, p2.b, sp2) : M2p;
            sr1 += 0.5Q*(M1m.re+M1p.re)*cr2[j]; if(im2) sr1 += 0.5Q*(M1p.im+M1m.im)*ci2[j];
            sr2 += 0.5Q*(M2m.re+M2p.re)*cr2[j]; if(im2) sr2 += 0.5Q*(M2p.im+M2m.im)*ci2[j];
            if (im1) {
                si1 += 0.5Q*(M1p.im-M1m.im)*cr2[j]; if(im2) si1 += 0.5Q*(M1m.re-M1p.re)*ci2[j];
                si2 += 0.5Q*(M2p.im-M2m.im)*cr2[j]; if(im2) si2 += 0.5Q*(M2m.re-M2p.re)*ci2[j];
            }
        }
        rhs1[ri]=sr1; rhs2[ri]=sr2; if(im1){rhs1[ri+1]=si1; rhs2[ri+1]=si2;}
    }
    printf("  2 RHS assembled in %.2fs\n", std::chrono::duration<double>(std::chrono::steady_clock::now()-ts0).count());

    // 4. Solve (H^{De} - E0 * S^{De}) (-x) = rhs via Cholesky!
    std::vector<Q> K((size_t)Nd*Nd, 0);
    #pragma omp parallel for schedule(static)
    for (int i=0; i<Nd; ++i) for (int j=0; j<=i; ++j) K[(size_t)i*Nd+j] = Hd[(size_t)i*Nd+j] - E0*Sd[(size_t)i*Nd+j];
    // Extract lowest D^e (v=0, L'=2) rotational eigenstate & its exact contribution!
    std::vector<Q> c_L2;
    Q E_L2 = solve_eig(Nd, Sd, Hd, E_L2_guess, c_L2);
    Q ov1 = 0, ov2 = 0; for (int i=0; i<Nd; ++i) { ov1 += c_L2[i]*rhs1[i]; ov2 += c_L2[i]*rhs2[i]; }
    print_q("Lowest D^e E(v=0, L'=2)", E_L2, 12);
    printf("  E(v,2)-E(v,0) = %.10f a.u. | |<v,0|D'|v,2>|^2: n1=%.8f n2=%.8f (d1=%.6f d2=%.6f)\n",
           (double)(E_L2-E0), (double)(ov1*ov1), (double)(ov2*ov2), (double)sqrtq(2.0Q/3.0Q*ov1*ov1), (double)sqrtq(2.0Q/3.0Q*ov2*ov2));
    printf("  rot(v,2) <D'G'D'>: nuc1 = %+.8f, nuc2 = %+.8f\n",
           (double)(ov1*ov1/(E0 - E_L2)), (double)(ov2*ov2/(E0 - E_L2)));
    std::vector<std::vector<Q>> sols = {rhs1, rhs2};
    std::vector<Q> K_save = K;
    if (!solve_spd_chol(Nd, K, sols)) {
        printf("  [Indefinite H-E0*S (v>=1): solved via exact LU]\n");
        sols = {rhs1, rhs2};
        solve_lu_indef_De(Nd, K_save, sols);
    }
    Q K_DD_1 = 0, K_DD_2 = 0;
    for (int i=0; i<Nd; ++i) { K_DD_1 += rhs1[i]*sols[0][i]; K_DD_2 += rhs2[i]*sols[1][i]; }
    // Also compute <pi delta_1>, <pi delta_2>, <1/r1^4>_s, <1/r2^4>_s from c0!
    Q pid1=0, pid2=0, r4_1=0, r4_2=0;
    std::vector<Q> cr0(P0,0), ci0(P0,0);
    for (int j=0; j<N0; ++j) { if(B0.is_im[j]) ci0[B0.pair_idx[j]]=c0[j]; else cr0[B0.pair_idx[j]]=c0[j]; }
    #pragma omp parallel for reduction(+:pid1,pid2,r4_1,r4_2) schedule(dynamic,4)
    for (int i=0; i<P0; ++i) {
        const auto& p1=B0.pairs[i]; QC a1p(p1.ar,p1.ai), a1m(p1.ar,-p1.ai); bool im1=(p1.ai!=0);
        for (int j=i; j<P0; ++j) {
            const auto& p2=B0.pairs[j]; QC a2(p2.ar,p2.ai); bool im2=(p2.ai!=0);
            Q m = (i==j) ? 1.0Q : 2.0Q;
            Q wpr = m*0.5Q*(cr0[i]*cr0[j] - (im1&&im2 ? ci0[i]*ci0[j] : 0));
            Q wpi = m*0.5Q*((im2?cr0[i]*ci0[j]:0) + (im1?ci0[i]*cr0[j]:0));
            Q wmr = m*0.5Q*(cr0[i]*cr0[j] + (im1&&im2 ? ci0[i]*ci0[j] : 0));
            Q wmi = m*0.5Q*((im2?cr0[i]*ci0[j]:0) - (im1?ci0[i]*cr0[j]:0));
            auto ev = [&](const QC& A1, Q wr, Q wi) {
                QC a=A1+a2, b(p1.b+p2.b,0), g(p1.g+p2.g,0);
                QC ac=a+g, ab=a+b;
                QC d1=QC(1)/(ac*ac*ac), d2=QC(1)/(ab*ab*ab);
                QC i3a, q1, i3b, q2; compute_I3_I4_r1(a,b,g,i3a,q1); compute_I3_I4_r1(a,g,b,i3b,q2);
                pid1 += wr*d1.re + wi*d1.im; pid2 += wr*d2.re + wi*d2.im;
                r4_1 += wr*q1.re + wi*q1.im; r4_2 += wr*q2.re + wi*q2.im;
            };
            ev(a1p, wpr, wpi); if(im1) ev(a1m, wmr, wmi); else ev(a1p, wmr, wmi);
        }
    }
    // Assemble sec_tt: +(1/48) * (g_a / M_a) * [ K_DD_a - (5*mu_a/3)*r4_a - mu_a^2*pid_a*(-4/9 - (40/3)*(ln(2*mu_a)-1)) ]!
    Q alpha = 1.0Q / 137.035999177Q, Rinf_c = 3.2898419602500e15Q;
    auto rep = [&](const char* nm, Q Ma, Q ga, Q mua, Q pid, Q r4, Q KDD) {
        Q Hz = alpha*alpha*alpha*alpha * (ga / Ma) * (2.0Q * Rinf_c);
        Q raw = KDD - (5.0Q*mua/3.0Q)*r4;
        Q atm = mua*mua * pid * (-4.0Q/9.0Q - (40.0Q/3.0Q)*(logq(2.0Q*mua) - 1.0Q));
        Q dA = (1.0Q/48.0Q) * (ga / Ma) * (raw - atm);
        printf("  %s: <D' G' D'> = %+.10f  (mol/pid = %+.6f, 1S = -0.444444)\n", nm, (double)KDD, (double)(KDD/pid));
        printf("      dA_sectt (mol-atom) = %+.10f a.u. = %+9.4f Hz\n", (double)dA, (double)(dA*Hz));
    };
    printf("Solved D^e (Nd=%d) in %.2fs\n", Nd, std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count());
    rep("Nucleus 1", sp.M1, sp.g1, sp.mu1, pid1, r4_1, K_DD_1);
    rep("Nucleus 2", sp.M2, sp.g2, sp.mu2, pid2, r4_2, K_DD_2);
}

int main(int argc, char** argv) {
    setvbuf(stdout, nullptr, _IONBF, 0);
    init_qtables();
    // Self-test 1: K_st branch 0 vs branch 1 continuity & accuracy (ps=4, pt=3, mr=4; ps=4, pt=2, mr=3)!
    {
        QC b(1.3Q, 0), z(2.5Q, 1.1Q), d_small(0.4Q, 0.2Q), d_near(0.62Q, 0.0Q);
        // Check Taylor vs Closed-form at boundary |d| ~ 0.24 |z| vs 0.26 |z|:
        // Better: verify K_st(z, d, b, ps, pt, mr) against -d/db K_st(z, d, b, ps, pt, mr-1)!
        for (int br=0; br<2; ++br) {
            QC d = (br==0) ? QC(0.3Q, 0.15Q) : QC(1.9Q, 2.7Q);
            QC v1 = K_st(z, d, b, 4, 3, 4);
            // -d/dz K_st(ps=3,pt=3,mr=4) == K_st(ps=4,pt=3,mr=4)!
            Q h = 1e-9Q;
            QC fd = -(K_st(z+QC(h,0), d, b, 3, 3, 4) - K_st(z-QC(h,0), d, b, 3, 3, 4))/(2*h);
            printf("Self-test K_st(4,3,4) br %d: rel_err = %.3e\n", br, (double)(qabs(v1-fd)/qabs(fd)));
        }
    }
    // Self-test 2: D^e Hamiltonian Hermiticity H_{pq}(1,2) == H_{qp}(2,1) for ALL (p,q)!
    {
        SP sp; sp.init("t", 3670.48Q, 1836.15Q, 1, 1, 1.71Q, 5.58Q);
        QC a1(4.1Q, 3.2Q), a2(3.8Q, -5.1Q); Q maxe = 0;
        for (int p=0; p<3; ++p) for (int q=0; q<3; ++q) {
            QC S1, H1, S2, H2;
            elem_SH_De(p, a1, 1.2Q, 0.7Q, q, a2, 0.9Q, 1.4Q, sp, S1, H1);
            elem_SH_De(q, a2, 0.9Q, 1.4Q, p, a1, 1.2Q, 0.7Q, sp, S2, H2);
            maxe = fmaxq(maxe, qabs(H1 - H2)/qabs(H1));
        }
        printf("Self-test D^e Hermiticity all 9 pairs: max_rel_err = %.3e\n", (double)maxe);
    }
    // Self-test 3: Exact Hydrogen 1S <D'_1 G'_{D^e} D'_1> == -(4/9)*mu1^5!
    // Use Z2=0, M2=1e20, a1=a2=1.0, g1=g2=0.0, single basis function T^(0) e^{-R - mu1 r1} ->
    // Wait: for a single function e^{-a R - mu1 r1}, T^(0) e^{-a R - mu1 r1} IS the exact Hydrogen 1S solution phi_ab = -(mu1^2/9) T^(0)/r1^2 psi_0?
    // Wait: phi_ab = -(mu1^2/9) (3 r1_a r1_b / r1^2 - delta_ab) e^{-mu1 r1} = -(mu1^2/9) (T^(0)/r1^2) e^{-mu1 r1} (has 1/r1^2, needs small basis of T^(0) e^{-b r1}!).
    {
        SP sh; sh.init("H(1S)", 1836.152673426Q, 1e15Q, 1, 0, 5.5856946893Q, 0);
        // Basis: T^(0) e^{-1.0*R - b_k*r1} with 24 geometric b_k in [0.5, 500]!
        int M = 28; std::vector<Q> bs(M);
        for (int k=0; k<M; ++k) bs[k] = expq(logq(0.4Q) + (logq(1e4Q)-logq(0.4Q))*Q(k)/Q(M-1));
        Q a0 = 1.0Q, E0 = -0.5Q*sh.mu1;
        // Norm of e^{-a0 R - mu1 r1}: Perim G(1,1,1) at (2*a0, 2*mu1, 0)
        Perim Pn; Pn.init(QC(2*a0,0), QC(2*sh.mu1,0), QC(0,0), 3);
        Q norm0 = Pn.G(1,1,1).re;
        std::vector<Q> K((size_t)M*M, 0), rhs(M, 0);
        for (int i=0; i<M; ++i) {
            rhs[i] = elem_rhs_D1p(0, QC(a0,0), bs[i], 0, QC(a0,0), sh.mu1, 0, sh).re / sqrtq(norm0);
            for (int j=0; j<=i; ++j) {
                QC Sv, Hv; elem_SH_De(0, QC(a0,0), bs[i], 0, 0, QC(a0,0), bs[j], 0, sh, Sv, Hv);
                K[(size_t)i*M+j] = Hv.re - E0*Sv.re;
            }
        }
        std::vector<std::vector<Q>> ss = {rhs};
        solve_spd_chol(M, K, ss);
        Q val = 0; for (int i=0; i<M; ++i) val += rhs[i]*ss[0][i];
        Q exact = -(4.0Q/9.0Q) * powq(sh.mu1, 5.0Q);
        printf("Self-test H(1S) <D' G' D'>: got=%.12f exact=%.12f rel_err=%.3e\n", (double)val, (double)exact, (double)(fabsq(val-exact)/fabsq(exact)));
    }
    Q mp=1836.152673426Q, md=3670.482967655Q, gp=5.5856946893Q, gd=1.7140254606Q;
    {
        SP sp; sp.init("t", 3670.48Q, 1836.15Q, 1, 1, 1.71Q, 5.58Q);
        QC a1(4.1Q, 3.2Q), a2(3.8Q, -5.1Q), S_fast, H_fast, S_ref(0,0), H_ref(0,0);
        elem_SH_De_RR(a1, 1.2Q, 0.7Q, a2, 0.9Q, 1.4Q, sp, S_fast, H_fast);
        Q w[3] = {1.0Q, 1.0Q, -2.0Q};
        for(int p=0;p<3;++p) for(int q=0;q<3;++q){ QC s,h; elem_SH_De(p,a1,1.2Q,0.7Q,q,a2,0.9Q,1.4Q,sp,s,h); S_ref+=w[p]*w[q]*s; H_ref+=w[p]*w[q]*h; }
        printf("Self-test RR fast vs 9-term sum: S_err=%.3e H_err=%.3e\n",
               (double)(qabs(S_fast-S_ref)/qabs(S_ref)), (double)(qabs(H_fast-H_ref)/qabs(H_ref)));
    }
    int n1=(argc>1)?atoi(argv[1]):160, n2=(argc>2)?atoi(argv[2]):80, nc=(argc>3)?atoi(argv[3]):40;
    int nR=(argc>4)?atoi(argv[4]):220, nE=(argc>5)?atoi(argv[5]):75, ndc=(argc>6)?atoi(argv[6]):24, dec=(argc>7)?atoi(argv[7]):3;
    int mode = (argc>8)?atoi(argv[8]):0; // 0=all, 1=v1_only, 2=v0_only
    SP hd0; hd0.init("HD+ (v=0,L=0) [1=d, 2=p]", md, mp, 1, 1, gd, gp);
    if (mode != 1) run_De(hd0, -0.5978979686Q, -0.5972992Q, n1, n2, nc, nR, nE, ndc, dec);
    SP hd1; hd1.init("HD+ (v=1,L=0) [1=d, 2=p]", md, mp, 1, 1, gd, gp);
    if (mode != 2) run_De(hd1, -0.5891818296Q, -0.5886120Q, n1, n2, nc, nR, nE, ndc, dec);
    SP h20; h20.init("H2+ (v=0,L=0) [1=p, 2=p]", mp, mp, 1, 1, gp, gp);
    if (mode != 1) run_De(h20, -0.5971390631Q, -0.5963448Q, n1, n2, nc, nR, nE, ndc, dec);
    SP h21; h21.init("H2+ (v=1,L=0) [1=p, 2=p]", mp, mp, 1, 1, gp, gp);
    if (mode != 2) run_De(h21, -0.5871556792Q, -0.5864047Q, n1, n2, nc, nR, nE, ndc, dec);
    return 0;
}
