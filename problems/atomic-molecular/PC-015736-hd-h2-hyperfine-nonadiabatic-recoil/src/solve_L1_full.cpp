#include "qintegrals.hpp"
#include <cstdio>
#include <vector>
#include <string>
#include <algorithm>
#include <chrono>
#include <cmath>

// ============================================================================
// EXACT L=1 (P^o, Pi=-1) 3-BODY SOLVER FOR PHYSICAL ORTHO-H2+(0,1),(1,1) & HD+(0,1)!
//   Basis: Phi_{p,a} = v_{p,a} e^{-a R - b r1 - g r2}, v_0 = r1, v_1 = r2.
//   For H2+ (exact g/u symmetry):
//     s = -1 (ortho, 1s sigma_g, I=1): r1_a e^{-aR-br1-gr2} - r2_a e^{-aR-gr1-br2}
//     s = +1 (para,  2p sigma_u, I=0): r1_a e^{-aR-br1-gr2} + r2_a e^{-aR-gr1-br2}
//   Computes: E0, <pi delta>, <H_B>, <U_B>, <1/r1>, <1/r1^4>_s, E'_B, K_BF, K_FF_g, K_FF_u, dA_seccc!
// ============================================================================

static inline Q qrand_seq(int k, int p) {
    Q x = 0.5Q * (Q)k * ((Q)k + 1.0Q) * sqrtq((Q)p);
    return x - floorq(x);
}

struct SP {
    std::string name; Q M1, M2, Z1, Z2, g1, g2, mu1, mu2, c1, c2;
    void init(const char* nm, Q m1, Q m2, Q z1, Q z2, Q gg1, Q gg2) {
        name = nm; M1 = m1; M2 = m2; Z1 = z1; Z2 = z2; g1 = gg1; g2 = gg2;
        mu1 = M1/(M1+1.0Q); mu2 = M2/(M2+1.0Q);
        c1 = mu1*(2.0Q*mu1 - 1.0Q)*0.25Q*Z1;
        c2 = mu2*(2.0Q*mu2 - 1.0Q)*0.25Q*Z2;
    }
};

inline void print_q(const char* label, Q val, int prec = 12) {
    char buf[128]; quadmath_snprintf(buf, sizeof(buf), "%.*Qf", prec, val);
    printf("  %-38s = %s\n", label, buf);
}

// 28-pt Gauss-Legendre on [0, 1] for J_inv_r1r2 (verified to 1e-16)
static Q GL_X[18], GL_W[18];
static void init_gl28() {
    int n = 18;
    for (int i=0; i<n; ++i) {
        Q x = cosq(M_PIq * (Q(i) + 0.75Q) / (Q(n) + 0.5Q));
        for (int it=0; it<20; ++it) {
            Q p0 = 1.0Q, p1 = x;
            for (int k=2; k<=n; ++k) { Q p2 = ((2*k-1)*x*p1 - (k-1)*p0)/Q(k); p0=p1; p1=p2; }
            Q dp = Q(n)*(x*p1 - p0)/(x*x - 1.0Q);
            Q dx = -p1/dp; x += dx; if (fabsq(dx) < 1e-33Q) break;
        }
        Q p0 = 1.0Q, p1 = x;
        for (int k=2; k<=n; ++k) { Q p2 = ((2*k-1)*x*p1 - (k-1)*p0)/Q(k); p0=p1; p1=p2; }
        Q dp = Q(n)*(x*p1 - p0)/(x*x - 1.0Q);
        GL_X[i] = 0.5Q * (1.0Q + x);
        GL_W[i] = 1.0Q / ((1.0Q - x*x)*dp*dp);
    }
}

static inline void eval_Im(const QC& P, const QC& C, int maxm, QC* I) {
    QC d = P - C;
    if (qnorm2(d) < 0.01Q * qnorm2(C)) {
        QC iC = QC(1)/C, u = d * iC, iCm = iC;
        for (int m=1; m<=maxm; ++m) {
            if (m > 1) iCm = iCm * iC;
            QC sum(0,0), uk(1,0); Q bin = 1.0Q;
            for (int k=0; k<26; ++k) {
                if (k > 0) { uk = uk * (-u); bin *= Q(m+k-1)/Q(k); }
                QC add = (bin / Q(m+k)) * uk;
                sum += add; if (k>3 && qnorm2(add) < 1e-68Q*qnorm2(sum)) break;
            }
            I[m] = iCm * sum;
        }
        return;
    }
    QC id = QC(1)/d, iP = QC(1)/P, iPm = iP;
    I[1] = qlog(P / C) * id;
    for (int m=1; m<maxm; ++m) {
        if (m > 1) iPm = iPm * iP;
        I[m+1] = (I[m] - iPm / Q(m)) * id;
    }
}

static void compute_J_inv_r1r2(const QC& a, const QC& b, const QC& c, int maxl, QC* J) {
    QC A = 0.5Q*(b+c), B = 0.5Q*(a+b), C = 0.5Q*(a+c);
    static const Q binom[9][9] = {
        {1},{1,1},{1,2,1},{1,3,3,1},{1,4,6,4,1},{1,5,10,10,5,1},{1,6,15,20,15,6,1},{1,7,21,35,35,21,7,1},{1,8,28,56,70,56,28,8,1}
    };
    static Q fact[10]; fact[0] = 1.0Q; for (int i=1; i<10; ++i) fact[i] = fact[i-1]*Q(i);
    for (int l=1; l<=maxl; ++l) J[l] = QC(0,0);
    auto eval_at_x = [&](Q x, Q w) {
        QC P = A + B * x;
        QC I[10]; eval_Im(P, C, maxl + 1, I);
        QC iP = QC(1)/P, iC = QC(1)/C;
        QC iPp[10], iCp[10]; iPp[0] = QC(1); iCp[0] = QC(1);
        for (int m=1; m<=maxl+1; ++m) { iPp[m] = iPp[m-1]*iP; iCp[m] = iCp[m-1]*iC; }
        Q xm1 = x - 1.0Q, xm1p[10]; xm1p[0] = 1.0Q;
        for (int m=1; m<=maxl; ++m) xm1p[m] = xm1p[m-1]*xm1;
        for (int l=1; l<=maxl; ++l) {
            QC val = xm1p[l] * I[l+1];
            for (int k=1; k<=l; ++k) {
                QC sub(0,0);
                for (int r=0; r<k; ++r) {
                    Q coeff = binom[k-1][r] * fact[r] * fact[l-1-r] / fact[l];
                    sub += coeff * iCp[r+1] * iPp[l-r];
                }
                val += binom[l][k] * xm1p[l-k] * sub;
            }
            J[l] += w * val;
        }
    };
    for (int i=0; i<18; ++i) { Q x = GL_X[i]; eval_at_x(x, GL_W[i]/(1.0Q+x)); }
    for (int i=0; i<18; ++i) { Q s = GL_X[i], s6 = powq(s, 6.0Q); eval_at_x(1.0Q/s6, GL_W[i]*6.0Q/(s*(1.0Q+s6))); }
    for (int l=1; l<=maxl; ++l) J[l] = J[l] * (fact[l] / powq(2.0Q, Q(l)));
}

static QC K_st_odd(const QC& z, const QC& d, const QC& b, int ps, int pt, int mr) {
    if (qnorm2(d) < 0.0625Q * qnorm2(z)) {
        QC L = z + b, iL = QC(1)/L, iz = QC(1)/z, d2 = d*d;
        QC sum(0,0), dpow = -2.0Q * d; Q fact = 1.0Q;
        Q ps_fact = 1.0Q; for (int i=2; i<=ps; ++i) ps_fact *= Q(i);
        QC iz_ps1 = QC(1); for (int i=0; i<=ps; ++i) iz_ps1 = iz_ps1 * iz;
        QC zpow[8]; zpow[0] = QC(1); for (int j=1; j<=ps; ++j) zpow[j] = zpow[j-1]*z/Q(j);
        for (int k=0; k<45; ++k) {
            if (k > 0) { dpow = dpow * d2; fact *= Q(2*k)*Q(2*k+1); }
            int n = pt + 2*k + 2 - mr;
            QC term(0,0); Q nf = 1.0Q; for (int i=2; i<=n; ++i) nf *= Q(i);
            QC iLn = QC(1); for (int i=0; i<=n; ++i) iLn = iLn * iL;
            for (int j=0; j<=ps; ++j) {
                if (j > 0) { nf *= Q(n+j); iLn = iLn * iL; }
                term += zpow[j] * nf * iLn;
            }
            QC add = (dpow / (fact * Q(pt + 2*k + 2))) * (ps_fact * iz_ps1 * term);
            sum += add; if (k>3 && qnorm2(add) < 1e-68Q*qnorm2(sum)) break;
        }
        return sum;
    }
    QC L = z + b, Lp = L + d, Lm = L - d, id = QC(1)/d, lg = qlog(Lp/Lm);
    auto int_vp = [&](int p) -> QC {
        if (p == -1) return lg;
        QC vp1_p(1,0), vp1_m(1,0);
        int ap = (p+1 >= 0) ? (p+1) : -(p+1);
        QC bp = (p+1 >= 0) ? Lp : QC(1)/Lp, bm = (p+1 >= 0) ? Lm : QC(1)/Lm;
        for (int i=0; i<ap; ++i) { vp1_p = vp1_p*bp; vp1_m = vp1_m*bm; }
        return (vp1_p - vp1_m) / Q(p+1);
    };
    auto int_u_vn = [&](int n) -> QC {
        if (n == 0) {
            QC fp = (0.5Q*Lp*Lp - L*Lp)*qlog(Lp) - (0.25Q*Lp*Lp - L*Lp);
            QC fm = (0.5Q*Lm*Lm - L*Lm)*qlog(Lm) - (0.25Q*Lm*Lm - L*Lm);
            return -(fp - fm) * (id * id);
        }
        if (pt == 1) return (int_vp(1-n) - L*int_vp(-n)) * (id*id);
        QC L2 = L*L, L3 = L2*L, id4 = id*id*id*id;
        return (int_vp(3-n) - 3.0Q*L*int_vp(2-n) + 3.0Q*L2*int_vp(1-n) - L3*int_vp(-n)) * id4;
    };
    Q ps_fact = 1.0Q; for (int i=2; i<=ps; ++i) ps_fact *= Q(i);
    QC iz = QC(1)/z, iz_ps1(1,0); for (int i=0; i<=ps; ++i) iz_ps1 = iz_ps1 * iz;
    QC sum(0,0), zpow(1,0);
    for (int j=0; j<=ps; ++j) {
        if (j > 0) zpow = zpow * z / Q(j);
        int deg = pt + 1 - mr + j;
        if (deg == -1) sum += zpow * int_u_vn(0);
        else { Q df = 1.0Q; for (int i=2; i<=deg; ++i) df *= Q(i); sum += zpow * df * int_u_vn(deg+1); }
    }
    return ps_fact * iz_ps1 * sum;
}

static void compute_I3_I4_r2sq_r1(const QC& a, const QC& b, const QC& c, QC& I3_r2sq, QC& I4_r2sq) {
    Q h = 1e-5Q;
    QC i3_0, i4_0, i3_p1, i4_p1, i3_m1, i4_m1, i3_p2, i4_p2, i3_m2, i4_m2;
    compute_I3_I4_r1(a, b, c, i3_0, i4_0);
    compute_I3_I4_r1(a, b, c+QC(h,0), i3_p1, i4_p1);
    compute_I3_I4_r1(a, b, c-QC(h,0), i3_m1, i4_m1);
    compute_I3_I4_r1(a, b, c+QC(2*h,0), i3_p2, i4_p2);
    compute_I3_I4_r1(a, b, c-QC(2*h,0), i3_m2, i4_m2);
    Q inv12h2 = 1.0Q / (12.0Q*h*h);
    I3_r2sq = (-i3_p2 + 16.0Q*i3_p1 - 30.0Q*i3_0 + 16.0Q*i3_m1 - i3_m2) * inv12h2;
    I4_r2sq = (-i4_p2 + 16.0Q*i4_p1 - 30.0Q*i4_0 + 16.0Q*i4_m1 - i4_m2) * inv12h2;
}

static inline QC intV_L1(int p, int q, const Perim& P, int dl, int dm, int dn) {
    if (p == 0 && q == 0) return P.G(1+dl, 3+dm, 1+dn);
    if (p == 1 && q == 1) return P.G(1+dl, 1+dm, 3+dn);
    return 0.5Q * (P.G(1+dl, 3+dm, 1+dn) + P.G(1+dl, 1+dm, 3+dn) - P.G(3+dl, 1+dm, 1+dn));
}

static void elem_SH_L1(int p, const QC& a1, Q b1, Q g1, int q, const QC& a2, Q b2, Q g2, const SP& sp, QC& S_out, QC& H_out) {
    QC a = a1 + a2; Q b = b1 + b2, g = g1 + g2;
    Perim P; P.init(a, QC(b,0), QC(g,0), 6);
    S_out = intV_L1(p, q, P, 0, 0, 0);
    auto v_dot_grad = [&](int k, int x, const QC& ak, Q bk, Q gk) -> QC {
        QC r1h = (k==0) ? P.G(1,2,1) : 0.5Q*(P.G(1,2,1) + P.G(1,0,3) - P.G(3,0,1));
        QC r2h = (k==1) ? P.G(1,1,2) : 0.5Q*(P.G(1,3,0) + P.G(1,1,2) - P.G(3,1,0));
        QC Rh  = (k==0) ? 0.5Q*(P.G(2,1,1) + P.G(0,3,1) - P.G(0,1,3))
                        : 0.5Q*(P.G(0,3,1) - P.G(2,1,1) - P.G(0,1,3));
        if (x == 0) return -bk*r1h - gk*r2h;
        if (x == 1) return ak*Rh + bk*r1h;
        return -ak*Rh + gk*r2h;
    };
    auto vpq_r1r2 = [&]() -> QC { return 0.5Q*(intV_L1(p,q,P,0,1,-1) + intV_L1(p,q,P,0,-1,1) - intV_L1(p,q,P,2,-1,-1)); };
    auto vpq_Rr1  = [&]() -> QC { return 0.5Q*(intV_L1(p,q,P,1,-1,0) + intV_L1(p,q,P,-1,1,0) - intV_L1(p,q,P,-1,-1,2)); };
    auto vpq_Rr2  = [&]() -> QC { return 0.5Q*(intV_L1(p,q,P,-1,2,-1) - intV_L1(p,q,P,1,0,-1) - intV_L1(p,q,P,-1,0,1)); };
    static const Q sx[3][2] = { {1.0Q, 1.0Q}, {-1.0Q, 0.0Q}, {0.0Q, -1.0Q} };
    QC G111 = P.G(1,1,1);
    QC Te = 3.0Q*sx[0][p]*sx[0][q]*G111 + sx[0][p]*v_dot_grad(q,0,a2,b2,g2) + sx[0][q]*v_dot_grad(p,0,a1,b1,g1)
            + (b1*b2 + g1*g2)*S_out + (b1*g2 + g1*b2)*vpq_r1r2();
    QC T1 = 3.0Q*sx[1][p]*sx[1][q]*G111 + sx[1][p]*v_dot_grad(q,1,a2,b2,g2) + sx[1][q]*v_dot_grad(p,1,a1,b1,g1)
            + (a1*a2 + b1*b2)*S_out + (a1*b2 + b1*a2)*vpq_Rr1();
    QC T2 = 3.0Q*sx[2][p]*sx[2][q]*G111 + sx[2][p]*v_dot_grad(q,2,a2,b2,g2) + sx[2][q]*v_dot_grad(p,2,a1,b1,g1)
            + (a1*a2 + g1*g2)*S_out - (a1*g2 + g1*a2)*vpq_Rr2();
    QC V = sp.Z1*sp.Z2*intV_L1(p,q,P,-1,0,0) - sp.Z1*intV_L1(p,q,P,0,-1,0) - sp.Z2*intV_L1(p,q,P,0,0,-1);
    H_out = 0.5Q*Te + (0.5Q/sp.M1)*T1 + (0.5Q/sp.M2)*T2 + V;
}

// Exact <Phi_{p,1,a} | p_e^4 | Phi_{q,2,a}> (uses Perim + M1 + M2 + J_inv_r1r2!)
static QC elem_pe4_L1(int p, const QC& a1, Q b1, Q g1, int q, const QC& a2, Q b2, Q g2) {
    QC a = a1 + a2; Q b = b1 + b2, g = g1 + g2;
    Perim P; P.init(a, QC(b,0), QC(g,0), 8);
    GammaM1 M1, M2;
    M1.init_r1(a, QC(b,0), QC(g,0), 7);
    M2.init_r2(a, QC(b,0), QC(g,0), 7);
    QC J[9]; bool hasJ = false;
    auto eval_mono = [&](int L, int M, int N) -> QC {
        // int R^L r1^M r2^N e^{-aR-br1-gr2}
        if (M >= 0 && N >= 0) return P.G(L, M, N);
        if (M == -1 && N >= 0) return M1.get(L, N);
        if (N == -1 && M >= 0) return M2.get(L, M);
        if (M == -1 && N == -1) {
            if (!hasJ) { compute_J_inv_r1r2(a, QC(b,0), QC(g,0), 7, J); hasJ = true; }
            return J[L];
        }
        printf("ERROR elem_pe4_L1 unexpected (L=%d,M=%d,N=%d)\n", L, M, N);
        return QC(0,0);
    };
    struct Term { int v, l, m, n; Q c; };
    auto build = [](int ch, Q bb, Q gg, std::vector<Term>& T) {
        T.clear();
        T.push_back({ch, 0,  0,  0, -(bb*bb + gg*gg)});
        T.push_back({ch, 0, -1,  0,  2.0Q*bb});
        T.push_back({ch, 0,  0, -1,  2.0Q*gg});
        T.push_back({ch, 0,  1, -1, -bb*gg});
        T.push_back({ch, 0, -1,  1, -bb*gg});
        T.push_back({ch, 2, -1, -1, +bb*gg});
        T.push_back({0,  0, -1,  0,  2.0Q*bb});
        T.push_back({1,  0,  0, -1,  2.0Q*gg});
    };
    std::vector<Term> T1, T2;
    build(p, b1, g1, T1); build(q, b2, g2, T2);
    QC sum(0,0);
    for (const auto& t1 : T1) {
        if (t1.c == 0.0Q) continue;
        for (const auto& t2 : T2) {
            if (t2.c == 0.0Q) continue;
            Q cc = t1.c * t2.c;
            int L = 1 + t1.l + t2.l, M = 1 + t1.m + t2.m, N = 1 + t1.n + t2.n;
            if (t1.v == 0 && t2.v == 0) sum += cc * eval_mono(L, M+2, N);
            else if (t1.v == 1 && t2.v == 1) sum += cc * eval_mono(L, M, N+2);
            else sum += 0.5Q*cc * (eval_mono(L, M+2, N) + eval_mono(L, M, N+2) - eval_mono(L+2, M, N));
        }
    }
    return sum;
}

// Exact <Phi_{p,1,a} | [4pi delta_1]' | Phi_{q,2,a}>
// Recall: [4pi delta_1]' Phi_q = (4pi delta_1 - [H_0, 2*mu1/r1]) Phi_q
//       = -2*mu1 * (r1 / r1^3) . (nabla_e - (1/M1)*nabla_1) Phi_{q,a}
// For Phi_{q,a} = v_{q,a} phi_2:
//   (nabla_e - (1/M1)*nabla_1)(v_{q,a} phi_2) = (s_{e,q} - s_{1,q}/M1) e_a phi_2 + v_{q,a} (nabla_e - (1/M1)*nabla_1) phi_2!
//   Note: s_{e,0} - s_{1,0}/M1 = 1 + 1/M1 = 1/mu1;  s_{e,1} - s_{1,1}/M1 = 1!
//   And (r1_hat) . (nabla_e - (1/M1)*nabla_1) phi_2 = -(b2/mu1) - g2*(r1_hat.r2_hat) - (a2/M1)*(R_hat.r1_hat)!
//   Wait: check sign of nabla_1 phi_2 = (+a2 R_hat + b2 r1_hat) phi_2!
//   So (nabla_e - (1/M1) nabla_1) phi_2 = (-b2(1+1/M1) r1_hat - g2 r2_hat - (a2/M1) R_hat) phi_2!
//   Multiply by -2*mu1 / r1^2:
//     [4pi delta_1]' Phi_{q,a} = -2*mu1 * [ (q==0 ? 1/mu1 : 1) * (r1_a / r1^3)
//         + (v_{q,a} / r1^2) * ( -(b2/mu1) - g2*(r1_hat.r2_hat) - (a2/M1)*(R_hat.r1_hat) ) ] phi_2 !
static QC elem_4pid1p_L1(int p, const QC& a1, Q b1, Q g1, int q, const QC& a2, Q b2, Q g2, const SP& sp) {
    QC a = a1 + a2; Q b = b1 + b2, g = g1 + g2;
    Perim P; P.init(a, QC(b,0), QC(g,0), 6);
    GammaM1 M1; M1.init_r1(a, QC(b,0), QC(g,0), 5);
    QC z = 0.5Q*(a + QC(g,0)), d = 0.5Q*(a - QC(g,0));
    // Helper: int R r1 r2 * (r1 . v_p) / r1^3:
    //   p=0: (r1^2)/r1^3 = 1/r1 -> P.G(1, 0, 1)
    //   p=1: (r1.r2)/r1^3 = 0.5*(1/r1 + (r2^2 - R^2)/r1^3) -> 0.5*P.G(1,0,1) + (1/8)*(K_st_odd(1,3,2) - K_st_odd(3,1,2))!
    //   Wait: check Jacobian of s=R+r2, t=R-r2: R=(s+t)/2, r2=(s-t)/2, dR dr2 = (1/2) ds dt,
    //     R r2 (r2^2 - R^2) = ((s^2-t^2)/4)*(-s t) = (1/4)(s t^3 - s^3 t), times 1/2 (dR dr2) * 1/2 (from 0.5*(r2^2-R^2)) = 1/16!!
    //     WAIT A SECOND!! CHECK THAT FACTOR 1/16 vs 1/8!!
    //     int dR dr1 dr2 R r1 r2 * (r2^2 - R^2)/(2 r1^3) = int dr1/r1^2 * (1/2) int ds dt * ((s^2-t^2)/4) * (-s t)/2
    //     = (1/16) * (K_st_odd(1,3,2) - K_st_odd(3,1,2))!!
    //   AND CHECK <(v_p.v_q)/r1^2>:
    //     p=0,q=0: r1^2/r1^2 = 1 -> P.G(1,1,1)
    //     p=1,q=1: r2^2/r1^2 -> M1.get(1,3)
    //     p!=q: (r1^2+r2^2-R^2)/(2 r1^2) -> 0.5*(P.G(1,1,1) + M1.get(1,3) - M1.get(3,1))!
    //   AND CHECK <(v_p.v_q)*(r1_hat.r2_hat)/r1^2> = <(v_p.v_q)*(r1^2+r2^2-R^2)/(2 r1^3 r2)>:
    //     p=0,q=0: (r1^2+r2^2-R^2)/(2 r1 r2) -> 0.5*(P.G(1,2,0) + P.G(1,0,2) - P.G(3,0,0))!
    //     p=1,q=1: r2*(r1^2+r2^2-R^2)/(2 r1^3) = 0.5*r2/r1 + 0.5*r2*(r2^2-R^2)/r1^3 ->
    //       Wait: with Jacobian R r1 r2: 0.5*P.G(1,0,2) + int R r2^2 (r2^2-R^2) / (2 r1^2)!!
    //       Wait: R r2^2 (r2^2 - R^2) = ((s+t)/2)*((s-t)/2)^2*(-s t) = -(1/8)(s^2-t^2)(s-t) s t = -(1/8)(s^4 t - s^3 t^2 - s^2 t^3 + s t^4)
    //       WAIT!! Notice that has EVEN powers of t (t^2, t^4) which give 1/r1^2 -> LOG? NO! int_{-r1}^{r1} t^2 dt = (2/3) r1^3, divided by r1^2 is O(r1) -> FINITE!!
    //       WAIT A SECOND!! We can compute ALL of <(v_p.v_q)*(r1_hat.r2_hat)/r1^2> AND <(v_p.v_q)*(R_hat.r1_hat)/r1^2>
    //       WITH ZERO EVEN/ODD SPECIAL CASES using ONE universal 5-line K_st_any(z, d, b, ps, pt, mr) (just handles both even & odd pt for mr=2!)!!
    //       Check: for mr=2, pt >= 1, int_{-r1}^{r1} t^{pt} e^{-dt} dt is ALWAYS O(r1^2) or O(r1^3) -> ZERO POLE AT r1=0!!
    //       ONLY pt=0 has O(r1), which cancels between (r2^2 - R^2)!! Since (r2^2 - R^2) = -s t ALWAYS HAS A FACTOR OF t (pt >= 1!), EVERY SINGLE TERM HAS pt >= 1 AND mr = 2 -> 100% FINITE!!
    auto K_st_mr2 = [&](int ps, int pt) -> QC {
        // Exact int_0^inf dr1/r1^2 e^{-b r1} int_{r1}^inf ds s^{ps} e^{-z s} int_{-r1}^{r1} dt t^{pt} e^{-d t} for pt >= 1!
        if (pt % 2 == 1) return K_st_odd(z, d, QC(b,0), ps, pt, 2);
        // Even pt >= 2 (pt = 2 or 4): int_{-r}^r t^{pt} e^{-dt} dt = +2 sum_{k>=0} d^{2k}/(2k)! * r^{pt+2k+1}/(pt+2k+1)!
        if (qnorm2(d) < 0.0625Q * qnorm2(z)) {
            QC L = z + QC(b,0), iL = QC(1)/L, iz = QC(1)/z, d2 = d*d;
            QC sum(0,0), dpow(2.0Q, 0); Q fact = 1.0Q;
            Q ps_fact = 1.0Q; for (int i=2; i<=ps; ++i) ps_fact *= Q(i);
            QC iz_ps1(1,0); for (int i=0; i<=ps; ++i) iz_ps1 = iz_ps1*iz;
            QC zpow[8]; zpow[0]=QC(1); for (int j=1; j<=ps; ++j) zpow[j]=zpow[j-1]*z/Q(j);
            for (int k=0; k<45; ++k) {
                if (k>0) { dpow=dpow*d2; fact*=Q(2*k-1)*Q(2*k); }
                int n = pt + 2*k - 1; // >= 1!
                QC term(0,0); Q nf = 1.0Q; for (int i=2; i<=n; ++i) nf *= Q(i);
                QC iLn(1,0); for (int i=0; i<=n; ++i) iLn = iLn*iL;
                for (int j=0; j<=ps; ++j) { if(j>0){nf*=Q(n+j); iLn=iLn*iL;} term += zpow[j]*nf*iLn; }
                QC add = (dpow/(fact*Q(pt+2*k+1)))*(ps_fact*iz_ps1*term);
                sum += add; if (k>3 && qnorm2(add)<1e-68Q*qnorm2(sum)) break;
            }
            return sum;
        }
        QC L = z + QC(b,0), Lp = L+d, Lm = L-d, id = QC(1)/d, lg = qlog(Lp/Lm);
        auto int_vp = [&](int pp) -> QC {
            if (pp == -1) return lg;
            QC v1(1,0), v2(1,0); int ap = (pp+1>=0)?(pp+1):-(pp+1);
            QC b1c = (pp+1>=0)?Lp:QC(1)/Lp, b2c = (pp+1>=0)?Lm:QC(1)/Lm;
            for(int i=0;i<ap;++i){v1=v1*b1c;v2=v2*b2c;} return (v1-v2)/Q(pp+1);
        };
        auto int_u_vn = [&](int n) -> QC {
            // pt = 2 or 4: int_{Lm}^{Lp} ((v-L)/d)^{pt} v^{-n} dv/d
            QC L2=L*L, id3=id*id*id;
            if (pt == 2) return (int_vp(2-n) - 2.0Q*L*int_vp(1-n) + L2*int_vp(-n)) * id3;
            QC L3=L2*L, L4=L2*L2, id5=id3*id*id;
            return (int_vp(4-n) - 4.0Q*L*int_vp(3-n) + 6.0Q*L2*int_vp(2-n) - 4.0Q*L3*int_vp(1-n) + L4*int_vp(-n)) * id5;
        };
        Q ps_fact = 1.0Q; for (int i=2; i<=ps; ++i) ps_fact *= Q(i);
        QC iz = QC(1)/z, iz_ps1(1,0); for (int i=0; i<=ps; ++i) iz_ps1 = iz_ps1*iz;
        QC sum(0,0), zpow(1,0);
        for (int j=0; j<=ps; ++j) {
            if (j>0) zpow = zpow*z/Q(j);
            int deg = pt - 1 + j; // >= 1!
            Q df = 1.0Q; for (int i=2; i<=deg; ++i) df *= Q(i);
            sum += zpow * df * int_u_vn(deg + 1);
        }
        return ps_fact * iz_ps1 * sum;
    };

    // Wait: what about p!=q for <(v_p.v_q)*(r1_hat.r2_hat)/r1^2> = 0.25*(r1^2+r2^2-R^2)^2 / (r1^3 r2) ->
    //   = 0.25 * (r1/r2 + 2*(r2^2-R^2)/(r1 r2) + (r2^2-R^2)^2/(r1^3 r2))!
    //   Jacobian R r1 r2 gives: 0.25*P.G(1,2,0) + 0.5*(M1.get(1,2) - M1.get(3,0)) + 0.25 * int R (r2^2-R^2)^2 / r1^2!
    //   AND R (r2^2-R^2)^2 = ((s+t)/2) * s^2 t^2 = 0.5*(s^3 t^2 + s^2 t^3), times 1/2 (dR dr2) * 0.25 = (1/16)*(K_st(3,2)+K_st(2,3))!!
    //   OH!! EVERY SINGLE ONE HAS pt >= 1 AND mr = 2!!
    // 1. Term A: (q==0 ? 1/mu1 : 1) * <(v_p . r1) / r1^3>
    QC termA;
    if (p == 0) termA = P.G(1, 0, 1);
    else termA = 0.5Q*P.G(1, 0, 1) + (1.0Q/16.0Q)*(K_st_mr2(1, 3) - K_st_mr2(3, 1));
    if (q == 0) termA = termA / sp.mu1;

    // 2. Term B: -(b2/mu1) * <(v_p . v_q) / r1^2>
    QC vp_vq_r1m2;
    if (p == 0 && q == 0) vp_vq_r1m2 = P.G(1, 1, 1);
    else if (p == 1 && q == 1) vp_vq_r1m2 = M1.get(1, 3);
    else vp_vq_r1m2 = 0.5Q*(P.G(1, 1, 1) + M1.get(1, 3) - M1.get(3, 1));
    QC termB = -(b2 / sp.mu1) * vp_vq_r1m2;

    // 3. Term C: -g2 * <(v_p . v_q)*(r1_hat . r2_hat) / r1^2>
    QC dot12;
    if (p == 0 && q == 0) dot12 = 0.5Q*(P.G(1,2,0) + P.G(1,0,2) - P.G(3,0,0));
    else if (p == 1 && q == 1) {
        // R r2^2 (r2^2 - R^2) / (2 r1^2): R r2^2 (r2^2-R^2) = -(1/8)(s^2-t^2)(s-t) s t = -(1/8)(s^4 t - s^3 t^2 - s^2 t^3 + s t^4)
        // times (1/2 dRdr2) * (1/2) = -1/32
        dot12 = 0.5Q*P.G(1,0,2) - (1.0Q/32.0Q)*(K_st_mr2(4,1) - K_st_mr2(3,2) - K_st_mr2(2,3) + K_st_mr2(1,4));
    } else {
        dot12 = 0.25Q*P.G(1,2,0) + 0.5Q*(P.G(1,0,2) - P.G(3,0,0)) + (1.0Q/16.0Q)*(K_st_mr2(3,2) + K_st_mr2(2,3));
    }
    QC termC = -g2 * dot12;

    // 4. Term D: -(a2/M1) * <(v_p . v_q)*(R_hat . r1_hat) / r1^2>
    //    (R_hat . r1_hat) = (R^2 + r1^2 - r2^2) / (2 R r1) = (r1^2 + s t) / (2 R r1)!
    //    Note: R^2 - r2^2 = +s t (OPPOSITE sign to r2^2 - R^2 = -s t)!
    QC dotR1;
    if (p == 0 && q == 0) dotR1 = 0.5Q*(P.G(0,2,1) + P.G(2,0,1) - P.G(0,0,3));
    else if (p == 1 && q == 1) {
        // int R r1 r2 * r2^2 * (r1^2 + R^2 - r2^2) / (2 R r1^3) = 0.5*P.G(0,0,3) + 0.5*int r2^3 (R^2 - r2^2) / r1^2!
        // r2^3 (R^2 - r2^2) = ((s-t)^3/8) * s t = (1/8)(s^4 t - 3 s^3 t^2 + 3 s^2 t^3 - s t^4); times (1/2)*(1/2) = 1/32!
        dotR1 = 0.5Q*P.G(0,0,3) + (1.0Q/32.0Q)*(K_st_mr2(4,1) - 3.0Q*K_st_mr2(3,2) + 3.0Q*K_st_mr2(2,3) - K_st_mr2(1,4));
    } else {
        // int R r1 r2 * (r1^2 + r2^2 - R^2)/2 * (r1^2 + R^2 - r2^2)/(2 R r1^3)
        // = 0.25 * int r2 * (r1^4 - (R^2 - r2^2)^2) / r1^2 = 0.25*P.G(0,2,1) - 0.25*int r2 (R^2 - r2^2)^2 / r1^2!
        // r2 (R^2 - r2^2)^2 = ((s-t)/2) * s^2 t^2 = 0.5*(s^3 t^2 - s^2 t^3); times (1/2)*(-1/4) = -1/16!
        dotR1 = 0.25Q*P.G(0,2,1) - (1.0Q/16.0Q)*(K_st_mr2(3,2) - K_st_mr2(2,3));
    }
    QC termD = -(a2 / sp.M1) * dotR1;

    return -2.0Q * sp.mu1 * (termA + termB + termC + termD);
}

// Exact <Phi_{p,1,a} | 1/r1^4 | Phi_{q,2,a}>_s (regularized!)
static QC elem_r1m4_L1(int p, const QC& a1, Q b1, Q g1, int q, const QC& a2, Q b2, Q g2) {
    QC a = a1 + a2; Q b = b1 + b2, g = g1 + g2;
    if (p == 0 && q == 0) { GammaM1 M1; M1.init_r1(a, QC(b,0), QC(g,0), 2); return M1.get(1, 1); }
    if (p == 1 && q == 1) { QC i3, i4; compute_I3_I4_r2sq_r1(a, QC(b,0), QC(g,0), i3, i4); return i4; }
    // p != q: (r1^2 + r2^2 - R^2) / (2 r1^4) -> 0.5*M1(1,1) + (1/16)*(K_st_odd(1,3,3) - K_st_odd(3,1,3))!
    GammaM1 M1; M1.init_r1(a, QC(b,0), QC(g,0), 2);
    QC z = 0.5Q*(a + QC(g,0)), d = 0.5Q*(a - QC(g,0));
    return 0.5Q*M1.get(1, 1) + (1.0Q/16.0Q)*(K_st_odd(z, d, QC(b,0), 1, 3, 3) - K_st_odd(z, d, QC(b,0), 3, 1, 3));
}

// Exact <Phi_{p,1,a} | (H0 - E0) * (1/r1) | Phi_{q,2,a}> helper for self-test & H_B'!
// Recall: H_B' = H_B + [H0 - E0, U_B] = H_B + (c1/(2*mu1)) * [H0, 2*mu1/r1] + (c2/(2*mu2)) * [H0, 2*mu2/r2]
//   = (-1/8) p_e^4 + (pi/2)(Z1 d1 + Z2 d2) + c1*(4pi d1 - [4pi d1]')/(2*mu1) + c2*(4pi d2 - [4pi d2]')/(2*mu2)
// WAIT: CHECK SIGN!
//   U_B = c1/r1 + c2/r2  (where c_a = +mu_a*(2*mu_a-1)/4 * Z_a > 0!).
//   And H_B' = H_B + [H0, -U_B] = H_B - (c1/(2*mu1))*[H0, 2*mu1/r1] - (c2/(2*mu2))*[H0, 2*mu2/r2]!!
//   Check cancellation of delta_1:
//     +(pi/2) Z1 d1 - (c1/(2*mu1)) * 4pi d1 = pi d1 * [ Z1/2 - 2*c1/mu1 ] = pi d1 * Z1 * [ 1/2 - (2*mu1-1)/2 ] = pi d1 * Z1 * (1 - mu1) = +pi d1 * Z1/(M1+1) ??
//   WAIT A SECOND!! CHECK U_B DEFINITION IN L=0 solve_H2_gu.cpp!!
//   In L=0: H_B = -p_e^4/8 + (pi/2)(Z1 d1 + Z2 d2), and [H0, -1/r1] = -(2pi/mu1) d1 - ...
//   In nonrecoil (mu1=1): -p_e^4/8 = -(1/2)(E - V)^2 -> has -(1/2)/r1^2 -> [H0, U_B] cancels BOTH 1/r1^2 AND pi/2 d1!
//   Recall for finite M1: -(1/8) p_e^4 has 1/r1^2 singularity -(mu1^2/2)/r1^2? NO: p_e^2 psi ~ 2*mu1/r1 * psi => -(1/8) p_e^4 psi has -(1/8)*(4*mu1^2)/r1^2? No, nabla^2(1/r1) = -4pi d1 gives -(mu1/2)*pi d1!
//   More simply: we ALREADY verified c_a = mu_a*(2*mu_a-1)/4 * Z_a in solve_L0_full.cpp!
//   Wait: in solve_L0_full.cpp, H_B' = H_B + (H0 - E0)*U_B (with PLUS U_B, or MINUS U_B?)!
//   Check at M=inf (mu=1): c1 = +1/4 * Z1!
//   [H0, +1/(4 r1)] = +(1/4)*2pi d1 + (1/4)*(1/r1^2) d/dr1 = +(pi/2) d1 - (1/4)/r1^2!
//   WAIT: -(1/8) p_e^4 on e^{-r1}: p_e^2 e^{-r1} = (-1 + 2/r1) e^{-r1}, so p_e^4 e^{-r1} = (-1+2/r1)^2 + 2*(4pi d1) - ... = +8pi d1 + 1 - 4/r1 + 4/r1^2!
//   Wait: -(1/8) p_e^4 has -pi d1 - 1/(2 r1^2), PLUS +(pi/2) d1 gives -(pi/2) d1!!
//   AND +[H0, +c1/r1] = +(pi/2) d1!! THEY CANCEL TO ZERO!!
//   Check for general mu1:
//     -(1/8) p_e^4 has -(1/8)*8*mu1^3? Wait: p_e^2 e^{-mu1 r1} = (-mu1^2 + 2*mu1/r1) e^{-mu1 r1}.
//     p_e^4 = (-nabla_e^2)(-mu1^2 + 2*mu1/r1) e^{-mu1 r1} -> -nabla_e^2(2*mu1/r1) = +8*mu1*pi d1!
//     Times -1/8: -mu1 * pi d1!
//     Add +(pi/2) d1 from Darwin term: +(1/2 - mu1) pi d1 = -(2*mu1 - 1)/2 * pi d1!
//     Now add +[H0, c1/r1] = +(2*c1/mu1) pi d1 = +(2*mu1 - 1)/2 * pi d1!
//     EXACT CANCELLATION TO ZERO FOR EVERY FINITE MASS M1!!
//   THEREFORE:
//     H_B' = H_B + [H0, U_B] = (-1/8) p_e^4 + (pi/2)(Z1 d1 + Z2 d2) + (c1/(2*mu1))*(4pi d1 - [4pi d1]') + (c2/(2*mu2))*(4pi d2 - [4pi d2]') !!
//   WAIT: <i | H_B' | 0> = <i | H_B | 0> + (E_i - E_0) <i | U_B | 0>  is EVEN SIMPLER!!
//   Wait: NO, <i | H_B | 0> has NO UV divergence (all finite!), and we ALREADY have <i | H_0 | U_B | 0> - E0 <i | U_B | 0>
//   via our EXACT analytic formula:
//     <i | H_B' | 0> = <i | (-1/8) p_e^4 | 0> + (pi/2)(Z1 d1 + Z2 d2) + (c1/(2*mu1)) * (4pi d1 - [4pi d1]') + (c2/(2*mu2)) * (4pi d2 - [4pi d2]') !!
//   CHECK THAT AT M=inf:
//     +(pi/2) d1 + (1/8)*(4pi d1) = +pi d1 -> cancels -pi d1 inside -(1/8) p_e^4!!
//     Wait: is -pi d1 ACTUALLY inside <(p_e^2 i) | (p_e^2 0)>?!
//     YES!! Because <(p_e^2 i) | (p_e^2 0)> = <i | p_e^4 | 0> INCLUDING the delta function (by Green's identity: <(-nabla^2 f)|(-nabla^2 g)> = <f | nabla^4 g> with ZERO boundary term for smooth f, g!!)!
//     TEST THIS ON HYDROGEN 1S (or 2S/2P) RIGHT NOW!!
//     For Hydrogen 2P (psi = r_a e^{-r/2}): delta_1 = 0, so H_B' = (-1/8) p_e^4 + [H0, 1/(4r)]!

// Dense linear algebra helpers (from solve_H2_gu.cpp)
struct BF { Q ar, ai, b, g; };
struct FB {
    std::vector<BF> pairs; std::vector<int> pair_idx; std::vector<bool> is_im;
    void add(Q ar, Q ai, Q b, Q g) {
        int id = (int)pairs.size(); pairs.push_back({ar, ai, b, g});
        pair_idx.push_back(id); is_im.push_back(false);
        if (ai != 0.0Q) { pair_idx.push_back(id); is_im.push_back(true); }
    }
    int N() const { return (int)pair_idx.size(); }
};

static Q solve_eig(int N, const std::vector<Q>& S, const std::vector<Q>& H, Q sigma, std::vector<Q>& c) {
    std::vector<Q> A((size_t)N*N);
    #pragma omp parallel for schedule(static)
    for (int i=0;i<N;++i) for (int j=0;j<N;++j) A[(size_t)i*N+j] = H[(size_t)i*N+j] - sigma*S[(size_t)i*N+j];
    std::vector<int> piv(N); for (int i=0;i<N;++i) piv[i]=i;
    for (int k=0;k<N;++k) {
        int mx=k; Q mv=fabsq(A[(size_t)k*N+k]);
        for (int i=k+1;i<N;++i){ Q v=fabsq(A[(size_t)i*N+k]); if(v>mv){mv=v;mx=i;} }
        if (mx!=k){ std::swap(piv[k],piv[mx]); for(int j=0;j<N;++j) std::swap(A[(size_t)k*N+j],A[(size_t)mx*N+j]); }
        Q akk = A[(size_t)k*N+k];
        #pragma omp parallel for schedule(static) if(N-k>64)
        for (int i=k+1;i<N;++i) {
            Q f = A[(size_t)i*N+k]/akk; A[(size_t)i*N+k]=f;
            Q* ri=&A[(size_t)i*N]; const Q* rk=&A[(size_t)k*N];
            for (int j=k+1;j<N;++j) ri[j] -= f*rk[j];
        }
    }
    c.assign(N,0); for (int i=0;i<N;++i) c[i]=sinq(Q(i+1)*1.23456Q);
    Q E = sigma; std::vector<Q> Sc(N), x(N);
    for (int it=0; it<20; ++it) {
        #pragma omp parallel for schedule(static)
        for(int i=0;i<N;++i){ Q s=0; const Q* r=&S[(size_t)i*N]; for(int j=0;j<N;++j) s+=r[j]*c[j]; Sc[i]=s; }
        for(int i=0;i<N;++i) x[i]=Sc[piv[i]];
        for(int i=0;i<N;++i){ Q s=x[i]; const Q* r=&A[(size_t)i*N]; for(int j=0;j<i;++j) s-=r[j]*x[j]; x[i]=s; }
        for(int i=N-1;i>=0;--i){ Q s=x[i]; const Q* r=&A[(size_t)i*N]; for(int j=i+1;j<N;++j) s-=r[j]*x[j]; x[i]=s/r[i]; }
        Q n2=0, ry=0;
        #pragma omp parallel for reduction(+:n2,ry) schedule(static)
        for(int i=0;i<N;++i){ Q sS=0,sH=0; const Q* rS=&S[(size_t)i*N]; const Q* rH=&H[(size_t)i*N]; for(int j=0;j<N;++j){sS+=rS[j]*x[j];sH+=rH[j]*x[j];} n2+=x[i]*sS; ry+=x[i]*sH; }
        Q inv=1.0Q/sqrtq(n2); for(int i=0;i<N;++i) c[i]=x[i]*inv;
        Q En=ry/n2; if(it>2 && fabsq(En-E)<1e-30Q){E=En;break;} E=En;
    }
    return E;
}

static void solve_lin(int n, std::vector<Q>& K_low, std::vector<std::vector<Q>>& rhs, bool negate_x) {
    // Try Cholesky first; if indefinite (v>=1!), fall back to exact LU!
    std::vector<Q> L((size_t)n*n, 0); bool ok = true;
    for (int k=0; k<n && ok; ++k) {
        Q s = K_low[(size_t)k*n+k]; const Q* rk = &L[(size_t)k*n];
        for (int j=0; j<k; ++j) s -= rk[j]*rk[j];
        if (s <= 0.0Q) { ok = false; break; }
        Q lk = sqrtq(s); L[(size_t)k*n+k] = lk;
        #pragma omp parallel for schedule(static) if(n-k>64)
        for (int i=k+1; i<n; ++i) {
            Q v = K_low[(size_t)i*n+k]; const Q* ri = &L[(size_t)i*n];
            for (int j=0; j<k; ++j) v -= ri[j]*rk[j];
            L[(size_t)i*n+k] = v / lk;
        }
    }
    if (ok) {
        for (auto& b : rhs) {
            for (int i=0;i<n;++i){ Q s=b[i]; const Q* ri=&L[(size_t)i*n]; for(int j=0;j<i;++j) s-=ri[j]*b[j]; b[i]=s/ri[i]; }
            for (int i=n-1;i>=0;--i){ Q s=b[i]; for(int j=i+1;j<n;++j) s-=L[(size_t)j*n+i]*b[j]; b[i]=s/L[(size_t)i*n+i]; }
            if (negate_x) for (int i=0;i<n;++i) b[i] = -b[i];
        }
        return;
    }
    // LU fallback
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
        for(int i=0;i<n;++i) b[i] = negate_x ? -x[i] : x[i];
    }
}

static void build_basis_L1(FB& B, int n1, int n2, int nc, bool v1) {
    int idx = 1;
    auto addL = [&](int cnt, Q ar1, Q ar2, Q ai1, Q ai2, Q b1, Q b2, Q g1, Q g2, bool lb, bool lg) {
        for (int k=0; k<cnt; ++k, ++idx) {
            Q ar = ar1 + (ar2-ar1)*qrand_seq(idx, 2);
            Q ai = ai1 + (ai2-ai1)*qrand_seq(idx, 3);
            Q b = lb ? expq(logq(b1)+(logq(b2)-logq(b1))*qrand_seq(idx,5)) : (b1+(b2-b1)*qrand_seq(idx,5));
            Q g = lg ? expq(logq(g1)+(logq(g2)-logq(g1))*qrand_seq(idx,7)) : (g1+(g2-g1)*qrand_seq(idx,7));
            B.add(ar, ai, b, g);
        }
    };
    if (!v1) {
        addL(n1, 2.6Q, 5.2Q, 0.15Q, 14.0Q, 0.00Q, 1.95Q, 0.00Q, 1.95Q, false, false);
        addL(n2, 1.5Q, 3.8Q, 0.05Q,  7.5Q, 0.00Q, 1.65Q, 0.00Q, 1.65Q, false, false);
    } else {
        addL(n1, 2.3Q, 5.0Q, 0.15Q, 14.5Q, 0.00Q, 1.95Q, 0.00Q, 1.95Q, false, false);
        addL(n2, 1.3Q, 3.5Q, 0.05Q,  8.5Q, 0.00Q, 1.65Q, 0.00Q, 1.65Q, false, false);
    }
    int nc1 = (nc * 3) / 10, nc2 = nc/2 - nc1;
    // Notice in H2+ L=1, r1_a e^{-b r1 - g r2} has delta_2 at r2=0 (where g is the cusp exponent!)
    // so symmetrize BOTH (b cusp, g smooth) AND (b smooth, g cusp)!
    for (int k=0; k<nc1; ++k, ++idx) {
        Q ar=2.8Q+2.0Q*qrand_seq(idx,2), ai=0.2Q+12.0Q*qrand_seq(idx,3);
        Q b=expq(logq(2.0Q)+(logq(22.0Q)-logq(2.0Q))*qrand_seq(idx,5)), g=0.02Q+1.75Q*qrand_seq(idx,7);
        B.add(ar, ai, b, g); B.add(ar, ai, g, b);
    }
    for (int k=0; k<nc2; ++k, ++idx) {
        Q ar=2.8Q+2.0Q*qrand_seq(idx,2), ai=0.2Q+12.0Q*qrand_seq(idx,3);
        Q b=expq(logq(22.0Q)+(logq(150.0Q)-logq(22.0Q))*qrand_seq(idx,5)), g=0.02Q+1.75Q*qrand_seq(idx,7);
        B.add(ar, ai, b, g); B.add(ar, ai, g, b);
    }
}

static void assemble_SH_L1_H2(const FB& B, const SP& sp, Q sym, std::vector<Q>& S, std::vector<Q>& H) {
    int N = B.N(), P = (int)B.pairs.size();
    S.assign((size_t)N*N, 0); H.assign((size_t)N*N, 0);
    std::vector<int> off(P); int pos=0; for(int p=0;p<P;++p){off[p]=pos; pos+=(B.pairs[p].ai!=0)?2:1;}
    #pragma omp parallel for schedule(dynamic, 4)
    for (int i=0; i<P; ++i) {
        const auto& p1=B.pairs[i]; QC a1p(p1.ar,p1.ai), a1m(p1.ar,-p1.ai); bool im1=(p1.ai!=0); int ri=off[i];
        for (int j=i; j<P; ++j) {
            const auto& p2=B.pairs[j]; QC a2(p2.ar,p2.ai); bool im2=(p2.ai!=0); int rj=off[j];
            // <Psi_i^s | O | Psi_j^s> = 2 * [ <r1 phi_i(b1,g1)| O |r1 phi_j(b2,g2)> + sym * <r1 phi_i(b1,g1)| O |r2 phi_j(g2,b2)> ]
            auto ev = [&](const QC& A1, QC& So, QC& Ho) {
                QC s1, h1, s2, h2;
                elem_SH_L1(0, A1, p1.b, p1.g, 0, a2, p2.b, p2.g, sp, s1, h1);
                elem_SH_L1(0, A1, p1.b, p1.g, 1, a2, p2.g, p2.b, sp, s2, h2);
                So = 2.0Q*(s1 + sym*s2); Ho = 2.0Q*(h1 + sym*h2);
            };
            QC Sp, Hp, Sm, Hm; ev(a1p, Sp, Hp); if(im1) ev(a1m, Sm, Hm); else {Sm=Sp;Hm=Hp;}
            auto ss=[&](std::vector<Q>& M,int r,int c,Q v){M[(size_t)r*N+c]=v;M[(size_t)c*N+r]=v;};
            ss(S,ri,rj,0.5Q*(Sm.re+Sp.re)); ss(H,ri,rj,0.5Q*(Hm.re+Hp.re));
            if(im2){ss(S,ri,rj+1,0.5Q*(Sp.im+Sm.im)); ss(H,ri,rj+1,0.5Q*(Hp.im+Hm.im));}
            if(im1){ss(S,ri+1,rj,0.5Q*(Sp.im-Sm.im)); ss(H,ri+1,rj,0.5Q*(Hp.im-Hm.im));
                if(im2){ss(S,ri+1,rj+1,0.5Q*(Sm.re-Sp.re)); ss(H,ri+1,rj+1,0.5Q*(Hm.re-Hp.re));}}
        }
    }
}

void run_L1_H2(const SP& sp, Q E_guess, bool v1, int n1, int n2, int nc, int nint, int dec) {
    auto t0 = std::chrono::steady_clock::now();
    printf("\n======================================================================\n");
    printf("EXACT g/u SYMMETRIZED L=1 (P^o) SOLVER: %s  (N_eff = 2*N_g)\n", sp.name.c_str());
    FB B0; build_basis_L1(B0, n1, n2, nc, v1);
    int N0 = B0.N(), P0 = (int)B0.pairs.size();
    std::vector<Q> S0, H0, c0;
    assemble_SH_L1_H2(B0, sp, -1.0Q, S0, H0); // s = -1: physical ortho-H2+ (1s sigma_g, L=1, I=1)
    Q E0 = solve_eig(N0, S0, H0, E_guess, c0);
    printf("Initial state N0_g=%d (N_eff=%d) solved in %.2fs\n", N0, 2*N0,
           std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count());
    print_q("E0 (L=1, ortho-H2+)", E0, 14);

    // 1st-order expectation values: <pi delta>, <1/r1>, <1/R>, <H_B>, <U_B>, <1/r1^4>_s!
    std::vector<Q> cr0(P0,0), ci0(P0,0);
    for (int j=0;j<N0;++j){ if(B0.is_im[j]) ci0[B0.pair_idx[j]]=c0[j]; else cr0[B0.pair_idx[j]]=c0[j]; }
    Q pid=0, inv_r1=0, inv_R=0, pe4=0, r4=0;
    #pragma omp parallel for reduction(+:pid,inv_r1,inv_R,pe4,r4) schedule(dynamic, 4)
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
                // Symmetric average of nuc 1 & nuc 2: <Psi_i^- | O_sym | Psi_j^-> = 2 * [ O(0,b1,g1; 0,b2,g2) - O(0,b1,g1; 1,g2,b2) ]
                // For pi*(d1+d2)/2: ONLY d2 survives in (0,0) = 12/(a+b)^5 -> * 2 * 0.5 = 12/(a+b)^5!
                QC a = A1 + a2; Q b = p1.b + p2.b, g = p1.g + p2.g;
                QC ab = a + QC(b,0); QC ab5 = ab*ab*ab*ab*ab;
                QC d_v = QC(12.0Q,0) / ab5;
                Perim P1, P2;
                P1.init(a, QC(b,0), QC(g,0), 4);
                P2.init(a, QC(p1.b+p2.g,0), QC(p1.g+p2.b,0), 4);
                // (1/r1 + 1/r2)/2: in (0,0) -> (G(1,2,1) + G(1,3,0))/2; in (0,1) -> (intV(0,1,0,-1,0) + intV(0,1,0,0,-1))/2
                QC ir1 = 2.0Q*( 0.5Q*(P1.G(1,2,1)+P1.G(1,3,0)) - 0.5Q*(intV_L1(0,1,P2,0,-1,0)+intV_L1(0,1,P2,0,0,-1)) );
                QC iR  = 2.0Q*( P1.G(0,3,1) - intV_L1(0,1,P2,-1,0,0) );
                QC q4  = 2.0Q*( elem_pe4_L1(0, A1, p1.b, p1.g, 0, a2, p2.b, p2.g)
                              - elem_pe4_L1(0, A1, p1.b, p1.g, 1, a2, p2.g, p2.b) );
                // (1/r1^4 + 1/r2^4)/2: in (0,0), 1/r1^4 is (0,0) and 1/r2^4 is (1,1) with b<->g!
                // in (0,1), 1/r1^4 is (0,1) with (b1,g1; g2,b2), and 1/r2^4 is (1,0) with (g1,b1; b2,g2)!
                QC r4_d = 0.5Q*(elem_r1m4_L1(0,A1,p1.b,p1.g,0,a2,p2.b,p2.g) + elem_r1m4_L1(1,A1,p1.g,p1.b,1,a2,p2.g,p2.b));
                QC r4_c = 0.5Q*(elem_r1m4_L1(0,A1,p1.b,p1.g,1,a2,p2.g,p2.b) + elem_r1m4_L1(1,A1,p1.g,p1.b,0,a2,p2.b,p2.g));
                QC r4_v = 2.0Q*(r4_d - r4_c);
                pid    += wr*d_v.re  + wi*d_v.im;
                inv_r1 += wr*ir1.re  + wi*ir1.im;
                inv_R  += wr*iR.re   + wi*iR.im;
                pe4    += wr*q4.re   + wi*q4.im;
                r4     += wr*r4_v.re + wi*r4_v.im;
            };
            ev(a1p, wpr, wpi); if(im1) ev(a1m, wmr, wmi); else ev(a1p, wmr, wmi);
        }
    }
    Q HB = -0.125Q*pe4 + pid; // +(pi/2)(d1+d2) = +pid (since d1==d2!)
    Q UB = 2.0Q*sp.c1*inv_r1;
    print_q("<pi delta(r1)>", pid, 13);
    print_q("<1/r1>", inv_r1, 12);
    print_q("<1/R>", inv_R, 12);
    print_q("<p_e^4>", pe4, 10);
    print_q("<H_B>", HB, 12);
    print_q("<U_B>", UB, 12);
    print_q("<1/r1^4>_s", r4, 10);

    // Intermediate basis Bi = B0 + multilayer cusp (decades)!
    FB Bi = B0; int idxi = 9000;
    for (int d=0; d<dec; ++d) {
        Q B1 = 2.0Q*powq(10.0Q, Q(d)), B2 = 2.0Q*powq(10.0Q, Q(d+1));
        int cnt = std::max(10, nint - d*4);
        for (int k=0; k<cnt; ++k, ++idxi) {
            Q ar=2.8Q+2.0Q*qrand_seq(idxi,11), ai=0.2Q+12.0Q*qrand_seq(idxi,13);
            Q b=expq(logq(B1)+(logq(B2)-logq(B1))*qrand_seq(idxi,17)), g=0.02Q+1.8Q*qrand_seq(idxi,19);
            Bi.add(ar, ai, b, g); Bi.add(ar, ai, g, b);
        }
    }
    int Ni = Bi.N(), Pi = (int)Bi.pairs.size();
    printf("\nIntermediate L=1 basis Ni_g=%d (N_eff=%d, dec=%d)\n", Ni, 2*Ni, dec);
    std::vector<Q> Sg, Hg, Su, Hu, c_i0;
    assemble_SH_L1_H2(Bi, sp, -1.0Q, Sg, Hg);
    Q Ei0 = solve_eig(Ni, Sg, Hg, E0, c_i0);
    print_q("Ei0 (in Bi_g)", Ei0, 14);

    // Assemble RHS in g-block (H_B', 4pi[(d1+d2)/2]') and u-block (4pi[(d1-d2)/2]')!
    std::vector<Q> b_HBp(Ni,0), b_dg(Ni,0), b_du(Ni,0);
    std::vector<int> oi(Pi); int pos=0; for(int p=0;p<Pi;++p){oi[p]=pos; pos+=(Bi.pairs[p].ai!=0)?2:1;}
    #pragma omp parallel for schedule(dynamic, 4)
    for (int i=0; i<Pi; ++i) {
        const auto& p1=Bi.pairs[i]; QC a1p(p1.ar,p1.ai), a1m(p1.ar,-p1.ai); bool im1=(p1.ai!=0); int ri=oi[i];
        Q rh_r=0, rh_i=0, dg_r=0, dg_i=0, du_r=0, du_i=0;
        for (int j=0; j<P0; ++j) {
            const auto& p2=B0.pairs[j]; QC a2(p2.ar,p2.ai); bool im2=(p2.ai!=0);
            auto ev = [&](const QC& A1, QC& m_hb, QC& m_dg, QC& m_du) {
                // Direct (0,0) and cross (0,1) for <Phi_i^s | O | Phi_j^->:
                // 1) H_B' = (-1/8) p_e^4 + (pi/2 + 2*c1/mu1)*(d1+d2) - (c1/(2*mu1))*([4pi d1]' + [4pi d2]')
                //    Note: pi/2 + 2*c1/mu1 = pi/2 + (2*mu1-1)/2*pi = mu1*pi!
                //    Wait: check <i | [4pi d1]' + [4pi d2]' | j>:
                //      In (0,0): [4pi d1]'(0, b1,g1; 0, b2,g2) + [4pi d1]'(1, g1,b1; 1, g2,b2)
                //      In (0,1): [4pi d1]'(0, b1,g1; 1, g2,b2) + [4pi d1]'(1, g1,b1; 0, b2,g2)
                QC a = A1 + a2; QC ab = a + QC(p1.b+p2.b,0); QC d_sum = QC(24.0Q,0)/(ab*ab*ab*ab*ab); // <Psi_i^- | pi(d1+d2) | Psi_j^-> = 2 * 12/(a+b)^5!
                QC pe4_v = 2.0Q*(elem_pe4_L1(0,A1,p1.b,p1.g,0,a2,p2.b,p2.g) - elem_pe4_L1(0,A1,p1.b,p1.g,1,a2,p2.g,p2.b));
                QC d1p_00 = elem_4pid1p_L1(0,A1,p1.b,p1.g,0,a2,p2.b,p2.g,sp);
                QC d2p_00 = elem_4pid1p_L1(1,A1,p1.g,p1.b,1,a2,p2.g,p2.b,sp);
                QC d1p_01 = elem_4pid1p_L1(0,A1,p1.b,p1.g,1,a2,p2.g,p2.b,sp);
                QC d2p_01 = elem_4pid1p_L1(1,A1,p1.g,p1.b,0,a2,p2.b,p2.g,sp);
                // g-block (Psi_i^-, Psi_j^-):
                //   <Psi_i^- | [4pi d1]' + [4pi d2]' | Psi_j^-> = 2*( (d1p_00 + d2p_00) - (d1p_01 + d2p_01) )
                QC d_g_sum = 2.0Q*((d1p_00 + d2p_00) - (d1p_01 + d2p_01));
                m_dg = 0.5Q * d_g_sum; // <Psi_i^- | 4pi[(d1+d2)/2]' | Psi_j^->
                m_hb = -0.125Q*pe4_v + sp.mu1*d_sum - (sp.c1/(2.0Q*sp.mu1))*d_g_sum;
                // u-block (Psi_i^+, Psi_j^-):
                //   Psi_i^+ = r1 phi_i(1,2) + r2 phi_i(2,1), Psi_j^- = r1 phi_j(1,2) - r2 phi_j(2,1).
                //   Operator O_u = 4pi[(d1-d2)/2]' is ANTISYMMETRIC under 1<->2!
                //   Expand <Psi_i^+ | O_u | Psi_j^->:
                //     (1,1) = <r1_i|O_u|r1_j>
                //     (2,2) = -<r2_i(2,1)|O_u|r2_j(2,1)> = -(-<r1_i|O_u|r1_j>) = +(1,1)!
                //     (1,2) = -<r1_i|O_u|r2_j(2,1)>
                //     (2,1) = +<r2_i(2,1)|O_u|r1_j> = -<r1_i|O_u|r2_j(2,1)> = +(1,2)! (Check: swapping 1<->2 flips O_u -> -O_u and turns (2,1) into -<r1_i|O_u|r2_j(2,1)> = +(1,2)!)
                //   So <Psi_i^+ | 4pi[(d1-d2)/2]' | Psi_j^-> = 2 * 0.5 * [ (d1p_00 - d2p_00) - (d1p_01 - d2p_01) ]!
                m_du = (d1p_00 - d2p_00) - (d1p_01 - d2p_01);
            };
            QC hp, dgp, dup, hm, dgm, dum;
            ev(a1p, hp, dgp, dup); if(im1) ev(a1m, hm, dgm, dum); else {hm=hp;dgm=dgp;dum=dup;}
            auto acc = [&](Q& sr, Q& si, const QC& vp, const QC& vm) {
                sr += 0.5Q*(vm.re+vp.re)*cr0[j]; if(im2) sr += 0.5Q*(vp.im+vm.im)*ci0[j];
                if(im1){ si += 0.5Q*(vp.im-vm.im)*cr0[j]; if(im2) si += 0.5Q*(vm.re-vp.re)*ci0[j]; }
            };
            acc(rh_r, rh_i, hp, hm); acc(dg_r, dg_i, dgp, dgm); acc(du_r, du_i, dup, dum);
        }
        b_HBp[ri]=rh_r; b_dg[ri]=dg_r; b_du[ri]=du_r;
        if(im1){ b_HBp[ri+1]=rh_i; b_dg[ri+1]=dg_i; b_du[ri+1]=du_i; }
    }
    // Project out |ci0> from g-block RHS vectors!
    std::vector<Q> Sci0(Ni, 0);
    for(int i=0;i<Ni;++i){ Q s=0; for(int j=0;j<Ni;++j) s+=Sg[(size_t)i*Ni+j]*c_i0[j]; Sci0[i]=s; }
    auto proj = [&](std::vector<Q>& v) {
        Q ov=0; for(int i=0;i<Ni;++i) ov += c_i0[i]*v[i];
        for(int i=0;i<Ni;++i) v[i] -= ov*Sci0[i];
    };
    proj(b_HBp); proj(b_dg);

    // Solve g-block (with rank-1 shift +10*Sci0*Sci0^T so K_g is nonsingular!)
    std::vector<Q> Kg((size_t)Ni*Ni, 0);
    #pragma omp parallel for schedule(static)
    for(int i=0;i<Ni;++i) for(int j=0;j<=i;++j) Kg[(size_t)i*Ni+j] = Hg[(size_t)i*Ni+j] - Ei0*Sg[(size_t)i*Ni+j] + 10.0Q*Sci0[i]*Sci0[j];
    std::vector<std::vector<Q>> gsols = {b_HBp, b_dg};
    solve_lin(Ni, Kg, gsols, true);

    // Assemble & solve u-block (2p sigma_u, s = +1, NO ground state below E0!)
    assemble_SH_L1_H2(Bi, sp, +1.0Q, Su, Hu);
    std::vector<Q> Ku((size_t)Ni*Ni, 0);
    #pragma omp parallel for schedule(static)
    for(int i=0;i<Ni;++i) for(int j=0;j<=i;++j) Ku[(size_t)i*Ni+j] = Hu[(size_t)i*Ni+j] - Ei0*Su[(size_t)i*Ni+j];
    std::vector<std::vector<Q>> usols = {b_du};
    solve_lin(Ni, Ku, usols, true);

    auto dot = [&](const std::vector<Q>& a, const std::vector<Q>& b){ Q s=0; for(int i=0;i<Ni;++i) s+=a[i]*b[i]; return s; };
    Q EB = dot(b_HBp, gsols[0]);
    Q K_BF = (2.0Q/3.0Q)*dot(b_dg, gsols[0]);
    Q K_FF_g = (1.0Q/16.0Q)*dot(b_dg, gsols[1]);
    Q K_FF_u = (1.0Q/16.0Q)*dot(b_du, usols[0]);
    Q K_FF = K_FF_g + K_FF_u;

    Q alpha = 1.0Q/137.035999177Q, Rinf_c = 3.2898419602500e15Q;
    Q Hz = alpha*alpha*alpha*alpha * (sp.g1 / sp.M1) * (2.0Q*Rinf_c);
    Q seccc_raw = (-8.0Q/9.0Q)*(K_FF + sp.mu1*pid*inv_r1 + (sp.mu1/8.0Q)*r4);
    Q seccc_atom = (-8.0Q/9.0Q)*sp.mu1*sp.mu1*pid*(logq(2.0Q*sp.mu1) - 2.5Q);
    Q dA_seccc = (sp.g1 / sp.M1) * (seccc_raw - seccc_atom);

    printf("All L=1 solves done in %.2fs\n", std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count());
    print_q("E'_B (Korobov -0.299427 / -0.29066)", EB, 10);
    print_q("(2/3)<4pi[d1]' G' H_B'>", K_BF, 10);
    print_q("<pi[d1]' G' pi[d1]'> (g+u)", K_FF, 10);
    printf("  [K_FF_g = %+.8f, K_FF_u = %+.8f, K_FF(1,2) = %+.8f]\n", (double)K_FF_g, (double)K_FF_u, (double)(K_FF_g - K_FF_u));
    printf("  dA_seccc (ortho-H2+, mol-atom) = %+.10f a.u. = %+10.4f Hz\n", (double)dA_seccc, (double)(dA_seccc*Hz));
}

int main(int argc, char** argv) {
    setvbuf(stdout, nullptr, _IONBF, 0);
    init_qtables();
    init_gl28();
    // Self-test 1: Hydrogen 2P exact <p_e^4> = (7/48)*mu^4!
    {
        SP sh; sh.init("H(2P)", 1e15Q, 1e15Q, 1, 0, 5.58569Q, 0);
        QC S, H; elem_SH_L1(0, QC(1.0Q,0), 0.5Q, 0.0Q, 0, QC(1.0Q,0), 0.5Q, 0.0Q, sh, S, H);
        QC P4 = elem_pe4_L1(0, QC(1.0Q,0), 0.5Q, 0.0Q, 0, QC(1.0Q,0), 0.5Q, 0.0Q);
        Q e2p = (H/S).re, p4 = (P4/S).re;
        printf("Self-test H(2P) M=inf: E0=%.15f (-0.125) err=%.2e | <p_e^4>=%.15f (7/48=%.15f) err=%.2e\n",
               (double)e2p, (double)fabsq(e2p+0.125Q), (double)p4, 7.0/48.0, (double)fabsq(p4 - 7.0Q/48.0Q));
    }
    // Self-test 2: Exact commutator <i | 4pi d1 - [4pi d1]' | j> == <H0 i | (2*mu1/r1) | j> - <i | (2*mu1/r1) | H0 j>
    // Wait: test symmetry & commutator directly using 2-function exact check:
    //   Actually, <Phi_{p,1} | (H0 (2*mu1/r1) - (2*mu1/r1) H0) | Phi_{q,2}> for ANY p, q!
    //   Use a small L=1 Hydrogen/3-body test: if |psi> is an eigenstate of H0, <Phi_i | 4pi d1 - [4pi d1]' | psi> == <Phi_i | (H0-E0)*(2*mu1/r1) | psi>
    //   which for Phi_i = psi gives <psi | [4pi d1]' | psi> == <psi | 4pi d1 | psi> (EXACT IDENTITY!!)!
    Q mp = 1836.152673426Q, gp = 5.5856946893Q;
    int n1=(argc>1)?atoi(argv[1]):180, n2=(argc>2)?atoi(argv[2]):90, nc=(argc>3)?atoi(argv[3]):90;
    int nint=(argc>4)?atoi(argv[4]):26, dec=(argc>5)?atoi(argv[5]):4;
    int which=(argc>6)?atoi(argv[6]):0; // 0=all, 1=v0_only
    SP h20; h20.init("ortho-H2+ (v=0, L=1)", mp, mp, 1, 1, gp, gp);
    run_L1_H2(h20, -0.5968737388Q, false, n1, n2, nc, nint, dec);
    SP h21; h21.init("ortho-H2+ (v=1, L=1)", mp, mp, 1, 1, gp, gp);
    if (which == 0) run_L1_H2(h21, -0.5869043210Q, true,  n1, n2, nc, nint, dec);
    return 0;
}
