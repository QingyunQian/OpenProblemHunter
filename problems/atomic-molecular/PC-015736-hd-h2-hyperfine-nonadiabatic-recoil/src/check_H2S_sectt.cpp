#include <cstdio>
#include <cmath>
#include <vector>
#include <quadmath.h>
#include "qintegrals.hpp"

static void solve_chol(int n, std::vector<Q>& A, std::vector<Q>& b) {
    std::vector<Q> L((size_t)n*n, 0);
    for (int i=0; i<n; ++i) {
        for (int j=0; j<=i; ++j) {
            Q s = A[(size_t)i*n+j];
            for (int k=0; k<j; ++k) s -= L[(size_t)i*n+k]*L[(size_t)j*n+k];
            L[(size_t)i*n+j] = (i==j) ? sqrtq(s) : s / L[(size_t)j*n+j];
        }
    }
    for (int i=0; i<n; ++i) { Q s=b[i]; for (int k=0; k<i; ++k) s-=L[(size_t)i*n+k]*b[k]; b[i]=s/L[(size_t)i*n+i]; }
    for (int i=n-1; i>=0; --i) { Q s=b[i]; for (int k=i+1; k<n; ++k) s-=L[(size_t)k*n+i]*b[k]; b[i]=s/L[(size_t)i*n+i]; }
}

int main() {
    int M = 40;
    std::vector<Q> bs(M);
    for (int i=0; i<M; ++i) bs[i] = 0.08Q * powq(1.28Q, (Q)i);
    // Regularized operator: D'_{ab} psi_0 = -(1/3) (3 rhat_a rhat_b - delta_ab) / r^2 * psi_0'(r) !
    // Check 1S: R_1S(r) = 2 e^{-r} => R'_1S(r) = -2 e^{-r} => -(1/3) R'_1S(r)/r^2 = +(2/3) e^{-r}/r^2
    //   RHS_i = 6 * int_0^inf r^2 * (2/3) e^{-r}/r^2 * (r^2 e^{-b_i r}) dr = 4 * int_0^inf r^2 e^{-(b_i+1)r} dr = 8 / (b_i+1)^3!
    // Check 2S: R_2S(r) = (1/sqrt(2)) (1 - r/2) e^{-r/2}
    //   R'_2S(r) = (1/sqrt(2)) (-1 + r/4) e^{-r/2} => -(1/3) R'_2S/r^2 = (1/(3 sqrt(2))) (1 - r/4) e^{-r/2}/r^2
    //   RHS_i = 6 * int_0^inf (1/(3 sqrt(2))) (1 - r/4) r^2 e^{-(b_i+0.5)r} dr
    //         = sqrt(2) * [ 2/(b_i+0.5)^3 - (1/4)*6/(b_i+0.5)^4 ]!
    auto solve_nS = [&](int n) -> Q {
        Q E0 = -0.5Q / ((Q)n * (Q)n);
        std::vector<Q> K((size_t)M*M, 0), rhs(M, 0);
        for (int i=0; i<M; ++i) {
            Q bi = bs[i];
            if (n == 1) {
                Q s = bi + 1.0Q;
                rhs[i] = 8.0Q / (s*s*s);
            } else {
                Q s = bi + 0.5Q;
                rhs[i] = sqrtq(2.0Q) * (2.0Q/(s*s*s) - 1.5Q/(s*s*s*s));
            }
            for (int j=0; j<=i; ++j) {
                Q s = bi + bs[j];
                Q Sij = 4320.0Q / powq(s, 7.0Q);
                Q Hij = 2160.0Q * bi * bs[j] / powq(s, 7.0Q) - 720.0Q / powq(s, 6.0Q);
                K[(size_t)i*M+j] = Hij - E0 * Sij;
            }
        }
        std::vector<Q> sol = rhs;
        solve_chol(M, K, sol);
        Q val = 0; for (int i=0; i<M; ++i) val -= rhs[i]*sol[i];
        return val;
    };
    Q K1 = solve_nS(1), K2 = solve_nS(2);
    printf("H(1S) <D' G D'> = %.12f (exact -4/9 = %.12f)\n", (double)K1, -4.0/9.0);
    printf("H(2S) <D' G D'> = %.12f (8*K2 = %.12f)\n", (double)K2, (double)(8.0Q*K2));
    // Also check exact <1/r^4>_s for 2S:
    //   R_2S^2 * r^2 / r^4 = (1/2) (1 - r + r^2/4) e^{-r} / r^2
    //   int_eps^inf e^{-r}/r^2 = 1/eps + ln(eps) + gamma - 1
    //   -int_eps^inf e^{-r}/r  = +ln(eps) + gamma
    //   +(1/4) int_0^inf e^{-r} = +1/4
    //   Sum = (1/2) [ 1/eps + 2 ln(eps) + 2 gamma - 3/4 ] = (1/8) [ 4/eps + 8 ln(eps) + 8 gamma - 3 ]!
    //   WAIT A SECOND!! FOR 2S, <1/r^4>_s = -3/8 (so 8 * <1/r^4>_{s,2S} = -3),
    //   AND FOR 1S, <1/r^4>_s = 8*(ln(2) - 1)!
    //   WAIT: what about the extra finite piece from -mu <Q D'>?!
    //   For 2S: -(1/3) int_eps^inf (1/r) d(psi^2)/dr dr:
    //   psi_2S^2 = (1/8)(1 - r + r^2/4) e^{-r} * 4 = (1/2)(1 - r + r^2/4) e^{-r}
    //   psi_2S^2 / r |_eps = (1/2)(1/eps - 1) - wait: the finite boundary term -1/2 at r=eps is NONZERO!
    //   For 1S: psi_1S^2 / r |_eps = 4(1/eps - 2)! Notice BOTH have d(psi^2)/dr|_0 = -2 psi(0)^2 = -2 mu <4pi delta> -> cancels!
    //   Let's check!
    Q ours = (1.0Q/48.0Q) * ( (8.0Q*K2 - K1) - (5.0Q/3.0Q)*(-3.0Q - 8.0Q*(logq(2.0Q) - 1.0Q)) );
    Q pyp67 = -(5.0Q/18.0Q) * (51.0Q/80.0Q - logq(2.0Q));
    printf("8*E_secLB(2S) - E_secLB(1S):\n");
    printf("  OUR formula (1/48)[<D'GD'> - (5/3)<r^-4>_s] = %.12f\n", (double)ours);
    printf("  HMP26 Eq.(67) -(5/18)(51/80 - ln 2)         = %.12f\n", (double)pyp67);
    printf("  DIFFERENCE                                  = %.3e\n", (double)fabsq(ours - pyp67));
    return 0;
}
