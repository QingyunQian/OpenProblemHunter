#!/usr/bin/env python3
"""Exact unit tests for scoring conventions. Does not read or certify molecular inputs."""
from fractions import Fraction
from math import isqrt

def exact_rational_inverse(mat: list[list[Fraction]]) -> list[list[Fraction]]:
    """Exact Gauss-Jordan matrix inverse over Q."""
    n = len(mat)
    aug = [row[:] + [Fraction(1 if i == j else 0) for j in range(n)] for i, row in enumerate(mat)]
    for col in range(n):
        piv = next(r for r in range(col, n) if aug[r][col] != 0)
        aug[col], aug[piv] = aug[piv], aug[col]
        p = aug[col][col]
        aug[col] = [x / p for x in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != 0:
                fac = aug[r][col]
                aug[r] = [aug[r][c] - fac * aug[col][c] for c in range(2 * n)]
    return [row[n:] for row in aug]


def verify_exact_signed_cayley() -> None:
    """Verify U = S (Q I - K)(Q I + K)^{-1} satisfies U^T U == I over Q."""
    n = 4
    Q = 17
    s_vec = [1, -1, 1, 1]
    K_int = [
        [0, 3, -5, 2],
        [-3, 0, 7, -4],
        [5, -7, 0, 6],
        [-2, 4, -6, 0],
    ]
    A = [[Fraction(Q if i == j else 0) + Fraction(K_int[i][j]) for j in range(n)] for i in range(n)]
    B = [[Fraction(Q if i == j else 0) - Fraction(K_int[i][j]) for j in range(n)] for i in range(n)]
    A_inv = exact_rational_inverse(A)
    # U = S * B * A_inv
    U = [
        [Fraction(s_vec[i]) * sum(B[i][k] * A_inv[k][j] for k in range(n)) for j in range(n)]
        for i in range(n)
    ]
    # Exact U^T U == I
    for i in range(n):
        for j in range(n):
            dot = sum(U[k][i] * U[k][j] for k in range(n))
            assert dot == Fraction(1 if i == j else 0), f"Non-orthogonal at ({i},{j}): {dot}"
    print("Signed Cayley: exact U^T U = I over Q for N=4, Q=17")


def c_frag(N: int, r_m: int, nnz_alpha: int, nnz_diag: int, nnz_off: int, has_givens: bool = True) -> int:
    g_nr = r_m * N - r_m * (r_m + 1) // 2
    c_giv = 0 if not has_givens else 2 * min(N * (N - 1) // 2, 2 * g_nr)
    return c_giv + 4 * nnz_off + nnz_diag + 2 * nnz_alpha



def fragment(n, alpha, beta, rotated):
    # Sparse exact coefficients with beta stored once in the upper triangle.
    assert all(0 <= i < n and a for i,a in alpha.items())
    assert all(0 <= i <= j < n and b for (i,j),b in beta.items())
    support = set(alpha) | {i for ij in beta for i in ij}
    if not support:
        raise ValueError("empty fragment")
    d = sum(i == j for i,j in beta)
    return c_frag(n, len(support), len(alpha), d, len(beta)-d, rotated)


def steps(t, delta, eps, coeff):
    t,delta,eps,coeff = map(Fraction, (t,delta,eps,coeff))
    t = abs(t)
    assert delta>0 and eps>=0 and coeff>=0
    if t*eps >= delta:
        raise ValueError("strict error budget exhausted")
    x=coeff*t**3/(delta-t*eps)
    m=isqrt(x.numerator//x.denominator)
    r=max(1, m+int(m*m<x))
    assert x<=r*r and (r==1 or (r-1)**2<x)
    return r


def interval(t, delta, eps, coeff):
    assert eps[0]<=eps[1] and coeff[0]<=coeff[1]
    if abs(t)*eps[0]>=delta:
        return "reject"
    if abs(t)*eps[1]>=delta:
        return "undecided"
    a,b=[steps(t,delta,eps[i],coeff[i]) for i in (0,1)]
    return a if a==b else "undecided"


if __name__ == "__main__":
    verify_exact_signed_cayley()
    F=Fraction
    # Identity basis with one alpha, one diagonal and one off-diagonal.
    assert fragment(8,{1:1},{(1,1):2,(1,3):-2},False)==7
    assert fragment(8,{1:1},{},True)==30
    assert c_frag(36,36,0,36,630)==3816
    try:
        fragment(2,{},{},False)
    except ValueError:
        pass
    else:
        raise AssertionError("empty support")
    print("Z, ZZ, support and Givens costs passed. N=36 dense beta only: 3816")
    # Tail norm bound 3, fragment half-range 2, B1=6.
    A=(F(3,6)+F(2,12))*6
    assert A==4
    assert steps(-2,3,1,A)==6 and steps(2,3,1,A)==6
    assert steps(1,F(16,10000),0,0)==1
    assert steps(1,1,0,4)==2 and steps(1,1,0,4+F(1,10**80))==3
    assert interval(1,1,(0,0),(4,4+F(1,10**80)))=="undecided"
    assert interval(2,1,(F(1,2),1),(0,0))=="reject"
    assert interval(2,1,(0,F(1,2)),(0,0))=="undecided"
    assert interval(1,1,(0,0),(3,4))==2
    print("Nonunit signed times, minimum step, strict budget and interval ceilings passed")
    costs=[7,30]
    assert steps(2,3,1,A)*(2*sum(costs)-costs[-1])==264
    print("Synthetic two-fragment score: 6 * (2 * 7 + 30) = 264")
    print("No molecular score, optimization or leaderboard replay.")
