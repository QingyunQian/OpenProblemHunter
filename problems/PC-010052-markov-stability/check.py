"""Integer checks for PC-10052. Python 3.8+ standard library, assertions on."""
from math import comb, factorial
from fractions import Fraction
from itertools import product


def apply(v, L, a, b):
    # L H in the basis of uniform averages over weight-j words, plus
    # L a P_0 and L b P_L. This basis is orthogonal but not normalized.
    y = [0] * (L+1)
    for j in range(L+1):
        if j:
            y[j-1] += j*v[j]
        if j < L:
            y[j+1] += (L-j)*v[j]
    y[0] += L*a*v[0]
    y[-1] += L*b*v[-1]
    return y


def traces(L, a, b, last):
    out = [0]*(last+1)
    for j in range(L+1):
        v = [int(i == j) for i in range(L+1)]
        for k in range(last+1):
            out[k] += v[j]
            v = apply(v, L, a, b)
    return out


def test(L):
    d, first = L+1, 2*L+4
    last = first+6
    moments = {pair: traces(L, *pair, last)
               for pair in product((-1,0,1), repeat=2)}
    for k in range(2,last+1):
        num = sum(moments[a,b][k] - moments[a,0][k] - moments[0,b][k]
                  + moments[0,0][k] for a,b in product((-1,1), repeat=2))
        m = Fraction(num, 4*d*L**k)
        if k < first or k % 2:
            assert m == 0
        else:
            assert 0 < m <= 2**k
        if k == first:
            leading = m / (k*(k-1))
            assert leading == Fraction(factorial(L)**2, d*(first-1)*L**(2*L))

    # Exact spectral transfer check. The vectors for distinct eigenvalues
    # span the space. Reversal must have eigenvalue (-1)^r on vector r.
    for r in range(d):
        v = [sum((-1)**i*comb(r,i)*comb(L-r,j-i)
                 for i in range(max(0,j-(L-r)),min(r,j)+1)) for j in range(d)]
        assert v[0] == 1
        assert apply(v, L, 0, 0) == [(L-2*r)*x for x in v]
        assert v[::-1] == [(-1)**r*x for x in v]
    print("d =",d,"first degree =",first,"coefficient =",leading,
          "transfer eigenvectors =",d)


if __name__ == "__main__":
    for length in (*range(1,11),15,23,31):
        test(length)
    print("Integer moment and spectral checks passed.")
