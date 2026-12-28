"""Finite arithmetic checks for the two-rank estimate. Python 3.10+, no dependencies."""
from fractions import Fraction as Q
from math import comb, factorial, prod

# T_d(1-2x) by recurrence. Compare with the exact endpoint derivative formula.
def coefficients():
    a, b = [1], [1, -2]
    n = 0
    for d in range(193):
        top = 1
        for s, v in enumerate(a):
            if s:
                top *= -4*(d*d - (s-1)**2)
            assert len(a) == d+1 and v*factorial(2*s) == top
            n += 1
        c = [0]*(len(b)+1)
        for s,v in enumerate(b):
            c[s] += 2*v
            c[s+1] -= 4*v
        for s,v in enumerate(a):
            c[s] -= v
        a,b = b,c
    print("Chebyshev coefficients checked:", n)

# A non-diagonal two-query circuit with a 2-dimensional witness, for all
# subsets of one fixed basis in dimension 16. Hadamards before and after
# the first query and a final Hadamard, then a four-dimensional accepting space.
# Keep integer numerators and sum the normalized trace filter by rank.
def circuit():
    N = 16
    H = [[1-2*(bin(i & j).count('1')%2) for j in range(N)] for i in range(N)]
    by_rank = [0]*(N+1)
    # Two reflection calls, matrix elements have denominator N^(3/2).
    # Each H applied here contributes an implicit 1/sqrt(N).
    for mask in range(1<<N):
        sig = [1-2*((mask>>i)&1) for i in range(N)]
        col = [sum(x*y for x,y in zip(row,sig)) for row in H]
        z = [[sum(row[j]*sig[j]*col[j^k] for j in range(N))
              for row in H[:4]] for k in (0,5)]
        a = sum(t*t for t in z[0])
        b = sum(x*y for x,y in zip(*z))
        c = sum(t*t for t in z[1])
        d = N**3
        # M=[[a,b],[b,c]]/d. Check 0 <= M <= I exactly.
        assert 0<=a<=d and 0<=c<=d and a*c>=b*b and (d-a)*(d-c)>=b*b
        # H_3(M) = 3 M^2 - 2 M^3 is a majority filter.
        tr = 3*d*(a*a+2*b*b+c*c)-2*(a**3+c**3+3*b*b*(a+c))
        assert 0<=tr<=2*d**3
        by_rank[mask.bit_count()] += tr
    # Expand sum_j by_rank[j] t^j (1-t)^(N-j) in the monomial basis.
    # The trace-filter degree 2*2*3 forces all terms above degree 12 to vanish.
    cf = [sum((-1)**(s-j)*comb(N-j,s-j)*by_rank[j]
              for j in range(s+1)) for s in range(N+1)]
    assert any(cf[1:]) and not any(cf[13:])
    for i in range(37):
        t = Q(i,36)
        v = sum(y*t**s for s,y in enumerate(cf))
        assert v == sum(y*t**j*(1-t)**(N-j) for j,y in enumerate(by_rank))
        assert 0<=v<=2*d**3
    print("Two-query subsets checked:", 1<<N, "actual degree:",
          max(j for j,x in enumerate(cf) if x), "bound:",12)

def estimates():
    for L in range(1,81):
        # Evaluate at 3r from nodes ir/(2L).
        weights = [prod(Q(6*L-j,i-j) for j in range(L+1) if i!=j)
                   for i in range(L+1)]
        assert sum(weights)==1
        assert sum(a*i**L for i,a in enumerate(weights))==(6*L)**L
        assert sum(map(abs,weights))*factorial(L) <= (12*L)**L
        assert Q(1+4*36**L,2**(24*L)) < Q(1,2**L)
    print("Interpolation degrees checked:",80)
    # Use pi < 22/7, e < 3 and log 2 < 1.
    c=Q(1,2**36)
    assert 12*c < Q(1,8*12)
    assert 2*257*12*Q(22,7)*8 < 200000
    assert 27*(200000*c)**2 < Q(1,2**30)
    assert 1/(32**2*768*c*c)>100
    assert 24*c<Q(1,12)
    print("Rational bounds on constants passed.")

if __name__=="__main__":
    assert __debug__, "Enable assertions"
    coefficients()
    circuit()
    estimates()
