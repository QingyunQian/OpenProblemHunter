"""Finite controls for PC-90200. Only Python integers and rational arithmetic."""
from fractions import Fraction as Q
from itertools import product


def check(condition):
    if not condition:
        raise ArithmeticError("failed finite control")


def t(K):
    return 3*(K-1)/(2*(K+1))


def scalar():
    # Test every endpoint table, without using a likelihood-ratio cutoff.
    tests = 0
    for c in map(Q, [0, '1/2', 1, 2, 3, '39/10', 4]):
        for r in map(Q, [0, '1/101', '1/4', '1/2', '3/4', '99/100', 1]):
            p, q = (1+r)/2, (1-r)/2
            law = [p**j * q**(3-j) for j in [m.bit_count() for m in range(8)]]
            upper = t(1+c)*r*(1-r*r/3)
            best = 0
            for mask in range(256):
                a = 1+c*sum(law[i] for i in range(8) if (mask>>i)&1)
                b = 1+c*sum(law[7-i] for i in range(8) if (mask>>i)&1)
                best = max(best, abs(a-b)/(a+b))
                tests += 1
            check(best == upper)
            x = r*r
            check((3-x)*(8+c+3*c*x)-2*(2+c)*(3+x) == 3*(1-x)*(4-c*(1-x)))
    print('three-sign endpoint tests', tests, 'all maxima attained')


def entry_matrix(f):
    return [[f(i, j) for j in range(16)] for i in range(16)]


def pt(A):
    return entry_matrix(lambda i,j: A[(i & 14)+(j & 1)][(j & 14)+(i & 1)])


def partial(A, bit):
    ids = [i for i in range(16) if not i & bit]
    return [[A[i][j]+A[i+bit][j+bit] for j in ids] for i in ids]


def diagonal_check(A, diag):
    check(all(x == (diag[i] if i == j else 0)
              for i, row in enumerate(A) for j, x in enumerate(row)))


def eigen(A, v, lam):
    check(any(v))
    check(all(sum(x*y for x, y in zip(row,v)) == lam*z for row, z in zip(A,v)))


def pauli_check():
    # X^4 maps j to 15-j. Y^4 adds (-1)^(weight j) to this flip.
    # The 8 disjoint complementary pairs each have symmetric and
    # antisymmetric eigenvectors, giving an explicit full basis.
    for a in (Q(49,100), Q(1,2)):
        def G(i, j):
            sign = (-1)**j.bit_count()
            return (1+a*sign)*(i == j) + a*(1+sign)*(i+j == 15)
        A = entry_matrix(G)
        for bit in [1, 2, 4, 8]:
            diagonal_check(partial(A, bit), [2]*8)
        trans = pt(A)
        eigs, moved = [], []
        for j in range(8):
            z = (-1)**j.bit_count()
            for x in (-1, 1):
                vector = [(i == j) + x*(i+j == 15) for i in range(16)]
                eigs.append(1+a*(x+z+x*z))
                moved.append(1+a*(x+z-x*z))
                eigen(A, vector, eigs[-1])
                eigen(trans, vector, moved[-1])
        check(eigs.count(1+3*a) == 4 and eigs.count(1-a) == 12)
        check(min(moved) == 1-3*a)
        print('Pauli a', a, 'extremes', min(eigs), max(eigs), 'PT minimum', min(moved))
    a, e = Q(49,100), Q(1,200)
    lower = (1+3*a-e)/(1-a+e)
    upper = (1+3*a+e)/(1-a-e)
    ell = (1+e)/(1-e)
    check(lower == Q(493,103) and upper == Q(495,101))
    check(4*a+3*(2+a)*e <= 2 and t(upper)+t(ell) < 1)
    check(1-3*a+4*e < 0)
    print('perturbation bounds', lower, upper, 'L at most', t(upper)+t(ell),
          'PT minimum at most', 1-3*a+4*e)


def other():
    for c in (Q(39,10), Q(4)):
        A = entry_matrix(lambda i,j: (i == j) + c/2*(i in (0,15) and j in (0,15)))
        for bit in [1,2,4,8]:
            diagonal_check(partial(A, bit), [2+c/2]+[2]*6+[2+c/2])
        check(all(A[i][j] == A[15-i][15-j] ==
                  A[i][j]*(-1)**(i.bit_count()+j.bit_count())
                  for i,j in product(range(16),repeat=2)))
        eigen(pt(A), [(i == 1)-(i == 14) for i in range(16)], 1-c/2)
        L = t(1+c)+t(1+c/4)
        check(L > 1 and 1-c/2 < 0)
        print('GHZ coefficient', c, 'L', L, 'PT eigenvalue', 1-c/2)
    c = Q(9,2)
    for p in [Q(1,3), Q(1,2), Q(2,3)]:
        check(p == (1+c*p**3)/(2+c*p**3+c*(1-p)**3))
    print('above threshold, kappa', 1+c, 'fixed probabilities 1/3 1/2 2/3')


if __name__ == '__main__':
    scalar()
    pauli_check()
    other()
    print('All finite controls passed.')
