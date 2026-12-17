"""Exact finite checks accompanying the proof. Python 3.8+ standard library."""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product


def require(ok, context):
    if not ok:
        raise ValueError(context)


def bounds(m, g=1):
    b = (m+1)*(12*m*(m-1)+g)
    h = (m-1)*b+12*m*(m-1)
    gap = m*b-Q(m+1, m)*h
    require(gap == Q(m+1, m)*g, 'entropy gap')
    r = 1 << b
    # Compare the union bound after division by r^(m-1).
    require(m*m + 2*(4+m*b) + 2*m*b*(m-1)**2 <= 10*b**4 < r, 'union')
    for k in range(1, m):
        for s in range(1, k+1):
            require((m-2)*s + k <= (m-1)*k, 'operator norm exponent')
            require((m-1)*s + k-s <= (m-1)**2, 'dimension exponent')
    if m == 3:
        print('m =', m, 'b =', b, 'two copies =', 2*b, 'additive at three =', 3*b)
        print('witness upper bounds for orders infinity and 4 =', h, Q(m+1, m)*h)
        print('gap at order 4 >=', gap)


def matchings():
    # n=2, s=2, t=2, r=2. Compute the unnormalized fourth trace
    # moment for F=sum c_ij H_i tensor H_j by expanding all monomials.
    # Use raw phases of modulus 1. Any phase order above 4 works.
    c = {(0,0):1, (0,1):-2, (1,0):3, (1,1):2}
    mass = sum(x*x for x in c.values())
    rows = list(product(range(2), repeat=2))
    pairing = list(permutations(range(4)))
    label_cost = []
    for pi in pairing:
        acc = 0
        for labels in product(range(2), repeat=4):
            perm = tuple(labels[i] for i in pi)
            acc += abs(c[labels[:2]] * c[labels[2:]] * c[perm[:2]] * c[perm[2:]])
        require(acc <= mass**2, 'coefficient contraction')
        label_cost.append(acc)
    signed = absolute = majorant = gaussian = via_edges = 0
    for a,b,x,y in product(rows, repeat=4):
        # trace F F* F F* has factors F_ax, conj(F_bx), F_by, conj(F_ay).
        plus = tuple(zip(a,x)) + tuple(zip(b,y))
        minus = tuple(zip(b,x)) + tuple(zip(a,y))
        valid = [j for j,pi in enumerate(pairing)
                 if tuple(plus[i] for i in pi) == minus]
        gaussian += len(valid)
        via_edges += sum(label_cost[j] for j in valid)
        for ij,kl,pq,uv in product(c, repeat=4):
            left = tuple(zip(ij+pq, plus))
            right = tuple(zip(kl+uv, minus))
            if sorted(left) != sorted(right):
                continue
            val = c[ij]*c[kl]*c[pq]*c[uv]
            signed += val
            absolute += abs(val)
            count = sum(tuple(left[i] for i in pairing[j]) == right for j in valid)
            require(count >= 1, 'lost balanced monomial')
            majorant += count * abs(val)
    require(0 <= signed <= absolute <= majorant == via_edges <= gaussian*mass**2,
            'moment estimate')
    print('24 Wick slot permutations, 16 labelings each')
    print('raw signed, absolute, Wick, bound =', signed, absolute, majorant, gaussian*mass**2)


def witness():
    # Direct contraction with a star on two local 2-dimensional legs.
    # Gaussian-integer phases represented by exponents, no floating arithmetic.
    A = ((1,3),(2,3))
    B = ((2,1),(0,1))
    def amplitude(X,Y):
        hist = Counter()
        for i,j,k,l in product(range(2),repeat=4):
            hist[(A[i][k]+B[j][l]-X[i][k]-Y[j][l]) % 4] += 1
        return Q(hist[0]-hist[2],16), Q(hist[1]-hist[3],16)
    require(amplitude(A,B) == (1,0), 'matched label')
    bad = ((1,3),(2,1))
    require(amplitude(bad,B) == (Q(1,2),0), 'negative control')
    print('toy star contraction = 1, one sign reversed = 1/2')


if __name__ == '__main__':
    for m in range(3,65):
        bounds(m)
    print('dimension, union bound and gap checks for m = 3 through 64')
    matchings()
    witness()
    print('PASS')
