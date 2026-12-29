"""Integer and rational certificates. Run with Python 3.10+, assertions enabled."""
from fractions import Fraction as F
from math import comb, isqrt

SCALE = 10**30
N = 34


def ln_reduced(x):
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    power = z
    lower = 0
    for i in range(N):
        lower += (2*SCALE*power)//(2*i+1)
        power *= z*z
    tail = 2*power / ((2*N+1)*(1-z*z))
    assert SCALE*tail < 1
    return F(lower, SCALE), F(lower+N+1, SCALE)


L, U = ln_reduced(F(2))


def bits(x):
    assert x >= 1
    k = x.numerator.bit_length() - x.denominator.bit_length()
    if 2**k > x:
        k -= 1
    lo, hi = ln_reduced(x / (2**k))
    return k + lo/U, k + hi/L


def entropy(x):
    a, b = bits(1/x)
    c, d = bits(1/(1-x))
    return x*a+(1-x)*c, x*b+(1-x)*d


def repeat(w, u):
    assert w % 2 == 1 and 0 < u < F(1, 2)
    q, low, high = F(0), F(0), F(0)
    for j in range(w//2 + 1):
        a = u**j*(1-u)**(w-j)
        b = u**(w-j)*(1-u)**j
        mult = comb(w, j)
        q += mult*(a-b)**2/(a+b)
        s, t = entropy(b/(a+b))
        low += mult*(a+b)*s
        high += mult*(a+b)*t
    return q, low, high


def verify(label, w, u, lam, ghz=False):
    q, kl, kh = repeat(w, u)
    c = lam**w
    s = F(1)
    t = F(1)
    if ghz:
        a = (1-u)**w
        b = u**w
        s = a+b
        t = a
        q -= (a-b)**2/s
        q += ((a+c-b)**2/(s+c)+(a-c-b)**2/(s-c))/2
    # Direct deletion loses K-D, using K-D = H_rep - t*d(c/t).
    low, high = entropy((1-c/t)/2)
    g0, g1 = kl-t*(1-low), kh-t*(1-high)
    assert g0 > 0 and g1-g0 < F(1, 10**24)
    rad = s**2-c**2
    root = isqrt((rad*SCALE**2).numerator // (rad*SCALE**2).denominator)
    bl = 1-s+F(root, SCALE)
    bh = bl+F(1, SCALE)
    assert 1 > q > bh > 0
    assert g0 > F(1, 10**14) and q-bh > F(1, 10**12)
    print(label)
    for name, left, right in [('one-copy expression in bits', g0, g1),
                               ('q minus B', q-bh, q-bl)]:
        den = 10**18
        print(name, 'in', (int(left*den), int(right*den)+1), 'times 10^-18')
    # A finite choice ensuring (q/B)^m > 2 ln 2, by Bernoulli's inequality.
    m = 1 + int((2*U-1)*bh/(q-bh))
    assert 1+m*(q/bh-1) > 2*U
    print('sufficient copies via Bernoulli', m)
    if label == 'independent':
        assert 1-entropy(u)[1]-entropy((1-lam)/2)[1] > F(3, 100)
        lower = (F(int(q*10**12), 10**12)**762/(2*U)
                 - F(int(bh*10**12)+1, 10**12)**762)
        assert lower/(3*762) > F(11, 10**6)
        print('762 copies improve by more than 0.000011 bits per site')


if __name__ == "__main__":
    assert __debug__
    for p, w, full in [(F(16556, 100000), 27, False), (F(186693, 1000000), 39, True)]:
        assert entropy(p)[1]+p*bits(F(3))[1] < 1
        verify('GHZ' if full else 'local comparison', w, 2*p/3, 1-4*p/3, full)
    verify('independent', 3, F(15, 1000), F(437, 1000))
    print('All rational comparisons passed.')
