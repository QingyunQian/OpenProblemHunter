"""Integer interval certificate for PC-008897. Standard Python 3.8+."""
from math import isqrt
from fractions import Fraction

D = 10**27
M = 24                   # bins per signed coordinate
K = 8                    # sum cells from -8 through 8
DEPTH = 14


def ceildiv(a, b):
    return -(-a // b)


def arctan_inverse(x):
    p = sum(Fraction((-1)**k, (2*k+1)*x**(2*k+1)) for k in range(32))
    return p, p + Fraction(1, 65*x**65)


p5, q5 = arctan_inverse(5)
p239, q239 = arctan_inverse(239)
PI0 = int(D * (16*p5 - 4*q239))
PI1 = int(D * (16*q5 - 4*p239)) + 1
ROOT = isqrt(3*D*D)
LOG2 = sum(Fraction(2, (2*k+1)*3**(2*k+1)) for k in range(32))
LN2_HI = int(D*(LOG2 + Fraction(3, 3**65))) + 1


def integral(t, c):
    # D * integral from 0 to t/(2M) of exp(-(c/D)*x^2).
    # Floor each positive magnitude by recurrence. The cumulative
    # recurrence error is enclosed by propagating upper terms too.
    if t < 0:
        a, b = integral(-t, c)
        return -b, -a
    den = 2*M
    scale = 10**280
    lo, hi = t*D*scale//den, ceildiv(t*D*scale, den)
    a, b = lo, hi
    k = 0
    while True:
        k += 1
        u, v = c*t*t*(2*k-1), D*den*den*k*(2*k+1)
        lo, hi = lo*u//v, ceildiv(hi*u, v)
        if hi <= scale//100 and k*D*den*den > c*t*t:
            return (a-hi)//scale, ceildiv(b+hi, scale)
        if k % 2:
            a, b = a-hi, b-lo
        else:
            a, b = a+lo, b+hi


def axis(c0, c1, half, period=2):
    assert 4*c0 >= 5*D
    # |x| >= K for any omitted term even with the half shift.
    # 2 int_K^infty exp(-5x^2/4) dx < 2 (2/5)^80 < 1/D.
    assert 2*2**80*D < 5**80
    ans = [[[0, 1] for _ in range(period)] for _ in range(M)]
    for k in range(-K, K+1):
        left = 2*M*k + M*half - M
        x = integral(left, c1)[1]
        y = integral(left, c0)[0]
        for i in range(M):
            left += 2
            a, b = integral(left, c1)
            g, h = integral(left, c0)
            w = ans[i][k % period]
            w[0] += max(0, a-x)
            w[1] += h-y
            x, y = b, g
    return ans


def minus_log(p):
    # Upper bound for -D * log2(p/D), 0 < p <= D.
    assert 0 < p <= D
    k = D.bit_length() - p.bit_length()
    if (p << k) < D:
        k += 1
    v = p << k
    t = ((v-D)*D)//(v+D)
    u = t
    l = 0
    for j in range(14):
        l += (2*u)//(2*j+1)
        u = (u*t*t)//(D*D)
    return k*D - l*D//LN2_HI


def combine(x):
    a, b, c, d = x
    return (a*a+d*d, 2*a*d, b*b+c*c, 2*b*c)


def distill(weights):
    # Each interval encloses D times the unnormalized mass of a label.
    # Normalization only matters for entropy and success probabilities.
    value = first = 0
    for step in range(DEPTH+1):
        w = sorted(weights, reverse=True)
        lo, hi = zip(*w)
        a, b = sum(lo), sum(hi)
        assert 0 <= a <= b
        if not a or 2*hi[0] <= a or min(lo)*D < b:
            break
        entropy = sum(v * minus_log(u*D//b) for u, v in w)
        h = max(0, (a*D - entropy)//D)
        value = max(value, h)
        if step == 0:
            first = h
        weights = [(u//(2*b), ceildiv(v, 2*a))
                   for u, v in zip(combine(lo), combine(hi))]
    return first, value


def verify(s, hexagonal):
    # s is variance in hundredths. Cell area pi, normalized density
    # factor 50/s, with the two unnormalized 1D integrals factored out.
    if hexagonal:
        cx = 100*PI0*D//(s*(ROOT+1)), ceildiv(100*PI1*D, s*ROOT)
        cy = 25*PI0*ROOT//(s*D), ceildiv(25*PI1*(ROOT+1), s*D)
    else:
        cx = cy = 50*PI0//s, ceildiv(50*PI1, s)
    x0, y = axis(*cx, 0), axis(*cy, 0, 4)
    x1 = axis(*cx, 1) if hexagonal else x0
    h = r = low = high = 0
    for i in range(M):
        for j in range(M):
            w = []
            for q, x in enumerate((x0, x1)):
                for p in range(2):
                    # Row q+2r shifts the horizontal cell by q/2+r.
                    # The integer r changes the horizontal parity.
                    left = right = 0
                    for row in (0, 1):
                        l, u = x[i][p ^ row if hexagonal else p]
                        a, b = y[j][q+2*row]
                        left += l*a
                        right += u*b
                    w.append((50*left//(s*D), ceildiv(50*right, s*D)))
            low += sum(a for a, _ in w)
            high += sum(b for _, b in w)
            b0, b1 = distill(w)
            h += b0
            r += b1
    assert low <= D <= high and high-low < 10**10, (low, high)
    assert 0 <= h <= r <= D
    return h, r


def show(z):
    return f"{z//D}.{z*10**9//D%10**9:09d}"


if __name__ == "__main__":
    assert 2**9 * (33 * 11**10)**40 > (100 * 10**10)**40
    assert 2**3 * (37 * 37**36)**250 > (100 * 36**36)**250
    for s, hexagonal in [(30,True), (33,True), (35,True), (37,True), (40,True),
                         (50,False), (60,False), (75,False), (90,False)]:
        h, r = verify(s, hexagonal)
        print(s, "hex" if hexagonal else "square", show(h), show(r), flush=True)
