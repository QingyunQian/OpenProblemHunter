"""PC-006940. Exhaustive exact rational slope bounds for 2 <= n <= 249."""
from fractions import Fraction as Q
from math import gcd


def polynomial(m, l):
    # a[k] is the coefficient of x^k in
    # (1+x)^((m+l)/2) (1-x)^((m-l)/2).
    previous, current = 0, 1
    coeff = []
    for k in range(m):
        if k % 2 == 0:
            coeff.append(current * (-1)**(k//2))
        numerator = l*current - (m+1-k)*previous
        assert numerator % (k+1) == 0
        previous, current = current, numerator//(k+1)
    assert coeff[0] == 1 and sum(coeff) == 2**(m//2)
    return coeff


def verify(n):
    m, d = 2*n+1, 2**n
    ref = polynomial(m, 1)
    bound = Q(n, d-1)
    # Taylor expansion around 0 through order two.
    # sum |coeff-ref| <= d^2+d by the binomial theorem.
    error = (d*d+d)*bound**3 / (8*(2-bound))
    # Shared exact denominators for the three sums.
    denominator = 1
    for j in range(1, n+1):
        denominator = denominator*(2*j)//gcd(denominator, 2*j)
    weights = [[(denominator//(2*j))**order for j in range(1, n+1)]
               for order in (1, 2, 3)]
    lower = Q(0)
    upper = None
    checked = 0
    for l in range(1-8*((m+1)//8), m+1, 8):
        if l == 1:
            continue
        coeff = polynomial(m, l)
        diff = [a-b for a, b in zip(coeff[1:], ref[1:])]
        a, b, c = (Q(sum(x*w for x, w in zip(diff, weights[i])),
                       denominator**(i+1)) for i in range(3))
        # A one-sided upper bound on the numerator is enough on both sides.
        high = a + max(0, b*bound) + max(0, c*bound**2) + error
        if l > 1:
            lower = max(lower, high/(l-1))
        else:
            upper = high/(l-1) if upper is None else min(upper, high/(l-1))
        checked += 1
    assert upper is None or lower <= upper, (n, lower, upper)
    return checked


if __name__ == "__main__":
    total = sum(verify(n) for n in range(2, 250))
    print("PASS all n = 2..249,", total, "nonreference frequencies")
