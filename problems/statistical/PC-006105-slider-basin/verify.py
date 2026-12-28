"""Integer-rank check for slopes in all column Fourier sectors.
The phase choice is delta_j=j/m in units of one particle spacing.
No floating point decisions, no trajectory solver."""
from math import isqrt


def check(m, a, b):
    # Radius a/b, strictly less than m.
    assert 0 < a < b*m
    rows = [[[] for r in range(m)] for h in range(m)]
    modes = 0
    for k in range(-a//b, a//b+1):
        if abs(k)*b > a:
            continue
        h, alias = k % m, k//m
        top = isqrt(a*a - k*k*b*b)//b
        for n in range(-top, top+1):
            if k == n == 0:
                continue
            modes += 1
            rows[h][(n+alias)%m].append((k, n))

    def rk(s):
        if not s:
            return 0
        x, y = s[0]
        return 1 + int(any(x*q != y*p for p, q in s[1:]))

    null = [sum(2-rk(s) for s in sector) for sector in rows]
    assert null == [null[0]] + null[:0:-1]
    ell = (b*m-a)//(2*b)
    lower = 2*ell*(2*m - 2*(a//b) - 1)
    assert sum(null) >= m+1+lower
    return modes / (4*(m*m-1)), sum(null)-(m+1), lower


for m in [16, 31, 64, 127, 256]:
    chi, extra, lower = check(m, 9*m, 10)
    endpoint, endpoint_extra, _ = check(m, 2*m-1, 2)
    assert endpoint_extra == 0
    print("m=%d chi=%.6f excess=%d guaranteed=%d edge_chi=%.6f edge_excess=%d"
          % (m, chi, extra, lower, endpoint, endpoint_extra))
