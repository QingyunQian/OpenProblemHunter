def check(value):
    if not value: raise ArithmeticError("test failed")

"""PC-14342. Exact comparison with the Racah sum and interval checks.

Every linear form uses the basis labels F_l, even when those radicals are
rationally dependent. Coefficient-by-coefficient equality suffices.
"""
from fractions import Fraction as Q
from math import comb, factorial, isqrt


def enclosure(form, roots):
    lo = hi = Q(0)
    for c, (a, b) in zip(form, roots):
        lo += c * (a if c >= 0 else b)
        hi += c * (b if c >= 0 else a)
    return lo, hi


def run(n):
    dim = n + 1
    B = [Q(factorial(n-l)*factorial(n+l+1), factorial(n)*factorial(n+1))
         for l in range(dim)]
    scale = 10**(n+32)
    roots = []
    for q in B:
        p = isqrt(q.numerator*scale**2//q.denominator)
        check(p*p <= q*scale**2 < (p+1)**2)
        roots.append((Q(p, scale), Q(p+1, scale)))

    # Build the even central differences from all shifts at t=1/2.
    weights = []
    for s in range(dim):
        w = [Q(0)]*dim
        factor = Q(factorial(s)*factorial(n), factorial(n-s)*factorial(2*s))
        for i in range(2*s+1):
            l = (abs(1+2*(i-s))-1)//2
            w[l] += factor * (-1)**i * comb(2*s, i)
        weights.append(w)
    bounds = [enclosure(w, roots) for w in weights]
    for s, (lo, hi) in enumerate(bounds):
        check(lo > 0)
        if s < n:
            check((2*n+1)*lo > 4*(n+1)*bounds[s+1][1])

    vals = []
    for k in range(dim):
        direct = []
        for l in range(dim):
            # Racah sum for C(j,j-k;l,0|j,j-k) / C(j,j;l,0|j,j).
            z = sum((-1)**i * comb(l,i)*comb(k,i)*comb(n-k,l-i)
                    for i in range(max(0,l+k-n), min(k,l)+1))
            # 1/F_l = F_l / B_l
            direct.append(Q((-1)**k * (2*l+1)*z, dim*comb(n,l))/B[l])
        via_newton = [sum(comb(s,k)*weights[s][l] for s in range(max(l,k), dim))
                      for l in range(dim)]
        check(direct == via_newton)
        vals.append(enclosure(direct, roots))
    for k, (lo, hi) in enumerate(vals):
        check(lo > 0)
        if k < n:
            check((2*n+1)*lo > (2*n+3)*vals[k+1][1])
    # Trace and self-duality of the original kernel.
    check(sum(t[k%2]*(-1)**k for k,t in enumerate(vals)) <= 1)
    check(sum(t[1-k%2]*(-1)**k for k,t in enumerate(vals)) >= 1)
    check(sum(a*a for a,b in vals) <= dim <= sum(b*b for a,b in vals))


if __name__ == '__main__':
    sizes = list(range(1, 33)) + [40, 48, 64, 96]
    for n in sizes:
        run(n)
    print("Twice-spin values:", *sizes)
    print("Exact Racah vs Newton coefficients:", sum((n+1)**2 for n in sizes))
    print("Certified signs:", sum(n+1 for n in sizes))
    print("Certified adjacent ratios:", sum(sizes))
    print("Weight inequalities, traces and squared traces passed.")
