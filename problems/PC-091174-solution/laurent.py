"""Second verification. Only the rational input data are shared."""
from math import comb
from flint import fmpq as Q, fmpq_poly as P
from bounds import A_NUM, B_NUM, SHRINK, R, LOW, HIGH, H_NUM, MOMENTS

z = P([0, 1])


def check(ok):
    if not ok:
        raise ArithmeticError('Laurent certificate failed')


def harmonic(data, start, k, odd=False):
    # z^k times the cosine series, or i times the sine series.
    result = P()
    for j, c in enumerate(data, start):
        result += (z**(k+j) + (-1 if odd else 1)*z**(k-j))*c/2
    return result


def positive(p, n):
    """Use t=tan(x/2), multiply by (1+t^2)^n, set s=t^2."""
    check(p.degree() <= 2*n)
    f = P()
    for j in range(n+1):
        check(p[n+j] == p[n-j])
        # Re(1+i*t)^(2j).
        r = P([(-1)**k*comb(2*j, 2*k) for k in range(j+1)])
        f += r*(1+z)**(n-j)*p[n+j]*(1 if j == 0 else 2)
    check(f.degree() == n and f[n] > 0)
    # Split [0,1] uniformly and repeat after inversion.
    factors = [(1+z)**k for k in range(n+1)]
    for g in (f, P([f[n-j] for j in range(n+1)])):
        for j in range(16):
            # s=(j+(j+1)*w)/(16*(1+w)), w>=0.
            h = g((j+z)/16)
            y = sum(h[k]*z**k*factors[n-k] for k in range(n+1))
            check(min(y[k] for k in range(n+1)) > 0)


def lower():
    n = 18
    check(A_NUM[0] > sum(abs(t) for t in A_NUM[1:]+B_NUM))
    C = harmonic(A_NUM, 0, n)*SHRINK/10**10
    S = harmonic(B_NUM, 1, n, True)*SHRINK/10**10
    m = (C**2-S**2)[2*n]
    check(16**2*m**3 > LOW**2 and LOW > 0)

    def transform(p):
        return P([p[i]*Q((-1)**abs(i-3*n), 1-4*(i-3*n)**2)
                  for i in range(6*n+1)])

    E = transform(C**3-3*C*S**2)
    O = transform(3*C**2*S-S**3)
    u, v = (z**2+1)/2, (z**2-1)/2  # z*cos and z*i*sin
    q = z**(3*n-1)/4
    a, b, c = (3*z+u)*q-E, v*q-R*O, (3*z-u)*q-R**2*E
    positive(c, 3*n)
    positive(a*c+b**2, 6*n)
    print('PASS Laurent lower and 32 half-angle intervals per sign test')
    return m


def upper():
    n, k = 14, 20
    H = z**n+harmonic(H_NUM, 1, n)/10**9
    rho = P([H[j]*(1-4*(j-n)**2) for j in range(2*n+1)])
    positive(H, n)
    positive(rho-Q(17, 100)*z**n, n)
    d = (H*rho)[2*n]
    u, v = (z**2+1)/2, (z**2-1)/2
    X, Y = {}, {}
    for j, (a, b) in enumerate(MOMENTS, 1):
        X[j] = harmonic(a, j+1, k)/10**8
        Y[j] = harmonic(b, j+1, k, True)/10**8
    B = sum(((3*z-u)*(z**n-H)**j)[n*j+1] for j in range(26))/4
    for i in X:
        B -= 2*(H**(2*i)*X[i])[2*n*i+k]/(2*i+1)
        for j in X:
            m = 1+2*i+2*j
            coeff = Q(8*i*j, m*(2*i+1)*(2*j+1))
            inner = ((3*z+u)*X[i]-v*Y[i])*X[j]
            inner -= (v*X[i]+(3*z-u)*Y[i])*Y[j]
            B -= coeff*(H**m*inner)[m*n+1+2*k]/4
    check(d > 0 and B > 0 and HIGH > 0 and d*(B*HIGH)**2 > 64)
    print('PASS Laurent upper and 32 half-angle intervals per sign test')
    return d, B


if __name__ == '__main__':
    lower()
    upper()
