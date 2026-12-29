"""PC-91343. Deterministic arithmetic diagnostics, not a numerical proof."""
from decimal import Decimal as D, getcontext
getcontext().prec = 80
ln2 = D(2).ln()


def blog(n):
    return n * D(n).ln() if n else D(0)


def terminal(k):
    total = D(0)
    for i in range(k):
        term = (D((i+1)**20 - i**20)/20).ln() - 19*(blog(i+1)-blog(i)-1)
        assert term > 0
        total += term
    ba = total*24/361
    return ba, ba + D(3)/(k-1)


def splice(m, lam, z, A, K):
    # Work with log N = lam*d. Rounding is exponentially negligible here.
    M, R, d = m-1, 2*m//3, D(2)**m
    h = M-R
    logN = lam*d
    L = lam-d.ln()/d
    xR = 2*L*2**R - 3*(z/D(2)**R).ln()
    s = ((2*L*2**R-xR)/3).exp()
    q = D(2)**(-h)
    u = 2*s*(q/(3-q)*(z/2*(3*K/(4*A))**2).ln()).exp()
    xs, us = [xR], []
    for k in range(h):
        v = u/2**k
        us.append(v)
        xs.append(2*xs[-1]+3*v.ln())
    assert all(y > x for x,y in zip(xs,xs[1:]))
    last = K*((logN-xs[-1])/2).exp()
    assert abs(last/2 - A*us[-1]/3) < D('1e-48')
    finite = A*sum(us) + last
    assert abs(finite - 2*A*u*(1-q/3)) < D('1e-48')
    # Check the convex minimum against independent coordinate displacements.
    def cost(path):
        return (A*sum(((y-2*x)/3).exp() for x,y in zip(path,path[1:]))
                + K*((logN-path[-1])/2).exp())
    for i in range(1,h+1):
        for sign in (-1,1):
            ys = list(xs)
            ys[i] += D(sign)/100
            assert cost(ys) > finite
    scaled = d*(finite-4*A*s)
    limit = 8*A*z/3*((z/2*(3*K/(4*A))**2).ln()-1)
    return scaled,limit


def model(m, lam, ratio):
    d = D(2)**m
    q = 2/d
    e = 2-q
    # Proposition 3 with a=1
    logM = q*(ratio.ln()+lam*d)+4*(1-q)*ln2+e*e.ln()+q*q.ln()
    C = 64*(2*lam).exp()
    center = 64*(2*(lam-d.ln()/d)).exp()
    return d*(logM.exp()-center), 2*C*((ratio/16).ln()-1)


lo, hi = terminal(4096)
print('b/a partial and analytic tail upper estimate (nearest floats displayed)')
print(f'{lo:.12f}  {hi:.12f}')
assert 1 < lo < hi < 16
for values in [('0.2','1.2','1.7','2.1'),('1.4','3','0.8','4')]:
    print('splice lambda,z,A,K', *values)
    for m in (12,24,48,72):
        val, target = splice(m,*map(D,values))
        print(m, f'{val:.12f}', 'limit', f'{target:.12f}')
    assert abs(val-target)<D('1e-5')
for lam in (D('0.25'),D(1)):
    print('comparison with truncated series, lambda',lam)
    for m in (12,24,48):
        val, target = model(m,lam,lo)
        print(m,f'{val:.10f}', 'limit',f'{target:.10f}')
    assert abs(val-target) < D('1e-8')
print('checks passed')
