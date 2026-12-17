"""Floating-point checks of sizes.md. Standard library. No finite sample proves a limit."""
from math import atan, asin, cos, exp, expm1, fsum, log, log1p, pi, sin, sqrt

def parameters(q):
    left, right = 1, log(q)+4
    for _ in range(64):
        t = (left+right)/2
        a, u = exp(-t/2), sqrt(q*t-1)
        if (q-1)*atan(a/u) > atan(a*u):
            left = t
        else:
            right = t
    theta = asin(1/sqrt(q*t))
    c, s = cos(theta), sin(theta)
    # Avoid raising c + i*a*s to a huge power in floating point.
    winf = exp(q/2*log1p(-(1-a*a)/(q*t)))*sin(q*atan(a*s/c))
    return t, theta, winf

def finite(q, n, t, theta):
    # The occupancy chain and unconditional Fourier sum of proposal #1756.
    # Used only for n > 2q, at moderate orders.
    assert n > 2*q
    p = [1.] + [0.]*q
    for k in range(q):
        nxt = [0.]*(q+1)
        for j in range(k%2,k+1,2):
            nxt[j+1] += (1-j/n)*p[j]
            if j:
                nxt[j-1] += j/n*p[j]
        p = nxt
    c, s = cos(theta), sin(theta)
    lam = t*n/(4*q)
    damp = {d: exp(lam*expm1(q*log1p(-2*d/n))) for d in range(1,q+1,2)}
    terms = []
    for j in range(q%2,q+1,2):
        if not j or p[j] == 0:
            continue
        r = j*s*c**(j-1)
        for d in range(1,j+1,2):
            terms.append(p[j]*r*damp[d])
            r *= -(s/c)**2*(j-d)*(j-d-1)/((d+1)*(d+2))
    return fsum(terms)

def outer():
    print('q, (Wn-Winf)*n/(tq), fixed-q derivative/(tq), limiting constant')
    for q in (16,64,256,1024):
        t, theta, winf = parameters(q)
        n = 10**7*q
        slope = (finite(q,n,t,theta)-winf)*n/(t*q)
        # Independently compare with the closed derivative in #1756, notes section 3.
        a2 = exp(-t)
        deriv = winf*(q-1)/(2*t)/(1-(1-a2)/(q*t))*((t-1/q)*(1-(q-1)*a2)-1)
        scaled = deriv/(t*q)
        print(q, round(slope,7), round(scaled,7), round(-pi*pi/8,7))
        if abs(slope-scaled)>0.00001 or slope>=0:
            raise ValueError('large-n derivative test failed')

def inner():
    # Check the signs using the error bounds on the two Poisson sectors in section 2.
    print('q, n, x=n/L target, t*D^2 target, estimate of 2t(Wn-Winf), error bound, sign')
    for q in (10**12,10**16):
        t,theta,winf = parameters(q)
        L = 2*q/t**2
        for x,y in [(0.3,0.), (0.4,0.2), (0.4,1.0), (0.8,0.), (1.3,0.)]:
            k = round((x*L*theta/2-pi/2)/(2*pi))
            n = round(2*(pi/2+2*pi*k+sqrt(y/t))/theta)
            lam = t*n/(4*q)
            center = exp(-lam)*sin(n*theta/2)
            # At M=0 use |E(J-n/2)| <= n exp(-2q/n)/2 and
            # the second-order Taylor remainder <= theta^2 E(J-n/2)^2 / 2.
            err0 = theta*n*exp(-2*q/n)/2 + theta**2*n*(1+(n-1)*exp(-4*q/n))/8
            err1 = theta*(sqrt(n)+n*exp(-2*q/n))
            err = 2*t*(exp(-lam)*err0-expm1(-lam)*err1)
            value = 2*t*(center-winf)
            print(q,n,x,y,round(value,5),round(err,5),'+' if value>0 else '-')
            if abs(value)<=err or value*(1-x-y)<=0:
                raise ValueError('sign check failed')
if __name__=='__main__':
    outer()
    inner()
