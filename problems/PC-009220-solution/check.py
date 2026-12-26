# SPDX-License-Identifier: Apache-2.0
"""Independent static, cylinder and global checks in dS3."""
import mpmath as mp

mp.mp.dps = 65
j = mp.j
pi = mp.pi
fac = mp.factorial
rf = mp.rf
sqrt = mp.sqrt
sin, cos = mp.sin, mp.cos
sinh, cosh = mp.sinh, mp.cosh
exp = mp.exp


def check(a,b,tol='1e-47'):
    err = abs(a-b)/max(1,abs(a),abs(b))
    assert err<mp.mpf(tol),(err,a,b)
    return err


def radial(n,p,r):
    E = delta+n+2*p
    return r**n*(1-r*r)**(-E/2)*mp.hyp2f1(-p,1-delta-p,n+1,r*r)


def residue(n,p):
    return (-1)**n*rf(p+1,n)*rf(delta+p,n)/fac(n)**2


def recurrences():
    for n in range(6):
        for p in range(6):
            r = mp.mpf('.36')
            f = lambda v: radial(n,p,v)
            E = delta+n+2*p
            check((1-r*r)*mp.diff(f,r,2)+(1/r-3*r)*mp.diff(f,r),
                  (E**2/(1-r*r)+n*n/(r*r)+delta*(2-delta))*f(r))
            C = rf(delta,p)/rf(n+1,p)
            check(mp.binomial(-1,p)*rf(1-delta-p,p)/rf(n+1,p),C)
            check(residue(n,p)*C*C,(-1)**n*rf(delta,p+n)*rf(delta,p)
                  /(fac(p+n)*fac(p)))
            if n:
                check(residue(n,p),-mp.fsum((delta+n-1+2*l)*residue(n-1,l)
                                             for l in range(p+1))/n)


def sums(t,r,r2,theta):
    # Actual oscillator coefficients, both signs of m.
    def term(n,p):
        E = delta+n+2*p
        return ((2*cos(n*theta) if n else 1)*residue(n,p)*exp(-E*t)
                *radial(n,p,r)*radial(n,p,r2))
    return mp.fsum(term(n,p) for n in range(22) for p in range((21-n)//2+1))


def K(d,h):
    return exp(-h*d)/(1-exp(-2*d))


def sphere(a):
    return sinh(mu*(pi-a))/(4*pi*sinh(pi*mu)*sin(a))


def static():
    r,r2 = mp.mpf('.2'),mp.mpf('.31')
    theta = mp.mpf('1.98')
    t = mp.mpc('4.6','-.28')
    z = sqrt((1-r**2)*(1-r2**2))*cosh(t)+r*r2*cos(theta)
    d = mp.acosh(z)
    a = sums(t,r,r2,theta)
    err = check(a,K(d,delta),'1e-33')
    check(K(-d,delta),-K(d,2-delta))
    north = j*(Q*K(d,delta)+K(-d,delta))/(2*pi*(1-Q))
    check(north,sphere(j*d))
    # NS has angular displacement theta-pi, so its invariant is -z.
    cross = j*q*(K(d,delta)+K(-d,delta))/(2*pi*(1-Q))
    check(cross,sphere(pi-j*d))
    # For a real large time, the lower strip moves D to D-2pi i.
    d = mp.mpf('2.02')
    nn = lambda u: j*(Q*K(u,delta)+K(-u,delta))/(2*pi*(1-Q))
    check(nn(d-2*pi*j),nn(-d))
    return err


def past_to_future():
    # Darboux polynomial, and the continued Legendre transform of the mixed kernel.
    for ell in range(11):
        c = [1]
        for h in range(1,ell+1):
            b = [0]*(h+1)
            for k,a in enumerate(c):
                if k:
                    b[k-1] += k*a
                b[k] -= j*mu*a
                b[k+1] -= (k+h)*a
            c = b
        poly = lambda u: mp.polyval(c[::-1],mp.tanh(u))*exp(-j*mu*u)
        t = mp.mpf('.531')
        check(mp.diff(poly,t,2),-(mu**2+ell*(ell+1)/cosh(t)**2)*poly(t))
        T = (-1)**ell*rf(delta,ell)/rf(2-delta,ell)
        check(T,sum(c)/mp.polyval(c[::-1],-1))
        check(T,(1-delta)*mp.fsum((-1)**(ell-i)*mp.binomial(ell,i)
                  *mp.binomial(ell+i,i)/(i+1-delta) for i in range(ell+1)))


def mixed():
    B = j/(4*pi*sinh(pi*mu))
    theta,T = mp.mpf('1.19'),mp.mpf('4.36')
    for r in [mp.mpf(0),mp.mpf('.41')]:
        def term(n,p):
            E = delta+n+2*p
            C = rf(delta,p)/rf(n+1,p)
            D2 = j*residue(n,p)/(2*pi)
            q_i = exp(-j*pi*E)
            check(q_i*D2*C*C/(1-Q), B*rf(delta,n+p)*rf(delta,p)/(fac(n+p)*fac(p)))
            return ((2*cos(n*theta) if n else 1)*q_i*D2*C/(1-Q)
                    *exp(-E*T)*radial(n,p,r))
        v = 2**delta*mp.fsum(term(n,p) for n in range(24) for p in range((23-n)//2+1))
        check(v,B*(sqrt(1-r*r)*sinh(T)-r*cos(theta))**(-delta),'1e-32')


def boundary():
    # Relative normalization for one static residue at either end.
    B = j/(4*pi*sinh(pi*mu))
    check(j*Q*exp(j*pi*delta)/(2*pi*(1-Q)),B)
    check(j*Q/(2*pi*(1-Q)),B*q)
    check(B*(q-1/q),(2/mu)*(1-delta)/(4*pi))
    for h in [0,1]:
        u = mp.mpf('2.35')+j*pi*h
        ang = mp.mpf('.916')
        w = mp.fsum(rf(delta,k)/fac(k)*exp(-k*(u-j*ang)) for k in range(58))
        v = mp.fsum(rf(delta,k)/fac(k)*exp(-k*(u+j*ang)) for k in range(58))
        check(w*v*exp(-delta*u),q**h*
              (2*(cosh(u.real)-(-1)**h*cos(ang)))**(-delta))
    # Doubled CCR and BPZ contractions in (F_N,F_S,P_N,P_S) order.
    for y in (q,-q):
        a,b,c = 1/(1-Q),Q/(1-Q),y/(1-Q)
        M = mp.matrix([[0,c,a,0],[c,0,0,a],[b,0,0,c],[0,b,c,0]])
        V = mp.matrix([[1,0,0,-y],[0,1,-y,0],[0,-y,1,0],[-y,0,0,1]])/sqrt(1-Q)
        vacuum = mp.zeros(4)
        vacuum[0,2],vacuum[1,3] = 1,1
        check(mp.norm(V*M*V.T-vacuum),0)


for mass in ['.83','1.135','1.8']:
    mu = sqrt(mp.mpf(mass)**2-1)
    delta = 1+j*mu
    q = exp(-j*pi*delta)
    Q = q*q
    recurrences()
    err = static()
    past_to_future()
    boundary()
    mixed()
    print('mL',mass,'radial, KMS, two patches, mixed, cylinder, CCR, global OK')
    print('  QNM sum absolute error below 1e-33')
