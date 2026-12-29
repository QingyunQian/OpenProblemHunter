"""Coexistence in the projected shell. No third-party packages."""
from math import atan, log1p, sqrt, pi

def root(f,l,h):
    a = f(l)
    assert a*f(h)<0
    for _ in range(90):
        m = .5*(l+h)
        if a*f(m)>0:
            l = m
        else:
            h = m
    return .5*(l+h)

def solve(L):
    def I(x):
        return (2/pi)*atan(L/sqrt(x))/sqrt(x)
    def J(x):
        return (2/pi)*(L*log1p(x/L**2)+2*sqrt(x)*atan(L/sqrt(x)))
    def F(x,q,t):
        return -.25*(x-t)**2 + .5*x*q - .125*q*q + .5*J(x)
    xc = root(lambda x: 1-I(x)/(2*x)-L/(pi*x*(L*L+x)),1.e-8,5)
    def pair(t):
        d = root(lambda x: x-t-I(x),1.e-10,10)
        o = root(lambda x: -x-t-I(x),xc,10)
        return d,o,F(o,2*o,t)-F(d,0,t)
    t = root(lambda t: pair(t)[2],-6,-xc-I(xc)-1.e-7)
    d,o,diff = pair(t)
    assert abs(diff)<1e-11 and o>xc>d>0
    print("cutoff",L, "tau %.9f dis %.9f ord %.9f jump %.9f"%(t,d,o,2*o))
    # Integrate the equation of state independently.
    n = 800
    s = 0
    for i in range(n):
        q = 2*o*(i+.5)/n
        r = root(lambda x:x-t-I(x)-q,1e-10,20)
        s += (r-q/2)*o/n
    assert abs(s)<2.e-6
    return t
for L in (1.,5.,20.,100.,1.e7):
    t = solve(L)
assert -2.04<t<-2.02
for k in (10.,30.,100.):
    D = 1+k*k
    T = D/4
    u, nu, a, cutoff = 1.e-3, 1.e-6, 1., .2
    rho = (pi*u*nu*T)**(2/3)
    t = solve(cutoff/sqrt(rho))
    g = sqrt(D*(a-t*rho)/2)
    gam = 4*g*g*k/D**2
    noise = 2*g*g*k/D
    assert abs(noise/(2*gam)-T)<1e-9
    print("loss",k,"T",T,"scale %.9g pump %.9g"% (rho,g))

for k in (10.,30.,100.):
    D=1+k*k
    T=D/4
    C=[[1.,.25,0.],[0.,1.,-.5]]
    for i in range(2):
        for j in range(2):
            M=sum(a*b for a,b in zip(C[i],C[j]))
            friction=4*k*M/D**2
            white=2*k*M/D
            assert abs(white-2*T*friction)<1e-14
    threshold_gamma=2*k/D
    assert abs(k*threshold_gamma/2-1)<.01
    print('kappa, threshold damping, Tmix/T for cold rate 0.02',k,threshold_gamma,threshold_gamma/(threshold_gamma+.02))
