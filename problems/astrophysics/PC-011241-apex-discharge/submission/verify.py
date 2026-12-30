from functools import lru_cache
from scipy.optimize import minimize_scalar
import numpy as np
from scipy.integrate import solve_bvp,quad
from scipy.optimize import brentq
pi=np.pi
a=1/137.036
lc=3.8616e-11
R=1.e6
Bpole=5.e14
Bp=Bpole/4.414e13
@lru_cache(maxsize=480)
def geo(p):
    mu=np.linspace(0,1,101)
    def rhs(x,y,c):
        f=np.maximum(y[0],0)
        den=1-x*x
        q=np.divide(f,den,out=np.ones_like(f),where=den>0)
        return np.array([y[1],-q*(p*(1+p)+c[0]*f**(2/p))])
    def bc(y,z,c):return [y[1],z[0],z[1]+2]
    f=solve_bvp(rhs,bc,mu,np.stack((1-mu*mu,-2*mu)),p=[4*(1-p)],tol=1.e-7)
    assert f.success
    C=max(0.,f.p[0])
    z=np.sqrt(.8)
    F=f.sol(0.)[0]
    r=(F/f.sol(z)[0])**(1/p)
    tw=2*np.sqrt(C/(p*(p+1)))*quad(lambda x:f.sol(x)[0]**(1/p)/(1-x*x),0,z)[0]
    b2=(p*F)**2+C*p/(1+p)*F**(2+2/p)
    B=Bp*np.sqrt(b2)/2/r**(p+2)
    rho=r/(1+p*F*F*(p*(p+1)+C*F**(2/p))/b2)
    alpha=np.sqrt(C*(p+1)/p)*F**(1/p)/r
    need=alpha*B*4.414e13/(4*pi*4.8032e-10*R)
    return tw,r,B,rho,need
def reproduction(p,g,ell=.25,h=.03,n=2048,T=.5,split=True):
    tw,r,B,rho,need=geo(p)
    e=B/g
    W=(1-np.sqrt(1-1/r**2))/2
    N=h*R*2*pi**2*a*lc**2/g*W*e**2/(pi**2*lc**3*np.expm1(e*511/T))
    E=g*B/(1+2*B)
    s=(np.arange(n)+.5)*(ell/n)
    v=B*np.sin(s/rho)
    def rate(E):
        return .23*a/lc*v*np.exp(-8/(3*E*v))*(E*v>=2*B)*R*ell/n
    u=rate(E)
    d=a**3/(60*pi**2*lc)*(26/315)**2*v**6*E**5*R*ell/n*float(split)
    w=rate(E/2)
    P=-np.expm1(-u.sum())
    H=-np.expm1(-(w[::-1].cumsum()[::-1]-.5*w))
    j=u+d
    q=np.exp(-(j.cumsum()-j))*(-np.expm1(-j))
    Y=.5*(P+np.dot(q,np.divide(u+2*d*H,j,out=np.zeros_like(j),where=j>0)))
    return tw,r,B,rho,need,E,N,Y,N*Y

def optimize(p,**kw):
    def fun(g):return reproduction(p,g,**kw)[-1]
    grid=np.geomspace(100,5000,51)
    k=np.argmax([fun(g) for g in grid])
    if k==0 and fun(grid[0])==0:return 5000,fun(5000)
    trial=minimize_scalar(lambda g:-fun(g),bounds=(grid[max(k-1,0)],grid[min(k+1,50)]),method='bounded')
    return max([(trial.x,-trial.fun),(grid[k],fun(grid[k]))],key=lambda x:x[1])
for p in [1,.99,.95,.9,.87,.85,.82,.80]:
    g,y=optimize(p)
    print(p,'g %.2f'%g,*['%.6g'%x for x in reproduction(p,g)])

def test(ret=.5,**kw):
    def gap(p):
        g,y=optimize(p,**kw)
        tw,r,B,rho,need=geo(p)
        seed=B*4.414e13/(5*4.8032e-10*2.9979e10)
        return ret*y+seed/need-1
    p=brentq(gap,.78,.99,xtol=1e-8)
    g,y=optimize(p,**kw)
    print('ret, options, p, gamma',ret,kw,p,g,'state',*reproduction(p,g,**kw),flush=True)
    return geo(p)[0]
z=test()
assert abs(test(n=4096)-z)<1.e-4
test(split=False)
test(ret=1.)
test(ret=.25)
test(ell=.15)
test(ell=.35)
test(T=.35)
test(T=.65)
test(h=.015)
