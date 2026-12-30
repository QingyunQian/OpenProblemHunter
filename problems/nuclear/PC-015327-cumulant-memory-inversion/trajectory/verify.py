"""Conservative three-carrier Bjorken lattice. fm and MeV."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import ndtr
def run(n,D,a=.04,b=.12,width=1.,hot=30):
    L=6.
    h=L/n
    z=np.arange(n)*h-L/2
    # independent Gaussian rapidity blur and a fixed pT selection, not a detector fit
    A=.62*(ndtr((.5*width-z)/.35)-ndtr((-.5*width-z)/.35))
    mu=A.mean()
    f1=np.mean(A*np.exp(2j*np.pi*z/L))
    f2=np.mean(A*np.exp(4j*np.pi*z/L))
    c=abs(f1)**2
    d=(f1*f1*f2.conjugate()).real
    i,j=np.indices((n,n))
    X,Y=i*2*np.pi/n,j*2*np.pi/n
    H=np.cos(X)+np.cos(Y)+np.cos(X-Y)
    G=np.cos(X+Y)+np.cos(2*X-Y)+np.cos(2*Y-X)
    target=a*H+b*G
    assert (1+target).min()>0
    u=np.arange(n)[:,None,None]
    two=(A[u]*A[(u+i)%n]).mean(axis=0)
    three=(A[u]*A[(u+i)%n]*A[(u+j)%n]).mean(axis=0)
    def facts(p):
        m1=3*mu
        m2=6*np.mean(p*two)
        m3=6*np.mean(p*three)
        return np.array([m2-m1*m1,m3-3*m1*m2+2*m1**3])
    ref=np.array([-3*mu**2,6*mu**3])
    change=np.array([6*a*c,-36*mu*a*c+18*b*d])
    assert np.allclose(facts(1+target),ref+change)
    def lap(r):
        y=-6*r
        for sign in [1,-1]:
            y=y+np.roll(r,sign,0)+np.roll(r,sign,1)+np.roll(r,(sign,sign),(0,1))
        return y
    def rhs(t,p):return (D/(t*h)**2*lap(p.reshape(n,n)/(1+target*((10-t)/7)))).ravel()
    assert abs(rhs(3.,(1+target).ravel())).max()<1e-10
    hist=solve_ivp(rhs,[3,10],(1+target).ravel(),rtol=2e-10,atol=1e-12)
    assert hist.success and hist.y.min()>0 and abs(hist.y.mean(axis=0)-1).max()<2e-11
    v=facts(hist.y[:,-1].reshape(n,n))
    lag=hot*(v-ref)/change
    # response about zero amplitude at finite n
    k=2*np.pi/n
    l2=4*(1-np.cos(k))/h**2
    l3=(4*(1-np.cos(k))+2*(1-np.cos(2*k)))/h**2
    from scipy.integrate import quad
    def shift(l):return hot/7*quad(lambda t:np.exp(-D*l*(1/t-1/10)),3,10)[0]
    a2,b3=shift(l2),shift(l3)
    linear=np.array([a2,(-36*mu*c*a*a2+18*d*b*b3)/change[1]])
    print('n D a b window',n,D,a,b,width,'F2,F3',v,'apparent MeV',lag,'linear',linear)
    if n==32 and D==6 and b==.12: print('cold, hot minus cold',ref,change)
    if a<1e-4: assert np.allclose(lag,linear,atol=.01)
    return lag
for D in (0,1,3,6,12,20):run(32,D)
for b in (-.12,0,.12):run(32,12,b=b)
for width in (.5,1.6):run(32,12,width=width)
run(32,12,.000004,.000012)
q=run(48,12)
w=run(64,12)
print('refinement',w-q)
assert max(abs(w-q))<.2
# Exact failure of inverse map, using window size as a continuous parameter.
from scipy.optimize import brentq
def slope(width,n=64):
    z=np.arange(n)*6/n-3
    A=.62*(ndtr((.5*width-z)/.35)-ndtr((-.5*width-z)/.35))
    f=np.mean(A*np.exp(2j*np.pi*z/6))
    f2=np.mean(A*np.exp(4j*np.pi*z/6))
    return -36*A.mean()*.04*abs(f)**2+18*.12*(f*f*f2.conjugate()).real
critical=brentq(slope,.5,1.)
print('zero sensitivity width',critical,'hot minus cold on either side',slope(.5),slope(1.))
assert abs(slope(critical))<1e-14
for width in [critical-.005,critical+.005]:
    assert abs(run(64,12,width=width)[1])>100
# Also check nonsingular examples.
for b in [-.12,0]:
    lag=run(64,12,b=b)
    assert min(lag)>0 and max(lag)<12
