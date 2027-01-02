"""Independent finite mesh and wall boundary-value checks for PC-3509."""
import numpy as np
from scipy.linalg import solve_banded
from spectra import slope,water,solve
def finite(n,g,b=1):
    # n cells per side. All modes in disk of radius n, no rectangular corners.
    m=np.arange(-n,n+1)
    x=m[:,None]/n
    y=m[None,:]/n
    q2=x*x+y*y
    h=q2+g*g
    # per-vector energy before shell summation
    p=(q2/h**2)*(1./h**1.5+b/h**2)
    ok=(q2>0)&(q2<=1)
    rms=np.sqrt(np.sum((q2*p)[ok])/np.sum(p[ok]))
    # log regression with 24 equal-log bins and actual continuum shell widths
    slopes=[]
    for lo,hi in [(.2,.4),(.6,.8)]:
        ed=np.geomspace(lo,hi,25)
        u=(q2>=lo**2)&(q2<hi**2)
        w,v=np.histogram(np.sqrt(q2[u]),bins=ed,weights=p[u])
        beta=-np.polyfit(.5*np.log(ed[1:]*ed[:-1]),np.log(w/np.diff(ed)),1)[0]
        slopes.append(beta)
    print('grid',n,1/(2*np.pi*rms),*slopes)
def profile(q,N,H=100):
    # solve -u'' + q^2 u = q with u=0 at both walls
    mat=np.zeros((3,N-1))
    mat[0,1:]=mat[2,:-1]=-(N/H)**2
    mat[1,:]=q*q+2*(N/H)**2
    return solve_banded((1,1),mat,np.full(N-1,q))[N//2-1]
def wall(n):
    q=np.geomspace(2*np.pi/126,2*np.pi/10,801)
    en=np.array([profile(x,n)**2/x for x in q])
    print('wall',n,abs(en/water(q)-1).max(),-np.polyfit(np.log(q),np.log(en),1)[0])
def closed(g,b=1):
    # y = x^2 + g^2, x^3 dx = (y-g^2) dy/2
    def moment(i):
        z=g*g
        def J(r):return ((1+z)**(1-r)-z**(1-r))/(1-r) if r!=1 else np.log1p(1/z)
        def K(r):return J(r-1)-z*J(r) if i==0 else J(r-2)-2*z*J(r-1)+z*z*J(r)
        return (K(3.5)+b*K(4))/2
    return np.sqrt(moment(1)/moment(0))
if __name__=='__main__':
    g=solve(1.)
    print('rms check',g,closed(g),1/(4*np.pi))
    assert abs(4*np.pi*closed(g)-1)<1.e-8
    for n in (256,512,1024):
        finite(n,g)
        wall(n)
