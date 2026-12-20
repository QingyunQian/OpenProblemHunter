"""Spin-asymmetry bounds and independent time evolutions on a Fourier box."""
import os
for key in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
from math import pi,exp,sqrt,factorial
from itertools import product
from scipy.integrate import solve_ivp
from scipy.linalg import block_diag

B=.25
T=pi
X=np.array([[0.,1.],[1.,0.]])
Y=np.array([[0.,-1j],[1j,0.]])
Z=np.diag([1.,-1.])
I=np.eye(2)
ax,ay,az=[np.kron(X,m) for m in (X,Y,Z)]
beta=np.kron(Z,I)

def bounds():
    a=.16
    x=3*pi*a/8
    d=sqrt(1+3*B**2)-1
    h=d*pi/2
    rem=exp(x)-1-x
    lo=x*sqrt((2+d)/(2+2*d))*(1-h*h/2)-rem
    hi=x*(1/6+h)+rem
    w2=(2/(3*B))**3
    print('continuum pulse area %.10f d %.10f remainder %.10f, w squared norm %.10f'%(x,d,rem,w2))
    print('continuum p=0 up >= %.9f down <= %.9f ratio >= %.9f'%(w2*lo**2,w2*hi**2,(lo/hi)**2))
    assert lo>hi>0
    # Check Fourier convention and rotating helicity at zero momentum.
    grid=np.linspace(0,T,4096,endpoint=False)
    for sigma,target in [(1,3/8),(-1,1/16)]:
        amp=np.mean(np.sin(grid)**4*np.exp(2j*(1-sigma)*grid))
        assert abs(amp-target)<1e-13

def setup(den):
    pts=np.array(list(product(range(-1,2),repeat=3)),float)
    diff=pts[:,None,:]-pts[None,:,:]
    mat=np.prod(np.maximum(1-abs(diff)/den,0)/den,axis=2)
    assert np.linalg.norm(mat,2)<=1+1e-12
    plus,minus,free=[],[],[]
    for x,y,z in pts*(B/den):
        E=sqrt(1+x*x+y*y+z*z)
        W=(x*X+y*Y+z*Z)/(E+1)
        c=sqrt((1+E)/(2*E))
        plus.append(c*np.vstack([I,W]))
        minus.append(c*np.vstack([-W,I]))
        free.append(beta+x*ax+y*ay+z*az)
    return block_diag(*free),np.kron(mat,ax),np.kron(mat,ay),block_diag(*plus),block_diag(*minus)

def direct(H,V,W,start,a):
    def rhs(t,y):
        return (-1j*((H+a*np.sin(t)**4*(V*np.cos(2*t)+W*np.sin(2*t)))@y.reshape(start.shape))).ravel()
    sol=solve_ivp(rhs,(0,T),start.ravel(),method='DOP853',rtol=5e-12,atol=1e-13)
    assert sol.success
    return sol.y[:,-1].reshape(start.shape)

def series(H,V,W,start,a,steps,order):
    # Sine powers are expanded in integer harmonics and propagated by
    # the Taylor recursion at fixed coupling. Compare with direct quadrature.
    h=T/steps
    y=start.copy()
    F={0:3/8,1:-1/4,-1:-1/4,2:1/16,-2:1/16}
    for s in range(steps):
        c=np.array([[np.exp(2j*r*s*h)*(2j*r*h)**k/factorial(k) for r in range(-3,4)]
                    for k in range(order)])
        xm=a*c@np.array([(F.get(r-1,0)+F.get(r+1,0))/2 for r in range(-3,4)])
        ym=a*c@np.array([(F.get(r-1,0)-F.get(r+1,0))/(2j) for r in range(-3,4)])
        coeff=[y]
        for k in range(order):
            sx=sum(xm[j]*coeff[k-j] for j in range(k+1))
            sy=sum(ym[j]*coeff[k-j] for j in range(k+1))
            coeff.append((-1j*h/(k+1))*(H@coeff[k]+V@sx+W@sy))
        y=sum(coeff)
    return y

def test(a,den):
    H,V,W,P,N=setup(den)
    assert np.linalg.norm(P.conj().T@N)<1e-13
    assert np.linalg.norm(N.conj().T@N-np.eye(N.shape[1]))<1e-13
    Y=direct(H,V,W,N,a)
    D=P.conj().T@Y
    n=np.sum(abs(D)**2,axis=1).reshape(-1,2)
    Y1=series(H,V,W,N,a,8,10)
    Y2=series(H,V,W,N,a,16,18)
    err1,err2=[np.linalg.norm(y-Y) for y in (Y1,Y2)]
    print('a %.2f b/dk %d, Nbox %.9f, p0 cells %.9f %.9f, sector sums %.9f %.9f'%
         (a,den,n.sum(),*n[13],*n.sum(axis=0)))
    print('propagation differences %.3e %.3e, orthogonality residual %.3e'%
          (err1,err2,np.linalg.norm(Y.conj().T@Y-np.eye(Y.shape[1]))))
    assert err1>err2 and err2<1e-9 and n.max()<1+1.e-9
    if den==1:
        # Only zero transfer survives. Compare to the exact rotating-frame
        # two-level area law in the resonant zero-momentum block.
        pred=np.sin(a*3*pi/8)**2
        assert abs(n[13,0]-pred)<1.e-10
        print('resonant area law %.9f'%pred)

if __name__=='__main__':
    bounds()
    for a in (.16,1.20):
        for den in (1,2):
            test(a,den)
