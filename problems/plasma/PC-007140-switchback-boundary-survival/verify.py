"""Exact 1D Hall propagation and observed erosion budgets."""
import numpy as np
from scipy.special import erf
from scipy.optimize import brentq

# Units are di and di / |Vn|. Complex u,b are transverse components.
def exact(W,ell,t,dx,box=131072.,D=0.):
    N=round(box/dx)
    x=(np.arange(N)-N//2)*dx
    k=2*np.pi*np.fft.fftfreq(N,d=dx)
    theta=(np.tanh((x+W/2)/ell)-np.tanh((x-W/2)/ell))*np.pi/2
    b=np.expm1(1j*theta)
    b0=np.fft.fft(b)
    # Fourier propagator for u0 = -b0 in the moving frame.
    a=k/2
    r=np.sqrt(1+a*a)
    p=np.exp(1j*t*(k+k*a)-D*k*k*t)
    c=np.cos(t*k*r)
    s=1j*np.sin(t*k*r)/r
    u1=p*b0*(-c+s*(a+1))
    b1=p*b0*(c+s*(a-1))
    u=np.fft.ifft(u1)
    B=1+np.fft.ifft(b1)
    E=abs(u)**2+abs(B-1)**2
    E0=2*np.sum(abs(b)**2)
    frac=E.sum()/E0
    assert abs(frac-2*np.sum(abs(b0)**2*np.exp(-2*D*k*k*t))/N/E0)<2e-11
    return np.array([B.real.min(),B.real[N//2],np.max(abs(B)),np.min(abs(B)),
                     frac,np.sum(E[abs(x)<=W/2])/E0])

W,ell=96.,4.
ts=[0.,ell**2,10*ell**2,.1*W**2,.4*W**2,.8*W**2]
print("t  min(By)  center(By)  max(Bt)  min(Bt)  total E/E0  core E/E0")
for t in ts:
    v=exact(W,ell,t,.5)
    w=exact(W,ell,t,.25)
    print(t,*np.round(w,6))
    assert np.max(abs(v-w))<.003
    if t==ell**2:
        assert w[0]<-.95 and w[3]<.98 and w[5]>.85
assert w[0]>0 and w[5]<.5
print("D=.1",*np.round(exact(W,ell,ts[-1],.5,D=.1),6))

def center(T):
    return 1-2*erf(1/(2*np.sqrt(-2j*T))).real
cross=brentq(center,.08,.6)
print("Fresnel center crossing T",round(cross,7))
print("uniform bound T",round(2/np.pi,7))
for w0 in (48,96,144):
    z=exact(w0,ell,cross*w0**2,.5)
    print("width, By center at Fresnel crossing",w0,round(z[1],6))
# Suen et al., Table 4. Numbers as displayed, magnitudes.
au=149597870.7
for W,Bi,Bn,vo,U,published in ((3570,4.8,1.,7.2,322,40),
                         (10100,9.7,.5,28.3,439,126),
                         (31700,7.5,.1,15.4,443,2005)):
    tau=W*Bi/(Bn*vo)
    d=tau*U/au
    # Include rounding of both fields and outflow speeds to one decimal.
    lo=W*(Bi-.05)/((Bn+.05)*(vo+.05))
    hi=W*(Bi+.05)/((Bn-.05)*(vo-.05))
    print("minutes, AU, duty for .2 AU, rounding window/min",
          *np.round([tau/60,d,d/.2,lo/60,hi/60],5))
    assert lo<60*published<hi
    n={3570:14.,10100:25.,31700:25.5}[W]
    travel=.2*au/U
    # Pure proton plasma. Induction scales rounded in km, s, nT, cm^-3.
    for den in ([n,30.] if W==31700 else [n]):
        di=228./np.sqrt(den)
        for field in (.1,1.):
            V=21.8*field/np.sqrt(den)
            T=V*di*travel/W**2
            tH=cross*W**2/(V*di)
            duty=.03
            q=max(0.,1-duty*travel/tau)
            bx=1-q+q*center(T)
            bound=1-2*q/np.sqrt(2*np.pi*T)
            print("n Bn V di T(erosion) T(travel) tH(min) q center bound",
                  *np.round([den,field,V,di,V*di*tau/W**2,T,tH/60,q,bx,bound],6))
            assert bound<=bx+1e-9
            if W==3570: assert q==0.
            if W!=3570: assert bx<0.
            # Propagate the full rounding interval of the electric-field budget.
            qlo=max(0.,1-duty*travel/lo)
            qhi=max(0.,1-duty*travel/hi)
            if W==3570: assert qhi==0.
            else: assert 1-qlo+qlo*center(T)<0.
print("PASS")
