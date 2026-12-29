"""2-D self-gravitating contraction with nonlinear vorticity and axial magnetic flux."""
from math import pi,sqrt,exp
import numpy as np
from scipy.fft import rfft2,irfft2,fftfreq,rfftfreq
from scipy.optimize import brentq
from scipy.special import erfi

T=2.
s=brentq(lambda s:sqrt(pi)*erfi(s)-T,0,2)
L=2*s*s
print('tau, contraction factor, density ratio %.3f %.7f %.7f'%(T,exp(-s*s),exp(L)))
nu=.005
eta=np.array([0.,.02,.01,.005])
def experiment(n,steps):
    # Vorticity and magnetic fields in normalized Fourier convention.
    k=fftfreq(n)*n
    x,y=np.meshgrid(k,rfftfreq(n)*n,indexing='ij')
    K=x*x+y*y
    anti=(abs(x)<n//3-.1)&(y<n//3-.1)
    inv=1/np.where(K==0,np.inf,K)
    weights=np.where(y>0,2.,1.)
    def power(f):
        return (weights*abs(f)**2).sum(axis=(-1,-2))
    state=np.zeros((5,n,n//2+1),complex)
    rng=np.random.default_rng(11247)
    for i in range(-6,7):
        for j in range(1,7):
            if 9<=i*i+j*j<=36:
                state[0,i,j]=np.exp(2j*pi*rng.random())
    state[0]/=sqrt((weights*abs(state[0])**2*inv).sum())
    state[1:,1,0]=-1j/sqrt(2)
    state[1:,-1,0]=1j/sqrt(2)
    diff=np.r_[nu,eta][:,None,None]
    def rhs(f):
        # u=(psi_y,-psi_x), omega=-laplacian psi
        ux,uy=irfft2(np.array([1j*y,-1j*x])*f[0]*inv,norm='forward',workers=1)
        adv=ux*irfft2(1j*x*f,norm='forward',workers=1)
        adv+=uy*irfft2(1j*y*f,norm='forward',workers=1)
        return -rfft2(adv,norm='forward',workers=1)*anti-diff*K*f
    h=T/steps
    accum=np.zeros(len(eta))
    # Integrate dissipative sink independently of the final magnetic norm.
    for _ in range(steps):
        a=rhs(state)
        b=rhs(state+.5*h*a)
        c=rhs(state+.5*h*b)
        d=rhs(state+h*c)
        for coeff,field in [(1,state),(2,state+.5*h*a),(2,state+.5*h*b),(1,state+h*c)]:
            f=field[1:]
            accum+=h*coeff/6*eta*power(f*np.sqrt(K))/power(f)
        state+=h/6*(a+2*b+2*c+d)
    W=power(state[1:])
    slope=1+np.log(W)/(2*L)
    grad=power(state[1:]*np.sqrt(K))/W
    tail=power(state[1:]*(K>=(n/4)**2))/W
    err=np.max(abs(accum+.5*np.log(W)))
    print('n=%d steps=%d log-budget residual %.2g'%(n,steps,err))
    print('eta  B-rms  slope  unmixed  grad-ratio  tail-power')
    for i,e in enumerate(eta):
        print('%.3f %.5f %.6f %.6f %.4f %.2g'%(e,sqrt(W[i])*exp(L),slope[i],
              1-e*T/L,grad[i],tail[i]))
    assert err<1.e-5 and abs(slope[0]-1)<1.e-5
    assert np.all((slope[1:]>0)&(slope[1:]<1-eta[1:]*T/L))
    return slope
a=experiment(72,160)
b=experiment(108,240)
c=experiment(144,320)
print('Largest change for positive diffusivities, last two grids %.6g'%max(abs((b-c)[1:])))
