"""Analytic moment checks and a synthetic finite-mode test. No in-situ data."""
import itertools
from math import comb,cos,sin,log,exp,atan2
import numpy as np

def wrapped(r,n):
    # For a wrapped normal with E exp(i phi)=r, E exp(i h phi)=r**(h*h).
    acc=0.
    for axis in ('real','imag'):
        m=[]
        for p in range(5):
            m.append(sum(comb(p,j)*r**((p-2*j)**2)*
                        (1 if axis=='real' else (-1)**j/(1j**p)) for j in range(p+1)).real/2**p)
        # Expand the fourth moment of the sum of iid components by index coincidence.
        s=(n*m[4]+4*n*(n-1)*m[3]*m[1]+3*n*(n-1)*m[2]**2+
           6*n*(n-1)*(n-2)*m[2]*m[1]**2+n*(n-1)*(n-2)*(n-3)*m[1]**4)
        acc+=s/n**4
    return acc

K=39.
for r in [0.,2**(-.5),1.]:
    print("wrapped E phase %.6f K_N for N=1,8,64,1024 and limit"%r,
          *["%.6f"%(3+(K-3)*wrapped(r,n)) for n in (1,8,64,1024)],
          "%.6f"%(3+(K-3)*r**4))
    assert abs(wrapped(r,1024)-r**4)<.003

# Different phase law for an exact independent check of finite-mode projection.
# Bath amplitudes are projected by I-u u^T. Quadratures of X independently
# take values 0,+sqrt(K),-sqrt(K) with total active probability 1/K.
N=8
r=.7
u=np.ones(N)/np.sqrt(N)
P=np.eye(N)-np.outer(u,u)
x=np.array([0,np.sqrt(K),-np.sqrt(K)])
p=np.array([1-1/K,.5/K,.5/K])
fourth=0
for signs in itertools.product((-1,1),repeat=N):
    row=u*(r+1j*np.array(signs)*np.sqrt(1-r**2))
    m=row@u
    G=np.linalg.norm(row@P)**2
    assert abs(G+abs(m)**2-1)<1.e-12
    a=x[:,None]*m.real-x[None,:]*m.imag
    assert abs(p@(a*a+G)@p-1)<1.e-12
    fourth+=p@(a**4+6*G*a*a+3*G**2)@p/2**N
pred=3+(K-3)*(r**4+(1-r*r)**2*(3*N-2)/N**3)
assert abs(pred-fourth)<1.e-11
print("two-point phases 256 configurations, direct and predicted %.8f %.8f"%(fourth,pred))
# Relative detuning of order one in the KAW example vs fixed spread in a harmonic.
print("independent one-e-fold bands: step, K constant phase variance, K shrinking variance")
for m in (0,1,2,4,8,20):
    v=.2
    cum=v*sum(exp(-j) for j in range(m))
    print(m,"%.6f %.6f"%(3+(K-3)*exp(-2*v*m),3+(K-3)*exp(-2*cum)))
# An independent intensity multiplier and independent Gaussian readout.
M=1.5
out=[]
for c,w,noise in [(1.,3.,1.25),(2.,1.,.2)]:
    V=c+w
    target=M*(3+(K-3)*(c/V)**2)
    raw4=target*V*V+6*noise*V+3*noise**2
    raw2=V+noise
    corr=3+(raw4-3*raw2**2)/(raw2-noise)**2
    invariant=(corr/M-3)*(1+w/c)**2
    assert abs(invariant-(K-3))<1.e-12
    out.append(corr)
    print("C W raw K corrected K invariant",c,w,"%.5f %.5f %.5f"%(raw4/raw2**2,corr,invariant))
assert out[0]<out[1]
print("noise transfer for same flat unit noise per probe on 0<f<0.01, lag=1")
u=.01
print("spatial %.9f temporal %.9f"%(2*u,2*u-sin(2*np.pi*u)/np.pi))
