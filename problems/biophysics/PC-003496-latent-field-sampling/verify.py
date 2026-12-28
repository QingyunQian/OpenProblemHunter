"""Massive Green function, side-information bounds and binary-site entropy."""
import numpy as np
from scipy.special import expit, xlogy
from scipy.integrate import quad
rng=np.random.default_rng(16471)
for L in (32,64,128,256,512,1024):
    p=2*np.pi*np.fft.fftfreq(L)
    a=1/(1+L**2*(4*np.sin(p[:,None]/2)**2+4*np.sin(p/2)**2))
    c=np.fft.ifft2(a).real*L**2
    D=c[0,0]
    assert abs(a.sum()-D)<1.e-10 and abs(c.mean()-1)<1e-10
    assert abs(np.mean(c*c)-np.sum(a*a))<1e-10
    def entropy(y):
        w=expit(y);return (-xlogy(w,w)-xlogy(1-w,1-w))*np.exp(-y*y/(2*D))/np.sqrt(2*np.pi*D)
    ce=quad(entropy,-40,40)[0]
    print("L,var,var-log/(2pi),binary-single MI, L2",L,D,D-np.log(L)/(2*np.pi),np.log(2)-ce,np.mean(c*c))
    for side in (2,4,8):
        K=side**2
        patch=np.indices((side,side)).reshape(2,-1)
        loc=patch
        rows=[]
        for j in range(17):
            if j:loc=np.array(np.unravel_index(rng.choice(L**2,K,replace=False),(L,L)))
            C=c[(loc[0,:,None]-loc[0])%L,(loc[1,:,None]-loc[1])%L]
            assert np.linalg.eigvalsh(C)[0]>0
            # Continuous latent observations are an upper bound on any binary estimator.
            red=np.ones(K)@np.linalg.solve(C,np.ones(K))
            assert -1e-10<=red<=1+1e-10
            l2=np.sum((C/D-np.eye(K))**2)
            rows.append([red,l2])
        print("K",K,"zero-mode continuous reduction, squared offdiag HS patch / mean scattered",
              np.round(rows[0],5),np.round(np.mean(rows[1:],0),5))
# Scalar local asymptotic normal experiment compared with direct integration.
# Normalized sign law with private N(0,1) noise, common shift b*x/sqrt(K).
from scipy.special import ndtr
from scipy.stats import binom
from numpy.polynomial.hermite import hermgauss
z,w=hermgauss(96);z*=np.sqrt(2);w/=np.sqrt(np.pi)
for b in (.7,1.4):
    pred=1/(1+2*b*b/np.pi)
    for K in (10,100,1000):
        q=binom.pmf(np.arange(K+1)[None,:],K,ndtr(b*z[:,None]/np.sqrt(K)))
        v=w@q
        loss=1-np.sum(((w*z)@q)**2/np.maximum(v,1e-200))
        print("Gaussian sign benchmark",b,K,loss,pred)
        if K==1000:assert abs(loss-pred)<.003
