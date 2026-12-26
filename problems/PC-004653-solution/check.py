# SPDX-License-Identifier: Apache-2.0
import numpy as np
from scipy.linalg import solve,eigh

def scan(temp, harmonics=72,k=2):
    x=np.arange(2048)*2*np.pi/2048
    V=temp*np.cos(x)
    dV=-temp*np.sin(x)
    d2V=-V
    W=np.exp(-V)
    W=W/W.sum()
    root=np.sqrt(W)
    def S(q):
        return 1+np.cos(np.outer(q,x))@W
    def c(q):
        return np.cos(np.outer(q,x)).T
    T=[0,.01,.1,.2,.5]
    i=np.arange(harmonics)
    basis=c(i)*np.sqrt(2/len(x))
    basis[:,0]/=np.sqrt(2)
    H=np.diag(2*i*i+k*k/2)+basis.T@((.5*dV**2-d2V)[:,None]*basis)
    eig,U=eigh(H)
    mode=U.T@basis.T
    rho=2*np.cos(k*x/2)
    f=root*(k*k*(1/S(k)[0]-1)*rho+2*k*np.sin(k*x/2)*dV)
    assert abs((root*rho)@f)<1e-10
    def kernel(g):
        return np.exp(-np.outer(T,eig))@(mode@g)**2/(2*k*k)
    truth=kernel(f)
    vals=[]
    for J in (2,4,8,16,32,64,128,256):
        n=np.arange(J+1)
        n=n[n!=k//2]
        B=root[:,None]*(rho[:,None]+2*c(n))
        diag=4*S(k//2+n)*S(k//2-n)*(1+(n==0))
        G=B.T@B
        b=B.T@f
        proj=B@solve(G,b,assume_a='pos')
        gauss=B@(b/diag)
        vals.append((J,np.linalg.cond(G),np.linalg.norm(f-proj),kernel(proj),kernel(gauss)))
    return truth,vals
np.set_printoptions(precision=8)
for temp in (1.5,3.):
    truth,data=scan(temp,harmonics=320)
    print("beta amplitude",temp,"unprojected",truth)
    print("J condition relative residual and kernel ratios t=0,.01,.1,.2,.5")
    for j,cond,res,p,d in data:
        print(j,round(cond,2),round(res/np.sqrt(8*truth[0]),6))
        print("full",p/truth)
        print("fact",d/truth)
    # Increase the dynamical Fourier space beyond the largest doublet.
    t2,data2=scan(temp,harmonics=384)
    err=max(np.max(abs(t2-truth)),max(np.max(abs(a[i]-b[i])) for a,b in zip(data,data2)
        for i in (3,4)))
    print("absolute change for truth, full all J and diagonal all J",err)
    assert err<1e-8
