"""Independently contract ordered velocity-gradient products in the two reference fields.
SPDX-License-Identifier: Apache-2.0
"""
from pathlib import Path
from functools import lru_cache
import hashlib,sys
import numpy as np
from scipy.fft import irfft2,rfft2,rfftfreq,fftfreq
root=Path(__file__).parent
for key,N in [('c',320),('d',480)]:
    if len(sys.argv)>1 and key not in sys.argv[1:]:continue
    path=root/(key+'4.npy')
    ref=np.load(root/(key+'.npz'))
    assert hashlib.sha256(path.read_bytes()).hexdigest()==ref['sha256'][0]
    u=np.zeros((2,N,N//2+1),complex)
    a=np.load(path)
    r=N//4
    u[:,:r,:r]=a[:,:r]
    u[:,1-r:,:r]=a[:,r:]
    x=np.rint(rfftfreq(N)*N)
    y=np.rint(fftfreq(N)*N)[:,None]
    shell=np.rint(np.hypot(x,y)).astype(int)
    dk=ref['dk']
    x,y=x*dk,y*dk
    @lru_cache(maxsize=8)
    def low(n):return irfft2(u*(shell<=n))
    def strain_flux(test,advector,band):
        f=u*band
        adv=-advector[0]*irfft2(1j*x*f)-advector[1]*irfft2(1j*y*f)
        return np.sum(test*adv)/N**2,adv
    A=low(N)
    error=[]
    for j,m in enumerate(ref['shells']):
        z=low(m)
        net,_=strain_flux(z,A,True)
        assert abs(net-ref['budget'][0,1,m])<2e-5
        for i,s in enumerate([2,4,8]):
            lo=(shell+.5)*s<=m+.5
            hi=shell+.5<=(m+.5)*s
            U=irfft2(u*lo)
            Z=z-U
            B=hi&~lo
            mid,_=strain_flux(Z,A-U,~lo)
            loc,_=strain_flux(Z,irfft2(u*B),B)
            work,adv=strain_flux(z,U,True)
            # 2D projected norm is the squared transverse component.
            F=rfft2(adv)/N**2
            transverse=(x*F[1]-y*F[0])[shell==m]
            den=np.broadcast_to(x*x+y*y,shell.shape)[shell==m]
            weight=np.broadcast_to(np.where(x==0,1.,2.),shell.shape)[shell==m]
            power=np.sum(weight*abs(transverse)**2/den)
            error.append(np.abs(np.array([net-mid,mid-loc,loc,power,work])-ref['tri'][0,j,i]))
    amax=np.max(error,axis=0)
    assert max(amax)<2.e-5
    print(key,'reference field verified, max abs. errors IR, UV, band, power, low work')
    print(np.round(amax,10))
print('PASS')
