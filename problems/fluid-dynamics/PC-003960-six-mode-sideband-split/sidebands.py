"""Sideband covariance test on complete cubic shells."""
import numpy as np
from itertools import product
eye=np.eye(3)
def helicity(n):
    return 1j*np.cross(n,eye).T
def shell(m,K,chi):
    data=np.zeros((2,2))
    prediction=np.zeros(2)
    count=0
    for k in product(range(-3,4),repeat=3):
        if sum(j*j for j in k)!=m:continue
        count+=1
        n=np.asarray(k)/np.sqrt(m)
        r=np.sqrt(m)/K
        P=eye-np.outer(n,n)
        for i in range(3):
            for sign in [-1,1]:
                h=k-sign*K*eye[i]
                c=sign*n[i]
                s2=1-c*c
                D=np.linalg.norm(h)/K
                Q=eye-np.outer(h,h)/(h@h)+chi*helicity(h/np.linalg.norm(h))
                assert np.linalg.eigvalsh(Q).min()>-1e-12
                for j,z in enumerate([sign*1j,1.]):
                    f=(eye[(i+1)%3]+z*eye[(i+2)%3])/np.sqrt(2)
                    L=P@((n@f)*eye+np.outer(f,n))
                    V=L@Q@L.conj().T
                    data[j]+=[np.trace(V).real,np.trace(helicity(n)@V).real]
                prediction+=s2*np.array([.5*(1+((2*c-r)**2+1)/D**2)-chi/D,
                                           (2*c-r)*(1/D**2-chi/D)])
    assert np.allclose(data[0],prediction,rtol=0,atol=2e-10)
    if chi==0:assert abs(data[0,0]-data[1,0])<1e-10 and abs(data[1,1])<1e-10
    if m==1:assert abs(data[0,0]/data[1,0]-1+chi/np.sqrt(1+1/K**2))<1e-12
    return data/count
for m in [1,2,3,5,6,9]:
    for K in (20,80):
        ref=shell(m,K,0)
        for chi in [-1.,-.4,.4,1.]:
            test=shell(m,K,chi)
            assert abs(test[1,0]-ref[1,0])<1e-11
        if m<=3:
            print(m,K,'J/T at zero helicity %+.7f, ABC/CBA power at chi=.4 %.7f'%(
                  ref[0,1]/ref[0,0],shell(m,K,.4)[0,0]/ref[1,0]))
print('60 covariance and shell checks passed')
