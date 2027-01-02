import numpy as np
from itertools import product
eye=np.eye(3)
def shell(m,K):
    data=np.zeros(3)
    count=0
    for k in product(range(-3,4),repeat=3):
        if sum(j*j for j in k)!=m:continue
        count+=1
        n=np.asarray(k)/np.sqrt(m)
        P=eye-n[:,None]*n
        for i in range(3):
            for sign in [-1,1]:
                h=k-sign*K*eye[i]
                C=eye-np.outer(h,h)/(h@h)
                for j,s in enumerate([sign*1j,1]):
                    f=(eye[(i+1)%3]+s*eye[(i+2)%3])/np.sqrt(2)
                    L=P@((n@f)*eye+np.outer(f,n))
                    w=L@C
                    data[j]+=np.linalg.norm(w)**2
                    if j==0:data[2]+=(np.conj(w)*(1j*np.cross(n,w.T)).T).sum().real
    assert abs(data[0]-data[1])<1.e-10
    return data[0]/count,data[2]/data[0]
for m in [1,2,3,5,6,9]:
    for K in (20,80):
        x,y=shell(m,K)
        print(m,K,'trace %.8f signed/total %+.7f'%(x,y))
