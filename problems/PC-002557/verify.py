import numpy as np
from itertools import product
from math import sqrt,sin,cos
x=np.array(list(product((0,1),repeat=4)))
a=np.sqrt([2,3,5,7]);a/=sum(a)
A=(x-.5)@a
J={(0,1):1,(0,2):2,(2,3):3}
B=np.diag((2*x[:,0]-1)*(2*x[:,3]-1)/4).astype(complex)
for (i,j),c in J.items():
    for u,r in enumerate(x):
        if r[i] and not r[j]:
            s=r.copy()
            s[i],s[j]=0,1
            v=np.flatnonzero((x==s).all(axis=1))[0]
            B[v,u]=1j*c
            B[u,v]=-1j*c
# use vacuum spacing to recover the missing normalization
def shifted(t):
    E=np.linalg.eigvalsh(np.diag(A)+t*B)
    E=E[np.argsort(np.argsort(A))]
    return E/np.sqrt(np.mean(E*E))
h=1e-5
Z=shifted(0)
F=(shifted(h)-shifted(-h))/(2*h)
S=(shifted(h)+shifted(-h)-2*Z)/(2*h*h)
scale=-2*Z[0]
diag=F/scale
V=(S-S[0]/Z[0]*Z)/scale
if np.max(abs(diag-B.diagonal()))>1e-6:
    raise RuntimeError('diagonal')
for i in range(4):
    r=V[1<<(3-i)]
    pred=sum(c*c/(a[i]-a[v if i==u else u]) for (u,v),c in J.items() if i in (u,v))
    print(i,'second coefficient',r,pred)
    if abs(r-pred)>1e-4:
        raise RuntimeError('hopping')
for t in [2,3,17,101,256]:
    r=np.prod([cos(t/2**j) for j in range(1,11)])
    if abs(r-sin(t)/(1024*sin(t/1024)))>1e-12 or abs(r)>np.pi/(2*t):
        raise RuntimeError('records')
# group-velocity packet, large periodic box, normalized sine window
L,w,t=16384,128,600
q=np.arange(L)-L//2
psi=np.where(abs(q)<w,np.cos(q*np.pi/(2*w)),0)
psi/=np.linalg.norm(psi)
k=np.fft.fftfreq(L)*2*np.pi
p=abs(np.fft.ifft(np.fft.fft(psi)*np.exp(-2j*t*np.sin(k))))**2
print('packet center, rms w.r.t. ray',np.dot(p,q),np.sqrt(np.dot(p,(q-2*t)**2)))
if np.dot(p,(q-2*t)**2)>(w+np.pi*t/w)**2:
    raise RuntimeError('packet')
