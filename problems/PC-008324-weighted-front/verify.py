import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
from scipy.fft import dst
from scipy.optimize import brentq
I=np.eye(2);X=I[::-1];Z=np.diag([1.,-1.]);Y=1j*X@Z
def at(n,p):
    u=np.array([[1.]])
    for j in range(n):u=np.kron(u,p.get(j,I))
    return u
def gate(A,B,theta):
    U=np.cos(theta)*np.eye(len(A))-1j*np.sin(theta)*B
    return U.conj().T@A@U
def c(A,B):return np.linalg.norm(A@B-B@A,'fro')**2/len(A)
# Operator order. Time order of physical pulses is reversed.
for n in [4,7]:
    A=at(n,{0:(X+Z)/np.sqrt(2)})
    for j in range(1,n-1):
        A=gate(A,at(n,{(j-1)//2:Z,j:X}),np.pi/4)
    w=np.arange(1,n,dtype=float);w/=sum(w)
    for t in [0.113,0.293,brentq(lambda s:np.cos(4*w*s).prod()-.5,0,np.pi/(8*max(w)))]:
        B=A
        for j,v in enumerate(w):B=gate(B,at(n,{j:Z,n-1:X}),t*v)
        y=np.array([c(B,at(n,{j:Z}))for j in range(n)])
        assert np.max(abs(y[:-1]-2))<1e-12
        assert abs(y[-1]-(1-np.cos(4*w*t).prod()))<1e-12
    print(n,'bridge',y.round(6))
# Compare the true spin dynamics against the free string walk.
from scipy.linalg import expm
for m in [3,6]:
    H=sum(at(m,{j:Y,j+1:X}) for j in range(m-1))*.5
    U=expm(-1j*H*1.731)
    A=U.conj().T@at(m,{0:X})@U
    p=abs(expm(-1j*1.731*(np.eye(m,k=1)+np.eye(m,k=-1)))[:,0])**2
    assert max(abs(c(A,at(m,{j:X}))-4*p[j+1:].sum())for j in range(m))<1e-12
    print('exact spin vs walk',m,'passed')
# Long path with a folded continuation. Verify simultaneous tolerance
# and the exact diagonal-ensemble formula at several sizes.
for n in [16,64,256,1024]:
    m=64*n
    q=np.arange(1,m+1)*np.pi/(m+1)
    a=np.sqrt(2/(m+1))*np.sin(q)
    late=4*(1-(np.arange(1,n+1)+.5)/(m+1))
    err=[]
    for t in np.linspace(4*n,8*n,17):
        b=dst(np.exp(-2j*t*np.cos(q))*a,type=1,norm='ortho')
        err.append(max(abs(4*(1-np.cumsum(abs(b[:n])**2))/late-1)))
    assert max(err)<.02
    print('N',n,'max fractional error %.6f'%max(err))
# Full Pauli superoperator test of the weighted level bound.
import itertools
n=4;levels=[0,2,3,3]
words=list(itertools.product(range(4),repeat=n))
B=np.array([at(n,{j:[I,X,Y,Z][a]for j,a in enumerate(w)})for w in words])
l=np.array([max([levels[j]for j,x in enumerate(w) if x]+[0])for w in words])
edges=[(.8,{0:X,1:X}),(.5,{1:Z,2:Y,3:X}),(.7,{3:Y,2:Z}),(.2,{0:X,3:X})]
H=sum(w*at(n,p)for w,p in edges)
L=B.reshape(256,-1).conj()@(H@B-B@H).reshape(256,-1).T/16
speed=np.linalg.norm((l[:,None]-l[None,:])*L,2)
def bounds(p):return min(levels[j]for j in p),max(levels[j]for j in p)
bound=2*max(sum(w*(b-a) for w,p in edges for a,b in [bounds(p)] if a<=r<=b) for r in levels)
assert speed<=bound+1e-12
print('level speed %.6f <= %.6f'%(speed,bound))
