import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from itertools import combinations_with_replacement,product
from collections import Counter
import numpy as np
from math import sqrt,comb
from scipy.optimize import brentq
from scipy.linalg import eigh
from scipy.special import eval_genlaguerre,gammaln
def cosine(q,N):
    i,j=np.indices((N,N));a=np.minimum(i,j);b=np.maximum(i,j)
    return np.cos((b-a)*np.pi/2)*q**(b-a)*np.exp(-.5*q*q+.5*(gammaln(a+1)-gammaln(b+1)))*eval_genlaguerre(a,b-a,q*q)
def element(N):
    x=.35;y=.70;E=.3
    H=np.diag(np.arange(N))+E*cosine(x,N)
    G=-cosine(y,N)
    def W(F):
        e=eigh(H+F*G,eigvals_only=True)[:7]
        return e-e[0]-np.arange(7)*(e[1]-e[0])
    f=brentq(lambda f:W(f)[2],0,.08,xtol=1e-15)
    e=W(f)
    assert np.min(e[3:])>0 and abs(e[2])<1e-12
    print('cutoff',N,'second magnitude',round(f,13),'energies',e[2:].round(12))
    if N==60:
        U=e[3]
        a,v=eigh(H+f*G)
        B=np.diag(np.sqrt(np.arange(1,N)),1)
        print('U3/bare',U,'W(n)/C(n,3)/U3',[round(e[n]/comb(n,3)/U,5)for n in range(3,7)])
        print('ladder ratios',np.abs(np.diag(v.T@(B+B.T)@v,1)[:6]/np.sqrt(np.arange(1,7))).round(7))
        for rel in [1e-4,1e-3]:print('relative knob shift, W2/U3',rel,round(W(f*(1+rel))[2]/U,8))
for cut in (24,40,60):element(cut)
def basis(n,d):return {x:i for i,x in enumerate(combinations_with_replacement(range(d+1),n))}
def maps(n,d,r):
    s,t=basis(n,d),basis(n-r,d)
    mat=np.zeros((d*r+1,len(t),len(s)))
    for w in product(range(d+1),repeat=r):
        k=sum(w);b=sqrt(np.prod([comb(d,i)for i in w])/comb(r*d,k))
        for v,i in t.items():
            u=list(v);a=b
            for j in w:
                u.append(j);a*=sqrt(u.count(j))
            mat[k,i,s[tuple(sorted(u))]]+=a
    return mat
def null(d):
    n=6;s=basis(n,d)
    A=maps(n,d,3).reshape(-1,len(s))
    H=A.T@A/6
    j=np.array([sum(v) for v in s])
    Z=[];gap=np.inf
    for k in np.unique(j):
        i=np.nonzero(j==k)[0]
        e,U=np.linalg.eigh(H[np.ix_(i,i)])
        gap=min(gap,e[e>1e-9].min(initial=np.inf))
        for v in U[:,e<1e-9].T:
            x=np.zeros(len(j));x[i]=v;Z.append(x)
    print('d,dim,nullity,gap',d,len(s),len(Z),gap,flush=True)
    if not Z:return
    Z=np.array(Z).T
    assert np.linalg.norm(A@Z)<1e-10
    if d==4:
        root=s[(0,0,2,2,4,4)]
        print('root overlap probability',Z[root,0]**2)
        pair=maps(n,d,2).reshape(-1,len(s))
        print('summed V0 pair contact',np.linalg.norm(pair@Z)**2/2)
        print('max Fock seed',list(s)[np.argmax(abs(Z[:,0]))],max(Z[:,0]**2))
    return Z
for d in [3,4,5,6]:Z=null(d)
assert Z.shape[1]==50
B=maps(6,6,2)@Z
def P(z):
    a=np.array([sqrt(comb(12,j))*z**j for j in range(13)])/(1+abs(z)**2)**6
    return np.einsum('j,jik->ik',a,B)
def frame(points):
    A=np.vstack([P(z)for z in points])
    e,U=np.linalg.eigh(A.conj().T@A/2)
    assert abs(e[1])<1e-10 and e[2]>1e-5
    return U[:,:2],e[2]
start=np.exp(1j*np.arange(4)*np.pi/2)
base,g=frame(start)
def exchange(j,m):
    prev=base; W=np.eye(2); low=g;raw=W.copy()
    a,b=start[j:j+2]
    for k in range(1,m+1):
        q=start.copy();r=(a-b)*np.exp(1j*np.pi*k/m)/2
        q[j:j+2]=[(a+b)/2+r,(a+b)/2-r]
        U,gap=frame(q);low=min(low,gap)
        if k==m:U=base
        C=U.conj().T@prev
        u,s,v=np.linalg.svd(C)
        W=u@v@W;raw=C@raw;prev=U
    return W,low,np.linalg.svd(raw,compute_uv=False)[-1]**2
last=None
for m in [40,80,160,320]:
    A,g1,p1=exchange(0,m)
    D,g2,p2=exchange(1,m)
    c=abs(np.trace(A@D@A.conj().T@D.conj().T))/2
    print('steps',m,'projective commutator trace',round(c,9),'min reduced gap',round(min(g1,g2),9),'worst Zeno probability',round(min(p1,p2),7),flush=True)
    if last is not None:print('maximum matrix change',round(max(np.linalg.norm(A-last[0]),np.linalg.norm(D-last[1])),9))
    last=A,D
assert c<.99
