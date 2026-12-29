import numpy as np
from functools import reduce
F=1j**np.outer(np.arange(4),np.arange(4))/2
d=np.eye(4)[0]
u=np.sqrt([.52,.16,.16,.16])
G=np.eye(4)-2*np.outer(d-u,d-u)/np.dot(d-u,d-u)
a=np.pi/8
R=np.eye(4)
R[:2,:2]=[[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]]
for U in (F,G,R):assert np.linalg.norm(U.conj().T@U-np.eye(4))<1e-12
def scar(B,k):
    b=B@d
    assert np.linalg.norm(B@b-d)<1e-12
    z=sum(reduce(np.kron,[x]*(k-j)+[y]*j) for x,y in [(d,b),(b,d)] for j in range(k))
    return (z/np.linalg.norm(z)).reshape((4,)*k)
def step(x,A,B):
    return np.stack([np.moveaxis(np.tensordot(C,x[...,j],axes=1),0,-1) for j,C in enumerate((A,B))],axis=-1)
def regular(x):
    for i in [0,x.ndim-2]:
        x=np.moveaxis(np.tensordot(R,x,axes=(1,i)),0,i)
    return x.swapaxes(0,-2)
def trial(x,fn,T):
    a=x.copy()
    b=[x.copy() for _ in range(4)]
    for i in range(4):b[i][np.arange(4)!=i]=0
    p=lambda z:np.linalg.norm(z[...,0,:])**2
    data=[]
    for _ in range(T):
        a=fn(a);b=[fn(z) for z in b]
        data.append([p(a),sum(map(p,b))])
    return np.array(data)
def pair(A,B,k):
    a=np.stack([scar(A,k),scar(B,k)],axis=-1)/np.sqrt(2.)
    assert np.linalg.norm(step(a,A,B)-a)<1e-11
    return a
for k in (3,4,5,6,7):
    x=pair(F,G,k);y=pair(F,F,k)
    pc=trial(x,lambda z:step(z,F,G),1)[0]
    p0=trial(y,lambda z:step(z,F,F),1)[0]
    pur=np.trace(np.linalg.matrix_power(x.reshape(-1,2).conj().T@x.reshape(-1,2),2)).real
    print(k,"on,off,purity",pc,p0,pur)
    assert pur<.9999 and abs((pc-p0)@[1,-1])>1e-3
x=pair(F,G,5)
t=trial(x,lambda z:step(z,F,G),8)
P=t[0,0]
a=np.array([np.sqrt(P),np.sqrt(1-P),0,0])
z=np.stack([reduce(np.kron,[a,d,d,d,a]).reshape((4,)*5),np.zeros((4,)*5)],axis=-1)
g=trial(z,regular,8)
assert abs(np.linalg.norm(z[...,0,:])**2-P)<1e-12
assert np.ptp(t[:,0])<1e-11 and np.ptp(g[:,0])>.8
assert abs(g[0,0]-g[0,1])>.1
for j,(c,b) in enumerate(zip(t,g),1):print(j,*c,*b)
print("matched initial probability and nontrivial regular contrast passed")
