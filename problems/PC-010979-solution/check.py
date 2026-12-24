# SPDX-License-Identifier: Apache-2.0
import numpy as np
from itertools import product
bits=list(product(range(2),repeat=3))
def idx(t):
    return 4*t[0]+2*t[1]+t[2]
def f(a,b,c):
    return ((1-b)*c,a*(1-c),(1-a)*b)
def haar(r,d):
    q,u=np.linalg.qr(r.normal(size=(d,d))+1j*r.normal(size=(d,d)))
    return q*(np.diag(u)/abs(np.diag(u)))
def kron(*args):
    x=np.ones((1,1))
    for a in args:x=np.kron(x,a)
    return x
def bare(U):
    h=U[0].shape[0]//2
    rows=[]
    for o in bits:
        row=[]
        for p in bits:
            row.append(kron(*(U[i].reshape(2,h,2,h)[o[i],:,p[i]^f(*o)[i],:] for i in range(3))))
        rows.append(row)
    return np.block(rows)
def circuit(U,frame,s):
    h=U[0].shape[0]//2
    I=np.eye(h)
    def gate(j,op):
        z=[[np.zeros((h**3,h**3)) for _ in bits] for _ in bits]
        for p in bits:
            for b in range(2):
                o=list(p)
                o[j]=b
                w=[I,I,I]
                w[j]=op.reshape(2,h,2,h)[b,:,p[j],:]
                z[idx(o)][idx(p)]=kron(*w)
        return np.block(z)
    def flip(j,test):
        m=np.zeros((8,8))
        for p in bits:
            v=list(p)
            v[j]^=int(test(*p))
            m[idx(v),idx(p)]=1
        return kron(m,np.eye(h**3))
    A,B,C=(gate(j,u) for j,u in enumerate(U))
    X=flip(0,lambda a,b,c:1-b)
    Y=flip(1,lambda a,b,c:a)
    Z=flip(2,lambda a,b,c:(1-a)*b)
    N=8*h**3
    v=np.eye(N,dtype=complex)
    # Coherently synthesize the frame-dependent multiplexor.
    routes=[]
    for c in range(2):
        P=kron(np.diag([int(o[2]==c) for o in bits]),np.eye(h**3))
        u=P.copy()
        if frame=='A':ta,tb=8,12-8*c
        else:ta,tb=4+8*c,8
        for t in range(4,13):
            if t==ta:u=A@u
            if t==tb:u=B@u
            if t==(ta+tb)//2:u=(X if c else Y)@u
        routes.append(u)
    for t in range(21):
        if t==1+s or t==17+s:v=C@v
        if t==14+s:v=C.conj().T@v
        if t==16:v=Z@v
        if t==12:v=(routes[0]+routes[1])@v
    return v
rng=np.random.default_rng(20261225)
for h in (1,2):
    err=0
    for _ in range(8):
        U=[haar(rng,2*h) for j in range(3)]
        V=bare(U)
        err=max(err,np.linalg.norm(V.conj().T@V-np.eye(len(V))))
        for frame,s in product('AB',range(2)):
            err=max(err,np.linalg.norm(circuit(U,frame,s)-V))
    assert err<2e-12
    print('private dimension',h,'8 triples, both frames and offsets, error < 2e-12')
# Swap the local setting from a private bit onto the outgoing wire.
S=np.eye(4)[[0,2,1,3]]
W=circuit([S]*3,'A',0)
for x in bits:
    col=W[:,idx(x)]
    assert np.allclose(col,np.eye(64)[:,8*idx(x)+idx(f(*x))])
print('all 8 setting triples correct, causal ceiling 6/8')
for s,c in product(range(2),repeat=2):
    # Clock anchors (A frame, B frame), plus C visits.
    points=[(0,0),(1+s,1+s),(3,3),(8,4+8*c),(12-8*c,8),(13,13),(14+s,14+s),(16,16),(17+s,17+s),(20,20)]
    points.sort()
    assert all(x<u and y<v for (x,y),(u,v) in zip(points,points[1:]))
print('all branch maps strictly increasing on occupied events')
