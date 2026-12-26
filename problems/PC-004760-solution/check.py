# SPDX-License-Identifier: Apache-2.0
"""PC-4760. Power-normalized single-frequency port and routing checks."""
from math import cos, sin, pi
import numpy as np

def rotation(a):
    return np.array([[cos(a),-sin(a)],[sin(a),cos(a)]])

def terminal(t,side):
    # External order A B D. Then t guide channels.
    if t==1:
        f,r=rotation(pi/4),rotation(-pi/4)
        U=np.zeros((4,4))
        right=[3,2]  # X,D
        U[np.ix_(right,[0,1])]=r @ f
        U[np.ix_([0,1],right)]=f @ r.T
        return U
    S=np.zeros((5,5))
    for j in range(2):
        k=3+(j^side)
        S[j,k]=S[k,j]=1
    S[2,2]=1
    return S

def scatter(t):
    A,B=(terminal(t,s) for s in (0,1))
    z=np.zeros_like(A)
    L=np.block([[A,z],[z,B]])
    m=3+t
    order=[0,1,2,m,m+1,m+2]+list(range(3,m))+list(range(m+3,2*m))
    L=L[np.ix_(order,order)]
    P=np.kron([[0,1],[1,0]],np.eye(t))
    def join(L,P):
        U,R,V,W=L[:6,:6],L[:6,6:],L[6:,:6],L[6:,6:]
        return U+R @ P @ np.linalg.solve(np.eye(2*t)-W @ P,V)
    S=join(L,P)
    exact=np.zeros((6,6))
    for d in (0,3):
        exact[4-d,d]=1
        if t==1:
            exact[d+2,d+1]=1
            exact[d,d+2]=-1
        else:
            exact[3-d,d+1]=1
            exact[d+2,d+2]=1
    assert np.linalg.norm(S-exact)<1e-13
    assert np.linalg.norm(S.T @ S-np.eye(6))<1e-13
    assert np.allclose(S,S.T)==(t==2)
    ranks=[int(np.linalg.matrix_rank(a,tol=1e-10)) for a in [S[:3,3:],S[3:,:3]]]
    assert ranks==[t,t]
    # Test the feedback estimate with complex parasitic reflection and absorption
    rng=np.random.default_rng(3515+t)
    def perturb(Q):
        Z=rng.normal(size=Q.shape)+1j*rng.normal(size=Q.shape)
        H=Z+Z.conj().T
        w,X=np.linalg.eigh(H)
        Qp=.9996*(X*np.exp(.0012j*w/max(abs(w)))) @ X.conj().T @ Q
        assert np.linalg.norm(Q-Qp,2)<=1/600 and np.linalg.norm(Qp,2)<1
        return Qp
    for _ in range(128):
        a,b=perturb(A),perturb(B)
        v=np.block([[a,z],[z,b]])[np.ix_(order,order)]
        assert np.linalg.norm(join(v,perturb(P))-exact,2)<.00834
    print('directions',ranks,'external signed image of columns A B D | A B D (1-based)',
          tuple(int(x) for x in np.rint(np.arange(1,7) @ S)))

def dimensions(m,t,g,h):
    W=m+g
    N=m*W
    pitch=2*h+3
    base=2+2*g*m
    H=t*W+2*h
    xmax=base+pitch*(N-1)+2*h
    return W,N,pitch,base,H,xmax

def route(m,t,g=7,h=3):
    # One half from x=0 (cut cell) to xmax. Reflect to get the other.
    assert m>=1 and g>=5 and h>=1 and t in (1,2)
    W,N,pitch,base,H,xmax=dimensions(m,t,g,h)
    occ=bytearray(W*H*(xmax+1))
    def put(x,y,z):
        assert 0<=x<=xmax and 0<=y<W and 0<=z<H
        i=(x*W+y)*H+z
        assert not occ[i],(x,y,z)
        occ[i]=1
    def polyline(vertices):
        v=list(vertices[0])
        put(*v)
        for u in vertices[1:]:
            assert sum(a!=b for a,b in zip(u,v))==1
            for i in range(3):
                while v[i]!=u[i]:
                    v[i]+=1 if u[i]>v[i] else -1
                    put(*v)
    def box(a,k):
        x=base+h+pitch*(a*W+k)
        z=h+t*k
        for y in range(g-1):
            for i in range(x-h,x+h+1):
                for j in range(z-h,z+h+1):
                    put(i,y,j)
        for l in range(z-h):
            put(x,2,l)   # A
        for l in range(z+h+1,H):
            put(x,2,l)   # B
            put(x+1,2,l) # D
        return x
    for a in range(m):
        for k in range(W):
            x=box(a,k)
            for u in range(t):
                y,z=g+a,h+t*k+u
                if k<g:
                    i,j=k,m-a-1
                    X=1+2*(i*m+j)+u
                    Z=h+t*(g+j)+u
                    path=[(0,i,Z),(X,i,Z),(X,i,z),(X,y,z)]
                else:
                    path=[(0,y,z)]
                polyline(path+[(x,y,z),(x,g-1,z)])
                assert occ[(x*W+g-2)*H+z] # port meets terminal
    assert sum(occ[:H*W])==t*N
    assert all(occ[y*H+h+t*g+z] for y in range(W) for z in range(t*m))
    return H

if __name__=='__main__':
    for t in (1,2):
        scatter(t)
    for g,h in [(5,1),(7,3)]:
        for m in [1,2,3,4,7,10,14,16,20]:
            for t in (1,2):
                assert route(m,t,g,h)==t*(m+g)+2*h
        print('guards and allowance',g,h,'18 half layouts collision free')
    print('m   pairs   cut width   plan length   NR depth   reciprocal minimum bound   reference')
    for m in [14,20,64,256]:
        W,N,_,_,H,x=dimensions(m,1,7,3)
        assert 2*m>H
        print(m,N,W,2*x+1,H,2*m,dimensions(m,2,7,3)[4])
