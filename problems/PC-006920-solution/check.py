# SPDX-License-Identifier: Apache-2.0
"""Two ninefold cuts of the six-gluon amplitude. All arithmetic in F_10009."""
import numpy as np
from math import prod, isqrt
from itertools import combinations_with_replacement
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
p=10009
assert all(p%j for j in range(2,isqrt(p)+1))
i=next(t for t in range(1,p) if t*t%p==p-1)
class Singular(Exception):pass

def inv(a):
    if int(a)%p==0:raise Singular
    return pow(int(a)%p,-1,p)
half=inv(2)
def sq(a):
    return int(a @ a)%p
def br(a,b):
    return int(a[0]*b[1]-a[1]*b[0])%p
def vec(l,r):
    (a,b),(c,d)=np.outer(l,r)%p
    return np.array([a+d,i*(b+c),c-b,i*(a-d)]+[0]*6)*half%p
def fill(A,b):
    # A @ x = b ; for n<4 the remaining coordinates are assigned separately
    m=len(A)
    B=np.column_stack((A,b)).copy()%p
    for j in range(m):
        s=next((k for k in range(j,m) if B[k,j]),None)
        if s is None:raise Singular
        B[[s,j]]=B[[j,s]]
        B[j]=B[j]*inv(B[j,j])%p
        for k in range(m):
            if k!=j:B[k]=(B[k]-B[j]*B[k,j])%p
    return B[:,m:]
def momenta(seed):
    g=np.random.default_rng(seed)
    l=g.integers(1,53,(6,2))
    r=g.integers(1,53,(6,2))
    r[4:]=fill(l[4:].T,-l[:4].T @ r[:4])
    k=np.array([vec(x,y) for x,y in zip(l,r)])
    assert not (k.sum(axis=0)%p).any()
    assert all(sq(t)==0 for t in k)
    assert all((sq(k[j]+k[z])-br(l[j],l[z])*br(r[j],r[z]))%p==0 for j in range(6) for z in range(j))
    if any(sq(k[j]+k[z])==0 for j in range(6) for z in range(j)):raise Singular
    return g,l,r,k

# Packed as four momentum coordinates and six flavour labels. Squared
# four-mass equals minus the self-contraction of the flavour label.
def chain(start,ks):
    out=[start]
    for k in ks:
        out.append((out[-1]-k)%p)
    assert all(sq(a)==0 for a in out)
    return np.array(out)
def testpoint(g,k,left,right):
    # |v-K_j|^2 = |v|^2 = 0
    def root(indices):
        K=np.cumsum(k[indices],axis=0)%p
        m=len(K)
        x=g.integers(0,p,10)
        x[4:]=0
        rhs=np.array([sq(a) for a in K])-2*K[:,m:4] @ x[m:4]
        x[:m]=fill(2*K[:,:m],rhs).ravel()
        return x
    a,b=root(left),root(right)
    e=np.array([1,i])
    f=np.array([1,-i])*half%p
    b[4:6]=(-int(a @ b)%p)*f%p
    a[4:6]=(e-(half*sq(a)%p)*f)%p
    b[6:8]=(e-(half*sq(b)%p)*f)%p
    paths=[chain(a,k[left]),chain(b,k[right]),chain((-a-b)%p,[])]
    for side in (0,-1):
        assert not (sum(Q[side] for Q in paths)%p).any()
    return paths
def pol(l,r,k,minus,refs=(57,11)):
    eps=[]
    u=np.array(refs)
    for j in range(6):
        a,b=l[j],r[j]
        ep=vec(u,b)*inv(br(u,a))%p
        em=vec(a,u)*inv(br(b,u))%p
        assert (ep @ k[j])%p==0 and (em @ k[j])%p==0
        assert (2*ep @ em)%p==1
        eps.append(em if j in minus else ep)
    s=l if len(minus)==2 else r
    h=minus if len(minus)==2 else [j for j in range(6) if j not in minus]
    PT=pow(br(s[h[0]],s[h[1]]),4,p)*inv(prod(br(s[j],s[(j+1)%6]) for j in range(6)))%p
    return np.array(eps),PT

I=np.eye(8,dtype=np.int64)
def yukawa():
    X=np.array([[0,1],[1,0]])
    Y=np.array([[0,-i],[i,0]])
    Z=np.diag([1,-1])
    one=np.eye(2,dtype=np.int64)
    K=[I, i*np.kron(Z,np.kron(Z,Z))%p]
    for j in range(3):
        for w in [X,Y]:
            q=np.array([[i]])
            for t in range(3):
                q=np.kron(q,Z if t<j else w if t==j else one)%p
            K.append(q)
    for a in range(1,8):
        for b in range(1,a+1):
            assert not ((K[a] @ K[b]+K[b] @ K[a]+2*int(a==b)*I)%p).any()
    return np.array(K)
K=yukawa()
Kbar=K.copy()
Kbar[1:]=-Kbar[1:]
AX=0
def frame(v,axis=0):
    # Pick one 4D light-cone axis, leave the six flavour labels fixed.
    j=(axis+2)%3+1
    A=[1+(axis+t)%3 for t in (0,1)]+list(range(4,10))
    return int(v[0]+i*v[j])%p,v[A]
def beta(v):
    return frame(v,AX)[0]
def slope(v):
    b,t=frame(v,AX)
    return t*inv(b)%p
def spin(a,e,b):
    # Eight 8 by 8 matrices, linear in the two slope differences.
    u=(slope(a)-slope(e))%p
    v=(slope(b)-slope(e))%p
    return (np.tensordot(u,Kbar,axes=1) @ K+Kbar @ np.tensordot(v,K,axes=1))%p
def gluons(a,b,c):
    def coeff(a,b,c):
        return (beta(a)*(slope(a)-slope(c))-beta(b)*(slope(b)-slope(c)))%p
    return (np.einsum('ij,k->ijk',I,coeff(a,b,c))+np.einsum('jk,i->ijk',I,coeff(b,c,a))+np.einsum('ki,j->ijk',I,coeff(c,a,b)))%p
def line(qs,leg,eps):
    M=I
    F=I
    R=I
    for a,b,h in zip(qs,qs[1:],leg):
        k=(a-b)%p
        w=eps[h]
        e=(frame(w,AX)[1]-beta(w)*slope(k))%p
        M=M @ (np.tensordot(gluons(-a,k,b),e,axes=([1],[0]))%p)%p
        F=F @ (np.tensordot(e,spin(a,k,b),axes=1)%p)%p
        R=(np.tensordot(e,spin(b,k,a),axes=1)%p) @ R%p
    return M,F,R,prod(beta(q) for q in qs)%p
def lc(paths,legs,eps,axis=0):
    global AX
    AX=axis
    m=[line(q,h,eps) for q,h in zip(paths,legs)]
    T=gluons(*(P[0] for P in paths))
    B=gluons(*(-P[-1] for P in paths))
    for j in range(3):
        T=np.tensordot(T,m[j][0],axes=([0],[0]))%p
    bos=int((T*B).sum())%p
    fer=[]
    for j in range(3):
        a,b=(j+1)%3,(j+2)%3
        C,A,D=paths[j],paths[a],paths[b]
        top=spin(D[0],C[0],A[0])
        bot=spin(A[-1],C[-1],D[-1])
        trace=np.einsum('ijk,lkj->il',top @ m[a][1]%p,bot @ m[b][2]%p)%p
        fer.append(int((trace*m[j][0]).sum())*m[a][3]*m[b][3]%p)
    return np.array([bos]+fer)
def visible(k,paths,typ):
    # Return visible part in the basis of Fig. 3 and the bare monomial to be fitted.
    s=lambda *u:sq(sum(k[z-1] for z in u))
    A,B=paths[:2]
    if typ==15:
        return 0,sq(B[0,:4])
    a,b=A[0],B[0]
    uv=(-int(a[4:] @ b[4:]))%p
    rest=0
    for mirror in (0,1):
        for flip in (0,1):
            # left/right and top/bottom reflections
            h=[1,2,3,4,5,6]
            L,R=A,B
            if mirror:
                h=[4,3,2,1,6,5]
                L,R=R,L
            if flip:
                h=[h[j] for j in (0,5,4,3,2,1)]
                L,R=-L[::-1],-R[::-1]
            m=lambda *z:s(*(h[j-1] for j in z))
            leg=lambda j:k[h[j-1]-1]
            c12=m(3,4,5)*(m(2,3,4)*m(3,4,5)-m(6,1)*m(3,4))%p
            c13=-m(3,4,5)**2*m(5,6)%p
            assert (-int(L[0,4:] @ R[0,4:])-uv)%p==0
            rest+=sq(L[0]+leg(3))*(c12*sq(-R[-1]+leg(6))+c13*sq(R[0]+leg(2)))
    return rest*half%p,uv

def layout(typ):
    return [[1,0,5],[2,3,4],[]] if typ==14 else [[0,5],[1,2,3,4],[]]

def residue(l,r,k,paths,typ,axis=0,refs=(57,11),negative=(0,1)):
    # Parity sum. Include the sign of the common planar cyclic order.
    pos=tuple(j for j in range(6) if j not in negative)
    legs=layout(typ)
    acc=0
    for helicities in [negative,pos]:
        eps,PT=pol(l,r,k,helicities,refs)
        x=lc(paths,legs,eps,axis)
        acc+=int(x[0]-sum(x[1:]))*inv(PT)
    return (-1)**len(legs[1]) * acc % p
def one(g,l,r,k,typ,controls=False):
    paths=testpoint(g,k,*layout(typ)[:2])
    visible_part,mu=visible(k,paths,typ)
    inv(mu)
    cut=residue(l,r,k,paths,typ)
    if controls:
        assert residue(l,r,k,paths,typ,1,(17,13),(2,5))==cut
        # Flavour rotation preserving the Gram matrix.
        rotated=[np.column_stack((a[:,:4],a[:,[5,8,7,6,9,4]])) for a in paths]
        assert residue(l,r,k,rotated,typ)==cut
        plus=pol(l,r,k,[0,1])[0]
        plus[:2]=pol(l,r,k,[2,3,4,5])[0][:2]
        for t in range(2):
            x=lc(paths,layout(typ),plus)
            assert (x[0]-sum(x[1:]))%p==0
            plus[0]=pol(l,r,k,[0,1])[0][0]
    return cut,visible_part,mu

def scale_test():
    # Eliminate the unknown coefficient at two loop points with the same
    # external data to fix the overall normalization.
    g,l,r,k=momenta(1)
    y,b,u=one(g,l,r,k,14)
    z,c,v=one(g,l,r,k,14)
    return (b*v-c*u)*inv(y*v-z*u)%p

labels=('12','23','34','45','56','61','123','234','345')
mon=np.array(list(combinations_with_replacement(range(len(labels)),4)))
def basis(k):
    s=np.array([sq(sum(k[int(z)-1] for z in h)) for h in labels])
    return np.prod(s[mon],axis=1)%p
def sample(seed,scale,controls):
    g,l,r,k=momenta(seed)
    y=[]
    for typ in (14,15):
        v,b,u=one(g,l,r,k,typ,controls)
        c=(scale*v-b)*inv(u)%p
        if controls:
            d,e,f=one(g,l,r,k,typ)
            assert (scale*d-e-c*f)%p==0
        y.append(c)
    return basis(k),y
def reconstruct(nhold=48):
    scale=scale_test()
    A=[];B=[]
    seed=0
    n=len(mon)
    while len(A)<n+nhold:
        seed+=1
        try:
            a,b=sample(seed,scale,len(A)<12)
        except Singular:
            continue
        A.append(a);B.append(b)
    A=np.array(A);B=np.array(B)
    C=fill(A[:n],B[:n])
    assert not ((A @ C-B)%p).any()
    print('prime',p,'normalization',scale,'rank',n,'holdout',nhold,'seeds tried',seed)
    for t,v in enumerate(C.T,14):
        print('coefficient',t)
        for j in np.flatnonzero(v):
            print('%+d'%((int(v[j])+p//2)%p-p//2),' '.join('s'+labels[z] for z in mon[j]))
    return C
if __name__=='__main__':
    ans=reconstruct()
    from compare import compare
    compare(p,mon,ans)
