# SPDX-License-Identifier: Apache-2.0
"""Independent finite checks for sharp.md and probes.md."""
import itertools
from collections import deque
import numpy as np

d=4
rng=np.random.default_rng(15024)
tol=2.e-10
I=np.eye(d,dtype=complex)
kron=np.kron
def dag(a):return a.conj().T
def outer(u,v):return np.outer(u,v.conj())
def proj(u):return outer(u,u)
def sandwich(a,b):return a @ b @ dag(a)
def close(a,b):np.testing.assert_allclose(a,b,atol=tol,rtol=tol)
def tn(a):return np.linalg.svd(a,compute_uv=False).sum()
def positive(a):
    close(a,dag(a))
    assert np.linalg.eigvalsh(a)[0]>-tol
def part(a,side):
    return a.reshape(4,4,4,4).trace(axis1=side,axis2=side+2)
def pt(a):
    return a.reshape(4,4,4,4).transpose(2,1,0,3).reshape(16,16)
def random():return rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
O=proj(I.ravel()/2)
S=np.eye(16).reshape(4,4,4,4).swapaxes(0,1).reshape(16,16)
close(pt(O),S/d)
T=kron(I,I)

# Exact Pauli labels, numerical eigenspaces. The first two operators in
# each triple define rank-one joint projectors.
i=I[:2,:2]
x=np.array([[0,1],[1,0]])
y=np.array([[0,-1j],[1j,0]])
z=np.diag([1,-1])
p=dict(zip("IXYZ",[i,x,y,z]))
Q={a+b:kron(p[a],p[b]) for a,b in itertools.product(p,repeat=2)}
bases=[]
for row in ['XI IX XX','YI IY YY','ZI IZ ZZ','XY YZ ZX','YX ZY XZ']:
    a,b,c=[Q[j] for j in row.split()]
    close(a@b,b@a)
    assert min(tn(a@b-s*c) for s in [-1.,1.])<tol
    V=[]
    for m,n in itertools.product([-1.,1.],repeat=2):
        P=(I+m*a)@(I+n*b)/4
        v=np.linalg.eigh(P)[1][:,-1]
        close(P,proj(v))
        V.append(v)
    close(np.array(V)@dag(np.array(V)),I)
    bases.append(V)
projectors=[proj(u) for b in bases for u in b]
pairs=[outer(u,v) for b in bases for u,v in itertools.permutations(b,2)]
assert len(projectors)==20 and len(pairs)==60
close(sum(kron(P,P) for P in projectors)/20,(T+S)/20)
close(sum(kron(C,C.conj()) for C in pairs)/60,(d*O-T/d)/(d*d-1))
print('20 reference states, 60 ordered pairs, both moments verified')

# Enumerate the signed Pauli action, avoiding a tolerance-based group test.
def action(U):
    out=[]
    for v in Q.values():
        u=sandwich(U,v)
        ind,=[s*k for k,A in enumerate(Q.values(),1) for s in [-1,1] if tn(u-s*A)<tol]
        out.append(ind)
    return tuple(out)
H=(x+z)/np.sqrt(2); P=np.diag([1,1j])
gates=[kron(H,i),kron(i,H),kron(P,i),kron(i,P),I[[0,1,3,2]],I[[0,3,2,1]]]
gen=[action(g) for g in gates]
unit=tuple(range(1,17))
group={unit}
stack=deque([unit])
while stack:
    e=stack.popleft()
    for g in gen:
        a=tuple(g[v-1] if v>0 else -g[-v-1] for v in e)
        if a not in group:group.add(a);stack.append(a)
assert len(group)==11520
a=np.array(list(group))
s=np.sign(a)
r=abs(a)-1
for j in range(1,16):
    assert np.all(np.bincount(r[:,j],minlength=16)[1:]==len(group)//15)
for j,k in itertools.combinations(range(16),2):
    # Each ordered input and output label pair has zero net signed weight.
    assert not np.any(np.bincount(16*r[:,j]+r[:,k],weights=s[:,j]*s[:,k]))
print('signed permutations',len(group),'all off-diagonal blocks cancel')

# Family attaining both linear branch and cap.
for error in np.linspace(0,1,101):
    p0=min(5*error/3,1.)
    q=1/5 if error<=.6 else 1-4*error/3
    positive(q*S+(1-q)*T/4)
    fail=np.mean([1-np.trace(P@(q*P+(1-q)*I/4)).real for P in projectors])
    close(fail*p0,error)
    formal=(1-p0)*O+p0*S/4
    close(tn(formal)-1,min(5*error,3))
print('101 points on the sharp boundary, including both endpoints and kink')

# A filter-dependent choice of the positive joint transpose model versus
# identity. This makes the spectator disturbance depend on the path input.
seen=set()
for _ in range(25):
    U=np.linalg.qr(random())[0]
    t=rng.uniform(size=d)
    K=np.diag(np.sqrt(t))@U
    L=np.diag(np.sqrt(1-t))@U
    H=dag(K)@K/5
    alpha=np.trace(H).real/4
    def B(a):return sandwich(K,a).T/5
    def trans(a):return pt(sandwich(kron(K,I),a))
    def Phi(a):return trans(a)+sandwich(kron(L,I),a)
    def G(a):
        w=trans(a)
        return w/5+kron(part(w,1),I)/5+sandwich(kron(L,I),a)
    def h(v):return (v.conj()@H@v).real
    fail=np.mean([1-np.trace(kron(I,P)@G(kron(I/4,P))).real for P in projectors])
    close(fail,3*alpha)
    X=random()
    X*=2/np.linalg.norm(X)
    F=X.T
    chi=sandwich(kron(X,I),O)
    close(chi,sandwich(kron(I,F),O))
    Y=Phi(chi)
    Z=sandwich(kron(I,F),G(O))
    positive(Z); positive(G(chi))
    b=(np.trace(H@X@dag(X))/4).real
    seen.add(np.sign(b-alpha))
    close(np.trace(Z),1-4*b+4*alpha)
    A=sum(kron(B(sandwich(X,C)),C.conj()) for C in pairs)/4
    D=sum(kron(B(C),sandwich(F,C.conj())) for C in pairs)/4
    close(Y-G(chi),A)
    close(Y-Z,D)
    for base in bases:
        for u,v in itertools.permutations(base,2):
            for c,m in [(u,v),(X@u,X@v)]:
                assert tn(B(outer(c,m)))<=np.sqrt(h(c)*h(m))+tol
    assert tn(A)<=15*b+tol and tn(D)<=3*(4*alpha+b)+tol
    assert tn(Y)<=1+min(15*b,16*alpha-b)+tol
assert seen=={-1,1}
print('25 anisotropic filters, both orderings, both trace bounds verified')

def whiten(rho):
    lam,V=np.linalg.eigh(part(rho,0))
    x=V[:,lam>1.e-13]
    w=(x/np.sqrt(lam[lam>1.e-13]))@dag(x)
    return sandwich(kron(I,w),rho)/4

for k in [1,2,3,4]:
    p=proj(np.diag([1.]*k+[0.]*(4-k)).ravel()/np.sqrt(k))
    close(np.linalg.eigvalsh(whiten(p))[-1],k/4)
    positive(4*kron(I,part(p,0))-(4/k)*p)
    if k<4:assert np.linalg.eigvalsh(4*kron(I,part(p,0))-(4/k+.001)*p)[0]<0
print('Schmidt ranks 1 through 4, reduction-map thresholds checked')
for t in [.1,.01,.001,.0001]:
    h=np.array([1-3*t,t,t,t])
    rho=(1-t*t)*proj(np.diag(np.sqrt(h)).ravel())+t*t*T/16
    M=np.diag(np.sqrt(t/h))
    z=sandwich(kron(I,M),rho)
    prob=np.trace(z).real
    value=np.trace(z@O).real/prob
    f=np.linalg.eigvalsh(whiten(rho))[-1]
    assert 1-t<value<=f+tol and f<1
    print('t %.4g filter probability %.7f achieved %.7f optimal %.7f'%(t,prob,value,f))
for _ in range(25):
    v=random().ravel()
    v/=np.linalg.norm(v)
    rho=.965*proj(v)+.035*T/16
    sig=whiten(rho)
    w,V=np.linalg.eigh(sig)
    f=w[-1]
    c=1/f
    positive(4*kron(I,part(rho,0))-c*rho)
    assert np.linalg.eigvalsh(T-c*O)[0]<0
    K=(V[:,-1]*np.sqrt(4*f)).reshape(4,4)
    D=I-dag(K)@K
    positive(D)
    close(np.trace(D),4*(1-f))
    if 1-f<1/8:
        W=np.linalg.inv(K)
        positive((4*(1-f)/(1-4*(1-f)))*I-dag(W)@D@W)
        assert 2*(c-1)/(16-c)<8*(1-f)/(1-8*(1-f))
print('25 mixed-probe reduction witnesses and Kraus trace deficits checked')
