"""Test nonlinear projected motion against an independent matrix exponential.
Two distinguishable walkers on a ring, pair interaction, equilibrium templates.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.special import logsumexp

x=np.indices((5,5)).reshape(2,-1).T
energy=.8*np.cos(2*np.pi*(x[:,0]-x[:,1])/5)
pi=np.exp(-energy)
pi/=pi.sum()
n=len(pi)
delta=abs(x[:,None]-x[None,:])
adj=np.minimum(delta,5-delta).sum(axis=2)==1
c=adj*np.sqrt(np.outer(pi,pi))
L=(c-np.diag(c.sum(axis=0)))/pi[None,:]
assert np.linalg.norm(L@pi)<1.e-13
e,h=np.where(np.triu(adj,1))
a=[]
for k in [1,2]:
    mode=np.exp(-2j*np.pi*k*x/5).sum(axis=1)
    a.append(np.real(np.outer(mode,mode.conj()))/2)
A=np.stack(a,axis=-1)
def moments(p):
    return np.einsum('xyj,xy,y->j',A,p,pi)

def state(l):
    logw=np.log(pi[:,None])+A@l
    p=np.exp(logw-logsumexp(logw,axis=0))
    m=moments(p)
    T=p[:,:,None]*(A-np.einsum('xyj,xy->yj',A,p))
    G=np.einsum('xyi,xyj,y->ij',A,T,pi)
    T=T@np.linalg.inv(G)
    # log mean on edges, reversible analogue of the Dirichlet form
    u=p/pi[:,None]
    d=(A[e]-A[h])@l
    w=np.ones_like(d)
    np.divide(np.expm1(d),d,out=w,where=abs(d)>1.e-14)
    w*=c[e,h,None]*u[h]
    flow=w[:,:,None]*(A[e]-A[h])
    B=np.zeros_like(A)
    np.add.at(B,e,flow)
    np.add.at(B,h,-flow)
    M=np.einsum('xyi,xyj,y->ij',A,B,pi)
    assert np.linalg.norm(B@l+L@p)<2.e-11
    assert np.linalg.norm(np.einsum('xyi,xyj,y->ij',A,T,pi)-np.eye(2))<2.e-11
    return p,m,G,T,B,M

def data(t):
    rho=expm(t*L)
    a=moments(rho)
    l=np.zeros(2)
    for j in range(18):
        p,m,G,T,B,M=state(l)
        if np.linalg.norm(m-a)<2.e-13:break
        l+=np.linalg.solve(G,a-m)
    else:raise AssertionError('inverse moment map')
    v=moments(L@rho)
    q=rho-p
    return q,l,v,T,B,M

def rhs(t,both):
    q,l,v,T,B,M=data(t)
    q1,q2,slip=both.reshape(3,n,n)
    W=B@np.linalg.inv(M)
    def Q(u,V):return u-V@moments(u)
    return np.stack([Q(L@q1-B@l,T),
                     Q(L@q2,W)+(W-T)@v,
                     Q(L@slip,W)]).ravel()

t0=.28
q0=data(t0)[0]
res=solve_ivp(rhs,(t0,1.5),np.stack([q0,q0,q0]).ravel(),t_eval=[.3,.55,1.,1.5],
              method='DOP853',rtol=2.e-10,atol=3.e-13)
assert res.success
for t,y in zip(res.t,res.y.T):
    q,l,v,T,B,M=data(t)
    q1,q2,slip=y.reshape(3,n,n)
    assert max(np.linalg.norm(q1-q),np.linalg.norm(q2-q))<2.e-9
    local=-M@l
    init=moments(L@slip)
    hist=moments(L@(q2-slip))
    assert np.linalg.norm(v-local-init-hist)<3.e-9
    print('time',t,'actual, local, slip, history in drift units')
    print(np.array([v,local,init,hist]).round(7))
p,m,G,T,B,M=state(np.zeros(2))
V=B@np.linalg.inv(M)-T
R0=np.einsum('xyi,xyj,y,x->ij',V,V,pi,1/pi)
assert np.linalg.eigvalsh(R0).min()>0
print('equilibrium memory eigenvalues at zero lag',np.linalg.eigvalsh(R0).round(7))
print('both projected evolutions and slip identity verified')
