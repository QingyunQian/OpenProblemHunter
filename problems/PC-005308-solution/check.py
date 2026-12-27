# SPDX-License-Identifier: Apache-2.0
"""Finite-matrix checks of the transfer identities, not QCD data."""
import numpy as np
from numpy.linalg import norm, eigh, pinv
rng=np.random.default_rng(5308)
def near(a,b):
    assert norm(a-b)<2.e-10*(1+norm(b))
def normal(n,m):
    return rng.normal(size=(n,m))+1j*rng.normal(size=(n,m))
def fn(a,f):
    e,v=eigh(a)
    return (v*f(e)) @ v.conj().T
def extract(Z,H):
    # rectangular, nonorthogonal NBS columns
    dt=.25
    G=Z @ Z.conj().T
    R=Z @ fn(H,lambda x: np.exp(-dt*x)) @ Z.conj().T
    g=pinv(G,hermitian=True)
    B=R @ g
    # restrict to coordinates in the image using a Euclidean orthonormal frame
    e,v=eigh(G)
    U=v[:,e>1.e-9]
    S=U.conj().T @ G @ U
    W=U @ fn(S,np.sqrt)
    V=fn(S,lambda x: 1/np.sqrt(x)) @ U.conj().T
    T=V @ R @ V.conj().T
    Hn=W @ fn(T,lambda x:-np.log(x)/dt) @ V
    near(Hn @ Z,Z @ H)
    near(Hn.conj().T @ g,g @ Hn)
    near(B @ Z,Z @ fn(H,lambda x:np.exp(-dt*x)))
    near(Z.conj().T @ g @ Z,np.eye(H.shape[0]))
    coeff=normal(Z.shape[0],1)
    c=Z.conj().T @ coeff
    time=2.13
    psi=W @ fn(V @ Hn @ W,lambda x:np.exp(-1j*time*x)) @ V @ G @ coeff
    near(psi,Z @ fn(H,lambda x:np.exp(-1j*time*x)) @ c)
    near(psi.conj().T @ g @ psi,c.conj().T @ c)
    return Hn
A=normal(3,3)
Hr=A @ A.conj().T/12+2*np.eye(3)
Z=normal(5,3)
pair=extract(Z,Hr)
assert norm(pair-pair.conj().T)>1.e-5
print('PASS metric, transfer, rectangular intertwining and unitary time update')
# distinguish spectator channels. Keep different subsets of pair energies.
e,V=eigh(Hr)
Y=Z @ V
free2=np.diag([2.1,2.2,2.4,2.5,2.9])
u=pair-free2
for spectator,inds in [(1.0,[0,1,2]),(1.6,[0,1])]:
    I=np.eye(5)
    y=Y[:,inds]
    H=extract(y,np.diag(e[inds]+spectator))
    near((H-free2-spectator*I-u) @ y,0*y)
    # Changes on an off-image extension cannot affect a decoupled cluster.
    u_alt=u+normal(5,5) @ (I-Z @ pinv(Z))
    near((u_alt-u) @ y,0*y)
print('PASS embedded pair subtraction on both restricted bands')
J=normal(2,2)
V3=(J+J.conj().T)/11
H3=extract(y,np.diag(e[inds]+spectator)+V3)
near((H3-free2-spectator*I-u) @ y,y @ V3)
print('PASS recovery of nonzero connected perturbation')

# Elastic three-particle benchmark in two energy coordinates, total momentum zero.
# Subtract the embedded pair after extracting both transfers.
from scipy.integrate import quad
from scipy.linalg import solve
def transfer_kernel(free,V):
    H=np.diag(free)+V
    a=.14
    C=fn(H,lambda x:np.exp(-a*x))
    recovered=fn(C,lambda x:-np.log(x)/a)-np.diag(free)
    assert norm(recovered-V)<5.e-11
    return recovered
alpha=.10
beta=.22
def dressing(v,eta):
    # z=5+i*eta and u from 3 to 4
    return np.log(2-v+1j*eta)-np.log(1-v+1j*eta)
def amplitude(eta):
    def f(v):
        l=dressing(v,eta)
        return l/(1-alpha*l)
    r=quad(lambda v:f(v).real,1.,2.,epsabs=1.e-11,epsrel=1.e-11,limit=500)[0]
    b=quad(lambda v:f(v).imag,1.,2.,epsabs=1.e-11,epsrel=1.e-11,limit=500)[0]
    tau=beta/(1-beta*(r+1j*b))
    return tau/((1-alpha*dressing(1.25,eta))*(1-alpha*dressing(1.75,eta)))
def compressed(m,eta,c,g):
    v=1+(np.arange(m)+.5)/m
    u=v+2
    # The two selected external energies are midpoints on grids m=2 mod 4.
    a=m//4
    b=m-1-a
    assert v[a]==1.25 and v[b]==1.75
    L=np.array([np.mean(1/(5+1j*eta-x-u)) for x in v])
    A=1-c*L
    return g/(1-g*np.mean(L/A))/(A[a]*A[b])
def direct(m,eta):
    v=1+(np.arange(m)+.5)/m
    u=v+2
    K=transfer_kernel(u,alpha*np.ones((m,m))/m)
    pair=np.kron(np.eye(m),K)
    E=(v[:,None]+u).ravel()
    U=transfer_kernel(E,pair+beta*np.ones((m*m,m*m))/(m*m))
    W=U-pair
    c=K.sum()/m
    g=W.sum()/(m*m)
    assert norm(W-g/(m*m))<1e-10
    z=5+1j*eta
    a,b=m//4,m-1-m//4
    i,j=a*m+b,b*m+a
    def on_shell(V):
        r=1/(z-E)
        T=solve(np.eye(m*m)-V*r[None,:],V[:,i])
        phi=solve(z*np.eye(m*m)-np.diag(E)-V,V[:,i])
        assert norm(T-V[:,i]-V@phi)<1.e-10
        return T[j]*m*m
    y=on_shell(pair+W)
    assert abs(on_shell(pair))<1.e-10
    assert abs(y-compressed(m,eta,c,g))<2.e-10
    assert abs(on_shell(W)-y)>.01
    print('bins, off-spectator amplitude, delete pair, max kernel error',m,
        '%.7f%+.7fj %.7f%+.7fj %.2g'%(y.real,y.imag,on_shell(W).real,on_shell(W).imag,abs(W-g/(m*m)).max()))
    return c,g
for m in (6,10,14,18):
    c,g=direct(m,.08)
target=amplitude(0.)
print('outgoing on shell', '%.9f%+.9fj'%(target.real,target.imag))
for m in (34,130,514,2050,4098):
    eta=.4/np.sqrt(m)
    d=compressed(m,eta,c,g)
    y=amplitude(eta)
    print('grid eta Re Im disc-error total-error',m,'%.6f %.8f %.8f %.3g %.3g'%(eta,d.real,d.imag,abs(d-y),abs(d-target)))
assert abs(d-y)<1e-6 and abs(d-target)<.006
print('PASS connected amplitude and spectator subtraction')
