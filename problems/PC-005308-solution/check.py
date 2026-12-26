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
