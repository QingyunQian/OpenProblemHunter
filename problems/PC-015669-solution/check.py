# SPDX-License-Identifier: Apache-2.0
"""Threshold selector, collision limit and setting-dependent Bell readout."""
import numpy as np
from scipy.linalg import expm
rng=np.random.default_rng(15669)
d=4
def anti():
    M=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
    return (M-M.conj().T)/4
# A motor with two noncommuting stages
U=expm(anti())@expm(anti())
psi=rng.normal(size=d)+1j*rng.normal(size=d)
psi/=np.linalg.norm(psi)
p=abs(U.conj().T@psi)**2

def winner(prob,draw):
    s=np.cumsum(prob)
    w=np.zeros(len(draw),dtype=int)
    for i in range(1,len(s)):
        w[draw[:,i-1]*s[i]>s[i-1]]=i
    return w
x=winner(p,rng.random((200000,d-1)))
freq=np.bincount(x,minlength=d)/len(x)
print("reference and empirical",np.round(p,5),np.round(freq,5))
assert max(abs(p-freq))<.004
# One deterministic realization in the body frame.
v=np.array([.49,.22,.7])
w=winner(p,v[None,:])[0]
jump=[]
for k in range(1,d):
    for i in range(k):
        to,fr=(k,i) if v[k-1]*sum(p[:k+1])>sum(p[:k]) else (i,k)
        J=np.zeros((d,d));J[to,fr]=1
        jump.append(J)
def diss(rho):
    ans=np.zeros_like(rho)
    for J in jump:
        P=J.T@J
        ans+=J@rho@J.T-(P@rho+rho@P)/2
    return ans
basis=np.eye(d*d).reshape(d*d,d,d)
L=np.stack([diss(E).ravel() for E in basis],axis=1)
phi=U.conj().T@psi
initial=np.outer(phi,phi.conj())
def exact(t):return (expm(t*L)@initial.ravel()).reshape(d,d)
assert abs(exact(30)[w,w]-1)<1.e-10
print("chosen port, final weight",w,round(float(exact(30)[w,w].real),10))
for n in (16,64,256,1024):
    y=initial.copy()
    for _ in range(n):
        for J in jump:
            K=np.eye(d)+(np.cos(1/np.sqrt(n))-1)*J.T@J
            y=K@y@K.T+np.sin(1/np.sqrt(n))**2*(J@y@J.T)
    print("collisions per pair, error",n,round(np.linalg.norm(y-exact(1)),9))
# Source copies of motor and detector seeds, two wings read only their local copy.
N=200000
a=rng.integers(2,size=N)
b=rng.integers(2,size=N)
u=rng.random((N,2))
def evaluate(a,b,u):
    A=np.where(u[:,0]>.5,1,-1)
    r=np.cos(a*np.pi/2-(1-2*b)*np.pi/4)
    B=np.where(u[:,1]>(1+A*r)/2,1,-1)
    return A,B
al=evaluate(a.copy(),b.copy(),u.copy())[0]
br=evaluate(a.copy(),b.copy(),u.copy())[1]
E=[np.mean((al*br)[(a==i)&(b==j)]) for i in range(2)for j in range(2)]
print("singlet correlations",np.round(E,4))
assert max(abs(E+np.array([1,1,1,-1])/np.sqrt(2)))<.015
