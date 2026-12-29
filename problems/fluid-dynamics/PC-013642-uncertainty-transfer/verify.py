"""SPDX-License-Identifier: Apache-2.0
Low-resolution Galerkin check, one CPU thread.
"""
import numpy as np
from scipy.fft import rfftn, irfftn

N = 16
dt = .03
nu = .045
rng = np.random.default_rng(13642)
k = np.fft.fftfreq(N)*N
kx, ky, kz = np.meshgrid(k,k,np.arange(1+N//2),indexing='ij')
K = np.array([kx,ky,kz])
K2 = np.sum(K*K, axis=0)
mask = (K2>0)&(K2<=25)
weight = np.where(kz==0,1.,2.)
forcing = (K2>0)&(K2<4)
axes = (-3,-2,-1)

def fft(x):
    return rfftn(x,axes=axes,norm="forward",workers=1)
def ifft(x):
    return irfftn(x,axes=axes,norm="forward",workers=1)
def project(v):
    return mask*(v-K*np.sum(K*v,axis=1,keepdims=True)/np.maximum(1,K2))
def energy(v):
    return weight*np.sum(abs(v)**2,axis=1)
def random(m):
    x = project(fft(rng.normal(size=(m,3,N,N,N))))
    return x/np.sqrt(np.sum(energy(x),axis=axes))[:,None,None,None,None]
def cross(a,b):
    return np.cross(a,b,axis=1)
def transfer(v):
    w = ifft(1j*cross(K[None],v))
    f = np.sum(energy(v)*forcing,axis=axes)
    return project(fft(cross(ifft(v),w)))+v*forcing/f[:,None,None,None,None]
def rhs(v):
    return transfer(v)-nu*K2*v
def step(v):
    y = v+dt*rhs(v)
    z = .75*v+.25*(y+dt*rhs(y))
    return v/3+2*(z+dt*rhs(z))/3

u = random(1)
for _ in range(600):
    u = step(u)
eps = .02*random(16)
u = np.concatenate((u,u+eps,u-eps))
shells = [K2==m for m in range(4,26) if (K2==m).any()]
def diagnose(u):
    m = u[1:].mean(axis=0,keepdims=True)
    E = energy(m)[0]
    G = energy(u[1:]).mean(axis=0)
    T = transfer(u)
    M = T[1:].mean(axis=0)
    Tm = weight*(m[0].conj()*M).real.sum(axis=0)
    Ta = weight*(u[1:].conj()*T[1:]).real.sum(axis=1).mean(axis=0)
    dx = np.array([((Ta[s].sum()/G[s].sum())-(Tm[s].sum()/E[s].sum()))/K2[s][0] for s in shells])
    L = np.array([-np.log(E[s].sum()/G[s].sum())/(2*K2[s][0]) for s in shells])
    return dx,L,E,G,m

print("t, high-shell variance fraction, low-shell D, predicted and observed high-shell coherence power, base-forecast comparison")
def compare(t,u,dx,L,E,G,m):
    low = (K2>=4)&(K2<12)
    hi = (K2>=12)&mask
    D = -.5*np.sum(np.log(E[low].sum()/G[low].sum()))/(G[low]@K2[low]/G[low].sum())
    coh = E[hi].sum()/G[hi].sum()
    pred = np.sum(G[hi]*np.exp(-2*D*K2[hi]))/G[hi].sum()
    base = E[hi].sum()/energy(u[:1])[0][hi].sum()
    print("%.2f %.5f %.6f %.5f %.5f %.5f" % (t,1-coh,D,pred,coh,base),flush=True)

data = diagnose(u)
L0 = data[1]
prev = data[0]
integ = 0.
for i in range(1,401):
    u = step(u)
    if i%2 == 0:
        data = diagnose(u)
        integ = integ+dt*(prev+data[0])
        prev = data[0]
    if i%50==0:
        compare(i*dt,u,*data)
print("max shell discrepancy of integrated nonlinear budget", "%.6f" % max(abs(L0+integ-data[1])))
assert np.all(np.isfinite(u)) and max(abs(L0+integ-data[1])) < .02
