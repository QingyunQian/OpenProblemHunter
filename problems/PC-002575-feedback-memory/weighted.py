# SPDX-License-Identifier: Apache-2.0
"""Dyadic weighted vacuum memory against a continuous-kernel feedback echo."""
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply

T=1.25
g=.65
beta=.8
omega=.89
strength=.36
alpha=beta+1j*omega
def exact(echo):
    h=T/2
    within=h/alpha+np.expm1(-alpha*h)/alpha**2
    across=(np.expm1(-alpha*h)/alpha)**2
    return np.exp(-4*g**2*(2*within+(-1 if echo else 1)*across).real)

class Memory:
    def __init__(self,L):
        # Innovations of the OU process at each successive midpoint.
        self.L=L
        self.left=np.array([j*T/2**(r-1) for r in range(1,L) for j in range(2**(r-1))])
        self.width=T/np.array([2**(r-1) for r in range(1,L) for j in range(2**(r-1))])
        self.center=self.left+.5*self.width
        self.rho=np.exp(-beta*self.width/2)
        self.norm=np.sqrt(np.tanh(beta*self.width/2))
        self.weights=np.array([1,1]+[r+1 for r in range(1,L) for _ in range(2**(r-1))])
        states=[()]
        ix={():0}
        rows,cols,ind,amp=[],[],[],[]
        for key in states:
            free=L-sum(self.weights[j] for j in key)
            for j in range(np.searchsorted(self.weights,free,side="right")):
                q=tuple(sorted(key+(j,)))
                if q not in ix:
                    ix[q]=len(states)
                    states.append(q)
                rows.append(ix[q])
                cols.append(ix[key])
                ind.append(j)
                amp.append(np.sqrt(1+key.count(j)))
        self.dim=len(states)
        self.idx=(rows,cols)
        self.ind=np.array(ind)
        self.amp=np.array(amp)
        self.parity=np.array([(-1.)**len(key) for key in states])
    def vector(self,t):
        D=lambda a:np.exp(-beta*abs(t-a))
        v=np.exp(-beta*T)
        b=self.rho/(1+self.rho**2)
        m=(D(self.center)-b*(D(self.left)+D(self.left+self.width)))/self.norm
        return g*np.exp(1j*omega*t)*np.r_[D(0),(D(T)-v*D(0))/np.sqrt(1-v*v),m]
    def check(self):
        step=T/(2**(self.L-1))
        for i in [0,1,2**(self.L-1)-1,2**(self.L-1)]:
            s=i*step
            for t in [.017,.451,.993]:
                assert abs(self.vector(s).conj()@self.vector(t)-g*g*np.exp(-beta*abs(s-t)+1j*omega*(t-s)))<1.e-12
    def evolve(self,steps):
        # Column 0 does not flip. Column 1 flips at half time.
        u=np.zeros((self.dim,2),complex)
        u[0,:]=1.
        h=T/steps
        for j in range(steps):
            if j==steps//2:
                u[:,1]*=self.parity
            v=self.vector((j+.5)*h)
            C=csr_matrix((self.amp*v[self.ind],self.idx),shape=(self.dim,self.dim))
            u=expm_multiply((-1j*h)*(C+C.getH()),u,traceA=0.)
        assert np.max(abs(np.sum(abs(u)**2,axis=0)-1))<3.e-12
        # Opposite Z drives differ by parity. Intermediate flip in the toggling
        # frame is implemented by conjugation. The last parity does not change overlap.
        return self.parity@(abs(u)**2)

if __name__=="__main__":
    target=np.array([exact(b) for b in [0,1]])
    print("exact overlaps %.10f %.10f"%tuple(target))
    print("cost cap / dimension / plain / echo / joint trace error")
    for L in (2,4,6,8,10):
        mem=Memory(L)
        mem.check()
        obs=mem.evolve(1024)
        # Weak Z measurement has diagonal entries sqrt((1 +/- strength)/2).
        err=np.sqrt(1-strength**2)*np.abs(obs-target).sum()/2
        print(L,mem.dim,"%.10f %.10f %.9g"%(*obs,err),flush=True)
    assert err<.005
    print("OK")
