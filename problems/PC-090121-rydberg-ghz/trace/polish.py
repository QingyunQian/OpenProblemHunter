"""Damped linearized terminal-state residual search for rydberg-ghz-transfer-v1."""
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from src.hamiltonian import build_rydberg_operators, build_symmetric_subspace_ops

KEYS = ('dt','omega','phi','delta')

class Pulse:
    def __init__(self,spec):
        self.spec=spec
        op=build_symmetric_subspace_ops(build_rydberg_operators(spec['N'],spec['V1']))
        self.X=(op.A_plus+op.A_minus).real/2
        self.Z=op.H_det_diag
        self.V=op.H_int_diag
        self.g=op.psi0
        self.t=op.psi_ghz.real
        self.tol=1-spec['target_fidelity']
        self.rob=1-spec['min_robust_fidelity']
        self.eps=spec['robust_eps']
        self.id=spec['id']
        self.n=op.dim

    def residual(self,u,scale=1.,jac=True):
        state=self.g.copy()
        saved=[]
        ix=np.diag_indices(self.n)
        for dt,om,ph,de in u:
            H=self.X*(om*scale)
            H[ix]+=self.V+de*self.Z
            d,Q=np.linalg.eigh(H)
            phase=np.exp(1j*ph*self.Z)
            V=phase[:,None]*Q
            e=np.exp(-1j*d*dt)
            v=V.conj().T@state
            y=V@(e*v)
            if jac:
                # Spectral divided differences in the real, zero-phase basis.
                M=d[:,None]-d
                ok=np.abs(M)>1.e-8
                L=(e[:,None]-e)/np.where(ok,M,1.)
                L[~ok]=(-.5j*dt*(e[:,None]+e))[~ok]
                L*=v[None,:]
                ao=(L*(Q.T@self.X@Q))@np.ones(self.n)*scale
                ad=(L*(Q.T@(self.Z[:,None]*Q)))@np.ones(self.n)
                at=-1j*d*e*v
                ap=1j*(self.Z*y-V@(e*(V.conj().T@(self.Z*state))))
                block=np.column_stack([V@at,V@ao,ap,V@ad])
                U=(V*e)@V.conj().T
                saved.append((U,block))
            state=y
        residual=state-self.t*(self.t@state)
        if not jac:return float(np.vdot(residual,residual).real)
        J=np.empty((self.n,4*len(u)),complex)
        tail=np.eye(self.n,dtype=complex)
        for k in reversed(range(len(u))):
            U,B=saved[k]
            J[:,4*k:4*k+4]=tail@B
            if k:tail=tail@U
        J-=self.t[:,None]*(self.t@J)[None,:]
        return np.r_[residual.real,residual.imag],np.vstack((J.real,J.imag))

def schedule(u):
    a=u.copy()
    a[:,2]=(a[:,2]+np.pi)%(2*np.pi)-np.pi
    return {key:col.tolist() for key,col in zip(KEYS,a.T)}

def get(p,tier):
    return np.array([p["tiers"][tier][key] for key in KEYS],float).T

def search(p,u,steps,tag):
    n=len(u)
    cap=p.spec['Delta_max']
    low=np.tile([.0200001,0.,-np.inf,-cap],n)
    high=np.tile([2.5,1.,np.inf,cap],n)
    unit=np.tile([.36,.75,.75,1.5],n)
    c=np.tile([1.,0.,0.,0.],n)
    start=time.monotonic()
    best=1.e10
    damp=.001
    weight=0.10 if p.eps else 0.
    a=p.tol*.32
    def score(u):
        return p.residual(u,jac=False), (sum(p.residual(u,1+q*p.eps,False) for q in (-1,1))/2 if p.eps else 0.)
    for it in range(steps):
        r,J=p.residual(u)
        fn=r@r
        fr=0.
        M=J.T@J
        g=J.T@r
        if p.eps:
            for q in (-1,1):
                y,D=p.residual(u,1+q*p.eps)
                fr+=y@y/2
                M+=(weight*.5)*(D.T@D)
                g+=(weight*.5)*(D.T@y)
        dur=u[:,0].sum()
        if it%10==0 or (fn<p.tol*.993 and fr<p.rob*.995 and dur<best):
            print(it,'t',round(dur,8),'loss',fn,fr,'damp',damp,'alpha',a,'wr',weight,'s',round(time.monotonic()-start,1),flush=True)
        if fn<p.tol*.993 and fr<p.rob*.995 and dur<best:
            best=dur
            Path(tag+'.json').write_text(json.dumps(schedule(u),indent=2)+'\n')
        ratio=max(fn/p.tol,fr/p.rob)
        actual=fn+weight*fr
        for retry in range(8):
            mat=(M+np.diag(damp/unit**2))
            rhs=g+.5*a*c
            lo=low-u.ravel()
            hi=high-u.ravel()
            def obj(v):
                grad=mat@v
                return .5*v@grad+rhs@v,grad+rhs
            res=minimize(obj,np.zeros_like(g),jac=True,bounds=list(zip(lo,hi)),method='L-BFGS-B',
                         options={'maxiter':160,'maxcor':24,'gtol':1.e-8,'ftol':1.e-15})
            v=res.x
            guess=(u.ravel()+v).clip(low,high).reshape(-1,4)
            f1=p.residual(guess,jac=False)
            pred=-2*rhs@v-v@M@v
            if f1-actual+a*c@v>0 and retry<7:
                damp*=3.5
                continue
            f2=0.
            if p.eps:f2=sum(p.residual(guess,1+q*p.eps,False) for q in (-1,1))/2
            gain=actual-f1-weight*f2-a*c@v
            if gain<=0:
                damp*=3.5
                continue
            u=guess
            if gain>.82*pred:damp*=.63
            elif gain<.3*pred:damp*=2.
            damp=min(.1,max(1.e-7,damp))
            break
        if p.eps:
            weight=np.clip(weight*np.clip((max(.05,fr/p.rob)/max(.05,fn/p.tol))**.30,.76,1.4),.007,1.6)
        a=np.clip(a*np.clip((.975/max(.05,ratio))**.25,.55,1.45),1.e-7,.02)
    print("best",best,flush=True)

if __name__=='__main__':
    k=int(sys.argv[1])
    steps=int(sys.argv[2])
    folder=Path("task")
    spec=json.loads((folder/'instances.json').read_text())['tiers'][k-1]
    p=Pulse(spec)
    ref=json.loads((folder/'challenger_submission.json').read_text())
    u=get(ref,p.id)
    search(p,u,steps,'best'+str(k))
