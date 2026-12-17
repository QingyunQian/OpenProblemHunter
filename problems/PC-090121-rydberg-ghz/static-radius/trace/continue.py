"""PC-90121. Scaled, box-constrained Gauss-Newton steps with adaptive endpoint weights."""
from shoot import Pulse,get,schedule
from concurrent.futures import ProcessPoolExecutor
import json,sys,time
from pathlib import Path
import numpy as np
from scipy.linalg import solve
from scipy.optimize import minimize
from datetime import datetime,timezone
def model(pack):
    u,x,jac=pack
    return pulse.residual(u,x,jac)
def solve_box(A,z,lo,hi):
    # Block active-set iteration. Fix any violated coordinates, release wrong-sign multipliers.
    x=np.zeros_like(z)
    fixed=((lo>=-1e-12)&(z>0))|((hi<=1e-12)&(z<0))
    seen=set()
    for _ in range(60):
        key=(fixed.tobytes(),x[fixed].tobytes())
        if key in seen:break
        seen.add(key)
        f=~fixed
        rhs=-z[f]-A[f][:,fixed]@x[fixed]
        x[f]=solve(A[f][:,f],rhs,assume_a='pos',check_finite=False)
        hit=f&((x<lo)|(x>hi))
        if hit.any():
            x=np.clip(x,lo,hi)
            fixed|=hit
            continue
        g=A@x+z
        rel=fixed&(((x<=lo+1e-11)&(g< -1e-10))|((x>=hi-1e-11)&(g>1e-10)))
        if not rel.any():return x
        fixed[rel]=False
    def fn(dx):
        h=A@dx
        return .5*dx@h+z@dx,h+z
    return minimize(fn,x,jac=True,bounds=list(zip(lo,hi)),method='L-BFGS-B',options=dict(ftol=1e-16,gtol=1e-10,maxiter=350,maxcor=32)).x
if __name__=='__main__':
    i,steps=map(int,sys.argv[1:3])
    name=sys.argv[3]
    inputs=sys.argv[4] if len(sys.argv)>4 else 'dn/submission/submission.json'
    spec=json.load(open('task/instances.json'))['tiers'][i-1]
    pulse=Pulse(spec)
    u=get(json.load(open(inputs)),pulse.id)
    K=len(u); D=spec['Delta_max']
    lo=np.tile([.02000001,0.,-np.inf,-D],K)
    hi=np.tile([2.,1.,np.inf,D],K)
    c=np.tile([1.,0.,0.,0.],K)
    scale=np.tile([.15,.5,.9,2.5],K)
    best=u[:,0].sum()
    damp=[.00020,.00015,.00012][i-1]
    price=[.00133,.00106,.000865][i-1]
    weights=np.array([1.,.0001,.00003] if i==3 else [1.])
    tests=[1,.98,1.02] if i==3 else [1]
    goals=np.array([pulse.tol*.994,.00479,.00479] if i==3 else [pulse.tol*.996])
    pool=ProcessPoolExecutor(max_workers=3) if i==3 else None
    def run(v,j):
        args=[(v,x,j) for x in tests]
        return list(pool.map(model,args) if pool else map(model,args))
    print('start',datetime.now(timezone.utc).isoformat(),i,steps,inputs)
    t0=time.time()
    for it in range(steps):
        vals=run(u,True)
        loss=np.array([y@y for y,J in vals])
        T=sum(u[:,0])
        new=(T<best and loss[0]<pulse.tol*.9999 and (i!=3 or max(loss[1:])<.00499))
        if new:
            best=T
            Path(name+'.json').write_text(json.dumps(schedule(u),indent=2))
        if new or it%10==0:print(it,round(T,9),loss,round(damp,9),'price',price,'weights',weights,'saved',new,'sec',round(time.time()-t0,2),flush=True)
        J=np.vstack([np.sqrt(w)*J for w,(y,J) in zip(weights,vals)])
        r=np.concatenate([np.sqrt(w)*y for w,(y,J) in zip(weights,vals)])
        F=weights@loss
        A=J.T@J
        z=J.T@r+price/2*c
        for attempt in range(10):
            step=solve_box(A+np.diag(damp/scale**2),z,lo-u.ravel(),hi-u.ravel())
            v=np.clip(u.ravel()+step,lo,hi).reshape(K,4)
            pred=-2*z@step-step@A@step
            if pred<=0:break
            trial=np.asarray(run(v,False))
            gain=F-weights@trial-price*c@step
            if gain>0:
                u=v
                damp=np.clip(damp*np.clip(1.8-1.55*gain/pred,.38,2),1.e-10,.05)
                break
            damp*=3.5
        price*=np.clip((goals[0]/max(loss[0],goals[0]/4))**.35,.75,1.22)
        if i==3:weights[1:]=np.clip(weights[1:]*np.clip((loss[1:]/goals[1:])**2,.80,1.5),.00002,.25)
    print('end',datetime.now(timezone.utc).isoformat(),'best',best)
