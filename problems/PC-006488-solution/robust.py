# SPDX-License-Identifier: Apache-2.0
"""Worst risk relative to the best linear estimator for each spectrum."""
import sys, itertools, csv
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import numpy as np
from scipy.optimize import minimize
from counts import (design,sky,nominal,levels,scale,stats,estimator,draw,
                    dip,cases,ntrain,ntest,q95,mahal)
top=np.max(np.stack(list(cases.values())),axis=0)
box=np.array(list(itertools.product((0.,1.),repeat=6)))
powers=top*np.sqrt(box)
testcases={**cases,"top":top,"high":top*[.4,.1,.9,1.,.5,.9]}
names=['1','13','123','15','fid','upper','ratio']
def stable(G,m,rms):
    # Scale nuisance columns before solving, including at zero power.
    d=np.r_[np.ones(4),np.sqrt(m)*scale(rms)]
    F=(G*d)*d[:,None]+np.diag(np.r_[np.zeros(4),np.ones(60)])
    D=F.diagonal()**-.5
    W=np.linalg.solve(F*D*D[:,None],np.eye(64)[:,1:4]*D[:,None]).T*(D*d)
    np.testing.assert_allclose(W @ G[:,:4],np.eye(4)[1:4],atol=1e-11)
    return W
def cov(W,G,m,s):
    H=(W @ G[:,4:])*scale(s)
    return (W @ G @ W.T)/m+H @ H.T
def loss(W,G,m):
    base=np.trace(W @ G @ W.T)/m
    H=(W @ G[:,4:])*scale(top)
    return base+box @ np.add.reduceat(np.sum(H*H,axis=0),levels**2-4)
def game(G,m,paired):
    oracle=np.array([np.trace(cov(estimator(G,m,rms=s),G,m,s)) for s in powers])
    # p lies in the simplex over vertices. The gradient of the dual
    # is the vector of competitive ratios at its optimal estimator.
    def value(p):
        w=p/oracle
        rms=top*np.sqrt(w @ box/w.sum())
        W=stable(G,m,rms)
        ratios=loss(W,G,m)/oracle
        return ratios @ p,ratios,W,rms
    # Re-optimize on a small active set. A gap check against all 64
    # vertices, independent of the optimizer's stopping rule, is final.
    select=np.arange(len(box))
    if paired:select=select[np.all(box[:,::2]==0,axis=1)]
    p=np.zeros(len(box))
    p[select]=1/len(select)
    for _ in range(20):
        def objective(x):
            a=np.zeros_like(p)
            a[select]=x
            v,g,*_=value(a)
            return -v,-g[select]
        opt=minimize(objective,p[select],jac=True,method="SLSQP",
                     bounds=[(0.,1.)]*len(select),
                     constraints=dict(type="eq",fun=lambda x:x.sum()-1,
                                      jac=lambda x:np.ones_like(x)),
                     options={"ftol":1e-14,"maxiter":400})
        p[:]=0
        p[select]=np.maximum(opt.x,0)
        p[p<1e-12]=0
        p/=p.sum()
        v,g,W,rms=value(p)
        if g.max()-v < 4e-8:break
        select=np.union1d(np.flatnonzero(p),np.argmax(g))
    assert g.max()-v < 2e-7, (g.max(),v)
    maps=[estimator(G,m),estimator(G,m,[3]),estimator(G,m,[2,3]),
          estimator(G,m,range(2,6)),estimator(G,m,rms=cases["mix"]),
          estimator(G,m,rms=top),W]
    upper=np.array([(loss(A,G,m)/oracle).max() for A in maps])
    return v,upper,p,rms,W
def safe(W,Z,G,m):
    # Variance proxy for the sphere-averaged Chernoff region.
    noise=W @ G @ W.T/m
    C=cov(W,G,m,top)
    rho=np.linalg.norm(dip)+np.sqrt(2*levels+1) @ top
    b=np.max(np.sqrt(mahal(W @ Z.T,C)))/m
    t=3.3
    r=3.57
    assert np.exp(t*t/2)*(r*t)/np.sinh(r*t)<.05 and t*b<3
    A=C+noise*((1+rho)/(1-t*b/3)-1)
    return A,r,b
def rows():
    for j,mode in enumerate(("paired","single")):
        Z=design(sky(mode))
        G=Z.T @ Z
        for h,mult in enumerate((.25,1.,4.)):
            m=nominal*mult/(3*128**2)
            v,upper,p,rms,W=game(G,m,j==0)
            A,r,b=safe(W,Z,G,m)
            print(mode,mult,"bounds",v,upper[-1],"max step",b,
                  "\nratios",upper,"\neffective rms",rms,
                  "\nsupport",[(int(i),float(p[i])) for i in np.flatnonzero(p)],flush=True)
            yield j,h,mode,mult,Z,G,m,v,upper,p,rms,W,A,r
def simulate():
    out=[]
    wt=[]
    for j,h,mode,mult,Z,G,m,v,upper,p,rms,W,A,r in rows():
        wt.extend([[mode,mult,i,p[i]] for i in np.flatnonzero(p)])
        fixed={"ratio":W,"upper":estimator(G,m,rms=top)}
        for i,(label,s) in enumerate(testcases.items()):
            seed=np.random.SeedSequence([6488,2026,j,h,i])
            y,truth=draw(Z,m,s,np.random.default_rng(seed))
            match=estimator(G,m,rms=s)
            oracle=np.trace(cov(match,G,m,s))
            err0=(match @ y-truth)[:,ntrain:]
            for name,B in fixed.items():
                C=cov(B,G,m,s)
                Ctop=cov(B,G,m,top)
                Ceff=cov(B,G,m,rms if name=="ratio" else top)
                Q,rad,b=safe(B,Z,G,m)
                e=(B @ y-truth)[:,ntrain:]
                risk=np.trace(C)
                loss=np.sum(e**2,axis=0)
                contrast=loss-np.sum(err0**2,axis=0)
                se=np.std(loss,ddof=1)/np.sqrt(ntest)
                sec=np.std(contrast,ddof=1)/np.sqrt(ntest)
                assert abs(loss.mean()-risk)<6*se
                assert abs(contrast.mean()-risk+oracle)<6*sec+1e-16
                bias=e.mean(axis=1)
                assert np.all(abs(bias)<6*np.sqrt(np.diag(C)/ntest))
                coverage=[np.mean(mahal(e,c)<=q95) for c in (C,Ceff,Ctop)]
                coverage.append(np.mean(mahal(e,Q)<=rad**2))
                out.append([mode,mult,label,name,oracle,risk,risk/oracle,
                            loss.mean(),se,contrast.mean(),sec,*stats(C),
                            *stats(np.cov(e)),*bias,*coverage])
    def save(name,columns,rows):
        with open(name+".csv","w",newline="") as f:
            wr=csv.writer(f,lineterminator="\n")
            wr.writerow(columns.split())
            for row in rows:
                assert len(row)==len(columns.split())
                wr.writerow([(v if isinstance(v,str) else "%.16g"%v) for v in row])
    save("weights","mask density vertex weight",wt)
    save("robust","mask density power fit oracle risk ratio mc_risk se_risk mc_excess se_excess "
         "cx cxy cxz cy cyz cz mc_cx mc_cxy mc_cxz mc_cy mc_cyz mc_cz mc_bx mc_by mc_bz "
         "cover_true cover_penalty cover_top cover_bound",out)
if __name__=="__main__":simulate()
