# SPDX-License-Identifier: Apache-2.0
"""Recompute population results and audit all Monte Carlo estimates."""
import csv,sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from counts import design,sky,estimator,scale,nominal,cases,rms_threshold,stats,ntest
with open("results.csv") as f:rows=list(csv.DictReader(f))
key={(r["mask"],float(r["density"]),r["power"],r["fit"]):r for r in rows}
assert len(key)==len(rows)==144
zmax=bmax=0.
for mode in ("paired","single"):
    for N in (64,256,128):
        p=sky(mode,N)
        Z=design(p)
        G=Z.T @ Z
        n0=nominal/(3*N**2)
        print(mode,N,"fsky %.7f, T %.8f, leakage %.6f"%
              (len(p)/(3*N*N),*rms_threshold(G,n0)))
    for h in (.25,1.,4.):
        n=n0*h
        for label,rms in cases.items():
            fits={"1":estimator(G,n),"13":estimator(G,n,[3]),
                  "123":estimator(G,n,[2,3]),"15":estimator(G,n,range(2,6)),
                  "fid":estimator(G,n,rms=cases["mix"]),
                  "match":estimator(G,n,rms=rms)}
            # independent Woodbury construction of the optimum
            H=Z[:,4:]*scale(rms)
            X=Z[:,:4]
            U=X-H @ np.linalg.solve(np.eye(H.shape[1])/n+H.T @ H,H.T @ X)
            best=np.linalg.solve(U.T @ X,U.T)[1:]
            np.testing.assert_allclose(fits["match"] @ Z.T,best,atol=3e-14)
            risks=[]
            for k,W in fits.items():
                B=W @ Z.T
                L=B @ H
                C=(B @ B.T)/n+L @ L.T
                row=key[mode,h,label,k]
                V=np.array([float(row[c]) for c in ("cx","cxy","cxz","cy","cyz","cz")])
                np.testing.assert_allclose(stats(C),V,atol=2.e-12)
                r=np.trace(C)
                assert abs(r-float(row["risk"]))<1.e-12
                risks.append(r)
                zmax=max(zmax,abs(r-float(row["mc_risk"]))/float(row["se_risk"]))
                bias=np.array([float(row["mc_b"+c]) for c in "xyz"])
                bmax=max(bmax,np.max(abs(bias)/np.sqrt(C.diagonal()/ntest)))
            assert min(risks)>=risks[-1]-1.e-13
            print(mode,h,label,"risks x1e6"," ".join("%.3f"%(v*1e6) for v in risks))
print("max MC deviations in standard errors (risk, bias) %.3f %.3f"%(zmax,bmax))
assert zmax<3 and bmax<3.5
for c in ["coverage_noise","coverage_true","coverage_cal"]:
    for fit in ["all","match"]:
        q=[float(r[c]) for r in rows if fit=="all" or r["fit"]==fit]
        print(c,fit,min(q),max(q))

# Recompute the primal and dual values without running an optimizer.
import validate
