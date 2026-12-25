# SPDX-License-Identifier: Apache-2.0
"""Independent thin QR coordinate system, no optimization in this check."""
import csv,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import numpy as np
from counts import (sky,design,estimator,levels,scale,stats,nominal,
                    ntest,dip,cases)
from robust import powers,top,testcases,box,safe
def gls(X,H,m):
    V=np.eye(len(X))/m+H @ H.T
    U=np.linalg.solve(V,X)
    B=np.linalg.solve(X.T @ U,U.T)[1:]
    np.testing.assert_allclose(B @ X,np.eye(4)[1:],atol=1e-11)
    return B,float(np.trace(B @ V @ B.T))
def l(W,R,m):
    return np.sum(W**2)/m+np.sum(((W @ R[:,4:])*scale(top))**2,axis=0) @ np.repeat(box,2*levels+1,axis=1).T
def csvrows(file):
    with open(file+".csv") as f:return list(csv.DictReader(f))
def test(row,C,bias,risk):
    for k,v in zip("cx cxy cxz cy cyz cz".split(),stats(C)):
        assert abs(v-float(row[k]))<2e-12
    for j,k in enumerate("xyz"):
        if "b"+k in row:assert abs(bias[j]-float(row["b"+k]))<5e-10
        diff=abs(bias[j]-float(row["mc_b"+k]))
        assert diff<6*np.sqrt(C[j,j]/ntest)
    assert abs(risk-float(row["risk"]))<2e-12
    assert abs(float(row["mc_risk"])-risk)<6*float(row["se_risk"])
    for k,v in row.items():
        if k.startswith("cover_"):assert 0<=float(v)<=1
wt=csvrows("weights")
sim=csvrows("robust")
det=csvrows("aligned")
ori=np.loadtxt("orientation.txt")
idx={(row["mask"],float(row["density"]),row["power"],row["fit"]):row for row in sim}
jdx={(float(row["density"]),float(row["rms"]),row["fit"]):row for row in det}
assert len(idx)==len(sim)==72 and len(jdx)==len(det)==24 and ori.shape==(6,23)
for mode in ("paired","single"):
    Z=design(sky(mode))
    R=np.linalg.qr(Z,mode='r')
    X=R[:,:4]
    H=R[:,4:]
    G=R.T @ R
    for mult in (.25,1.,4.):
        m=nominal*mult/(3*128**2)
        p=np.zeros(64)
        for row in wt:
            if row["mask"]==mode and float(row["density"])==mult:
                p[int(row["vertex"])]+=float(row["weight"])
        assert np.all(p>=0) and abs(p.sum()-1)<1e-10
        p/=p.sum()
        vec=np.array([gls(X,H*scale(s),m)[1] for s in powers])
        w=p/vec
        rms=top*np.sqrt(w @ box/w.sum())
        W,v=gls(X,H*scale(rms),m)
        lower=v*w.sum()
        upper=(l(W,R,m)/vec).max()
        assert -1e-10<upper-lower<2e-7
        hard=[estimator(G,m,a) @ R.T for a in ((),(3,),(2,3),range(2,6))]
        upper_fit=gls(X,H*scale(top),m)[0]
        hard.extend((gls(X,H*scale(cases["mix"]),m)[0],upper_fit,W))
        print(mode,mult,"ratio"," ".join("%.5f"%(l(B,R,m)/vec).max() for B in hard))
        print("effective rms x1e3"," ".join("%.5f"%t for t in rms*1e3))
        for fit,B in [("ratio",W),("upper",upper_fit)]:
            back=np.linalg.solve(R,B.T).T
            A,rad,b=safe(back,Z,G,m)
            print(fit,'max step %.6f'%b)
            assert 0<3.3*b<3 and np.linalg.eigvalsh(A).min()>0
            for k,s in testcases.items():
                row=idx[mode,mult,k,fit]
                F=B @ (H*scale(s))
                C=B @ B.T/m+F @ F.T
                r0=gls(X,H*scale(s),m)[1]
                risk=np.trace(C)
                test(row,C,np.zeros(3),risk)
                assert abs(float(row["oracle"])-r0)<1e-12
                assert abs(float(row["ratio"])-risk/r0)<1e-9
                assert abs(risk-r0-float(row["mc_excess"]))<6*float(row["se_excess"])+1e-15
        if mode!="paired":continue
        E=R[:,9:16]
        _,_,right=np.linalg.svd(hard[0] @ E,full_matrices=False)
        d=right[0]
        if d[np.argmax(abs(d))]<0:d=-d
        for s in (.0015,.006):
            Y=ori[(ori[:,0]==mult)&(ori[:,1]==s),2:].reshape(3,7)
            Y=Y/np.linalg.norm(Y)
            B,lower=gls(X,E @ Y.T*s,m)
            fits=hard[:2]+[gls(X,E*s/np.sqrt(7),m)[0],B]
            risks=[]
            for name,U in zip(("1","13","match","aligned"),fits):
                bias=s*(U @ E) @ d
                C=U @ U.T/m
                risk=np.trace(C)+bias @ bias
                worst=np.trace(C)+s*s*np.linalg.norm(U @ E,2)**2
                row=jdx[mult,s,name]
                test(row,C,bias,risk)
                assert abs(worst-float(row["worst"]))<2e-12
                risks.append(worst)
            assert -1e-10<risks[-1]/lower-1<2e-7
            print("worst direction",mult,s," ".join("%.5f"%(r*1e6) for r in risks))
for a in [sim,det]:
    for k in a[0]:
        if k.startswith("cover_"):
            x=[float(r[k]) for r in a]
            print(len(a),k,min(x),max(x))
print("All six spectrum and six fixed-sky games have relative dual gap < 0.0000002")
