# SPDX-License-Identifier: Apache-2.0
"""PC-6488 count realizations and exact linear risks. Set BLAS threads to 1."""
import csv,hashlib,math
from pathlib import Path
import numpy as np
from scipy.special import sph_harm_y
from scipy.stats import chi2
from scipy.linalg import solve

def sky(mode,N=128):
    # Galactic equal-area grid with 3*N longitudes per ring
    z=(np.arange(N)+.5)*(2/N)-1
    phi=np.arange(3*N)*(2*np.pi/(3*N))
    b,a=np.meshgrid(z[np.abs(z)>.5],phi,indexing="ij")
    x,y=np.sqrt(1-b*b)*np.array([np.cos(a),np.sin(a)])
    pts=np.column_stack((x.ravel(),y.ravel(),b.ravel()))
    rotation=np.array([[-.0548755604162154,-.8734370902348850,-.4838350155487132],
                       [ .4941094278755837,-.4448296299600112, .7469822444972189],
                       [-.8676661490190047,-.1980763734312015, .4559837761750669]])
    eq=pts @ rotation
    good=np.ones(len(pts),dtype=bool)
    assert hashlib.sha256(Path("holes.txt").read_bytes()).hexdigest()=="141ba23e06a7ff14e2dceaafbfc92af6b4947b33a06d00f3304c28b5ca00e6af"
    for ra,dec,rad,ba,pos in np.loadtxt("holes.txt"):
        ra,dec,rad,pos=np.radians([ra,dec,rad,pos])
        t=np.array([np.cos(ra)*np.cos(dec),np.sin(ra)*np.cos(dec),np.sin(dec)])
        d=eq @ t
        if mode=="paired":d=abs(d)
        select=np.where(d>=np.cos(rad))[0]
        if ba<1 and select.size:
            east=np.array([-np.sin(ra),np.cos(ra),0.])
            north=np.cross(t,east)
            major=north*np.cos(pos)+east*np.sin(pos)
            minor=east*np.cos(pos)-north*np.sin(pos)
            p=eq[select]
            r2=(p @ major)**2+(p @ minor)**2/ba**2
            select=select[r2<=np.sin(rad)**2]
        good[select]=False
    return pts[good]

def design(pts):
    z=pts[:,2]
    az=np.arctan2(pts[:,1],pts[:,0])
    design=[np.ones_like(z),*pts.T]
    for l in range(2,8):
        for m in range(l+1):
            Y=sph_harm_y(l,m,np.arccos(z),az)
            if m==0:design.append(np.sqrt(4*np.pi)*Y.real)
            else:design.extend((np.sqrt(8*np.pi)*Y.real,np.sqrt(8*np.pi)*Y.imag))
    Z=np.stack(design,axis=1)
    for l in range(2,8):
        np.testing.assert_allclose(np.sum(Z[:,l*l:(l+1)**2]**2,axis=1),2*l+1,atol=1.e-11)
    return Z
nominal=1355352/.474
dip=np.array([.006,-.009,.004])
levels=np.arange(2,8)
cases={"none":np.zeros(6),"weak":np.array([0,.0015,0,0,0,0]),
       "oct":np.array([0,.006,0,0,0,0]),"mix":.003*np.sqrt(3/levels)}
ntrain,ntest=999,4000
q95=chi2.ppf(.95,3)
def scale(rms):
    return np.repeat(rms/np.sqrt(2*levels+1),2*levels+1)

def estimator(G,n,modes=(),rms=None):
    # Apply to Z^T y. Unpenalized first four columns.
    idx=list(range(4))
    weight=np.zeros(G.shape[0])
    if rms is not None:
        s=scale(rms)
        w=np.flatnonzero(s>0)
        idx.extend(w+4)
        weight[w+4]=1/(n*s[w]**2)
    else:
        for l in modes:idx.extend(range(l*l,(l+1)**2))
    B=np.zeros((3,G.shape[1]))
    A=G[np.ix_(idx,idx)]+np.diag(weight[idx])
    B[:,idx]=solve(A,np.eye(len(idx))[:,1:4],assume_a='pos').T
    np.testing.assert_allclose(B @ G[:,:4],np.eye(4)[1:4],atol=5.e-10)
    return B

def draw(Z,n,rms,rng):
    ans=[]
    assert np.linalg.norm(dip)+np.sqrt(2*levels+1) @ rms < .25
    for start in range(0,ntrain+ntest,40):
        size=min(40,ntrain+ntest-start)
        co=np.zeros((Z.shape[1],size))
        co[1:4]=dip[:,None]*rng.choice([-1.,1.],size=size)
        for l,p in zip(levels,rms):
            u=rng.standard_normal((2*l+1,size))
            co[l*l:(l+1)**2]=p*u/np.linalg.norm(u,axis=0)
        cnt=rng.poisson(n*(1+Z @ co))
        ans.append((Z.T @ (cnt/n-1),co[1:4]))
    return (np.hstack(a) for a in zip(*ans))

def mahal(d,c):
    return np.sum(d*(np.linalg.inv(c) @ d),axis=0)
def stats(C):
    return C[np.triu_indices(3)].tolist()
def rms_threshold(G,n):
    A=estimator(G,n)
    B=estimator(G,n,[3])
    ns=np.trace(B @ G @ B.T-A @ G @ A.T)/n
    leak=np.linalg.norm(A @ G[:,9:16])**2/7
    return np.sqrt(ns/leak),leak

def main():
    cols=["mask","density","power","fit","risk","mc_risk","se_risk",
          "cx","cxy","cxz","cy","cyz","cz",
          "mc_cx","mc_cxy","mc_cxz","mc_cy","mc_cyz","mc_cz",
          "mc_bx","mc_by","mc_bz","coverage_noise","coverage_true",
          "cut_cal","coverage_cal","max_fixed_bias"]
    out=[]
    for j,mode in enumerate(("paired","single")):
        for N in [64,256,128]:
            pts=sky(mode,N)
            Z=design(pts)
            G=Z.T @ Z
            n0=nominal/(3*N*N)
            print(mode,N,"fsky %.7f, T %.8f, leakage %.6f"%
                    (len(pts)/(3*N*N),*rms_threshold(G,n0)),flush=True)
        del pts
        for h,mult in enumerate((.25,1.,4.)):
            n=n0*mult
            hard={"1":estimator(G,n),"13":estimator(G,n,[3]),
                  "123":estimator(G,n,[2,3]),"15":estimator(G,n,range(2,6))}
            for i,(label,rms) in enumerate(cases.items()):
                seed=np.random.SeedSequence([6488,2026,j,h,i])
                y,truth=draw(Z,n,rms,np.random.default_rng(seed))
                fits={**hard,"fid":estimator(G,n,rms=cases["mix"]),
                      "match":estimator(G,n,rms=rms)}
                harms=scale(rms)
                R=[]
                for name,W in fits.items():
                    noise=(W @ G @ W.T)/n
                    leak=(W @ G[:,4:])*harms
                    C=noise+leak @ leak.T
                    e=W @ y-truth
                    ctest=e[:,ntrain:]
                    bias=ctest.mean(axis=1)
                    loss=np.sum(ctest**2,axis=0)
                    dist=mahal(e,C)
                    tcal=np.sort(dist[:ntrain])[int(.95*(ntrain+1))-1]
                    cmc=np.cov(ctest)
                    cov=[np.mean(mahal(ctest,noise)<=q95),
                         np.mean(dist[ntrain:]<=q95),tcal,
                         np.mean(dist[ntrain:]<=tcal)]
                    # Worst deterministic bias for a pure octupole of given rms.
                    bmax=rms[1]*np.linalg.norm(W @ G[:,9:16],2)
                    risk=np.trace(C)
                    se=np.std(loss,ddof=1)/np.sqrt(ntest)
                    assert abs(loss.mean()-risk)<6*se
                    assert np.all(abs(bias)<6*np.sqrt(np.diag(C)/ntest))
                    row=[mode,mult,label,name,risk,loss.mean(),se,*stats(C),
                         *stats(cmc),*bias,*cov,bmax]
                    out.append(row)
                    R.append(risk)
                assert np.all(np.array(R)>=R[-1]-1.e-15)
                print(mode,mult,label,"risks x1e6"," ".join("%.3f"%(v*1e6) for v in R),
                      "matched cover %.4f %.4f %.4f"%(cov[0],cov[1],cov[3]),flush=True)
    with open("results.csv","w",newline="") as f:
        output=csv.writer(f,lineterminator="\n")
        output.writerow(cols)
        for row in out:
            assert len(row)==len(cols)
            output.writerow([(v if isinstance(v,str) else "%.10g"%v) for v in row])

if __name__=="__main__":main()
