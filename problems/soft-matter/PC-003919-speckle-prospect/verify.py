# SPDX-License-Identifier: Apache-2.0
"""Prospectively register intensity-only maps, then score their localization."""
import os
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[k]="1"
import sys, subprocess, hashlib
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np

root=Path(__file__).resolve().parent
sizes=[(4,192),(5,96)]
def build(path):
    subprocess.run(["g++","-O3","-std=c++17","-ffp-contract=off",str(root/"probe.cpp"),
                    "-o",str(path/"glass")],check=True)
def run(path,mode):
    with (path/mode).open("wb") as f:
        for m,reps in sizes:
            subprocess.run([str(path/"glass"),mode,str(m),str(reps)],check=True,stdout=f)

def rank(x):
    order=np.argsort(-x,axis=-1,kind="stable")
    return np.argsort(order,axis=-1)+1

def register(path):
    raw=np.loadtxt(path/"probe")
    maps={}
    rng=np.random.default_rng(8931791)
    for m,reps in sizes:
        y=raw[raw[:,0]==m].reshape(reps,2,m*m,52)
        assert np.all(y[...,1]==np.arange(reps)[:,None,None])
        assert np.all(y[...,2]==np.arange(2)[None,:,None])
        assert np.all(y[...,3]==np.arange(m*m))
        I=y[...,4:]
        for count in [100000.,10000.,1000.,None]:
            S=I if count is None else rng.poisson(I*count).astype(float)/count
            # Normalize by local brightness squared. Remove the mean Poisson bias.
            noise=0 if count is None else S.sum(1)/count
            score=((S[:,1]-S[:,0])**2-noise).sum(-1)/(S**2).sum((1,3))
            assert np.isfinite(score).all()
            maps[(m,count)]=rank(score)
    with (path/"ranks").open('w') as f:
        for key,val in maps.items():
            for seed,row in enumerate(val):
                print(*key,seed,*row,file=f)
    return maps

def audit(path,maps):
    obs=np.loadtxt(path)
    rng=np.random.default_rng(124496)
    for count in [100000.,10000.,1000.,None]:
        print("photons per intensity unit",count)
        for m,reps in sizes:
            d=obs[obs[:,0]==m]
            assert d.shape==(reps,5) and np.all(d[:,1]==np.arange(reps))
            assert np.all((d[:,2]==61)|(d[:,4]>=.04))
            use=(d[:,2]>0)&(d[:,2]<=60)
            y=d[use,3].astype(int)
            assert np.all((y>=0)&(y<m*m))
            R=maps[(m,count)][use]
            assert np.all(np.sort(R,axis=1)==np.arange(1,m*m+1))
            ranks=R[np.arange(len(R)),y]
            hit=(ranks<=m).astype(float)
            auc=(m*m-ranks)/(m*m-1.)
            if count==100000.:
                print("m, total, during probe, censored, eligible, median first strain",
                      m,reps,(d[:,2]==0).sum(),(d[:,2]==61).sum(),
                      len(y),np.median(d[use,2])*.001)
            b=rng.integers(0,len(y),size=(10000,len(y)))
            for label,j,base in [("top1",ranks==1,1/(m*m)),("top-m",hit,1/m),("AUC",auc,.5)]:
                ci=np.quantile(j[b].mean(1),[.025,.975])
                print(m,label,"observed [95%] baseline",round(j.mean(),5),np.round(ci,5),base)
            if count==100000.:
                # Map-label permutations between whole samples.
                null=np.array([np.mean((m*m-R[rng.permutation(len(y)),y])/(m*m-1.))
                               for _ in range(9999)])
                assert auc.mean()>.5 and hit.mean()>1/m and (null>=auc.mean()).sum()<100
                print("permuted AUC mean and upper-tail p",round(null.mean(),5),
                      (1+(null>=auc.mean()).sum())/10000)
                for mask in [d[use,2]<=5,d[use,2]>5]:
                    if mask.any():
                        print("stratum n, AUC, top-m",mask.sum(),round(auc[mask].mean(),5),
                              round(hit[mask].mean(),5))
    print("checks passed")
if __name__=="__main__":
    if len(sys.argv)==1:
        with TemporaryDirectory() as tmp:
            path=Path(tmp)
            build(path)
            run(path,"probe")
            maps=register(path)
            run(path,"events")
            audit(path/"events",maps)
    elif sys.argv[1]=="--cached":
        for file,expected in [("ranks.txt","d04db4bc9254e628b2b79028be65613478090b94c37ea9473fd1834f7703c8a0"),
                              ("events.txt","dd51c2f181305fae73ad7fde62fca71371210fa75e9b7d59abbeaed8cc77465d")]:
            assert hashlib.sha256((root/file).read_bytes()).hexdigest()==expected
        maps={(m,v):np.empty((r,m*m),int) for m,r in sizes
              for v in (100000.,10000.,1000.,None)}
        for row in (root/"ranks.txt").read_text().splitlines():
            m,flux,k,*r=row.split()
            maps[(int(m),None if flux=="None" else float(flux))][int(k)]=list(map(int,r))
        audit(root/"events.txt",maps)
    else:
        path=Path(sys.argv[1])
        maps=register(path)
        if len(sys.argv)==2:
            audit(path/"events",maps)
