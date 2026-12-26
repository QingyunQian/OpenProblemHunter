# SPDX-License-Identifier: Apache-2.0

import numpy as np,subprocess,tempfile
from pathlib import Path
from scipy.spatial.distance import pdist
from scipy.spatial import cKDTree
from scipy.sparse.csgraph import connected_components
from scipy.sparse import coo_matrix

def lengths(z,h):
    n=len(z)
    corr=np.fft.ifft2(abs(np.fft.fft2(z))**2).real
    x=np.fft.fftfreq(n)*n
    r=np.rint(np.hypot(x,x[:,None])).astype(int).ravel()
    y=np.bincount(r,weights=corr.ravel())/np.bincount(r)/corr[0,0]
    i=np.where(y[:n//2]<.5)[0]
    if len(i)==0:return np.nan
    j=i[0]
    return h*(j-1+(y[j-1]-.5)/(y[j-1]-y[j]))

def charge(z,h,rad=3.):
    xx,yy=[np.angle(z.conj()*np.roll(z,-1,axis=i)) for i in (1,0)]
    w=np.rint((xx+np.roll(yy,-1,axis=1)-np.roll(xx,-1,axis=0)-yy)/(2*np.pi)).astype(int)
    assert w.sum()==0
    pos=np.argwhere(w)
    out=np.zeros(10)
    for sign in (-1,1):
        p=np.argwhere(w*sign>0)
        if not len(p):continue
        pairs=cKDTree(p,boxsize=len(z)).query_pairs(rad/h,output_type="ndarray")
        g=coo_matrix((np.ones(len(pairs)),(pairs[:,0],pairs[:,1])),shape=(len(p),len(p)))
        size=np.bincount(connected_components(g,directed=False)[1])
        for m in size:out[(sign>0)*5+min(m,5)-1]+=1
    return out*1.e4/(h*len(z))**2
def measure(y,h):
    p,t=y.astype('complex128')
    assert np.isfinite(abs(p).max()) and abs(p).max()<2.
    return np.r_[[lengths(a,h) for a in (p,p*p,t)],charge(p*p,h),charge(t,h),charge(p*p,h,2.)]
def trial(n,s,g,e,l,d=.05,h=1,final=480):
    args=list(map(str,[n,s,g,e,l,d,h,final]))
    z=np.frombuffer(subprocess.check_output(['./sim']+args),dtype=np.complex64)
    return np.array([measure(y,h) for y in z.reshape((-1,2,n,n))])

subprocess.run(["g++","-std=c++17","-O3","-ffp-contract=off","run.cpp","-o","sim"],check=True)
models=[(0.,0.,1.35),(.08,0.,1.35),(.08,.02,1.35),(.08,0.,0.)]
with Path("samples.csv").open("w") as out:
    for L,dx,dt,ns in [(96,1,.05,5),(144,1,.05,5),(192,1,.05,5),
                       (96,1,.025,3),(96,.5,.0125,3)]:
        for mid,(g,e,v) in enumerate(models):
            if (dt<.05 and mid not in (1,2)) or (mid==3 and L==96): continue
            for k in range(ns):
                seed=3917+831*k
                data=trial(round(L/dx),seed,g,e,v,dt,dx,640)
                for t,row in zip([40,80,160,240,320,400,480,640],data):
                    print(L,dx,dt,mid,seed,t,*[f"{x:.6f}" for x in row],sep=",",file=out)
                out.flush()
                print(L,dx,dt,mid,k,round(data[-1,1],3),flush=True)
