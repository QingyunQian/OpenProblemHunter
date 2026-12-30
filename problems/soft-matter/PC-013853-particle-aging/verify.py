# SPDX-License-Identifier: Apache-2.0
"""PC-13853. Generate trajectories and audit paired particle/box statistics."""
import os
for key in ["MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS",
            "NUMEXPR_NUM_THREADS"]:
    os.environ[key]="1"
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import numpy as np

B=144
n=128
cycles=np.array([0,1,2,4,8,16,32])
if len(sys.argv)==1:
    tmp=TemporaryDirectory()
    wd=Path(tmp.name)
    src=Path(__file__).resolve().with_name("condition.cpp")
    subprocess.run(["g++","-O3","-ffp-contract=off","-std=c++17",str(src),
                    "-o",str(wd/"age")],check=True)
    path,series,longfile=wd/"startup.out",wd/"cycle.out",wd/"long.out"
    with path.open('wb') as f:
        subprocess.run([str(wd/"age"),str(B),".005","32","1600",str(series),str(longfile)],
                       stdout=f,check=True)
elif len(sys.argv) in (3,4):
    path,series=map(Path,sys.argv[1:3])
    longfile=Path(sys.argv[3]) if len(sys.argv)==4 else None
else:
    raise SystemExit("Use no arguments or supply STARTUP_FILE CYCLE_FILE [LONG_FILE]")

def fm(v):
    return " ".join(f"{x:.5f}" for x in v)
def rms(x):
    return np.sqrt(np.mean(x*x,axis=-1))
def ci(x):
    return np.quantile(x,[.025,.975])
def centered(x):
    return x-x.mean(-1,keepdims=True)
def exposure_residual(state,mask):
    # Preserve event counts in each box, time and octet of nearest |q| ranks.
    order=np.argsort(np.abs(state),axis=-1,kind="stable")
    sorted_m=np.take_along_axis(mask,order,axis=-1).reshape(*mask.shape[:-1],16,8)
    sorted_m=(sorted_m-sorted_m.mean(-1,keepdims=True)).reshape(mask.shape)
    out=np.empty_like(sorted_m)
    np.put_along_axis(out,order,sorted_m,axis=-1)
    assert np.allclose(out.sum(-1),0)
    return out

def energy(x):
    return (x*x).mean(-1)

a=np.loadtxt(path).reshape(B,7,n,106)
b=np.loadtxt(series).reshape(B,33,n,10)
for m,ts in [(a,cycles),(b,np.arange(33))]:
    assert np.all(m[...,1]==ts[None,:,None])
    assert np.all(m[...,2]==np.arange(n))
    assert np.all(m[...,0]==np.arange(B)[:,None,None])
    assert np.isfinite(m).all()
assert np.array_equal(a[...,3],b[...,3][:,cycles])
print("Independent boxes",B,"particles per box",n)
Q=centered(b[...,3])
W=centered(b[...,9])
q=Q[:,cycles]
M=energy(q)
motion=b[...,4]
bonds=b[...,5]
local=a[...,10:].reshape(B,7,n,2,48)
curves=local.mean(2)
resp=local.mean(3)
avg=curves.mean(2)
extended={}
if longfile:
    t=np.loadtxt(longfile).reshape(B,3,2,n,9)
    assert np.isfinite(t).all()
    assert np.all(t[...,0]==np.arange(B)[:,None,None,None])
    assert np.all(t[...,1]==np.array([1,2,32])[None,:,None,None])
    assert np.all(t[...,2]==np.array([1,-1])[None,None,:,None])
    assert np.all(t[...,3]==np.arange(n))
    for l,k in enumerate([1,2,6]):
        assert np.all(t[:,l,:,:,4]==a[:,k,None,:,3])
        assert np.array_equal(t[:,l,:,:,5],local[:,k,:,:,-1].transpose(0,2,1))
        extended[k]=t[:,l,:,:,6:].mean(1)
        print("flow blocks after cycle",cycles[k],fm(extended[k].mean((0,1))))
peak=avg.mean(0)[:,:38].argmax(-1)
rng=np.random.default_rng(225311)
R=4096
weights=np.zeros((R,B))
for k in range(4):
    weights[:,k::4]=rng.multinomial(B//4,np.full(B//4,4/B),size=R)/B
def stats(v):
    return fm([v.mean(),*ci(weights@v)])
def boot(x):
    return (weights@x.reshape(B,-1)).reshape((-1,)+x.shape[1:])
print("Bootstrap brackets are percentile 95% intervals with entire boxes resampled.")
print("Preshear flow",stats(a[:,0,0,9]))
print("cycle: strain amplitude, stress width, skew, mean |residual|, mean |further strain drift|, width after doubled hold, peak strain, peak, short reference, peak minus short reference")
for k,c in enumerate(cycles):
    s=np.sqrt(M[:,k].mean())
    g=avg[:,k].mean(0)
    pk=g[peak[k]]
    print(c,fm([a[:,k,0,6].mean(),s,np.mean((q[:,k]/s)**3),abs(a[:,k,:,3].mean(1)).mean(),
                abs(b[:,c,0,6]).mean(),np.sqrt(energy(W[:,c]).mean()),
                .0064*(1+peak[k]),pk,g[40:].mean(),pk-g[40:].mean()]))
print("cycle: observed RMS direction gap / peak, null 95%, centered-bootstrap p, relative peak difference [95% limits], mean signed direction gap / peak [95% limits]")
peakboot=[]
overboot=[]
for k,c in enumerate(cycles):
    y=curves[:,k].mean(0)
    f=boot(curves[:,k])
    assert y.min()>0
    d=y[0]-y[1]
    fluct=f[:,0]-f[:,1]-d
    h=y.mean(0)[:38].max()
    pr=(1+(rms(fluct)>=rms(d)).sum())/(1+R)
    pp=f[:,:,:38].max(-1)
    hboot=f.mean(1)[:,:38].max(-1)
    peakboot.append(hboot)
    overboot.append(hboot-f.mean(1)[:,40:].mean(-1))
    print(c,fm([rms(d)/h,np.quantile(rms(fluct)/h,.95),pr,
                (y[0,:38].max()-y[1,:38].max())/h,*ci((pp[:,0]-pp[:,1])/hboot),
                d.mean()/h,*ci((f[:,0]-f[:,1]).mean(-1)/hboot)]))
print("cycle: mean further strain [95%], signed skew [95%], RMS gap bound, RMS gaps by training phase (relative to peak)")
for k,c in enumerate(cycles):
    u=q[:,k]
    sm=(u**3).mean(-1)
    skew=(weights@sm)/(weights@M[:,k])**1.5
    d=curves[:,k,0]-curves[:,k,1]
    f=boot(d)-d.mean(0)
    h=avg[:,k].mean(0)[:38].max()
    print(c,stats(b[:,c,0,6]),fm([sm.mean()/M[:,k].mean()**1.5,*ci(skew),
                (rms(d.mean(0))+np.quantile(rms(f),.95))/h,
                *(rms(d[p::2].mean(0))/h for p in (0,1))]))
print("across training: cycle, changed fraction, RMS nonaffine motion, mobile+changed fraction, variance change, drift, diffusion, mobile variance contribution, gross loss, gross gain")
d2=Q[:,1:]**2-Q[:,:-1]**2
delta=Q[:,1:]-Q[:,:-1]
drift=2*Q[:,:-1]*delta
assert np.allclose(d2,drift+delta**2)
moving=(motion[:,1:]>=.06)&(bonds[:,1:]>0)
for k in range(1,32):
    z=d2[:,k]*1e6
    print(k+1,fm([(bonds[:,k+1]>0).mean(),np.sqrt(np.mean(motion[:,k+1]**2)),
                  moving[:,k].mean(),z.mean(),drift[:,k].mean()*1e6,
                  (delta[:,k]**2).mean()*1e6,(z*moving[:,k]).mean(),
                  np.minimum(z,0).mean(),np.maximum(z,0).mean()]))
for i,j in [(1,6),(2,6),(3,6),(5,6)]:
    u,v=cycles[i],cycles[j]
    print("interval",u,v)
    dM=(M[:,j]-M[:,i])*1e6
    dp=(avg[:,j,peak[j]]-avg[:,i,peak[i]])*1e3
    late=(avg[:,j,40:]-avg[:,i,40:]).mean(-1)*1e3
    print("variance x 1e6, doubled-hold variance x 1e6",stats(dM),stats(1e6*(energy(W[:,v])-energy(W[:,u]))))
    print("peak x 1e3, peak minus short reference x 1e3",
          fm([dp.mean(),*ci((peakboot[j]-peakboot[i])*1e3),
              (dp-late).mean(),*ci((overboot[j]-overboot[i])*1e3)]))
    z=d2[:,u:v]*1e6
    assert np.allclose(z.sum(1).mean(1),dM)
    act=moving[:,u:v]
    print("stepwise activity: loss, gain, net [95%]")
    for name,mask in [("mobile",act),("other",~act)]:
        val=z*mask
        print(name, fm([np.minimum(val,0).sum(1).mean(),np.maximum(val,0).sum(1).mean()]),stats(val.sum(1).mean(1)))
    T=.0105
    old=Q[:,u:v]
    new=Q[:,u+1:v+1]
    start=abs(old)>=T
    end=abs(new)>=T
    print("tail at fixed .0105; number leaving, entering per particle; gross excess loss, gain, net [95%]")
    e=(np.maximum(new**2-T*T,0)-np.maximum(old**2-T*T,0))*1e6
    for name,mask in [("all",np.ones_like(act)),("mobile",act),("other",~act)]:
        print(name, fm([(start&~end&mask).sum(1).mean(),(~start&end&mask).sum(1).mean(),
                         np.minimum(e*mask,0).sum(1).mean(),np.maximum(e*mask,0).sum(1).mean()]),
              stats((e*mask).sum(1).mean(1)))
    print("particle-step: share, mean signed change in |q| x 1e3, RMS stress increment x 1e3, variance contribution x 1e6 [95%]")
    change=bonds[:,u+1:v+1]>0
    for label,mask in [("mobile",act),("smaller-contact",change&~act),
                       ("retained",~change)]:
        if not mask.any():
            print(label,"no observations")
            continue
        print(label,fm([mask.mean(),(abs(new)-abs(old))[mask].mean()*1e3,
              np.sqrt(np.mean((new-old)[mask]**2))*1e3]),stats((z*mask).sum(1).mean(1)))
    adj=exposure_residual(old,act)
    print("excess over step and |q|-matched random assignment: variance, tail excess")
    print(stats((z*adj).sum(1).mean(1)),stats((e*adj).sum(1).mean(1)))
    p0=resp[:,i,:,peak[i]]-resp[:,i,:,40:].mean(-1)
    p1=resp[:,j,:,peak[j]]-resp[:,j,:,40:].mean(-1)
    ds=(p1-p0)*1e3
    assert np.allclose(ds.mean(1),dp-late)
    print("ever mobile: threshold, share, net variance, short contrast contribution, complementary contribution")
    for h in [.04,.06,.08]:
        events=(motion[:,u+1:v+1]>=h)&(bonds[:,u+1:v+1]>0)
        group=events.any(1)
        print(h, fm([group.mean(),(z.sum(1)*group).mean(),(ds*group).mean(),(ds*~group).mean()]))
    print("short-window peak contrast contributions, reselecting peak in bootstrap, by number of mobile steps")
    for label,group in [("zero",act.sum(1)==0),("one",act.sum(1)==1),
                        ("several",act.sum(1)>1),("any",act.any(1))]:
        vals=[]
        for k in [i,j]:
            loc=boot((resp[:,k]*group[...,None]).mean(1))
            ks=boot(avg[:,k])[:,:38].argmax(-1)
            vals.append(loc[np.arange(R),ks]-loc[:,40:].mean(1))
        print(label,fm([group.mean(),(ds*group).mean(),*ci(1e3*(vals[1]-vals[0]))]))
    if i in extended and j in extended:
        print("extended reference: change of each flow block [95%], x 1e3")
        full=(extended[j]-extended[i])*1e3
        for s in range(3):
            print(s,stats(full[:,:,s].mean(1)))
        direct=(resp[:,j,:,peak[j]]-resp[:,i,:,peak[i]])*1e3
        dH=direct-full.mean(-1)
        print("extended excess x 1e3, beginning and end, then change [95%]")
        print(fm([(avg[:,k,peak[k]].mean()-extended[k].mean())*1e3 for k in [i,j]]))
        hboot=(peakboot[j]-peakboot[i])*1e3-weights@full.mean((1,2))
        if i==1 and j==6:
            overall=hboot
        print(fm([dH.mean(),*ci(hboot)]))
        print("fixed strain 0.192 and 0.1856: changes of excess above extended flow [95%]")
        for s in [29,28]:
            print(s,stats(((resp[:,j,:,s]-resp[:,i,:,s])*1e3-full.mean(-1)).mean(1)))
        print("ever mobile: threshold, variance contribution, peak contribution, excess contribution, complement")
        for h in [.04,.06,.08]:
            mask=((motion[:,u+1:v+1]>=h)&change).any(1)
            print(h,fm([(z.sum(1)*mask).mean(),(direct*mask).mean(),(dH*mask).mean(),(dH*~mask).mean()]))
        print("step count: share, variance [95%], peak [95%], excess [95%]")
        for label,group in [("zero",act.sum(1)==0),("one",act.sum(1)==1),
                            ("several",act.sum(1)>1),("any",act.any(1)),
                            ("matched-excess",exposure_residual(old[:,0],act.any(1)))]:
            vals=[]
            for k in [i,j]:
                loc=boot((resp[:,k]*group[...,None]).mean(1))
                ks=boot(avg[:,k])[:,:38].argmax(-1)
                vals.append(loc[np.arange(R),ks])
            contrib=1e3*(vals[1]-vals[0])
            ex=contrib-weights@(full.mean(-1)*group).mean(1)
            print(label,fm([group.mean()]),stats((z.sum(1)*group).mean(1)),
                  fm([(direct*group).mean(),*ci(contrib),(dH*group).mean(),*ci(ex)]))
if longfile:
    assert ci(weights@(M[:,6]-M[:,1]))[1]<0
    assert ci(peakboot[6]-peakboot[1])[0]>0
    assert ci(overall)[0]>0
print("Checks passed")

print('cycle phase-oriented mean difference over peak and box interval')
for i,k in enumerate(cycles):
    par=np.where(np.arange(B)%2==0,1,-1)
    y=curves[:,i]
    h=y.mean((0,1))[:38].max()
    g=(y[:,0]-y[:,1]).mean(1)
    x=g*par
    print(k,fm([x.mean()/h,*ci((weights@x)/h),g[::2].mean()/h,g[1::2].mean()/h]))
