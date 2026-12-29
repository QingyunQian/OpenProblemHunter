"""Matched exhaust injections into the one-minute NASA OMNI velocity record."""
import os
from pathlib import Path
from urllib.request import urlopen
from hashlib import sha256
import numpy as np
from scipy.constants import mu_0, proton_mass

root='https://spdf.gsfc.nasa.gov/pub/data/omni/high_res_omni/monthly_1min/'
cache=os.getenv('JET_DATA_DIR')
digest=sha256()
# SPDF hroformat.txt fixed widths through the proton density field.
width=[4,4,3,3,3,3,4,4,4,7,7,6,7]+[8]*12+[7]
edges=np.r_[0,np.cumsum(width)]
records=[]
for year in [2020,2024]:
    name='omni_min%d05.asc'%year
    raw=(Path(cache)/name).read_bytes() if cache else urlopen(root+name,timeout=1200).read()
    digest.update(raw)
    rows=raw.splitlines()
    assert len(rows)==31*1440
    start=122
    assert all((int(t[:4]),int(t[4:8]),int(t[8:11]),int(t[11:14]))==
               (year,start+i//1440,(i//60)%24,i%60) for i,t in enumerate(rows))
    records.append(np.array([[float(t[edges[j]:edges[j+1]]) for j in (14,15,16,22,23,24,25)] for t in rows]))
print('Combined SHA256',digest.hexdigest())
assert digest.hexdigest()=='2ae73c852fcdb86ab213ab6bdde06b963702de4e35c6bae295d37742dd905589'
r=np.vstack(records).reshape(-1,60,7)
day=np.arange(len(r))//24
ok=((abs(r[:,:,:3])<9990).all(axis=2)&(abs(r[:,:,3:6])<99990).all(axis=2)
       &((r[:,:,6]>.0)&(r[:,:,6]<990)))
r[~ok]=np.nan
# Same design population in all cells. Each possible center must have
# >= 2/3 samples and each flank >=8. Shortest windows straddle minute 30.
valid=(ok.sum(axis=1)>=40)
for D in (2,5,15,30):
    for phase in (-.375,-.125,.125,.375):
        a=int(np.floor(30+phase-D/2))
        b=int(np.ceil(30+phase+D/2))
        valid&=(ok[:,a:b].sum(axis=1)*3>=2*(b-a))
        valid&=(ok[:,a-12:a].sum(axis=1)>=8)&(ok[:,b:b+12].sum(axis=1)>=8)
full=ok[valid].all(axis=1)
r=r[valid];day=day[valid]
print('Total usable hours %d of %d, by month'%(len(day),len(valid)),(day<31).sum(),(day>=31).sum())
print('Completely sampled hours',full.sum(),'usable days',len(np.unique(day)))
B=np.nanmean(r[:,:,:3],axis=1)
Bmag=np.linalg.norm(B,axis=1)
g=B/Bmag[:,None]
assert np.all(Bmag>.0)
l=np.cross(g,[0,0,1])
l/=np.linalg.norm(l,axis=1)[:,None]
va=Bmag*1.e-12/np.sqrt(mu_0*proton_mass*np.nanmean(r[:,:,6],axis=1)*1.e6)
V=(r[:,:,3:6]*l[:,None,:]).sum(axis=2)
print('Ambient VA 10,50,90 pct km/s',np.round(np.percentile(va,[10,50,90]),3))
theta=np.array([5.,10.,20.,40.,80.,120.])
speed=np.array([25.,50.,100.])
amp=.71*np.sin(np.deg2rad(theta[:,None]/2))*speed
print('Columns VA=25,50,100, rows shear=5,10,20,40,80,120')
rng=np.random.default_rng(11282)
# Shared day multiplicities for uncertainty estimates, sampled within each month.
draw=np.column_stack([rng.integers(0,31,(1000,31)),rng.integers(31,62,(1000,31))])
mult=np.array([np.bincount(s,minlength=62) for s in draw])
den=mult@np.bincount(day,minlength=62)
def report(label,m):
    daily=np.bincount(day,m,minlength=62)
    b=mult@daily/den
    print('%s %.4f [%.4f,%.4f] months %.4f %.4f'%(label,m.mean(),
           *np.percentile(b,[2.5,97.5]),m[day<31].mean(),m[day>=31].mean()))
def template(duration,phase):
    # Continuous pulse has linear rise and fall of width D/4, flat top D/2.
    # Cumulative area sampled at minute edges gives exact one-minute averages.
    t=np.arange(61)-30+duration/2-phase
    ramp=lambda x:np.maximum(x,0.)**2
    Y=2/duration*(ramp(t)-ramp(t-duration/4)-ramp(t-3*duration/4)+ramp(t-duration))
    p=np.diff(Y)
    assert abs(p.sum()-.75*duration)<1.e-9
    return p

allmiss=[]
for D in (2,5,15,30):
    phasem=[];weak=[];blank=[];strong=[];ambient=[];secondary=[]
    for phase in (-.375,-.125,.125,.375):
        q=template(D,phase)
        j=np.flatnonzero(q>1.e-10)
        L=V[:,j.min()-12:j.min()]
        R=V[:,j.max()+1:j.max()+13]
        C=np.nanmean(V[:,j],axis=1)
        nl,nr=np.nanmean(L,axis=1),np.nanmean(R,axis=1)
        sc=np.sqrt((np.nanvar(L,axis=1,ddof=1)+np.nanvar(R,axis=1,ddof=1))/2)
        # Compute candidate jet contrast from each sign in the same observed hour.
        gain=np.nanmean(np.where(np.isfinite(V[:,j]),q[j],np.nan),axis=1)
        def miss(A,fac=3.):
            pulse=np.broadcast_to(A,(len(C),len(theta),len(speed)))
            terms=[]
            for sign in [-1,1]:
                lo=sign*(C-nl)
                hi=sign*(C-nr)
                terms.append((np.minimum(lo,hi)-fac*sc)[:,None,None]+gain[:,None,None]*pulse<=0)
            return np.mean(terms,axis=0)
        m=miss(amp)
        # Independent explicit minute-by-minute injection, one grid cell, both lobes.
        for sign in (-1,1):
            trial=V+sign*amp[2,1]*q
            mid=np.nanmean(trial[:,j],axis=1)
            hit=(sign*(mid-nl)>3*sc)&(sign*(mid-nr)>3*sc)
            assert np.array_equal(hit,np.minimum(sign*(C-nl),sign*(C-nr))+amp[2,1]*gain>3*sc)
        phasem.append(m)
        ambient.append(miss(.71*np.sin(np.deg2rad(theta[None,:,None]/2))*va[:,None,None]).mean(axis=(1,2)))
        blank.append((np.maximum(np.minimum(C-nl,C-nr),np.minimum(nl-C,nr-C))>3*sc).astype(float))
        strong.append(miss(amp/.71).mean(axis=(1,2)))
        secondary.append(miss(amp,2.).mean(axis=(1,2)))
        weak.append(sc)
    M=np.mean(phasem,axis=0)
    allmiss.append(M)
    m=M.mean(axis=(1,2))
    s=np.mean(weak,axis=0)
    q1,q2=np.percentile(s,[25,75])
    print('D=%d min; projected scatter quartiles %.3f %.3f; quiet/noisy miss %.4f %.4f'%
          (D,q1,q2,m[s<=q1].mean(),m[s>=q2].mean()))
    print(np.array2string(M.mean(axis=0),precision=3,floatmode='fixed'))
    report('balanced miss',m)
    report('ambient-speed miss',np.mean(ambient,axis=0))
    print('blank two-sided trigger %.4f; ideal amplitude miss %.4f; 2-sigma miss %.4f'%
          (np.mean(blank),np.mean(strong),np.mean(secondary)))
    assert np.all(np.diff(M.mean(axis=0),axis=0)<=1.e-12)
    assert np.all(np.diff(M.mean(axis=0),axis=1)<=1.e-12)
allmiss=np.array(allmiss)
report('all durations, angles and speeds',allmiss.mean(axis=(0,2,3)))
print('complete-hour sensitivity',round(allmiss[:,full].mean(),4))
print('By angle:',np.round(allmiss.mean(axis=(0,1,3)),4))
print('By speed:',np.round(allmiss.mean(axis=(0,1,2)),4))
