"""False coincidences. Run with --raw to re-fetch the data and rebuild panel.csv."""
import csv,sys,subprocess
from datetime import date
from pathlib import Path
import numpy as np
from scipy.stats import t as student
if '--raw' in sys.argv:
    subprocess.run([sys.executable,'prepare.py'],check=True)
rows=list(csv.DictReader(Path('panel.csv').open(encoding="utf8")))
dates=[date.fromisoformat(r['date']) for r in rows]
assert dates==sorted(set(dates))
years=np.array([d.year for d in dates])
day=np.array([date(2000,d.month,d.day).timetuple().tm_yday for d in dates])
def col(s):return np.array([float(r[s]) for r in rows])
raw=np.stack([col("olr"),col("tmax"),-col("dew")],axis=1)
# Time-of-year anomalies use only calibration controls, circular 31-day windows.
def calibrate(keep):
    train=keep&np.array([d<date(1994,12,24) for d in dates])
    valid=keep&(years>=1995)
    z=np.zeros_like(raw)
    for d in np.unique(day):
        use=train&(abs((day-d+183)%366-183)<=15)
        z[day==d]=(raw[day==d]-raw[use].mean(0))/raw[use].std(0,ddof=1)
    z+=np.random.default_rng(10548).uniform(-1e-10,1e-10,z.shape)
    k=round(.05*sum(train))
    cut=np.sort(z[train],axis=0)
    threshold=(cut[-k]+cut[-k-1])/2
    assert all((z[train]>threshold).sum(0)==k)
    print('train, test, calibration alarms per channel',sum(train),sum(valid),k,'threshold',threshold)
    return valid,z,threshold

# Product-law projection within strata, equivalent to random reassignment of
# one channel inside each stratum at fixed counts.
month=np.array([d.month for d in dates])
kp=(col("kpmax")>=4).astype(int)
high=(col("slp")>=1013.25).astype(int)
wind=(col("wind")>=6).astype(int)
cloudy=((col('precip')>0)|(col('visibility')<8)).astype(int)
coarse=8*month+4*kp+2*high+wind
primary=2*coarse+cloudy
epoch=400*((years-1995)//5)+primary
pairs=np.array([[0,1],[0,2],[1,2]])
def stats(mask,F,strata):
    f=F[mask].astype(float)
    i,j=pairs.T
    actual=(f[:,i]*f[:,j]).mean(0)
    chance=f.mean(0)[i]*f.mean(0)[j]
    _,idx,n=np.unique(strata[mask],return_inverse=True,return_counts=True)
    p=np.stack([np.bincount(idx,weights=v)/n for v in f.T],axis=1)
    conditional=(n@(p[:,i]*p[:,j]))/len(f)
    assert np.all((actual>0)&(conditional>0))
    return np.array([actual,chance,actual-chance,conditional,actual-conditional,
                     np.log(actual/chance),np.log(actual/conditional)]).T
def run(mask,F,uncertainty=False):
    print('alarms',F[mask].sum(0),'coincident flags',(F[mask].astype(int).T@F[mask])[tuple(pairs.T)])
    results=stats(mask,F,primary)
    if uncertainty:
        leave=np.array([stats(mask&(years!=j),F,primary) for j in range(1995,2020)])
        se=np.sqrt((len(leave)-1)*leave.var(axis=0))
        h=student.ppf(.975,24)*se
    for k,a in enumerate(results):
        print(k,'rates',np.round(a[:5],7),'multipliers',np.round(np.exp(a[5:]),5))
        if uncertainty:
            print('half-widths',np.round(h[k,:5],7),'ratios low high',
                  np.round(np.exp(a[5:]-h[k,5:]),5),np.round(np.exp(a[5:]+h[k,5:]),5))
    if uncertainty:
        long=np.array([stats(mask&((years-1995)//5!=j),F,primary) for j in range(5)])
        h5=student.ppf(.975,4)*np.sqrt(4*long.var(axis=0))
        print('five-year jackknife widths (raw and adjusted gap)',np.round(h5[:,[2,4]],7))
        for st in [month,coarse,primary,epoch]:
            w=np.unique(st[mask],return_counts=True)[1]
            print(len(w),'strata, singletons',sum(w==1),'excess',np.round(stats(mask,F,st)[:,4],7))

import h5py
from datetime import timedelta,datetime
import hashlib
path=Path(sys.argv[1])
with path.open('rb') as f:print('sha256',hashlib.file_digest(f,'sha256').hexdigest())
with h5py.File(path,'r') as file:
    var=file['olr']
    ts=file['time']
    print(ts.attrs['units'],var.attrs.get('scale_factor'),var.attrs.get('add_offset'))
    units=str(ts.attrs['units'].decode()).split()
    t0=date.fromisoformat(units[2][:10])
    assert units[0]=='hours'
    lookup={t0+timedelta(hours=float(t)):j for j,t in enumerate(ts[:])}
    idx=[lookup[d] for d in dates]
    orig=raw[:,0].copy()
    for lat,lon in [(35,117.5),(35,120),(32.5,117.5),(32.5,120)]:
        print('site',lat,lon)
        iy,=np.where(file['lat'][:]==lat)[0]
        ix,=np.where(file['lon'][:]==360-lon)[0]
        b=var[:,iy,ix][idx]
        assert np.all(abs(b)<40000)
        raw[:,0]=b*var.attrs.get('scale_factor',1.)+var.attrs.get('add_offset',0.)
        if lat==35 and lon==117.5:assert np.allclose(orig,raw[:,0],atol=1e-4)
        assert raw[:,0].min()>0
        mask,z,cut=calibrate(np.ones(len(rows),bool))
        s=np.sort(z[mask],axis=0)
        k=round(.05*sum(mask))
        for which,F in [('fixed',z>cut),('equal',z>(s[-k]+s[-k-1])/2)]:
            a=stats(mask,F,primary)[:2]
            print(which,'joint RT RD, product ratios, adjusted ratios',np.rint(a[:,0]*mask.sum()).astype(int),np.round(np.exp(a[:,5]),5),np.round(np.exp(a[:,6]),5))
