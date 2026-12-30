"""Hourly OMNI2 magnetic trace PSD, 1998-2025. Inputs cached in omni/."""
from pathlib import Path
import os
from calendar import isleap
from hashlib import sha256
from urllib.request import urlopen
from functools import lru_cache
import numpy as np
from scipy.stats import t
from scipy.signal.windows import dpss

readonly=bool(os.environ.get('OMNI_DATA_DIR'))
cache=Path(os.environ['OMNI_DATA_DIR']) if readonly else Path('omni')
if not readonly:
    cache.mkdir(exist_ok=True)
base='https://spdf.gsfc.nasa.gov/pub/data/omni/low_res_omni/'
f0=1/(27.2753*86400)
raw=sha256()
years=[]
for y in range(1998,2026):
    name='omni2_%d.dat'%y
    if not (cache/name).is_file():
        if readonly:
            raise FileNotFoundError(cache/name)
        data=urlopen(base+name,timeout=420).read()
        assert len(data.splitlines())==24*(365+isleap(y))
        (cache/name).write_bytes(data)
    data=(cache/name).read_bytes()
    raw.update(data)
    rows=data.splitlines()
    assert len(rows)==24*(365+isleap(y))
    for i,s in enumerate(rows):
        assert (int(s[:4]),int(s[4:8]),int(s[8:11]))==(y,i//24+1,i%24)
    years.append(np.array([[float(s[j:j+6]) for j in (54,60,66)] for s in rows]))
z=np.vstack(years)
bad=(abs(z)>990).any(axis=1)
print('Raw annual files in chronological order, combined SHA-256',raw.hexdigest())
if raw.hexdigest()!='dff9c3b2fb6e2796c4c11c18d612cd4e6e46e1d69f76076059505d93b63f16e9':
    raise ValueError("OMNI2 revision differs from the analyzed snapshot")
print('N, missing, longest gap (h), f0 (Hz)',len(z),bad.sum(),np.diff(np.r_[-1,np.where(~bad)[0],len(z)]).max()-1,'%.8g'%f0)
print('GSE leading vector',z[0])

@lru_cache(None)
def windows(n,NW):
    return dpss(n,NW,Kmax=int(2*NW)-1)
def psd(yearstep,fill=True):
    for i in range(0,len(years),yearstep):
        b=np.vstack(years[i:i+yearstep])
        ok=(abs(b)<990).all(axis=1)
        b-=b[ok].mean(axis=0)
        if fill:
            for j in range(3):
                b[~ok,j]=np.interp(np.flatnonzero(~ok),np.flatnonzero(ok),b[ok,j])
        else:
            b[~ok]=0.
        tap=windows(len(b),2.5 if yearstep==2 else 3.5)
        den=np.ones(len(tap)) if fill else (tap[:,ok]**2).sum(axis=1)
        f=np.fft.rfftfreq(len(b),3600.)
        Y=np.fft.rfft(tap[:,:,None]*b[None,:,:],axis=1)
        P=7200*((abs(Y)**2).sum(axis=2)/den[:,None]).mean(axis=0)
        keep=(f>0)&(f<61*f0)
        yield f[keep]/f0,P[keep]*f[keep]

def stat(a):
    n=len(a)
    m=a.mean()
    d=t.ppf(.975,n-1)*a.std(ddof=1)/np.sqrt(n)
    return '%.3f [%.3f,%.3f]'%(m,m-d,m+d)

def analyze(blocks,w,detail=False):
    # Adjacent central windows reject a collar of width w around every harmonic.
    out=[]
    for x,y in blocks:
        ranges=[(.22,.60)]+[(i+w,i+1-w) for i in range(1,10)]
        ranges+=[(10,20),(.7,1.3),(1,10),(1.9,2.1)]
        def fp(a,b):
            return y[(x>=a)&(x<b)].mean()
        v=np.array([fp(a,b) for a,b in ranges])
        out.append(v)
    A=np.array(out)
    ref=A[:,10]
    logratio=lambda vals:np.log(vals/ref)
    # Each central window has one vote.
    high=A[:,1:10].mean(axis=1)
    print('w=%.2f, log ratios sub, gap 1, gaps 1-9, unmasked 1-10:'%w,
          *(stat(logratio(c)) for c in [A[:,0],A[:,1],high,A[:,12]]))
    if detail:
        print('Band, mean fP in nT^2, paired log-ratio interval')
        for k,(a,b) in enumerate(ranges):
            print('%.2f-%.2f %.4f'%(a,b,A[:,k].mean()),stat(logratio(A[:,k])))
        print('Gap 1 over 10-20, first/second half geometric ratios',
              *(round(np.exp(q.mean()),4) for q in np.split(logratio(A[:,1]),2)))
        print('Blocks below reference, sub and gap 1',*(int((c<ref).sum()) for c in [A[:,0],A[:,1]]))
        print('Ratio of pooled sub and gap 1 to reference',*(round(c.mean()/ref.mean(),4) for c in [A[:,0],A[:,1]]))
        print('log gap 1/sub, gap 1/fundamental',stat(np.log(A[:,1]/A[:,0])),stat(np.log(A[:,1]/A[:,11])))
    return A

for yrs,fill in [(2,True),(4,True),(2,False)]:
    b=list(psd(yrs,fill))
    print('Block years %d, interpolation %s, blocks %d'%(yrs,fill,len(b)))
    for w in ([.20,.30,.40] if fill else [.30]):
        A=analyze(b,w,yrs==2 and fill and w==.30)
        assert np.isfinite(A).all()

# Independent check using only the centers of gaps in the high reference band.
b=list(psd(2,True))
paired=[]
for x,y in b:
    def avg(a,b):
        return y[(x>=a)&(x<b)].mean()
    ref=np.mean([avg(i+.30,i+.70) for i in range(10,20)])
    paired.append([avg(.22,.60),avg(1.30,1.70),avg(5.30,5.70),ref,
                   avg(10,15),avg(15,20)])
B=np.array(paired)
print('Pooled center-only high reference %.4f'%B[:,3].mean())
for i in range(3):
    print('Ratio to this reference %.4f, paired log'% (B[:,i].mean()/B[:,3].mean()),
          stat(np.log(B[:,i]/B[:,3])))
print('High reference halves, log contrast',stat(np.log(B[:,4]/B[:,5])))

# Exact spectral-window check on a complete periodic discrete 1/f process.
# The zero Fourier component is removed as in the data.
for m in (24*730,24*731):
    tap=windows(m,2.5)
    kernel=(abs(np.fft.fft(tap,axis=1))**2).mean(axis=0)/m
    x=np.abs(np.fft.fftfreq(m,3600.))/f0
    spec=1/np.where(x>0,x,np.inf)
    fp=x*np.fft.ifft(np.fft.fft(spec)*np.fft.fft(kernel)).real
    vals=[fp[(x>=a)&(x<c)].mean() for a,c in [(.22,.60),(1.30,1.70),(10,20)]]
    print('1/f spectral-window response for %d hours'%m,*('%.5f'%v for v in vals))
# Reference choice: same nine low windows for all three alternative baselines.
def avgblock(l,h):
    return np.array([y[(x>=l)&(x<h)].mean() for x,y in b])
gaps=np.array([avgblock(j+.3,j+.7) for j in range(1,10)])
for l in [10,20,30]:
    ref=avgblock(l,2*l)
    r=gaps.mean(1)/ref.mean()
    j=9
    while j and r[j-1]>=.8:j-=1
    assert 0<j<9
    print('band',l,2*l,'power',ref.mean(),'low to high ratios',r)
    print('lowest contiguous pass and next lower failure in microHz',
          (j+1.5)*f0*1e6,(j+.5)*f0*1e6)
    print('sub/ref',avgblock(.22,.60).mean()/ref.mean(),'first/ref',r[0],
          'first deficit blocks',sum(gaps[0]<ref),'sub deficit blocks',sum(avgblock(.22,.60)<ref))
    print('paired gap 1',stat(np.log(gaps[0]/ref)))
