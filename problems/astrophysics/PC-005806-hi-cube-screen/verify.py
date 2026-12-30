"""Mock optically thin dwarf cubes. No external data and no precomputed fits."""
import itertools, struct, zlib
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter, gaussian_filter1d

v=np.arange(-84.,85.,4.)
X,Y=np.meshgrid(np.arange(-20,21)*.1,np.arange(-20,21)*.1)
radii=np.array([.50,.80,1.10,1.40])
grid=list(itertools.product([35,50,65],[0,45,90,135],[.15,.35],[15,40]))
def disk(inc):
    sn=np.sin(np.deg2rad(inc))
    y=Y/np.cos(np.deg2rad(inc))
    return sn,np.hypot(X,y),np.arctan2(y,X)

def mock(idx,case,aligned=False):
    # Identities 0..11 calibrate, 12..23 are new disks.
    inc,az,beam,snr=grid[case]
    sn,r,th=disk(inc)
    rng=np.random.default_rng(580600+idx)
    V0=rng.uniform(37,55)
    core=rng.uniform(.48,.96)
    length=rng.uniform(.93,1.30)
    phase=rng.uniform(0,2*np.pi)
    amp=rng.uniform(.84,1.16)
    def vc(r):
        return V0*r/np.sqrt(core**2+r**2)
    base=np.sqrt(np.maximum(0.,vc(r)**2-6**2*r**2/length**2))
    angle=th-(0 if aligned else phase)-np.deg2rad(az)
    mode=idx%6
    profile=np.exp(-r**2/(2*length**2))
    m=[.03,.22,.07,.30,.08,.05][mode]
    profile*=1+m*np.cos(angle)*np.minimum(r,1.)
    u=np.multiply(base,[1.,1.,.80,.90,.68,1.][mode])
    w=np.zeros_like(r)
    if mode==1:
        w=.12*base*np.sin(angle)
    if mode in (2,3,5):
        b=[0,0,.23,.30,0,.42][mode]*amp
        u+=b*base*np.cos(2*angle)
        w=b*base*(.25 if mode==5 else .55)*np.sin(2*angle)
    if mode in (2,4):
        w+=.24*amp*base
    if mode==3:
        w+=.33*amp*base*np.cos(angle)
    los=sn*(u*np.cos(th)+w*np.sin(th))
    signal=profile[:,:,None]*np.exp(-.5*((v-los[:,:,None])/6.)**2)
    if mode in (2,4):
        # A projected second component with a distinct velocity.
        signal+=.26*profile[:,:,None]*np.exp(-.5*((v+.4*los[:,:,None])/8.)**2)
    cube=gaussian_filter(signal,(beam/.235482,beam/.235482,0.),mode="constant")
    noise=np.random.default_rng(58060000+idx*100+case)
    cube+=noise.normal(size=cube.shape)*cube.max()/snr
    return cube,vc(radii)

def observe(cube,inc):
    sn,r,th=disk(inc)
    ct=np.cos(th)
    # Integrated emission, smoothed spectral peak and excess width score.
    col=cube.sum(axis=2)
    filt=gaussian_filter1d(cube,1.25,axis=2)
    j=np.argmax(filt,axis=2)
    h=np.maximum(filt.max(axis=2),1e-8)
    local=abs(v-v[j][:,:,None])<=12.
    weight=np.maximum(cube,0.)*local
    peak=(weight@v)/np.maximum(weight.sum(axis=2),1e-9)
    use=(col>.14*np.max(col))&(r>=.35)&(r<1.55)
    # Fit four rings from the cube only.
    estimate=[]
    err=den=0.
    for R in radii:
        mask=use & (r>=R-.15) & (r<R+.15)
        t=ct[mask]
        d=peak[mask]
        b=h[mask]
        fit=np.sum(b*d*t)/np.sum(b*t*t)
        estimate.append(abs(fit)/sn)
        err+=np.sum(b*(d-fit*t)**2)
        den+=np.sum(b*(fit*t)**2)
    return np.sqrt(err/den),np.array(estimate),col,peak

def panel(col,vel):
    p=np.clip(col/np.max(col),0,1)
    a=np.repeat(p[:,:,None]**.75,3,axis=2)
    q=np.clip(vel/45.,-1,1)
    b=np.stack([1+np.minimum(q,0),1-abs(q),1-np.maximum(q,0)],axis=-1)
    b[p<.14]=0.
    im=np.concatenate((a,b),1)
    return np.pad(np.repeat(np.repeat(im,3,0),3,1),((4,4),(5,5),(0,0)))
def png(file,im):
    # Direct visualization of computed density and velocity maps.
    im=(255*np.clip(im,0,1)).astype('uint8')
    h,w,_=im.shape
    def block(tag,b):
        return struct.pack(">I",len(b))+tag+b+struct.pack(">I",zlib.crc32(tag+b))
    head=struct.pack(">2I5B",w,h,8,2,0,0,0)
    raw=b''.join(b'\0'+line.tobytes() for line in im)
    Path(file).write_bytes(b'\x89PNG\r\n\x1a\n'+block(b'IHDR',head)+block(b'IDAT',zlib.compress(raw))+block(b'IEND',b''))

sample=np.random.default_rng(841).integers(12,24,len(grid))
selection=np.random.default_rng(167).permutation(len(grid))
truth={}
panels={}
for idx in range(24):
    for case,config in enumerate(grid):
        cube,ref=mock(idx,case)
        score,estimate,col,vel=observe(cube,config[0])
        error=np.sqrt(np.mean((estimate/ref-1)**2))
        truth[idx,case]=[score,error<=.15]
        if sample[case]==idx:
            panels[case]=panel(col,vel)
for number in (0,1):
    keep=selection[24*number:24*(number+1)]
    png("visual%d.png"%(number+1),np.vstack([np.hstack([panels[i] for i in keep[j:j+4]])
                                             for j in range(0,24,4)]))

def metric(good,accept):
    bad=~good
    fa=int((bad&accept).sum())
    fr=int((good&~accept).sum())
    return fa, int(bad.sum()), fr, int(good.sum())
def balanced(m):
    return (m[0]/m[1]+m[2]/m[3])/2
def rates(name,rows,cut):
    score,good=np.array([truth[i] for i in rows]).T
    good=good.astype(bool)
    values=metric(good,score<=cut)
    print(name,"FA",values[0],"/",values[1],"FR",values[2],"/",values[3],
          "BER %.4f"%balanced(values))

# Freeze the visual list before enabling labeled output.
visual=("1000" "1101" "1110" "0001" "1011" "1111"
        "0101" "1100" "1110" "0111" "0011" "1101")
if visual=="PENDING":
    print("Two unlabeled contact sheets rendered. No scores or labels printed.")
else:
    assert len(visual)==48 and set(visual)==set("01")
    cal=[i for i in truth if i[0]<12]
    test=[i for i in truth if i[0]>=12]
    scores,good=np.array([truth[i] for i in cal]).T
    cut=min(np.arange(1,401)/500,key=lambda c:balanced(metric(good.astype(bool),scores<=c)))
    print("Threshold",cut)
    rates("Calibration",cal,cut)
    rates("Held-out",test,cut)
    for a,key in enumerate(["inc","az","beam","snr"]):
        for level in sorted(set(z[a] for z in grid)):
            rates("%s=%s"%(key,level),[i for i in test if grid[i[1]][a]==level],cut)
    rows=[(sample[i],i) for i in selection]
    rates("Matched quantitative",rows,cut)
    m=metric(np.array([truth[r][1] for r in rows]),np.array(list(visual))=="1")
    print("Matched visual FA",m[0],"/",m[1],"FR",m[2],"/",m[3],"BER %.4f"%balanced(m))
    # Descriptive uncertainty with whole disks resampled and the fitted cutoff fixed.
    block=np.array([[truth[i,j] for j in range(len(grid))] for i in range(12,24)])
    rng=np.random.default_rng(683)
    series=[]
    for _ in range(3000):
        b=block[rng.integers(0,12,12)].reshape(-1,2)
        fa,nb,fr,ng=metric(b[:,1].astype(bool),b[:,0]<=cut)
        if min(nb,ng)>0:
            series.append((fa/nb,fr/ng,(fa/nb+fr/ng)/2))
    print("Usable disk resamples",len(series))
    for z in np.quantile(series,[.025,.975],axis=0):
        print("FA, FR, balanced: %.4f %.4f %.4f"%tuple(z))
# Fresh, line-of-nodes aligned cohort. Preserve the random draw sequence.
def evaluate(label,rows):
    score,good=np.array([truth[j] for j in rows]).T
    good=good.astype(bool)
    a,b,c,d=metric(good,score<=cut)
    if b*d:
        z=score[good,None]-score[~good][None,:]
        auc='%.5f'%((z<0).mean()+.5*(z==0).mean())
    else:
        auc='NA'
    print(label,'FA',a,'/',b,'FR',c,'/',d,'AUC',auc)
for m in range(6):
    evaluate('original-mode-%d'%m,[i for i in test if i[0]%6==m])
new=[]
for idx in range(24,96):
    for case,config in enumerate(grid):
        cube,ref=mock(idx,case,True)
        score,estimate,col,vel=observe(cube,config[0])
        error=np.sqrt(np.mean((estimate/ref-1)**2))
        truth[idx,case]=[score,error<=.15]
        new.append((idx,case))
evaluate('aligned',new)
for m in range(6):
    evaluate('aligned-mode-%d'%m,[i for i in new if i[0]%6==m])
for az in [0,45,90,135]:
    evaluate('aligned-az-%d'%az,[i for i in new if grid[i[1]][1]==az])
# Retain the random phase too and bin the *actual* angle, modulo 180 degrees.
# The first harmonic changes sign across a half turn, so this separately tests
# variation of that sign and of the angles within a bin.
rrows=[]
azimuth={}
for idx in range(24,96):
    rng=np.random.default_rng(580600+idx)
    rng.random(3)
    phi=rng.uniform(0.,360.)
    for case,config in enumerate(grid):
        cube,ref=mock(idx,case)
        score,estimate,col,vel=observe(cube,config[0])
        error=np.sqrt(np.mean((estimate/ref-1)**2))
        key=(idx,case)
        truth[key]=[score,error<=.15]
        azimuth[key]=int((phi+config[1]+22.5)//45)%4*45
        rrows.append(key)
evaluate('binned',rrows)
for az in [0,45,90,135]:
    rows=[i for i in rrows if azimuth[i]==az]
    assert len(rows)==864
    evaluate('binned-az-%d'%az,rows)
for m in range(6):
    evaluate('binned-mode-%d'%m,[i for i in rrows if i[0]%6==m])
for az in [0,45,90,135]:
    evaluate('legacy-offset-%d'%az,[i for i in rrows if grid[i[1]][1]==az])
