"""PC-15774. Joint matched-redshift response test. Run with --build for raw data."""
import numpy as np
from scipy.linalg import solve_triangular
from pathlib import Path
import hashlib, subprocess, sys
from math import sqrt, pi
np.set_printoptions(precision=5,suppress=True)
c=299792.458
rd=147.09
omega=0.02218
frac=.90
vr=.10
lo,hi=.023,.71
u=np.linspace(-.20,.24,221)
i0=100
assert abs(u[i0])<1e-12
# electrons/cm^3 per unit diffuse fraction, fully ionized H/He
n0=3*(100000/3.085677581491367e22)**2/(8*pi*6.67430e-11)*omega/1.67262192369e-27/1e6*.875
d0=n0*frac*1e6*c/70
def win(z):
    return (z>=lo)&(z<=hi)
def E(z,om=.30):
    return np.sqrt(1+om*((1+z)**3-1))
def psi(z):
    return np.maximum(1-z/vr,0)
def integ(z,l=0,p=0,om=.30):
    x,w=np.polynomial.legendre.leggauss(40)
    b=np.atleast_1d(np.minimum(z,vr) if p else z)[:,None]/2
    t=b*(1+x)
    return ((1+t)**l*psi(t)**p/E(t,om)*b)@w
def terms(z,om=.30):
    return np.stack([integ(z,1,p,om) for p in range(3)],axis=1)*d0

inputs={
'frbt.pdf':'55eee16fb76113fc1a55523487648c438d4be8d58f5b2e1db8ca8f0b9291b9c6',
'pn.cov':'abf806d966485e64afdb359c87bffc0ecc00d05eff0a31ced66f247385df0fdc',
'pn.dat':'1cb0fc379ef066afdc2ffd1857681cc478024570d8a3eba284fb645775198cf8',
'bao.cov':'252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509',
'bao.dat':'9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585',
'cc.dat':'7cf974bab4b20885c9e64f4d01566c6b4712857cc7b6d09f169040d1acd950a2'}

def white(cov,arr):
    return solve_triangular(np.linalg.cholesky(cov),arr,lower=True)

def build():
    for k,v in inputs.items():
        assert hashlib.sha256(Path(k).read_bytes()).hexdigest()==v,k
    tx=subprocess.check_output(['pdftotext','-layout','frbt.pdf','-']).decode()
    rows=[x.split() for x in tx.splitlines() if x.strip().startswith('FRB 20')]
    assert len(rows)==len(set(w[1] for w in rows))==120
    z,obs,typ,ne,ymw,new,yt,h25=np.array([[float(r[j]) for j in (2,3,6,7,8,9,10,11)] for r in rows]).T
    assert np.all(obs-ne>80) and np.all(ne<=.4*obs)
    assert (sum(z<.3),sum(z>=.7))==(74,6)
    out={}
    for key,mask,ism,halo,sfit,om in [
        ('base',win(z),ne,65.,100.,.30),('yt',win(z),ne,yt,100.,.3),
        ('huang',win(z),ne,h25,100.,.3),('ymw',win(z),ymw,65.,100.,.3),
        ('ne25',win(z),new,65.,100.,.3),('all',z>0,ne,65.,100.,.3),
        ('oneoff',win(z)&(typ==3),ne,65.,100.,.3),
        ('const',win(z),ne,65.,100.,.30),
        ('low',win(z),ne,50.,100.,.3),('high',win(z),ne,80.,100.,.3),
        ('om27',win(z),ne,65.,100.,.27),('om33',win(z),ne,65.,100.,.33),
        ('near',win(z)&(z<.3),ne,65.,100.,.3),('far',win(z)&(z>=.3),ne,65.,100.,.3),
        ('trend',win(z),ne,65.,100.,.3),('common',win(z),ne,65.,100.,.3),
        ('outer',win(z)&(z>=.1),ne,65.,100.,.3),('highnoise',win(z),ne,65.,160.,.3)]:
        zz=z[mask]
        t=terms(zz,om)
        h=np.array([(typ[mask]==g)/(1+zz) for g in np.unique(typ[mask])]).T
        if key=='common':
            h=1/(1+zz[:,None])
        if key=='trend':
            h=np.column_stack([h,zz/(1+zz)])
        s=np.sqrt((sfit/(1+zz))**2+200**2*zz+25.**2)
        if key=='const':
            s=np.full_like(zz,140.)
        y=(obs-ism-halo)[mask]
        mat=np.column_stack([y,t,h,np.ones_like(zz)])/s[:,None]
        out[key]=mat.T@mat
        out[key+'_n']=np.array([len(y),sum(zz<.1),len(h.T)])
        # Empirical HC3 check and leave-one-out range at zero flow/no void
        w=np.column_stack([t[:,0],h])/s[:,None]
        gain=np.linalg.solve(w.T@w,w.T)
        b=gain@(y/s)
        aa=1-np.diag(w@gain)
        assert np.all(abs(gain[0,aa<1e-8])<1e-10)
        err=np.divide(y/s-w@b,aa,where=aa>1e-8,out=np.zeros_like(aa))
        dev=gain[0]*err
        out[key+'_hc']=np.array([b[0],np.linalg.norm(dev),min(b[0]-dev),max(b[0]-dev)])
        # Remaining RMS signal for a 20 percent central deficit, after a free
        # monopole is removed. Test how much survives with a fitted host.
        sig=-.2*t[:,1]
        out[key+'_sig']=np.array([np.linalg.norm(sig/s),np.linalg.norm((sig-sig.min())/s),
                            sig.min(),sig.max()])
    # For every q grid point keep the linear-amplitude sufficient statistics.
    zh,zc,zhel,mb,dist,cal=np.loadtxt('pn.dat',skiprows=1,usecols=[2,4,6,8,12,13]).T
    cal=cal.astype(bool)
    cv=np.loadtxt('pn.cov')
    assert int(cv[0])==len(cal)==1701
    cv=cv[1:].reshape(1701,1701)
    for label,za in [('sn',zc),('hd',zh)]:
        ix=cal|win(za)
        C=cv[np.ix_(ix,ix)]
        assert np.max(abs(C-C.T))<1.e-5
        gg=(~cal[ix]).astype(float)
        za=np.where(cal[ix],.1,za[ix])
        d=(c/70)*(integ(za)[:,None]-integ(za,0,1)[:,None]*u)
        mu=np.where(gg[:,None]>0,25+5*np.log10((1+zhel[ix,None])*d),dist[ix,None])
        W=white((C+C.T)/2,np.column_stack([np.ones(len(gg)),gg,mb[ix,None]-mu]))
        a=W[:,0]
        W=W[:,1:]-np.outer(a,a@W[:,1:]/(a@a))
        y=W[:,1:]
        out[label]=np.array([np.full(len(u),W[:,0]@W[:,0]),W[:,0]@y,(y*y).sum(0)])
        out[label+'_n']=np.array([sum(ix),sum(cal)])
    bz,by=np.loadtxt('bao.dat',usecols=[0,1]).T
    ix=win(bz)
    names=np.loadtxt('bao.dat',skiprows=1,usecols=2,dtype=str)[ix]
    bz=bz[ix]
    bcv=np.loadtxt('bao.cov')[np.ix_(ix,ix)]
    dm=c/70/rd*(integ(bz)[:,None]-integ(bz,0,1)[:,None]*u)
    dh=c/70/rd/E(bz[:,None])*(1-psi(bz[:,None])*u)
    model={'DM_over_rs':dm,'DH_over_rs':dh,'DV_over_rs':(bz[:,None]*dm*dm*dh)**(1/3)}
    w=white(bcv,np.array([model[k][i] for i,k in enumerate(names)]))
    y=white(bcv,by[ix])
    out['bao']=np.array([(w*w).sum(0),y@w,np.full(len(u),y@y)])
    cz,cy,ce=np.loadtxt('cc.dat').T
    ii=win(cz)
    w=70*E(cz[ii,None])/ce[ii,None]/(1-psi(cz[ii,None])*u)
    y=cy[ii]/ce[ii]
    out['cc']=np.array([(w*w).sum(0),y@w,np.full(len(u),y@y)])
    out['nref']=np.array([len(bz),sum(ii)])
    np.savez_compressed('stats.npz',**out)

if '--build' in sys.argv:
    build()
data=np.load('stats.npz',allow_pickle=False)
cache={k:data[k] for k in data.files}
def coeff(key,relax=0.):
    # Schur complement after fitting class-specific host means and optional halo
    a=cache[key].copy()
    if relax==0:
        a=a[:-1,:-1]
    else:
        a[-1,-1]+=1/relax**2
    return a[:4,:4]-a[:4,4:]@np.linalg.pinv(a[4:,4:],rcond=1e-13)@a[4:,:4]

def F(m,delta=.0,f=.90):
    y=np.column_stack([u*0+1,-u-delta,u*delta])*f/.90
    return np.array([np.sum((y@m[1:,1:])*y,1),y@m[1:,0],np.full_like(u,m[0,0])])

def fit(row,key='frb'):
    A,B,C=row
    v=B/A
    if key=='cc':
        return 70*v,70/sqrt(A)
    if key in ('sn','hd'):
        h=70*10**(-v/5)
        return h,h*np.log(10)/5/sqrt(A)
    return 70/v,70/sqrt(A)/v**2

def qloss(row,v):
    return (row[0]*v-2*row[1])*v+row[2]

def joint(key='base',delta=0.,f=.90,sn='sn',relax=15.,ruler=True):
    fr=F(coeff(key,relax),delta,f)
    hh=np.arange(57.,87.01,.05)[:,None]
    L=qloss(cache[sn],5*np.log10(70/hh))+qloss(cache['cc'],hh/70)
    if ruler:
        L+=qloss(cache['bao'],70/hh)
    L+=qloss(fr,70/hh)
    i,j=np.unravel_index(L.argmin(),L.shape)
    band=np.where(np.min(L,axis=0)<=L[i,j]+3.8415)[0]
    assert i and i+1<len(hh)
    return np.array([L[i,j],hh[i,0],u[j],u[band[0]],u[band[-1]]])

print('DM normalization, nominal sample, SN, BAO and CC',d0,cache['base_n'],cache['sn_n'],cache['nref'])
for k in ['sn','hd','bao','cc']:
    print(k, np.round(fit(cache[k][:,i0],k),4))
keys=['base','all','common','oneoff','yt','huang','ymw','ne25','const','low','high','om27','om33','trend','near','far','outer','highnoise']
for k in keys:
    m=coeff(k)
    b,se,dl,dh=cache[k+'_hc']
    h,work=fit(F(m)[:,i0])
    assert abs(70/h-b)<1e-7
    print(k,cache[k+'_n'][0],'H, working, HC3, delete one limits',
          np.round([h,work,70*se/b**2,70/dh,70/dl],3))
for k in ['base','all','near','far','outer']:
    print('size in noise units and DM range',k,cache[k+'_sig'])
print('joint fits: relative loss, Hinf, q and 95% profile set endpoints')
for k,sn,ruler,r,f in [('base','sn',True,15,.90),('base','hd',True,15,.9),('base','sn',False,15,.9),
                       ('base','sn',True,15,.84),('base','sn',True,15,.96),('base','sn',True,0.,.9),
                       ('all','sn',True,15,.9),('ymw','sn',True,15,.9),('ne25','sn',True,15,.9),
                       ('trend','sn',True,15,.9),('oneoff','sn',True,15,.9)]:
    rows=np.array([joint(k,delta,f,sn,r,ruler) for delta in [0,.2]])
    rows[:,0]-=rows[0,0]
    print(k,sn,ruler,r,f,rows[0,1:],rows[1])
print('depth scan')
sol=np.array([joint(delta=v) for v in np.arange(-.8,1.001,.02)])
sol[:,0]-=min(sol[:,0])
print('min index, range',sol[:,0].argmin(),np.ptp(sol[:,0]))
print(sol[[0,40,50,90]])
for z in [.05,.1,.2,.3,.51]:
    t=terms(np.array([z]))[0]
    for q in [0,.08]:
        eps=.2*(t[1]-q*t[2])/(t[0]-q*t[1])
        print(z,q,'fractional offset',round(eps/(1-eps),6))
assert np.ptp(sol[:,0])<3.8415
print("joint diagnostics")
best=joint(delta=.2)
hv,qv=best[1:3]
j=np.argmin(abs(u-qv))
for k,a in [('sn',5*np.log10(70/hv)),('bao',70/hv),('cc',hv/70),('FRB',70/hv)]:
    row=F(coeff('base',15.),.2) if k=='FRB' else cache[k]
    print(k,'loss joint / separate',np.round([qloss(row,a)[j],min(row[2]-row[1]**2/row[0])],4))
print('central outflow and velocity at 100 Mpc',hv*qv/(1-qv),100*hv*qv/(1-qv))
for k in ['base','outer','far','all']:
    for relax in [0.,15.,np.inf]:
        M=coeff(k,relax)
        i=M[1:,1:]
        xx=np.array([1,0,0])
        vv=np.array([0,1,0])
        expected=1/(1-.2*xx@i@vv/(xx@i@xx))-1
        assert xx@i@xx>0
        print('homogeneous compression',k,relax,'expected excess',round(expected,7))
        if k in ('outer','far') and relax>1e4:assert abs(expected)<1.e-8
for k in ['base','all','trend']:
    for relax in [0.,15.]:
        M=cache[k].copy()
        if not relax:M=M[:-1,:-1]
        else:M[-1,-1]+=1/relax**2
        beta=np.array([1.,-(qv+.2),.2*qv])*70/hv
        nuisance=np.linalg.solve(M[4:,4:],M[4:,0]-M[4:,1:4]@beta)
        print('host means, optional halo shift',k,relax,np.round(nuisance,2))
print('best q constrained to zero Delta losses, q=.08')
fr=F(coeff("base",15.),.2)
for j in [i0,i0+40]:
    hh=np.arange(57.,87.01,.05)
    L=qloss(cache["sn"][:,j],5*np.log10(70/hh))+qloss(cache["cc"][:,j],hh/70)
    L+=qloss(cache["bao"][:,j]+fr[:,j],70/hh)
    print(u[j],hh[L.argmin()],min(L)-best[0])
print('checks passed')
