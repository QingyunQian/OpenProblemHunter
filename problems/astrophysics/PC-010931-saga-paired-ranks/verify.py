"""Galaxy-host and actual paired-host upper tails using DR3 and LVDB."""
import csv,os
from pathlib import Path
from urllib.request import urlopen
from hashlib import sha256
from math import pi,log10,ceil,floor
import numpy as np
from scipy.stats import poisson,binomtest

def get(name,url,digest):
    d=os.getenv('SAGA_DATA_DIR')
    b=(Path(d)/name).read_bytes() if d else urlopen(url,timeout=240).read()
    assert sha256(b).hexdigest()==digest
    return b.decode('utf8').splitlines()
root='https://sagasurvey.org/data/saga-dr3-table'
h=get('C1.txt',root+'C1.txt','278239bbdbebb6093555b65fd91dbc3ec6bebf225c81c035ca0e8e8ae0a595bf')[43:]
s=get('C3.txt',root+'C3.txt','14c0841d13b270468dee202f3246dd671f1e1ce05f83c66d33ff41c291d75f8b')[72:]
cat=get('dwarf_pin.csv','https://raw.githubusercontent.com/apace7/local_volume_database/8f4f4b4d45bcd3a8ca1c7ae5c5bd2b6b0db83ecf/data/dwarf_all.csv',
        '207a5129dd21396181fb16cad2435959989a84962d23d7b57c3d82d630367891')
assert len(h)==101 and len(s)==378
hosts=[x[11:20].strip() for x in h]
peer={a:b[148:157].strip() for a,b in zip(hosts,h) if b[164]=='1'}
pairs=[(hosts.index(a),hosts.index(b)) for a,b in peer.items() if a<b and peer.get(b)==a]
assert len(pairs)==5
print('Pair blocks:',[(hosts[i],hosts[j]) for i,j in pairs])
# Counts of unconfirmed objects from the C1 corrected minus confirmed totals.
G=np.array([float(x[182:187])-int(x[195]) for x in h])
S=np.array([float(x[188:194])-int(x[197:199]) for x in h])-G
assert min(S)>-.002 and min(G)>-.002
G=np.maximum(G,0.); S=np.maximum(S,0.)
print('Estimated additional gold and silver',round(G.sum(),3),round(S.sum(),3))
# Records: host index, log10 mass, quenched, radius kpc, surface brightness, name.
ext=[(hosts.index(x[19:28].strip()),float(x[147:153]),int(x[216]),
      float(x[61:68]),float(x[97:103]),x[:18]) for x in s]
assert max(t[3] for t in ext)<=300
assert all(sum(i==j and m>=7.5 for i,m,*_ in ext)==int(x[195]) for j,x in enumerate(h))
lg=[]
for d in csv.DictReader(cat):
    m=float(d['mass_stellar'] or 0)
    r=min(float(d[t] or 1.e7) for t in ('distance_gc','distance_m31'))
    if r>300 or m<6.55 or d['confirmed_galaxy']!='1':continue
    j=int(float(d['distance_gc'])>300)
    sb=float(d['M_V'])+21.572+2.5*log10(2*pi*float(d['rhalf_physical'])**2)
    lg.append((j,m,int(d['key'] not in {'lmc','smc','ic_0010'}),r,sb,d['name']))
# M33 is outside the dwarf table. Its mass and activity follow SAGA IV.
# It is retained as a bright member in the central-exclusion sensitivity.
lg.append((1,9.5,0,None,None,'M33 (membership only)'))
for j,m,q,r,sb,name in lg:
    print('M31' if j else 'MW',name,m,q,'sb proxy',round(sb,1) if sb is not None else 'retained')
def counts(data,k,b,mshift=0.,inner=0.,sbmax=np.inf,alt=False,outer=300):
    y=np.zeros((k,2),int)
    for i,m,q,r,sb,name in data:
        if b[0]<=m+mshift<b[1] and (r is None or (inner<=r<=outer and sb<=sbmax)):
            y[i]+=np.array([0 if alt and name in ('NGC 185','NGC 205') else q,1])
    return y
def tail(y,q,n):
    if not n:return 'NA'
    return str(sum(a*n>=b*q and b>0 for a,b in y))+'/'+str(sum(b>0 for a,b in y))
def pair(y,t):
    k=total=0
    if not np.all(t[:,1]):return 'NA'
    for i,j in pairs:
        if not (y[i,1] and y[j,1]):continue
        total+=1
        k+=int(any(all(y[v,0]*t[l,1]>=y[v,1]*t[l,0] for l,v in enumerate(index))
                   for index in [(i,j),(j,i)]))
    if not total:return 'NA'
    ci=binomtest(k,total).proportion_ci()
    return '%d/%d [%.3f %.3f]'%(k,total,ci.low,ci.high)
def envelope(y,missing,t):
    # Lower/upper exceedance probabilities for a nonempty host conditional
    # on its confirmed count. Allocate the entire possible correction to this
    # bin, first all active then all quenched.
    def proba(i,q,n,allq):
        a,b=y[i]
        if not q:return 1.
        if allq:
            if q==n:return float(a==b)
            return poisson.sf(ceil((b*q-a*n)/(n-q))-1,missing[i])
        return poisson.cdf(floor((a*n-b*q)/q),missing[i])
    def calc(upper):
        p=np.array([[proba(i,q,n,upper) for q,n in t] for i in range(len(y))])
        pp=[]
        for i,j in pairs:
            if not (y[i,1] and y[j,1]):continue
            pp.append(p[i,0]*p[j,1]+p[i,1]*p[j,0]-min(p[i])*min(p[j]))
        return [*p[y[:,1]>0].mean(axis=0),np.mean(pp) if pp else np.nan]
    return np.round([calc(False),calc(True)],4)
bins=[(6.75,7.5),(7.5,8.5),(8.5,11),(7.5,11),(6.75,11)]
for b,miss in zip(bins,[S,G,G,G,G+S]):
    print('log mass bin',b)
    for label,shift,inner,sbmax,alt in [('main',0,0,np.inf,False),
              ('inner',0,20,np.inf,False),('bright',0,0,25.5,False),
              ('minus',-.2,0,np.inf,False),('plus',.2,0,np.inf,False),
              ('activity',0,0,np.inf,True)]:
        t=counts(lg,2,b,shift,inner,sbmax,alt)
        y=counts(ext,len(h),b,0,inner,sbmax)
        print(label,t.tolist(),*[tail(y,q,n) for q,n in t],pair(y,t))
        if label=='main':
            print('pair counts',[(y[i].tolist(),y[j].tolist()) for i,j in pairs])
            print('Poisson sensitivity MW M31 pair, lower then upper',envelope(y,miss,t))
    for label,outer,ceiling in [('outer',250,11.),('mass-cap',300,10.)]:
        b1=(b[0],min(ceiling,b[1]))
        t=counts(lg,2,b1,outer=outer)
        y=counts(ext,len(h),b1,outer=outer)
        print(label,t.tolist(),*[tail(y,q,n) for q,n in t],pair(y,t))
# C1 log stellar masses, with explicitly chosen comparison centers.
M=np.array([float(x[134:140]) for x in h])
print('host log mass range',M.min(),M.max())
print('pair log masses',[(M[i],M[j]) for i,j in pairs])
for b in bins:
    y=counts(ext,len(h),b)
    for shift in (0.,-.2):
        t=counts(lg,2,b,shift)
        if not np.all(t[:,1]): continue
        for width in (.1,.2,.3,.4):
            near=abs(M[:,None]-[10.8,11.])<=width+1.e-10
            single=[tail(y[near[:,k]],*t[k]) if np.any(y[near[:,k],1]) else 'NA' for k in (0,1)]
            num=den=0
            for i,j in pairs:
                if not (y[i,1] and y[j,1]):continue
                ok=[idx for idx in ((i,j),(j,i)) if near[idx[0],0] and near[idx[1],1]]
                if not ok:continue
                den+=1
                num+=int(any(all(y[v,0]*t[l,1]>=y[v,1]*t[l,0] for l,v in enumerate(idx)) for idx in ok))
            print('matched',b,shift,width,*single,('%d/%d'%(num,den) if den else 'NA'))
