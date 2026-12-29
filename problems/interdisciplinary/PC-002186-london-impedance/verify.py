"""London harmonization, Python 3, NumPy and SciPy. Run in a writable directory."""
import csv, hashlib, json, zipfile
import xml.etree.ElementTree as tree
import subprocess
from pathlib import Path
import numpy as np
from scipy.optimize import brentq

sources = {
    '2001.csv': ('https://data.london.gov.uk/download/2npwx/4cef117c-e259-4066-a580-46a45f219368/commuting-patterns-borough.csv','2e91abd3680ff84beac88d74c4a1d4a61ab65628de9652bb5212f9af6dd257f6'),
    '2011.xlsx': ('https://data.london.gov.uk/download/29jjq/04761f51-f805-4153-8570-b559a745c960/place-residence-place-work-local-authorities-uk-2011.xlsx','09c3ccf3ecfcb151261a6f232320589a61f5b5c0f9928912263b4da3d2c9f70e'),
    'london.json': ('https://raw.githubusercontent.com/radoi90/housequest-data/master/london_boroughs.geojson','860354d4f305dec3269913e6ff62c9d11fc76d23673d6fcf1bf8fca5b4aa873c')
}
def fetch():
    for f,(url,expected) in sources.items():
        p=Path(f)
        if not p.exists():
            b=subprocess.check_output(['curl','-fsSL','--retry','3','--max-time','90',url])
            assert hashlib.sha256(b).hexdigest()==expected, url
            p.write_bytes(b)
        assert hashlib.sha256(p.read_bytes()).hexdigest()==expected, f

def xlsx(f,ix):
    with zipfile.ZipFile(f) as z:
        strings=[''.join(x.itertext()) for x in tree.fromstring(z.read('xl/sharedStrings.xml'))]
        raw=tree.fromstring(z.read('xl/worksheets/sheet%d.xml'%ix)).find('{*}sheetData')
    return {c.get('r'):strings[int(c.findtext('{*}v'))] if c.get('t')=='s' else c.findtext('{*}v')
            for row in raw for c in row if c.findtext('{*}v') is not None}

def london():
    fetch()
    cells=xlsx('2011.xlsx',2)
    cols=list('DEFGHIJKLMNOPQRSTUVWXYZ')+['A'+f for f in 'ABCDEFGHI']
    names=[cells[c+'2'] for c in cols]
    assert names[-1]=='Westminster,City of London' and len(names)==32
    assert names==[cells['B%d'%r] for r in range(4,36)]
    y11=np.array([[int(cells[c+str(r)]) for c in cols] for r in range(4,36)])
    with open('2001.csv',encoding='latin1') as f:
        rows=list(csv.reader(f))
    old=rows[0][2:35]
    assert old==[row[1] for row in rows[1:34]]
    m=np.array([[int(v) for v in row[2:35]] for row in rows[1:34]])
    A=np.array([[int(n in group.split(',')) for n in old] for group in names])
    assert np.all(A.sum(axis=0)==1)
    y01=A@m@A.T
    assert y01.sum()==m.sum()
    # Flat local equirectangular coordinates, kilometres.
    geo=json.loads(Path('london.json').read_text())
    moments={}
    for f in geo['features']:
        assert f['geometry']['type']=='Polygon'
        area=0
        moment=np.zeros(2)
        for k,ring in enumerate(f['geometry']['coordinates']):
            xy=np.radians(np.array(ring)[:,:2]-[0.,51.5])*6371*[np.cos(np.radians(51.5)),1.]
            x,y=xy.T
            assert np.allclose(xy[0],xy[-1])
            z=(x[:-1]*y[1:]-x[1:]*y[:-1])/2
            z*=np.sign(z.sum())*(1 if k==0 else -1)
            area+=z.sum()
            moment+=z@(xy[:-1]+xy[1:])/3
        moments[f['properties']['name']]=[area,*moment]
    moments=A@np.array([moments[n] for n in old])
    cent=moments[:,1:]/moments[:,0:1]
    r=np.linalg.norm(cent[:,None]-cent,axis=2)
    assert np.allclose(r,r.T) and 1500<moments[:,0].sum()<1650
    return names,cent,r,np.stack([y01,y11])


from scipy.special import logsumexp
import re
sources['road.pdf']=('https://assets.publishing.service.gov.uk/government/uploads/system/uploads/attachment_data/file/71279/tsgb-2012.pdf','ddea8cf327a9e1f2afa80f63765065bbc09d9f9abe770ea3281d316198111345')

def roads(names):
    # Table RDL0202a in km, first occurrence (the next table has miles).
    text=subprocess.check_output(['pdftotext','-layout','road.pdf','-']).decode()
    rows={}
    for line in text.splitlines():
        m=re.match(r'\s*E090000\d\d\s+London\s+([^\d]+?)\s+\d',line)
        if m:
            name=' '.join(m.group(1).split()).replace('&','and')
            rows.setdefault(name,float(line.split()[-1].replace(',','')))
    print('road km',len(rows),sum(rows.values()),rows)
    assert len(rows)==33 and rows['Barking and Dagenham']==331.8
    return np.array([sum(rows[x] for x in g.split(',')) for g in names])

def fit(y,F,train):
    # Conditional on total departures per origin. Log attractiveness for
    # each destination, one coefficient fixed to zero, shared slopes.
    n=len(y)
    B=np.broadcast_to(np.eye(n)[:,:-1],(n,n,n-1))
    X=np.concatenate([B,-np.stack(F,axis=2)],axis=2)
    v=np.zeros(X.shape[2])
    P=np.arange(n)
    def predict(v):
        h=X@v
        h[P,P]=-np.inf
        return h-logsumexp(h,axis=1)[:,None]
    def loss(q):
        a=predict(q).copy()
        a[P,P]=0.
        return -(a[train]*y[train]).sum()
    for k in range(60):
        lp=predict(v)
        p=np.exp(lp)
        m=p*y.sum(axis=1)[:,None]
        score=(X[train]*(y-m)[train,:,None]).sum((0,1))
        if abs(score).max()<1e-4: return v[n-1:],lp
        z=X-(X*p[:,:,None]).sum(axis=1)[:,None,:]
        A=z[train].reshape(-1,len(v))
        H=(A.T*m[train].ravel())@A
        step=np.linalg.solve(H,score)
        while loss(v+step)>loss(v)+1e-7: step*=.5
        v+=step
    raise RuntimeError("convergence")

def report(y,features,k,groups):
    n=len(y)
    allx=np.arange(n)
    beta,_=fit(y,[features[l] for l in k],allx)
    losses=[]
    jack=[]
    for g in groups:
        train=np.setdiff1d(allx,g)
        b,lp=fit(y,[features[l] for l in k],train)
        lp[allx,allx]=0
        losses.append(-(y[g]*lp[g]).sum()/y[g].sum())
        jack.append(b)
    return beta,np.std(jack,axis=0)*np.sqrt(len(groups)-1),np.array(losses)

def run():
    names,c,r,yy=london()
    L=roads(names)
    y=yy[1].copy()
    np.fill_diagonal(y,0)
    v=xlsx('2011.xlsx',2)
    cols=list('DEFGHIJKLMNOPQRSTUVWXYZ')+['A'+k for k in 'ABCDEFGHI']
    J=np.array([int(v[k+'47']) for k in cols])
    J0=J-y.sum(axis=0) # exclusively own-zone and external workers
    assert np.all(J0>0)
    print('jobs',J.sum(),J0.sum(),'2011 off-diagonal',y.sum())
    south='Bexley|Bromley|Croydon|Greenwich|Kingston upon Thames|Lambeth|Lewisham|Merton|Southwark|Sutton|Wandsworth'.split('|')
    b=np.array([n in south for n in names])
    # Richmond upon Thames occupies both banks. Exclude its endpoints.
    use=np.array([i for i,n in enumerate(names) if n!='Richmond upon Thames'])
    keep=np.ix_(use,use)
    n=len(use)
    y=y[keep]
    groups=[np.arange(n)]
    for d in [0,1,0]:
        groups=[s for g in groups for s in np.array_split(g[np.argsort(c[use[g],d])],2)]
    print('groups',groups,'cells',n*(n-1),'trips',y.sum())
    # Include origin to capture the opportunities at radius zero.
    W=(r[:,None,:]<r[:,:,None]).astype(float)
    for variant,q,frac in [('main',J0,0),('alljobs',J,0),('midpoint',J0,.5),('prior',yy[0].sum(axis=0),0)]:
        W1=W+frac*np.eye(len(r))[None,:,:]
        F=dict(D=np.log(np.maximum(1,r[keep])),
               L=np.log(np.maximum(1,(W1@L)[keep])),
               J=np.log(np.maximum(1,(W1@q)[keep])),
               B=np.not_equal.outer(b,b)[keep].astype(float))
        if variant=='main':
            i,j=np.where(~np.eye(n,dtype=bool))
            z=np.stack([F[k][i,j] for k in 'LJ'],axis=1)
            # Remove all 1 km bins and both endpoint dummies.
            A=np.column_stack([np.eye(n)[i],np.eye(n)[j],np.eye(50)[np.floor(r[keep][i,j]).astype(int)]])
            resid=z-A@np.linalg.lstsq(A,z,rcond=None)[0]
            print('partial SD,corr',resid.std(0),np.corrcoef(resid.T)[0,1])
            for s in (0,1):
                cand=[]
                for a in range(len(i)):
                    ok=(abs(r[keep][i,j]-r[keep][i[a],j[a]])<0.25)&(abs(z[:,1-s]-z[a,1-s])<.10)
                    h=np.argmax(abs(z[:,s]-z[a,s])*ok)
                    cand.append((abs(z[h,s]-z[a,s])*ok[h],a,h))
                _,a,h=max(cand)
                for t in (a,h):
                    print('matched',s,names[use[i[t]]],names[use[j[t]]],r[keep][i[t],j[t]],np.exp(z[t]))
        print(variant)
        Z={}
        for k in (['D','L','J','DL','DJ','DLJ','DB','DBL','DBJ','DBLJ'] if variant=='main' else ['D','L','J','DLJ','DB','DBLJ']):
            beta,jack,loss=report(y,F,k,groups)
            Z[k]=loss
            print(k,'beta',beta.round(5),'se',jack.round(5),'loss',round(loss.mean(),7))
        for a,h in ([('D','L'),('D','J'),('D','DL'),('D','DJ'),('L','J'),('DL','DJ'),('D','DLJ'),('D','DB'),('DB','DBL'),('DB','DBJ'),('DB','DBLJ')] if variant=='main' else [('D','L'),('D','J'),('DB','DBLJ')]):
            w=Z[a]-Z[h]
            print(a,h,'gain',w.mean(),'fold SE',w.std()/np.sqrt(7),'wins',np.sum(w>0),w.round(5))
if __name__=='__main__': run()
