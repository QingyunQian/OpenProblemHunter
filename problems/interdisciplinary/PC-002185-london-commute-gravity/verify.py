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


def fit(y,x,mask):
    # Profile Poisson likelihood by balancing row and column means at fixed slope.
    y=y*mask
    a,b=y.sum(axis=1),y.sum(axis=0)
    def score(g):
        m=mask*np.exp(-g*x)
        for k in range(2000):
            m*=(a/np.maximum(1e-20,m.sum(axis=1)))[:,None]
            m*=b/np.maximum(1e-20,m.sum(axis=0))
            if np.max(abs(m.sum(axis=1)-a))<1e-6: break
        else: raise RuntimeError('margins')
        return ((m-y)*x).sum()
    g=brentq(score,-1,4)
    assert abs(score(g))<1e-4
    return g

def change(y,x,mask):
    # Fixed-pair alternative. Condition on each pair's two-year total.
    i,j=np.where(mask)
    n=mask.shape[0]
    Z=np.column_stack((np.eye(n)[i],np.eye(n)[j,:-1],-x[i,j]))
    a,b=y[:,i,j]
    theta=np.zeros(Z.shape[1])
    for k in range(30):
        p=1/(1+np.exp(-Z@theta))
        score=Z.T@(b-(a+b)*p)
        if abs(score).max()<1e-6: return theta[-1]
        theta+=np.linalg.solve((Z.T*((a+b)*p*(1-p)))@Z,score)
    raise RuntimeError('pair')

def run():
    names,c,r,y=london()
    x=np.log(np.where(r>0,r,1.))
    print('all counts',y.sum(axis=(1,2)))
    print('nonself distances',r[r>0].min(),r.max())
    for lo,hi in [(2,50),(5,35),(8,30),(5,20),(15,45)]:
        mask=(lo<=r)&(r<=hi)
        def estimates(use):
            ix=np.ix_(use,use)
            a,b=(fit(m[ix],x[ix],mask[ix]) for m in y)
            return np.array([a,b,b-a,change(y[:,use][:,:,use],x[ix],mask[ix])])
        use=np.arange(32)
        full=estimates(use)
        loo=np.array([estimates(np.delete(use,i)) for i in use])
        jack=loo.std(axis=0)*np.sqrt(31)
        # Equal-size geographic block deletion by nested median splits.
        groups=[use]
        for dim in [0,1,0]:
            groups=[s for g in groups for s in np.split(g[np.argsort(c[g,dim])],2)]
        blocks=np.stack([estimates(np.setdiff1d(use,g)) for g in groups])
        print('range',lo,hi,'pairs',mask.sum(),'counts',y[:,mask].sum(axis=1))
        print('fit',full,'node SE',jack,'block SE',blocks.std(axis=0)*np.sqrt(7))
        print('node delta ranges',loo[:,2:].min(0),loo[:,2:].max(0),'omit core',loo[-1])
        print('block delta ranges',blocks[:,2:].min(0),blocks[:,2:].max(0))
        if lo==2:
            assert mask.sum()==992
            Z=np.column_stack([np.eye(32)[np.where(mask)[0]],np.eye(32)[np.where(mask)[1],:-1],-x[mask]])
            print('equally weighted log OLS',np.linalg.lstsq(Z,np.log(y[:,mask].T),rcond=None)[0][-1])
if __name__=='__main__': run()
