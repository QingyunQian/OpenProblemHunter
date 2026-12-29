from pathlib import Path
from collections import Counter,defaultdict
import os, math, json, hashlib, io, zipfile, urllib.request
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix

def load():
    name='38521619.zip'
    if 'JARVIS_DATA_DIR' in os.environ:
        b=(Path(os.environ['JARVIS_DATA_DIR'])/name).read_bytes()
    else:
        with urllib.request.urlopen('https://ndownloader.figshare.com/files/38521619',timeout=1800) as f:
            b=f.read()
    assert hashlib.sha256(b).hexdigest()=='d4c64660e9e1fa45c82bd8868a96ec10162195eed69636445972c05550d8d0d6'
    ds=json.loads(zipfile.ZipFile(io.BytesIO(b)).read('jdft_3d-12-12-2022.json'))
    assert len(ds)==75993 and all(x['func']=='OptB88vdW' and x['atoms']['cartesian'] for x in ds)
    return ds
def geometry(a,cut):
    L=np.array(a['lattice_mat'])
    inv=np.linalg.inv(L)
    X=np.array(a['coords'])@inv
    X=(X%1)@L
    lim=np.ceil(cut*np.linalg.norm(inv,axis=0)).astype(int)
    grid=(np.indices(2*lim+1).reshape(3,-1).T-lim)@L
    cloud=(grid[:,None,:]+X[None,:,:]).reshape(-1,3)
    near=cKDTree(X).sparse_distance_matrix(cKDTree(cloud),cut,output_type='coo_matrix')
    keep=near.data>1e-6
    return near.row[keep],near.col[keep]%len(X),near.data[keep]
import csv
def properties():
    if 'JARVIS_DATA_DIR' in os.environ:
        b=(Path(os.environ['JARVIS_DATA_DIR'])/'elements.csv').read_bytes()
    else:
        with urllib.request.urlopen('https://pubchem.ncbi.nlm.nih.gov/rest/pug/periodictable/CSV',timeout=120) as f:
            b=f.read()
    assert hashlib.sha256(b).hexdigest()=='8180771620bba1dcef912a54b081f244aaa33d37949242ebd6442d34362ba1e9'
    values={}
    for a in csv.DictReader(io.StringIO(b.decode())):
        if int(a['AtomicNumber'])<=94:
            z=float(a['AtomicNumber'])
            x=float(a['Electronegativity'] or '1.5')
            r=float(a['AtomicRadius'])/100
            i=float(a['IonizationEnergy'])
            values[a['Symbol']]=np.array([z/50-1,(x-2)/1.6,(r-2)/.75,(i-10)/8])
    return values

def features(ds,table,names):
    # Fixed feature map shared in all leave-one-element-out tasks
    rng=np.random.default_rng(68129)
    ns=94
    W=rng.normal(size=(2*ns+8,192))
    bias=rng.normal(size=192)*.25
    modes=['identity','atomic','atomic+polarity','atomic+size','atomic+both']
    X=np.empty((len(modes),len(ds),192))
    records=defaultdict(list)
    ids=np.eye(94)
    for l,q in enumerate(ds):
        a=q['atoms']
        e=np.array(a['elements'])
        n=len(e)
        atoms=np.array([table[x] for x in e])
        z=np.rint((atoms[:,0]+1)*50).astype(int)
        radius=atoms[:,2]*.75+2
        chi=atoms[:,1]*1.6+2
        row,col,r=geometry(a,5.)
        mn=np.full(n,5.)
        np.minimum.at(mn,row,r)
        w=np.exp(-(r-mn[row])/.25)
        norm=np.bincount(row,w,minlength=n)
        w=w/norm[row]
        def avg(v):return np.bincount(row,w*v,minlength=n)
        G=csr_matrix((w,(row,col)),shape=(n,n))
        gap=np.abs(chi[row]-chi[col])
        reduced=r/(radius[row]+radius[col])
        basic=np.stack([(mn-2.6)/1.2,np.log1p(norm)/2],axis=1)
        charge=np.stack([avg(gap)/2,avg(gap**2)/4,avg(1-np.exp(-.25*gap**2))],axis=1)
        size=np.stack([(avg(reduced)-.7)*3,avg((reduced-.7)**2)*8,avg(gap*(.7-reduced))],axis=1)
        def embedded(y):
            return y@W[:y.shape[1]]+(G@y)@W[ns:ns+y.shape[1]]+basic@W[-8:-6]+bias
        y0=embedded(ids[z-1])
        y=embedded(atoms)
        P=charge@W[-6:-3]
        Q=size@W[-3:]
        for m,h in enumerate((y0,y,y+P,y+Q,y+P+Q)):
            X[m,l]=np.tanh(h).mean(axis=0)/np.sqrt(192)
        for x in set(e)&names:
            take=e==x
            records[x].append([l,take.mean(),mn[take].mean(),charge[take,0].mean()*2])
    return X,records,modes

def run():
    ds=[q for q in load() if len(q['atoms']['elements'])<=24]
    names=['H','F','O','N','S','Se','Te','Cl','Br','Li','Na']
    table=properties()
    X,records,modes=features(ds,table,set(names))
    print(len(ds),modes,flush=True)
    print('All energies in eV per atom. Each pair is MAE, signed error.')
    forecasts={}
    for x in names:
        idx=np.array([int(t[0])for t in records[x]])
        train=np.setdiff1d(np.arange(len(ds)),idx)
        assert all(x not in ds[i]['atoms']['elements'] for i in train)
        Y=np.array([ds[i]['formation_energy_peratom']for i in train])
        pred=[]
        for M in X:
            mu=M[train].mean(axis=0)
            A=M[train]-mu
            coef=np.linalg.solve(A.T@A+.08*np.eye(A.shape[1]),A.T@(Y-Y.mean()))
            pred.append(Y.mean()+(M[idx]-mu)@coef)
        forecasts[x]=np.stack(pred,axis=1)
    # All designs fixed and all per-task predictions made before evaluation.
    for x in names:
        L=np.array(records[x])
        idx=L[:,0].astype(int)
        err=forecasts[x]-np.array([ds[i]['formation_energy_peratom']for i in idx])[:,None]
        def display(tag,e):
            print(tag,len(e),' '.join('%.4f,%+.4f'%(np.abs(u).mean(),u.mean())for u in e.T))
        print(x,'mean fraction, shortest distance, polarity',np.round(L[:,1:].mean(axis=0),4))
        display('all',err)
        if x in ('H','F','O'):
            for j,k in enumerate(('fraction','distance','polarity'),1):
                u=L[:,j]
                print(k,'quartiles',np.round(np.quantile(u,[.25,.75]),4))
                for flag in (u<=np.quantile(u,.25),u>=np.quantile(u,.75)):display(k,err[flag])
            # Separate formula weighting to check repeated structures
            sums=defaultdict(list)
            for j,i in enumerate(idx):
                c=Counter(ds[i]['atoms']['elements'])
                g=math.gcd(*c.values())
                sums[tuple(sorted((e,m//g)for e,m in c.items()))].append(j)
            delta=np.abs(err[:,4])-np.abs(err[:,1])
            dif=np.array([delta[u].mean() for u in sums.values()])
            print('formula count and equal-formula combined-atomic MAE difference, standard error',len(dif),round(dif.mean(),5),round(dif.std(ddof=1)/np.sqrt(len(dif)),5))
run()
