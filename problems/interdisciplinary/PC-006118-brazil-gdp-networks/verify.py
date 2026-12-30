from pathlib import Path
import csv, hashlib, io, subprocess, unicodedata, zipfile
import numpy as np

base = "https://zenodo.org/api/records/15359949/files/"
def source(name, url, sha):
    path = Path(name)
    data = path.read_bytes() if path.exists() else subprocess.check_output(
        ["curl", "-fsSL", "--retry", "3", "--max-time", "120", url])
    if hashlib.sha256(data).hexdigest() != sha:
        raise ValueError("Check source version for " + name)
    if not path.exists():
        path.write_bytes(data)
    return data

tab = source("res.csv",base+"Dataset_Validating%20Urban%20Scaling%20Laws%20through%20Mobile%20Phone%20Data.csv/content",
             "b9f72c9358def431b5a144ea2014c2c98082cd0d87bcca13e6d08f4f71bfb770")
rows = list(csv.reader(tab.decode('utf-8-sig').splitlines(),delimiter=';'))[1:]
assert len(rows) == len(set(r[0] for r in rows)) == 100
def norm(s):
    return unicodedata.normalize("NFD",s.lower()).encode("ascii","ignore").decode().replace(" ","")
def numbers(j):
    return np.array([float(r[j].replace(",",".")) for r in rows])
N,U,T,Y,K = map(numbers,[3,6,7,8,9])
region = np.array([r[2].strip() for r in rows])
use = np.array([r[0]!="2303501" for r in rows])
assert sum(use)==99
archive = source("res.zip",base+"Degree%20Distribution%20of%20Cities.zip/content",
                 "df17f2a54d6176e490a03657c216211988974c7147f1f6da051e18a76d3ae9ce")
z = zipfile.ZipFile(io.BytesIO(archive))
files = {norm(f[:-4]).replace('bernado','bernardo'):f for f in z.namelist() if f.endswith(".csv")}
assert len(files)==100 and set(files)=={norm(r[1]) for r in rows}
def features(row):
    name = files[norm(row[1])]
    k,w = np.asarray(list(csv.reader(z.read(name).decode("utf-8-sig").splitlines()))[1:],dtype=float).T
    assert k.min()>=0 and w.min()>=0
    avg = lambda a: a@w/w.sum()
    return [w.sum(),avg(k),avg(np.log1p(k)),avg(k*(k-1)/2),
            *[avg(np.minimum(k,cap)) for cap in [3,5,10,20]]]
users,D,L,P,C3,C5,C10,C20 = np.asarray(list(map(features,rows))).T
for r,u,v,k,m in zip(rows,users,U,D,K):
    if u!=v or abs(k-m)>.02:
        print(r[1],u,v,k,m)
print("cities, hist users, population",sum(use),users[use].sum(),N[use].sum())
# The output exponent of each response curve uses no GDP measurements.
names = ["GDP","degree","log1p","pairs","cap3","cap5","cap10","cap20","trips","K","thinned","coverage proxy"]
F = np.column_stack([Y/N,D,L,P,C3,C5,C10,C20,T/U,K,D/(U/N),U/N])
x = np.log(N)
def stats(idx):
    xx = x[idx]-x[idx].mean()
    values = np.log(F[idx])
    slope = xx@values/(xx@xx)
    e = values-values.mean(axis=0)-np.outer(xx,slope)
    partial = e[:,0]@e[:,1:]/(e[:,1:]**2).sum(0)
    d = D[idx]
    a = d.mean()
    mul = np.divide(np.log(d/a),d-a,out=np.full_like(d,1/a),where=d!=a)
    cs = F[idx,4:8]
    low = xx@(mul[:,None]*(cs-cs.mean(axis=0)))/(xx@xx)
    high = slope[1]-low
    return np.r_[slope+1,slope[1:]-slope[0],partial,low,high]

ix = np.flatnonzero(use)
v = stats(ix)
print("all 100",stats(np.arange(100))[:12])
print("remove top 2",stats(ix[np.argsort(N[ix])[:-2]])[:12])
print("aggregate proxies",stats(ix)[:12])
rng = np.random.default_rng(6118)
b = np.array([stats(i) for i in rng.choice(ix,(10000,len(ix)))])
outputs = np.c_[v,np.quantile(b,[.025,.975],axis=0).T]
labels = names+["gap "+s for s in names[1:]]+["partial "+s for s in names[1:]]+["low "+s for s in names[4:8]]+["high "+s for s in names[4:8]]
for s,r in zip(labels,outputs):
    print(s, " ".join(f"{t:.5f}" for t in r))
np.testing.assert_allclose(outputs[-4:,0]+outputs[-8:-4,0],v[1]-1)
# Predict held-out GDP per capita with a single level fit on other regions.
g = np.log(F[:,0])
model = np.c_[np.zeros(len(g)),np.log(F[:,1:])]
pred = np.zeros_like(model)
for reg in np.unique(region):
    train = use & (region!=reg)
    test = use & (region==reg)
    pred[test] = model[test]+(g[train,None]-model[train]).mean(axis=0)
    pred[test,0] = np.polyval(np.polyfit(x[train],g[train],1),x[test])
print("region CV log RMSE",dict(zip(["free population"]+names[1:],
    np.sqrt(((pred[use]-g[use,None])**2).mean(axis=0)).round(5).tolist())))
# Direct independent check of the most important slopes.
np.testing.assert_allclose(np.linalg.lstsq(np.c_[np.ones(len(ix)),x[ix]],np.log(N[ix,None]*F[ix]),rcond=None)[0][1],v[:len(names)])
# Identified exponent family under a power sensitivity law for coverage.
print("coverage h giving the GDP slope (descriptive)",v[12]/(v[11]-1))
print("tail fractions")
for j in range(4):
    print(labels[-4+j],v[-4+j]/(v[1]-1),
          np.quantile(b[:,b.shape[1]-4+j]/(b[:,1]-1),[.025,.975]))

print("independent direct moment bound check")
for cap,C in [(3,C3),(5,C5),(10,C10),(20,C20)]:
    assert np.all(C<=D) and np.all(C<=cap+1e-10)
    h = D[ix]-C[ix]
    print(cap, np.mean(h/D[ix]),np.mean(C[ix]))
print("range kmin",np.unique([int(z.read(f).decode("utf-8-sig").splitlines()[1].split(",")[0]) for f in z.namelist()]))

states = np.array([r[0][:2] for r in rows])
groups = [ix[states[ix]==s] for s in np.unique(states[ix])]
draws = rng.integers(len(groups),size=(5000,len(groups)))
bs = np.array([stats(np.concatenate([groups[j] for j in js])) for js in draws])
for lab,ci in zip(labels[:23],np.quantile(bs,[.025,.975],axis=0).T[:23]):
    print("state",lab,ci.round(5))

naive=np.zeros_like(g)
for reg in np.unique(region):
    naive[region==reg]=g[use & (region!=reg)].mean()
print('constant mean gap and CI, region CV',1-v[0],np.quantile(1-b[:,0],[.025,.975]),np.mean((naive[use]-g[use])**2)**.5)
for h in [0.,.4,1.]:
    adjusted=v[3]-2*h*(v[11]-1)
    yy=np.log(N[ix]*P[ix]/(U[ix]/N[ix])**(2*h))
    np.testing.assert_allclose(np.polyfit(x[ix],yy,1)[0],adjusted)
    print('pair h, slope, gap interval',h,adjusted,np.quantile(b[:,3]-b[:,0]-2*h*(b[:,11]-1),[.025,.975]))
print('pair h matching observed GDP slope',(v[3]-v[0])/(2*(v[11]-1)))
