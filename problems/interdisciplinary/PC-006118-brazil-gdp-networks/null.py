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

ix=np.flatnonzero(use)
x,g=np.log(N),np.log(Y/N)
naive=np.zeros_like(g)
for reg in np.unique(region):naive[region==reg]=g[use & (region!=reg)].mean()
def slope(x,y):
    a=x-x.mean(-1,keepdims=True)
    return (a*y).sum(-1)/(a*a).sum(-1)
boot=np.random.default_rng(6118).choice(ix,(10000,len(ix)))
print('null gap, interval, loss',-slope(x[ix],g[ix]),np.quantile(-slope(x[boot],g[boot]),[.025,.975]),np.mean((naive[use]-g[use])**2)**.5)
p=slope(x[ix],np.log(U[ix]/N[ix]))
print('p, pair slope h=1, h=.4, h matching GDP (from tabulated pair slope)',p,1.35449-2*p,1.35449-.8*p,(.35449-slope(x[ix],g[ix]))/(2*p))
