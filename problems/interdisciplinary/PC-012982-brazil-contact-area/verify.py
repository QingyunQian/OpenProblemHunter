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
import xml.etree.ElementTree as ET
url = "https://geoftp.ibge.gov.br/organizacao_do_territorio/tipologias_do_territorio/areas_urbanizadas_do_brasil/2019/Tabelas/areas_por_recorte_territorial_2019.xlsx"
data = source("areas_por_recorte_territorial_2019.xlsx",url,
              "181df8449d364e1be631e116b8c5572656740e5b54700e9a8ba3654d4111c956")
z = zipfile.ZipFile(io.BytesIO(data))
assert ET.fromstring(z.read("xl/workbook.xml")).find("{*}sheets")[2].get("name")=="MUNICIPIOS_2021"
ss = ["".join(s.itertext()) for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]
areas = {}
for r in ET.fromstring(z.read("xl/worksheets/sheet3.xml")).find("{*}sheetData")[3:]:
    c = {s.get("r")[0]:s.findtext("{*}v") if s.get("t")!="s" else ss[int(s.findtext("{*}v"))] for s in r}
    if c.get("A") in set(row[0] for row in rows):
        assert c["A"] not in areas
        areas[c["A"]] = c["B"],float(c["E"]),float(c["C"]),float(c["D"])
for row in rows:
    if norm(row[1])!=norm(areas[row[0]][0]):
        print("Check name",row[:2],areas[row[0]][0])
A,dense,other = np.array([areas[row[0]][1:] for row in rows]).T
print("area check",np.max(abs(A-dense-other)))
idx = np.flatnonzero(use)
print("matches",len(areas),"kept",len(idx), "range",A[idx].min(),A[idx].max(),K[idx].min(),K[idx].max())
reg = (region[:,None]==np.unique(region)[1:]).astype(float)
x,y,a = np.log(N),np.log(K),np.log(A)
w = np.log(U/N)
def ols(X,b):
    return np.linalg.lstsq(X,b,rcond=None)[0]
def stats(i):
    X = np.c_[np.ones(len(i)),x[i]]
    b = ols(X,a[i])[1]
    m = np.average(K[i],weights=N[i])
    g = K[i].mean()
    def coef(aa,*t):
        return ols(np.column_stack([X,aa[i]]+[u[i] for u in t]),y[i])[2]
    return np.array([b,coef(a),m,m*(1-b)-1,g,g*(1-b)-1,coef(np.log(dense)),
                     coef(a,reg),coef(a,x*x),coef(a,reg,w),ols(X,y[i])[1],coef(np.log(numbers(10)))])
v = stats(idx)
print("base",v,1/(1-v[0]),"all",stats(np.arange(100)))
X = np.c_[np.ones(len(idx)),x[idx]]
r = a[idx]-X@ols(X,a[idx])
np.testing.assert_allclose(r@y[idx]/(r@r),v[1])
print("sd residual area",np.std(r))
print("no top2",stats(idx[np.argsort(N[idx])[:-2]]))
loo = np.array([stats(idx[idx!=j]) for j in idx])
print("leave one out",loo.min(0),loo.max(0))
rng = np.random.default_rng(12982)
def report(I,tag):
    b = np.array([stats(i) for i in I])
    print(tag,"fraction beta>=1",np.mean(b[:,0]>=1))
    for label,row in zip(["beta","elasticity","person K","person moment","city K","city moment","dense","regions","quadratic","regions and U/N","size slope","admin"],np.c_[v,np.quantile(b,[.025,.975],axis=0).T]):
        print(label," ".join("%.5f"%t for t in row))
report(rng.choice(idx,size=(5000,len(idx))),"cities")
states = np.array([r[0][:2] for r in rows])
unique = np.unique(states[idx])
print("state count",len(unique))
groups = [idx[states[idx]==s] for s in unique]
report((np.concatenate([groups[j] for j in js]) for js in rng.integers(len(unique),size=(5000,len(unique)))),"states")
# Analytic heteroscedastic and state-clustered intervals, plus a restricted wild check.
from scipy.stats import t
def audit(*extras):
    Z = np.column_stack([X]+[v[idx] for v in extras])
    H = np.column_stack([Z,a[idx]])
    n,p = H.shape
    R = np.linalg.pinv(H)
    g = R@y[idx]
    e = y[idx]-H@g
    lever = (R.T*H).sum(axis=1)
    cov3 = np.linalg.norm(R[-1]*e/(1-lever))
    J = np.array([states[idx]==s for s in unique],float)
    nc = len(J)
    factor = np.sqrt(nc/(nc-1)*(n-1)/(n-p))
    def crse(E):
        return factor*np.linalg.norm((J*R[-1])@E,axis=0)
    S = crse(e)
    base = Z@ols(Z,y[idx])
    W = rng.choice([-1.,1.],size=(nc,9999))
    Ystar = base[:,None]+(y[idx]-base)[:,None]*(J.T@W)
    G = R@Ystar
    Tstar = G[-1]/crse(Ystar-H@G)
    pval = (1+np.sum(abs(Tstar)>=abs(g[-1]/S)))/10000
    print("HC3",g[-1]+np.array([-1,1])*t.ppf(.975,n-p)*cov3,
          "CR1",g[-1]+np.array([-1,1])*t.ppf(.975,nc-1)*S,
          "wild p",pval, "max leverage",lever.max())
audit()
audit(reg,w)
# Local differences for population-matched pairs, descriptive only.
I,J = np.triu_indices(len(idx),1)
I,J = idx[I],idx[J]
for tol in [1.025,1.05,1.1]:
    m = abs(x[I]-x[J])<=np.log(tol)
    data = np.c_[x,a,y]
    diff = data[I[m]]-data[J[m]]
    print("matched",tol,len(diff),ols(diff[:,:2],diff[:,2]))
print("change doubling",2**v[1]-1)
print("scale for level agreement",1/((1-v[0])*v[2]))
print("code and name checks")
assert all(norm(r[1])==norm(areas[r[0]][0]) for r in rows)
np.testing.assert_allclose(A,dense+other)
assert len(areas)==100

print('range U/N',np.exp(w[idx]).min(),np.exp(w[idx]).max())
for h in [0.,.5,1.]:
    alt=y[idx]-h*w[idx]
    # Frisch-Waugh-Lovell check against a direct three-column fit.
    slope=ols(X,alt)[1]
    areacoef=r@alt/(r@r)
    assert abs(areacoef-ols(np.c_[X,a[idx]],alt)[-1])<1.e-10
    print('h, weighted level, size slope, area slope',h,np.average(np.exp(alt),weights=N[idx]),slope,areacoef)
print('h for flat size, h for flat area',ols(X,y[idx])[1]/ols(X,w[idx])[1],r@y[idx]/(r@w[idx]))
import sys
if "--map" not in sys.argv:
    sys.exit(0)

# Contemporaneous check using MapBiomas Brazil Collection 11.
import hashlib, io, subprocess, zipfile
from pathlib import Path
from html.parser import HTMLParser
from urllib.parse import urlencode,urlsplit
import xml.etree.ElementTree as ET
url = "https://drive.google.com/uc?id=1otOqymHuixvkRGVl65zTTNyfaHo46Gqk&export=download"
sha = "c223fd84dcdd21e49d651788ff5a726a7e3aa04d2eab730e99407dd80a8d3e30"
def download(url):
    return subprocess.check_output(["curl","-fsSL","--retry","2","--max-time","180",
                                    "--max-filesize","95000000",url])
class Form(HTMLParser):
    def __init__(self):
        super().__init__()
        self.parms = {}
    def handle_starttag(self,tag,attrs):
        d = dict(attrs)
        if tag=="form":
            self.action = d["action"]
        if tag=="input" and d.get("type")=="hidden":
            self.parms[d["name"]]=d["value"]
path = Path("map.zip")
data = path.read_bytes() if path.exists() else download(url)
if not path.exists() and not data.startswith(b"PK"):
    f = Form()
    f.feed(data.decode())
    assert urlsplit(f.action).hostname=="drive.usercontent.google.com"
    data = download(f.action+"?"+urlencode(f.parms))
if hashlib.sha256(data).hexdigest()!=sha:
    raise ValueError("Check MapBiomas Collection 11 release or save the indicated ZIP as map.zip")
if not path.exists():
    path.write_bytes(data)
archive = zipfile.ZipFile(io.BytesIO(data))
book = zipfile.ZipFile(io.BytesIO(archive.read(archive.namelist()[0])))

shared = ["".join(s.itertext()) for s in ET.fromstring(book.read("xl/sharedStrings.xml"))]
assert ET.fromstring(book.read("xl/workbook.xml")).find("{*}sheets")[1].get("name")=="COVERAGE_11"
def value(c):
    val = c.findtext("{*}v")
    return shared[int(val)] if c.get("t")=="s" else val
mb = {r[0]:np.zeros(3) for r in rows}
years = [2010,2013,2019]
for _,r in ET.iterparse(book.open("xl/worksheets/sheet2.xml"),events=["end"]):
    if not r.tag.endswith("}row"):
        continue
    if r.get("r")=="1":
        labels = [value(c) for c in r]
        assert labels[5]=="geocode" and labels[8]=="class"
        yearcols = [labels.index("y"+str(year)) for year in years]
    elif len(r)>8 and value(r[5]) in mb and value(r[8])=="24":
        assert "Urban" in value(r[13])
        mb[value(r[5])] += np.array([float(value(r[j])) for j in yearcols])/100
    r.clear()
Z = np.array([mb[r[0]] for r in rows])
assert np.all(Z>0)
for year,z in zip(years,Z.T):
    a = np.log(z)
    v = stats(idx)
    print("MapBiomas",year,"area range",z[idx].min(),z[idx].max())
    print("beta,theta,M,D,city mean,Dcity",v[:6],"predicted",1/(1-v[0]),"adjusted theta",v[9])
    if year==2013:
        rng = np.random.default_rng(12982)
        b = np.array([stats(i) for i in rng.choice(idx,size=(5000,len(idx)))])
        print("95% paired city interval for beta,theta,M,D,city mean,Dcity,adjusted theta")
        print(np.quantile(b[:,[0,1,2,3,4,5,9]],[.025,.975],axis=0))
        audit()
        audit(reg,w)
