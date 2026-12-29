"""Reconstruct the fixed-residence commuting experiment from public aggregate data."""
import numpy as np
from scipy import stats
from pathlib import Path
import subprocess, csv, hashlib, zipfile, xlrd
import xml.etree.ElementTree as et
def fetch(f,url,expected):
    p=Path(f)
    if not p.exists():
        b=subprocess.check_output(['curl','-fsSL','--retry','3','--max-time','150',url])
        if hashlib.sha256(b).hexdigest()!=expected:
            raise ValueError("Check vintage for "+f)
        p.write_bytes(b)
    assert hashlib.sha256(p.read_bytes()).hexdigest()==expected
fetch('uk.xlsx','https://data.london.gov.uk/download/29jjq/04761f51-f805-4153-8570-b559a745c960/place-residence-place-work-local-authorities-uk-2011.xlsx',
      '09c3ccf3ecfcb151261a6f232320589a61f5b5c0f9928912263b4da3d2c9f70e')
fetch('gva.xls','https://www.ons.gov.uk/file?uri=/economy/grossvalueaddedgva/datasets/regionalgvaibylocalauthorityintheuk/1997to2015/regionalgvaibylainuk.xls',
      'bf3f8e7931bd775c42695711187ef6f4019f99a52f2a158be10f830f7fc8b787')
z=zipfile.ZipFile('uk.xlsx')
ss=[''.join(s.itertext()) for s in et.fromstring(z.read('xl/sharedStrings.xml'))]
sheet=et.fromstring(z.read('xl/worksheets/sheet3.xml')).find('{*}sheetData')
def cell(c):
    v=c.findtext('{*}v')
    return ss[int(v)] if c.get('t')=='s' else v
def clean(s):
    return ''.join(c for c in s.lower().replace('&','and') if c.isalpha())
names=[cell(row[1]) for row in sheet[3:407]]
regs=[cell(row[2]) for row in sheet[3:407]]
assert names==[cell(c) for c in sheet[1][3:407]]
W=np.array([[int(cell(c)) for c in row[3:411]] for row in sheet[3:407]])
np.testing.assert_array_equal(W.sum(1),[int(cell(row[411])) for row in sheet[3:407]])
GB=np.flatnonzero(np.array(regs)!="Northern Ireland")
assert len(GB)==378
book=xlrd.open_workbook("gva.xls")
def extract(label):
    s=book.sheet_by_name(label)
    assert s.cell_value(2,19)==2011
    keys=[clean(s.cell_value(r,2)) for r in range(3,394)]
    d={k:s.cell_value(r,19) for r,k in enumerate(keys,3) if k}
    d["thevaleofglamorgan"]=d.pop("valeofglamorgan")
    d["eileansiar"]=d.pop("naheileanansiar")
    for a,b in [('westminster','cityoflondon'),('cornwall','islesofscilly')]:
        d[a+b]=d.pop(a)+d.pop(b)
    keys=[clean(names[i]) for i in GB]
    assert len(set(keys))==len(GB)
    return np.array([d[k] for k in keys],float)
N=extract("Population")
Y=extract("Total GVA")
assert np.all((Y>0)&(N>0))
names=np.array(names)[GB]
regions=np.array(regs)[GB]
# Retain work by NI residents in GB in both states. Only GB-to-GB links change.
F=W[np.ix_(GB,GB)].astype(float)
home=W[GB,404]
mobile=W[GB,406]
outside=W[:,GB].sum(0)-F.sum(0)
print("districts,total N,GVA",len(N),sum(N),sum(Y))
print("UK workers",W.sum(),"in GB network",F.sum(),"cross",F.sum()-F.trace())
print("home,mobile,NI to GB",home.sum(),mobile.sum(),outside.sum())
print("London merge",names[31],N[31],Y[31])
def labor(mobile_weight=1):
    a=home+mobile_weight*mobile+outside
    return F.sum(0)+a,F.sum(1)+a
L,R=labor()
assert sum(L)==sum(R) and min(L)>0 and min(R)>0 and min(F.diagonal())>0 and min(home)>0

from scipy.optimize import brentq
alpha=.610124766826630  # UK 2011, PWT via FRED LABSHPGBA156NRUG
delta=.04              # DfT average agglomeration elasticity benchmark
ratio=R/L
Y2=Y*ratio**(alpha+delta)
# PPML on output per resident with a log population covariate.
def fit(n,y,groups,percap=True):
    x=np.log(n)
    x=x-x.mean()
    b=y/n if percap else y
    target=x@b/b.sum()
    def profile(t):
        w=np.exp(t*x)
        return x@w/w.sum()-target
    t=brentq(profile,-8,8)
    h=np.exp(t*x)
    mu=h*b.sum()/h.sum()
    X=np.c_[np.ones(len(x)),x]
    A=np.linalg.inv(X.T@(mu[:,None]*X))
    infl=((b-mu)[:,None]*X)@A.T
    t+=float(percap)
    e=np.log(b/mu)
    assert abs((b-mu)@x)<1e-7*b.sum()
    return t,e,infl[:,1],mu*(n if percap else 1.)
def err(v,groups):
    n=len(v)
    u=np.unique(groups)
    hc=np.linalg.norm(v)*np.sqrt(n/(n-2))*stats.t.ppf(.975,n-2)
    if len(u)<2:
        return hc,float("nan")
    w=np.array([v[groups==g].sum() for g in u])
    g=len(w)
    return hc,np.linalg.norm(w)*np.sqrt(g*(n-1)/(g-1)/(n-2))*stats.t.ppf(.975,g-1)
def compare(i,lab):
    n,y,z,g=N[i],Y[i],Y2[i],regions[i]
    t,e,v,mu=fit(n,y,g)
    u,d,w,cf=fit(n,z,g)
    h,c=err(v,g)
    j,k=err(w-v,g)
    rmd=np.sqrt(np.mean((d-e)**2))
    t2=fit(n,y,g,False)[0]
    u2=fit(n,z,g,False)[0]
    sensitivity=[]
    for p in [alpha,.5,1.04]:
        sensitivity.append(fit(n,y*ratio[i]**p,g)[0]-t)
    l0,r0=labor(0)
    sensitivity.append(fit(n,y*(r0[i]/l0[i])**(alpha+delta),g)[0]-t)
    print(lab,len(n),"base cf gap hc cl hc-gap cl-gap rms PPMLgap alpha .50 1.04 no-mobile",
          " ".join("%.5f"%f for f in [t,u,u-t,h,c,j,k,rmd,u2-t2]+sensitivity))
    if lab=="GB":
        with open("districts.csv","w",encoding="utf8",newline="") as f:
            out=csv.writer(f)
            out.writerow(["district","region","population","baseline_GVA_million","observed_labor","local_labor","local_GVA_million","base_log_residual","local_log_residual","change"])
            out.writerows(zip(names,regions,N,Y,L,R,Y2,e,d,d-e))
        for j in np.r_[np.argsort(d-e)[:3],np.argsort(d-e)[-3:]]:
            print(names[j],n[j],L[j],R[j],y[j],z[j],e[j],d[j],d[j]-e[j])
for lab,i in [
    ("GB",N>0),("GB50+",N>=50000),("GB100+",N>=100000),
    ("GB200+",N>=200000),("GB<100",N<100000),("GB100-200",(N>=100000)&(N<200000)),
    ("outside London",regions!="London"),("England",~np.isin(regions,["Scotland","Wales"])),
    ("London",regions=="London"),("Scotland",regions=="Scotland"),("Wales",regions=="Wales")]:
    compare(i,lab)

for g in np.unique(regions):
    if g not in ["Scotland","Wales","London"]:
        compare(regions==g,g)
for lab,mask in [("GB",N>0),("outside London",regions!="London"),("under100",N<100000),("100to200",(N>=100000)&(N<200000)),("over200",N>=200000)]:
    n=N[mask]
    G=regions[mask]
    t,e,v,mu=fit(n,Y[mask],G)
    u,d,w,cf=fit(n,Y2[mask],G)
    x=np.log(n)
    X=np.c_[np.ones(len(n)),x-x.mean()]
    b=Y[mask]/n
    h=mu/n
    D=np.linalg.inv(X.T@(h[:,None]*X))@X.T
    matrix=(X@D)*(b-h)[None,:]
    se=np.linalg.norm(matrix,axis=1)*np.sqrt(len(n)/(len(n)-2))
    thresh=stats.t.ppf(.975,len(n)-2)*se
    print("exceed log fit",lab,sum(abs(d-e)>thresh),"of",len(n))
    if lab=="GB":
        np.testing.assert_allclose(v,((b-h)[None,:]*D)[1])
        for i in np.argsort(abs(d-e))[-3:]:
            print("log mean halfwidth",names[i],thresh[i])
        # Endogenous destination choice. Full removal sets the off-diagonal weight to zero.
        for eta in [0.5,1,3]:
            wage=alpha*Y/L
            balances=F/wage[None,:]**eta
            for s,ell in [(1,L),(0,R)]:
                q=balances*(wage*(ell/L)**(alpha+delta-1))[None,:]**eta
                if s==0:
                    q=np.diag(q.diagonal())
                q=q/q.sum(1)[:,None]
                np.testing.assert_allclose((F.sum(1)@q)+home+mobile+outside,ell,rtol=1e-10)

# Sensitivity of the conditional mean and a distinct geometric-mean estimand.
for label,i in [('all',N>0),('outside London',regions!='London'),('London',regions=='London'),
                ('outside London <100', (regions!='London')&(N<100000)),
                ('outside London 100-200',(regions!='London')&(N>=100000)&(N<200000)),
                ('outside London 200+', (regions!='London')&(N>=200000)),
                ('under100',N<100000),('100to200',(N>=100000)&(N<200000)),('over200',N>=200000)]:
    x=np.log(N[i])
    g=regions[i]
    X=np.c_[np.ones(len(x)),x-x.mean()]
    D=np.linalg.inv(X.T@X)@X.T
    z=np.log(Y[i])
    t=D@z
    u=D@np.log(Y2[i])
    v=D[1]*(z-X@t)
    print('log OLS',label,len(x),'base cf gap hc cl',*(round(j,6) for j in [t[1],u[1],u[1]-t[1],*err(v,g)]))
    if 'outside London ' in label:
        compare(i,label)
