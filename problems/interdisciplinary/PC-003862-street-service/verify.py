"""Reconstruct the multi-system service length comparison from Harvard Dataverse."""
import csv,hashlib,subprocess
from pathlib import Path
import numpy as np
from scipy.stats import t as student
from collections import defaultdict
f=Path("11058506")
if not f.exists():
    subprocess.run(["curl","-fsSL","--retry","3","--max-time","180","https://dataverse.harvard.edu/api/access/datafile/11058506","-o",str(f)],check=True)
assert hashlib.sha256(f.read_bytes()).hexdigest()=='7ec636c8722b54586067bfd7f71032804fa1743daaacd12ad08fc449e399d9c7'
data=list(csv.DictReader(f.open(encoding='utf8'),delimiter='\t'))
assert len(data)==len(set(r['uc_id'] for r in data))==10351
systems=defaultdict(list)
for row in data:
    if int(row['resident_pop'])>=100000:
        systems[row['country_iso']].append([float(row[k]) for k in ['resident_pop','area_km2','built_up_area_m2','length_total','intersect_count_clean_topo']])
systems={c:np.array(a) for c,a in systems.items() if len(a)>=100}
assert all(np.min(a)>0 for a in systems.values())
names=['resident','footprint','coverage','5/6','built-only','built-resident','linear','node-diagnostic']
def analyze(a):
    x,A,B,L,M=np.log(a).T
    n=len(x)
    p=np.c_[(x+A)/2,(B+A)/2,A,5*x/6,B,(B+x)/2,x,(A+M)/2]
    # OLS slopes and leave-one-out jackknife covariance.
    x=x-x.mean()
    Z=np.c_[A,B,L,p,L[:,None]-p]
    Z-=Z.mean(0)
    beta=x@Z/(x@x)
    dif=Z-x[:,None]*beta
    D=x/(x@x)
    h=1/n+D*x
    loo=beta-D[:,None]*dif/(1-h[:,None])
    # independent direct refit check on a deleted city
    np.testing.assert_allclose(loo[0],np.linalg.lstsq(np.c_[np.ones(n-1),x[1:]],Z[1:],rcond=None)[0][1],atol=1e-11)
    V=(loo-loo.mean(0)).T@(loo-loo.mean(0))*(n-1)/n
    se=np.sqrt(V.diagonal())
    errors=(L[:,None]-p)
    errors=(errors-errors.mean(0))*n/(n-1)
    mse=np.mean(errors**2,axis=0)
    return beta,se,mse,loo
def report(codes,cut=100000,cap=np.inf,show=False):
    slopes=[];stderrs=[];mses=[];ns=[]
    for c in codes:
        a=systems[c]
        a=a[(a[:,0]>=cut)&(a[:,0]<cap)]
        b,s,m,loo=analyze(a)
        slopes.append(b);stderrs.append(s);mses.append(m);ns.append(len(a))
        if show:
            print(c,len(a),*(f'{v:.4f}' for v in [*b[:3],*b[3:6],b[11],s[11]*student.ppf(.975,len(a)-1),b[12],s[12]*student.ppf(.975,len(a)-1),b[15],s[15]*student.ppf(.975,len(a)-1),2*b[10]-b[0],b[18],s[18]*student.ppf(.975,len(a)-1)]))
    slopes=np.array(slopes);se=np.array(stderrs)
    crit=student.ppf(.975,np.array(ns)-1)
    adj=student.ppf(1-.025/(len(ns)*len(names)),np.array(ns)-1)
    print('range',cut,cap,len(codes),sum(ns))
    for j,label in enumerate(names):
        gap=slopes[:,11+j]
        g=gap-gap.mean()
        err=se[:,11+j]
        assert np.allclose(gap,slopes[:,2]-slopes[:,3+j])
        print(label,*(f'{v:.4f}' for v in [gap.mean(),np.sqrt(np.mean(gap**2)),np.sqrt(np.mean(g**2)),np.sqrt(np.array(mses)[:,j].mean())]),sum(abs(gap)<=crit*err),sum(abs(gap)<=adj*err))
    if show:
        for c in ['CHN','USA','IND','BRA','MEX']:
            i=codes.index(c)
            print(c,'compatible',*[names[j] for j in range(len(names)) if abs(slopes[i,11+j])<=crit[i]*se[i,11+j]])
        for c,d in [('CHN','USA'),('IND','USA'),('CHN','IND'),('BRA','MEX')]:
            i=codes.index(c);j=codes.index(d)
            print(c,d,'contrast L,r,f,A,dr,df,db,dn,drSE,dfSE,dbSE,dnSE',*(round(float(k),5) for k in [*(slopes[i]-slopes[j])[[2,3,4,5,11,12,15,18]],*np.hypot(se[i],se[j])[[11,12,15,18]]]))
codes=sorted(systems)
report(codes,show=True)
report(codes,cap=1000000)
report(codes,cut=200000)
for omit in ('CHN','IND'):
    report([c for c in codes if c!=omit])
