# SPDX-License-Identifier: Apache-2.0
import csv
import numpy as np
def fmt(z):return ' '.join(f'{q:.6f}' for q in np.ravel(z))
def check(rows,coarse=False,exact=False,omit=False,other=False):
    rows=[r for r in rows if r["lon"]]
    print("geocoded",len(rows))
    if exact:rows=[r for r in rows if abs(float(r["populationRatio"])-1)<.005]
    if omit:rows=[r for r in rows if r["iso"]!="CHN"]
    iso=np.array([r['iso'] for r in rows])
    def col(q):return np.array([float(r[q]) for r in rows])
    lon=col('lon')
    use=np.zeros(len(rows),bool)
    train=use.copy()
    for a in sorted(set(iso)):
        inds=np.where(iso==a)[0]
        if len(inds)<30:continue
        use[inds]=True
        train[inds[np.argsort(lon[inds])[:int(.7*len(inds))]]]=True
    country=iso[use]
    code,ix=np.unique(country,return_inverse=True)
    fixed=np.eye(len(code))[ix]
    tr=train[use]
    te=~tr
    x=np.log(col('N')[use]/200000)
    y=np.log(col('Y')[use])
    r=np.log(col('m6' if coarse else 'm')[use])
    d=col('D6' if coarse else 'D')[use]
    if other:te,tr=tr,te
    print('groups, train, test',len(code),tr.sum(),te.sum(), 'quartiles of D',fmt(np.quantile(d[tr],[.25,.5,.75])))
    def fit(X,y):
        return np.linalg.lstsq(X[tr],y[tr],rcond=None)[0]
    E=[]
    for j,(X,bias) in enumerate([(np.c_[fixed,x],0*x),(np.c_[fixed,x,r],0*x),(np.c_[fixed,x,r,d],0*x),(np.c_[fixed,x,r,d,x*(d-np.mean(d[tr]))],0*x),(fixed,.75*x+.25*r-d)]):
        b=fit(X,y-bias)
        residual=y-bias-X @ b
        E.append(residual[te]**2)
        hess=np.linalg.inv(X[tr].T @ X[tr])
        score=fixed[tr].T @ (X[tr]*residual[tr,None])
        se=np.sqrt(np.diag(hess @ (score.T @ score) @ hess))
        print(j,fmt(b[len(code):]),'cluster se',fmt(se[len(code):]),'test rmse,mae',fmt([np.sqrt(E[-1].mean()),np.mean(abs(residual[te]))]))
        if j==2:
            slope=fit(np.c_[fixed,x],r)[-1],fit(np.c_[fixed,x],d)[-1]
            print('r, D vs x',fmt(slope),'mediated contributions',fmt(b[-2:]*slope))
            print('effect size',fmt([2**b[-2],np.exp(.05*b[-1])]))
    country_mse=np.stack([E @ fixed[te] for E in map(np.asarray,E)])
    weights=np.random.default_rng(501).multinomial(len(code),np.ones(len(code))/len(code),size=5000)
    for i,j in [(0,1),(1,2),(0,2),(2,3),(0,4)]:
        ratio=1.-(weights @ country_mse[j])/(weights @ country_mse[i])
        print(i,j,'MSE improvement, interval, positive groups',fmt([1.-sum(E[j])/sum(E[i]),*np.quantile(ratio,[.025,.975])]),sum(country_mse[j]<country_mse[i]))
with open('sample.csv') as f:rows=list(csv.DictReader(f))
for key in [{},{'coarse':True},{'omit':True},{'exact':True},{'other':True}]:
    print('sensitivity',key)
    check(rows,**key)
