import csv, numpy as np
from scipy import stats
from scipy.optimize import brentq
with open('districts.csv',encoding='utf8') as s:
    a=list(csv.reader(s))[1:]
reg=np.array([r[1] for r in a])
A=np.array([r[2:7] for r in a],float)
inL=reg=='London'
alpha=.610124766826630
delta=.04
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

def calc(X,g,post=False):
    n,y,L,R,v=X.T
    assert abs(L.sum()-R.sum()) < 1e-5
    z=v if post else y*(R/L)**(alpha+delta)
    t,e,c,_=fit(n,y,g)
    u,d,w,_=fit(n,z,g)
    print(len(g),'base cf gap HC1-base cl-base HC1-gap cl-gap',t,u,u-t,*err(c,g),*err(w-c,g))
    return t,u
def merge(X,g,rows):
    out=np.vstack((X[~rows],X[rows].sum(0)))
    np.testing.assert_allclose(out.sum(0),X.sum(0))
    return out,np.append(g[~rows],'London')
np.testing.assert_allclose(calc(A,reg),[1.15624,1.06957],atol=1.e-5)
X,g=merge(A,reg,inL)
print('merge before changing workplaces')
b,u=calc(X,g)
print('merge after changing workplaces')
b2,u2=calc(X,g,True)
assert b==b2 and abs(b-1.063)<.003 and u<b and u2<b
