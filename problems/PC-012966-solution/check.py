# SPDX-License-Identifier: Apache-2.0
"""Deterministic three-fold experiment. A ranks, B estimates, C tests."""
import numpy as np
from scipy.optimize import minimize, minimize_scalar, brentq
from scipy.special import softmax,logsumexp
import base64,zlib,hashlib
from pathlib import Path

raw=zlib.decompress(base64.decodebytes(Path("features.txt").read_bytes()))
mat=np.frombuffer(raw,dtype='<u2').reshape(6,-1).T.astype('<u4')
mat[:,0]=mat[:,0].cumsum()
assert hashlib.sha256(mat.tobytes()).hexdigest()=='0728a2a5665a13aac77139fd02f98ce727529146d3c2e7937ecf3ed715f7185a'
w,c,s,A,B,C=mat.astype(int).T
names="DT IN MD NN VBN VBZ REST".split()
def norm(x):
    return x/x.sum()
def fit(X,y):
    if len(y)==1 or y.sum()==0:return np.ones(len(y))/len(y)
    y=norm(y)
    def loss(z):
        a=X @ z
        return logsumexp(-a)+y @ a, X.T @ (y-softmax(-a))
    ans=minimize(loss,np.ones(X.shape[1]),method="L-BFGS-B",jac=True,
                bounds=[(0,60)]*X.shape[1],options={"ftol":1.e-13,"gtol":1.e-9})
    assert ans.success or np.linalg.norm(ans.jac)<1.e-6
    return softmax(-X @ ans.x)
def within(y,kind):
    r=np.arange(len(y))
    if kind=='uniform' or len(y)==1:return norm(np.ones(len(y)))
    if kind=='closed':return fit(r[:,None],y)
    t=np.log1p(r)
    z=t*t/(2*t[-1])
    return fit(np.c_[t-z,z],y)
def zm(y):
    y=norm(y)
    def solve(v,get=False):
        b=np.expm1(v)
        X=np.log1p(np.arange(len(y))/(1+b))
        def grad(a):return X @ (y-softmax(-a*X))
        a=0 if grad(0)>=0 else (500 if grad(500)<=0 else brentq(grad,0.,500.))
        if get:return a,b,softmax(-a*X)
        return logsumexp(-a*X)+a*(X @ y)
    grid=np.linspace(np.log(.05),np.log(101.),19)
    j=np.argmin([solve(v) for v in grid])
    lo=grid[max(0,j-1)]
    hi=grid[min(len(grid)-1,j+1)]
    v=minimize_scalar(solve,bounds=(lo,hi),method='bounded',options={'xatol':1.e-8}).x
    return solve(min([lo,hi,v],key=solve),True)
def kind(i,j):
    if j==9:return "uniform"
    if i in (0,2) or (i==1 and j==0) or (i in (4,5) and j==1):return "closed"
    return "open"
def tv(p,q):return .5*np.abs(p-q).sum()
def bins(y):
    return np.bincount(np.floor(np.log2(np.arange(1,len(y)+1))).astype(int),weights=y)
def gain(obs,p,z):
    return obs @ np.log2(p/z)
def aggregate(key,weights):
    return np.bincount(key,weights=weights,minlength=int(w.max())+1)
def order(x):
    return np.argsort(-x,kind="stable")[:np.count_nonzero(x)]
def desc(v):return np.sort(v)[::-1]
def fmt(v):
    return ' '.join(f'{x:.5g}' for x in v)
def slope(v,l,h):
    if np.any(v[l-1:h]==0):return np.nan
    a=np.arange(l,h+1)
    return -np.polyfit(np.log(a),np.log(v[l-1:h]),1)[0]
def metrics(v):
    return fmt([slope(v,10,1000),sum(v[:10]),sum(v[:100]),sum(v[:1000])])
def experiment(B,C):
    K=A>0
    weights=norm(np.bincount(c[K],weights=B[K]))
    total=np.zeros(len(A))
    print('A B C totals',A.sum(),B.sum(),C.sum(),'retained B C',B[K].sum(),C[K].sum())
    for i,name in enumerate(names):
        I=(c==i)&K
        slots=np.unique(s[I])
        masses=norm(np.array([B[I&(s==j)].sum()+.5 for j in slots]))
        for j,mass in zip(slots,masses):
            u=np.nonzero(I&(s==j))[0]
            u=u[np.argsort(-A[u],kind='stable')]
            total[u]=weights[i]*mass*within(B[u],kind(i,j))
        idx=order(aggregate(w[I],A[I]))
        def merge(y):return norm(aggregate(w[I],y[I])[idx])
        p=merge(total)
        y=merge(B)
        v=merge(C)
        a,b,z=zm(y)
        # Effective ZM parameters of the generative law, in frozen dictionary order.
        a2,b2,_=zm(p)
        print(name,len(idx),fmt([C[I].sum()/C[c==i].sum(),weights[i],a,b,a2,b2,tv(bins(v),bins(z)),
                   tv(bins(v),bins(p)),gain(v,p,z)]))
        print('  slot masses',fmt(masses))
        for label,vals in [('model',p),('test',v),('single',z)]:
            print(label,fmt(vals[:(20 if i in (0,2) else 5)]))
        if i==6:print('REST alone sorted model, sorted C',metrics(desc(p)),metrics(desc(v)))
        if i in (0,2,5):
            print('pred and observed mass in frozen rank bands:')
            for l,h in ([(1,3),(4,13),(14,15),(16,len(v))] if i==0 else
                         [(1,9),(10,13),(14,len(v))] if i==2 else [(1,3)]):
                print('   ',l,h,fmt([r[l-1:h].sum() for r in (p,v,z)]))
        if i==5:
            use=I&(s==0)
            j=order(aggregate(w[use],A[use]))[:3]
            print('VBZ lexical top3',aggregate(w[use],total[use])[j].sum()/total[use].sum(),
                       aggregate(w[use],C[use])[j].sum()/C[use].sum())
    assert abs(1-total.sum())<1.e-13
    idx=order(aggregate(w[K],A[K]))
    p=aggregate(w,total)[idx]
    v=norm(aggregate(w[K],C[K])[idx])
    allobs=norm(aggregate(w,C))
    baseline=zm(norm(aggregate(w[K],B[K])[idx]))[2]
    only=c<6
    print('Six classes alone',metrics(desc(norm(aggregate(w[only],total[only])))))
    print('Pooled vocabulary',len(idx),'joint coverage',C[K].sum()/C.sum())
    print('pooled binned TV model, single, gain',tv(bins(v),bins(p)),tv(bins(v),bins(baseline)),gain(v,p,baseline))
    for name,V in [('model',p),('test',v),('sorted model',desc(p)),('sorted test',desc(v)),
       ('all sorted C',desc(allobs)),('no merging',desc(total))]:
        print(name,'slope and first 10/100/1000 masses',metrics(V))
    for a,b in [(1,10),(11,100),(101,1000),(1001,len(idx))]:
        core=np.isin(w,idx[a-1:b])
        print(a,b,'predicted shares',fmt(norm(np.bincount(c[core],weights=total[core],minlength=7))))

for tag,fit_counts,test_counts in [('B trains',B,C),('C trains',C,B)]:
    print(tag)
    experiment(fit_counts,test_counts)
