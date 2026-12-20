import numpy as np
from scipy.optimize import linprog
import os,sys
rows=[]
keys=set()
for s in open('rows'):
    b,n,*rest=s.split()
    r=dict(zip(rest[::2],map(int,rest[1::2])))
    keys.update(r)
    rows.append((float(b),int(n),r))
keys=sorted(keys);print(len(rows),len(keys))
def table():
    a=np.zeros((len(rows),len(keys)+1))
    for i,(b,n,r) in enumerate(rows):
        for k,t in r.items():a[i,keys.index(k)]=-t
        if n>0:a[i,-1]=1
    return a,np.array([-b for b,n,_ in rows])
A,B=table()
c=np.zeros(A.shape[1]);c[-1]=-1
res=linprog(c,A,B,bounds=[(-1000,1000)]*len(c),method='highs')
print(res.message)
if res.success:
    print('margin',res.x[-1])
    for k,v in zip(keys,res.x):print(k,round(v,6))
    weights=-res.ineqlin.marginals
    for i in np.argsort(-weights)[:24]:
        if weights[i]>0:print('active',round(weights[i],5),rows[i])
    if res.x[-1]>.01:
        # minimize sum of absolute values for a readable proof
        b=B.copy()
        b[A[:,-1]>0]-=min(.035,res.x[-1]*.65)
        y=A[:,:-1];C=np.hstack([y,-y])
        sol=linprog(np.ones(C.shape[1]),C,b,method='highs')
        if sol.success:
            q=sol.x[:len(keys)]-sol.x[len(keys):]
            with open('weights.txt','w') as f:
                for k,v in zip(keys,q):
                    print(k,round(v,7),file=f)
            print('solution',dict(zip(keys,map(float,q))))
