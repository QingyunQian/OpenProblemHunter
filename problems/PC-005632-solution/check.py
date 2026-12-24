# SPDX-License-Identifier: Apache-2.0
"""Finite exact nullspace test. Physical alphabet 0 = -1, 1 = +1, 2 = spin zero."""
from itertools import product
from collections import defaultdict
from math import gcd
from functools import lru_cache

def normalize(row):
    row={i:x for i,x in row.items() if x}
    if not row:return row
    g=gcd(*row.values())
    if row[min(row)]<0:g=-g
    return {i:x//g for i,x in row.items()}

def insert(rows,w):
    w=normalize(w)
    while w:
        j=min(w)
        if j not in rows:
            rows[j]=w
            return
        z=rows[j]
        a,b=z[j],w[j]
        u={i:x*a for i,x in w.items()}
        for i,x in z.items():u[i]=u.get(i,0)-x*b
        w=normalize(u)

def kernel(rows,keys):
    from fractions import Fraction as F
    for k in keys:
        if k in rows:continue
        v={k:F(1)}
        for j,w in sorted(rows.items(),reverse=True):
            a=-sum(x*v.get(i,0) for i,x in w.items() if i!=j)
            if a:v[j]=F(a)/w[j]
        yield v

@lru_cache(None)
def table(R,parity,local):
    # local digits 0,1,2 are background, reversed stagger and zero.
    opts=[]
    for j,d in enumerate(local):
        s=(-1)**(parity+j)
        opts.append([(2,1)] if d==2 else [(0,1),(1,s*(2*d-1))])
    out=defaultdict(list)
    for col in product(*opts):
        b=tuple(x for x,_ in col)
        c=1
        for _,x in col:c*=x
        for a in product(range(3),repeat=R):
            change=a.count(1)-b.count(1)
            coeff=[]
            for j,z in enumerate(a):
                # twice the entries of the inverse basis change
                s=(-1)**(parity+j)
                coeff.append([[(0,1),(1,1)],[(0,-s),(1,s)],[(2,2)]][z])
            for y in product(*coeff):
                k=c
                for _,x in y:k*=x
                out[(change,tuple(d for d,_ in y))].append(((a,b),k))
    return out

def equations(N,r,R):
    res=defaultdict(lambda:defaultdict(int))
    pow3=[3**i for i in range(N)]
    for i in range(N):
        defect=[0]*N
        for j in range(r+1):defect[(i+j)%N]=2 if j in (0,r) else 1
        pat=sum(x*z for x,z in zip(defect,pow3))
        sign=(-1)**i
        for t in range(N):
            inds=[(t+j)%N for j in range(R)]
            place=[pow3[j] for j in inds]
            local=tuple(defect[j] for j in inds)
            rest=pat-sum(x*z for x,z in zip(local,place))
            for (delta,y),vals in table(R,t%2,local).items():
                output=rest+sum(x*z for x,z in zip(y,place))
                row=res[delta,output]
                for pair,c in vals:row[pair]+=sign*c
    return {normalize_tuple(row) for row in res.values()}-{()}

def normalize_tuple(row):
    return tuple(sorted(normalize(row).items()))

def classify(r,R,verbose=False,suite=None):
    rows=[{},{}]
    seen=set()
    alph=list(product(range(3),repeat=R))
    keys=[[(a,b) for a in alph for b in alph if a<b or (not k and a==b)] for k in range(2)]
    sizes=range(2*(r+R)+2,2*(r+R)+12,2) if not suite else suite
    for N in sizes:
        for f in sorted(equations(N,r,R)-seen):
            seen.add(f)
            for k in (0,1):
                w=defaultdict(int)
                for (a,b),c in f:
                    if a<b or (a==b and not k):w[a,b]+=c
                    elif a>b:w[b,a]+=(-1)**k*c
                insert(rows[k],w)
    ker=[list(kernel(rows[k],keys[k])) for k in (0,1)]
    for k in (0,1):
        assert len(ker[k])==len(keys[k])-len(rows[k])
        for v in ker[k]:
            for f in seen:
                assert sum(c*(v.get((a,b),0) if a<=b else (-1)**k*v.get((b,a),0))
                           for (a,b),c in f)==0
    raw=sum(map(len,ker))
    trivial=9**(R-1)-1
    quotient=raw-trivial+2
    print('R',R,'r',r,'N',min(sizes),'to',max(sizes),'annihilator real/imag',
          len(ker[0]),len(ker[1]),'parent quotient',quotient,flush=True)
    if verbose:
        for k in (0,1):
            for v in ker[k]:print('i^',k,v)
    return ker,seen
def quotient_basis(ker,R):
    # Densities expressed as (k,upper triangle). k=1 uses i times a real skew matrix.
    from math import lcm
    old=list(product(range(3),repeat=R-1))
    ans=[]
    for k in (0,1):
        null={}
        for a in old:
            for b in old:
                if a>b or (k and a==b):continue
                w=defaultdict(int)
                for j in range(3):
                    w[(j,)+a,(j,)+b]+=1
                    w[a+(j,),b+(j,)]-=1
                insert(null,w)
        for v in ker[k]:
            mult=lcm(*(c.denominator for c in v.values()))
            t={i:int(c*mult) for i,c in v.items()}
            count=len(null)
            insert(null,t)
            if count<len(null):ans.append((k,t))
    for s in (1,2):
        ans.append((0,{((s,)+a,(s,)+a):1 for a in old}))
    assert len(ans)==sum(map(len,ker))-(9**(R-1)-1)+2
    return ans

def test_short(eq):
    p=(0,1)
    q=(1,0)
    z=(2,2)
    span=[(0,{(z,z):1}),(0,{(p,p):1,(p,q):1,(q,q):1}),
          (0,{(p,z):1,(q,z):1}),(1,{(p,z):1,(q,z):1}),
          (0,{((s,2),(2,s)):1 for s in (0,1)})]
    for k,v in span:
        for f in eq:
            assert sum(c*(v.get((a,b),0) if a<=b else (-1)**k*v.get((b,a),0))
                       for (a,b),c in f)==0

def family(R):
    last=None
    for r in range(2,2*R+2):
        lo=2*(r+R)+2
        ker,eq=classify(r,R,suite=range(lo,lo+(6 if r>=2*R else 10),2))
        basis=quotient_basis(ker,R)
        if R==2:
            assert len(basis)==7
            test_short(eq)
        if R==3:assert len(basis)==(163 if r==2 else 197)
        if last is not None and (R==2 or r>=4):
            assert all(sum(c*(v.get((a,b),0) if a<=b else (-1)**k*v.get((b,a),0))
                           for (a,b),c in f)==0
                       for k in (0,1) for v in last[k] for f in eq)
            assert list(map(len,ker))==list(map(len,last))
        last=ker
if __name__=='__main__':
    family(2)
    family(3)
