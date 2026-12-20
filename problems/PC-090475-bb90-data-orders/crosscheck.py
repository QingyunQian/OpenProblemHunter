"""Check local clauses against local worlds, without requiring a global model.
The solver clauses are evaluated, not resynthesized. Representative checks and
data wires cover both types and both blocks, with every permutation of sites.
"""
from encoding import *

if not __debug__:raise SystemExit("Enable assertions")
local_constraints()
keys=[None]+list(V)
# Use only the clauses whose variables are set, once per representative.
def prepare(vals):
    return [row for row in C if all(abs(x) in vals for x in row)]
def check(vals,rows):
    for row in rows:
        if not any(vals[abs(x)]==(x>0) for x in row):
            raise ValueError([keys[abs(x)] for x in row])
def put(vals,x,y):
    b=bool(y) if x>0 else not bool(y)
    if abs(x) in vals:assert vals[abs(x)]==b
    vals[abs(x)]=b
def shared(vals,c,q,n):
    for r in [0,1]:
        put(vals,en(c,q,r),n==3*r)
        put(vals,deg(c,q,r),n==1+r)
for q in [0,45]:
    rows=None; trials=0
    for p in it.permutations(xx[q]+zz[q]):
        if any((p[j]<45)==(p[j+1]<45) for j in (0,2,4)):continue
        vals={}
        for i,c in enumerate(p):
            n=sum(p.index(d)<i for d in opp(q,c))
            shared(vals,c,q,n)
            for d in opp(q,c):put(vals,before(d,c),p.index(d)<i)
            for r in (0,1):
                put(vals,pn(c,q,r),i==1+3*r)
                put(vals,earliest(c,q,r),i in ((0,1) if not r else (4,5)))
        if rows is None:rows=prepare(vals)
        check(vals,rows)
        trials+=1
    print('data',q,'orders',trials,'local clauses',len(rows))
for c in (0,45):
    rows=None;trials=0
    for p in it.permutations(a[c]):
        if p[0]//45!=p[-1]//45:continue
        for light0 in (True,False):
            ns=(0,1,1,1,2,3) if light0 else (0,1,2,2,2,3)
            b0=[i for i in range(6) if p[i]//45==p[0]//45]
            if sum(ns[i] for i in b0)*2!=sum(ns):continue
            vals={}
            put(vals,low(c),light0)
            for i,q in enumerate(p):
                shared(vals,c,q,ns[i])
                for r in [0,1]:
                    put(vals,nx(c,q,r),i==1+3*r)
                    put(vals,pn(c,q,r),i==1+3*r)
                for d in opp(q,c):
                    t=next(t for t in a[d] if t in p and q!=t)
                    # The extreme block has one row of all zeros and one of
                    # all ones. At each column the remaining bit is forced.
                    u,j=(i,p.index(t)) if i in b0 else (p.index(t),i)
                    flag=0 if u==0 else 1 if u==5 else ns[j]-1
                    put(vals,before(d,c),flag)
            if rows is None:rows=prepare(vals)
            check(vals,rows)
            trials+=1
    print('check',c,'orders and patterns',trials,'local clauses',len(rows))
