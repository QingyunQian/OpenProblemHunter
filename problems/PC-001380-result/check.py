def check(value):
    if not value: raise ArithmeticError("test failed")

from collections import defaultdict
from fractions import Fraction as F
from itertools import product

# Letters 0,1,2,3 are |a><b| indexed by 2*a+b, -1 is identity.
def guard(s,t):
    u={t+i:v for i,v in enumerate(s) if v!=-1}
    for i in list(u):
        for j in [i-1,i+1]:
            if j not in u:u[j]=0
    return u
def mul(*args):
    z={}
    for a in args:
        for i,f in a.items():
            if i in z:
                if (z[i]&1)!=f//2:return {}
                z[i]=(z[i]&2)|(f&1)
            else:z[i]=f
    for i,x in z.items():
        if x&z.get(i+1,0):return {}
    zeros=[i for i,f in z.items() if f==0 and not z.get(i+1,0) and not z.get(i-1,0)]
    nz={i:f for i,f in z.items() if f}
    out={}
    for s in product([0,1],repeat=len(zeros)):
        e=nz.copy()
        for j,a in zip(zeros,s):
            if a:e[j]=3
        if any(i+1 in e and e[i+1]&a for i,a in e.items()):continue
        w=tuple(e.get(i,-1) for i in range(min(e),max(e)+1)) if e else ()
        out[w]=out.get(w,0)+(-1)**sum(s)
    return out
def add(a,b,s=1):
    for i,j in b.items():
        v=a.get(i,0)+s*j
        if v:a[i]=v
        elif i in a:del a[i]
def Hams():
    H={(1,):1,(2,):1}
    P={}
    for q in H:
        P[q]=2
        P[(3,-1)+q]=-2
        P[q+(-1,3)]=-2
    K={}
    for j in [-1,0,1,2]:
        s=1 if j%2 else -1
        for a,b,c in product(H,repeat=3):
            u,v,w=guard(a,j),guard(b,0),guard(c,1)
            add(K,mul(u,v,w),s)
            add(K,mul(u,w,v),-s)
            add(K,mul(v,w,u),-s)
            add(K,mul(w,v,u),s)
    return H,P,K
def basis(r):
    return [x for l in range(1,r+1) for x in product([-1,1,2,3],repeat=l)
            if x[0]!=-1 and x[-1]!=-1 and all(u<0 or v<0 or not (u&v) for u,v in zip(x,x[1:]))]
def comm(a,h):
    out={}
    x=guard(a,0)
    for b,v in h.items():
        for j in range(-len(b),len(a)+1):
            y=guard(b,j)
            add(out,mul(x,y),v)
            add(out,mul(y,x),-v)
    return out
def matrix(B,H):
    rows=defaultdict(dict)
    for j,b in enumerate(B):
        for k,h in enumerate(H):
            for m,v in comm(b,h).items():rows[m][3*j+k]=v
    return list(rows.values())
def pivots(rows):
    P={}
    for r in sorted(rows,key=len):
        r=r.copy()
        while r:
            i=max(r)
            if i not in P:
                P[i]={j:F(v,r[i]) for j,v in r.items()}
                break
            add(r,P[i],-r[i])
    return P
def test_r(r):
    B=basis(r)
    orig,P,K=Hams()
    H=[orig,{i:1 for i in P if len(i)>1},{(1,2,1):1,(2,1,2):1}]
    a={}; add(a,H[0],2);add(a,H[1],-2);check(a==P)
    a={};add(a,H[0],-2);add(a,H[1]);add(a,H[2],-2);check(a==K)
    rows=matrix(B,H)
    P=pivots(rows)
    supp=[]
    Y=[]
    for i in range(3*len(B)):
        if i not in P: Y.append({i:F(1)})
        else:
            y={}
            for j,v in P[i].items():
                if i!=j:add(y,Y[j],-v)
            Y.append(y)
    for k in range(3):
        supp.append(set(b for i,b in enumerate(B) if Y[3*i+k]))
    print('r, words, equations, rank, kernel',r,len(B),len(rows),len(P),3*len(B)-len(P))
    check(len(B)==715 and len(rows)==5895 and len(P)==2118)
    for mask in ([0,1,2],[0,2],[0,1],[0]):
        subset=set.intersection(*(supp[k] for k in mask))
        while True:
            no=[Y[3*i+k] for i,b in enumerate(B) for k in range(3) if k not in mask or b not in subset]
            q=pivots(no)
            def red(v):
                v=v.copy()
                for k in sorted(q,reverse=True):
                    if k in v:add(v,q[k],-v[k])
                return v
            cut=set(b for i,b in enumerate(B) if all(red(Y[3*i+k]) for k in mask))
            if cut==subset:break
            subset=cut
        # All first-copy words agree within each active Hamiltonian group.
        check(cut==set().union(*(set(H[k]) for k in mask)))
        # Bare raising and lowering agree in the first copy.
        u,v=B.index((1,)),B.index((2,))
        check(red(Y[3*u])==red(Y[3*v]))
        # Therefore they agree in every copy since the bare coefficient is nonzero.
        for k in range(3):
            a=Y[3*u+k].copy()
            add(a,Y[3*v+k],-1)
            no.append(a)
        q=pivots(no)
        first=[red(y) for y in Y[::3]]
        for k in mask:
            check(all(first[B.index(t)]==first[B.index(next(iter(H[k])))] for t in H[k]))
        print('active',mask,'saturated support',len(cut),'projected to span of active forces')
    # Ordinary exterior square has zero kernel.
    check(len(pivots([bracket(H[i],H[j]) for i,j in [(0,1),(0,2),(1,2)]]))==3)
    print('independent pairwise brackets')
def bracket(a,b):
    z={}
    for t,v in a.items():add(z,comm(t,b),v)
    return z

# Independent direct projected actions on a small ring.
def direct(n):
    S={i for i in range(1<<n) if not i&(2*i | (i>>(n-1)))}
    H,P,K=Hams()
    def act(z,x):
        r={}
        for w,a in z.items():
            for t in range(n):
                y=x
                for j,k in enumerate(w):
                    site=(j+t)%n
                    if k!=-1:
                        if x>>site&1!=k%2:break
                        if k!=3:y^=1<<site
                else:
                    if y in S:add(r,{y:a})
        return r
    def half(x,b):
        return {x^(1<<j):1 for j in range(b,n,2) if x^(1<<j) in S}
    def after(op,z):
        w={}
        for y,a in z.items():add(w,op(y),a)
        return w
    def dif(x,y):
        add(x,y,-1)
        return x
    def bracket0(f,g):
        return lambda x:dif(after(f,g(x)),after(g,f(x)))
    even,odd=lambda x:half(x,0),lambda x:half(x,1)
    kk=bracket0(lambda x:dif(odd(x),even(x)),bracket0(even,odd))
    for x in sorted(S):check(act(K,x)==kk(x))
    for w in basis(4):
        f=lambda x:act({w:1},x)
        z=comm(w,K)
        for x in sorted(S)[::23]:
            check(bracket0(f,kk)(x)==act(z,x))
    print('direct ring check',n,len(S))
direct(12)
test_r(7)
