"""Build the nonlocal transform and test the physical spin matrices.
Small sizes only. NumPy, no eigensolver. Bit 1 is a down spin.
"""
from itertools import combinations, permutations, product
from math import prod, sqrt, pi
from fractions import Fraction as F
from functools import lru_cache
import numpy as np

@lru_cache(None)
def monos(t):
    return sorted(set(permutations(t)))

def jack(nu):
    # Monomial symmetric basis. Form only columns below nu by pair squeezing.
    def diag(t):
        return sum(i*i for i in t)+2*sum(a-b for a,b in combinations(t,2))
    out={nu:F(1)}
    waiting={nu}
    while waiting:
        t=max(waiting)
        waiting.remove(t)
        if t!=nu: out[t]/=diag(nu)-diag(t)
        for b in monos(t):
            for i,j in combinations(range(len(t)),2):
                gap=b[i]-b[j]
                for k in range(1,gap):
                    w=list(b)
                    w[i]-=k
                    w[j]+=k
                    u=tuple(w)
                    if u==tuple(sorted(w,reverse=True)):
                        waiting.add(u)
                        out[u]=out.get(u,F(0))+4*gap*out[t]
    return [(b,float(a)) for t,a in out.items() for b in monos(t)]

def seed(n,m):
    v=np.zeros(1<<n,complex)
    w=np.exp(2j*pi/max(n,1))
    poly=jack(tuple(q-2*i-1 for i,q in reversed(list(enumerate(m)))))
    for down in combinations(range(n),len(m)):
        z=[w**(i+1) for i in down]
        j=sum(a*prod(x**b for x,b in zip(z,t)) for t,a in poly)
        v[sum(1<<i for i in down)]=j*prod(z)*prod((a-b)**2 for a,b in combinations(z,2))
    return v/np.linalg.norm(v)

def lattice(n):
    d=1<<n
    low=np.zeros((d,d),complex)
    charge=low.copy()
    h=low.copy()
    for a in range(d):
        for i in range(n):
            if not (a>>i)&1: low[a+(1<<i),a]=1
        for i,j in combinations(range(n),2):
            angle=pi*(i-j)/n
            t=1/np.sin(angle)**2
            flip=((a>>i)^(a>>j))&1
            h[a,a]+=t*(1-2*flip)/4
            if flip:
                b=a^(1<<i)^(1<<j)
                h[b,a]+=t/2
                charge[b,a]+=0.5j*(2*((a>>i)&1)-1)/np.tan(angle)
    return h,low,charge

def gram(vs):
    basis=[]
    for v in vs:
        w=v.copy()
        for _ in range(2):
            for u in basis:w-=u*np.vdot(u,w)
        r=np.linalg.norm(w)
        if r>1.e-8:basis.append(w/r)
    return basis

def columns(gen):
    v=gen[0]
    b=[v]
    for u in b:
        for g in gen[1:]:
            w=gram(b+[g@u])
            if len(w)>len(b):b.append(w[-1])
    return np.column_stack(b)

def adapted(b,low,z):
    d=b.shape[1]
    m=low.conj().T
    js=low@m+np.diag(z*(z+1))
    labels=[];out=[]
    for j in sorted(set(z),reverse=True):
        if j<0:continue
        cols=b*(z[:,None]==j)
        for k in sorted(set(z)):
            if k>j:
                cols=(js@cols-k*(k+1)*cols)/(j*(j+1)-k*(k+1))
        for idx,v in enumerate(gram(cols.T)):
            for r in range(int(2*j)+1):
                labels.append((j,idx,r));out.append(v)
                if r<2*j:v=low@v/sqrt((2*j-r)*(r+1))
    if len(labels)!=d:raise ArithmeticError((d,len(labels)))
    return labels,np.column_stack(out)

def slots(s):
    k=1;holes=[];pairs=[]
    for j,a in enumerate(s):
        holes.extend((k+r,j) for r in range(a))
        k+=a
        if j+1<len(s):pairs.append(k);k+=2
    return holes,tuple(pairs)

def tilings(n):
    if n==0:yield (0,);return
    for t in tilings(n-1):yield (t[0]+1,)+t[1:]
    if n>=2:
        for t in tilings(n-2):yield (0,)+t

def build(n):
    h,lo,lz=lattice(n)
    z=np.array([n/2-i.bit_count() for i in range(1<<n)])
    w={}; mom=[]
    for s in tilings(n):
        holes,m=slots(s)
        b=columns([seed(n,m),lo,lo.T,lz])
        labels,x=adapted(b,lo,z)
        occ=list(product(*(range(a+1) for a in s)))
        low=np.zeros((len(occ),)*2)
        for i,t in enumerate(occ):
            for j,(d,a) in enumerate(zip(t,s)):
                if d<a:
                    u=list(t);u[j]+=1
                    low[occ.index(tuple(u)),i]=sqrt((a-d)*(d+1))
        tags,y=adapted(np.eye(len(occ)),low,np.array([sum(s)/2-sum(t) for t in occ]))
        if tags!=labels:raise ArithmeticError('spins')
        for t,v in zip(occ,(x@y.T).T):
            w[s,t]=v;mom.append(np.exp(2j*pi*sum(m)/max(n,1)))
    return w,h,lo,mom

def run(n,prev):
    w,h,lo,mom=build(n)
    d=1<<n;u=np.column_stack(list(w.values()))
    errs=[]
    def record(m):errs.append(np.max(np.abs(m)))
    record(u.conj().T@u-np.eye(d))
    cycle=[((x<<1)%d)+(x>>(n-1)) for x in range(d)]
    record(u[cycle,:]-u*np.array(mom))
    accum=-n*(n*n+5)*np.eye(d,dtype=complex)/24
    propagated=[]
    for k in range(1,n+1):
        B=[np.zeros((d,d//2),complex) for _ in range(2)]
        for (s,t),v in w.items():
            j=dict(slots(s)[0]).get(k)
            if j is None: continue
            for spin,num in enumerate([s[j]-t[j],t[j]]):
                if num==0:continue
                a=list(s);a[j]-=1
                b=list(t);b[j]-=spin
                old=prev[tuple(a),tuple(b)]
                B[spin]+=sqrt(num/s[j])*np.outer(v,old.conj())
                propagated.append((spin,v,old,sqrt(num/s[j])))
        for spin,v,old,c in propagated:
            record(B[spin]@old-c*v)
        propagated.clear()
        num=sum(b@b.conj().T for b in B)
        record(num@num-num)
        accum+=((k-.5)*(n+.5-k)+.25)*num/2
    record(accum-h)
    print('L',n,'states',len(w),'max residual %.3g'%max(errs))
    if max(errs)>1.e-7:raise ArithmeticError('residual')
    return w

if __name__=='__main__':
    w=build(0)[0]
    for n in range(1,9):w=run(n,w)
