def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
from cmath import exp,pi
from random import Random
from collections import defaultdict
rng=Random(4576)
r=range(8)
def mat(f):return [[f(i,j) for j in r] for i in r]
def cay(V):
    a=[[int(i==j)+s*1j*V[i][j] for s in [1,-1] for j in r] for i in r]
    for i in r:
        a[i]=[x/a[i][i] for x in a[i]]
        for j in r:
            if j!=i:a[j]=[x-a[j][i]*y for x,y in zip(a[j],a[i])]
    return [row[8:] for row in a]
for name,C,T in [('AIII',0,0),('D',1,0),('C',-1,0),('BDI',1,1),('DIII',1,-1),('CI',-1,1),('CII',-1,-1)]:
    W=mat(lambda i,j:complex(rng.random()-.5,rng.random()-.5))
    V=mat(lambda i,j:W[i][j]+W[j][i].conjugate())
    for bit,s,anti,par in [(1,C,C!=0,-1)]+([(2 if T<0 else 0,T,True,1)] if T else []):
        def tr(i,j):
            x=V[i^bit][j^bit]
            return (-1 if s<0 and (i^j)&bit else 1)*(x.conjugate() if anti else x)
        V=mat(lambda i,j:(V[i][j]+par*tr(i,j))/2)
    M=cay(V)
    d=2 if T<0 else 4
    z=[[(-1)**(i%2)*int(i//(8//d)==k) for k in range(d)] for i in r]
    A=defaultdict(complex)
    for i,j in product(r,repeat=2):
        A[tuple(x+y for x,y in zip(z[i],z[j]))]+=M[i][j]*M[j][i]
    traces=[]
    for theta in product(range(5),repeat=d):
        E=[exp(2j*pi*sum(a*b for a,b in zip(theta,u))/5) for u in z]
        traces.append(sum(M[i][j]*M[j][i]*E[i]*E[j] for i,j in product(r,repeat=2)))
    F=sum(abs(x)**2 for x in A.values())
    check(abs(F-sum(abs(t)**2 for t in traces)/len(traces))<1e-10)
    check(abs(A[(0,)*d]-sum(traces)/len(traces))<1e-10)
    print(name,'raw %.7f connected %.7f'%(F,F-abs(A[(0,)*d])**2))

# Exact signed class-D traces, integer amplitudes before the m**(-t/2) factor.
from fractions import Fraction as Q
def form(a,b,l):
    f=a&b&1
    for j in range(l):
        x,y=a>>(1+2*j),b>>(1+2*j)
        f^=((x&1)*((y&1)^(y>>1&1)))^((x>>1&1)*(y>>1&1))
    return 1-2*f
for l,tmax in [(1,5),(2,3)]:
    m=2**(2*l+1)
    matD=[[form(a,b,l) for b in range(m)] for a in range(m)]
    for a,b in product(range(m),repeat=2):
        check(sum(x*y for x,y in zip(matD[a],matD[b]))==m*(a==b))
    for t in range(1,tmax+1):
        amplitudes=defaultdict(int)
        for word in product(range(m),repeat=t):
            # Fix the first incoming sign. Its opposite conjugates the character.
            p=0
            q=[]
            value=1
            for j,a in enumerate(word):
                p^=a&1
                q.append((-1 if p else 1)*(a+1))
                value*=matD[a][word[j-1]]
            if p:continue
            key=tuple(sorted(q))
            # Cancel opposite visits, retaining the multiplicity of the rest.
            red=list(key)
            for x in key:
                if x>0 and -x in red:
                    red.remove(x)
                    red.remove(-x)
            amplitudes[tuple(red)]+=value
            amplitudes[tuple(-x for x in reversed(red))]+=value
        raw=Q(sum(x*x for x in amplitudes.values()),m**t)
        disc=Q(amplitudes[()]**2,m**t)
        if t==1:check(raw==1)
        if t==2:check(disc==1)
        print("D orbit labels",m,"time",t,"raw",raw,"connected",raw-disc)
# Check the binary cancellation for every nonzero adjacency on two labels.
for mask in range(1,16):
    def bil(x,y):
        return sum(x[a]*y[b]*((mask>>(2*a+b))&1) for a,b in product(range(2),repeat=2))
    vec=list(product((0,1),repeat=2))
    check(abs(sum((-1)**(bil(x,x)+bil(x,y)+bil(y,y)) for x,y in product(vec,repeat=2)))<=8)
print("binary cancellation checks passed")

def pairings(left):
    if not left:
        yield ()
        return
    for j in range(1,len(left)):
        for rest in pairings(left[1:j]+left[j+1:]):
            yield ((left[0],left[j]),)+rest
for t in range(1,7):
    for ncycles in (1,2):
        k=ncycles*t
        fixed=0
        mass=Q(0)
        for pairs in pairings(tuple(range(k))):
            block={u:b for b,pair in enumerate(pairs) for u in pair}
            nxt=lambda i:i-i%t+(i+1)%t
            if any(block[nxt(i)]!=block[nxt(j)] for i,j in pairs):continue
            fixed+=1
            good=0
            for bits in product((0,1),repeat=k//2):
                for roots in product((0,1),repeat=ncycles):
                    seq=[]
                    closed=True
                    for c,start in enumerate(roots):
                        p=start
                        for j in range(c*t,(c+1)*t):
                            p^=bits[block[j]]
                            seq.append(p)
                        closed=closed and p==start
                    if closed and all(seq[i]!=seq[j] for i,j in pairs):good+=1
            mass+=Q(good,2**(k//2))
        check(mass==fixed==((t%2==0)+(ncycles==2)*t))
print('one- and two-contour leading pairings passed for times 1 through 6')

# SPDX-License-Identifier: Apache-2.0
"""Exact joint moment regression by two different representations."""
from itertools import product
from fractions import Fraction as F
from math import comb, prod
from functools import lru_cache
from collections import Counter

def check(cond):
    if not cond:raise ArithmeticError("joint moment mismatch")

@lru_cache(None)
def cumul(n):
    # Match one chosen + sign to the rest of its connected block.
    return 1-sum(comb(n-1,j-1)*comb(n,j)*cumul(j) for j in range(1,n))
check([cumul(i) for i in range(1,5)]==[1,-1,4,-33])

def partitions(left,blocks=()):
    if not left:
        if all(len(q)%2==0 for q in blocks):yield blocks
        return
    for i,b in enumerate(blocks):
        yield from partitions(left[1:],blocks[:i]+(b+(left[0],),)+blocks[i+1:])
    yield from partitions(left[1:],blocks+((left[0],),))

def predmap(ts):
    pred=[]
    for t in ts:
        b=len(pred)
        pred.extend([b+t-1]+list(range(b,b+t-1)))
    return pred

def rank(rows):
    piv={}
    for r in rows:
        while r:
            j=r.bit_length()-1
            if j not in piv:
                piv[j]=r
                break
            r^=piv[j]
    return len(piv)

def diagram(ts,l):
    k=sum(ts)
    pred=predmap(ts)
    m=2**(2*l+1)
    total=lead=F(0)
    for blocks in partitions(tuple(range(k))):
        b=len(blocks)
        c={j:i for i,g in enumerate(blocks) for j in g}
        A=[0]*b
        for j in range(k):A[c[j]]^=1<<c[pred[j]]
        r=rank(A)
        d=k//2-b
        exceptional=[j for i,g in enumerate(blocks) if len(g)>2 or A[i] for j in g]
        check(len(exceptional)<=8*d+4*r)
        def form(x,y):
            return sum(((x>>i)&1)*(A[i]&y).bit_count() for i in range(b))
        z=F(sum((-1)**(form(x,x)+form(x,y)+form(y,y)) for x,y in product(range(2**b),repeat=2)),4**b)
        check(z**2*2**r<=1)
        signed=0
        for p in product((0,1),repeat=k):
            if any(sum(p[j] for j in g)*2!=len(g) for g in blocks):continue
            bits=[p[g[0]]^p[pred[g[0]]] for g in blocks]
            if all(p[j]^p[pred[j]]==bits[c[j]] for j in range(k)):
                x=sum(a<<j for j,a in enumerate(bits))
                signed+=(-1)**form(x,x)
        term=F(signed,2**b*m**d)*z**l*prod(cumul(len(g)//2) for g in blocks)
        if r==d==0:
            check(term==1)
            lead+=term
        total+=term
    return total,lead

@lru_cache(None)
def trace(t,l):
    m=2**(2*l+1)
    amplitudes=Counter()
    def bil(a,b):
        return (a&b).bit_count()+sum(((a>>j)&1)*((b>>(j+1))&1) for j in range(1,2*l,2))
    for seq in product(range(m),repeat=t):
        if sum(seq)%2:continue
        sign=(-1)**sum(bil(a,seq[j-1]) for j,a in enumerate(seq))
        for root in [0,1]:
            p=root
            q=[0]*m
            for a in seq:
                p^=a&1
                q[a]+=1-2*p
            amplitudes[tuple(q)]+=sign
    return {q:s for q,s in amplitudes.items() if s}

def direct(ts,l):
    # Only the zero coefficient is needed. Convolve shortest traces first.
    z={(0,)*(2**(2*l+1)):1}
    for t in sorted(ts)[:-1]:
        w=Counter()
        for q,x in z.items():
            for p,y in trace(t,l).items():
                w[tuple(i+j for i,j in zip(q,p))]+=x*y
        z=w
    last=trace(max(ts),l)
    return F(sum(a*last.get(tuple(-i for i in q),0) for q,a in z.items()),
             2**((2*l+1)*(sum(ts)//2)))

def moment(ts):
    if not ts:return 1
    return int(ts[0]%2==0)*moment(ts[1:])+sum(ts[0]*moment(ts[1:j]+ts[j+1:]) for j in range(1,len(ts)) if ts[j]==ts[0])
for l in [1,2]:
    for ts in [(1,1),(2,),(1,1,2),(2,2),(1,3),(1,1,1,1),(1,1,2,2),(2,2,2),(3,3),(1,2,3)]:
        v,g=diagram(ts,l)
        check(v==direct(ts,l) and g==moment(ts))
        print(2**(2*l+1),ts,'exact',v,'rank-zero pairings',g)
