"""Exact Bell-label evolution and outward bounds, with Python standard library."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from math import prod
import re

def parse(raw):
    toks = iter(re.findall(r'-?\d+|[.,()ABC]',raw))
    def tree():
        x=next(toks)
        if x in ('.','A','B','C'):
            return x
        assert next(toks)=='('
        a=tree()
        assert next(toks)==','
        b=tree()
        assert next(toks)==')'
        return int(x),a,b
    result=tree()
    assert next(toks,None) is None
    return result

trees={a:parse(b) for a,b in (s.split() for s in
       Path(__file__).with_name('trees.txt').read_text().strip().splitlines())}

# Each integer interval uses common unit 1/SCALE.
SCALE=10**23
def ln(a,b):
    t=F(a-b,a+b)
    assert 0<=t<=F(1,3)
    z=sum(2*t**(2*j+1)/(2*j+1) for j in range(30))
    return z,z+2*t**61/(61*(1-t*t))
L,U=ln(2,1)

@lru_cache(None)
def xlog(x):
    if not x:
        return 0,0
    e=x.bit_length()-1
    l,u=ln(x,1<<e)
    return (x*SCALE*(e+l/U))//1,-((-x*SCALE*(e+u/L))//1)

def entropy(counts):
    # total count times Shannon entropy, in SCALE units
    l,u=xlog(sum(counts))
    for x in counts:
        a,b=xlog(x)
        l-=b
        u-=a
    return l,u

def sym(a,b):
    return (((a & (b>>1)) ^ (b & (a>>1))) & 0x55).bit_count() % 2

@lru_cache(None)
def action(n,v):
    # The retained paired vectors, followed by the pivot pair.
    assert 1<=v<4**n
    e=[1<<i for i in range(2*n)]
    k=next(i for i in range(2*n) if v & e[i])
    w=e[k^1]
    basis=[x^(w if sym(x,v) else 0) for x in e if x not in (w,e[k])]
    basis.extend([v,w])
    assert all(sym(x,y)==(j==(i^1)) for i,x in enumerate(basis)
               for j,y in enumerate(basis))
    trans=[]
    for x in range(4**n):
        coeff=sum(sym(x,basis[j^1])<<j for j in range(2*n))
        assert (coeff>>(2*n-1))==sym(x,v)
        trans.append(coeff)
    assert sorted(trans)==list(range(4**n))
    return trans

def branch(p,n,op):
    a=abs(op)
    trans=action(n,a)
    size=4**(n-(op>0))
    q=[[0]*size for _ in range(2)]
    for x,num in enumerate(p):
        q[sym(x,a)][(trans[x]%size if op>0 else x)]+=num
    assert sum(map(sum,q))==sum(p)
    return q

def tensor(p,r):
    t=[1]
    for _ in range(r):
        t=[x*y for x in t for y in p]
    return t

def show(i):
    return (i[0]*10**14//SCALE,-((-i[1]*10**14)//SCALE))

seen={}
def evaluate(p,n,node):
    # Units are scaled ebits times the mass of this branch.
    s=sum(p)
    assert len(p)==4**n
    if not s:
        return 0,0
    if node=='.':
        l,u=entropy(p)
        return max(0,n*s*SCALE-u),max(0,n*s*SCALE-l)
    if isinstance(node,str):
        if node!='A':
            assert n==1
            p=sorted(p,reverse=True)
        else:
            assert n==2
        key=tuple(F(x,s) for x in p)
        if node not in seen:
            r=4//n
            l,u=evaluate(tensor(p,r),4,trees[node])
            den=r*s**r
            seen[node]=(key,l//den,-((-u)//den))
            print(node,'per incoming block',show(seen[node][1:]),'law',key)
        old,l,u=seen[node]
        assert old==key
        return l*s,u*s
    op,left,right=node
    a,b=branch(p,n,op)
    m=n-(op>0)
    l,u=evaluate(a,m,left)
    x,y=evaluate(b,m,right)
    c,d=entropy([sum(a),sum(b)]) if op<0 else (0,0)
    return l+x-d,u+y-c

input4=tensor([9,1,1,1],4)
low,high=evaluate(input4,4,trees['root'])
den=4*sum(input4)
interval=low//den,-((-high)//den)
print('per original pair times 10^14',show(interval))
assert interval[0]>880237*SCALE//10**7
assert interval[1]-interval[0]<10**6
assert interval[0]>9500961329184*SCALE//10**14
seed=[41,9,1,1]
assert 100*entropy(seed)[1]<93*sum(seed)*SCALE
first,other=branch(input4,4,85)
aa,ab=branch(first,3,42)
assert F(sum(aa),sum(input4))==F(43,108)
assert F(sum(other),sum(input4))==F(65,162)
assert evaluate(ab,2,'.')==(0,0)
print('A, B routing weights',F(sum(aa),sum(input4)),F(sum(other),sum(input4)))
print('seed entropy < 0.93')
