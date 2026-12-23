"""Exact Bell-label evolution and outward bounds, with Python standard library."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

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
# Bound ln(Y) on [1,2] by positive series with directed rounding.
B=10**38
def logunit(x,y):
    assert y<=x<=2*y
    n=(x-y)*B
    l=n//(x+y);u=l+1
    a,b=l,u
    s=t=0
    for j in range(1,68,2):
        s+=2*a//j
        t+=(2*b+j-1)//j
        a=a*l*l//(B*B)
        b=(b*u*u+B*B-1)//(B*B)
    return s,t+3*b
L,U=logunit(2,1)
@lru_cache(None)
def xlog(x):
    if not x:return 0,0
    e=x.bit_length()-1
    l,u=logunit(x,1<<e)
    return x*SCALE*(e*U+l)//U, -((-x*SCALE*(e*L+u))//L)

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
            q=sorted(p,reverse=True)
            p=[q[i] for i in ((0,1,3,2) if node=='B' else (0,2,1,3))]
        else:
            assert n==2
        key=tuple(F(x,s) for x in p)
        if node not in seen:
            r=4//n
            l,u=evaluate(tensor(p,r),4,trees[node])
            den=r*s**r
            seen[node]=(key,l//den,-((-u)//den))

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

from math import comb,isqrt
import json
def rec(p):
    A,d,e,b=sorted(p,reverse=True)
    z=[A*A+b*b,2*A*b,d*d+e*e,2*d*e]
    return F(sum(z),2*sum(p)**2),z

def dist(p,k):
    weight=F(1)
    for _ in range(k):
        r,p=rec(p)
        weight*=r
    # Positive seed by ordinary recurrence and unassisted hashing.
    probe=p
    for j in range(8):
        if entropy(probe)[1]<sum(probe)*SCALE:break
        _,probe=rec(probe)
    else:raise ValueError('no seed')
    p=sorted(p,reverse=True)
    p=[p[i] for i in (0,3,1,2)]
    seen.clear()
    block=tensor(p,4)
    l,u=evaluate(block,4,trees['root'])
    assert set(seen)==set('ABC') and l>0
    return [weight*c/(4*sum(block)*SCALE) for c in (l,u)]
S=10**32
@lru_cache(None)
def amp(n,m,left,T,G):
    assert 0<=left<=min(n,m)
    q=comb(n,left)*comb(m,left)*T**left*(1-T)**(n-left)*(G-1)**(m-left)/G**(m+1)
    return isqrt(int(q*S*S))
def mass(eta,added,d,a,j,A,B):
    v=(1-eta)*(F(1,2) if eta==F(1,2) else 1)+added
    G=1+v
    T=eta/G
    assert len(A)==len(B)==10 and 0<=j<d
    assert all(sum(b*b for b in row)<=10**14 for row in (B[:5],B[5:]))
    bounds=[]
    for x in range(2):
        for z in range(2):
            runs={}
            for i,ai in enumerate(A):
                r=i//5
                n=a+d*(r+2*(i%5))
                for h in range(5):
                    y=r^x
                    m=j+d*(y+2*h)
                    coeff=ai*B[5*y+h]*(-1)**(r*z)
                    if not coeff:continue
                    for left in range(min(n,m)+1):
                        key=n-left,m-left
                        p,q=runs.get(key,(0,0))
                        l=amp(n,m,left,T,G)*coeff
                        runs[key]=p+l+min(0,coeff),q+l+max(0,coeff)
            den=2*sum(i*i for i in A)*10**14*S*S
            lo=sum(min(i*i,jj*jj) if i*jj>0 else 0 for i,jj in runs.values())
            hi=sum(max(i*i,jj*jj) for i,jj in runs.values())
            bounds.append((F(lo,den),F(hi,den)))
    return bounds
def dilute(bounds):
    # Obtain an exactly specified target by mixing Pauli permutations.
    l=sum(i for i,j in bounds)
    u=sum(j for i,j in bounds)
    assert 0<l<=u<1
    vals=sorted((i/u for i,j in bounds),reverse=True)
    N=10**11
    p=[int(N*v) for v in vals[:3]]
    p.append(N-sum(p))
    assert p==sorted(p,reverse=True) and min(p)>0
    assert all(F(sum(p[:i]),N)<sum(vals[:i])for i in range(1,4))
    return F(int(N*l),N),p
def certify(row,H):
    tag,old,d,a,ks,coeff=row
    eta=F(tag,100)
    assert len(ks)+1==len(coeff) and len(ks)<=d
    gain=0
    for j,k in enumerate(ks):
        w,p=dilute(mass(eta,F(1,2*H-1),d,a,j,coeff[0],coeff[j+1]))
        gain+=w*dist(p,k)[0]
    return int(gain*10**10)
def bosonic_h(q):
    # Outward enclosure of h(q) = (q+1)log2(q+1) - q*log2(q) in SCALE units.
    assert q>=0
    if q==0:return 0,0
    p,r=q.numerator,q.denominator
    lo,hi=entropy([p,r])
    return lo//r,-((-hi)//r)
def mlg_S53_interval(eta,b,Ns):
    # Outward enclosure of Mele-Lami-Giovannetti (arXiv:2303.12867v4, Eq. (S53))
    # coherent information I_c(Id_A \otimes Phi_{g,b}(|Psi_{Ns}><Psi_{Ns}|)) at x=1 in Eq. (S52),
    # with g = 1/eta, using the cancellation-free identity D'^2 = (X+1)^2 + 4(g-1)b*Ns.
    g=1/eta
    gm1=g-1
    X=gm1*(Ns+b+1)
    Xp1=X+1
    rad=Xp1*Xp1+4*gm1*b*Ns
    S_mlg=10**32
    m_lo=isqrt(int(rad*S_mlg*S_mlg))
    m_hi=m_lo+1
    assert F(m_lo*m_lo,S_mlg*S_mlg)<=rad<=F(m_hi*m_hi,S_mlg*S_mlg)
    Dp_lo,Dp_hi=F(m_lo,S_mlg),F(m_hi,S_mlg)
    t1=g*Ns+gm1*(b+1)
    t3_lo=2*gm1*b*Ns/(Dp_hi+Xp1)
    t3_hi=2*gm1*b*Ns/(Dp_lo+Xp1)
    t2_lo,t2_hi=X+t3_lo,X+t3_hi
    h1_lo,h1_hi=bosonic_h(t1)
    h2_lo,h2_hi=bosonic_h(t2_lo)[0],bosonic_h(t2_hi)[1]
    h3_lo,h3_hi=bosonic_h(t3_lo)[0],bosonic_h(t3_hi)[1]
    return h1_lo-h2_hi-h3_hi,h1_hi-h2_lo-h3_lo
def mlg_floor_1e10(eta,b,Ns):
    lo,hi=mlg_S53_interval(eta,b,Ns)
    if hi<0:
        return 0
    assert lo>0
    return lo*10**10//SCALE
if __name__=='__main__':
    rows=[json.loads(s) for s in Path(__file__).with_name('params.txt').read_text().splitlines()]
    assert [r[0] for r in rows]==[50,*range(55,78,2)]
    M1=F((1000-1)**2,2*1000-1)
    M2=F((10**10-1)**2,2*10**10-1)
    assert M1<500 and M2<5*10**9
    for row in rows:
        eta=F(row[0],100)
        b_th=F(1,2) if eta==F(1,2) else F(1)
        a=certify(row,1000)
        b=certify(row,10**10)
        m100=mlg_floor_1e10(eta,b_th,F(100))
        mM1=mlg_floor_1e10(eta,b_th,M1)
        mM2=mlg_floor_1e10(eta,b_th,M2)
        print(row[0],row[1],a,b,m100,mM1,mM2,flush=True)
        assert min(a,b)>row[1]
        if row[0]<=75:
            # Unconstrained hashing limit -h(b)+log2(1/(1-eta)) <= 0 and finite-energy Ic < 0.
            assert (16<27) if row[0]==50 else (eta<=F(3,4))
            assert m100==0 and mM1==0 and mM2==0
        else:
            # At eta=0.77, b=1, MLG Eqs. (S52)-(S53) already exceeds both submitted rates at Ns=100.
            assert m100>=1181624291 and m100>max(a,b)
            assert mM1>m100 and mM2>mM1
