"""Exact Bell facet enumeration. Python >= 3.10. No external modules."""
from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement as multi, product, permutations
from math import gcd, lcm, factorial, prod
from fractions import Fraction
import sys

M, A = 3, 4
B = tuple(product((-1,1), repeat=3))
Q = tuple(tuple(prod(b)*x for x in b+(1,)) for b in B)
ZERO = (0,)*8
FULL = (1<<8)-1

def primitive(t, signed=False):
    d = gcd(*t) or 1
    if signed and next((x for x in t if x), 1) < 0:
        d = -d
    return tuple(x//d for x in t)

def rref(rows):
    rows = list(rows)
    out = []
    while rows:
        c = min((j for v in rows for j,x in enumerate(v) if x), default=None)
        if c is None:
            break
        p = next(v for v in rows if v[c])
        rows.remove(p)
        p = primitive(p,True)
        def f(v):
            if not v[c]:
                return v
            return primitive(tuple(p[c]*x - v[c]*y for x,y in zip(v,p)),True)
        rows = list(map(f,rows))
        out = list(map(f,out))+[p]
    return tuple(out)

@cache
def perp(U,n=4):
    piv = [next(i for i,x in enumerate(v) if x) for v in U]
    w = []
    for j in sorted(set(range(n))-set(piv)):
        d = lcm(*(v[k] for v,k in zip(U,piv)))
        b = [0]*n
        b[j] = d
        for v,k in zip(U,piv):
            b[k] = -v[j]*(d//v[k])
        w.append(primitive(b))
    return tuple(w)

@cache
def meet(V,W):
    return rref(perp(rref(perp(V)+perp(W))))

@cache
def span(mask):
    return rref(Q[i] for i in range(8) if mask>>i & 1)

def spaces(width):
    single = {span(m) for m in range(1,256) if len(span(m)) == m.bit_count()}
    U = single
    for _ in range(width-1):
        U = U | {meet(v,w) for v in U for w in single}
        U.discard(())
    return sorted(U,key=lambda x:(len(x),x)),single

def balance(V):
    W = sum(V,())
    L = perp(rref(zip(*W)),len(W))
    if len(L)!=1:
        return
    zs, j = [], 0
    for v in V:
        z = tuple(sum(a*b for a,b in zip(row,L[0][j:])) for row in zip(*v))
        if not any(z):
            return
        zs.append(z)
        j += len(v)
    return tuple(zs)

def tuples(U, budget=5, start=0, vs=()):
    if len(vs)>=2:
        yield vs
    if len(vs)==M+1:
        return
    for j in range(start,len(U)):
        if len(U[j])>budget:
            break
        yield from tuples(U,budget-len(U[j]),j,vs+(U[j],))


G = [(p,e) for p in permutations(range(3)) for e in B]
def transform(v,g):
    p,e = g
    return tuple(s*v[i] for i,s in zip(p,e))+v[3:]

actions = [tuple(B.index(transform(b,g)) for b in B) for g in G]

def patterns(U,S):
    # Last space (first in prefix) is reserved for the Bob residual, possibly zero.
    U = [()]+U
    maps = [tuple(U.index(rref(transform(r,g) for r in v)) for v in U) for g in G]
    def rec(vs,budget,sub):
        if len(vs)>=3 or (len(vs)>=2 and vs[0]):
            yield tuple(U[i] for i in vs)
        if len(vs)==M+1:
            return
        for i in range(vs[-1] if len(vs)>1 else 1,len(U)):
            if len(U[i])>budget:
                break
            if i in impossible:
                continue
            if any(row[i]<i for row in sub):
                continue
            yield from rec(vs+(i,),budget-len(U[i]),[row for row in sub if row[i]==i])
    impossible = {i for i,v in enumerate(U) if len(v)==1 and not any(
          groups(tuple(sign*x for x in v[0]),v,False) for sign in (1,-1))}
    print("unusable Alice lines",len(impossible),flush=True)
    for i,v in enumerate(U):
        if (i==0 or v in S) and i==min(row[i] for row in maps):
            yield from rec((i,),5-len(v),[row for row in maps if row[i]==i])

def bases():
    for J in combinations(range(8),4):
        if len(span(sum(1<<i for i in J)))!=4:
            continue
        R = rref(tuple(row)+tuple(int(i==j) for i in range(4))
                 for j,row in enumerate(zip(*(Q[i] for i in J))))
        yield J,R
BASES = list(bases())

@cache
def fiber(z):
    out = set()
    for J,R in BASES:
        nums = [sum(a*b for a,b in zip(r[4:],z)) for r in R]
        if min(nums)<0:
            continue
        v = list(ZERO)
        for i,j in enumerate(J):
            v[j] = Fraction(nums[i],R[i][i])
        out.add(tuple(v))
    return tuple(sorted((sum(1<<j for j,a in enumerate(v) if a),v) for v in out))

@cache
def groups(z,V,residual):
    if residual:
        return [(v,) for m,v in fiber(z) if span(m)==V]
    def rec(k,common,W,ls):
        if len(ls)>=2 and not common and W==V:
            for extra in multi(ls,A-len(ls)):
                yield tuple(sorted(ls+extra))
        if len(ls)==A:
            return
        for j in range(k,len(fiber(z))):
            m,v = fiber(z)[j]
            T = meet(W,span(m))
            if meet(T,V)==V:
                yield from rec(j+1,common&m,T,ls+(v,))
    return list(rec(0,FULL,span(FULL),()))

def canonical(s,ls):
    vals = s+sum((v for g in ls for v in g),())
    f = Fraction(lcm(*(v.denominator for v in vals)),1)
    f /= gcd(*(int(v*f) for v in vals))
    ls += ((ZERO,)*A,)*(M-len(ls))
    def scale(v):
        return tuple(int(x*f) for x in v)
    s = scale(s)
    ls = tuple(tuple(map(scale,g)) for g in ls)
    def act(p):
        def perm(v):
            return tuple(v[i] for i in p)
        return perm(s), tuple(sorted(tuple(sorted(map(perm,g))) for g in ls))
    return min(act(p) for p in actions)

def candidates():
    U,S = spaces(A)
    print("spaces by dimension",sorted(Counter(map(len,U)).items()),"bases",len(BASES),flush=True)
    hist, balanced, trials = Counter(), Counter(), Counter()
    found = set()
    for V in patterns(U,S):
        has_s = bool(V[0])
        key = (len(V)-1,int(has_s))
        hist[key]+=1
        W = V if has_s else V[1:]
        z = balance(W)
        if not z:
            continue
        balanced[key]+=1
        for sign in (1,-1):
            choices = []
            for i,(v,u) in enumerate(zip(W,z)):
                a = groups(tuple(sign*x for x in u),v,has_s and i==0)
                if not a:
                    break
                choices.append(a)
            else:
                for h in product(*choices):
                    trials[key]+=1
                    s,ls = (h[0][0],h[1:]) if has_s else (ZERO,h)
                    found.add(canonical(s,ls))
    print("patterns (active, residual), balanced, products",flush=True)
    for k in sorted(hist):
        print(k,hist[k],balanced[k],trials[k])
    print("distinct candidates",len(found),flush=True)
    s = tuple(int(b[0]>0) for b in B)
    found.add(canonical(ZERO,((s,)+(ZERO,)*(A-1),)))
    return found


def rank(rows):
    piv = {}
    for r in rows:
        for i in range(len(r)):
            if not r[i]:
                continue
            if i not in piv:
                piv[i]=primitive(r,True)
                break
            p = piv[i]
            r = primitive(tuple(x*p[i]-y*r[i] for x,y in zip(r,p)))
    return len(piv)

def check(s,ls):
    if any(min(col)!=0 for group in ls for col in zip(*group)):
        raise ArithmeticError("normalization")
    if min(s)<0 or min(x for group in ls for v in group for x in v)<0:
        raise ArithmeticError("sign")
    eqs = []
    for a in product(range(A),repeat=M):
        slack = tuple(sum(line) for line in zip(s,*(g[i] for g,i in zip(ls,a))))
        if any(sum(x*y for x,y in zip(slack,w)) for w in zip(*Q)):
            raise ArithmeticError("invalid multilinear degree")
        for b,x in zip(B,slack):
            if x==0:
                eqs.append((1,)+b+tuple(int(i==j)*t for i in a for j in range(1,A) for t in (1,)+b))
    return rank(eqs),len(eqs)

def orbit(s,ls):
    def act(p):
        def perm(v):
            return tuple(v[i] for i in p)
        return perm(s),tuple(sorted(tuple(sorted(map(perm,g))) for g in ls))
    def count(t):
        return factorial(len(t))//prod(factorial(m) for m in Counter(t).values())
    return len(set(map(act,actions)))*count(ls)*prod(map(count,ls))

def main():
    import json, hashlib
    good,fail = [],Counter()
    dim=4*(1+M*(A-1))-1
    for s,ls in sorted(candidates()):
        r,t=check(s,ls)
        if r>dim:
            raise ArithmeticError("zero")
        if r==dim:
            good.append([orbit(s,ls),t,s,ls])
        else:
            fail[r]+=1
    print("discarded by tight rank",sorted(fail.items()))
    print("active inputs, nonempty residual, classes",sorted(Counter(
        (sum(any(any(v) for v in g) for g in ls),int(any(s))) for _,_,s,ls in good).items()))
    print("scenario",M,3,A,2,"rank",dim,"classes",len(good),"facets",sum(g[0] for g in good))
    data="".join(json.dumps(g,separators=(',',':'))+"\n" for g in good).encode()
    print("representatives sha256",hashlib.sha256(data).hexdigest())
    if "--save" in sys.argv:
        open("representatives.jsonl","wb").write(data)

if __name__=="__main__":
    main()
