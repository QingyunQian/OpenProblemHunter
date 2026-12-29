"""A_d toric flux. Solve the ansatz over Q(t) by orbit coefficients."""
import sympy as s
from itertools import product,combinations,permutations
from math import factorial as fac,prod
t=s.Symbol("t")
def solve(d):
    N=d+1
    zero=(0,)*N
    def wt(r):return sum(x for x in r if x>0)
    def add(r,v):return tuple(x+y for x,y in zip(r,v))
    def neg(r):return tuple(-x for x in r)
    def dot(r,v):return sum(x*y for x,y in zip(r,v))
    A={}
    eq=[]
    var=[]
    for r in product(range(-d,d+1),repeat=N):
        if sum(r) or wt(r)>d or r==zero or r in A:continue
        values=sorted(set(r))
        z=s.symbols('a%d:%d'%(len(var),len(var)+len(values)))
        var.extend(z)
        m=dict(zip(values,z))
        for u in sorted(set(permutations(r))):
            v=tuple(m[i] for i in u)
            if u in A:eq.extend(i-j for i,j in zip(v,A[u]))
            A[u]=v
            A[neg(u)]=neg(v)
        eq.append(sum(A[r]))
        if wt(r)==d and 0 in r:
            eq.append(sum(m[j] for j in r if j>0))
            eq.append(m[0])
    D={r:1 for r in A if wt(r)==1}
    D[zero]=N-t
    lhs={}
    for r,v in A.items():
        for u,h in D.items():
            k=add(r,u)
            lhs[k]=lhs.get(k,0)+h*(dot(r,v)-d*dot(u,v))
    c=s.symbols("c:"+str(d+1))
    var.extend(c)
    powers={zero:1}
    for j in reversed(range(d+1)):
        for r,h in powers.items():lhs[r]=lhs.get(r,0)-c[j]*fac(j)*h
        nex={}
        for r,h in powers.items():
            for u,w in D.items():
                k=add(r,u)
                nex[k]=nex.get(k,0)+w*h
        powers=nex
    eq.extend(set(s.expand(e) for e in lhs.values()))
    print("d",d,"unknowns",len(var),"constraints",len(eq),flush=True)
    mat=s.linear_eq_to_matrix(eq,var)[0]
    for b in mat.nullspace():
        if b[-1]==0:continue
        b=[s.factor(x*t**(d-1)*prod(t-i**2 for i in range(N%2 or 2,N+1,2))/b[-1]) for x in b]
        subs=dict(zip(var,b))
        assert all(s.cancel(e.subs(subs))==0 for e in eq)
        print("Picard-Fuchs coefficients",b[-N:])
        flux=0
        for r,v in A.items():
            if wt(r)!=d or 0 in r:continue
            k=sum(i>0 for i in r)
            h=s.Rational(N,k*(N-k))*sum(a for a,i in zip(v,r) if i>0)
            flux+=h*prod(fac(abs(i)-1) for i in r)/fac(d-1)**2
        print("flux",s.factor(flux.subs(subs)))
        assert s.cancel(flux.subs(subs)+fac(N))==0
        for r,v in sorted(A.items()):
            if tuple(sorted(r))==r and r<=tuple(sorted(neg(r))):
                print(r,tuple(subs[x] for x in v) if all(x in subs for x in v) else tuple(x.subs(subs) for x in v))
        return
    raise AssertionError("No certificate")
for d in (2,3):solve(d)
