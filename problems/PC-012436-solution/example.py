# SPDX-License-Identifier: Apache-2.0
"""Tardigrade. Exact quartic example, degree-nine test, character basis and series."""
from itertools import product
import sympy as s
M, i = s.Matrix, s.I
k,m,n,h,t,u=s.symbols('k m n h t u')
X=[k,m,n,h]
K=M([1,2,3,4])
Y=M([0,1,0,i])
Z=M([1,0,0,i])
x=M([h/2,0,k,m])+t*Y
y=M([0,h/2,s.Rational(5,2)*h-k,n])+u*Z
v=h*K-x-y
sq=lambda a: a.dot(a).expand()
q1,q2,q3=map(sq,(x,y,v))
a,b=q1.coeff(t),q2.coeff(u)
A=q1.subs(t,0)
B=q2.subs(u,0)
F=s.cancel(a*b*q3.subs({t:-A/a,u:-B/b})).expand()
print('quartic terms',len(s.Poly(F,*X).terms()))
assert s.Poly(F,*X).is_homogeneous
assert s.cancel((q1.subs(t,-A/a)+q2.subs(u,-B/b)))==0
r=s.symbols('x:8')
xx,yy=M(r[:4]),M(r[4:])
coords=M([1-2*xx[0],1-2*yy[1],1-2*(K-xx-yy)[2],xx[2],xx[3]-i*xx[1],yy[3]-i*yy[0],xx[1],yy[0]])
print('J',1/coords.jacobian(r).det())
nodes=[(0,0,1,0),(0,1,0,0),(1,i,-i,0),(1,-i,i,0)]
for pt in nodes:
    d=dict(zip(X,pt))
    assert all(s.expand(F.diff(j).subs(d))==0 for j in X)
    assert s.hessian(F,X).subs(d).rank()==3
print('PASS four ordinary nodes')
poly=s.Poly(F.subs(i,10),*X)
def pivots(cols,p):
    dic={}
    ids=[]
    for j,c in enumerate(cols):
        v={k:a%p for k,a in c.items() if a%p}
        while v:
            m=min(v)
            if m not in dic:
                dic[m]={k:a*pow(int(v[m]),-1,p)%p for k,a in v.items()}
                ids.append(j)
                break
            s=v[m]
            for k,a in dic[m].items():
                y=(v.get(k,0)-s*a)%p
                if y: v[k]=y
                else: v.pop(k,None)
    return ids
ps=list(product(range(4),repeat=3))
keys=[a for a in product(range(1,4),repeat=3) if sum(a)%4]
mats=[{a:pow(10,sum(u*v for u,v in zip(a,r)),101) for a in keys} for r in ps]
pivs=pivots(mats,101)
assert len(keys)==len(pivs)==21
print('PASS Pham pivots (lexicographic, zero based)',pivs)
def mon(d,n=4):
    if n==1:
        yield (d,)
    else:
        for i in range(d+1):
            for v in mon(d-i,n-1):
                yield (i,)+v
def cols():
    for t in X:
        G=poly.diff(t).as_dict()
        for a in mon(6):
            yield {tuple(i+j for i,j in zip(b,a)):int(c) for b,c in G.items()}
rank=len(pivots(cols(),101))
print('degree-9 Jacobian-column rank',rank)
assert rank==216
print('PASS singular scheme degree-nine bound')
# Gamma expansion. Map a -> rational Gaussian prefactor of
# prod_j<3 Gamma((a_j+1)/4) / Gamma(1-(a_3+1)/4)
def coefficients(F,r,k):
    G = sum(x**4 for x in X[:3])-X[3]**4
    U=s.Poly(F-G,*X)**k
    out={}
    for a,c in U.terms():
        if any(t%4==3 for t in a): continue
        z=(-1)**k*c/(64*s.factorial(k))
        for j in range(3):
            z*=s.I**(r[j]*(a[j]+1))*(1-s.I**(a[j]+1))
        out[a]=s.expand(z)
    return out
assert coefficients(F,ps[0],0)=={(0,0,0,0):(-1-s.I)/32}
for k in (1,2):
    terms=coefficients(F,ps[0],k)
    a=min(terms)
    print('order',k,'monomials',len(terms),'first term',a,terms[a])
