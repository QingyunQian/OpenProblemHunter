"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
from math import *
import cmath
from itertools import product
def check(a):
    if not a:raise ValueError
def deck(j,i):
    if i<2:return i,1
    if i<6:return i,-1
    return (i,-1) if (i-6)//8==j else (i^1,1)
def apply(j,v):
    ans=[0]*22
    for i,x in enumerate(v):
        k,s=deck(j,i)
        ans[k]+=s*x
    return ans
def dif(x,y):return [u-v for u,v in zip(x,y)]
def proj(v):return dif(dif(v,apply(0,v)),apply(1,dif(v,apply(0,v))))
for i in range(22):
    e=[int(i==k) for k in range(22)]
    for j in range(2):check(apply(j,apply(j,e))==e)
    check(apply(0,apply(1,e))==apply(1,apply(0,e)))
    p=proj(e)
    check(proj(p)==[4*a for a in p])
    check(p==([0]*22 if i<2 else [4*x for x in e] if i<6 else [2*(e[k]-e[k^1]) for k in range(22)]))
xs=(0,2,5,9)
ys=(0,3,7,12)
ds=(.001,-.002)
hs=(.04,.05)
def poly(x,a,i):
    return (x-a[2*i])*(x-a[2*i+1])
def quad(x,y,i):
    return poly(x,xs,i)*poly(y,ys,i)+hs[i]**2*(1+ds[i]*x*y)
def invseries(z):
    p=1
    total=1
    for j in range(1,9):
        p*=-(2*j-1)*z/(2*j)
        total+=p
    return total
def path(a,i,n):
    center=(a[i]+a[i+1])/2
    radius=(a[i+1]-a[i])/2+.4
    out=[]
    for j in range(n):
        u=radius*cmath.exp(2j*pi*j/n)
        x=center+u
        factor=cmath.sqrt(prod(x-b for b in a))
        if j and abs(factor-previous)>abs(factor+previous):factor=-factor
        previous=factor
        out.append((x,2j*pi*u/(n*factor)))
    return out
def torus(a,b,n,series):
    f=invseries if series else lambda z:1/cmath.sqrt(1+z)
    val=0j
    for (x,p),(y,q) in product(path(xs,a,n),path(ys,b,n)):
        term=p*q
        for i in range(2):
            t=hs[i]**2*(1+ds[i]*x*y)/(poly(x,xs,i)*poly(y,ys,i))
            check(abs(t)<.02)
            term*=f(t)
        val+=term
    return 4*val # both base loops are traversed twice
def coeff(i,a,b,U,V):
    d=ds[i]
    A,B=xs[2*i:2*i+2]
    x=(A+B+(-1)**(1-a)*cmath.sqrt((A-B)**2+4*U))/2
    C,D=ys[2*i:2*i+2]
    y=(C+D+d*x*V+(-1)**(1-b)*cmath.sqrt((C-D)**2+4*V+(2*(C+D)+d*x*V)*d*x*V))/2
    l=1+d*x*y
    return cmath.sqrt(l)/((2*x-A-B)*(2*y-C-D-d*x*V)*cmath.sqrt(quad(x,y,1-i)))* (1 if quad(x,y,1-i).real>0 else (1 if quad(x,y,1-i).imag>=0 else -1))
def sphere(i,a,b,series):
    h=hs[i]
    f=lambda U,V:coeff(i,a,b,U,V)
    if series:
        n=24
        R=.18
        pw=1
        val=0j
        roots=[cmath.exp(2j*pi*j/n) for j in range(n)]
        grid=[(u*v,f(R*u,R*v)) for u,v in product(roots,repeat=2)]
        for k in range(6):
            if k:pw*=(-h*h/R**2)*(2*k)/(2*k+1)
            val+=pw*sum(t/w**k for w,t in grid)/n**2
    else:
        val=0j
        for j in range(96):
            z=(2*j+1)/96-1
            for l in range(28):
                U=h*sqrt(1-z*z)*cmath.exp(2j*pi*l/28)
                val+=f(U,-U.conjugate())/(96*28)
    return 8j*pi*h*val
def report(name,a,b):
    err=abs(a-b)/abs(b)
    print(name,"%.9g%+.9gj"%(a.real,a.imag),"relative discrepancy %.2g"%err)
    check(err<3e-6 and abs(a)>1e-8)
for a,b in product(range(2),repeat=2):
    report("product %d%d"%(a,b),torus(a,b,160,True),torus(a,b,224,False))
for i,a,b in product(range(2),repeat=3):
    report("node %d%d%d"%(i,a,b),sphere(i,a,b,True),sphere(i,a,b,False))
print("Issue 5001 revision checks passed")
