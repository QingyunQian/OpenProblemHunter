# SPDX-License-Identifier: Apache-2.0
"""Independent real trine check using the full slack and Newton's method.
At each t, the exact unrelaxed optimum lies above the relaxed dual and
below the exhibited channel fidelity. Arithmetic uses 65 decimal digits.
"""
from decimal import Decimal as D, getcontext
getcontext().prec=65

def eye(n):
    return [[D(int(i==j)) for j in range(n)] for i in range(n)]

def outer(v):
    return [[a*b for a in v] for b in v]

def scale(a,M):
    return [[a*b for b in r] for r in M]

def add(A,B):
    return [[a+b for a,b in zip(r,s)] for r,s in zip(A,B)]

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def mul(A,B):
    return [[dot(r,c) for c in zip(*B)] for r in A]

def tr(A):
    return sum(r[i] for i,r in enumerate(A))

def inverse(A,det_only=False):
    det=D(1)
    # No pivoting needed for SPD matrices. Also checks positivity.
    n=len(A)
    rows=[r+s for r,s in zip(A,eye(n))]
    for i in range(n):
        p=rows[i][i]
        if p<=0:
            raise ValueError("not SPD")
        det*=p
        rows[i]=[x/p for x in rows[i]]
        for j in range(n):
            if j!=i:
                rows[j]=[x-rows[j][i]*y for x,y in zip(rows[j],rows[i])]
    return det if det_only else [r[n:] for r in rows]

I=eye(4)
def pair(i,j):
    return [a+b for a,b in zip(I[i],I[j])]

target=outer(scale(D(".5"),[pair(0,3)])[0])
r=D(3).sqrt()
angles=[(D(1),D(0)),(D(".5"),r/2),(D(".5"),-r/2)]
tests=[outer([x*x,x*y,y*x,y*y]) for x,y in angles]
basis=[add(outer(I[0]),outer(I[1])),add(outer(I[2]),outer(I[3])),
       [I[2],I[3],I[0],I[1]]]+[scale(-1,A) for A in tests]
def evaluate(x,lin,mu):
    if min(x[3:])<=0:
        raise ValueError("weight")
    S=target
    for a,A in zip(x,basis):
        S=add(S,scale(a,A))
    inv=inverse(S)
    T=[mul(inv,A) for A in basis]
    g=[a+mu*tr(B)+(mu/x[i] if i>=3 else D(0))
       for i,(a,B) in enumerate(zip(lin,T))]
    H=[[mu*(tr(mul(A,B))+(1/x[i]**2 if i==j and i>=3 else D(0)))
        for j,B in enumerate(T)] for i,A in enumerate(T)]
    return g,H,scale(mu,inv)

def value(x,lin,t):
    S=target
    for a,A in zip(x,basis):
        S=add(S,scale(a,A))
    if min(x[3:])<=0:
        raise ValueError("weight")
    return dot(lin,x)+t*t*(inverse(S,True)*x[3]*x[4]*x[5]).ln()

def newton(x,lin,t):
    for step in range(300):
        g,H,Z=evaluate(x,lin,t*t)
        if max(map(abs,g))<D("1e-24"):
            return x,Z
        dx=[dot(row,g) for row in inverse(H)]
        alpha=D(1)
        old=value(x,lin,t)
        for backtrack in range(200):
            y=[a+alpha*b for a,b in zip(x,dx)]
            try:
                if value(y,lin,t)>=old+alpha*dot(g,dx)/8:
                    x=y
                    break
            except ValueError:
                pass
            alpha/=2
        else:
            raise ValueError("line search")
    raise ValueError("Newton iteration",t,max(map(abs,g)))

def run(errors,expected):
    x=list(map(D,[2,2,0,".1",".1",".1"]))
    print("errors",*errors)
    for j in range(19):
        t=D(1)/(2**j)
        relaxation=t**4
        lin=[-1,-1,0]+[1-e-relaxation for e in errors]
        x,Z=newton(x,lin,t)
        lower=dot(lin,x)
        val=tr(mul(target,Z))
        assert abs(val-lower-7*t*t)<D("1e-19")
        assert lower<=expected
        if j in (4,8,12,14,18):
            print("t %.10f dual %.10f relaxed-channel %.10f"%(t,lower,val))
    assert 0<=expected-lower<D(".00001")
    print("attaining value",expected)

def verify_channel(K,errors,expected):
    # real row-major Kraus matrices
    assert abs(sum(a*a+c*c for a,b,c,d in K)-1)<D("1e-58")
    assert abs(sum(b*b+d*d for a,b,c,d in K)-1)<D("1e-58")
    assert abs(sum(a*b+c*d for a,b,c,d in K))<D("1e-58")
    assert abs(sum((a+d)**2 for a,b,c,d in K)/4-expected)<D("1e-58")
    for (x,y),e in zip(angles,errors):
        loss=sum((x*(c*x+d*y)-y*(a*x+b*y))**2 for a,b,c,d in K)
        assert abs(loss-e)<D("1e-58")
    run(errors,expected)

verify_channel([(1,0,0,0),(0,D(".5"),0,r/2)],
               [D(0),D(3)/16,D(3)/4],D(7)/16)
# A right triangle of lengths 3,4,5 in tenths.
b=[D(".3"),D(0)]
c=[D("-.3")/r,D("-.8")/r]
f=1-D(1)/3
verify_channel([(f.sqrt(),0,0,f.sqrt())]+[(v,u,u,-v) for u,v in zip(b,c)],
               [D(".09"),D(".16"),D(".25")],f)
