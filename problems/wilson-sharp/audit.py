"""Second check. Evaluate at rational nodes and integrate by exact quadrature."""
from fractions import Fraction as Q
from math import comb, factorial, prod
from pathlib import Path
import json


def quadrature(n):
    # Find weights by requiring exactness on each monomial.
    a = [[Q(i,n)**k for i in range(n+1)]+[Q(1,k+1)] for k in range(n+1)]
    for i in range(n+1):
        s = a[i][i]
        a[i] = [x/s for x in a[i]]
        for j in range(n+1):
            if i != j:
                c = a[j][i]
                a[j] = [x-c*y for x,y in zip(a[j],a[i])]
    return [row[-1] for row in a]


def corr(seq):
    return [sum(a*b for a,b in zip(seq,seq[shift:]))
            for shift in range(0,len(seq),2)]


def verify():
    m,d,s,half = json.loads(Path("poly.json").read_text())
    if (m,d,s,len(half)) != (40,8,10**17,5760) or not all(type(x)==int for x in half):
        raise ValueError("expected integer sample vector")
    n = 4*d+2
    radius = len(half)//d
    H = s*factorial(d)*n**d
    max_error = 0
    WA = WD = Q(0)
    for k,weight in enumerate(quadrature(n)):
        # v = p/H and dv/dt = g/H at local coordinate t=k/n
        p,g = [],[]
        for j in range(d+1):
            factors = [k*d-i*n for i in range(d+1) if i!=j]
            c = (-1)**(d-j)*comb(d,j)
            p.append(c*prod(factors))
            g.append(c*n*d*sum(prod(factors[:i]+factors[i+1:]) for i in range(d)))
        a0 = d0 = 0
        for r in range(m):
            vals,axis,der = [],[],[]
            for l in range(-radius+r,radius,m):
                knots = [half[abs(l*d+j)] if abs(l*d+j)<len(half) else 0 for j in range(d+1)]
                u = sum(x*y for x,y in zip(p,knots))
                vals.append(u)
                axis.append((l*n+k)*u)
                der.append(sum(x*y for x,y in zip(g,knots)))
            c = corr(vals)
            max_error = max(max_error,abs(c[0]-H*H)+2*sum(map(abs,c[1:])))
            z = [2*H*H-c[0]]+[-2*x for x in c[1:]]
            a0 += sum(x*y for x,y in zip(z,corr(axis)))
            d0 += sum(x*y for x,y in zip(z,corr(der)))
        WA += weight*a0/(H**4*m**3*n**2)
        WD += weight*d0*m/H**4
    # Bound the interpolation norm at 17 distinct nodes. The independent
    # moment equations above still use all 35 nodes.
    nodes = [0,1,2,3,5,8,11,14,17,20,23,26,29,31,32,33,34]
    require = len(set(nodes))==2*d+1 and min(nodes)>=0 and max(nodes)<=n
    if not require:
        raise ValueError("interpolation nodes")
    den = [prod(abs(i-j)*10 for i in nodes if i!=j) for j in nodes]
    bound = Q(0)
    for k in range(10*n):
        dist = [max(abs(k-10*i),abs(k+1-10*i)) for i in nodes]
        p = prod(dist)
        bound = max(bound,sum(Q(p,a*b) for a,b in zip(dist,den)))
    if bound >= 100:
        raise ArithmeticError("interpolation factor")
    err = Q(max_error*100,H*H)
    if not (0 < err < Q(1,10**12) and WA>0 and WD>0):
        raise ArithmeticError("bad quadrature or defect")
    upper = 4*WA*WD/(1-err**2)**2
    print("norm defect below 1e-12",err < Q(1,10**12))
    if upper >= Q("1.0203726701839950670008")**2:
        raise ArithmeticError("area check")
    print("quadrature verifies J < 1.0203726701839950670008")


if __name__ == "__main__":
    verify()
