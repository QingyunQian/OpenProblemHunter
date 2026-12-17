"""Optional independent lower audit with complex ball arithmetic (python-flint 0.8.0)."""
from flint import arb, acb, arb_mat, ctx
from pathlib import Path
from collections import defaultdict
import json

ctx.prec = 1152


def need(t):
    if not t:
        raise ValueError("ball check failed")


def full(j,k,n,roots):
    # Complex generating function exp(XY+zX-conj(z)Y-|z|^2/2).
    z = (2*arb.pi()).sqrt()*acb(j,k)
    col = [(-arb.pi()*(j*j+k*k)).exp()*acb(1)]
    for t in range(1,2*n-1):
        col.append(col[-1]*z/roots[t])
    result = [b.real for b in col[::2]]
    for t in range(1,2*n-1):
        col = [((-z.conjugate())*w+(roots[r]*col[r-1] if r else 0))/roots[t]
               for r,w in enumerate(col)]
        if not t%2:
            result.extend(b.real for b in col[::2])
    return arb_mat(n,n,result)


def kernel(data,t):
    w = defaultdict(int)
    for j,k,c in data:
        for a,b in set([(j,k),(k,j)]):
            p = arb(c)/10**16
            if (a,b)==(0,1):
                p += 17*t/20
            if (a,b)==(1,0):
                p -= 17*t/20
            for x in [a,-a]:
                for y in [b,-b]:
                    w[x,y] += p/4
    need(sum(map(abs,w.values()))<arb(6)/5)
    square = defaultdict(int)
    for (a,b),x in w.items():
        for (j,k),y in w.items():
            square[abs(a+j),abs(b+k)] += x*y
    return square


def run():
    labels,mesh = json.loads(Path('dual.json').read_text())
    n = len(mesh[0][1])+1
    need(n==147 and len(mesh)==68 and mesh[0][0]==0 and mesh[-1][0]==600000000000)
    h = arb(3)/5
    kernels = [kernel(labels,t) for t in (0,h,-h)]
    # Recompute the entire expectation of V^2 at three scales.
    W = [arb_mat(n,n) for _ in kernels]
    roots = [arb(i).sqrt() for i in range(2*n)]
    V,B = arb_mat(n,n),arb_mat(n,n)
    raw = {(u,v):arb(c)/10**16 for j,k,c in labels for u,v in [(j,k),(k,j)]}
    keys = set(raw)|set(kernels[0])
    for j,k in sorted(keys):
        X = full(j,k,n,roots)
        for i,g in enumerate(kernels):
            W[i] += X*g.get((j,k),0)
        if (j,k) in raw:
            V += X*raw[j,k]
        if (j,k) in [(0,1),(1,0)]:
            B += X*(k-j)*17/20
    H,L = arb_mat(n,n),arb_mat(n,n)
    for i in range(n):
        H[i,i] = 1+4*i
        if i:
            L[i-1,i] = L[i,i-1] = roots[2*i]*roots[2*i-1]
    def inner(x,y):
        return (x.transpose()*y)[0,0]
    old = None
    for p,z in mesh:
        t = arb(p)/10**12
        x = arb_mat(n,1,z+[0])
        x = x/inner(x,x).sqrt()
        y = (H+t*L)*x
        g = (V+t*B)*x
        mu = inner(x,g+y)
        r = t/h
        F = (1-r*r)*W[0]+(r*(r+1)/2)*W[1]+(r*(r-1)/2)*W[2]
        residual = inner(y,y+2*g)+inner(x,F*x)-mu**2
        gap = 5*(1-t*t).sqrt()-arb(6)/5-mu
        need(gap>0 and residual>0)
        lower = mu-residual/gap
        if p==0:
            print("central lower",lower.str(27))
        else:
            u,b,q = old
            need(u<t)
            r = (u+t)/2
            a = arb("1.0203726701839950670002" if q<100 else "1.0203726701839950670008")
            for s,val in [(u,b),(t,lower)]:
                need(val*(1-r*r).sqrt()>a*(1-s*r))
        old = t,lower,p
    print("complex ball audit passed for",len(mesh),"nodes")


if __name__=="__main__":
    run()
