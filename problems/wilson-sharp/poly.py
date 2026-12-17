"""Exact upper bound by piecewise polynomials and a folded norm certificate."""
from math import comb, factorial, lcm
from fractions import Fraction as Q
from pathlib import Path
import json


def mul(p,q):
    out = [0]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        if a:
            for j,b in enumerate(q):
                out[i+j] += a*b
    return out


def interpolation(d):
    # d! times the cardinal polynomials for j/d in ascending powers.
    result = []
    for j in range(d+1):
        poly = [(-1)**(d-j)*comb(d,j)]
        for i in range(d+1):
            if i != j:
                poly = mul(poly,[-i,d])
        result.append(poly)
    return result


def certify(m,d,scale,half):
    if not all(type(x) is int for x in [m,d,scale,*half]):
        raise ValueError("integers required")
    if min(m,d,scale,len(half)) < 1 or len(half)%(m*d):
        raise ValueError("bad mesh")
    # half omits the support endpoint, whose value is zero.
    R = len(half)//(m*d)
    values = [0]+half[:0:-1]+half+[0]
    basis = list(zip(*interpolation(d)))
    den = factorial(d)*scale
    A,D = 0,0
    FA,FD = [],[]
    common = lcm(*range(1,4*d+4))
    def integral(p):
        return sum(x*(common//(i+1)) for i,x in enumerate(p))
    pieces = []
    for l in range(-R*m,R*m):
        start = (l+R*m)*d
        v = values[start:start+d+1]
        p = [sum(x*y for x,y in zip(v,col)) for col in basis]
        if p[0]!=v[0]*factorial(d) or sum(p)!=v[-1]*factorial(d):
            raise ArithmeticError("endpoints")
        pieces.append(p)
        a = mul([l,1],p)
        g = [k*c for k,c in enumerate(p) if k]
        FA.append(a)
        FD.append(g)
        A += integral(mul(a,a))
        D += integral(mul(g,g))
    A = Q(A,common*m**3*den**2)
    D = Q(m*D,common*den**2)

    # Power to Bernstein conversion of the correlations on each cell.
    t = 2*d
    bden = lcm(*(comb(t,i) for i in range(t+1)))
    table = [[comb(j,i)*(bden//comb(t,i)) for i in range(j+1)]
             for j in range(t+1)]
    lower = []
    EA,ED = 0,0
    def corr(row,k):
        c = [0]*(2*len(row[0])-1)
        for p,q in zip(row,row[2*k:]):
            c = [x+y for x,y in zip(c,mul(p,q))]
        return c
    for r in range(m):
        row = pieces[r::m]
        lo = 0
        for j in range(R):
            c = corr(row,j)
            weight = 2 if j else 1
            EA += weight*integral(mul(c,corr(FA[r::m],j)))
            ED += weight*integral(mul(c,corr(FD[r::m],j)))
            B = [sum(x*y for x,y in zip(col,c)) for col in table]
            lo += max(abs(x-den**2*bden) for x in B) if j == 0 else 2*max(map(abs,B))
        lower.append(lo)
    delta = Q(max(lower),den**2*bden)
    b = 1-delta
    if b<=0:
        raise ValueError("insufficient radial bound")
    EA = Q(EA,common*m**3*den**4)
    ED = Q(m*ED,common*den**4)
    bound = 4*(2*A-EA)*(2*D-ED)/(1-delta**2)**2
    return A,D,b,min(4*A*D/b**2,bound)


if __name__ == "__main__":
    m,d,scale,half = json.loads(Path("poly.json").read_text())
    A,D,b,u = certify(m,d,scale,half)
    if u >= Q("1.0203726701839950670008")**2:
        raise ArithmeticError("target not verified")
    from bounds import root
    hi = root(u,90)[1]
    digits = 10**22
    top = -((-hi.numerator*digits)//hi.denominator)
    print("pieces",2*len(half)//d,"degree",d,"support radius",len(half)//(m*d))
    print("folded squared norm >=",b)
    print("area <=",str(top)[:-22]+"."+str(top)[-22:])
    print("exact squared upper bound",u)
