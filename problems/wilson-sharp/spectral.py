"""All-scale Wilson lower certificate. Standard library only, no floats."""
from collections import defaultdict
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path
import json

S = 10**12
W = 4*10**16
Q = 10**40
T = 1 << 2200
R = 1 << 790
TARGET = F("1.0203726701839950670002")
EXCLUDE = F("1.0203726701839950670008")
CAP = F(6,5)


def require(ok, why):
    if not ok:
        raise ArithmeticError(why)


def up(n,d):
    return -((-n)//d)


def atan_inv(k):
    # Alternating series at 1/k in units of T^{-1}.
    a = b = 0
    power = k
    for i in range(2000):
        d = (2*i+1)*power
        v = T if i%2 == 0 else -T
        if d > T:
            return a-1,b+1
        a += v//d
        b += up(v,d)
        power *= k*k
    raise ArithmeticError("atan")


def pmul(a,b):
    # Nonnegative intervals scaled by T.
    return a[0]*b[0]//T, up(a[1]*b[1],T)


def constants():
    a,b = atan_inv(5)
    c,d = atan_inv(239)
    pi = (16*a-4*d,16*b-4*c)
    require(3*T<pi[0]<=pi[1]<4*T,"pi")
    # exp(pi) by the positive Taylor series, tail below one unit.
    p = q = v = w = T
    for j in range(1,521):
        v = (v*pi[0])//(T*j)
        w = up(w*pi[1],T*j)
        p += v
        q += w
    require(2*4**521*T < factorial(521),"exp tail")
    return pi, (T*T//(q+1),up(T*T,p))


def coefficients(data):
    # Each entry of the two kernels is in units of 1/W.
    a,b = defaultdict(int),defaultdict(int)
    for j,k,n in data:
        require(all(type(z) is int for z in [j,k,n]) and j>=k>=0 and j>0,
                "displacement label")
        for u,v in sorted({(j,k),(k,j)}):
            for x in (u,-u):
                for y in (v,-v):
                    a[x,y] += n
    for j in (-1,1):
        b[0,j] = 17*W//40
        b[j,0] = -17*W//40
    for scale in [0,3*S//5]:
        total = sum(abs(S*a[p]+scale*b[p]) for p in set(a)|set(b))
        require(F(total,S*W)<CAP,"potential norm")
    def conv(f,g):
        out = defaultdict(int)
        for (j,k),x in f.items():
            for (l,m),y in g.items():
                out[j+l,k+m] += x*y
        return out
    return [a,b,conv(a,a),conv(a,b),conv(b,b)]


def radial_table(n, q, pi):
    # For d even and r even, enclose L_r^d(2*pi*q) in units of 1/R.
    a = 2*q*pi[0]*R//T
    b = up(2*q*pi[1]*R,T)
    for d in range(0,2*n,2):
        lo = hi = R
        u = v = 0
        row = [(lo,hi)]
        for k in range(1,2*n-1-d):
            f = (2*k-1+d)*R
            left,right = f-b,f-a
            x = min(left*hi,right*lo,left*lo,right*hi)
            y = max(left*hi,right*lo,left*lo,right*hi)
            x = (x-(k-1+d)*v*R)//(k*R)
            y = up(y-(k-1+d)*u*R,k*R)
            u,v,lo,hi = lo,hi,x,y
            if k%2==0:
                row.append((lo,hi))
        yield row


def compressed(n, kernels):
    # The matrices are symmetric on even Hermite indices.
    pi,ex = constants()
    group = defaultdict(list)
    for j,k in sorted(set().union(*kernels)):
        weights = [kernel.get((j,k),0) for kernel in kernels]
        group[j*j+k*k].append((j,k,weights))
    size = n*(n+1)//2
    accum = [[0]*size for _ in kernels]
    radii = [[0]*size for _ in kernels]
    fac = [factorial(2*i) for i in range(n)]
    pref = []
    twopi = (2*pi[0],2*pi[1])
    power = (T,T)
    for m in range(n):
        for l in range(n-m):
            x = isqrt(T*T*fac[l]//fac[l+m])
            pref.append(pmul(power,(x,x+1)))
        power = pmul(power,twopi)
    gauss = (T,T)
    last = 0
    for q,terms in sorted(group.items()):
        for _ in range(q-last):
            gauss = pmul(gauss,ex)
        last = q
        # Collect the real powers (j+ik)^(2m) before applying the radial factor.
        powers = [(1,0)]*len(terms)
        index = 0
        for m,row in enumerate(radial_table(n,q,pi)):
            weights = [0]*5
            for t,(j,k,ww) in enumerate(terms):
                re,im = powers[t]
                for h,x in enumerate(ww):
                    weights[h] += re*x
                p,r = j*j-k*k,2*j*k
                powers[t] = re*p-im*r,im*p+re*r
            active = [(i,z) for i,z in enumerate(weights) if z]
            if not active:
                index += len(row)
                continue
            for lo,hi in row:
                a,b = pmul(pref[index],gauss)
                low = (a if lo>=0 else b)*lo
                high = (b if hi>=0 else a)*hi
                for h,z in active:
                    accum[h][index] += z*low
                    radii[h][index] += abs(z)*(high-low)
                index += 1
        require(index==size,"table size")
    tables = []
    for h in range(5):
        den = T*R*(W if h<2 else W*W)
        vals = []
        for x,y in zip(accum[h],radii[h]):
            z = (x*Q+den//2)//den
            require(abs(z*den-x*Q)+y*Q<=den,"precision")
            vals.append(z)
        tables.append(vals)
    return tables

def endpoint(p,vector,tables):
    n = len(vector)+1
    u = vector+[0]
    norm2 = sum(x*x for x in u)
    h = [(4*j+1)*x*Q*S for j,x in enumerate(u)]
    for j in range(n-1):
        t = p*isqrt((2*j+1)*(2*j+2)*Q*Q)
        h[j] += t*u[j+1]
        h[j+1] += t*u[j]
    a,b,c,d,e = tables
    v = [0]*n
    w = 0
    k = 0
    for i in range(n):
        for j in range(n-i):
            l = i+j
            x = S*a[k]+p*b[k]
            y = S*S*c[k]+2*S*p*d[k]+p*p*e[k]
            v[l] += x*u[j]
            if i:
                v[j] += x*u[l]
            w += (2 if i else 1)*u[l]*u[j]*y
            k += 1
    error = F(10**10,Q)
    mean = F(sum(x*(y+z) for x,y,z in zip(u,h,v)),norm2*S*Q)
    moment = F(w*Q + sum(x*(x+2*y) for x,y in zip(h,v)),norm2*S*S*Q*Q)
    var = moment+error-(mean-error)**2
    gap = 5*F(isqrt((S*S-p*p)*Q*Q),S*Q)-CAP-(mean+error)
    require(mean>error and var>=0 and gap>0,"Temple")
    return mean-error-var/gap,mean,var


def fmt(x,n=26):
    return str(x.numerator*10**n//x.denominator)


def check():
    raw,rows = json.loads(Path('dual.json').read_text())
    n = len(rows[0][1])+1
    require(2<=n<=300 and rows[0][0]==0 and rows[-1][0]==3*S//5,"mesh")
    tables = compressed(n,coefficients(raw))
    old = None
    margin = F(1)
    cut = None
    for p,coeff in rows:
        require(type(p) is int and 0<=p<=3*S//5 and len(coeff)==n-1 and
                coeff[0]!=0 and all(type(z) is int for z in coeff),"trial")
        low,mean,var = endpoint(p,coeff,tables)
        s = F(p,S)
        if old is None:
            print("central mean, variance, lower in 1e-26 units rounded down",
                  fmt(mean),fmt(var),fmt(low))
        else:
            r,bound = old
            require(r<s,"ordered mesh")
            m = (r+s)/2
            for x,y in [(r,bound),(s,low)]:
                require(y>0,"positive lower bound")
                level = EXCLUDE if r >= F(1,10**10) else TARGET
                if level == EXCLUDE and cut is None:
                    cut = r
                value = (1-m*m)*y*y-level**2*(1-m*x)**2
                margin = min(value,margin)
                if value<=0:
                    print("failed cell",r,s,"endpoint",x,"margin units",fmt(value))
                    raise ArithmeticError("tangent test")
        old = s,low
    pi,ex = constants()
    require(1+F(ex[0],T)>EXCLUDE>TARGET>1,"outer scale")
    require(cut is not None and cut<F(2,10**10),"scale exclusion")
    print("excluded absolute scale parameters from",cut,"onward")
    print("Hermite dimension",n-1,"nodes",len(rows),"minimum squared margin in 1e-26 units",fmt(margin))
    print("verified strict global lower bound",TARGET)


if __name__ == "__main__":
    check()
