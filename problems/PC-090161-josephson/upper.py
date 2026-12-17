"""Finite, exact rational certificate of the two scalar comparison signs."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import comb, prod
from pathlib import Path

C = F(36181,50000)
UNIT = 10**16
STOP = 1101

def check(ok,*msg):
    if not ok:
        raise ArithmeticError(*msg)

def load():
    heads, prices = [], defaultdict(list)
    for line in Path(__file__).with_name('weights.txt').read_text().splitlines():
        if line.startswith('#'):
            continue
        h,nodes,ks,q,t,cap,weight = line.split('|')
        h = int(h)
        nodes = list(map(int,nodes.split()))
        ks = list(map(F,ks.split()))
        q,t,cap,weight = map(F,[q,t,cap,weight])
        check(h in (1,3) and 0 <= q < 1 and min(cap,weight,*ks) > 0)
        check(nodes == sorted(set(nodes)) and 2 <= len(nodes) == len(ks) <= 3)
        v = [F(j-h,j+h) for j in nodes]
        cost = 0
        for j,k,u in zip(nodes,ks,v):
            check(7 <= j <= 29 and j%2 == 1)
            z = (1-u*u)*(1-t*u/(1-q*u))**2
            z *= prod(w*(1-u*w)/(w-u) for w in v if w!=u)
            cost += z*z/k
            prices[j].append((k,cap,weight))
        b = prod(v)*(1+t*t/(1-q*q))
        check(0 < b < 1 and cost > 0)
        heads.append((h,b,1/cost,cap,weight))
    for j,rows in prices.items():
        check(sum(k*s for k,m,s in rows)+2*max(m/k for k,m,s in rows)<C,'slope',j)
        check(all(k*F(STOP**2-j*j,STOP**2+j*j)**2>m for k,m,s in rows))
    check(len(heads)==20)
    return heads,prices

def polyder(p):
    return [j*p[j] for j in range(1,len(p))]

def D(p):
    g=polyder(p)
    return [x-y for x,y in zip(g+[0,0],[0,0]+g)]

def bern(p):
    n=len(p)-1
    return max(abs(sum(F(comb(k,j),comb(n,j))*p[j] for j in range(k+1))) for k in range(n+1))

def tail(prices):
    P=[0,0,-C,0,1]
    for p,K in [(P,4),(D(P),16)]:
        g=D(p)
        check(bern([x-y for x,y in zip(D(g),g+[0])]) < K)
        check(5*bern(polyder(p))+2*bern(polyder(polyder(p))) < 144)
    def atan(x,n):
        return sum((-1)**j*F(1,(2*j+1)*x**(2*j+1)) for j in range(n))
    pi0=16*atan(5,10)-4*atan(239,5)
    I=(32-9*pi0)/12-C*(2-pi0/2)
    check(C<F(3,2) and I < -F(1,10000))
    capsum=sum(m*s for rows in prices.values() for k,m,s in rows)
    check(-F(STOP,20000)+F(36,STOP)+capsum < 0)
    check(2*F(STOP**2-1,STOP**2+1)**2>C)
    print('tail certified from',STOP,'with total price budget',capsum)

@lru_cache(4096)
def base(x):
    # Round once per term toward +infinity, using integer division.
    a=x.numerator**2
    z=x.denominator**2
    c,d=C.numerator,C.denominator
    f=g=0
    for r in range(1,int(x)+1,2):
        m=a-r*r*z
        n=a+r*r*z
        y=m*m
        w=n*n
        f -= (UNIT*y*(c*w-d*y))//(d*w*w)
        if r>1:
            g -= (UNIT*2*m*(w-y)*(c*w-2*d*y))//(d*w*w*n)
    return F(f,UNIT),F(g,UNIT)

def enclose(x,y,count,heads,prices):
    fx,gx=base(x)
    fy,gy=base(y)
    err=count*((y-x)/x)**2/8
    f=max(fx,fy)+4*err
    g=max(gx,gy)+16*err
    for j,rows in prices.items():
        if y<=j:
            continue
        u0=max(0,(x*x-j*j)/(x*x+j*j))
        u1=(y*y-j*j)/(y*y+j*j)
        for k,m,s in rows:
            f+=s*min(m,k*u1*u1)
            if k*u0*u0<=m:
                g+=s*2*k*u1
    for h,b,L,m,s in heads:
        f-=s*min(m,L*max(0,(x-h)/(x+h)-b)**2)
    return f,g

def certify():
    heads,prices=load()
    check(F(16,25)<C and F(18,25)<C and STOP%2==1)
    tail(prices)
    leaves=depth=0
    for r in range(3,STOP,2):
        work=[(F(r),F(r+2),0)]
        while work:
            x,y,d=work.pop()
            f,g=enclose(x,y,(r+1)//2,heads,prices)
            if f<0 and (y<=6 or g<0):
                leaves+=1
                depth=max(depth,d)
            else:
                check(d<28,'cell unresolved',x,y,float(f),float(g))
                z=(x+y)/2
                work.extend([(x,z,d+1),(z,y,d+1)])
    print('certified subintervals',leaves,'maximum depth',depth)
    print('PASS: alpha <=',3*C/2-1)

if __name__=='__main__':
    certify()
