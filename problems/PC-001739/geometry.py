"""Build the integer geometry instance and check the chamber restrictions."""
from itertools import combinations
from math import isqrt
from fractions import Fraction as F
import sys

S = 10**15
P = 10**6
N, K, M = 80, 160, 64

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def cross(x,y):
    a,b,c=x
    d,e,f=y
    return b*f-c*e, c*d-a*f, a*e-b*d

def unit(x):
    ss = dot(x,x)
    assert ss > 0
    return tuple((1 if a>=0 else -1)*isqrt((a*S)**2//ss) for a in x)

def mix(c,b):
    return tuple(dot(c,v) for v in zip(*b))

def node(x,y,t):
    return mix((1000-t,t),(x,y))

def check_edges(I,D,H):
    axes=(I,D,H)
    probes=[unit(mix(a,axes)) for a in [(17710,50600,35555),(3728,0,6272),(39,61,0)]]
    lim=979139
    assert max(dot(p,w) for p in probes for w in axes)*10**6 < lim*S*S
    # Test Bernstein coefficients of (p.x)^2 - lim^2 |x|^2 on each interval.
    def neg(p,x,y):
        return dot(p,x)*dot(p,y)*10**12 < lim**2*S*S*dot(x,y)
    for x,y in [(I,H),(H,D),(D,I)]:
        for i in range(1000):
            if x==D and y==I and 513<=i<530:
                continue
            a,b=node(x,y,i),node(x,y,i+1)
            assert any(neg(p,a,a) and neg(p,a,b) and neg(p,b,b) for p in probes)
    print("Chamber side exclusions passed")

def geometry():
    g=(S+isqrt(5*S*S))//2
    icos=[]
    for a in (-S,S):
        for b in (-g,g):
            t=(0,a,b)
            for k in range(3):
                icos.append(unit(t[k:]+t[:k]))
    I=unit((0,S,g))
    J=unit((S,g,0))
    D=unit((1,1,1))
    H=unit(mix((1,1),(I,J)))
    check_edges(I,D,H)
    edges=[p for p in combinations(icos,2) if dot(*p)>4*S*S//10]
    tris=[p for p in combinations(icos,3) if all(e in edges for e in combinations(p,2))]
    assert (len(edges),len(tris))==(30,20)
    points=[(x,x) for x in icos]
    points.extend((x,x) for x in (unit(mix((1,1),p)) for p in edges))
    for face in tris:
        d=unit(mix((1,1,1),face))
        points.append((d,d))
        for p in face:
            points.append((unit(node(d,p,513)),unit(node(d,p,530))))
    assert len(points)==122
    # Restrict to one member of each antipodal pair.
    assert all((tuple(-t for t in x),tuple(-t for t in y)) in points for x,y in points)
    points=[(x,y)for x,y in points if x>(0,0,0)]
    assert len(points)==61
    return (I,D,H),points

def circle():
    # Four halvings from pi/2 give pi/32.
    c=0
    for _ in range(4):
        cp=c
        c=isqrt((S*S+cp*S)//2)
    s=isqrt((S*S-cp*S)//2)
    x,y=S,0
    for _ in range(M):
        yield x,y
        x,y=(x*c-y*s)//S,(x*s+y*c)//S

def emit(path):
    axes,points=geometry()
    cs=list(circle())
    with open(path,'w',encoding='ascii') as f:
        def write(x):
            print(*(a*P//S for a in x),file=f)
        print(N,K,M,len(points),file=f)
        for a,b in points:
            write(a+b)
        for i in range(N+1):
            for j in range(N+1-i):
                w=unit(mix((i,j,N-i-j),axes))
                u=unit((-w[1],w[0],0))
                v=unit(cross(w,u))
                write(w)
                for c,s in cs:
                    write(tuple((a*c+b*s)//S for a,b in zip(u,v)))
    print("Integer grid written",N,K,M)

def visibility():
    v=F(49105,100000)
    a,b=F(5,1000),F(2,10000)
    answer=v*(1+(2*a-b)/3)/(1+v*(2*a+7*b)/3)
    assert answer>F(4917,10000)
    print("W lower",answer,float(answer))
    assert (1-b)**2+((1+a)**2-(1-b)**2)*F(18,100)**2 < 1
    assert F(97926,100000)*(a+a*a/2)<F(51,10000)
    # Upper bound the GHZ visibility with signed integer arithmetic.
    # The Bell coefficients and the integer local bound are checked by audit.cpp.
    coef=[3907808139,4915849344,-3422897640,6337527936,2605205426,-2241495360,-1597352232,-4709652288]
    def cos_interval(k,m):
        if k==0: return S,S
        if k*2==m: return 0,0
        if k*2>m:
            a,b=cos_interval(m-k,m)
            return -b,-a
        a,b=cos_interval(k,m//2)
        return isqrt((S*S+a*S)//2),1+isqrt((S*S+b*S)//2)
    q=256*sum((1 if i==0 else 2)*a*cos_interval(i,16)[a<0] for i,a in enumerate(coef))
    ub=F(2000797767168*S,q)
    print("GHZ upper",ub,float(ub))
    assert ub < F(4916,10000)
if __name__=='__main__':
    if not __debug__: raise RuntimeError("Use standard Python without -O")
    visibility()
    emit(sys.argv[1] if len(sys.argv)>1 else "grid.txt")
