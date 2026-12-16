# SPDX-License-Identifier: Apache-2.0
"""PC-90037. Exact finite-record ambiguities for pulsed Pauli textures.
Python 3.11+, standard library. Run python3 -I verify.py --self-test or
python3 -I verify.py --example > test.json and python3 -I verify.py test.json

All times are divided by T. Momentum coordinates are divided by 2*pi.
A JSON object specifies B=Omega*T/pi, A=L*T, gap=gamma/pi, radius=delta/pi,
dt=Delta/T, eps=epsilon and two lists X,Y whose Cartesian product is the
net. times begins at 0 and ends at 1. Each list is strictly increasing.
Scalars are integers or strings "p/q", numerator and denominator <=10^9
in magnitude. The net has at most 32x32 points. Up to 128 sample gaps.
maps is a list of at most eight periodic n by n square arrays of nonzero
integer triples v (2<=n<=20, entries -1000..1000). First index x. Affinely
interpolate on triangles split along each lower-left to upper-right diagonal
then normalize, giving n(k). A drive is a list of 1..12 triples [end,b,index]
selecting one map by zero-based index. In this segment of normalized length h
set H*T/hbar=pi*b*n(k).sigma/h. Each b except the last is an integer.
W contains the two distinct claimed signed windings. The sample record Y(q,t)
of the question is implicitly the arithmetic midpoint of the two propagators.
Only this indicated pulse family and these individual finite witnesses are
certified. Failure does not imply identification.

Proof. For each triangle compute the exact minimum squared interpolant
norm by checking vertices, edge projections and the plane projection when
interior. With derivative matrix D in unit-torus coordinates, normalization
differentiates as an orthogonal projection divided by the norm. Test
4 h^2 A^2 minnorm^2 I - b^2 D^t D >=0 via two diagonals and determinant.
This implies the physical momentum Lipschitz bound, including across
triangles, by splitting a shortest lifted segment. Piecewise constant pulses
extend periodically with no dependence on momentum at the jumps in time
other than the allowed one-sided values.

The degree of n counts signed preimages of a ray missing all mapped edges
and all singular faces. Try rational rays (1,t,t^2). For a nonsingular
positively parameterized face with vertex columns a,b,c the preimage is
interior precisely when Cramer's coefficients are all positive. Orientation
is sign det(a,b,c) by the radial projection formula. A nonzero point on a
rank-deficient face lies in its column space, which the test ray avoids.

Each integer pulse ends at (-1)^b I. Let M sum the preceding integers,
b the final angle in pi units. The terminal eigenvalues are exp(+/-i*pi*r),
where r=M+b mod 2 reduced to [-1,1). The gap condition excludes |r|=1.
The periodized loop is homotopic to first traversing the drive then
traversing the principal-log correction. Indeed deform the two clocks of
the product separately from simultaneous to sequential. The correction
continues the final axis through angle -pi*r, making its signed total
angle pi*(b-r). For U=cos(t)I-i sin(t)n.sigma the winding 3-form in the
question is -sin(t)^2 dt wedge n*(area)/(2 pi^2), by Pauli multiplication
and tr(sigma_i sigma_j sigma_k)=2i epsilon_ijk. Thus each integer pulse
contributes minus its signed integer times the degree. A preceding scalar
sign has no effect. Smooth approximation of normalized maps and time
reparametrization flat at joins justify the formula for this homotopy class.

The squared norm of a difference of two SU(2) matrices is 2-2D, where D
is the scalar product of the real unit quaternions. With accumulated angles
pi*u,pi*v and instantaneous axis dot product z, D equals
[(1+z)cos(pi*(u-v))+(1-z)cos(pi*(u+v))]/2.
The program uses directed enclosures in this identity. The midpoint works
iff D>=1-2 eps^2. The squared torus covering radius in pi units is exactly
the sum of the squares of the largest circular coordinate gaps.
"""
import json, sys, re
from math import isqrt
from fractions import Fraction as F
from functools import lru_cache

def need(c,msg):
    if not c: raise ValueError(msg)

def rat(x):
    need(type(x) is int or type(x) is str and re.fullmatch(r'-?[0-9]{1,10}/[1-9][0-9]{0,9}',x),'rational')
    y=F(x)
    need(max(abs(y.numerator),y.denominator)<=10**9,'rational size')
    return y

def vec(v,n):
    need(type(v) is list and len(v)==n,'shape')
    return v

def dot(a,b): return sum(x*y for x,y in zip(a,b))
def sub(a,b): return tuple(x-y for x,y in zip(a,b))
def cross(a,b): return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3))
def det(a,b,c): return dot(a,cross(b,c))
def norm(a): return dot(a,a)

def minimum(a,b,c):
    m=min(norm(a),norm(b),norm(c))
    for p,q in ((a,b),(b,c),(c,a)):
        v=sub(q,p)
        if 0< -dot(p,v)<norm(v): m=min(m,norm(p)-F(dot(p,v)**2,norm(v)))
    u,v=sub(b,a),sub(c,a)
    s,t,r=norm(u),norm(v),dot(u,v)
    if s*t>r*r:
        x=F(r*dot(a,v)-t*dot(a,u),s*t-r*r)
        y=F(r*dot(a,u)-s*dot(a,v),s*t-r*r)
        if x>0 and y>0 and x+y<1: m=min(m,norm(a)+x*dot(a,u)+y*dot(a,v))
    need(m>0,'zero of interpolant')
    return m

def analyze(g):
    need(type(g) is list and 2<=len(g)<=20,'grid')
    n=len(g)
    for row in g:
        for v in vec(row,n):
            need(all(type(x) is int and abs(x)<=1000 for x in vec(v,3)) and norm(v)>0,'grid vector')
    planes=set()
    faces=[]
    metrics=[]
    for i in range(n):
        for j in range(n):
            a,b,c,d=g[i][j],g[(i+1)%n][j],g[(i+1)%n][(j+1)%n],g[i][(j+1)%n]
            for u,v,w,dx,dy in [(a,b,c,sub(b,a),sub(c,b)),(a,c,d,sub(c,d),sub(d,a))]:
                m=minimum(u,v,w)
                metrics.append((m,n*n*norm(dx),n*n*norm(dy),n*n*dot(dx,dy)))
                for z in (cross(u,v),cross(v,w),cross(w,u)):
                    if norm(z): planes.add(z)
                s=det(u,v,w)
                if s: faces.append((u,v,w,s))
                elif not norm(cross(u,v)) and not norm(cross(u,w)):
                    planes.add(cross(u,[1,0,0] if u[1:]!=[0,0] else [0,1,0]))
    # Each nonzero plane excludes at most two integer t values.
    for t in range(2*len(planes)+1):
        p=(1,t,t*t)
        if all(dot(p,z) for z in planes): break
    else: raise ValueError('ray')
    degree=sum((1 if s>0 else -1) for a,b,c,s in faces
               if min(s*det(p,b,c),s*det(a,p,c),s*det(a,b,p))>0)
    return degree,metrics

def axis(g,x,y):
    n=len(g)
    i,j=int(n*x),int(n*y)
    u,v=n*x-i,n*y-j
    a,c=g[i][j],g[(i+1)%n][(j+1)%n]
    b=g[(i+1)%n][j] if u>=v else g[i][(j+1)%n]
    return tuple((1-max(u,v))*s+abs(u-v)*t+min(u,v)*w for s,t,w in zip(a,b,c))

def drive(p,params,G):
    B,A,gap=params
    need(type(p) is list and 1<=len(p)<=12,'pulse count')
    start=M=W=0
    runs=[]
    for i,row in enumerate(p):
        e,b,k=vec(row,3)
        e,b=rat(e),rat(b)
        h=e-start
        need(0<h and e<=1 and type(k) is int and 0<=k<len(G),'pulse')
        need(abs(b)<=h*B,'amplitude')
        degree,metrics=G[k]
        for m,x,y,z in metrics:
            d=4*h*h*A*A*m
            r,s=d-b*b*x,d-b*b*y
            need(r>=0 and s>=0 and r*s>=b**4*z*z,'Lipschitz')
        runs.append((start,e,M,b,k))
        if i==len(p)-1:
            residual=(M+b+1)%2-1
            need(e==1 and 1-abs(residual)>=gap,'gap or end time')
            b-=residual
        need(b.denominator==1,'fractional intermediate pulse')
        W-=int(b)*degree
        M+=int(b)
        start=e
    return W,runs

def atan(d):
    return sum(F((-1)**i,(2*i+1)*d**(2*i+1)) for i in range(25))
# Machin's identity and the next-term bound give error below 10^-32.
PI=16*atan(5)-4*atan(239)
D=10**24

@lru_cache(1024)
def coslow(x):
    x=x%2
    if x>1:x=2-x
    if 6*x in (0,2,3,4,6):
        return {0:1,2:F(1,2),3:0,4:F(-1,2),6:-1}[6*x]
    # Round the argument downward with error <2/D. After degree 63
    # Taylor remainder is <=4^64/64! <1/D. Cosine is 1-Lipschitz.
    y=F(int(PI*x*D),D)
    s=a=F(1)
    for i in range(1,32):
        a*= -y*y/(2*i*(2*i-1))
        s+=a
    return F(int(s*D//1)-3,D)

def samples(times,runs):
    for t in times:
        for a,e,M,b,k in runs:
            if t<=e:
                yield M+b*(t-a)/(e-a),k
                break

def verify(r):
    keys='B A gap radius dt eps'.split()
    need(type(r) is dict and set(r)==set(keys+'X Y times maps drives W'.split()),'keys')
    B,A,gap,rad,dt,eps=map(lambda k:rat(r[k]),keys)
    need(min(B,A,eps)>=0 and min(rad,dt,gap)>0 and gap<=1,'domain')
    def grid(k,lim):
        x=r[k]
        need(type(x) is list and 1<=len(x)<=lim,'list')
        g=list(map(rat,x))
        need(g==sorted(set(g)) and 0<=g[0]<=g[-1]<=1,k)
        return g
    X,Y,T=grid('X',32),grid('Y',32),grid('times',129)
    need(X[-1]<1 and Y[-1]<1,'wrap')
    need(T[0]==0 and T[-1]==1 and all(y-x<=dt for x,y in zip(T,T[1:])),'schedule')
    size=sum(max(y-x for x,y in zip(g,g[1:]+[g[0]+1]))**2 for g in (X,Y))
    need(size<=rad*rad,'covering radius')
    maps=r['maps']
    need(type(maps) is list and 1<=len(maps)<=8,'maps')
    G=list(map(analyze,maps))
    (w,u),(z,v)=[drive(p,(B,A,gap),G) for p in vec(r['drives'],2)]
    need(w!=z and all(type(i) is int for i in vec(r['W'],2)) and r['W']==[w,z],'winding')
    @lru_cache(144)
    def dots(i,j):
        lo,hi=1,-1
        for x in X:
            for y in Y:
                a,b=axis(maps[i],x,y),axis(maps[j],x,y)
                t=dot(a,b)
                zz=F(t*t,norm(a)*norm(b))
                h=isqrt(int(zz*D*D))
                l=F(h,D)
                g=l if l*l==zz else F(h+1,D)
                if t<0:l,g=-g,-l
                lo,hi=min(lo,l),max(hi,g)
        return lo,hi
    for (a,i),(b,j) in zip(samples(T,u),samples(T,v)):
        e,f=coslow(a-b),coslow(a+b)
        need(min((1+t)*e+(1-t)*f for t in dots(i,j))>=2-4*eps**2,'record mismatch')
    return dict(valid=True,W=[w,z],degrees=[x[0] for x in G],
                samples=len(T)*len(X)*len(Y),radius_squared_pi_units=str(size))

def texture(s):
    def v(x,y):
        if max(abs(x),abs(y))==1:return [x,y,0]
        return [0,0,s if not(x or y) else 1]
    return [[v(i-2,j-2) for j in range(4)] for i in range(4)]

def example():
    return dict(B=2,A=24,gap=1,radius='9/16',dt='1/4',eps=0,
       X=[0,'1/4','3/4'],Y=[0,'1/4','1/2','3/4'],
       times=[0,'1/4','1/2','3/4',1],maps=[texture(-1),texture(1)],
       drives=[[['1/2',1,k],[1,1,1]] for k in (0,1)],W=[1,0])

def tests():
    a=example()
    b=dict(a,dt='1/2',times=[0,'1/2',1],X=a['Y'],radius='3/8')
    c=dict(b,dt='15/32',times=[0,'1/32','1/2',1],eps='1/5')
    c['times'].insert(-1,'3/4')
    f=dict(a,gap='1/4',drives=[[['1/2',1,k],[1,'1/4',1]] for k in (0,1)])
    for t in [a,b,c,f,dict(a,drives=a['drives'][::-1],W=[0,1])]:print(verify(t))
    need(minimum([1,0,0],[0,1,0],[0,0,1])==F(1,3),'triangle')
    need(coslow(F(1,4))>F(707,1000) and coslow(F(3,4))<F(-707,1000),'cosine')
    bad=[dict(a,radius='11/20'),dict(a,dt='249/1000'),dict(a,B='199/100'),dict(a,A=1),
        dict(a,W=[-1,0]),dict(a,W=[True,0]),dict(a,X=a['Y']),dict(c,eps='19/100'),
        dict(f,gap='251/1000'),dict(a,drives=[a['drives'][1]]*2),
        dict(a,drives=[[[1,1,0]],[[1,0,1]]]),dict(a,times=[0,'1/4']),
        dict(a,maps=[[[[1,0,0],[-1,0,0]]]*2]),dict(a,other=0)]
    for t in bad:
        try:verify(t)
        except ValueError as e:print('reject',e)
        else:raise ValueError('false acceptance')
    print('PASS 5 positives, geometric and cosine controls,',len(bad),'negatives')

def unique(p):
    d=dict(p)
    need(len(p)==len(d),'duplicate key')
    return d

if __name__=='__main__':
    try:
        need(len(sys.argv)==2,'pass --example, --self-test or JSON path')
        a=sys.argv[1]
        if a=='--example':print(json.dumps(example()))
        elif a=='--self-test':tests()
        else:
            with open(a,'rb') as f:data=f.read(131073)
            need(len(data)<=131072,'size')
            print(json.dumps(verify(json.loads(data,object_pairs_hook=unique))))
    except (ValueError,TypeError,OverflowError,OSError,RecursionError) as e:
        print(json.dumps(dict(valid=False,error=str(e)[:180])))
        sys.exit(1)
