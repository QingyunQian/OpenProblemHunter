# SPDX-License-Identifier: Apache-2.0
"""Exact integer and rational certificate for PC-7541. Run without -O."""
if not __debug__:
    raise RuntimeError("Assertions are part of this proof.")
from fractions import Fraction as F
from math import comb, factorial as fac, isqrt
from functools import lru_cache

S = 1 << 200                 # grid for the symbol and polynomial coefficients
E = S >> 60                  # final pointwise absolute error in grid units
D = 1 << 24                  # domain coordinates have denominator D
U = 1 << 384                 # absolute errors of the four constants <= 1/U
T = 1 << 480

def series(a,b,sgn,scale,steps):
    """atan or atanh of a/b. One division at each Horner step."""
    assert 0 <= 2*a <= b
    p = 0
    for j in reversed(range(steps)):
        p = scale//(2*j+1) + sgn*((p*a*a)//(b*b))
    return p*a//b

def constants():
    pi0 = 16*series(1,5,-1,T,300)-4*series(1,239,-1,T,300)
    log0 = 2*series(1,3,1,T,300)
    # Ein(512) - 9 log(2). The correction is bounded by exp(-512)/512.
    n = T
    d = 1
    val = -9*log0
    for k in range(1,2049):
        n *= 512
        d *= k
        val += (1 if k%2 else -1)*(n//(d*k))
    assert n < d
    root = isqrt(pi0*T)
    return [F(v,T) for v in (pi0,root,log0,val)]

PI,ROOT,L2,GAM = constants()
assert 3 < PI < F(22,7) and F(57721,100000) < GAM < F(57722,100000)
pi_num,log_num = int(PI*S),int(L2*S)
H = [F(0)]
for k in range(1,132):
    H.append(H[-1]+F(1,k))

def P(k,t):
    # Evaluate P(l), P'(l) at l=1+k/2. t=None is the proposed solution.
    x=F(k,2)
    v=-64*x*(x*x-F(1,4))
    dv=16-192*x*x
    q,dq=(1+x*x/7,2*x/7) if t is None else (t+(1-3*t)*x,1-3*t)
    return v*q,dv*q+v*dq

def weights(t):
    # (-1)^j binomial inversion of evaluations at l=-j.
    return [sum((-1)**j*comb(n,j)*P(-2*j-2,t)[0] for j in range(n+1))
            for n in range(6)]

@lru_cache(None)
def table(t):
    # g / z^2 = A((z/24)^2) + B((z/24)^2)*log(z/2) + tail
    A,B=[],[]
    for k in range(1,128):
        m=(k+1)//2
        p,dp=P(k,t)
        if k%2:
            r=F(fac(2*m),4**m*fac(m))
            psi=2*H[2*m]-H[m]-2*L2-GAM
        else:
            r=F(fac(m))
            psi=H[m]-GAM
        factor=F(144**(k-1),64*fac(k)*fac(k+1))*r
        h=psi-2*(H[k]+H[k+1]-2*GAM)
        for out,u,e in ((A,dp+p*h,F(5*abs(p),U)),(B,4*p,0)):
            v = ROOT if k%2 else F(1)
            delta = F(k%2,U)
            candidates=[factor*(u+i*e)*(v+j*delta)*S for i in [-1,1] for j in [-1,1]]
            a=int(factor*u*v*S)
            assert min(candidates)>=a-2 and max(candidates)<=a+2
            out.append(a)
    assert B[0]==0 and sum(map(abs,B)) < S*(1<<100)
    return A,B

def loghalf(x,y):
    # z=(x+iy)/D, x>=0, y>0. The principal log of z/2 on the S grid.
    n=x*x+y*y
    assert x>=0 and y>0 and D*D <= 16*n <= 16*576*D*D
    m=1<<(n.bit_length()-1)
    e=m.bit_length()-(4*D*D).bit_length()
    assert -6<=e<=7 and m<=n<2*m
    re=series(n-m,n+m,1,S,160)+(e*log_num)//2
    u,v=min(x,y),max(x,y)
    a=series(u,v,-1,S,160) if 2*u<=v else pi_num//4-series(v-u,v+u,-1,S,160)
    return re,(a if x>=y else pi_num//2-a)

def node(point,t):
    x,y=point
    l,h=loghalf(x,y)
    a=x*x-y*y
    b=2*x*y
    denom=D*D*576
    def val(coef):
        u,v=0,0
        for w in reversed(coef):
            u,v=w+(u*a-v*b)//denom,(u*b+v*a)//denom
        return u,v
    A,B=table(t)
    r,s=val(A)
    u,v=val(B)
    r+=(u*l-v*h)//S
    s+=(v*l+u*h)//S
    if t is None:
        a,b=y*y-D*D,-2*y*D
        assert x==0
    return (a*r-b*s)//(D*D),(b*r+a*s)//(D*D)

def extremes():
    # k^7 Gamma(1+k/2) 144^k / (k! (k+1)!) at k=128.
    k=128
    assert 10**50*k**7*fac(k//2)*144**k < fac(k)*fac(k+1)
    b=weights(None)
    assert [7*x for x in b]==[384,-4896,16704,-27552,23040,-7680]
    assert P(0,None)==(0,16) and P(1,None)==(0,F(-232,7))
    print("7 b =",[int(7*x) for x in b])
    # On 0<=y<=1/4, |(y/24)^2| <= 1/9216.
    A,B=table(None)
    rest=sum(F(abs(a)+2+4*(abs(c)+2),9216**j)
             for j,(a,c) in enumerate(zip(A,B)) if j)
    assert -F(15,16)*(A[0]+2)-F(17,16)*rest-E > S//8
    # On y>=24 rotate by -pi/4 and use min Re(z*sqrt(r))/|z*sqrt(r)| >3/8.
    tail=sum(abs(v)*2**(4*n+2)*fac(2*n)*fac(2*n+1)/
             (fac(n)*9**(4*n+3)*24) for n,v in enumerate(b))
    assert tail<F(1,12) and 1-F(1,576)-(1+F(1,576))*tail>F(1,8)
    print("small and large y certified")

def second(t):
    # Integral of u^2 |H| <= M0_abs(f)/4 + M3_abs(f)/2
    total=sum(abs(v)*(F(2*fac(2*j),8*4**j*fac(j))+F(fac(j+1),4))/fac(j)
              for j,v in enumerate(weights(t)))
    return int(total)+1

def midpoint(a,b):
    assert all((x+y)%2==0 for x,y in zip(a,b))
    return tuple((x+y)//2 for x,y in zip(a,b))

def positive():
    n=second(None)
    # Chord-error test, with bound on |[-(z+1)^2 g(z)/z^2]''|.
    def piece(a,b,A,B):
        y=a[1]
        bound=n*(y*y+8*y*D+8*D*D)
        if 8*D*D*y*y*(min(A,B)-E-S//8) > S*bound*(b[1]-y)**2:
            return 1
        c=midpoint(a,b)
        C=node(c,None)[0]
        return piece(a,c,A,C)+piece(c,b,C,B)
    a,b=(0,D//4),(0,24*D)
    cnt=piece(a,b,node(a,None)[0],node(b,None)[0])
    print("positive real part > 1/8 on [1/4,24], M",n,"segments",cnt)

def square(x):
    return x[0]*x[0]+x[1]*x[1]

def winding(a,b):
    # Signed crossing of positive real ray, lower endpoint included in y<=0.
    det=a[0]*b[1]-a[1]*b[0]
    return int(a[1]<=0<b[1] and det>0)-int(b[1]<=0<a[1] and det<0)

def rectangle(ts,vertices):
    M=max(second(t) for t in ts)
    def both(p):
        return tuple(node(p,t) for t in ts)
    def piece(a,b,A,B):
        # A and B each contain the two extreme parameter images.
        # Use a normal close to the angular bisector at the first point.
        u,v=A
        r,s=isqrt(square(u)),isqrt(square(v))
        h,k=u[0]*s+v[0]*r,u[1]*s+v[1]*r
        low=min(h*x+k*y for x,y in A+B)
        span=square((a[0]-b[0],a[1]-b[1]))
        if 8*D*D*low > (abs(h)+abs(k))*(8*D*D*E+S*M*span):
            return 1,winding(A[0],B[0])
        c=midpoint(a,b)
        C=both(c)
        i,w=piece(a,c,A,C)
        j,v=piece(c,b,C,B)
        return i+j,w+v
    pts=[(x*D//4,y*D//4) for x,y in vertices]
    n=w=0
    for a,b in zip(pts,pts[1:]+pts[:1]):
        i,j=piece(a,b,both(a),both(b))
        n+=i
        w+=j
    print("t in",*[str(t) for t in ts],"M",M,"segments",n,"winding",w)
    assert w==1

if __name__=="__main__":
    extremes()
    positive()
    rectangle((F(0),F(1,6)),[(1,42),(24,42),(24,56),(1,56)])
    rectangle((F(1,6),F(1)),[(1,20),(16,20),(16,44),(1,44)])
    print("minimal maximum index: 5")
