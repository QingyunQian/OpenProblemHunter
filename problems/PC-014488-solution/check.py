# SPDX-License-Identifier: Apache-2.0
"""Integer complex-disk certificate for two exceptional points. Assertions required."""
from math import isqrt
from fractions import Fraction as Q

S=10**48

class B:
    """Closed complex Euclidean disk (x+i y,r) / S."""
    __slots__=('x','y','r')
    def __init__(self,x,y=0,r=0):
        self.x=x
        self.y=y
        self.r=r
    def bound(self):
        return 1+isqrt(self.x*self.x+self.y*self.y)
    def high(self):
        return self.bound()+self.r
    def __neg__(self):
        return B(-self.x,-self.y,self.r)
    def __add__(self,b):
        if type(b) is not B: b=number(b)
        return B(self.x+b.x,self.y+b.y,self.r+b.r)
    __radd__=__add__
    def __sub__(self,b):
        return self+(-b)
    def __rsub__(self,b):
        return (-self)+b
    def __mul__(self,b):
        if type(b) is int:
            return B(self.x*b,self.y*b,self.r*abs(b))
        if type(b) is not B: b=number(b)
        x,y=self.x,self.y
        u,v=b.x,b.y
        error=self.r*b.high()+self.bound()*b.r
        return B((x*u-y*v)//S,(x*v+y*u)//S,error//S+3)
    __rmul__=__mul__
    def __truediv__(self,b):
        if type(b) is not B: b=number(b)
        x,y=self.x,self.y
        u,v=b.x,b.y
        c=u*u+v*v
        lo=isqrt(c)-b.r
        assert lo>0
        re=(x*u+y*v)*S//c
        im=(y*u-x*v)*S//c
        q=3+isqrt(re*re+im*im)
        return B(re,im,3+(self.r*S+q*b.r)//lo)
    def __rtruediv__(self,b):
        return number(b)/self

def number(c):
    if type(c) is B: return c
    if type(c) is complex:
        assert c.real.is_integer() and c.imag.is_integer()
        return B(int(c.real)*S,int(c.imag)*S)
    x=Q(c)*S
    assert x.denominator==1
    return B(x.numerator)

def ring(b,r):
    return B(b.x,b.y,b.r+r)

zero=number(0)
one=number(1)

class Jet:
    # 1,w,p,d,ww,wp,wd, i.e. Taylor coefficients without other quadratics
    __slots__=('v',)
    def __init__(self,*v):
        self.v=v
    def __neg__(self):
        return Jet(*(-x for x in self.v))
    def __add__(self,y):
        a=self.v
        if type(y) is not Jet: return Jet(a[0]+y,*a[1:])
        return Jet(*(u+v for u,v in zip(a,y.v)))
    __radd__=__add__
    def __sub__(self,y):
        return self+(-y)
    def __rsub__(self,y):
        return (-self)+y
    def __mul__(self,y):
        a=self.v
        if type(y) is not Jet: return Jet(*(u*y for u in a))
        b=y.v
        z=[a[0]*b[0]]+[a[0]*b[j]+a[j]*b[0] for j in range(1,7)]
        z[4]+=a[1]*b[1]
        for j in (2,3): z[j+3]+=a[1]*b[j]+a[j]*b[1]
        return Jet(*z)
    __rmul__=__mul__
    def __truediv__(self,y):
        a=self.v
        b=y.v
        z=[a[0]/b[0]]
        for j in (1,2,3): z.append((a[j]-z[0]*b[j])/b[0])
        z.append((a[4]-z[0]*b[4]-z[1]*b[1])/b[0])
        for j in (2,3):
            z.append((a[j+3]-z[0]*b[j+3]-z[1]*b[j]-z[j]*b[1])/b[0])
        return Jet(*z)

def var(x,i):
    a=[x]+[zero]*6
    a[i]=one
    return Jet(*a)

def co(w,p,d,s):
    # divide by r+ - r-
    r=1+d
    m=1-d
    v=2j*r*(p-r*w)/(2*d)
    y=2j*(p-2*w)
    a=2-s+v
    b=1-s+v
    c=(-r*(2-8j*r*w+6j*p)+m*(2+2j*p)-4j*m*r*w)/(2*d)
    g=(-r*(-2*s-4j*r*w*(3j*p+1)-4*p*p+3j*p-8*r*r*w*w+s+1)
       +m*(-2*s+1j*p+s+1)-2j*m*r*w)/(2*d)
    e=y+s+v
    f=y*(s+v)
    return a,b,c,g,e,f


def center_pair(x,y):
    a,b=number(x),number(y)
    return B(a.x,b.x)

K=128
N=K*K-1
rho=S//10**8
rad=S//10**11

def check_tail(par,s,h,v):
    w,p,d=map(lambda x:ring(x,rho),par)
    a,b,c,g,e,f=co(w,p,d,s)
    assert all(x.high()<=m*S for x,m in zip((a,b,c,g,e,f),(2,2,5,2,4,4)))
    assert h.x>=15*S//100 and h.high()<3*S//10 and v.high()<2*S
    assert (a+c+e+h*h).high()<S//10000
    assert (h*(2*a+c+2*v-.5)).high()<S//1000
    assert b.y+b.r<0 and (2j*(p-2*w)).y+(2j*(p-2*w)).r<0
    assert w.x>w.r and w.y+w.r<0 and d.x>d.r and d.x+d.r<S

def certificate(par,s,h,v,wide):
    pp=[ring(x,max(0,wide)*rad) for x in par]
    if wide:
        w,p,d=[var(x,i+1) for i,x in enumerate(pp)]
    else: w,p,d=pp
    a,b,c,g,e,f=co(w,p,d,s)
    rr=S//(20*K)
    t=ring(one-h/K+v/(K*K),rr+1)
    if wide:
        dt=ring(zero,rr*(2*10**8))
        ddt=ring(zero,rr*(2*10**8)**2)
        t=Jet(t,dt,dt,dt,ddt,ddt,ddt)
    for n in range(N,0,-1):
        nn=n*n
        t=-(nn+e*n+f)/(-2*nn+c*n+g+(nn+a*n+b)*t)
    return g+b*t

def inverse(T):
    A=[u+[Q(j==i) for j in range(4)] for i,u in enumerate(T)]
    for j in range(4):
        k=max(range(j,4),key=lambda i:abs(A[i][j]))
        A[j],A[k]=A[k],A[j]
        assert A[j][j]
        A[j]=[x/A[j][j] for x in A[j]]
        for i in range(4):
            if i!=j:
                A[i]=[x-A[i][j]*y for x,y in zip(A[i],A[j])]
    return [u[4:] for u in A]


def validate(s,x,y,z,t,re,im,c1,c2,expected):
    w,p,d=center_pair(x,y),number(z),number(t)
    h,v=center_pair(re,im),center_pair(c1,c2)
    par=w,p,d
    check_tail(par,s,h,v)
    vals=certificate(par,s,h,v,2).v
    # use center jet for both F and F_w
    y0=certificate(par,s,h,v,-1).v
    cols=[[vals[1],1j*vals[1],vals[2],vals[3]],
          [2*vals[4],2j*vals[4],vals[5],vals[6]]]
    J=[[Q(getattr(x,m),S) for x in row] for row in cols for m in ['x','y']]
    R=[Q(sum(x.r for x in row),S) for row in cols for k in range(2)]
    P=inverse(J)
    err=max(sum(abs(q)*r for q,r in zip(row,R)) for row in P)
    val=[u for x in y0[:2] for u in (x.x,x.y)]
    unc=[x.r for x in y0[:2] for _ in range(2)]
    delta=max(abs(sum(q*y for q,y in zip(row,val)))+
              sum(abs(q)*r for q,r in zip(row,unc)) for row in P)
    print('s',s,'max contraction',float(err),'rescaled residual',float(delta/rad))
    assert err<Q(1,2) and delta<rad//2
    q=number(expected).x
    assert (q-S//10**9)**2<S*S-(d.x+rad)**2<S*S-(d.x-rad)**2<(q+S//10**9)**2
    print('Q/M within 1e-9 of',expected,'center',x,y,z,t)

if __name__=='__main__':
    assert __debug__
    validate(0,'0.2390492931933092','-0.08221101567061569','0.2162281668033655',
             '0.07846474402619087','.16361237','-.22928513','-.92732336','-.29938430',
             '.996916889')
    validate(-.5,'0.6525057718348659','-0.03872887825973976','0.6427452485341413',
             '0.02779231871419895','.18487941','-.19617813','-1.32961049','-.69853559',
             '.999613719')
