"""Exact integer work for the padded grid of the three-point product rule."""
from fractions import Fraction as F
from math import factorial as fact, isqrt
import json

from bounds import N, FREQ, LONG, SHORT, SCALE

P=10**24
PI=3141592653589793238462643
OFF=isqrt((3*P*P)//5)
X=[((2*i+1)*P+g*OFF)//(2*N) for i in range(N) for g in (-1,0,1)]
W=[5,8,5]*N

def check_constants():
    def atan(q):
        s=sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(32))
        return s,s+F(1,65*q**65)
    a,b=atan(5)
    c,d=atan(239)
    if not (PI < (16*a-4*d)*P < (16*b-4*c)*P < PI+1):
        raise ArithmeticError("pi bracket")
    B=F(25,4)
    alpha=F(5,24)
    tail=2*B**23/fact(23)**2*2+2*alpha**17/fact(17)*600
    if not (tail<F(1,10**20) and F(4**61,fact(61))<F(1,P)):
        raise ArithmeticError("series tails")
    for m in (FREQ,LONG,SHORT):
        if m<=0:raise ValueError("resolution")
    if not (z_ratio(-3)*PI>=40*P and z_ratio(FREQ+3)*(PI+1)<60*P):
        raise ValueError("frequency padding")
    if (z_ratio(FREQ)-z_ratio(0))*(PI+1)>=10*P:
        raise ValueError("frequency span")
    if z_ratio(FREQ)*(PI+1)>=55*P:
        raise ValueError("upper witness frequency")
    sx=F(3*(LONG+3),20*LONG)
    sy=F(SHORT+3,60*SHORT)
    if sx*sx+sy*sy>F(17,100)**2:
        raise ValueError("source padding")

def load_design(raw):
    """Validate the exact unit-square representation used by this witness."""
    def unique(pairs):
        if len(dict(pairs))!=len(pairs):raise ValueError("duplicate key")
        return dict(pairs)
    if len(raw)>1024**2:
        raise ValueError("file size")
    obj=json.loads(raw.decode("utf-8"),object_pairs_hook=unique)
    if (set(obj)!={"version","kind","rectangles"} or type(obj["version"])!=int or
        obj["version"]!=2 or obj["kind"]!="rectangles" or type(obj["rectangles"])!=list):
        raise ValueError("expected version 2 rectangles")
    cells=set()
    for row in obj["rectangles"]:
        if type(row)!=list or len(row)!=4 or any(type(c)!=int for c in row):
            raise ValueError("integer rectangles required")
        i,b,j,d=row
        if b!=i+1 or d!=j+1 or max(i*i,b*b)+max(j*j,d*d)>N*N or (i,j) in cells:
            raise ValueError("bad cell")
        cells.add((i,j))
    if len(cells)!=N*N:
        raise ValueError("area")
    if any((-i-1,j) not in cells or (i,-j-1) not in cells for i,j in cells):
        raise ValueError("both reflections required")
    return [[3*j+b for j in range(N) if (i,j) in cells for b in range(3)]
            for i in range(N)]

def z_ratio(k):
    return F(18,10)*F(360*FREQ+80*k,FREQ)/F(345*133,1000)

def trig(t):
    """Return integer approximations to P times cos(t/P) and sin(t/P)."""
    t=(t+PI)%(2*PI)-PI
    re=v=P
    im=0
    for k in range(1,61):
        v=v*t//(P*k)
        if k%2:im+=-v if k%4==3 else v
        else:re+=-v if k%4==2 else v
    return re,im

def receiver(z):
    """Receiver coefficients in descending powers of squared radius."""
    alpha=F(z,288*P)
    B=F(z*z,576*P*P)
    pre=[alpha**m*(-1)**(m//2)/fact(m) for m in range(17)]
    def coefficient(j,t):
        x=sum(pre[m]/(m+j+1) for m in range(t,17,2))
        return (P*(-B)**j*x/fact(j)**2)//1
    return [(coefficient(j,0),coefficient(j,1)) for j in range(22,-1,-1)]

def cosine_table(z,m,span):
    return [[W[i]*trig(z*X[i]*k*span.numerator//(P*span.denominator*m))[0]
             for i in range(len(X))] for k in range(-3,m+4)]

def slab(cells,k):
    """Return power samples without the reference denominator, scaled by SCALE."""
    ratio=z_ratio(k)
    z=ratio.numerator*PI//ratio.denominator
    h=receiver(z)
    cosx=cosine_table(z,LONG,F(3,20))
    cosy=cosine_table(z,SHORT,F(1,60))
    phase=[trig(z*x*x//(P*P)) for x in X]
    yz=[[] for _ in cosy]
    for i,x in enumerate(X):
        a,b=phase[i]
        vals=[]
        for j in cells[i//3]:
            r=(x*x+X[j]*X[j])//P
            re=im=0
            for u,v in h:
                re=u+re*r//P
                im=v+im*r//P
            c,d=phase[j]
            e=(a*c-b*d)//P
            f=(a*d+b*c)//P
            vals.append((j,(e*re-f*im)//P,(e*im+f*re)//P))
        for line,w in zip(yz,cosy):
            real=imag=0
            for j,ar,ai in vals:
                real+=ar*w[j]
                imag+=ai*w[j]
            line.append((real,imag))
    den=(N*N*18**2*P**3*ratio.denominator)**2
    num=SCALE*(4*ratio.numerator)**2
    out=[]
    for v in cosx:
        row=[]
        for line in yz:
            real=imag=0
            for c,(ar,ai) in zip(v,line):
                real+=c*ar
                imag+=c*ai
            row.append(num*(real*real+imag*imag)//den)
        out.append(row)
    return out
