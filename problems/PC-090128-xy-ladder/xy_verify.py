"""Exact certificates for the infinite XY ladder. Only the Python standard library."""
import gzip
from pathlib import Path
from collections import defaultdict
from fractions import Fraction as Q

BASE=Path(__file__).resolve().parent
S=1<<42
# Site 2i+y maps to rung i-31 of leg y. Defect bits are relative to the wall.
wall=(1<<64)-1
even_bits=((1<<128)-1)//3
safe=((1<<126)-1) ^ 3


def require(ok,why):
    if not ok:
        raise ValueError(why)


def group(x):
    a=b=c=0
    v=x
    while v:
        i=(v&-v).bit_length()-1
        a |= 1<<(i^1)
        b |= 1<<(127-i)
        c |= 1<<(126-(i&~1)+(i&1))
        v &= v-1
    return {x,a,b,c}


def load(name):
    vec={}
    prev=-1
    count=0
    with gzip.open(BASE/name,'rt',encoding='ascii') as rows:
        for row in rows:
            sx,sn=row.split()
            x,n=int(sx,16),int(sn)
            require(prev<x and x&safe==x and 0<abs(n)<=10**19,'invalid input')
            require((x^wall).bit_count()==64,'wrong particle number')
            g=group(x)
            require(x==min(g),'not canonical')
            prev=x
            count+=1
            for y in g:
                require(y&safe==y and y not in vec,'boundary or duplicate')
                vec[y]=n
    print(name,'orbits',count,'nonzero components',len(vec))
    return vec


def norm(v):
    return sum(x*x for x in v.values())


def apply(v):
    out=defaultdict(int)
    # Occupancy disagreement on each bond, with the hopping strength of K=2H.
    for defect,a in v.items():
        z=wall^defect
        active=(z^(z>>1))&even_bits
        while active:
            bit=active&-active
            out[defect^(3*bit)] += 3*a
            active-=bit
        active=(z^(z>>2))&((1<<126)-1)
        while active:
            bit=active&-active
            out[defect^(5*bit)] += a
            active-=bit
    return out


def dec(v):
    n=v.numerator*10**12//v.denominator
    return f'{n//10**12}.{n%10**12:012d}'


def main():
    g=load('odd.txt.gz')
    kg=apply(g)
    kg[0]-=S
    a,b=norm(kg),norm(g)
    upper=Q(a,S*S)
    print('S, ||S D-Kg||^2, ||g||^2',S,a,b)
    print('upper',upper,'floor at 12 places',dec(upper))
    require(upper<Q('0.94037'),'atom bound')
    del kg,g
    f=load('even.txt.gz')
    require(f.get(0)==S,'wall coefficient')
    c,d=norm(f),norm(apply(f))
    print('||f||^2, ||Kf||^2',c,d)
    require(d>0,'unexpected null vector')
    for t in (100,1000,10000,1000000):
        lo=Q(4*S*S,4*c+t*t*d)
        hi=upper+Q(4*b,t*t*S*S)
        require(lo<=hi,'inconsistent')
        print('T',t,'lower floor',dec(lo),'upper floor',dec(hi))
    require(Q(4*S*S,4*c+10**6*d)>Q('0.835'),'finite time bound')
    # The central four-site system would incorrectly yield zero energy residual.
    k=apply({0:1})
    short={0:40}
    for x,n in apply(k).items():
        if x & ~(15<<62)==0:
            short[x]=short.get(x,0)-n
    full=apply(short)
    require(norm(full)==160 and all(not n or (x & ~(15<<62)) for x,n in full.items()),
            'boundary control')
    print('Four-site control passed with residual square 160.')


if __name__=='__main__':
    main()
