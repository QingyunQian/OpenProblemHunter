"""Finite-cell Lehmann check, double precision. No Matsubara cutoff."""
from math import sqrt, exp, expm1, tanh
from itertools import product


def response(high,xi,g,T,only_bubble=False):
    # In the exchange eigenbasis, orbital and spin labels are +up,+dn,-up,-dn.
    h=(4 if high else 0.05)/2
    e={}
    Z=0
    for x in range(16):
        s=sum(z*((x>>i)&1) for i,z in enumerate((1,-1,-1,1) if high else (1,-1,1,-1)))
        r=sqrt(h*h+(g*s)**2)
        for a in (1,-1):
            energy=xi*x.bit_count()+a*r
            e[x,a]=(s,r,energy,exp(-energy/T))
            Z+=exp(-energy/T)

    def lines(mask):
        for x in range(16):
            if x&mask:
                continue
            for a,b in product((-1,1),repeat=2):
                s,r,E,w=e[x,a]
                t,u,F,_=e[x|mask,b]
                overlap=(1+a*b*(h*h+g*g*s*t)/(r*u))/2
                yield F-E,w*overlap/Z

    def integ(x):
        return -expm1(-x/T)/x if x else 1/T
    # Spin flip plus reversal of the magnetic two-level coordinate
    # makes all single-flavor normal Green functions identical.
    single=list(lines(1))
    bubble=sum(a*b*integ(x+y) for x,a in single for y,b in single)
    if only_bubble:
        return bubble
    pair=sum(a*integ(x) for x,a in lines(9 if high else 3))
    return pair,bubble


def root(fn):
    a,b=0.75,1.25
    if not fn(a)>0>fn(b):
        raise ValueError("not bracketed")
    for _ in range(45):
        t=(a+b)/2
        if fn(t)>0:
            a=t
        else:
            b=t
    return (a+b)/2


for g in (0.04,0.02,0.01):
    T=1+g
    for high in (False,True):
        xi=root(lambda x: response(high,x,g,T,True)-tanh(0.5/T)/2)
        tc=root(lambda t: response(high,xi,g,t)[0]-tanh(0.5)/2)
        pair,bub=response(high,xi,g,1)
        if (tc>1)!=high or (pair>bub)!=high or tc>=T:
            raise ArithmeticError
        if abs(response(high,xi,g,T,True)-tanh(0.5/T)/2)>1e-12:
            raise ArithmeticError
        print("high",high,"g",g,"xi %.8f Tc %.8f vertex/g^2 %.7f" %
              (xi,tc,(pair-bub)/(g*g)))
