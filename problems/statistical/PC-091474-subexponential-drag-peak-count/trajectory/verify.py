"""Checks for the analytic peak-count argument. Standard library only."""
from fractions import Fraction as F
from math import comb, exp, sinh, cosh, factorial

def add(*polys):
    out=[F(0)]*max(map(len,polys))
    for p in polys:
        for i,c in enumerate(p): out[i]+=c
    return out

def mul(p,q):
    out=[F(0)]*(len(p)+len(q)-1)
    for i,c in enumerate(p):
        for j,d in enumerate(q): out[i+j]+=c*d
    return out

def value(p,x):
    a=F(0)
    for c in reversed(p): a=a*x+c
    return a

def derive(p):
    return [(i+1)*c for i,c in enumerate(p[1:])]

# High-frequency real derivative. Divide out exp(-wy) w^m and its sign.
high=0
for y in [F(1),F(21,20),F(11,10)]:
    for q in [0,F(1,50),F(3,8)]:
        for m in [0,1,2,5,15,35,100]:
            w=100*(m+2)
            p=[0,0,-3,w,q,-q*w]
            coeff=F(0)
            for j in range(min(m,len(p)-1)+1):
                coeff+=F(comb(m,j),(-w)**j)*value(p,y)
                p=derive(p)
            assert coeff>w*F(1,4)
            high+=1
print("forward derivative checks",high)

# Chebyshev point-mass witnesses and their exact moments.
count=0
for m in [4,8,16,32,64]:
    T=[[F(1)],[-1,2]]
    while len(T)<=m:
        T.append(add(mul([-2,4],T[-1]),mul([-1],T[-2])))
    for u in [F(1,10),F(1,4),F(1,2),F(4,5)]:
        K=add(*(mul([value(p,u)],p) for p in T))
        K0=value(K,u)
        P=mul(K,K)
        assert K0>=F(m,4)
        assert value(P,u)==K0*K0
        norm=sum(map(abs,P))/(K0*K0)
        assert norm<=256**m
        moment=sum(c/F((i+1)**3) for i,c in enumerate(P))/(K0*K0)
        assert 0<moment<=F(20,m)
        count+=1
print("Chebyshev atom checks",count)

def Q(z):
    return (z/(2*sinh(z/2)))**2 if z<500 else 0.0

def L(z):
    return z*(1+exp(-z))/(1-exp(-z))-2

# Check the reflected and forward endpoint formula by finite differencing.
worst=0
for b in [0.5,1,2,3]:
    q=exp(-2*b)
    for z in [0.02,0.5,2,8,30]:
        def phi(y): return Q(z*y)+Q(z/(q*y))
        for y in [1,1.03,1.1]:
            step=1.e-5
            deriv=(phi(y+step)-phi(y-step))/(2*step)
            num=-(1-q*y*y)*y*deriv-(1+q*y*y)*phi(y)
            exact=(1-q*y*y)*(L(z*y)*Q(z*y)-L(z/(q*y))*Q(z/(q*y)))-(1+q*y*y)*phi(y)
            worst=max(worst,abs(num-exact))
assert worst<1.e-7
print("endpoint differentiation error below 1e-7")
