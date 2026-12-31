"""Rational checks of the travel-coordinate principal multipliers and folded kernel."""
from fractions import Fraction as F
from math import comb

def value(p,x):
    ans=F(0)
    for c in reversed(p): ans=ans*x+c
    return ans

def integral(p,x=F(1)):
    return sum(F(c,j+1)*x**(j+1) for j,c in enumerate(p))

def centered_primitive(p):
    return [F(0),p[0]-integral(p)]+[F(c,j+1) for j,c in enumerate(p) if j]

def square(p):
    out=[F(0)]*(2*len(p)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(p): out[i+j]+=a*b
    return out

def reflect(p):
    return [(-1)**i*sum(comb(j,i)*p[j] for j in range(i,len(p))) for i in range(len(p))]

trials=0
for b in [[F(-1,2),1],[-3,2,6],[F(-3,2),1,0,4]]:
    assert integral(b)==0
    a=[F(x-y,2) for x,y in zip(reflect(b),b)]
    for i in range(1,41):
        t=F(i,80)
        # Integral over y in [0,1/2] of a(|t-y|)-a(t+y).
        row=integral(a,t)+integral(a,F(1,2)-t)-integral(a,t+F(1,2))+integral(a,t)
        assert row==2*integral(a,t)>0
        for j in range(1,41):
            y=F(j,80)
            assert value(a,abs(t-y))-value(a,t+y)>0
        for e in [F(0),F(1,100),F(1,10),F(3,10)]:
            p=[c*e for c in b]
            p[0]+=1
            assert p[0]>0
            q=centered_primitive(square(p))
            q1=centered_primitive(b)
            q2=centered_primitive(square(b))
            for x in (t,1-t):
                assert value(q,x)==e*(2*value(q1,x)+e*value(q2,x))
                assert 2*value(q1,x)+e*value(q2,x)<0
            trials+=1
print("folded row sums",120,"positive kernel pairs",4800)
print("travel multipliers including e=0",trials)

# The coefficient of N^{-1}sin(2Nt) in the derivative of the normalized square.
# y = sin + b1*cos/N + b2*sin/N^2
# y'= N*cos - b1*sin + d1*cos/N
for q in range(-3,4):
    for Q in range(-3,4):
        for q0 in range(-3,4):
            b1=-F(Q,2)
            b2=F(q+q0,4)-F(Q*Q,8)
            d1=F(q0-q,4)-F(Q*Q,8)
            assert 2*(b2+d1-b1*b1)-q0==-Q*Q
print("normalized WKB coefficient checks",343)
