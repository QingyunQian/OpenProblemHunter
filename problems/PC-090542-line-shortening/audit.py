"""Independent integer-grid midpoint and trapezoid bounds on the log integral.
Use the trapezoid inequality ln(b/a) <= (b-a)(1/a+1/b)/2
and the reverse bound 2(b-a)/(a+b), by convexity of 1/t.
"""
from fractions import Fraction as Q

def integral(u):
    assert 1<=u<=2
    N=100000
    # Rational mesh, rounded outwards at 10^-20 for every panel.
    a,b=u.numerator,u.denominator
    g=a-b
    scale=10**20
    low=high=0
    for j in range(N):
        r=N*b+j*g
        low+=scale*2*g//(2*r+g)
        high+=scale*g*(2*r+g)//(2*r*(r+g))+1
    return Q(low,scale),Q(high,scale)

two=integral(Q(2))
def log2up(q):
    k=0
    while q>2:
        q=q/2
        k+=1
    return k+integral(q)[1]/two[0]

for n,k,d in [(104384290,30000000,29391276),(74993014,5304362,30608724)]:
    l,h=Q(0),Q(1,2)
    for _ in range(52):
        t=(l+h)/2
        if (1-2*t)**2*n*n<=4*d*(n-d):
            h=t
        else:
            l=t
    assert (1-2*h)**2*n*n<=4*d*(n-d)
    cap=h*log2up(1/h)+(1-h)*log2up(1/(1-h))
    assert k-n*cap>Q(1,100)
    print('Certified gap in units 1e-9 exceeds', int((k-n*cap)*100))
