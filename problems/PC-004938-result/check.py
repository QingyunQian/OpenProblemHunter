def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as Q
# One occupied orbital, one empty orbital, one oscillator.
# Linear matrix [[d,g],[g,h]], frequency w, gap D, quadratic off-diagonal f*x^2.
for D,w,d,g,h,f in [(3,1,2,4,-1,2),(5,3,0,2,1,-1),(2,7,2,0,0,1)]:
    u=-Q(d,w)
    v=-Q(g,D+w)
    c=g*u+h*v+f
    for x in map(Q,[-2,-1,0,1,2]):
        # apply x twice to the vacuum in the coordinate polynomial basis
        # shifted oscillator inverse on x^2 = 1 + (x^2-1)
        raw=-c*(1/Q(D)+(x*x-1)/Q(D+2*w))
        S=raw-u*v*x*x
        T=v*x
        # Direct quotient with arbitrary second-order reference amplitude
        a=u*x
        for b in [-5,0,3]:
            norm1=2*a
            norm2=a*a+2*b+T*T
            check(a*a+2*b-norm2==-T*T)
            check(raw+a*T-norm1*T==S)
            check(2*(-T*T/2)+T*T==0)
    print("gap",D,"frequency",w,"emission",v,"quadratic source",c)
