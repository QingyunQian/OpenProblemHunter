def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sqrt
for C in (-.006,0,.004):
    A,B=.997,1.002
    for v in (.2,.5,.8):
        def acc(v,e):
            return 2*e*(A-2*C*v-B*v*v)**1.5/(A*B+C*C)-.1*v-.02*e*e
        def D(v):return (acc(v,1)-acc(v,-1))/2
        R=lambda v:(D(v)/D(0))**(2/3)
        check(abs((R(-v)-R(v))/(4*v)-C/A)<1e-13)
        check(abs((2-R(v)-R(-v))/(2*v*v)-B/A)<1e-13)
s=1e-5
print("errors",sqrt(2)*.36*s/4.8,.36*sqrt(6)*s/1.92)
