def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sqrt,pi,hypot
for t in (1e-4,1e-6,1e-8):
    g=t**1.5
    for b in (.25,t):
        f=lambda q:q-g+hypot(b*q,2*g)
        l,r=0,10*t
        for _ in range(90):
            m=(l+r)/2
            if f(m)<2*pi*t:l=m
            else:r=m
        s=sqrt(12)*g/b
        check(abs(f(r)/(2*pi*t)-1)<1e-12)
        check((s<r)==(b==.25))
        check((g>4*g*g/hypot(b*r,2*g))==(s<r))
        print('T %.1e b %.1e saddle/pole %.6g'%(t,b,s/r))

from math import sqrt
# An unbounded-loss sequence with isolated 2 by 2 active block and diagonal tail.
# V=(1,0,0,...), K_12=K_21=2, D=(1,1,2,3,...)
for j in (3,5,7,9):
    T=10.**-j
    g=T**1.5
    q=2*3.141592653589793*T
    d=sqrt((q/2)**2+4*g*g)
    S=g-4*g*g/d
    check(S>0 and S<=g)
    check((1-q/(2*d))/2<=4*(g/q)**2+1e-14)
print('positive edge sign with arbitrarily large diagonal spectator loss checked')
