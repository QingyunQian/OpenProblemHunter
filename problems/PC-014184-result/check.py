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
