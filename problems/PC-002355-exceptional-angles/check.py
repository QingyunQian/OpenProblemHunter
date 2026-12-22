"""Sanity check in an exactly Gaussian sector model with chi=1."""
from math import cos, sin, tan, pi, exp, expm1, fsum
for b in (3,5,11):
    theta=2*pi/b
    for N in ((b-1)//2,(3*b-1)//2,(b+1)//2):
        zero = (2*N+1)%b == 0
        limit = 2*tan(theta/2) if zero else 0.
        values=[]
        for V in (1e4,1e7,1e10):
            D0=0. if zero else sin((N+.5)*theta)/sin(.5*theta)
            D=D0+2*fsum(cos(q*theta)*expm1(-q*q/(2*V)) for q in range(1,N+1))
            A=2*fsum(q*sin(q*theta)*exp(-q*q/(2*V)) for q in range(1,N+1))
            values.append(A/(V*D))
        print(b,N,values,"target",limit)
        assert abs(values[-1]-limit)<1.e-6
