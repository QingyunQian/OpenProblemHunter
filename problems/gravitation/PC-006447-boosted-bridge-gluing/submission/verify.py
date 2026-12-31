"""Boost, area projection and dyadic scale checks, standard library."""
from fractions import Fraction as F
from math import sqrt
for v in [0,.3,.6,.8,.95]:
    g=1/sqrt(1-v*v)
    D=[g*g,1,1]
    C=[2*t-1 for t in D]
    assert max(abs((sum(C)-t)*d-2*g*g) for t,d in zip(C,D))<1e-12
    assert abs(C[0]-4*D[0]-(sum(C)-4*D[0])+2)<1e-12
    N=50000
    avg=sum((1+(g*g-1)*((j+.5)/N)**2)**(-1.5) for j in range(N))/N
    e=g*g*avg
    p=-v*e
    assert abs(e*e-p*p-1)<1e-8
    print("v, E/m, P/m, invariant squared ratio","%.3g %.9f %.9f %.10f"%(v,e,p,e*e-p*p))
for a in [F(3,5),F(3,4),F(9,10),F(1)]:
    assert 1-2*a<0 and 2-2*a>=0
    assert (1-2*a)-1==(2-2*a)-2==-2*a
    print("decay",a,"gap power",1-2*a,"log factor",a==1)
