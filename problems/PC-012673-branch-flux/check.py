from math import sqrt,pi
from statistics import NormalDist
for n in (1,2,5,20):
    p=NormalDist(0,1/sqrt(2*n))
    bins=[-20,-1,-.1,0,.1,1,20]
    w=[p.cdf(b)-p.cdf(a) for a,b in zip(bins,bins[1:])]
    if abs(sum(w)-1)>1e-13:raise ArithmeticError
    print(n,"probability near zero",round(w[2]+w[3],9))
for N in (10,100,1000):
    print(N,"expected H^-2 norm squared",round(sum(.5*n/(1+n*n)**2 for n in range(1,N+1)),9))
