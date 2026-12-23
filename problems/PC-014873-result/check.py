"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for aa in [(F(1,3),F(1,5),F(1,3)),(F(2,5),F(1,7),F(2,9),F(3,5))]:
    s=1/sum(1/a for a in aa)
    weights=[s/a for a in aa]
    check(sum(weights)==1 and sum(a*w*w for a,w in zip(aa,weights))==s)
    check(all(a*w==s for a,w in zip(aa,weights)))
levels=[-8,-1,0,4,11]
for left,right in combinations(range(-12,14),2):
    cells=[-100]+[F(a+b,2) for a,b in zip(levels,levels[1:])]+[100]
    lengths=[max(0,min(b,right)-max(a,left)) for a,b in zip(cells,cells[1:])]
    counts=[0]*len(levels)
    for j in range(2*left,2*right):
        counts[min(range(len(levels)),key=lambda k:abs(4*levels[k]-2*j-1))]+=1
    check(counts==[2*x for x in lengths])
print("Scalar covariances and all clipped cells for 325 windows checked")
print("PC-14873 passed")

from math import erf,exp,pi,sqrt
for r in (0.01,0.1,0.5,1,2):
    for x in (-2,-1,-.5,.25,1,3):
        def cdf(z):return (1+erf(z/sqrt(2)))/2
        def primitive(z):return z*cdf(z)+exp(-z*z/2)/sqrt(2*pi)
        diff=abs((primitive(x+r)-primitive(x-r))/(2*r)-cdf(x))
        if diff>r*r*exp(-.5)/sqrt(2*pi)/3+1e-13:raise ArithmeticError(diff)
print("30 Gaussian box transfer tests passed")
