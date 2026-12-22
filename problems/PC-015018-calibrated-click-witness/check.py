from fractions import Fraction as F
from math import log,ceil
eta = F(1,5)
d = F(1,100)
c = 1-d
a = eta/2
v = [((x-d)/c, (y-d)/c) for x in (0,1) for y in (0,1)]
scores = [a*(x+y)-x*y-a*a for x,y in v]
R = max(scores)-min(scores)
eps = F(1,10000)
G = a*a-2*eps*R
print(scores,'range',R,'margin',G)
assert G>0
print('fixed N', ceil(2*float(R/G)**2*log(100)))
print('critical threshold',float(eps*R)+float(R)*(log(100)/400000)**0.5)
print('lower alt.',float(a*a-eps*R))
