if not __debug__:
    raise SystemExit("Enable assertions")
# Finite 1+1 dimensional causal order. This tests implications, not the continuum theorem.
from itertools import product
points=list(product(range(-4,5),repeat=2))
def pre(a,b):return b[0]-a[0]>=abs(a[1]-b[1])
def sp(a,b):return not pre(a,b) and not pre(b,a)
cases=0
for x,c,h in product(points,repeat=3):
    if pre(x,c) and not pre(x,h) and sp(h,c):
        assert sp(h,x)
        cases+=1
print('probe implications',cases)
# The union of causal cones through (0,0) fits in the causal hull
# of the full shadow on any available horizontal slice.
for s in range(-4,5):
    shadow=[x for x in points if x[0]==s and not sp(x,(0,0))]
    for p in points:
        if not sp(p,(0,0)):assert any(not sp(p,x) for x in shadow)
print('two-sided shadow, 9 slices')
