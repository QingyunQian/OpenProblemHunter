"""Sensitivity envelopes from a visual reading of Fig. S5 in arXiv:2305.11082."""
from math import atanh,tanh,exp,sqrt
from itertools import product
def infer(l,r):
    a,b=(1-l)/(1+l),(1-r)/(1+r)
    x,y=atanh(a),atanh(b)
    # line ordering by increasing wavelength
    # coherent example: left arm returns power to the right port
    # right weak/strong amplitude ratio (sqrt(l)+rho)/(1+rho*sqrt(l))
    rho=(sqrt(r)-sqrt(l))/(1-sqrt(l*r))
    return a,-b,a-b,exp(x-y),tanh((x+y)/2),(a-b)/(a+b),rho**2
for row in [infer(.04,.28)]+[tuple(f(x) for x in zip(*(infer(l,r) for l,r in product([.02,.06],[.26,.30])))) for f in (min,max)]:
    print(' '.join('%.6f'%z for z in row))
bins=[22,17,15,12,13,8,2,2,4,1,3,1,1,0,1]
print('total; above 0.2, 0.3 and 0.5 (lower edge inclusive)', sum(bins),*(sum(bins[i:]) for i in (4,6,10)))
print('bin envelope for mean',*(sum(.05*(j+r)*c for j,c in enumerate(bins))/sum(bins) for r in (0,1)))
