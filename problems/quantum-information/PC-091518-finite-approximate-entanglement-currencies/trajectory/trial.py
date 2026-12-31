"""Flag ambiguity and double-event tail, then the scale of a block rotation."""
from itertools import product, combinations
from math import comb, log2, sqrt
letters=((0,1,1),(1,0,1),(1,1,0),(1,1,1))
seen=set()
for j in range(1,6):
 for a in product(letters,repeat=j):
  caps=tuple(min(2,sum(row)) for row in zip(*a))
  if j==1: seen.add(caps)
  else: assert max(caps)==2 and caps not in seen
print('one-event patterns',sorted(seen))
for e in (8,16,32,64):
 B=2**e
 # In an orthogonal tensor basis centered at u, the normalized residual
 # of v^B has mean defect count Bx / (1-(1-x)^B).
 import decimal
 decimal.getcontext().prec=75
 D=decimal.Decimal
 x=D('0.0001')/B
 mean=B*x/(1-(1-x)**B)
 print(e,'log block length, residual mean',round(mean,10))
 assert mean<2
