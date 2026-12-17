from itertools import combinations
from collections import Counter
def cases():
 for t in combinations('AC AP AQ BC BP BQ CP CQ PQ'.split(),6):
  d=Counter(''.join(t))
  if d['P']<3 or d['Q']<3 or d['C']<2 or not d['A'] or not d['B']:continue
  orbit={tuple(sorted(''.join(sorted(x.translate(str.maketrans('ABPQ',s)))) for x in t)) for s in ['ABPQ','BAPQ','ABQP','BAQP']}
  if min(orbit)==t:yield t
if __name__=='__main__':
 for t in cases():print(t)
