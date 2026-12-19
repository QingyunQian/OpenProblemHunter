from itertools import combinations_with_replacement as comb,product,combinations
from collections import Counter
def f(s):return max(0,s-1)
def vertices(limit=1):
 for V in comb([(t,j) for t in range(3) for j in range(t,4)],3):
  s=sum(t for t,j in V);a=sorted([j-t for t,j in V])
  if s>3 or s+a[-1]>4 or s+sum(a[1:])>5:continue
  gap=6-3*s-sum(f(j-t)-f(s-t) for t,j in V)
  if gap<=limit:yield V,s,gap
if __name__=='__main__':
 for V,s,gap in vertices(0):
  print(s, ' '.join('%d>%d'%(i,j) for i,j in V))
