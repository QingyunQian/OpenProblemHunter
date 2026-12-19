from simple import *
exec(open("small0.txt").read())
for V,s,g in vertices(100):
 for nb in product(*(neighbors(t,s,j) for t,j in V)):
  a=[j-t for t,j in V]
  if any(s+a[i]==4 and sum(1 for k in range(3) if k!=i for x in nb[k] if a[k]+x>=3)>1 for i in range(3)):continue
  if 11*s-21>sum(C.get(k,0)*v for k,v in arcs(V,s,nb,0)):print('fail',V,nb);quit()
print('pass')
