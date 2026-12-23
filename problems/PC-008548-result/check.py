def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import combinations
for n in range(4,7):
 L=3*n
 labels={sum(range(i,L,3))%L for i in range(3)}
 check(len(labels)==3)
 for I in combinations(range(L),n):
  A=set(I)
  good=A.intersection(range(0,L,3))
  if 6*len(good)<5*n:continue
  for k in (1,2):
   moves=[(i,(i+k)%L) for i in good if (i+k)%L not in A]
   check(3*len(moves)>=2*n)
   for i,j in moves:check((sum(I)-i+j)%L==(sum(I)+k)%L)
print("Three labels and occupation/momentum inequalities passed for N=4,5,6")
