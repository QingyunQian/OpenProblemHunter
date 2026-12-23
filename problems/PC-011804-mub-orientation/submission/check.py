from itertools import product
from math import comb
# Independent integral determinant by fraction-free elimination
A=[[100*(i==j)-10 for j in range(9)] for i in range(9)]
z=1
for k in range(8):
    for i,j in product(range(k+1,9),repeat=2):
        v=A[i][j]*A[k][k]-A[i][k]*A[k][j]
        assert v%z==0
        A[i][j]=v//z
    z=A[k][k]
assert A[-1][-1]==10**17 and comb(10,2)%2==1
for a,b in product(range(-10,11),repeat=2):
    if a*a+b*b==10:assert b%2==1
assert all(len(set(s))<3 for s in product(range(2),repeat=3))
print(A[-1][-1],comb(10,2))
