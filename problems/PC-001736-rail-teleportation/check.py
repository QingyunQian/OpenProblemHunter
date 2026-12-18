from itertools import combinations,product
from math import comb,sqrt
for i,j in combinations(range(1,8),2):
    if len({i*a ^ j*b for a,b in product(range(2),repeat=2)})!=4:raise ArithmeticError
M=50000
for k in (2,3):
    A=comb(M,k)
    q=1e-10
    level=0
    while 1e9*q>1e-9:
        q=A*q**k
        level+=1
        if level>20:raise ArithmeticError
    print("power, certified threshold, levels, padded calls per location, failure bound",k,A**(-1/(k-1)),level,M**level,1e9*q)
print("ratio",comb(M,2)/sqrt(comb(M,3)))
