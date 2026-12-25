def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
from fractions import Fraction as Q
# Pairs stand for a + b*i*sqrt(3). Check the unnormalized core 4U.
def mul(x,y):
    a,b=x;c,d=y
    return a*c-3*b*d,a*d+b*c
def dot(u,v):
    z=[mul(x,(a,-b)) for x,(a,b) in zip(u,v)]
    return tuple(map(sum,zip(*z)))
def mat(d):
    def f(i,j):
        if i==j:return (0,0)
        if i<5 and j<5:return (1,1 if (i-j)%5 in (1,4) else -1)
        if i>=5 and j>=5 and (i-5)//2==(j-5)//2:return (4,0)
        return (0,0)
    return [[f(i,j) for j in range(d)] for i in range(d)]
phases=[(2,0),(-1,1),(-1,-1)]
for d in range(5,32,2):
    M=mat(d)
    check(M==[list(x) for x in zip(*M)] and all(M[i][i]==(0,0) for i in range(d)))
    for i,j in product(range(d),repeat=2):
        check(dot(M[i],M[j])==(16*int(i==j),0))
    check(sum(dot([M[i][j]],[M[i][j]])[0] for i in range(d) for j in range(i))==8*d)
print('symmetric hollow unitaries checked in odd dimensions 5..31')
# Direct assignment of input columns 0,1 at i,j and 2 everywhere else.
# Common scalar phase omitted. Remaining amplitude has integer scale 4*2.
for d in (5,7):
    M=mat(d)
    hits=0
    for row in product(range(3),repeat=d):
        W=[[mul(M[i][j],phases[(row[j]+2*sum(row[k] for k in range(d) if k!=i and k!=j))%3]) if i!=j else (0,0) for j in range(d)] for i in range(d)]
        for i,j in product(range(d),repeat=2):
            check(dot(W[i],W[j])==(64*int(i==j),0))
        hits+=1
    prob=hits*Q(2,d*d*3**d)
    check(prob==Q(2,d*d))
    print(d,hits,prob,'relative gain',prob/Q(2,d*(d+1)))
