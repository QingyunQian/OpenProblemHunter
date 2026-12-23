def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
# rank-two projection with the fourth coordinate split into a countable-style finite tail
# Two orthogonal rows from a four-point Hadamard matrix, with entries 1/2.
u=[F(1,2)]*3+[F(3,10),F(4,10)]
v=[u[0],-u[1],u[2],-u[3],-u[4]]
P=[[a*b+c*d for b,d in zip(u,v)] for a,c in zip(u,v)]
for i in range(5):
    for j in range(5):
        check(sum(P[i][k]*P[k][j] for k in range(5))==P[i][j])
check([P[i][i] for i in range(5)]==[F(1,2)]*3+[F(9,50),F(8,25)])
print("Five fractional occupations, rank two, exact projection and diagonal verified")
