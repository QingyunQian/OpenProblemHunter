def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from itertools import product
def check(value):
    if not value:
        raise ArithmeticError("certificate failure")

def matmul(A,B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]

def M(u):
    a=F(1,2)-F(27,2)*u
    b=F(1,2)-F(7,2)*u
    return [[a*(i==j) for j in range(3)] for i in range(3)]+[[b]*3]+[
        [u*(1 if i==j else 8) for j in range(3)] for i in range(3)]

def stochastic(A):
    return all(min(col)>=0 and sum(col)==1 for col in zip(*A))
def overlap(A):
    return sum(map(min,A))
def halfdist(A,B):
    return max(sum(abs(x-y) for x,y in zip(a,b))/2 for a,b in zip(zip(*A),zip(*B)))
def simulator(u,v):
    delta=v-u
    a,b=M(u)[0][0],M(u)[3][0]
    V=[[F(i==j) for j in range(7)] for i in range(7)]
    V[3][3]-=F(7,2)*delta/b
    for j in range(3):
        V[j][j]-=F(27,2)*delta/a
        V[4+j][3]=F(7,6)*delta/b
        for k in range(3):
            if k!=j:
                V[4+k][j]=F(27,4)*delta/a
    return V

# The coefficient 2 from rounding follows from
# 2*(x*x+(1-x)**2)-1 == (2*x-1)**2.
# The inverse weights in each column are 1, 1/8, 1/8.
check(F(2,9)*(1+2*F(1,8))==F(5,18))
check(2*(F(18,5)-F(7,2))==F(1,5))
for x in [F(i,20) for i in range(21)]:
    f=x*x/(x*x+(1-x)**2)
    check(f<=2*x*x and 1-f<=2*(1-x)**2)

# Exact noncommuting 2x2 tests. Four times a Pauli basis gives
# a trace-norm lower and upper enclosure via integer square roots.
from math import isqrt
scale=10**18
def norm2(c):
    # Hermitian c0 I + c1 X + c2 Y + c3 Z with integer coefficients.
    s=sum(x*x for x in c[1:])
    q=isqrt(s*scale*scale)
    r=q+(q*q!=s*scale*scale)
    return 2*max(abs(c[0])*scale,q),2*max(abs(c[0])*scale,r)
def lin(mats,w):
    return tuple(sum(a*b for a,b in zip(w,col)) for col in zip(*mats))
cases=0
for vec in product(range(-1,2),repeat=6):
    a,b,c,d,e,f=vec
    triple=[(a,b,0,0),(c,0,d,0),(e,0,0,f)]
    h=norm2(lin(triple,[1,1,1]))
    R=[norm2(lin(triple,weights)) for weights in [(1,8,8),(8,1,8),(8,8,1)]]
    K=[norm2(x) for x in triple]
    # 2 sum ||R_i|| <= 27 sum ||A_i|| + 7 ||H||.
    check(2*sum(x[1] for x in R)<=27*sum(x[0] for x in K)+7*h[0])
    cases+=1
print(cases,"exact Pauli-triple inequalities")
grid=[F(i,32*16) for i in range(17)]
pairs=0
for u in grid:
    B=M(u)
    check(stochastic(B) and overlap(B)==F(1,2)-u/2)
    for v in grid:
        if v<u:continue
        V=simulator(u,v)
        T=matmul(V,B)
        check(stochastic(V) and stochastic(T))
        check(overlap(T)==overlap(B))
        check(halfdist(T,M(v))==(v-u)/6)
        pairs+=1
print(pairs,"exact stochastic simulators and matching overlap bounds")
print("endpoint overlap",overlap(M(grid[-1])))
print("endpoint half diamond distance",halfdist(matmul(simulator(0,grid[-1]),M(0)),M(grid[-1])))
