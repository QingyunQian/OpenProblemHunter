def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from itertools import product
# Compare entropy exactly by exponentiating the difference to a common power.
# A=(99,99,2)/200 and B=(5,1,1)/7.
K=1400
def exp_H(v):
    out=F(1)
    for a in v:
        out*=F(sum(v),a)**(K*a//sum(v))
    return out
check(exp_H([99,99,2])<exp_H([5,1,1]))
print("strict full-rank entropy reversal certified")
# Householder projective bases and their half-weight union as a POVM.
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def basis(t):
    return [[int(i==j)-F(2*x*y,dot(t,t)) for j,y in enumerate(t)]
            for i,x in enumerate(t)]
s=[8,3,2,1]
def score(x):return max(0,s[0]*x[0]**2-sum(z*v*v for z,v in zip(s[1:],x[1:])))
tests=0
for t in product((1,2),repeat=4):
    for w in product((1,3),repeat=4):
        a=basis(t)+basis(w)
        norm=sum(map(score,a))/2
        check(norm>=s[0]-sum(s[1:]))
        for x,y in product(a,repeat=2):
            check(sum(z*u*v for z,u,v in zip(s,x,y))**2>=score(x)*score(y))
            tests+=1
print(tests,"rank-one pair inequalities")
# Normalized D^r propagation suppresses every subleading component.
for r in [2,8,30]:
    for j in range(1,4):
        check(F(s[j]**(2*r),sum(x**(2*r) for x in s))<=F(3,8)**(2*r))
print("steering-ratio checks OK")
