def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import permutations
from fractions import Fraction as F
def det(M):
    n=len(M)
    def term(p):
        s=(-1)**sum(a>b for i,a in enumerate(p) for b in p[i+1:])
        for i,j in enumerate(p): s*=M[i][j]
        return s
    return sum(map(term,permutations(range(n))))
# Jordan chain, an oblique zero eigendirection in the last two sites
B=[[0,2,0,0],[0,0,0,0],[0,0,1,-2],[0,0,0,0]]
for k in (1,2):
    C=B if k==1 else [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in B]
    A=[[sum(x*y for x,y in zip(a,b)) for a in zip(*C)] for b in zip(*C)]
    m=k+1
    for z in map(F,['0','1/5','1/2','1','-1']):
        def D(t,unit=False):
            return det([[a+(t*(1 if unit else int(i%2==1)-z) if i==j else 0) for j,a in enumerate(row)] for i,row in enumerate(A)])
        # interpolate D(t)/t^m from positive nodes at zero
        def lead(unit):
            from math import comb
            return sum((-1)**(t-1)*comb(5-m,t)*F(D(t,unit),t**m) for t in range(1,6-m))
        check(lead(False)==lead(True)*(-z)*(1-z)**(k-1)*(F(1,5)-z))
    print("power",k,"nullity",m,"probe polynomial verified")

from math import sin,cos,sqrt
# Rank-one 2D compression, perturbed null direction, arbitrary probe angle.
for n in range(1,50):
    theta=n/100
    e=2*sin(theta/2)
    for j in range(71):
        a=j/10
        check(abs(cos(a+theta)**2-cos(a)**2)<=4*sqrt(2)*e)
print('rotation and concentration margins checked')
