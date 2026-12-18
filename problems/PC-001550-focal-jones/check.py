from fractions import Fraction as F
from itertools import product
def require(x):
    if not x: raise ArithmeticError()
for a,b,d in [(3,4,5),(5,12,13),(12,5,13)]:
    s,c=F(a,d),F(b,d)
    N=[(s,0,c),(-s,0,c),(0,s,c),(0,-s,c)]
    G=[2*(1+c*c)]*2+[4*s*s]
    for j in range(3):
        rays=[[int(i==j)-n[i]*n[j] for i in range(3)] for n in N]
        require(all(sum(x*y for x,y in zip(n,r))==0 for n,r in zip(N,rays)))
        require([sum(x) for x in zip(*rays)]==[G[j]*int(i==j) for i in range(3)])
        require(sum(x*x for r in rays for x in r)==G[j])
    for u in product(range(-2,3),repeat=3):
        out=u[::-1]
        require(sum(x*x for x in u)==sum(x*x for x in out))
        require(G[2]*out[2]**2<=G[2]*sum(x*x for x in u))
    print('NA',s,'focal Gram diagonal',*G,'passed')
