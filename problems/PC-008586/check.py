from fractions import Fraction as F
from itertools import product
data=[((10,10),4,F(1,2)),((11,4),3,F(1,4)),((5,4),2,F(1,8)),((22,21),1,F(1))]
def options(x):
    return {F(sum(j),2) for j in product((0,1),repeat=2)
            if max([0]+[F(y-9*k,2) for y,k in zip(x,j)])<=min([10]+[y-9*k for y,k in zip(x,j)])}
assert options((11,4))=={F(1,2)}
for x,n,s in data:print(x,sorted(options(x)))
for op in [min,max]:
    u=sum(op(options(x))*n/s for x,n,s in data)/sum(n/s for x,n,s in data)
    print(op.__name__,u,"including up to 10 percent blind",u*F(9,10)+F(op([0,1]),10))
