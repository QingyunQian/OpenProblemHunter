"""Exact checks for the rotation threshold, a finite interaction, and cyclic moments."""
from fractions import Fraction as F
from itertools import product

count=0
for x,y in product([F(i,10) for i in range(1,11)], repeat=2):
    def score(a,b,c):
        return (a+b+c)*(x*x/a+y*y/b+(x*y)**2/c)
    assert score(x,y,x*y)==(x+y+x*y)**2
    for a,b,c in product([1,2,3,5,7], repeat=3):
        assert score(a,b,c)>=score(x,y,x*y)
        count+=1
print(count,"metric comparisons PASS")
assert F(1,2)+F(1,3)+F(1,6)==1
assert 3*(2*F(1,100)+F(1,10000)) < 1
def rotate(v):
    x,y,z=v
    return (-z,y,x)
p=(1,0,0)
assert rotate(p)==(0,0,1)
for _ in range(4):
    p=rotate(p)
assert p==(1,0,0)
print("boundary eta=(1/2,1/3) and C4 correlation witness PASS")
for m in range(3,65):
    weights={0:1}
    for j in range(1,m+1):
        new={}
        for k,v in weights.items():
            for t in (0,0,-1,1):
                new[k+t]=new.get(k+t,0)+v
        weights=new
        circle=weights[0]
        cyclic=sum(v for k,v in weights.items() if k%m==0)
        assert cyclic-circle==(2 if j==m else 0)
print("Cyclic orders 3 through 64, first extra invariant at the order PASS")
