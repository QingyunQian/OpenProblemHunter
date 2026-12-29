from itertools import product, combinations
from fractions import Fraction as F

T = {0:0, 6:9, 5:5, 3:3}
def f(x):
    return T.get(x,1)
def d(x,y):
    return bin(x^y).count("1")
for a,b in product(range(8),repeat=2):
    assert d(f(a),f(b)) <= d(a,b)
left, right = [3,5,6],[1,2,4,7]
def code(m,j):
    return sum(((a>>j)&1)<<(len(m)-1-i) for i,a in enumerate(m))
for j in range(4):
    assert f(code(left,j))==code(right,j)
def cost(s,w):
    return sum(w*d((s>>i)&1,(s>>j)&1) for i,j in combinations(range(4),2))
err=[]
for s in range(1,15):
    err.append(abs(1-cost(s,F(2,7))))
    h=(s&1) ^ int(d(s,0)!=2)
    assert cost(s,F(1,4))+F(h^(s&1),4)==1
assert set(err)=={F(1,7)}
assert 3*(1+max(err))==4*(1-max(err))
print("64 label pairs, 4 terminal images and both 14-cut tables verified.")
