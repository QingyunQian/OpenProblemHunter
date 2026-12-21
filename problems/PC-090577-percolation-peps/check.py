"""Rational contraction and normalized conditional probabilities on a diamond graph."""
from fractions import Fraction as F
from itertools import product
from math import prod
# Four vertices in a square. Vertex 0 is the target and 3 the changed environment.
# At 1 and 2 use positive non-diagonal four-dimensional Gram matrices.
def eye(i,j):return int(i==j)
def M(w,i,j):
    return 4*eye(i,j)+w[i]*w[j]
def contract(W):
    words=list(product(range(2),repeat=4))
    def ends(w):
        a,b,c,d=w
        return [2*a+b,2*a+c,2*b+d,2*c+d]
    return F(sum(prod(f(i,j) for f,i,j in zip(W,ends(x),ends(y))) for x in words for y in words),16)
def project(w):
    return lambda i,j:w[i]*w[j]
def unit(i,j):return 4*eye(i,j)
def measure(boundary):
    terms={}
    for a,b in product((0,1),repeat=2):
        W=[eye,[unit,project([1,1,1,-1])][a],[unit,project([1,-1,1,1])][b],project(boundary)]
        weight=contract(W)
        assert weight>=0
        W[0]=project([1,0,0,0])
        terms[a,b]=weight,contract(W)
    z=sum(v[0] for v in terms.values())
    r=sum(v[1] for v in terms.values())/z
    p=sum(v[0] for k,v in terms.items()if k[0])/z
    assert p<=F(1,2)
    for a in (0,1):
        w0,w1=terms[a,0][0],terms[a,1][0]
        assert w1<=w0
    assert terms[0,0][1]*4==terms[0,0][0]
    return r,p
answers=[]
for b in ([1,0,0,0],[0,0,0,1],[1,1,-1,1],[1,-1,1,0]):
    r,p=measure(b)
    print('target and first conditional activation',r,p)
    answers.append(r)
assert max(answers)>min(answers)
assert max(answers)-min(answers)<=1-F(1,2)**2
