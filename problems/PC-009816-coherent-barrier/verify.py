if not __debug__:
    raise SystemExit("Enable assertions")
from fractions import Fraction as F
def mul(a,b):return [[sum(i*j for i,j in zip(row,col)) for col in zip(*b)] for row in a]
def sub(a,b):return [[i-j for i,j in zip(r,s)]for r,s in zip(a,b)]
def gen(w):
    return [[0 if i//3==j//3 else (-w[j-3][i] if i<3 else w[i-3][j]) for j in range(6)]for i in range(6)]
V=[[0,1,0],[F(3,5),0,F(4,5)],[F(4,5),0,F(-3,5)]]
R=[[1,0,0],[0,1,0],[0,0,-1]]
B=gen([[int(i==j)for j in range(3)]for i in range(3)])
assert mul(V,list(zip(*V)))==[[1,0,0],[0,1,0],[0,0,1]]
# Realification uses W=V and tests the skew part directly.
def comm(w):
    a=gen(w)
    c=sub(mul(a,B),mul(B,a))
    assert all(c[i][j]==0 for i in range(3)for j in range(3,6))
    z=[r[:3]for r in c[:3]]
    assert z==sub(w,list(zip(*w)))
    return z
x=comm(V);y=comm(mul(R,mul(V,R)))
assert all(x[i][j]+y[i][j]==0 for i in range(3)for j in range(3)if i==2 or j==2)
assert x[0][1]+y[0][1]==F(4,5)
print('Flag blocks and leakage cancellation passed. Surviving entry 4/5.')
