def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
# Homogeneous degree Q polynomial basis; exact nonorthonormal spin matrices.
def mul(a,b):
    return [[sum(x*y for x,y in zip(r,c)) for c in zip(*b)] for r in a]
def comm(a,b):
    x,y=mul(a,b),mul(b,a)
    return [[u-v for u,v in zip(p,q)] for p,q in zip(x,y)]
for Q in range(3,7):
    idx=[(i,j) for i in range(Q+1) for j in range(i+1,Q+1)]
    def spin(sign):
        a=[[0]*len(idx) for _ in idx]
        for col,pair in enumerate(idx):
            for h,x in enumerate(pair):
                t=list(pair);t[h]+=sign
                if t[0]<t[1] and tuple(t) in idx:
                    a[idx.index(tuple(t))][col]+=Q-x if sign==1 else x
        return a
    a,b=spin(1),spin(-1)
    z=comm(a,b);p=mul(a,b);q=mul(b,a);zz=mul(z,z)
    c=[[2*(i+j)+k for i,j,k in zip(r,s,t)] for r,s,t in zip(p,q,zz)]
    # Any invariant pair channel is a polynomial in the pair Casimir.
    check(all(not any(map(any,comm(c,m))) for m in [a,b,z]))
    check(any(map(any,comm(c,[[int(i==j)*(x*x+y*y) for j in range(len(idx))] for i,(x,y) in enumerate(idx)]))))
print('four exact exterior-square Casimir tests and nonaffine controls passed')
