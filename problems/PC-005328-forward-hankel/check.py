from fractions import Fraction as F
def require(x):
    if not x: raise ArithmeticError()
def moments(spec,h,sym,n):
    # Taylor coefficients at x=1. Multiply normalized linear factors.
    v=[F(1)]+[F(0)]*n
    def factor(t,inverse=False):
        for i in (range(1,n+1) if inverse else range(n,0,-1)):
            v[i]+=(-t if inverse else t)*v[i-1]
    half=F(h,2)
    if sym:
        factor(F(1,4),True)
    else:
        factor(F(1,2))
    factor(F(-1,2),True)
    for b in spec:
        if b==h: continue
        factor(-half/(b-h))
        factor(-half/b,True)
        if sym:
            factor(half/b)
            factor(half/(b+h),True)
    out=[]
    for k in range(n+1):
        out.append(v[0])
        v=[i*(i+1)*v[i]+2*(i+1)**2*v[i+1] for i in range(len(v)-1)]
    return out
def det(M):
    if not M:return 1
    return sum((-1)**i*z*det([r[:i]+r[i+1:] for r in M[1:]]) for i,z in enumerate(M[0]))
for sym in [0,1]:
    for h in range(1,11):
        m=moments([h],h,sym,10)
        require(m[0]==1)
        for n in range(1,6):
            require(det([m[i:i+n] for i in range(n)])>0)
print('one-pole tests passed')
m=moments([1,5,6],5,True,8)
d=det([m[i:i+5] for i in range(5)])
require(d==F(-210698753613730307796787398099216309680319131143,635603431212363775732957584))
print('symmetric pole 5, size 5 determinant',d)
for b in range(2,8):
    m=moments(list(range(1,b+1)),1,False,8)
    require(m[1]==1+F(1,b))
print('telescoping first-pole derivative passed')
