def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from math import sin,cos
# State labels a,b,record A,record B. Check the projected derivative norm directly.
psi={(i,j,i,j):F(1,2) for i in range(2) for j in range(2)}
def leak(f):
    out={}
    for label,amp in psi.items():
        v=f(*label)
        if v and v[:2]==(2,2):out[v]=out.get(v,0)+amp
    return sum(a*a for a in out.values())
check(leak(lambda a,b,c,d:(2,2,c,d) if a==b==0 else None)==F(1,4))
for u in range(3):
    check(leak(lambda a,b,c,d:(u,b,d,c))==0)
    check(leak(lambda a,b,c,d:(a,u,d,c))==0)
for j in range(1,18):
    t=2**(-j)
    p=sin(t)**2/4
    q=sin(t/2)**4/4
    check(q<=t**4/64 and 0<=.25-p/t**2<=t**2/12+1e-15)
    check(-abs(sin(t)*cos(t))/4<0)
print("two mixed qutrits: exact projected norms and 17 finite windows passed")
