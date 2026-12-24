def check(value):
    if not value: raise ArithmeticError("test failed")

# Real Pauli X on center and first leaf, Z on center and second leaf.
from fractions import Fraction as F
def s(i,v):
    w=[0]*8
    for x,a in enumerate(v):
        if i==0:
            w[x^1]+=a;w[x^2]+=a
        else:w[x]+=a*((-1)**(x&1)+(-1)**(x>>2))
    return w
def word(seq,v):
    for i in reversed(seq):v=s(int(i),v)
    return v
for x in range(8):
    v=[int(j==x) for j in range(8)]
    h=[0]*8
    for c,seq in [(1,'0011'),(1,'1100')]+[(F(-1,2),p+q) for p in ('01','10') for q in ('01','10')]:
        h=[b+c*a for a,b in zip(word(seq,v),h)]
    target=[0]*8
    target[x]=2+4*(-1)**((x&1)+(x>>2))
    target[x^3]=4
    check(h==target)
print("Full adjacent pair operator verified on 8 basis columns using exact fractions")
from fractions import Fraction as Ratio
for j in range(26):
    a0=Ratio(j,100)
    x0=(Ratio(1,2)+a0)/(1-a0)
    check(x0<=1)
    for b0 in (0,Ratio(1,4),1,4):
        check((1+b0)*x0+b0*(x0+1)<=1+3*b0)
print("104 number-domain and linewidth inequalities")
