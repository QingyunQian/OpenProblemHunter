"""Exact envelope and threshold checks. Python 3."""
from fractions import Fraction as F
def val(a,x):return sum(c*x**i for i,c in enumerate(a))
def mult(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):r[i+j]+=x*y
    return r
def integ(a,p=0,q=1):return sum(F(x,i+1)*(q**(i+1)-p**(i+1)) for i,x in enumerate(a))
base=[1,-2,1]
D=[1,-4,3]
assert integ(mult(base,D))==F(1,10)
assert integ(base)==F(1,3)
for i in range(1,21):
    for j in range(21):
        b=F(i,21)
        c=F(j,21)
        r=[1+c*b/(1-b),-c/(1-b)]
        f=mult(r,r)
        m=b+integ(f,b)
        h=integ(D,0,b)+integ(mult(f,D),b)
        m3=b**3+integ(mult(f,[0,0,3]),b)
        assert h<=m-F(7,30)<=F(400,147)*m**3 and m3<=F(27,10)*m**3
print('441 flat then affine level-radius tests passed')
p=[-51,-48,26,60,29,4]
l,r=F(0),F(2)
for _ in range(90):
    x=(l+r)/2
    if val(p,x)<0: l=x
    else: r=x
b2=val([43,92,62,20,3],l)/val(mult([4,2],[4,3,2,1]),r)
assert F(27,10)+F(400,49)*F(344,1000)**2<b2
assert 1-F(27,10)/b2>F(264,1000)
print('B squared lower',float(b2),'curvature threshold',float((b2-F(27,10))*49/400)**.5,'regression threshold',float(1-F(27,10)/b2))
