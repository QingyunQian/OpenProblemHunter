"""Integer lower comparison and rational invariant-region checks."""
from fractions import Fraction as F
from math import factorial as fac
U=2**40
H=32

def kernel(i,j):
    common=fac(2*i)*fac(2*j)*fac(i+j)
    bottom=fac(2*(i+j))
    row=[]
    total=F(0)
    for k in range(min(i,j)+1):
        p=F(common*4**k,bottom*fac(2*k)*fac(i-k)*fac(j-k))
        total+=p
        if 1<=k<=H:row.append((k,(U*p.numerator)//p.denominator))
    assert total==1
    return row

table=[(i,j,1+(i!=j),kernel(i,j)) for i in range(1,2*H+1) for j in range(1,i+1)]
p=[0]*(H+1)
p[1]=U
for g in range(1,501):
    a=[0]*(2*H+1)
    for i,x in enumerate(p):
        for j,y in enumerate(p):a[i+j]+=x*y
    assert sum(a)==U**2
    v=[0]*(H+1)
    for i,j,s,row in table:
        r=a[i]*a[j]*s
        if r:
            for k,z in row:v[k]+=r*z
    p=[u//U**4 for u in v]
    p[0]=U-sum(p)
    assert min(p)>=0 and sum(p)==U
    if g%100==0:
        m=F(sum(2*i*x for i,x in enumerate(p)),U)
        print("generation",g,"lower mean",m)
assert 44<m<45

t=sum(F(12**j,fac(j)) for j in range(41))
assert 81*F(160,159)**2/t<F(".001")
assert 81**2/t+F(1,79)**2<F(".05")
assert F(63,10)**2<40
for x,lo,y in [("2","-.32","1.25"),("1.25","-.11",".95"),(".95","-.02",".85"),(".85",".009",".85")]:
    x,lo,y=map(F,(x,lo,y))
    assert x*(6*x+F(".2"))<=(F("2.5")*x)**2
    a=10*x/(F("3.975")**2*F("6.3"))+(24*x+F(".8")+4*x*x)/(F("3.975")**2*79)+F(".001")
    b=(24*x+F(".8")+36*x*x)/F("1.975")**2+F(".05")
    d=(1-x-F(".007")-a)/4
    up=(F(1,2)+F(1,80)+x/4+a/2+b/640)/(1+min(0,d/40))
    assert d>lo and up<y
    print("x",x,"increment >",lo,"new ratio <",y)
