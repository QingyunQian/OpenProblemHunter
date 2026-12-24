def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
# An element p + q sqrt(-3) is represented by the pair (p,q).
def mul(a,b):
    x,y=a
    s,t=b
    return (x*s-3*y*t,x*t+y*s)
D=10000
def cert(x,E,g,shift):
    A=[[(F(0),F(0)) for _ in range(12)] for _ in range(12)]
    for j,(u,v) in enumerate([(2,0),(1,1),(-1,1),(-2,0),(-1,-1),(1,-1)]):
        A[j][j]=(g*(j==0)-E,0)
        for sign in (-1,1):
            A[j][(j+sign)%6]=(F(1),0)
            A[j][(j+sign*2)%6]=(F(0),F(sign,2))
        for k,(r,s) in enumerate(A[j][:6]):A[j+6][k+6]=(-r,-s)
        r,s=F(3,4)*(F(u,2)-x),F(3*v,8)
        A[j+6][j]=(r,s)
        A[j][j+6]=(r,-s)
    for j in range(12):
        A[j][j]=(A[j][j][0]-shift,0)
    pos=0
    for k in range(12):
        d,b=A[k][k]
        check(b==0 and d!=0)
        pos+=d>0
        for i in range(k+1,12):
            for j in range(k+1,12):
                r,s=mul(A[i][k],A[k][j])
                u,v=A[i][j]
                A[i][j]=(u-r/d,v-s/d)
    return pos-6
def row(E,x,g,h,m):
    check(cert(x,E,g,h)==m==cert(x,E,g,-h))
    print("energy",E,"x",x,"shift",g,"gap >",h,"marker",m)
for j in range(-2,5):row(F(-6,5),F(j,8),0,F(1,10),0)
for j,m in [(-2,0),(0,-1),(1,-1),(3,0),(4,0)]:
    row(F(-6,5),F(j,8),D,F(1,10 if j==4 else 20),m)
for E in (F(-8,5),F(-1)):
    for g in (0,D):row(E,F(0),g,F(1,1000),0)
r=F(2,D)
check((1+4*r+D*r**3)/(D-4*r)<r)
check((4+3*D*r*r)/(D-4*r)+4*(1+4*r+D*r**3)/(D-4*r)**2<F(1,1000))
check(F(1,20)>F(1,50)+D*r*r and F(1,10)-F(3,64)>F(1,50))
print("contraction and perturbation budgets passed")
from fractions import Fraction as Rational
check(Rational(7,20000)+Rational(1,50)+Rational(1,2500)<Rational(1,20))
print("vacancy correction plus both perturbations is smaller than the tabulated gap")
