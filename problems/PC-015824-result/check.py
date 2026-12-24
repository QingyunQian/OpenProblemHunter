def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as R
for a,b,c in [(3,4,5),(5,12,13),(8,15,17)]:
    x,y=R(a,c),R(b,c)
    check(x*x+y*y==1)
    u,v=1+y,-x
    check((1-x*x)*u-x*y*v==y*u and -x*y*u-y*y*v==y*v)
    check(u*u/(u*u+v*v)==(1+y)/2)
    check((x*u+y*v)**2/(u*u+v*v)==(1-y)/2)
# depolarizing data: identity+Y and X+Z mixtures, axes in xz plane
for j in range(9):
    a=R(j,16)
    p=[a,R(1,2)-a,a,R(1,2)-a]
    check(sum(p)==1 and p[0]+p[1]==p[0]+p[3]==R(1,2))
print("3 exact exposed cases and 9 comparison channels passed")
