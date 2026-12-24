def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
# Antisymmetric unitary, exact complex Gaussian-integer tests.
for d in (4,6,8,10):
    for k in range(1,14):
        x=[complex((i+k)%5-2,(i*k)%7-3) for i in range(d)]
        y=[(-1)**i*x[i^1].conjugate() for i in range(d)]
        check(sum(a.conjugate()*b for a,b in zip(x,y))==0)
        check(sum(z*z.conjugate() for z in x)==sum(z*z.conjugate() for z in y))
for d in range(2,14):
    for t in [F(-1,d*d-1),F(0),F(1,4),F(3,4),F(1)]:
        a=(1-t)/d
        b=t+a
        check(b>0 and a+2*t>=0)
        check((a+2*t==0)==(d==2 and t==F(-1,3)))
        check(((a/b)**2==1)==(t==0))
        for x in (F(1,3),F(1,2),F(1,100000)):
            check(b*b*x*(1-x)-t*t*x*(1-x)==a*(a+2*t)*x*(1-x))
print("52 skew orthogonality tests and 180 exact Schmidt determinants passed")
