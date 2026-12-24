def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
for m in range(4,60):
    h=F(1,4)
    for e in [F(1,8),h,F(3,8)]:
        for B in [m-1,m,3*m//2,2*m,3*m,4*m]:
            for kind in (0,1):
                def g(j):
                    if kind:return int(j>=2*m)
                    return 0 if j<m else h if j<4*m else 1
                # Above 4m a threshold-equivalent 1 suffices for e<1/2.
                CD=1
                CI=next(j for j in range(4*m+1) if g(j)>=e)
                check((CI-CD>=B)==any(g(j+B-1)<e for j in range(1,4*m+1)))
                check(CI==(2*m if kind else m if e<=h else 4*m))
print("2016 tolerance and integer-gap cases including equality passed")
