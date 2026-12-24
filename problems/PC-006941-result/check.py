def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
for n in range(1,10):
    d=2**n
    for k in range(1,d//2):
        check(3*F(k,d)-1<F(k,d))
        check(F(k,d)+F(d-k,d)==1)
    if n<=4:
        for N in (3,4):
            # Explicitly sum costs on the computational equal-label (Fourier) sector.
            vals=[1-(a%2)-2*(a//2).bit_count() for a in range(d)]
            check(vals.count(1)==vals.count(0)==1)
            check(all(x<=-1 for x in vals[2:]))
            check(max(sum((-1)**((x&a).bit_count()) for x in range(d)) for a in range(1,d))==0)
print("all sub-half ranks through d=512, small Fourier sectors passed")
