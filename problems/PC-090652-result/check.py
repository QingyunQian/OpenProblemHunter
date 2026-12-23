def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as R
# Recurrence test including a truncated initial window and arbitrary nonnegative slack
for M in range(2,12):
    z=R(M-1,M)
    c=1/sum(z**b/b for b in range(1,M+1))
    K=2*M
    Z=[R(1)]
    floor=min(R(1),c*z**M/M)
    for r in range(1,45):
        Z.append(sum((c if b<=M else c/2)*Z[r-b]/b for b in range(1,min(K,r)+1))+R(r%5,31))
        check(sum(Z[r-b]/Z[r]/b for b in range(1,min(K,r)+1))<=2/c)
        for l in range(1,r+1):
            check(Z[r-l]/Z[r]*floor<=z**l)
print("Exact recurrence checks, ten renewal scales and all backward ratios passed")
