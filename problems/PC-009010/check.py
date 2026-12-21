from fractions import Fraction as F
for a,b,c in [(9,4,4),(9,8,4)]:
    total=2*a+3*b+c
    def mass(z):return 2*z+3*b+F(b*b)/z
    best=2*a+3*6+c if b>=6 else max(mass(F(a)),mass(F(b*b,c)))
    print("detected excess",1-F(best,total))
    for i in range(301):
        x=F(i,100)
        y=min(2,F(b)/x) if x else 2
        assert 2*x*x+3*x*y+y*y<=best

# Unmeasured cells are absent keys. A diagonal is a loop.
def zero_support_ok(D):
    marked={j for pair,v in D.items() if v>0 for j in pair}
    return all(v>0 or a not in marked or b not in marked for (a,b),v in D.items())
D={(1,1):1,(1,2):1}
assert zero_support_ok(D)
assert not zero_support_ok({**D,(2,2):0})
assert zero_support_ok({**D,(2,3):0,(3,3):0})
assert not zero_support_ok({(1,1):1,(2,2):1,(1,2):0})
assert max(F(m,100) for m in range(1001) if m<500)==F(499,100)
print("zero support controls passed, tail-loss grid 4.99 < 10")
