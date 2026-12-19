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
