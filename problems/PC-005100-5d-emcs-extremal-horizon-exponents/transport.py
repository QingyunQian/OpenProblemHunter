import sympy as s
x=s.Symbol("x")
w=1-x*x
for m in range(3):
    for j in range(9):
        y=s.gegenbauer(j,m+s.Rational(1,2),x)
        b=w**(s.Rational(m,2))*y
        g=m+j
        for mu in {m,-m}:
            D=w*s.diff(b,x)+mu*b
            assert s.simplify(s.diff(D,x)-mu*D/w+g*(g+1)*b)==0
print("Transported divergence vanishes for both signs at orders 0,1,2 and degrees 0 through 8.")
