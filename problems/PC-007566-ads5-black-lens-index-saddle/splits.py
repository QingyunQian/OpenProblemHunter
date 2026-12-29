import sympy as s
x=s.symbols('x')
B=lambda t:t**3-3*t**2/2+t/2
a,b=6*B(s.Rational(2,3)),6*B(s.Rational(1,6))
assert a==-s.Rational(2,9) and b==s.Rational(5,18)
for sign in [-1,1]:
    p=(1+sign*s.sqrt(s.Rational(19,27)))/2
    assert s.simplify((p**2+(1-p)**2)*a+2*p*(1-p)*b-2*a/3)==0
    assert (2*p-1)*(a-b)!=0
for c in [s.Rational(2,3),s.Rational(1,6)]:
    V=3*(B(c+x)+B(c-x))
    assert s.diff(V,x).subs(x,0)==0
    print(c,s.diff(V,x,2).expand())
print("Both unequal stationary splittings attain two thirds.")
