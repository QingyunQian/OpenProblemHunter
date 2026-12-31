import sympy as s
b=s.Rational(3,8)
a=s.Rational(1,6)
c=s.Rational(5,3)*b*(s.Rational(3,2)/b)**s.Rational(2,5)
J=s.Rational(5,2)*s.gamma(s.Rational(5,2))/c**s.Rational(5,2)
Z=s.simplify(s.pi*s.sqrt(s.pi/a)*s.exp(b)*J)
T=s.exp(-2-3*(a+b))/Z
print(c,J,Z,s.simplify(T),T.evalf())
p=(s.sqrt(2/(9*s.sqrt(3)))+s.sqrt(2/(27*s.sqrt(3))))**2
print(p,p.evalf(),(T/(p+s.Rational(1,32))).evalf())
