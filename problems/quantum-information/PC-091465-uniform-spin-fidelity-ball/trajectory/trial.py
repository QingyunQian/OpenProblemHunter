import sympy as s
l,D=s.symbols('l D')
def up(l):return (l+1)/(2*l+1)*(1-l*(l+2)/D)
def down(l):return l/(2*l+1)*(1-(l*l-1)/D)
y=l*(l+1)/D
p2=s.factor((down(l)*up(l-1)+up(l)*down(l+1)+y*y-s.Rational(1,3)-2*y/D)/(s.Rational(2,3)*(1-3/D)))
print(p2)
