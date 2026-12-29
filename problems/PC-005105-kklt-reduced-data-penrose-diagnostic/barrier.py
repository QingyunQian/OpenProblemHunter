import sympy as sy
x=sy.Symbol('s')
P=1+3*x**2-2*x**3
U=2-x
V=2*P.diff(x)**2-3*P**2
Z=sy.Rational(1,10)
F=V+Z*U
u=sy.Rational(1,500)
assert V.diff(x,2).subs(x,0)==108
assert F.diff(x).subs(x,0)<0<F.diff(x).subs(x,u)
assert F.diff(x).as_poly(x).count_roots(0,u)==1
assert F.diff(x,2).as_poly(x).count_roots(0,u)==0
assert F.as_poly(x).count_roots(0,u)==0 and F.subs(x,0)<0
assert (P**2-Z*U/3).as_poly(x).count_roots(0,1)==0
print('shift in (0,1/500), unique local minimum there')
for s in (sy.Rational(1,2),sy.Rational(99,100),sy.Rational(999,1000)):
    B=sy.sqrt(P**2-Z*U/3)
    print(s,'barrier excess slope',float((B.diff(x)-P.diff(x)).subs(x,s)))
    assert (B.diff(x)-P.diff(x)).subs(x,s)>0
assert P.diff(x).subs(x,1)==0
print('right threshold squared',-F.subs(x,1)/3)
