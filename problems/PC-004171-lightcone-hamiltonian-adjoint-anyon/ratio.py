import sympy as s
t=s.symbols("t")
x=s.pi*t/2
ratio=s.tan(x)/x
assert s.simplify(s.series(ratio,t,0,6).removeO()-1-s.pi**2*t**2/12-s.pi**4*t**4/120)==0
assert s.limit((t*ratio-t)/t**3,t,0)==s.pi**2/12
assert s.simplify(ratio*(x/s.tan(x))-1)==0
print("Relative coefficients 1, pi^2/12, pi^4/120. Absolute mismatch starts at cubic order.")
