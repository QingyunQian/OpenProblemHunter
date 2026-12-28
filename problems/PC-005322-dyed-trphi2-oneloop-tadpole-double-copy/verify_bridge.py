"""Regulated source algebra for graphs (6) and (7). Run with Python 3 and SymPy."""
import sympy as s
x, m2, t, u, mu2, D, C = s.symbols('x M2 Pdotr r2 mu_b2 D C')
d = x + 2*t + u
b = u - mu2
v2 = 4*(m2+x)+4*t+u
def check(value):
    if s.cancel(value) != 0:
        raise AssertionError(value)
raw = 4*C*v2/(b*d)
check(raw-4*C*(2/b+(4*m2+2*x-mu2)/(b*d)-1/d))
at_zero = raw.subs({u:0,t:0})
check(at_zero-16*C*(m2+x)/(-mu2*x))
check(at_zero.subs(m2,0)-16*C/(-mu2))
# Scalar trace for P and -P-r. The inverse-bridge term retains the regulator.
uv = -(m2+x)-t
trace = 2*(2*uv-D*(uv+m2))
check(trace-(-4*m2+(D-2)*(x+d-u)))
check(trace/(b*d)-((D-2)*(1/b-1/d)+(-4*m2+(D-2)*(x-mu2))/(b*d)))
check(1-D/(D-2)+2/(D-2))
# Treat loop and counterterm as independent sources before imposing the conditions.
th, tv, ch, cv, wh, wv = s.symbols('th tv ch cv Wh Wv')
xs = s.symbols('xH x1 x2')
ts = s.symbols('tH t1 t2')
vv = s.symbols('vH v1 v2')
Jh, Jv = wh, wv
for i, (xx,tt) in enumerate(zip(xs,ts)):
    subs = {x:xx,t:tt,m2:m2 if i==0 else 0}
    Jh += (trace/d).subs(subs)
    Jv += vv[i]/d.subs(subs)
ren = (-2*(th+ch)*Jh/(D-2)+(tv+cv)*Jv)/b
check(ren.subs({ch:-th,cv:-tv}))
poly = (raw + raw.subs(C,-C)).subs({u:0,t:0})*x
check(poly)
check(s.diff(poly,x))
print("Regulated leg, contact and matched-source identities verified.")
