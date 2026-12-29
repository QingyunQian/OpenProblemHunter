"""Two slow disk modes, delayed stress, and a finite-amplitude fold test."""
import math
import sympy as s

a, b, c, d, chi, q, p, lag = s.symbols('a b c d chi q p lag')
A, B = c-a, b*c-a*d
F = A+q*(b+chi*a)
D = lag*p**3+(1+lag*c)*p**2+F*p+q*B
M = s.Matrix([[p+c, d-chi*p, -1], [0, p, q], [-a, -b, 1+lag*p]])
assert s.expand(M.det()-D) == 0
response = (s.Matrix([[c, d, 0]])*M.adjugate())[2]
assert s.expand(response-p*(c-q*(c*chi+d))) == 0
print("Exact lag polynomial and radiative transfer numerator agree.")

m, n, mu, u, v, ell, f = s.symbols("m n mu u v ell f")
h = 4*(1-m)/(1+n*m)
j = (mu*m-1)/(1+n*m)
a0, b0 = 2*h, 1+2*j
B0 = 4*b0+a0
assert s.cancel(B0-(4+(4*n+8*mu-8)*m)/(1+n*m)) == 0
assert s.cancel((4-a0)-4*((n+2)*m-1)/(1+n*m)) == 0
assert s.expand(B.subs({a:8, b:-1, c:4-v+4*u, d:-1-2*u})-(4+v+12*u)) == 0
adv = {a:a0, b:b0, c:4*(1-f)+2*a0*f, d:-(1-f)+f*(1+4*j)}
assert s.cancel(B.subs(adv)-(1-f)*B0-a0*f) == 0
assert s.cancel(A.subs(adv)-(1-f)*(4-a0)-a0*f) == 0
print("Exact hydrostatic, opacity and advective tests agree.")

for zeta in [s.Rational(89,100),s.Rational(29,10)]:
    c0 = 4*(1+zeta)
    print("depth exponent, c, A(m=0), ell threshold(m=0):",
          zeta, c0, c0-8, c0/8)
for mass in [0,2]:
    poly = (b0*s.Rational(78,5)+a0).subs({n:2, mu:mass})
    root, = s.solve(poly, m)
    print("Flux case at c=15.6, ell=1: mu, magnetic threshold", mass,root)
    assert root == [s.Rational(19,58),s.Rational(19,214)][mass//2]

k = {a:8, b:-1, c:s.Rational(801,100), d:-3, q:s.Rational(1,10),
     chi:s.Rational(2,7)}
for r in [0,1]:
    poly = D.subs(k).subs(lag,r)
    rh = ((1+lag*c)*F-lag*q*B).subs(k).subs(lag,r)
    roots = s.nroots(poly)
    print("lag, RH margin, poles:",r,rh,roots)
    assert all(s.re(w)<0 for w in roots) if r==0 else sum(1 for w in roots if s.re(w)>0)==2

z = s.symbols("z")
# Multiplication by z^4 clears the positive denominator of R(z) - 1.
equation = z**6-100*z**4+250*z**3-250
assert s.Poly(equation,z).count_roots(1,s.oo) == 3
print("Exact Sturm count above 1: 3")
print("height, magnetic share, advective share, thermal A, determinant B")
for lo,hi in [(1,1.5),(2,3),(8,10)]:
    assert s.Poly(equation,z).count_roots(lo,hi) == 1
    t = float(s.nsolve(equation,z,(lo,hi),solver="bisect",verify=False))
    assert abs(2.5*(1-t**-3)/t+.01*t**2-1)<1e-12
    mm, ff = t**-3, t*t*.01
    prm = {n:2, mu:0, f:ff, m:mm}
    aa,bb = [float(expr.subs(adv).subs(prm)) for expr in [A,B]]
    print("%.8f %.8f %.8f % .8f %.8f"%(t,mm,ff,aa,bb))
    assert bb>0 and ((aa<0)==(lo==2))

# Independent finite perturbations: solve vertical balance at perturbed T and
# surface density rather than using the analytic height derivatives.
for mm in (0.15,0.44,0.83):
    for mass in (0,2):
        def fluxes(x,y):
            temp, col = math.exp(x),math.exp(y)
            low,high=0.1,10.0
            for _ in range(75):
                ht = (low+high)/2
                if col*ht-(1-mm)*temp**4-mm*col**mass/ht**2 < 0:
                    low = ht
                else:
                    high = ht
            rho=col/ht
            return math.log(col*ht**2), math.log(temp**4/(rho*temp**-3.5*col))
        eps = 1.e-5
        tt,ss = [[(i-jj)/(2*eps) for i,jj in zip(fluxes(x,y),fluxes(-x,-y))]
                 for x,y in [(eps,0),(0,eps)]]
        tg = {n:2,mu:mass,m:mm}
        expected = [float(expr.subs(tg)) for expr in [a0,7.5+h,b0,-2+j]]
        assert max(abs(x-y) for x,y in zip(tt+ss,expected))<1.e-8
print("Six independent hydrostatic finite differences agree to 1e-8.")
days=4.92549e-6*1e8*20**1.5/86400/.03
print("alpha timescale (days), radial scale estimate (yr) at H/R=0.005:",
      round(days,2),round(days/.005**2/365.25,1))
