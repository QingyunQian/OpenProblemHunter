"""Hydrogen contact-normalized 2S minus 1S. All energies are in scaled Coulomb units."""
import sympy as s
import mpmath as mp
R=s.Rational
log=s.log
x,r,L,h=s.symbols("x r L h",positive=True)
mu=1/(1+x)
def delta(f):return s.simplify(f(s.Integer(2))-f(s.Integer(1)))
dE=delta(lambda n:-1/(2*n*n))
# derivative at zero coupling of the exact regular radial solution for +lambda/r^2
def deriv(n):
    ell=s.Symbol("ell")
    w=n+ell
    # omit node factorials independent of ell
    a=(2*r/w)**ell/w**2*s.sqrt(s.gamma(n+2*ell+1))/s.gamma(2+2*ell)
    return s.simplify(2*(a.diff(ell)/a).subs(ell,0))
D=delta(deriv)
# subtract nS pole from Whittaker finite part, with nu=n+h
def contact(n):
    nu=n+h
    E=lambda u:-1/(2*u**2)
    psi=1/h+s.harmonic(n-1)-s.EulerGamma
    return s.limit(log(2*r/nu)+psi+2*s.EulerGamma-1+1/(2*nu)-1/(n**3*(E(nu)-E(n))),h,0)
C=delta(contact)
# Frullani integral and the two ordinary exponential moments
r4=4*(-2*log(2)+R(3,2)-R(1,4))
A=-R(3,2)*dE
B=-delta(lambda n:1/n**2)
V=4*(2*A+D)-4*B
T=-2*(A+D)+B+2*C
K=mu**5/6*(r4-8*dE)+R(8,3)*mu**3*(-mu**3*V/8+mu**2*C/2+x*mu**2*T)
S=R(7,12)*r4+dE/3
# independent reference formulas, HMP arXiv:2602.15616v1, Eqs 68,70,71
def F(n):return L-log(n)+s.harmonic(n-1)
def kin(n):
    return R(4,3)*mu**3*(R(11,6)-11/(6*n**2)+3/(2*n))+4*x*(R(8,9)-1/(3*n)+7/(18*n**2)-R(2,3)*F(n))
def spin(n):
    return R(2,3)*(-R(67,12)+7/(2*n)+11/(12*n**2)+7*F(n))
for a,b in [(K,delta(kin)),(S,delta(spin))]:
    assert s.simplify((a-b).subs(x,0))==0
    assert s.simplify((a-b).diff(x).subs(x,0))==0
print("D21 R4,C,D,V,T",*[s.expand_log(v,force=True) for v in (r4,C,D,V,T)])
print("kin static,linear",s.simplify(K.subs(x,0)),s.expand_log(s.simplify(K.diff(x).subs(x,0)),force=True))
print("so-fo before (g-1)/gM",s.expand_log(s.simplify(S),force=True))
mp.mp.dps=60
def f(t):
    if t<mp.mpf('1e-29'):return -1
    return 4*((1-t/2)**2*mp.exp(-t)-mp.exp(-2*t))/t**2
a=mp.quad(f,[0,1,2,mp.inf])
assert abs(a-mp.mpf(str(r4.evalf(55))))<mp.mpf('1e-24')
# Independent numerical residue-subtracted Coulomb kernel at finite radius
def green(n,t):
    def g(h):
        nu=n+h
        z=2*t/nu
        w=mp.exp(-z/2)*z*mp.hyperu(1-nu,2,z)
        fn=mp.exp(-t/n)*(1 if n==1 else 1-t/2)
        return -mp.gamma(1-nu)*w/(2*t)-fn/(n**3*(1/(2*mp.mpf(n)**2)-1/(2*nu**2)))
    d=mp.mpf('1e-17')
    return (g(d)+g(-d))/2
for t in [mp.mpf('1.e-5'),mp.mpf('1.e-10'),mp.mpf('1.e-16')]:
    val=green(2,t)-green(1,t)
    print("finite r",mp.nstr(t,3),"contact difference",mp.nstr(val,19))
assert abs(val-(mp.mpf('1.5')-mp.log(2)))<mp.mpf('1e-14')
print("exact HMP comparison and numerical radial checks passed")
