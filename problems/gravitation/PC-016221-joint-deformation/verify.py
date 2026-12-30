"""Check all independent local coefficient equations in the analytic branch."""
import sympy as s
p,r,P,V,V1,V2=s.symbols("p r P V V1 V2",positive=True)
nu=s.Function("nu")(p)
f=s.Function("f")(p)
G=s.Function("G")
sqrt=s.sqrt
sig=nu-p*s.diff(nu,p)/3
w=(sig-2*p*s.diff(sig,p)/3)/sig**2
W=p*G(r/(sqrt(p)*w))
C=-3*sqrt(p)*W+nu*P**2/(2*p**s.Rational(3,2))+p**s.Rational(3,2)*V
a0=s.diff(C,p)/3
b0=s.diff(C,r)/3
c0=p**s.Rational(3,2)*V1
def ad(x):
    return a0*s.diff(x,r)-b0*s.diff(x,p)+c0*s.diff(x,P)-s.diff(C,P)*(V1*s.diff(x,V)+V2*s.diff(x,V1))
b=w*b0
d=sig*P/p**s.Rational(3,2)
a=(C-r*b-P*d)/(2*p)
c=c0/sig
e=-f/(2*sqrt(p))
N=sig**2/p**s.Rational(3,2)
F=-P*N/(2*p)
E=c0/(2*p)
K=nu*c0/sig**2*V2/V1
g=-2*w*s.diff(b0,r)
h=-g/2
om=-e*g/2
L=om*sqrt(p)/sig
u=(e/p+s.diff(e,p))/w
j=(b0+r*g)/p
k=-r*g/(4*p)
A=(r*j-a0)/p
B=(a0-r*(j+k)-P*F)/(2*p)
def zero(name,expr):
    # Replace the jet at the common argument before rational expansion.
    # This prevents cancel() expanding equivalent Subs arguments differently.
    jet={G(r/(sqrt(p)*w)):s.Symbol("g0")}
    for subs in expr.atoms(s.Subs):
        assert subs.point==(r/(sqrt(p)*w),)
        jet[subs]=s.Symbol("g"+str(subs.expr.derivative_count))
    expr=expr.xreplace(jet)
    assert s.cancel(expr)==0,name
    print(name,"OK")
zero("smearing",2*p*a+r*b+P*d-C)
zero("D stress",2*p*A-2*r*j+2*a0)
zero("D stress trace",2*p*B+r*(j+k)+P*F-a0)
zero("D momentum",2*p*j-2*r*g-2*b0)
zero("D momentum trace",2*p*k+r*(g+h))
zero("D scalar",2*p*E-c0)
zero("D density",2*p*F+P*N)
zero("gradient h",b*u-e*j+ad(e)-2*om*r/p)
zero("gradient trace",-2*e*k+om*r/p)
zero("gradient momentum",e*g+2*om)
zero("gradient momentum trace",e*(g+2*h))
zero("gradient scalar",L*d-om*P/p)
zero("H momentum",b*(j+3*k)-a*(g+3*h)+ad(b))
zero("H scalar",3*b*E+d*K+ad(c))
zero("H density",3*b*F-c*N+ad(d))
# H stress follows from contraction with J l on the dense b != 0 locus.
# Check it independently using the same symbolic functions.
zero("H stress",b*(A+3*B)-a*(j+3*k)+d*E-c*F+ad(a))
# TT principal symbol and sign at the tuned bounce.
zero("tensor product",-p*g*u*w*f-om*(f+2*p*s.diff(f,p)))
al,bb=s.symbols('al bb', positive=True)
Y=s.symbols('Y')
fy=1+(6*al-2)*Y-8*al*Y**2
pyprime=-(3+bb)*(1+al)/(1+2*al)
num=s.expand(s.cancel((1+2*al)*(fy.subs(Y,1)+2*s.diff(fy,Y).subs(Y,1)*pyprime)))
assert all(c>0 for c in s.Poly(num,al,bb).coeffs())
zero('tensor numerator',num.subs(bb,0)-(11+68*al+56*al**2))
print("bounce numerator",num)
