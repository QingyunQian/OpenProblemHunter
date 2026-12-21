"""Optional exact algebra checks, independent of the interval implementation."""
import sympy as s
if not __debug__:
    raise SystemExit('Enable assertions')
q,l,h,k,r,b,a,y,z,w = s.symbols('q l h k r b a y z w')
count = 0
def zero(expr):
    global count
    assert s.cancel(expr) == 0
    count += 1

g = a+r*b-s.Rational(1,2)
zero(s.Rational(1,4)-a**2+b**2-2*r*a*b-((1+r*r)*b*b-g-g*g))
# Rationalize sqrt(d+dot_z^2) + dot_z by the symbol w.
d = 1+r*r
magnitude = q/(1-q*q)
zdot = (w-d/w)/2
root = (w+d/w)/2
speed = magnitude*w/d
zero(root**2-d-zdot**2)
zero(2*magnitude*zdot*speed - d*speed**2 + magnitude**2)
zero(1/speed-(root-zdot)/magnitude)
zero(q*q/(1-q*q)/speed-q*(root-zdot))
zero(r*(2*speed+1/speed) - r*(2*magnitude/d+1/magnitude)*root
     - r*(2*magnitude/d-1/magnitude)*zdot)

d = 1/(1-k*k)
H = lambda x:(1+x*x)/(1-x*x)
F = lambda x:2*k*x/(1-x*x)+k*d*(1/x-x)-H(x)
p = (1-k)/((1-l)*(1-h))
m = (1+k)/((1+l)*(1+h))
c = k*d/(l*h)
C = k*d+p-m+c
B = lambda x:k*d/x+2*k*x/(1-x*x)+(p-m+c)*x
G = lambda x:p/(1-x)+m/(1+x)-c/x
U = (q-l)*(h-q)*G(q)
zero(F(k))
zero(F(q)-1-k*d*(1/q-q)+(1-k)/(1-q)+(1+k)/(1+q))
zero(B(q)-H(q)-F(q)-C*q)
zero(F(q)+C*(q-k)-U+(k-l)*(h-k)*G(k))
zero(B(q)-U-B(l)-H(q)+H(l))
zero(H(q)-H(l)-2*(q-l)*(q+l)/((1-q*q)*(1-l*l)))
zero(s.diff(q*G(q),q)-p/(1-q)**2-m/(1+q)**2)
zero(G(k).subs(l,k)-G(q).subs({q:h,l:k,h:k}, simultaneous=True))
zero(G(k).subs(l,k)*k*h*(1-h*h)/d-(2*k*h*(1+k*h)+h*h-1))
G0 = G(k).subs({l:k,h:k})
B0 = B(k).subs({l:k,h:k})
zero(G0-d**2*(2*k*k+3-1/k**2))
zero(2*G0*B0/(d*(1-k*k)**2)-4*G0**2-4*G0*d*d*(1/k**2-2))
# Independently differentiate the three panel antiderivatives.
for i,f in enumerate([y-s.sin(2*y)/2,2*s.sin(y)**3/3,y/4-s.sin(4*y)/16]):
    assert s.trigsimp(s.expand_trig(s.diff(f,y)-2*s.cos(y)**i*s.sin(y)**2)) == 0
    count += 1
print(count,'identities verified with SymPy',s.__version__)
