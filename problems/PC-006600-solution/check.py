"""Check the Reeb normalization and three-dimensional volume examples."""
from math import gcd
import sympy as s

x,y,u,v,p,q = s.symbols("x y u v p q", real=True)
z = s.Matrix([x,y,u,v])
Jz = s.Matrix([-y,x,-v,u])
R = s.Matrix([-p*y,p*x,-q*v,q*u])
w = p*(x*x+y*y)+q*(u*u+v*v)
alpha = Jz/w
da = alpha.jacobian(z).T - alpha.jacobian(z)
assert s.cancel(alpha.dot(R)) == 1
assert all(s.cancel(a)==0 for a in da*R)
print("Weighted sphere form: both Reeb identities hold even before restriction.")

r,a,b = s.symbols("r a b")
coords = s.Matrix([r,a,b])
u = (1-r)/(p*(1-r)+q*r)
v = r/(p*(1-r)+q*r)
af = s.Matrix([0,u,v])
R = s.Matrix([0,p,q])
F = af.jacobian(coords).T-af.jacobian(coords)
volume_density = s.factor(af[1]*F[2,0]+af[2]*F[0,1])
assert s.cancel(volume_density+1/(p*(1-r)+q*r)**2)==0
print("Absolute density for phases of period 2*pi:",-volume_density)

n=0
for i in range(1,13):
    for j in range(1,13):
        if gcd(i,j)!=1:
            continue
        vp=s.integrate(-volume_density.subs({p:i,q:j}),(r,0,1))
        assert s.cancel(1/vp-i*j)==0
        for k in [1,2,5]:
            assert s.cancel(k*k/vp-k*k*i*j)==0
            n+=1
print("Integral degree ratios for coprime weights and common periods:",n)

m=s.symbols("m",positive=True)
H=s.symbols("H",nonnegative=True)
assert s.limit((m+H)*s.exp(-m),m,s.oo)==0
print("Collapse estimate verified for arbitrary fixed H.")
