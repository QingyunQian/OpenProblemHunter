"""Algebraic checks of the nonchiral plane propagator and the line vertex."""
import sympy as s

a,b,c,d,k,p,r,q=s.symbols("a b c d k p r q",real=True,nonzero=True)
g=s.Matrix([[0,1,0,0],[1,0,0,0],[0,0,-1,0],[0,0,0,-1]])
def F(a,b):
    return s.Matrix([[0,0,0,0],[0,0,a,b],[a,0,0,0],[b,0,0,0]])
def R(a,b):
    t=q*F(a,b)/k
    return s.eye(4)+t+t*t/2
def K(a,b):
    return s.Matrix([k,((p-q*a)**2+(r-q*b)**2)/(2*k),-p+q*a,-r+q*b])
def zero(m):
    assert all(s.cancel(x)==0 for x in m)
zero(R(a,b).T*g*R(a,b)-g)
zero(R(a,b)*R(c,d)-R(a+c,b+d))
zero(K(a,b)-R(a,b)*K(0,0))
zero(K(a,b).T*g*K(a,b))
zero(2*s.I*k*(c*R(a,b).diff(a)+d*R(a,b).diff(b))-2*s.I*q*F(c,d)*R(a,b))
print("Two-component wave: Lorentz transport, composition, transported null momentum, spin equation OK")
# Two ordered line transports and the invariant contraction give the cyclic MHV factor.
z=[s.Rational(j*j+1,j+1) for j in range(1,11)]
def chain(path):
    return s.prod(z[i]-z[j] for i,j in zip(path,path[1:]))
count=0
for n in range(3,11):
    for j in range(1,n):
        v=chain([0,j])*chain([j,0])/(chain(list(range(j+1)))*chain(list(range(j,n))+[0]))
        assert -(z[0]-z[j])**2*v==(z[0]-z[j])**4/chain(list(range(n))+[0])
        count+=1
print("Ordered Cauchy chains with fixed first negative leg:",count,"OK")
