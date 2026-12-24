"""PC-9141. Exact algebra checks only. The analytic tail estimate is in proof.md."""
from math import comb
from sympy import I, symbols, cancel, diff, Rational

x, m, q, ell, lam, R = symbols("x m q ell lam R")
rho = (m+q-1)/2
s = rho-I*lam
mu = R**2+(m-1)**2/4
c = ell+q/2
a, b = (c-I*lam+I*R)/2, (c-I*lam-I*R)/2
# After x=tanh(r)^2 and division by 4(1-x), the leading coefficient is x(1-x).
B = (q+(m-3)*x)/2
C = (rho**2+lam**2)/(4*(1-x))-ell*(ell+q-2)/(4*x)-mu/4
D = ell/(2*x)-s/(2*(1-x))
assert cancel(B+2*x*(1-x)*D-(c-(1+a+b)*x)) == 0
assert cancel(C+B*D+x*(1-x)*(diff(D,x)+D**2)+a*b) == 0
assert cancel(c-a-b-I*lam) == 0
j = symbols("j")
candidate = R-I*(c+2*j)
assert cancel(a.subs(lam,candidate)+j) == 0
assert cancel(b.subs(lam,candidate)+j+I*R) == 0
print("Gauss coefficients, indicial difference and single pole factor: exact")

def harmonics(q, k):
    return comb(q+k-1,k) - (comb(q+k-3,k-2) if k>=2 else 0)

for dim in range(1, 13):
    for t in range(81):
        dims = [harmonics(dim,k) for k in range(t,-1,-2)]
        if dim == 1:
            assert sum(dims) == 1 and dims[-1] == 1
        assert sum(dims) == comb(dim+t-1,t)
print("Harmonic multiplicity, including the two parities: q=1..12, t=0..80")

S, h, u, beta = symbols("S h u beta", positive=True)
z = h**2*(rho**2+(S/h+u-I*beta)**2)
assert cancel(z-(S**2+2*h*S*u+h**2*(u**2+rho**2-beta**2)-2*I*beta*h*(S+h*u))) == 0
for root_E in (Rational(1,3),Rational(1),Rational(7,2)):
    A = 1/(2*root_E)
    for width in (Rational(1,2),Rational(3,2),Rational(11)):
        for k in range(-24,25):
            eta = Rational(k,8)*width/root_E
            rhs = min(1,max(0,Rational(1,2)+eta*root_E/(2*width)))
            length = max(0,min(A,eta/(2*width))+A)
            assert length/(2*A) == rhs
print("Energy identity and threshold length for 441 rational cases: exact")
