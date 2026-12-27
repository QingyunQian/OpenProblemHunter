"""Independent Melnikov integral and Gaussian quasimode checks."""
from fractions import Fraction
from math import pi, sinh, sqrt
import numpy as np

J = {2: Fraction(1)}
for j in (2,4,6,8):
    J[j+2] = 2*Fraction(j*j+1,j*(j+1))*J[j]
ratio = J[10]-3*J[8]+3*J[6]-J[4]
assert ratio == Fraction(3949,4536)

def f(x):
    return x**4*(x*x-1)**3

t = np.linspace(-12,12,8193)
a = f(sqrt(2)/np.cosh(t))*np.cos(t)
integral = (a[0]+a[-1]+4*a[1:-1:2].sum()+2*a[2:-1:2].sum())*(t[1]-t[0])/3
target = float(ratio)*2*pi/sinh(pi/2)
assert abs(integral-target) < 1e-11
print(f"Melnikov integral {integral:.12f}, exact ratio {ratio}")

def transverse(b,K):
    k = np.arange(2,K+1,dtype=float)
    rho = 2.**(-k)
    nu = np.sqrt(k*k+rho*(1+b)**2)
    D = .5*np.sum(rho*(1+b)**2/(nu+k))
    mean = np.sum(rho/(2*nu))
    variance = np.sum(rho**2/(2*nu**2))
    return D,mean,variance

for b in (0,1):
    D = transverse(b,128)[0]
    for K in (3,7,12,21):
        difference = D-transverse(b,K)[0]
        assert -1.e-15 < difference <= (1+b)**2/4*2.**(-K)/(K+1)+1.e-15
    print(f"D_{b}={D:.12f}")

# Evaluate the entire elliptic trial residual for j=0, n=N.
# Hermite quadrature integrates the polynomial squared residual.
# y has <Q_1>=0, <Q_1^2>=n+1/2. The high sum is independent.
def residual(N, K, eps=.02):
    _,mean,var = transverse(1,K)
    nodes,weights = np.polynomial.hermite.hermgauss(48)
    X = nodes/2**.25
    s = X/sqrt(N)
    g = f(1+s)
    deterministic = X**3/sqrt(N)+X**4/(4*N)+N*eps**2*g**2/2
    slope = ((2+s)**2-4)/2
    second = (deterministic+slope*mean)**2+slope**2*var+eps**2*N*(N+.5)*g**2
    return sqrt(np.dot(weights,second)/sqrt(pi))

for N in (1024,4096,16384):
    row = [sqrt(N)*residual(N,K) for K in (4,16,64)]
    assert 0 < min(row) and max(row)<2 and abs(row[1]-row[2]) < 1.e-6
    print("N =",N,"sqrt(N) residuals",*(f"{r:.8f}" for r in row))

# Analytic dilation generator in the variable s=log u.
# Verify the residual norm by direct differencing on a smooth bump.
for T in (2.,4.):
    s = np.linspace(-1.1*T,1.1*T,20001)
    x = s/T
    ok = np.abs(x)<1
    c = np.zeros_like(x)
    d = np.zeros_like(x)
    c[ok] = np.exp(-1/(1-x[ok]**2))
    d[ok] = -2*x[ok]*c[ok]/(1-x[ok]**2)**2
    mu = .47
    a = np.exp(1j*mu*s)*c
    residual_vec = -1j*np.gradient(a,s)-mu*a
    observed = T*np.linalg.norm(residual_vec)/np.linalg.norm(a)
    expected = np.linalg.norm(d)/np.linalg.norm(c)
    assert abs(observed-expected) < 1.e-5
    print(f"T={T} scaled dilation residual={observed:.8f}")
