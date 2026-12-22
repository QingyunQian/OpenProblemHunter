"""Dimensionless hard-sphere Euclidean cutoff. All masses entered in eV."""
from math import log1p, pi, sin
f = 0.2 * 2.435e27
m = 1e-27
g = 1e-30
kappa = m*m / f
M2 = 2*g*f*f
cut = 2*f
def subvar(mass2):
    return -mass2*log1p(cut**2/mass2)/(16*pi*pi*f*f)
R = subvar(M2)
P = subvar(2*M2)
# angular dependence of the single breaking-vertex contraction
L, Q, C = 6*(R-P), -6*R, 3*R
print("f m kappa M_r m^2 f^2",f,m,kappa,M2**.5,m*m*f*f)
print("linear quadratic cubic shifts",L,Q,C)
assert L>0 and Q>0
for theta in (1.e-4,1.e-3,0.01,0.1,1.,2.8):
    x=2*sin(theta/2)**2
    ratio=abs(L)/x**2+abs(Q)/x+abs(C)
    print("theta, x, contraction/tree",theta,x,ratio)
    assert ratio<1.e-11
print("crossover estimate from contraction",(4*L)**.25)
print("conservative relative error for coefficients <= 1e4 g",1.e4*g*sum((2*sin(.5e-4)**2)**(-i) for i in range(3)))
