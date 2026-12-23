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

from math import sin,pi,log1p
def verify_budget():
    g=1.e-30
    x=2*sin(5.e-5)**2
    a=1/(4*pi*pi)
    r,p=[-z*log1p(4/z)/(16*pi*pi) for z in (2*g,4*g)]
    delta=(g-p)/2
    u=2.435e27*1.e-54/(.2*2.435e27)**3
    linear_target=1e-4
    linear_epsilon=linear_target**2/a
    squared_epsilon=1e-4/a
    if not (abs((a*linear_epsilon)**.5-linear_target)<1e-17 and
            abs(squared_epsilon/linear_epsilon-10000)<1e-9):
        raise ArithmeticError("linear vs squared mass ratio")
    print("epsilon for linear ratio 1e-4 and squared ratio 1e-4",linear_epsilon,squared_epsilon)
    numbers=[3*delta,-6*r,x*x/a,linear_epsilon,x*x/(12*a),x*x/(6*a),2*x/3,u,u*x**3]
    for v,b0 in zip(numbers,[4.12e-30,5.30e-30,9.87e-16,3.95e-7,8.22e-17,1.64e-16,3.33e-9,2.11e-107,2.64e-132]):
        if abs(v/b0-1)>.01:raise ArithmeticError(v)
    print("matching, sensitivities and gravity budgets",numbers)
    print("shifted linear and quadratic",6*(r-p)+3*delta**2,-6*r+3*delta)
verify_budget()
