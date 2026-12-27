"""PC-13985. Rational continuum inequalities and independent complex transfers."""
from fractions import Fraction as F
import cmath
import math

delta = F(1,10**6)
hmin = F(979795,10**6)
assert hmin**2 < F(96,100)
kdmax = 500*F(22,7)
phase_bound = kdmax*39*delta*3*(1-hmin)/(1-delta)**2
assert phase_bound < F(372,100000)
err = F(2,10**10)
pert = err*delta/(1-delta)**2 + err/(24*(1-delta)*(1-err))
assert pert < F(9,10**12)
beta = kdmax*39*F(9,10**12)
assert beta/(1-beta) < F(6,10**7)
assert 1/(1+F(6,10**7))**2 > F(99999,100000)
print(f"reference phase error <= {float(phase_bound):.10f}")
print(f"transfer perturbation <= {float(beta/(1-beta)):.10g}")

# Frequency units are omega_+. Evaluate the coupled oscillator resolvent
# using its two poles m^2 and m^2 + Omega^2 + Q, independently of (2).
def transfer(R, nanometers, s):
    h = math.sqrt(1-s*s)
    om = 400/nanometers
    kd = 2*math.pi*100000/nanometers
    w = om**2 - (1.e-5*4/7)**2+1j*1.e-10*(4/7)*om
    Q = (s*om)**2
    O2 = 1000.**2
    total = O2+Q
    # Propagate an incoming basis vector representing the second column.
    x, y = 1., -1.
    for g in (.8*(R-1),1.2*(R-1)):
        A = 1+g*O2/(total-w)
        B = 1+g*O2*((O2/total)/(total-w)-(Q/total)/w)
        C = (B-s*s)/(h*h)
        nu = cmath.sqrt(A*C)
        ph = kd*h*nu/2
        c = cmath.cos(ph)
        d = 1j*cmath.sin(ph)/nu
        x,y = c*x+d*A*y,c*y+d*C*x
    return 2/(x-y)

min_power = 1.
max_error = 0.
for R in [10.,17.5,25.,32.5,40.]:
    for nm in range(400,701,3):
        t0 = transfer(R,nm,0)
        for j in range(81):
            s = j/400
            t = transfer(R,nm,s)
            desired = 2*math.pi*100000*R/nm*(math.sqrt(1-s*s)-1)
            max_error = max(max_error,abs(cmath.phase(t/t0*cmath.exp(-1j*desired))))
            min_power = min(min_power,abs(t)**2)
assert max_error < .004 and min_power > .99999
print(f"sampled max phase error {max_error:.10f} rad")
print(f"sampled min power transmission {min_power:.12f}")
