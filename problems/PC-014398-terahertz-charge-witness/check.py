from fractions import Fraction as Q
from math import factorial as fac
import math
# Bound exp(1/4) and log(200) by rational series.
a=sum(Q(1,4**i*fac(i)) for i in range(6))+2*Q(1,4**6*fac(6))
t=Q(27,5)
if not sum(t**j/fac(j) for j in range(16))>200:
    raise ArithmeticError
s=Q(24,1000)
b=Q(57,1000)
if not (s*s>2*t/20000 and a*(Q(1,50)+s)<b):
    raise ArithmeticError
if not Q(1,200)+b<Q(1,5)<Q(11,24)-b:
    raise ArithmeticError
print("audit radius below",b,"threshold",Q(1,5))
for n in (100,200,400):
    if Q(1,2*n)+b>=Q(1,5):
        raise ArithmeticError
    print("symmetric product, N",n,"second moment",Q(1,n))

# Order-of-magnitude SI consistency check for 1 THz half-cycle benchmark
hbar = 1.054571817e-34
e_q = 1.602176634e-19
eps0 = 8.8541878128e-12
omega = 2.0 * math.pi * 1.0e12
T_half = math.pi / omega
d0 = e_q * 3.0e-10
V_eff = 1.0e-15
eps_r = 4.0
E_vac = math.sqrt(hbar * omega / (2.0 * eps0 * eps_r * V_eff))
g1 = d0 * E_vac / hbar
N_dimer = (0.5 * omega) / g1
h_max_ueV = (hbar * (0.01 / T_half) / e_q) * 1e6
assert abs(T_half - 5e-13) < 1e-16
assert 1e4 < N_dimer < 2e5
assert 10.0 < h_max_ueV < 20.0
print(f"THz benchmark: T={T_half*1e12:.2f}ps, g1={g1:.2e}rad/s, N_dimer={N_dimer:.2e}, hbar*|h|<={h_max_ueV:.2f}ueV")
