from fractions import Fraction as Q

G, l, h = map(Q, ("6.68e-11", "1.62e-35", "1.05e-34"))
r, m, t = Q("1e-6"), Q("1e-9"), 10 ** 4
phi = G * m * m * t / (h * r)
b1 = phi * l * l / (r * r)  # omega * xi^2 = 1 baseline
# Conservative rational upper bound on Bonanno-Reuter omega * xi^2 = 118 / (15 * pi)
pi_lo = Q("3.14159")
wxi2_hi = Q(118, 15) / pi_lo
b_br = wxi2_hi * b1
alt_br = 2 * b_br
rec_br = b_br * 10 ** 12 / 2
pn = phi * G * m / (299792458 ** 2 * r)

if not b1 < Q("1.68e-42"):
    raise ArithmeticError
if not b_br < Q("4.2e-42") or not alt_br < Q("8.4e-42") or not rec_br < Q("2.1e-30"):
    raise ArithmeticError
# Sign-agnostic check for Bjerrum-Bohr, Donoghue & Holstein (hep-th/0211072, Eq. (44)):
# opposite-sign coefficient omega*xi^2 = -41 / (10 * pi) with factor 1 / (1 - |omega*xi^2| * l_P^2 / r_min^2)
bdh_abs_hi = Q(41, 10) / pi_lo
eps_bdh = bdh_abs_hi * l * l / (r * r)
assert eps_bdh < Q("1e-50")
kappa_bdh = Q(1) / (Q(1) - eps_bdh)
b_bdh = kappa_bdh * bdh_abs_hi * b1
rec_bdh_agnostic = b_bdh * 10 ** 12
assert b_bdh < Q("2.2e-42") and rec_bdh_agnostic < Q("2.2e-30")
if not Q("1e-16") < pn < Q("1e-14"):
    raise ArithmeticError

print(f"omega*xi^2 upper bound: {float(wxi2_hi):.6f}")
print(f"unit (omega*xi^2=1): b={float(b1):.6e} rec={float(b1*10**12/2):.6e}")
print(f"Bonanno-Reuter (+118/15pi): b={float(b_br):.6e} 2b={float(alt_br):.6e} rec={float(rec_br):.6e} pn={float(pn):.6e}")
print(f"BDH one-loop (-41/10pi, sign-agnostic): b={float(b_bdh):.6e} rec_agnostic={float(rec_bdh_agnostic):.6e} kappa-1={float(kappa_bdh-1):.2e}")
