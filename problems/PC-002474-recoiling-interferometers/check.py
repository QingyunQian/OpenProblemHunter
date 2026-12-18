from fractions import Fraction as F

# 1. Exact four-branch dipole-cancelled hold phase coefficient -> 24 / D^5
def S(a, b, d):
    return sum(F(1, d + i * a + j * b) for i in (-1, 1) for j in (-1, 1))

last = 100
for d in (20, 100, 1000):
    r = (S(1, 1, d) + S(2, 2, d) - 2 * S(1, 2, d)) * d ** 5 / 9
    if not 24 < r < last:
        raise ArithmeticError
    last = r
    print(d, float(r))
if last > F(2401, 100):
    raise ArithmeticError

# 2. Exact rational check: on-shell scalar/trace & longitudinal cancellation for k=(w,0,0,w)
# Conservation T^{0mu} = T^{3mu} => T00 = T03 = T33 = s, T01 = T31 = u, T02 = T32 = v
eta = (-1, 1, 1, 1)
for s, u, v, t11, t22, t12 in [
    (F(5), F(3), F(-2), F(7), F(-4), F(11, 2)),
    (F(-13, 3), F(0), F(9), F(2), F(2), F(0)),
    (F(100), F(-17), F(23), F(-1, 5), F(4, 3), F(-7, 2)),
]:
    T = [[F(0)] * 4 for _ in range(4)]
    T[0][0] = T[0][3] = T[3][0] = T[3][3] = s
    T[0][1] = T[1][0] = T[3][1] = T[1][3] = u
    T[0][2] = T[2][0] = T[3][2] = T[2][3] = v
    T[1][1], T[2][2], T[1][2], T[2][1] = t11, t22, t12, t12
    # Check conservation k_mu T^{mu nu} = 0 with k_mu = (-1, 0, 0, 1)
    for nu in range(4):
        if -T[0][nu] + T[3][nu] != 0:
            raise ArithmeticError
    tr = sum(eta[a] * T[a][a] for a in range(4))
    tt_full = sum(eta[a] * eta[b] * T[a][b] * T[a][b] for a in range(4) for b in range(4)) - F(1, 2) * tr * tr
    tt_only = F(1, 2) * (t11 - t22) ** 2 + 2 * t12 ** 2
    if tt_full != tt_only:
        raise ArithmeticError
print("on-shell scalar/longitudinal cancellation: EXACT (3/3 conserved sources)")
