from math import exp, log, sqrt
from fractions import Fraction as Q

n = 1024
eta = 1 / 50
x = 0.26 * eta * n
errors = [
    exp(-2 * 512 * 0.11 ** 2),
    exp(-2 * 128 * 0.48 ** 2),
    n * exp(-(x - log(3) - eta) ** 2 / (2 * n * eta ** 2)),
    exp(-2048 * (0.02 * log(2) - 0.01)),
    exp(-4096 * 0.09 ** 2),
]
print("union bound %.9f" % sum(errors))
if sum(errors) >= 0.001:
    raise ArithmeticError

# Stage 3 negative gain-offset tolerance to keep logistic(log 3 + du) > 0.67
du_min = log(0.67 / (1.0 - 0.67)) - log(3.0)
print("stage3 gain-offset tolerance du_min %.6f" % du_min)

# Exact baseline kernel and scaling identities
for w in range(1, 65):
    widths = [w - 1 + a + b for a in (0, 1) for b in (0, 1)]
    if sum(widths) != 4 * w or widths.count(w) != 2:
        raise ArithmeticError
for p in [Q(1, 4), Q(1, 2), Q(3, 4)]:
    if p * p / ((1 - p) ** 2) != (p / (1 - p)) ** 2:
        raise ArithmeticError
print("all 64 baseline width kernels checked")

# Exact free-running feedback stationary law at u=0, eta=1/50 (detailed balance)
Kmax = 60
ks = list(range(-Kmax, Kmax + 1))
def logistic(val):
    return 1.0 / (1.0 + exp(-val))

# Compute unnormalized log weights relative to k=0
logw = {0: 0.0}
for k in range(0, Kmax):
    pk = logistic(-k * eta)
    qkp1 = 1.0 - logistic(-(k + 1) * eta)
    logw[k + 1] = logw[k] + 2.0 * (log(pk) - log(qkp1))
for k in range(0, -Kmax, -1):
    pkm1 = logistic(-(k - 1) * eta)
    qk = 1.0 - logistic(-k * eta)
    logw[k - 1] = logw[k] - 2.0 * (log(pkm1) - log(qk))

m_log = max(logw.values())
ws = [exp(logw[k] - m_log) for k in ks]
Z = sum(ws)
pi = [w / Z for w in ws]
zs = [k * eta for k in ks]
ps = [logistic(-z) for z in zs]
mean_z = sum(a * b for a, b in zip(pi, zs))
sd_z = sqrt(sum(a * (b - mean_z) ** 2 for a, b in zip(pi, zs)))
mean_p = sum(a * b for a, b in zip(pi, ps))
sd_p = sqrt(sum(a * (b - mean_p) ** 2 for a, b in zip(pi, ps)))
p_w1_eq_1 = sum(a * 2.0 * p * (1.0 - p) for a, p in zip(pi, ps))
p_w1_eq_2 = sum(a * p * p for a, p in zip(pi, ps))
bnd_mass = pi[0] + pi[-1]
if bnd_mass >= 1e-20:
    raise ArithmeticError
print(
    f"free-running feedback u=0: sd(z)={sd_z:.6f} sd(p)={sd_p:.6f} "
    f"P(w1=1)={p_w1_eq_1:.6f} P(w1=2)={p_w1_eq_2:.6f} bnd_mass={bnd_mass:.2e}"
)
