from itertools import combinations
from fractions import Fraction as F
import math
import random

# 1. Exact 4-state synthetic toy chain group test and collision bracket
P = [[F(999 if i // 2 == j // 2 else 1, 2000) for j in range(4)] for i in range(4)]

def test_exact(G):
    rows = []
    for i in G:
        a = [P[i][j] for j in G]
        rows.append([x / sum(a) for x in a])
        for _ in range(19):
            a = [sum(x * P[l][j] for x, l in zip(a, G)) for j in G]
        if sum(a) < F(95, 100):
            return False
    return max(sum(abs(x - y) for x, y in zip(a, b)) / 2 for a in rows for b in rows) <= F(1, 10)

passed = [G for sz in range(1, 5) for G in combinations(range(4), sz) if test_exact(G)]
if passed != [(0, 1), (2, 3)]:
    raise ArithmeticError
C_ex = F(6, 10) ** 2 + F(3, 10) ** 2
u_ex = F(1, 10)
truth = 1 / (C_ex + 2 * (u_ex / 2) ** 2)
if not 1 / (C_ex + u_ex * u_ex) < truth < 1 / C_ex:
    raise ArithmeticError
print("exact_groups", passed, 1 / (C_ex + u_ex * u_ex), truth, 1 / C_ex)

# 2. Seeded finite-sample certification + bracket + tau-variation on the SAME synthetic 4-state toy chain
# (NOT a glass-forming liquid; exercises finite-sample Hoeffding bounds and tau dependence)
Pf = [[float(x) for x in row] for row in P]
rng = random.Random(2026)

def step_state(s):
    r = rng.random()
    acc = 0.0
    for nxt, pr in enumerate(Pf[s]):
        acc += pr
        if r <= acc:
            return nxt
    return 3

def certify_groups_mc(tau_steps, k_mult=2, N_i=2500, delta=0.05):
    cands = [G for sz in range(2, 4) for G in combinations(range(4), sz)]
    M = 200  # conservative scalar-test count
    rad = math.sqrt(math.log(2.0 * M / delta) / (2.0 * N_i))
    cert = []
    for G in cands:
        Gset = set(G)
        ok = True
        v_lo, v_hi = [], []
        for start in G:
            surv_tau = 0
            surv_long = 0
            term = {g: 0 for g in G}
            for _ in range(N_i):
                st = start
                alive_t = True
                alive_l = True
                for step in range(1, k_mult * tau_steps + 1):
                    st = step_state(st)
                    if st not in Gset:
                        if step <= tau_steps:
                            alive_t = False
                        alive_l = False
                        break
                    if step == tau_steps:
                        end_t = st
                if alive_t:
                    surv_tau += 1
                    term[end_t] += 1
                if alive_l:
                    surv_long += 1
            if surv_long / N_i - rad < 0.90:
                ok = False
                break
            s_lo = max(0.0, surv_tau / N_i - rad)
            s_hi = min(1.0, surv_tau / N_i + rad)
            if s_lo <= 0.0:
                ok = False
                break
            v_lo.append([max(0.0, (term[g] / N_i - rad) / s_hi) for g in G])
            v_hi.append([min(1.0, (term[g] / N_i + rad) / s_lo) for g in G])
        if ok:
            # Upper bound on TV over all nonempty proper subsets A of G
            max_tv_ub = 0.0
            for a_idx in range(len(G)):
                for b_idx in range(len(G)):
                    if a_idx == b_idx:
                        continue
                    for r in range(1, len(G)):
                        for sub in combinations(range(len(G)), r):
                            pa_hi = min(1.0, sum(v_hi[a_idx][t] for t in sub))
                            pb_lo = max(0.0, sum(v_lo[b_idx][t] for t in sub))
                            max_tv_ub = max(max_tv_ub, pa_hi - pb_lo)
            if max_tv_ub <= 0.20:
                cert.append(G)
    return cert

# Finite-sample collision & unassigned mass bracket for equilibrium pi = [0.25]*4 on toy chain
for tau_s in (1, 10):
    groups = certify_groups_mc(tau_s, k_mult=20)
    # Disjoint selection preferring larger coverage
    chosen = []
    used = set()
    for G in sorted(groups, key=lambda g: (-len(g), g)):
        if not (set(G) & used):
            chosen.append(G)
            used |= set(G)
    N_eq = 2000
    eq_pi = [0.25, 0.25, 0.25, 0.25]
    def draw_eq():
        return rng.randrange(4)
    def grp_of(s):
        for gi, G in enumerate(chosen):
            if s in G:
                return gi
        return -1
    same = 0
    unass = 0
    for _ in range(N_eq):
        s1, s2 = draw_eq(), draw_eq()
        g1, g2 = grp_of(s1), grp_of(s2)
        if g1 == -1:
            unass += 1
        if g1 != -1 and g1 == g2:
            same += 1
    rad_p = math.sqrt(math.log(4.0 / 0.05) / (2.0 * N_eq))
    C_lo = max(1e-9, same / N_eq - rad_p)
    C_hi = min(1.0, same / N_eq + rad_p)
    u_hi = min(1.0, unass / N_eq + rad_p)
    H2_lo = -math.log(min(1.0, C_hi + u_hi * u_hi))
    H2_hi = -math.log(C_lo)
    print(f"toy_mc tau={tau_s} certified={chosen} C_hat={same/N_eq:.4f} u_hat={unass/N_eq:.4f} H2=[{H2_lo:.4f},{H2_hi:.4f}]")
