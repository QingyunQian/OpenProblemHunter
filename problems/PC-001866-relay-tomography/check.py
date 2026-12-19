from itertools import product

# 1. Uncoupled cooperative pairs (equivalent to Preisach hysterons on 0 < h < d < H)
H = 16
P = [(h, d) for h in range(1, H) for d in range(h + 1, H)]


def mass(h, d):
    return h * h + d + 3


def drive(pair, x, A):
    h, d = pair
    J = (h + d) / 8
    up = (h - J, h)
    dn = (-d, -d + J)
    s = [x, x]
    for g in (A, -A, 0):
        for i in (0, 1, 0, 1):
            v = g + J * s[1 - i]
            if s[i] < 0 and v >= up[i]:
                s[i] = 1
            elif s[i] > 0 and v <= dn[i]:
                s[i] = -1
    if s[0] != s[1]:
        raise ArithmeticError("split pair")
    return s[0]


def train(W):
    S = [-1] * len(P)
    for A in W:
        S = [drive(p, x, A) for p, x in zip(P, S)]
    return S


def D(W, B):
    S = train(W)
    return sum(mass(*p) for p, x in zip(P, S) if drive(p, x, B) != x)


V = [i + 0.5 for i in range(H)]
T = {(A, B): D([A], B) for A in V for B in V}
for h, d in P:
    r = sum(i * j * T[d + i * 0.5, h + j * 0.5] for i, j in product([-1, 1], repeat=2))
    if r != mass(h, d):
        raise ArithmeticError((h, d, r))

W = [13.5, 8.5, 4.5]
S = train(W)
if S != train(W * 10):
    raise ArithmeticError("drift")
for (h, d), s in zip(P, S):
    if (s > 0) != (min([a for a in W if h < a] + [H]) < d):
        raise ArithmeticError("staircase")

print("recovered", len(P), "bins")
for proto in ([8.5], W, W[::-1]):
    print(proto, [D(proto, b) for b in V])


# 2. Analytic slope-jump verification for a continuous density f(h, d) = 1 + 0.3 h + 0.2 d
Hc = 10.0
Wc = [8.0, 5.0, 2.5]  # A_1 > A_2 > A_3 > 0


def int_f_rect(h0, h1, d0, d1):
    if h1 <= h0 or d1 <= d0:
        return 0.0
    dh = h1 - h0
    dd = d1 - d0
    return dh * dd * (1.0 + 0.15 * (h0 + h1) + 0.1 * (d0 + d1))


def D_cont(B):
    A = [Hc] + Wc + [0.0]
    total = 0.0
    for j in range(1, len(Wc) + 1):
        h_lo, h_hi = A[j + 1], A[j]
        if B > h_lo and B < A[j]:
            u_hi = min(h_hi, B)
            total += int_f_rect(h_lo, u_hi, B, A[j])
        if B > A[j]:
            total += int_f_rect(h_lo, h_hi, A[j], B)
    if B > Wc[0]:
        total += int_f_rect(Wc[0], B, B, Hc)
    return total


A_ext = [Hc] + Wc + [0.0]
eps = 1e-6
for j, Aj in enumerate(Wc, start=1):
    d_right = (D_cont(Aj + eps) - D_cont(Aj)) / eps
    d_left = (D_cont(Aj) - D_cont(Aj - eps)) / eps
    jump_num = d_right - d_left
    term1 = (A_ext[j - 1] - Aj) * (1.0 + 0.3 * Aj + 0.1 * (Aj + A_ext[j - 1]))
    term2 = 2.0 * (Aj - A_ext[j + 1]) * (1.0 + 0.15 * (A_ext[j + 1] + Aj) + 0.2 * Aj)
    jump_exact = term1 + term2
    if abs(jump_num - jump_exact) > 1e-4:
        raise ArithmeticError((Aj, jump_num, jump_exact))
    print("slope jump A=%.1f num=%.6f exact=%.6f" % (Aj, jump_num, jump_exact))


# 3. Small-coupling robustness check (all cross-pair fields below K = 0.1)
Q = [(2, 6), (4, 7), (1, 3), (3, 5)]


def network(order):
    state = [-1] * 8
    for A in [6.5, 4.5, 2.5] * 3 + [3.5]:
        for j in (
            list(range(int(20 * A) + 1))
            + list(range(int(20 * A), -int(20 * A) - 1, -1))
            + list(range(-int(20 * A), 1))
        ):
            for _ in range(10):
                old = state[:]
                for i in order:
                    h, d = Q[i // 2]
                    J = (h + d) / 8
                    y = (
                        j / 20
                        + J * state[i ^ 1]
                        + sum(
                            0.012 * (-1) ** (i * k) * state[k]
                            for k in range(8)
                            if k // 2 != i // 2
                        )
                    )
                    if state[i] < 0 and y >= h - J + J * (i % 2):
                        state[i] = 1
                    elif state[i] > 0 and y <= -d + J * (i % 2):
                        state[i] = -1
                if old == state:
                    break
            else:
                raise ArithmeticError("cascade")
        yield state[:]


for order in (range(8), range(7, -1, -1)):
    x = [-1] * 4
    for y, A in zip(network(order), [6.5, 4.5, 2.5] * 3 + [3.5]):
        x = [drive(p, u, A) for p, u in zip(Q, x)]
        if y != [u for u in x for _ in (0, 1)]:
            raise ArithmeticError(y)
    print("small-coupling network", x)


# 4. Genuinely frustrated interacting 2-pair (4-site) example exceeding margins
# Pair 0: (h1, d1) = (2.5, 7.0), w1 = 10, cross-pair field -g12 * S2 with g12 = 1.5 (-0.75 per site of Pair 1)
# Pair 1: (h2, d2) = (6.0, 7.0), w2 = 1,  cross-pair field -g21 * S1 with g21 = 0.5 (-0.25 per site of Pair 0)
QF = [(2.5, 7.0), (6.0, 7.0)]
WF = [10, 1]
G_CROSS = (0.75, 0.25)


def relax_frustrated(state, gamma, order):
    state = state[:]
    for _ in range(20):
        old = state[:]
        for i in order:
            p = i // 2
            h, d = QF[p]
            J = (h + d) / 8.0
            other_sites = (2, 3) if p == 0 else (0, 1)
            field = (
                gamma
                + J * state[i ^ 1]
                - G_CROSS[p] * (state[other_sites[0]] + state[other_sites[1]])
            )
            if state[i] < 0 and field >= h - J + J * (i % 2):
                state[i] = 1
            elif state[i] > 0 and field <= -d + J * (i % 2):
                state[i] = -1
        if state == old:
            return state
    raise ArithmeticError("frustrated cascade did not terminate")


def ramp_frustrated(state, g_start, g_end, order, step=0.02):
    n_steps = max(1, int(round(abs(g_end - g_start) / step)))
    cur = state[:]
    for k in range(1, n_steps + 1):
        g = g_start + (g_end - g_start) * (k / n_steps)
        cur = relax_frustrated(cur, g, order)
    return cur


def cycle_frustrated(state, A, order):
    s = ramp_frustrated(state, 0.0, A, order)
    s = ramp_frustrated(s, A, -A, order)
    s = ramp_frustrated(s, -A, 0.0, order)
    if s[0] != s[1] or s[2] != s[3]:
        raise ArithmeticError("frustrated pair split at endpoint")
    return s


for order in (range(4), range(3, -1, -1)):
    # (a) Direct return-point-memory (RPM) violation:
    # Start saturated at +9.0 -> down to turning point -8.0 -> up to +2.0 -> back to turning point -8.0.
    s_init = relax_frustrated([1, 1, 1, 1], 9.0, order)
    s_tp1 = ramp_frustrated(s_init, 9.0, -8.0, order)
    s_mid = ramp_frustrated(s_tp1, -8.0, 2.0, order)
    s_tp2 = ramp_frustrated(s_mid, 2.0, -8.0, order)
    if s_tp1 != [-1, -1, -1, -1] or s_tp2 != [1, 1, -1, -1]:
        raise ArithmeticError(("unexpected RPM states", s_tp1, s_tp2))

    # (b) Four-readout bin test violation on [B1, B2] x [A1, A2] = [2.0, 4.5] x [7.0, 8.0]
    def D_frust(A, B):
        s_tr = cycle_frustrated([-1, -1, -1, -1], A, order)
        s_te = cycle_frustrated(s_tr, B, order)
        return sum(WF[p] for p in (0, 1) if s_te[2 * p] != s_tr[2 * p])

    d_7_2 = D_frust(7.0, 2.0)
    d_7_45 = D_frust(7.0, 4.5)
    d_8_2 = D_frust(8.0, 2.0)
    d_8_45 = D_frust(8.0, 4.5)
    bin_mass = d_8_45 - d_8_2 - d_7_45 + d_7_2
    if bin_mass != -10:
        raise ArithmeticError(("unexpected frustrated bin mass", bin_mass))
    print(
        "frustrated RPM violation: tp1=%s tp2=%s | 4-readout=(%d,%d,%d,%d) bin_mass=%d"
        % (
            (s_tp1[0], s_tp1[2]),
            (s_tp2[0], s_tp2[2]),
            d_7_2,
            d_7_45,
            d_8_2,
            d_8_45,
            bin_mass,
        )
    )
