from fractions import Fraction as Q
from itertools import product
import math, random

g = Q(1,10)
trials = list(product([Q(9,10),Q(11,10)],repeat=4))


def powers(z, h):
    t, u, v = g+h, g+h, 0
    for b,x,y in ((3,z[0],z[1]),(4,z[2],z[3])):
        t += h*x*x/(h*h+b*b*y*y)
        u += (x*x+y*y)*h/(2*(h*h+b*b))
        v += (x*x-y*y)*b/(2*(h*h+b*b))
    return (g/t)**2,g*g/(u*u+v*v)


def bounds(v):
    return (v*10**6).__floor__(),(v*10**6).__ceil__()


for h in (Q(0),Q(1,1000)):
    top, ctrl = zip(*(powers(z,h) for z in trials))
    if powers((1,1,1,1),h)[0] != powers((1,1,1,1),h)[1]:
        raise ArithmeticError("nominal mismatch")
    for data in (top,ctrl):
        print("loss",h,"mean and worst in millionths",bounds(sum(data)/16),bounds(min(data)),
              "yield",sum(p>=Q(95,100) for p in data),"/ 16")
    if min(top)<Q(95,100) or sum(top)-sum(ctrl)<16*Q(1,10):
        raise ArithmeticError("margin")


# Add resonance-frequency disorder & single add-drop ring baseline (g=0.1, h=0.001)
def solve_5x5_a0(M):
    n = 5
    A = [row[:] for row in M]
    b = [1.0 + 0j, 0j, 0j, 0j, 0j]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(A[r][col]))
        A[col], A[piv] = A[piv], A[col]
        b[col], b[piv] = b[piv], b[col]
        d = A[col][col]
        for r in range(col + 1, n):
            f = A[r][col] / d
            for c in range(col, n):
                A[r][c] -= f * A[col][c]
            b[r] -= f * b[col]
    x = [0j] * n
    for r in range(n - 1, -1, -1):
        s = b[r] - sum(A[r][c] * x[c] for c in range(r + 1, n))
        x[r] = s / A[r][r]
    return x[0]


def drop_interface(x1, y1, x2, y2, dw):
    M = [[0j] * 5 for _ in range(5)]
    for i in range(5):
        M[i][i] = 0.001 + 1j * dw[i]
    M[0][0] += 0.1
    M[0][1] = M[1][0] = 1j * x1
    M[1][2] = M[2][1] = 1j * 3.0 * y1
    M[0][3] = M[3][0] = 1j * x2
    M[3][4] = M[4][3] = 1j * 4.0 * y2
    return abs(0.1 * solve_5x5_a0(M)) ** 2


def drop_control(x1, y1, x2, y2, dw):
    det = (0.0, 3.0, -3.0, 4.0, -4.0)
    M = [[0j] * 5 for _ in range(5)]
    for i in range(5):
        M[i][i] = 0.001 + 1j * (det[i] + dw[i])
    M[0][0] += 0.1
    inv_s2 = 1.0 / math.sqrt(2.0)
    for idx, w in ((1, x1 * inv_s2), (2, y1 * inv_s2), (3, x2 * inv_s2), (4, y2 * inv_s2)):
        M[0][idx] = M[idx][0] = 1j * w
    return abs(0.1 * solve_5x5_a0(M)) ** 2


def drop_single(dw0):
    return abs(0.1 / (0.101 + 1j * dw0)) ** 2


assert abs(drop_single(0.0) - (100.0 / 101.0) ** 2) < 1e-12
rng = random.Random(4705)
N_mc = 4000
for mode in ("freq_only", "freq_plus_coupling"):
    print(f"baseline_single_nom={drop_single(0.0):.6f} mode={mode} N={N_mc}")
    for sig in (0.01, 0.02, 0.05, 0.10):
        pi_list, pc_list, ps_list = [], [], []
        for _ in range(N_mc):
            dw = [rng.gauss(0.0, sig) for _ in range(5)]
            if mode == "freq_only":
                x1 = y1 = x2 = y2 = 1.0
            else:
                x1, y1, x2, y2 = (rng.choice((0.9, 1.1)) for _ in range(4))
            pi_list.append(drop_interface(x1, y1, x2, y2, dw))
            pc_list.append(drop_control(x1, y1, x2, y2, dw))
            ps_list.append(drop_single(dw[0]))
        mi, mc, ms = sum(pi_list)/N_mc, sum(pc_list)/N_mc, sum(ps_list)/N_mc
        yi = sum(v >= 0.95 for v in pi_list) / N_mc
        yc = sum(v >= 0.95 for v in pc_list) / N_mc
        ys = sum(v >= 0.95 for v in ps_list) / N_mc
        assert ms > mi and ms > mc
        print(f"  sigma_w={sig:.2f}: int={mi:.4f}(y95={yi:.3f}) ctrl={mc:.4f}(y95={yc:.3f}) single={ms:.4f}(y95={ys:.3f})")
