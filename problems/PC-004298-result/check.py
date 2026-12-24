def check(value):
    if not value:
        raise ArithmeticError("test failed")

from math import sin, cos, sqrt, pi, exp, log, ceil


def data(r, T, n, out_n=256):
    g = sqrt(r)
    h = 1.0 / n
    stride = n // out_n
    E = sqrt(T * T + r)
    a = sqrt((1.0 + T / E) / 2.0)
    b = -sqrt((1.0 - T / E) / 2.0)
    yD, yE = [], []
    steps = 2 * T * n
    for j in range(steps + 1):
        x = -T + j * h
        if j % stride == 0:
            z = sqrt(x * x + r)
            yD.append(abs(b) ** 2)
            yE.append(abs(sqrt((1.0 + x / z) / 2.0) * a + sqrt((1.0 - x / z) / 2.0) * b) ** 2)
        if j < steps:
            w = x + h / 2.0
            z = sqrt(w * w + r)
            c = cos(h * z / 2.0)
            t = -1j * sin(h * z / 2.0) / z
            a, b = c * a + t * (w * a + g * b), c * b + t * (g * a - w * b)
    return yD, yE


def width_asymp(y, out_n, y1_ref, alpha=0.1, noise=0.0):
    d = y1_ref
    if alpha * d <= 2.4 * noise:
        return None
    def w(q):
        a = next(j for j, x in enumerate(y) if abs(x) > alpha * d + q)
        b = len(y) - 1 - next(j for j, x in enumerate(y[::-1]) if abs(x - y1_ref) > alpha * d + q)
        return max(0, b + 1 - (a - 1)) / out_n
    return round(d, 9), w(noise), w(0.0), w(-noise)


def fmt(res):
    if res is None:
        return "unresolved"
    _, lo, nom, hi = res
    return f"{nom:.3f} [{lo:.3f}, {hi:.3f}]"


rs = [0.1, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0]
curves_64 = {}

print("=== T-convergence & step refinement (exact infinite-sweep references, alpha=0.10, h=1/256) ===")
for r in rs:
    dD = 1.0 - exp(-pi * r / 2.0)
    dE = exp(-pi * r / 2.0)
    c64_coarse = data(r, 64, 256, 256)
    c64_fine = data(r, 64, 1024, 256)
    c32_fine = data(r, 32, 1024, 256)
    curves_64[r] = c64_fine
    for j in (0, 1):
        check(max(abs(a - b) for a, b in zip(c64_coarse[j], c64_fine[j])) < 2e-4)
    wD32 = width_asymp(c32_fine[0], 256, dD, 0.1, 0.0)[2]
    wD64 = width_asymp(c64_fine[0], 256, dD, 0.1, 0.0)[2]
    wE32 = width_asymp(c32_fine[1], 256, dE, 0.1, 0.0)[2]
    wE64 = width_asymp(c64_fine[1], 256, dE, 0.1, 0.0)[2]
    check(wD32 == wD64)
    if r <= 2.0:
        check(wE32 == wE64)
    if r == 4.0:
        check(abs(wE32 - wE64) < 0.02)
    print(f"r={r:<4} D(T=32,64)=({wD32:.3f},{wD64:.3f}) E(T=32,64)=({wE32:.3f},{wE64:.3f})")

print("\n=== Readout-error sensitivity & identifiability limits (T=64, h=1/256, alpha=0.10) ===")
M_64 = 2 * 64 * 256 + 1
for e in (5e-5, 1e-3, 1e-2):
    r_min_D = -(2.0 / pi) * log(1.0 - 24.0 * e)
    r_max_E = (2.0 / pi) * log(1.0 / (24.0 * e))
    c_win = 0.8 + 2.0 * e
    r_win_D = 64.0 * 64.0 * (1.0 / (c_win * c_win) - 1.0)
    N_hoeff = ceil(log(2.0 * M_64 / 0.05) / (2.0 * e * e))
    print(f"e={e:g} | N_Hoeffding(M={M_64},delta=0.05)={N_hoeff:.3e} | D: r>{r_min_D:.4f} (window r_max~{r_win_D:.0f}) | E: r<{r_max_E:.3f}")
    for r in rs:
        dD = 1.0 - exp(-pi * r / 2.0)
        dE = exp(-pi * r / 2.0)
        wD = width_asymp(curves_64[r][0], 256, dD, 0.1, e)
        wE = width_asymp(curves_64[r][1], 256, dE, 0.1, e)
        check((wD is None) == (r <= r_min_D))
        check((wE is None) == (r >= r_max_E))
        print(f"  r={r:<4} D={fmt(wD):<26} E={fmt(wE)}")

print("\n=== Threshold sensitivity (T=64, h=1/256, nominal and e=1e-3 bracket) ===")
for alpha in (0.05, 0.10, 0.15):
    print(f"alpha={alpha:.2f}:")
    for r in rs:
        dD = 1.0 - exp(-pi * r / 2.0)
        dE = exp(-pi * r / 2.0)
        wD0 = width_asymp(curves_64[r][0], 256, dD, alpha, 0.0)[2]
        wE0 = width_asymp(curves_64[r][1], 256, dE, alpha, 0.0)[2]
        wD1 = width_asymp(curves_64[r][0], 256, dD, alpha, 1e-3)
        wE1 = width_asymp(curves_64[r][1], 256, dE, alpha, 1e-3)
        bD = "unresolved" if wD1 is None else f"[{wD1[1]:.3f}, {wD1[3]:.3f}]"
        bE = "unresolved" if wE1 is None else f"[{wE1[1]:.3f}, {wE1[3]:.3f}]"
        print(f"  r={r:<4} D={wD0:6.3f} {bD:<18} E={wE0:7.3f} {bE}")
