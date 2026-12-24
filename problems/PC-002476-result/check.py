def check(value):
    if not value:
        raise ArithmeticError("test failed")

from cmath import exp, pi

# 1. Entangling echo (a = pi/8, b = pi/4): Z_A and X_B readout
for sign in [-1, 1]:
    mu = sign / 2
    for z in [-1, 1]:
        def amp(t):
            S = z + t
            return exp(-1j * (pi / 8 * S * S + pi / 2 * mu * S))
        check(abs(z * amp(-1) / amp(1) + sign) < 1e-12)
        for p in [-3, 0.25, 2]:
            S = z + 1
            echo = sum(pi / 16 * (p + d * S) ** 2 + pi / 4 * (d * mu) * (p + d * S) for d in [1, -1])
            check(abs(exp(-1j * echo) - exp(-1j * pi / 8 * p * p) * amp(1)) < 1e-12)

# 2. Non-entangling product echo (a = 0, b = pi/4): local Y_B readout alone identifies sign
for sign in [-1, 1]:
    mu = sign / 2
    # Product unitary exp(-i*pi/2*mu*Z_A) tensor exp(-i*pi/2*mu*Z_B) on |+_X, +_X>
    for z in [-1, 1]:
        # Ratio of |-Z>_B to |+Z>_B amplitude is independent of z (no entanglement)
        amp_p = exp(-1j * (pi / 2 * mu * (z + 1)))
        amp_m = exp(-1j * (pi / 2 * mu * (z - 1)))
        ratio = amp_m / amp_p  # exp(i * pi * mu) = i * sign -> |sign_Y> eigenstate
        check(abs(ratio - 1j * sign) < 1e-12)
    # Direct echo check with lambda=0 (a=0, b=pi/4)
    for p in [-3, 0.25, 2]:
        for z in [-1, 1]:
            S = z + 1
            echo0 = sum(pi / 4 * (d * mu) * (p + d * S) for d in [1, -1])
            check(abs(exp(-1j * echo0) - exp(-1j * pi / 2 * mu * S)) < 1e-12)

print("entangling (a=pi/8,b=pi/4) and non-entangling product (a=0,b=pi/4) echo checks passed")
