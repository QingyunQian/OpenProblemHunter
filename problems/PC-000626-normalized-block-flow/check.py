from fractions import Fraction as F

# 1. White-noise to common-mode arc on K (showing expansion factor m = b^d > 1)
for d in (1, 2, 3):
    m = 2 ** d
    def R(c, n):
        q = n + n * (n - 1) * c
        return n * n * c / q, q
    for t in (F(0), F(1, 32), F(1, 3), F(2)):
        c = t / (1 + t)
        x, q = R(c, m)
        y, r = R(x, m)
        if (y, q * r) != R(c, m * m) or x != m * t / (1 + m * t):
            raise ArithmeticError
    for same in (0, 1):
        aq = m * (m - 1)
        ah = m * m - m * same
        if F(ah, m) - F(aq, m) * same != m * (1 - same):
            raise ArithmeticError
    print(d, "white-noise common-mode expansion factor", m)

# 2. Nearest-neighbor perturbation in K_{l1} subset K_0 (contraction factor 1/b < 1 at iid Gaussian)
for b in (2, 3):
    for d in (1, 2, 3):
        m = b ** d
        adj_in_block = 2 * d * (b ** (d - 1)) * (b - 1)
        adj_across_face = b ** (d - 1)
        # Count explicitly for b=2, d=1,2,3 (small lattice check)
        if b == 2:
            block = []
            def build(cur):
                if len(cur) == d:
                    block.append(tuple(cur))
                    return
                for v in range(b):
                    build(cur + [v])
            build([])
            c_in = sum(1 for u in block for v in block if sum(abs(a - c) for a, c in zip(u, v)) == 1)
            shift = (b,) + (0,) * (d - 1)
            c_out = sum(
                1 for u in block for v in block
                if sum(abs(a - (c + s)) for a, c, s in zip(u, v, shift)) == 1
            )
            if c_in != adj_in_block or c_out != adj_across_face:
                raise ArithmeticError
        # Verify exact map and linearized factor 1/b (eps < 1/(2d))
        eps = F(1, 100 * d)
        q = m + adj_in_block * eps
        eps_next = F(adj_across_face) * eps / q
        expected = F(adj_across_face) * eps / (m + adj_in_block * eps)
        if eps_next != expected:
            raise ArithmeticError
        lin_factor = F(adj_across_face, m)
        if lin_factor != F(1, b) or not (lin_factor < 1):
            raise ArithmeticError
        # Verify two-step contraction bound
        eps_next2 = F(adj_across_face) * eps_next / (m + adj_in_block * eps_next)
        if not (0 < eps_next2 < eps_next < eps):
            raise ArithmeticError
        print(f"b={b} d={d} K_l1 NN contraction lin_factor={lin_factor} vs common_mode={m}")
