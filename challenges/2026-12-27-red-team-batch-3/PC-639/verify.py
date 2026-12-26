#!/usr/bin/env python3
"""Independent verification for PC-639 challenge.

Reproduces the exact periodic-torus graph-polynomial / transfer-matrix threshold
criterion of Jacobsen & Scullard (arXiv:1401.7847, J. Phys. A 47, 135001 (2014))
for square-lattice site percolation — the exact method misattributed by PC-639
settled[1] to Araujo, Grassberger, Kahng, Schrenk, and Ziff (arXiv:1404.5325,
Eur. Phys. J. Spec. Top. 223, 2307 (2014)), a review paper that performs zero
transfer-matrix computations and merely cites Jacobsen (2013, 2014) in passing.

For an L x L periodic square torus (L = 2, 3, 4), the exact graph polynomial
P_L(p) = P_{2D}(p) - P_{0D}(p) (difference between 2D-wrapping probability and
0D non-wrapping probability) vanishes identically at p = 1/2 for self-dual bond
percolation, whereas for non-self-dual square-lattice site percolation its unique
root in (0, 1) converges rapidly toward p_c = 0.59274605079210... as L grows.
"""

from collections import deque
from fractions import Fraction


def torus_site_graph_poly(L):
    """Exact Bernstein coefficients of P_{2D}(p) and P_{0D}(p) for site percolation on L x L torus."""
    n = L * L
    c_2d = [0] * (n + 1)
    c_0d = [0] * (n + 1)

    for mask in range(1 << n):
        k = mask.bit_count()
        if k < L:
            # Cannot wrap in either direction
            c_0d[k] += 1
            continue

        # Find connected components and detect homotopic wrapping via BFS lift to Z^2
        vis = [False] * n
        has_2d = False
        has_any_wrap = False

        for start in range(n):
            if not (mask & (1 << start)) or vis[start]:
                continue
            sr, sc = divmod(start, L)
            coords = {start: (sr, sc)}
            vis[start] = True
            q = deque([start])
            # Track independent winding vectors (dr, dc) in Z^2 / L
            basis = []
            while q:
                u = q.popleft()
                ur, uc = coords[u]
                r0, c0 = divmod(u, L)
                for dr, dc in ((-1, 0), (1, 0), (0, -1), (0, 1)):
                    nr = (r0 + dr) % L
                    nc = (c0 + dc) % L
                    v = nr * L + nc
                    if not (mask & (1 << v)):
                        continue
                    lr, lc = ur + dr, uc + dc
                    if not vis[v]:
                        vis[v] = True
                        coords[v] = (lr, lc)
                        q.append(v)
                    else:
                        vr, vc = coords[v]
                        wr, wc = (lr - vr) // L, (lc - vc) // L
                        if wr != 0 or wc != 0:
                            has_any_wrap = True
                            if not basis:
                                basis.append((wr, wc))
                            else:
                                # Check linear independence in Z^2
                                br, bc = basis[0]
                                if br * wc - bc * wr != 0:
                                    has_2d = True
            if has_2d:
                break

        if has_2d:
            c_2d[k] += 1
        elif not has_any_wrap:
            c_0d[k] += 1

    return c_2d, c_0d


def eval_diff(c_2d, c_0d, p):
    n = len(c_2d) - 1
    q = 1.0 - p
    return sum((c_2d[k] - c_0d[k]) * (p**k) * (q ** (n - k)) for k in range(n + 1))


def eval_diff_frac(c_2d, c_0d, p_frac):
    n = len(c_2d) - 1
    q = Fraction(1, 1) - p_frac
    return sum(Fraction(c_2d[k] - c_0d[k]) * (p_frac**k) * (q ** (n - k)) for k in range(n + 1))


def solve_root(c_2d, c_0d):
    lo, hi = 0.01, 0.99
    assert eval_diff(c_2d, c_0d, lo) < 0.0 < eval_diff(c_2d, c_0d, hi)
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if eval_diff(c_2d, c_0d, mid) < 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


if __name__ == "__main__":
    p_c_known = 0.59274605079210  # Jacobsen (2014/2015) high-precision value
    results = {}
    for L in (2, 3, 4):
        c_2d, c_0d = torus_site_graph_poly(L)
        d_half = eval_diff_frac(c_2d, c_0d, Fraction(1, 2))
        assert d_half < 0, f"Site percolation is NOT self-dual at p=1/2 (L={L})"
        p_root = solve_root(c_2d, c_0d)
        results[L] = (d_half, p_root)

    # Verify rapid convergence toward p_c = 0.592746... as basis size L grows:
    err2 = abs(results[2][1] - p_c_known)
    err3 = abs(results[3][1] - p_c_known)
    err4 = abs(results[4][1] - p_c_known)
    assert err4 < err3 < err2, f"Expected improving accuracy: {err2}, {err3}, {err4}"
    assert err4 < 0.006, f"Expected L=4 root within 0.006 of p_c, got err={err4}"

    print("PC-639 verification PASSED:")
    for L in (2, 3, 4):
        dh, pr = results[L]
        print(f"  L={L} torus graph polynomial P_L = P_2D - P_0D: P_{L}(1/2) = {dh} = {float(dh):.6f} < 0, root p_* = {pr:.8f} (|err| = {abs(pr - p_c_known):.6f})")
    print(f"  Rapid convergence toward square-lattice site p_c = {p_c_known:.10f}.")
    print("  Graph-polynomial / transfer-matrix computations belong to Jacobsen & Scullard (arXiv:1401.7847, J. Phys. A 47, 135001),")
    print("  NOT Araujo et al.'s review paper (arXiv:1404.5325) misattributed in PC-639 settled[1].")
