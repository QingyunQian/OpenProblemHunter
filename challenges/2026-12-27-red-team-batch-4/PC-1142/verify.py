#!/usr/bin/env python3
"""Standalone exact-arithmetic verification for PC-1142 challenge.

Refutes Lemma 5.9 (lemma:Betti_bound) of Giovanni Forni, "Existence of a Periodic
Orbit for Billiards in Polygons" (arXiv:2606.10102v1, 2026), which PC-1142's
settled[0] records uncritically as a settled proof.

Explicit counterexample:
  - Closed orientable surface Sigma_0 = T^2 = (R/12Z)^2 (dim H_1(T^2, R) = 2).
  - Finite cover D of 144 closed unit squares D_{x,y} = [x, x+1] x [y, y+1]
    (each a contractible closed neighborhood deformation retract in T^2).
  - Fixed-point-free involution sigma(x, y) = (5x + 6, 5y + 6) mod 12,
    paired by translation homeomorphisms phi_{x,y} : D_{x,y} -> D_{sigma(x,y)}
    with phi_{sigma(D)} = phi_D^{-1}.
  - Satisfies EVERY disjointness axiom of Forni Definition 5.6 (def:simple_branched_surface):
        sigma(D) cap D = empty, and D cap D' != empty => sigma(D) cap sigma(D') = empty.
  - Exact rational homology of quotient CW complex Sigma = T^2 / ~_D:
        V = 8, E = 48, F = 72,
        b_0(Sigma) = 1, b_1(Sigma) = 10, b_2(Sigma) = 41.
  - Forni Lemma 5.9 (lemma:Betti_bound) claims:
        dim H_1(Sigma, R) >= dim H_1(T^2, R) + #D / 2 = 2 + 72 = 74.
    Actual dim H_1(Sigma, R) = 10 << 74 (a 64-unit violation).
"""

from fractions import Fraction


def exact_rank_q(matrix: list[list[int]]) -> int:
    """Exact Gaussian elimination rank over Q using fractions.Fraction (zero floats)."""
    if not matrix or not matrix[0]:
        return 0
    rows = [[Fraction(x) for x in r] for r in matrix]
    m, n = len(rows), len(rows[0])
    rank = 0
    for col in range(n):
        pivot = None
        for r in range(rank, m):
            if rows[r][col] != 0:
                pivot = r
                break
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        pv = rows[rank][col]
        rows[rank] = [v / pv for v in rows[rank]]
        for r in range(m):
            if r != rank and rows[r][col] != 0:
                fac = rows[r][col]
                rows[r] = [rows[r][c] - fac * rows[rank][c] for c in range(n)]
        rank += 1
        if rank == m:
            break
    return rank


def main() -> None:
    M = 12

    def dist_mod(a: int, b: int) -> int:
        d = (a - b) % M
        return min(d, M - d)

    def sigma(x: int, y: int) -> tuple[int, int]:
        return ((5 * x + 6) % M, (5 * y + 6) % M)

    # 1. Exhaustively verify ALL axioms of Forni Definition 5.6 (def:simple_branched_surface)
    squares = [(x, y) for x in range(M) for y in range(M)]
    assert len(squares) == 144

    for x, y in squares:
        sx, sy = sigma(x, y)
        # Involution: sigma(sigma(D)) = D
        assert sigma(sx, sy) == (x, y)
        # Fixed-point-free and disjoint from its own image: sigma(D) cap D = empty
        # Closed unit squares [x, x+1]x[y, y+1] and [x', x'+1]x[y', y'+1] on (R/12Z)^2
        # intersect iff dist_mod(x, x') <= 1 AND dist_mod(y, y') <= 1.
        assert not (dist_mod(x, sx) <= 1 and dist_mod(y, sy) <= 1)

        # Neighbor disjointness: D cap D' != empty (D != D') => sigma(D) cap sigma(D') = empty
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                if dx == 0 and dy == 0:
                    continue
                x2, y2 = (x + dx) % M, (y + dy) % M
                sx2, sy2 = sigma(x2, y2)
                assert not (dist_mod(sx, sx2) <= 1 and dist_mod(sy, sy2) <= 1)

    print("[PASS] Exhaustively verified all Forni Definition 5.6 axioms on 12x12 torus (144 squares).")

    # 2. Construct quotient CW complex Sigma = T^2 / ~_D via transitive closure of translations phi_{x,y}
    def vid(x: int, y: int) -> int:
        return (x % M) * M + (y % M)

    v_parent = list(range(M * M))

    def vfind(u: int) -> int:
        while v_parent[u] != u:
            v_parent[u] = v_parent[v_parent[u]]
            u = v_parent[u]
        return u

    def vunion(u: int, v: int) -> None:
        ru, rv = vfind(u), vfind(v)
        if ru != rv:
            v_parent[ru] = rv

    # Directed edges: horizontal H(x,y): (x,y)->(x+1,y); vertical V(x,y): (x,y)->(x,y+1)
    def hed(x: int, y: int) -> int:
        return vid(x, y)

    def ved(x: int, y: int) -> int:
        return M * M + vid(x, y)

    e_parent = list(range(2 * M * M))

    def efind(u: int) -> int:
        while e_parent[u] != u:
            e_parent[u] = e_parent[e_parent[u]]
            u = e_parent[u]
        return u

    def eunion(u: int, v: int) -> None:
        ru, rv = efind(u), efind(v)
        if ru != rv:
            e_parent[ru] = rv

    pairs: list[tuple[tuple[int, int], tuple[int, int]]] = []
    for x, y in squares:
        sx, sy = sigma(x, y)
        if (x, y) < (sx, sy):
            pairs.append(((x, y), (sx, sy)))
            for ix in (0, 1):
                for iy in (0, 1):
                    vunion(vid(x + ix, y + iy), vid(sx + ix, sy + iy))
            eunion(hed(x, y), hed(sx, sy))
            eunion(hed(x, y + 1), hed(sx, sy + 1))
            eunion(ved(x, y), ved(sx, sy))
            eunion(ved(x + 1, y), ved(sx + 1, sy))

    v_reps = sorted(set(vfind(u) for u in range(M * M)))
    e_reps = sorted(set(efind(u) for u in range(2 * M * M)))
    V, E, F = len(v_reps), len(e_reps), len(pairs)
    assert (V, E, F) == (8, 48, 72)

    vmap = {r: i for i, r in enumerate(v_reps)}
    emap = {r: i for i, r in enumerate(e_reps)}

    # 3. Build integer cellular boundary matrices d_1 (V x E) and d_2 (E x F)
    d1 = [[0] * E for _ in range(V)]
    for x, y in squares:
        h = hed(x, y)
        if efind(h) == h:
            col = emap[h]
            d1[vmap[vfind(vid(x + 1, y))]][col] += 1
            d1[vmap[vfind(vid(x, y))]][col] -= 1
        v = ved(x, y)
        if efind(v) == v:
            col = emap[v]
            d1[vmap[vfind(vid(x, y + 1))]][col] += 1
            d1[vmap[vfind(vid(x, y))]][col] -= 1

    d2 = [[0] * F for _ in range(E)]
    for col, ((x, y), _) in enumerate(pairs):
        d2[emap[efind(hed(x, y))]][col] += 1
        d2[emap[efind(ved(x + 1, y))]][col] += 1
        d2[emap[efind(hed(x, y + 1))]][col] -= 1
        d2[emap[efind(ved(x, y))]][col] -= 1

    # Verify chain complex identity d_1 * d_2 == 0 exactly
    for i in range(V):
        for j in range(F):
            s = sum(d1[i][k] * d2[k][j] for k in range(E))
            assert s == 0, f"(d1*d2)[{i},{j}] = {s} != 0"

    r1 = exact_rank_q(d1)
    r2 = exact_rank_q(d2)
    b0 = V - r1
    b1 = E - r1 - r2
    b2 = F - r2

    # Cross-check Euler characteristic chi = V - E + F = b0 - b1 + b2
    assert V - E + F == b0 - b1 + b2 == 32
    assert (b0, b1, b2) == (1, 10, 41)

    forni_claimed_lower = 2 + len(squares) // 2  # dim H_1(T^2) + #D / 2 = 74
    assert forni_claimed_lower == 74
    assert b1 < forni_claimed_lower

    print(f"[PASS] Quotient CW complex Sigma: V={V}, E={E}, F={F}, chi={V - E + F}")
    print(f"[PASS] Exact Q-homology: rank(d1)={r1}, rank(d2)={r2} => (b0, b1, b2) = ({b0}, {b1}, {b2})")
    print(f"[PASS] Forni Lemma 5.9 (lemma:Betti_bound) claims b1 >= {forni_claimed_lower}, refuted by b1 = {b1} (deficit {forni_claimed_lower - b1}).")
    print("ALL PC-1142 CHECKS PASSED.")


if __name__ == "__main__":
    main()
