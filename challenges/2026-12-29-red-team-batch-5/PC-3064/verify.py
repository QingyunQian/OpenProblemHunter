#!/usr/bin/env python3
"""Independent verification for PC-3064 challenge:
1. Proves (k=3, d=2) has zero nontrivial local dipole-conserving moves,
   so every configuration is a 1D frozen Krylov sector (D_max == 1 for all L, N, X).
2. Verifies the filling-driven transition domain (d - 1) * (k - 2) > 2
   and shows (d, k) = (2, 3) has nu_c = 1 > (d-1)/2 = 1/2, while
   (2, 4) and (3, 3) sit at nu_c = (d-1)/2 (no weakly fragmented phase).
"""
from itertools import product


def allowed_local_moves(k: int, d: int):
    """Return all nonzero pairs (u, v) of length-k occupation vectors in {0..d-1}^k
    preserving total particle number N and dipole moment X."""
    moves = []
    states = list(product(range(d), repeat=k))
    by_nx = {}
    for s in states:
        n = sum(s)
        x = sum(i * val for i, val in enumerate(s))
        by_nx.setdefault((n, x), []).append(s)
    for group in by_nx.values():
        if len(group) > 1:
            for u in group:
                for v in group:
                    if u != v:
                        moves.append((u, v))
    return moves


def max_krylov_sector_dim(L: int, k: int, d: int):
    """Exact BFS over all configurations in {0..d-1}^L using range-k moves."""
    moves = allowed_local_moves(k, d)
    if not moves:
        return 1, d**L, d**L  # D_max, total_configs, num_sectors
    adj_local = {}
    for u, v in moves:
        adj_local.setdefault(u, []).append(v)
    seen = set()
    d_max = 0
    n_sectors = 0
    for s in product(range(d), repeat=L):
        if s in seen:
            continue
        n_sectors += 1
        stack = [s]
        seen.add(s)
        size = 0
        while stack:
            cur = stack.pop()
            size += 1
            for i in range(L - k + 1):
                blk = cur[i : i + k]
                for nxt_blk in adj_local.get(blk, ()):
                    nxt = cur[:i] + nxt_blk + cur[i + k :]
                    if nxt not in seen:
                        seen.add(nxt)
                        stack.append(nxt)
        if size > d_max:
            d_max = size
    return d_max, d**L, n_sectors


def main():
    # 1. Local 3-site dipole-conserving moves for k=3, d=2
    moves_3_2 = allowed_local_moves(k=3, d=2)
    assert len(moves_3_2) == 0, f"Expected 0 moves for (k=3, d=2), got {len(moves_3_2)}"
    print(f"[PASS] (k=3, d=2): {len(moves_3_2)} nontrivial local moves (identically frozen).")

    # Verify algebraically: dn0 + dn1 + dn2 = 0 and dn1 + 2*dn2 = 0 => dn1 = -2*dn2
    for u, v in product(product((0, 1), repeat=3), repeat=2):
        if u == v:
            continue
        dn = [v[i] - u[i] for i in range(3)]
        if sum(dn) == 0 and sum(i * dn[i] for i in range(3)) == 0:
            raise AssertionError(f"Unexpected move {u} -> {v}")

    # 2. Exact enumeration for L = 3..10 at (k=3, d=2): D_max == 1 identically
    for L in range(3, 11):
        d_max, total, n_sec = max_krylov_sector_dim(L, k=3, d=2)
        assert d_max == 1 and n_sec == total
    print("[PASS] (k=3, d=2), L=3..10: D_max = 1 for every (N, X) sector; all 2^L states frozen.")

    # 3. Contrast with smallest nontrivial cases (k=4, d=2) and (k=3, d=3)
    moves_4_2 = allowed_local_moves(k=4, d=2)
    moves_3_3 = allowed_local_moves(k=3, d=3)
    assert len(moves_4_2) == 2  # 0110 <-> 1001
    assert len(moves_3_3) == 8  # {0,1}x{2}x{0,1} <-> {1,2}x{0}x{1,2}
    print(f"[PASS] Smallest active models: (k=4, d=2) has {len(moves_4_2)} directed moves; (k=3, d=3) has {len(moves_3_3)} directed moves.")

    # 4. Phase-transition existence threshold: nu_c = 1/(k-2) < (d-1)/2 <=> (d-1)*(k-2) > 2
    for d in range(2, 6):
        for k in range(3, 7):
            nu_c = 1.0 / (k - 2)
            nu_half = (d - 1) / 2.0
            has_weak_phase = (d - 1) * (k - 2) > 2
            assert has_weak_phase == (nu_c < nu_half - 1e-12)
    assert not ((2 - 1) * (3 - 2) > 2)  # (d=2, k=3): completely frozen, nu_c = 1 > 1/2
    assert not ((2 - 1) * (4 - 2) > 2)  # (d=2, k=4): nu_c = 1/2 = (d-1)/2, always strongly fragmented
    assert not ((3 - 1) * (3 - 2) > 2)  # (d=3, k=3): nu_c = 1 = (d-1)/2, always strongly fragmented
    assert (2 - 1) * (5 - 2) > 2        # (d=2, k=5): nu_c = 1/3 < 1/2, genuine transition
    assert (3 - 1) * (4 - 2) > 2        # (d=3, k=4): nu_c = 1/2 < 1, genuine transition
    print("[PASS] Transition existence condition (d-1)(k-2) > 2 verified; (2,3) is frozen and (2,4),(3,3) have no weak phase.")


if __name__ == "__main__":
    main()
