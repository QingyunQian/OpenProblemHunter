"""Type-I graph policies, component potentials and binary assembly tree."""
from fractions import Fraction
import argparse
import json
import sys
import time


# === Graph representation (list of bitmasks) and exact Type-I operations ===

def edges_to_adj(n: int, edges: list[list[int]] | list[tuple[int, int]]) -> list[int]:
    adj = [0] * n
    for u, v in edges:
        assert 0 <= u < v < n, f"Invalid edge ({u}, {v}) for n={n}"
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    return adj


def adj_to_edges(adj: list[int]) -> list[list[int]]:
    n = len(adj)
    return [[u, v] for u in range(n) for v in range(u + 1, n) if (adj[u] >> v) & 1]


def grid_edges(w: int, h: int) -> tuple[int, list[list[int]]]:
    n = w * h
    edges = []
    for y in range(h):
        for x in range(w):
            u = y * w + x
            if x + 1 < w:
                edges.append([u, u + 1])
            if y + 1 < h:
                edges.append([u, u + w])
    edges.sort()
    return n, edges


def path_edges(n: int) -> tuple[int, list[list[int]]]:
    return n, [[i, i + 1] for i in range(n - 1)]


def apply_bell(adj: list[int]) -> list[int]:
    n = len(adj)
    out = list(adj) + [1 << (n + 1), 1 << n]
    return out


def apply_lc(adj: list[int], v: int) -> list[int]:
    n = len(adj)
    assert 0 <= v < n
    nb = adj[v]
    out = list(adj)
    for u in range(n):
        if (nb >> u) & 1:
            out[u] ^= nb ^ (1 << u)
    return out


def apply_keep(adj: list[int], keep: list[int]) -> list[int]:
    n = len(adj)
    assert len(set(keep)) == len(keep) and all(0 <= v < n for v in keep)
    m = len(keep)
    out = [0] * m
    for new_i, old_i in enumerate(keep):
        row = adj[old_i]
        mask = 0
        for new_j, old_j in enumerate(keep):
            if (row >> old_j) & 1:
                mask |= 1 << new_j
        out[new_i] = mask
    return out


def apply_type1_fusion(adj: list[int], u: int, v: int) -> tuple[list[int], list[int]]:
    """Return (success_adj, failure_adj) after compacting surviving vertices in increasing old index."""
    n = len(adj)
    assert 0 <= u < n and 0 <= v < n and u != v
    # Success: v removed; u gets symmetric difference (N(u) ^ N(v)) \ {u, v}
    succ_full = list(adj)
    new_nu = (adj[u] ^ adj[v]) & ~((1 << u) | (1 << v))
    succ_full[u] = new_nu
    for w in range(n):
        if w == u or w == v:
            continue
        if (new_nu >> w) & 1:
            succ_full[w] |= 1 << u
        else:
            succ_full[w] &= ~(1 << u)
    succ_keep = [w for w in range(n) if w != v]
    succ_adj = apply_keep(succ_full, succ_keep)

    # Failure: both u and v removed (induced subgraph on remaining vertices)
    fail_keep = [w for w in range(n) if w != u and w != v]
    fail_adj = apply_keep(adj, fail_keep)
    return succ_adj, fail_adj


def solve_exact_linear(A: list[list[Fraction]], b: list[Fraction]) -> list[Fraction]:
    m = len(A)
    M = [[Fraction(A[r][c]) for c in range(m)] + [Fraction(b[r])] for r in range(m)]
    for col in range(m):
        piv = next((r for r in range(col, m) if M[r][col] != 0), None)
        if piv is None:
            raise ValueError("Singular Markov balance system (policy has non-halting closed class)")
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [v / pv for v in M[col]]
        for r in range(m):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [M[r][k] - fac * M[col][k] for k in range(m + 1)]
    return [M[r][m] for r in range(m)]


def verify_policy(policy: dict, target_n: int, target_edges: list[list[int]]) -> dict:
    """Exactly verify a finite-state adaptive Type-I fusion policy and compute exact rational (E, F, peak_live)."""
    states = policy.get("states")
    if not isinstance(states, list) or len(states) == 0:
        return {"ok": False, "reason": "states must be a nonempty list"}
    S = len(states)
    target_adj = edges_to_adj(target_n, target_edges)

    snaps: list[list[int]] = []
    for idx, st in enumerate(states):
        n = st["n"]
        edges = st["edges"]
        if idx == 0 and (n != 0 or edges != []):
            return {"ok": False, "reason": "State 0 must be empty (n=0, edges=[])"}
        snaps.append(edges_to_adj(n, edges))

    peak_live = 0
    costs: list[int] = []
    transitions: list[tuple[int, int] | None] = []
    for idx, st in enumerate(states):
        adj = list(snaps[idx])
        peak_live = max(peak_live, len(adj))
        c_i = 0
        for op in st["ops"]:
            kind = op[0]
            if kind == "B":
                adj = apply_bell(adj)
                c_i += 2
            elif kind == "LC":
                adj = apply_lc(adj, op[1])
            elif kind == "KEEP":
                adj = apply_keep(adj, op[1])
            else:
                return {"ok": False, "reason": f"Unknown op {op!r} in state {idx}"}
            peak_live = max(peak_live, len(adj))
        costs.append(c_i)

        if "output" in st:
            perm = st["output"]
            if sorted(perm) != list(range(target_n)) or len(adj) != target_n:
                return {"ok": False, "reason": f"Terminal state {idx} bad output map"}
            out_adj = apply_keep(adj, perm)
            if out_adj != target_adj:
                return {"ok": False, "reason": f"Terminal state {idx} does not match target graph"}
            transitions.append(None)
        else:
            u, v = st["fuse"]
            s_adj, f_adj = apply_type1_fusion(adj, u, v)
            s_to, s_keep = st["on_success"]["to"], st["on_success"]["keep"]
            f_to, f_keep = st["on_failure"]["to"], st["on_failure"]["keep"]
            if apply_keep(s_adj, s_keep) != snaps[s_to]:
                return {"ok": False, "reason": f"State {idx} success snapshot mismatch -> state {s_to}"}
            if apply_keep(f_adj, f_keep) != snaps[f_to]:
                return {"ok": False, "reason": f"State {idx} failure snapshot mismatch -> state {f_to}"}
            transitions.append((s_to, f_to))

    # Reachability from 0 and reverse reachability to terminal states
    reach = {0}
    stack = [0]
    while stack:
        cur = stack.pop()
        tr = transitions[cur]
        if tr is not None:
            for nxt in tr:
                if nxt not in reach:
                    reach.add(nxt)
                    stack.append(nxt)
    if len(reach) != S:
        return {"ok": False, "reason": f"Unreachable states: {sorted(set(range(S)) - reach)}"}

    rev = {i for i, tr in enumerate(transitions) if tr is None}
    changed = True
    while changed:
        changed = False
        for i, tr in enumerate(transitions):
            if i not in rev and tr is not None and (tr[0] in rev or tr[1] in rev):
                rev.add(i)
                changed = True
    if len(rev) != S:
        return {"ok": False, "reason": f"States with no path to terminal: {sorted(set(range(S)) - rev)}"}

    # Exact rational Markov balance systems:
    # (I - P) E = c,   (I - P) F = f_step
    A_mat = [[Fraction(0)] * S for _ in range(S)]
    b_E = [Fraction(costs[i]) for i in range(S)]
    b_F = [Fraction(0 if transitions[i] is None else 1) for i in range(S)]
    for i in range(S):
        A_mat[i][i] += Fraction(1)
        tr = transitions[i]
        if tr is not None:
            A_mat[i][tr[0]] -= Fraction(1, 2)
            A_mat[i][tr[1]] -= Fraction(1, 2)

    E_vec = solve_exact_linear(A_mat, b_E)
    F_vec = solve_exact_linear(A_mat, b_F)

    # Independently recheck every balance equation
    for i in range(S):
        tr = transitions[i]
        if tr is None:
            assert E_vec[i] == Fraction(costs[i]) and F_vec[i] == Fraction(0)
        else:
            assert E_vec[i] == Fraction(costs[i]) + (E_vec[tr[0]] + E_vec[tr[1]]) / 2
            assert F_vec[i] == Fraction(1) + (F_vec[tr[0]] + F_vec[tr[1]]) / 2

    return {"ok": True, "photons": E_vec[0], "fusions": F_vec[0], "peak_live": peak_live, "states": S}


def verify_stabilizer_type1_rule() -> None:
    """Independently check the Type-I Kraus operator K_+ = (|0><00| + |1><11|)/sqrt(2)
    on exact 2^n complex state vectors for a 4-qubit graph with a common neighbor,
    confirming common-neighbor cancellation (symmetric difference)."""
    # Graph on 4 vertices: triangle (0,1,2) plus edge (1,3). Fuse u=0, v=1.
    # N(0) = {1, 2}, N(1) = {0, 2, 3}. Common neighbor is 2!
    # Symmetric difference (N(0) ^ N(1)) \ {0, 1} = {3}, so 2 must become ISOLATED!
    adj = edges_to_adj(4, [[0, 1], [0, 2], [1, 2], [1, 3]])
    # Build exact 16-entry graph state |G> (unnormalized integer amplitudes +-1)
    psi = [1] * 16
    for mask in range(16):
        phase = 0
        for u in range(4):
            if (mask >> u) & 1:
                for v in range(u + 1, 4):
                    if ((mask >> v) & 1) and ((adj[u] >> v) & 1):
                        phase ^= 1
        if phase:
            psi[mask] = -1

    # Apply K_+ = (|0><00| + |1><11|)/sqrt(2) on (u=0, v=1) -> surviving qubits (0, 2, 3) (8 entries)
    # Note: an edge (0,1) produces a known Z correction on qubit 0 in Browne-Rudolph's formula!
    out_plus = [0] * 8
    for out_mask in range(8):
        b0 = (out_mask >> 0) & 1
        b2 = (out_mask >> 1) & 1
        b3 = (out_mask >> 2) & 1
        in_mask = (b0 << 0) | (b0 << 1) | (b2 << 2) | (b3 << 3)
        # Apply Z correction on surviving qubit 0 because (0,1) was an edge: (-1)^b0
        out_plus[out_mask] = ((-1) ** b0) * psi[in_mask]

    # Compare against expected graph state on compacted vertices (0, 2, 3) -> edge only between 0 and 3 (indices 0 and 2)
    succ_adj, fail_adj = apply_type1_fusion(adj, 0, 1)
    assert adj_to_edges(succ_adj) == [[0, 2]], f"Expected common neighbor to cancel, got {adj_to_edges(succ_adj)}"
    assert adj_to_edges(fail_adj) == [], f"Expected failure induced graph empty, got {adj_to_edges(fail_adj)}"
    expected = [1] * 8
    for mask in range(8):
        if ((mask >> 0) & 1) and ((mask >> 2) & 1):
            expected[mask] = -1
    assert out_plus == expected, "State-vector Type-I Kraus projection mismatch!"

    # Failure branch: project (u=0, v=1) onto |01> (leaves induced graph on {2,3}, modulo Z on neighbors of 1)
    out_fail = [0] * 4
    for out_mask in range(4):
        b2 = (out_mask >> 0) & 1
        b3 = (out_mask >> 1) & 1
        in_mask = (0 << 0) | (1 << 1) | (b2 << 2) | (b3 << 3)
        # Known Z correction on neighbors of v=1 (vertices 2 and 3)
        out_fail[out_mask] = ((-1) ** (b2 ^ b3)) * psi[in_mask]
    assert out_fail == [1, 1, 1, 1], "Failure Kraus projection mismatch!"
    print("[OK] State-vector Kraus verification of Type-I fusion (common-neighbor cancellation + failure deletion)")


def verify_supermartingale_potential(label: str, w: list[Fraction], step_cost: Fraction, target_N: int) -> None:
    """Certify a component-size supermartingale potential w[0..target_N]."""
    assert len(w) == target_N + 1
    assert w[0] == 0 and w[1] == 0
    if step_cost == 0:
        assert w[2] == 2  # Photon potential: Bell pair adds 2 photons
    else:
        assert w[2] == 0  # Fusion-attempt potential: Bell pair costs 0 fusions
    for k in range(1, target_N + 1):
        assert w[k] >= w[k - 1], f"{label}: monotonicity failed at {k}"
    for a in range(2, target_N):
        for b in range(a, target_N + 1 - a):
            assert w[a] + w[b] <= w[a + b], f"{label}: superadditivity failed at ({a},{b})"
    for a in range(2, target_N):
        for b in range(a, target_N):
            lhs = w[min(target_N, a + b - 1)] + w[a - 1] + w[b - 1]
            rhs = 2 * (w[a] + w[b] + step_cost)
            assert lhs <= rhs, f"{label}: fusion drift failed at ({a},{b}): {lhs} > {rhs}"
    print(f"[OK] Supermartingale potential certified ({label}): lower bound >= {w[target_N]} ({float(w[target_N]):.4f})")


def verify_universal_linear_potential() -> None:
    """Certify w(n) = (0,0,2,8,17) for n<=4 and w(n) = 12*n - 32 for ALL n >= 5."""
    def w(n: int) -> int:
        return [0, 0, 2, 8, 17][n] if n <= 4 else 12 * n - 32

    # Check all finite pairs a, b in 2..20 directly (covers all boundary transitions involving <=5)
    for a in range(2, 21):
        assert w(a) >= w(a - 1)
        for b in range(a, 21):
            assert w(a) + w(b) <= w(a + b)
            assert w(a + b - 1) + w(a - 1) + w(b - 1) <= 2 * (w(a) + w(b))
    # Algebraic closure for all a >= 6, b >= 6 (already in linear regime for a, b, a-1, b-1, a+b-1):
    # LHS = 12(a+b-1)-32 + 12(a-1)-32 + 12(b-1)-32 = 24(a+b) - 132
    # RHS = 2*(12a-32 + 12b-32) = 24(a+b) - 128  (slack = +4 > 0 identically!)
    # Superadditivity for a, b >= 5: (12a-32)+(12b-32) = 12(a+b)-64 < 12(a+b)-32.
    # For a in {2,3,4,5}, b >= 6: verified algebraically because coeff of b is 24 on both sides and constant slack >= 0.
    for a in (2, 3, 4, 5):
        const_lhs = (12 * (a - 1) - 32) + w(a - 1) + (-12 - 32)
        const_rhs = 2 * (w(a) - 32)
        assert const_lhs <= const_rhs, f"Linear tail failed at a={a}"
    print("[OK] Universal linear supermartingale potential certified: E*(G) >= 12*N - 32 for ALL connected N-photon graphs (N >= 5)")


def verify_naive_grid4x4_baselines() -> None:
    """Exact all-restart expectation for the 4x4 grid."""
    N, edges = grid_edges(4, 4)
    # Track which vertices are already in the growing single cluster (lexicographic edge order)
    # First edge uses 1 Bell pair (cost 2, 0 fusions). Each new edge adds 1 Bell pair (cost 2):
    #   - 1 endpoint in cluster, 1 new -> 1 fusion (cost 2 before that fusion)
    #   - both endpoints already in cluster -> 2 fusions (cost 2 before first, 0 before second)
    # Note: first vertex enters with edge 0; check exact c_i sequence!
    in_cluster = {edges[0][0], edges[0][1]}
    step_costs = []
    # First edge's Bell pair is charged before the first fusion
    pending = 2
    for u, v in edges[1:]:
        in_u, in_v = u in in_cluster, v in in_cluster
        assert in_u or in_v, "Edge order must keep single connected cluster"
        if in_u and in_v:
            step_costs.append(pending + 2)
            step_costs.append(0)
        else:
            step_costs.append(pending + 2)
            in_cluster.add(u)
            in_cluster.add(v)
        pending = 0
    J = len(step_costs)
    assert J == 2 * len(edges) - N == 32
    # Restart policy: E_0 = sum_{i=0}^{J-1} c_i * 2^{J - i}
    e_restart = sum(c * (1 << (J - i)) for i, c in enumerate(step_costs))
    assert e_restart == 25693182888
    print("Exact all-restart upper bound", e_restart)
    assert grid_certificate()==84992

# Build row fragments, fuse all shared labels, restart only the affected subtree.
def grid_certificate():
    from functools import lru_cache
    N,edges=grid_edges(4,4)
    @lru_cache(None)
    def verts(group):
        return frozenset(q for i in group for q in edges[i])
    @lru_cache(None)
    def solve(g):
        if len(g)==1:
            return 2,g
        best=None
        for m in range(1,1<<(len(g)-1)):
            a=tuple(x for j,x in enumerate(g) if m>>j&1)
            b=tuple(x for x in g if x not in a)
            c,t=solve(a)
            d,u=solve(b)
            cost=(c+d)<<len(verts(a)&verts(b))
            if best is None or cost<best[0]:
                best=cost,(t,u)
        return best
    def replay(t):
        if len(t)==1:
            return 2,edges[t[0]],apply_bell([])
        A,left,la=replay(t[0])
        B,right,ra=replay(t[1])
        s=sorted(set(left)&set(right))
        labels=left+right
        adj=la+[a<<len(left) for a in ra]
        for v in s:
            u,w=[j for j,q in enumerate(labels) if q==v]
            adj,_=apply_type1_fusion(adj,u,w)
            labels.pop(w)
        return (A+B)<<len(s),labels,adj
    rows=[tuple(j for j,(u,v) in enumerate(edges) if u//4==r) for r in range(4)]
    a,b,c,d=[solve(g)[1] for g in rows]
    cost,labels,adj=replay(((a,b),(c,d)))
    assert sorted(labels)==list(range(N))
    assert apply_keep(adj,[labels.index(i) for i in range(N)])==edges_to_adj(N,edges)
    print("Row costs", [solve(g)[0] for g in rows], "4x4 restart tree", cost, "ratio",Fraction(cost*12,2021))
    print("Bell edge indices in binary assembly tree",((a,b),(c,d)))
    assert Fraction(1,1)-Fraction(1,2)**3==Fraction(7,8)
    assert Fraction(7,8)**2>Fraction(3,4)
    return cost


def run_calibration() -> None:
    t0 = time.time()
    print("=== Calibration Suite: Minimum Type-I Fusion Photon Cost for 2D Cluster States ===")

    # 1. State-vector Kraus rule verification
    verify_stabilizer_type1_rule()

    # 2. Exact policy verification for P_2, P_3, and Browne-Rudolph 5-state recycling P_5
    pol_p2 = {"states": [{"n": 0, "edges": [], "ops": [["B"]], "output": [0, 1]}]}
    r2 = verify_policy(pol_p2, *path_edges(2))
    assert r2["ok"] and (r2["photons"], r2["fusions"], r2["peak_live"]) == (Fraction(2), Fraction(0), 2)

    pol_p3 = {
        "states": [
            {
                "n": 0, "edges": [], "ops": [["B"], ["B"]], "fuse": [1, 2],
                "on_success": {"to": 1, "keep": [0, 1, 2]},
                "on_failure": {"to": 0, "keep": []},
            },
            {"n": 3, "edges": [[0, 1], [1, 2]], "ops": [], "output": [0, 1, 2]},
        ]
    }
    r3 = verify_policy(pol_p3, *path_edges(3))
    assert r3["ok"] and (r3["photons"], r3["fusions"], r3["peak_live"]) == (Fraction(8), Fraction(2), 4)

    # Browne-Rudolph 5-photon recycling policy:
    # State 0 (empty): make two Bell pairs, fuse -> succ: state 1 (P_3); fail: state 0 (empty)
    # State 1 (P_3): keep P_3 (0-1-2), add two Bell pairs (3-4, 5-6), fuse (4, 5) ->
    #   succ: state 2 (P_3 + P_3 = 0-1-2, 3-4-5); fail: state 1 (keep P_3 = 0-1-2)
    # State 2 (P_3 + P_3): fuse end 2 with end 3 ->
    #   succ: state 4 (P_5 = 0-1-2-3-4); fail: leaves two Bell pairs (0-1, 4-5) -> state 3 (two Bell pairs)
    # State 3 (two Bell pairs 0-1, 2-3): fuse (1, 2) ->
    #   succ: state 1 (P_3); fail: state 0 (empty)
    # State 4 (P_5): terminal!
    pol_p5 = {
        "states": [
            {
                "n": 0, "edges": [], "ops": [["B"], ["B"]], "fuse": [1, 2],
                "on_success": {"to": 1, "keep": [0, 1, 2]},
                "on_failure": {"to": 0, "keep": []},
            },
            {
                "n": 3, "edges": [[0, 1], [1, 2]], "ops": [["B"], ["B"]], "fuse": [4, 5],
                "on_success": {"to": 2, "keep": [0, 1, 2, 3, 4, 5]},
                "on_failure": {"to": 1, "keep": [0, 1, 2]},
            },
            {
                "n": 6, "edges": [[0, 1], [1, 2], [3, 4], [4, 5]], "ops": [], "fuse": [2, 3],
                "on_success": {"to": 4, "keep": [0, 1, 2, 3, 4]},
                "on_failure": {"to": 3, "keep": [0, 1, 2, 3]},
            },
            {
                "n": 4, "edges": [[0, 1], [2, 3]], "ops": [], "fuse": [1, 2],
                "on_success": {"to": 1, "keep": [0, 1, 2]},
                "on_failure": {"to": 0, "keep": []},
            },
            {"n": 5, "edges": [[0, 1], [1, 2], [2, 3], [3, 4]], "ops": [], "output": [0, 1, 2, 3, 4]},
        ]
    }
    r5 = verify_policy(pol_p5, *path_edges(5))
    assert r5["ok"] and (r5["photons"], r5["fusions"], r5["peak_live"]) == (Fraction(28), Fraction(10), 7)
    print(
        f"[OK] Exact Browne-Rudolph policies verified: P_2=(2,0,2), P_3=(8,2,4), "
        f"P_5=({r5['photons']},{r5['fusions']},{r5['peak_live']})"
    )

    # Negative control: broken transition snapshot rejected
    bad_pol = json.loads(json.dumps(pol_p3))
    bad_pol["states"][1]["edges"] = [[0, 1], [0, 2], [1, 2]]
    rb = verify_policy(bad_pol, *path_edges(3))
    assert not rb["ok"]
    print(f"[OK] Negative control rejected cleanly ({rb['reason']})")

    # 3. Naive edge-by-edge baselines on 4x4 grid
    verify_naive_grid4x4_baselines()

    # 4. Exact rational supermartingale potential-function lower bounds
    verify_supermartingale_potential(
        "P_5 photons", [Fraction(x) for x in (0, 0, 2, 8, 17, 28)], Fraction(0), 5
    )
    verify_supermartingale_potential(
        "P_5 fusions", [Fraction(x) for x in (0, 0, 0, 2, 5, 10)], Fraction(1), 5
    )
    w16 = [
        Fraction(0), Fraction(0), Fraction(2), Fraction(8),
        Fraction(205, 12), Fraction(28), Fraction(479, 12), Fraction(157, 3),
        Fraction(781, 12), Fraction(467, 6), Fraction(363, 4), Fraction(311, 3),
        Fraction(1399, 12), Fraction(1553, 12), Fraction(1703, 12), Fraction(919, 6),
        Fraction(2021, 12),
    ]
    verify_supermartingale_potential("4x4 grid (N=16) photons", w16, Fraction(0), 16)
    verify_universal_linear_potential()

    print(f"Elapsed: {time.time() - t0:.2f}s")
    print("ALL CHECKS PASSED")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check-json", type=str, default=None, help="Path to adaptive policy JSON")
    ap.add_argument("--target", type=str, default="grid4x4", choices=["path2", "path3", "path5", "grid4x4", "grid5x5", "grid5x8"])
    args = ap.parse_args()
    if args.check_json:
        tmap = {
            "path2": path_edges(2),
            "path3": path_edges(3),
            "path5": path_edges(5),
            "grid4x4": grid_edges(4, 4),
            "grid5x5": grid_edges(5, 5),
            "grid5x8": grid_edges(5, 8),
        }
        pol = json.load(open(args.check_json, encoding="utf-8"))
        res = verify_policy(pol, *tmap[args.target])
        if res["ok"]:
            res["photons"] = str(res["photons"])
            res["fusions"] = str(res["fusions"])
        print(json.dumps(res, indent=2))
        sys.exit(0 if res["ok"] else 1)
    run_calibration()


if __name__ == "__main__":
    main()
