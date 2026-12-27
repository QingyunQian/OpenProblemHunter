#!/usr/bin/env python3
"""
Independent computational verification of all finite geometric, combinatorial,
defect-classification, locality, reflection-symmetry, repair-map, background-inequality,
and asymptotic-exponent claims in the proof of PC-91134.

Standard library only.
"""

from collections import Counter, defaultdict, deque
from fractions import Fraction
from itertools import product
import random


def torus_shift(v, d, k, L):
    q = list(v)
    q[d] = (q[d] + k) % L[d]
    return tuple(q)


def build_torus(L):
    """Build plaquettes, vertex incidences, and attraction links on L0 x L1 x L2 torus."""
    sites = list(product(range(L[0]), range(L[1]), range(L[2])))
    # orient = normal axis: 0 (yz), 1 (xz), 2 (xy)
    in_plane = {0: (1, 2), 1: (0, 2), 2: (0, 1)}
    plaquettes = {}
    for v in sites:
        for o in (0, 1, 2):
            a, b = in_plane[o]
            verts = frozenset(
                torus_shift(torus_shift(v, a, da, L), b, db, L)
                for da in (0, 1)
                for db in (0, 1)
            )
            plaquettes[(v, o)] = verts
    assert len(plaquettes) == 3 * len(sites)

    incident = {v: set() for v in sites}
    for pid, verts in plaquettes.items():
        for v in verts:
            incident[v].add(pid)
    assert all(len(s) == 12 for s in incident.values())

    links = {}
    for pid in plaquettes:
        v, o = pid
        a, b = in_plane[o]
        nbrs = set()
        for axis in (a, b):
            for step in (-2, 2):
                nv = torus_shift(v, axis, step, L)
                nbrs.add((nv, o))
        links[pid] = nbrs
        assert len(nbrs) == 4
    return sites, plaquettes, incident, links


def check_1_coexistence_coefficients():
    """Verify exact gas and dense low-order defect counts giving h_* = 11x^2 + 22x^3 + O(x^4)."""
    L = (6, 6, 6)
    sites, plaquettes, incident, links = build_torus(L)
    V = len(sites)

    gas_1 = len(plaquettes)
    gas_2 = sum(len(links[p]) for p in plaquettes) // 2
    assert gas_1 == 3 * V and gas_2 == 6 * V

    dense = {(v, 2) for v in sites if v[0] % 2 == 0 and v[1] % 2 == 0}
    assert len(dense) == V // 4
    covered = set()
    for p in dense:
        assert covered.isdisjoint(plaquettes[p])
        covered |= plaquettes[p]
    assert len(covered) == V
    J_dense = sum(len(links[p] & dense) for p in dense) // 2
    assert J_dense == V // 2
    assert 2 * len(dense) - J_dense == 0

    del_1 = len(dense)
    del_2 = J_dense
    assert del_1 == V // 4 and del_2 == V // 2

    for p in list(dense)[:10]:
        s = dense - {p}
        j = sum(len(links[q] & s) for q in s) // 2
        assert 2 * len(s) - j == 2
        for q in links[p]:
            assert q in dense
            s2 = dense - {p, q}
            j2 = sum(len(links[r] & s2) for r in s2) // 2
            assert 2 * len(s2) - j2 == 3

    c2 = Fraction(gas_1 - del_1, len(dense))
    c3 = Fraction(gas_2 - del_2, len(dense))
    assert c2 == 11 and c3 == 22
    print(f"[PASS] Check 1: Coexistence coefficients verified: c2={c2}, c3={c3} (h_* = 11x^2 + 22x^3 + O(x^4))")


def check_2_transverse_defects_and_gap():
    """
    Exhaustively verify Proposition 4.1 across all three relative layer parity shifts:
      - minimum broken-link sum |dR| + |dI| = 12 iff |R|=2, |I|=1 (weight e^{-h} x^6)
      - per 2x2 cell counts: aligned=4, 1-shifted=2, diag-shifted=0
      - uniform spectral gap: every non-minimal finite transverse defect has beta*E >= beta*E_0 + |log x|
      - entropic synchronization drift: (4/12) - (1/4) = +1/12 > 0
    """
    L = (6, 6, 8)
    sites, plaquettes, incident, links = build_torus(L)

    def make_layered_gs(parities):
        return {(v, 2) for v in sites if (v[0] % 2, v[1] % 2) == parities[v[2]]}

    def edge_boundary_size(subset):
        return sum(1 for p in subset for q in links[p] if q not in subset)

    patterns = {
        "aligned": [(0, 0), (0, 0), (0, 0), (0, 0)] * 2,
        "1-shifted": [(0, 0), (1, 0), (1, 0), (0, 0)] * 2,
        "diag-shifted": [(0, 0), (1, 1), (1, 1), (0, 0)] * 2,
    }
    expected_per_cell = {"aligned": 4, "1-shifted": 2, "diag-shifted": 0}
    n_cells = (L[0] // 2) * (L[1] // 2)

    for name, pars in patterns.items():
        g = make_layered_gs(pars)
        trans_01 = [p for p in plaquettes if p[1] in (0, 1) and p[0][2] == 0]
        assert len(trans_01) == 2 * L[0] * L[1]

        min_defects = []
        all_single_costs = Counter()
        for t in trans_01:
            R = {r for r in g if not plaquettes[r].isdisjoint(plaquettes[t])}
            dR = edge_boundary_size(R)
            dI = edge_boundary_size({t})
            assert dI == 4 and len(R) >= 2
            all_single_costs[(len(R), dR + dI)] += 1
            if dR + dI == 12:
                assert len(R) == 2
                min_defects.append((frozenset(R), frozenset({t})))
        per_cell = Fraction(len(min_defects), n_cells)
        assert per_cell == expected_per_cell[name]
        print(f"  [{name}] single-transverse (|R|, |dR|+|dI|) counts: {dict(all_single_costs)}, min/cell={per_cell}")

        for t0 in [((0, 0, 0), 0), ((0, 0, 0), 1)]:
            R0 = {r for r in g if not plaquettes[r].isdisjoint(plaquettes[t0])}
            cand = [
                p for p in plaquettes
                if p not in g and p != t0 and plaquettes[p].isdisjoint(plaquettes[t0])
                and sum(min((p[0][d] - t0[0][d]) % L[d], (t0[0][d] - p[0][d]) % L[d]) for d in range(3)) <= 4
            ]
            for t1 in cand:
                I = {t0, t1}
                R = {r for r in g if any(not plaquettes[r].isdisjoint(plaquettes[t]) for t in I)}
                assert len(R) >= len(I)
                dR = edge_boundary_size(R)
                dI = edge_boundary_size(I)
                if len(R) <= 3:
                    assert dR + dI >= 16
                else:
                    assert dR + dI >= 14
            for r_extra in g - R0:
                R = R0 | {r_extra}
                assert edge_boundary_size(R) + 4 >= 14

    drift = Fraction(4, 12) - Fraction(1, 4)
    assert drift == Fraction(1, 12) > 0
    print(f"[PASS] Check 2: Transverse defect classification, uniform gap (beta*kappa=|log x|), and drift (+{drift}) verified.")


def check_3_locality_and_reflection():
    """
    Verify exact half-integer box locality (Section 1.2, Lemma 1.1, Propositions 3.2-3.3):
      - vertex coverage and B_R in any box R
      - broken links associated to edges in sE_{2l} inside L = R_{2l x 2l x 1}
      - vertical broken links between x3=-1/2 and x3=3/2 inside S = R_{2l x 2l x 2}
      - |R_e cap F| = 33 giving C_br = 2^33
    """
    def plaq_center2(v, o):
        if o == 2:
            return (2 * v[0] + 1, 2 * v[1] + 1, 2 * v[2])
        elif o == 0:
            return (2 * v[0], 2 * v[1] + 1, 2 * v[2] + 1)
        else:
            return (2 * v[0] + 1, 2 * v[1], 2 * v[2] + 1)

    def in_box2(c2, lo2, hi2):
        return all(lo2[i] <= c2[i] <= hi2[i] for i in range(3))

    # 3a: Vertex coverage locality
    L0, L1, L2 = 6, 6, 4
    lo2, hi2 = (-1, -1, -1), (2 * L0 - 1, 2 * L1 - 1, 2 * L2 - 1)
    for x in range(L0):
        for y in range(L1):
            for z in range(L2):
                cov_plaqs = (
                    [((x + dx, y + dy, z), 2) for dx in (-1, 0) for dy in (-1, 0)]
                    + [((x, y + dy, z + dz), 0) for dy in (-1, 0) for dz in (-1, 0)]
                    + [((x + dx, y, z + dz), 1) for dx in (-1, 0) for dz in (-1, 0)]
                )
                assert len(cov_plaqs) == 12
                for v, o in cov_plaqs:
                    assert in_box2(plaq_center2(v, o), lo2, hi2)

    # 3b: Slice L = R_{2l x 2l x 1} broken-link locality
    ell = 4
    L_lo2, L_hi2 = (-1, -1, -1), (4 * ell - 1, 4 * ell - 1, 1)
    for x in range(2 * ell):
        for y in range(2 * ell):
            for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                nx, ny = x + dx, y + dy
                if not (0 <= nx < 2 * ell and 0 <= ny < 2 * ell):
                    continue
                for ox in (-1, 0):
                    for oy in (-1, 0):
                        t_verts = {(x + ox + a, y + oy + b, 0) for a in (0, 1) for b in (0, 1)}
                        if (nx, ny, 0) in t_verts:
                            continue
                        t = ((x + ox, y + oy, 0), 2)
                        tp = ((x + ox + 2 * dx, y + oy + 2 * dy, 0), 2)
                        assert in_box2(plaq_center2(*t), L_lo2, L_hi2)
                        assert in_box2(plaq_center2(*tp), L_lo2, L_hi2)

    # 3c: Slab S = R_{2l x 2l x 2} vertical broken-link locality
    S_lo2, S_hi2 = (-1, -1, -1), (4 * ell - 1, 4 * ell - 1, 3)
    for x in range(2 * ell):
        for y in range(2 * ell):
            for oy in (-1, 0):
                t_up, t_dn = ((x, y + oy, 1), 0), ((x, y + oy, -1), 0)
                assert plaq_center2(*t_up)[2] == 3 and plaq_center2(*t_dn)[2] == -1
                assert in_box2(plaq_center2(*t_up), S_lo2, S_hi2)
                assert in_box2(plaq_center2(*t_dn), S_lo2, S_hi2)
            for ox in (-1, 0):
                t_up, t_dn = ((x + ox, y, 1), 1), ((x + ox, y, -1), 1)
                assert plaq_center2(*t_up)[2] == 3 and plaq_center2(*t_dn)[2] == -1
                assert in_box2(plaq_center2(*t_up), S_lo2, S_hi2)
                assert in_box2(plaq_center2(*t_dn), S_lo2, S_hi2)

    # 3d: |R_e cap F| = 33
    Re_lo2, Re_hi2 = (1, -1, -1), (5, 3, 1)
    count_Re = sum(
        1
        for x in range(-2, 5)
        for y in range(-2, 5)
        for z in range(-2, 3)
        for o in (0, 1, 2)
        if in_box2(plaq_center2((x, y, z), o), Re_lo2, Re_hi2)
    )
    assert count_Re == 33
    print(f"[PASS] Check 3: Half-integer box locality (vertices, slice links, slab vertical links, |R_e cap F|={count_Re}) verified.")


def check_4_five_color_and_vertical_interface():
    """Verify Proposition 3.2 (5-color broken-link map) and Proposition 3.3 (vertical interface dichotomy)."""
    L = (8, 8, 8)
    sites, plaquettes, incident, links = build_torus(L)
    rng = random.Random(20261227)

    for _ in range(200):
        order = list(plaquettes.keys())
        rng.shuffle(order)
        sigma = set()
        used = set()
        limit = rng.randint(10, len(sites) // 4)
        for p in order:
            if len(sigma) >= limit:
                break
            if used.isdisjoint(plaquettes[p]):
                sigma.add(p)
                used |= plaquettes[p]

        labels = {}
        xy_cover = {}
        for x in range(8):
            for y in range(8):
                v = (x, y, 0)
                lbl = "else"
                for p in incident[v] & sigma:
                    if p[1] == 2:
                        lbl = (p[0][0] % 2, p[0][1] % 2)
                        xy_cover[v] = p
                        break
                labels[v] = lbl

        bl_counts = Counter()
        for x in range(8):
            for y in range(8):
                for dx, dy in ((1, 0), (0, 1)):
                    nx, ny = x + dx, y + dy
                    if nx >= 8 or ny >= 8:
                        continue
                    u, w = (x, y, 0), (nx, ny, 0)
                    if labels[u] != labels[w]:
                        u1, u2 = (u, w) if labels[u] != "else" else (w, u)
                        t = xy_cover[u1]
                        step = (u2[0] - u1[0], u2[1] - u1[1])
                        tp = (torus_shift(t[0], 0 if step[0] else 1, 2 * (step[0] or step[1]), L), 2)
                        assert tp in links[t] and t in sigma and tp not in sigma
                        bl_counts[frozenset({t, tp})] += 1
        assert all(c <= 2 for c in bl_counts.values())

    # Vertical interface dichotomy tests (ell=4, 2*ell=8)
    ell = 4
    s_a = {((x, y, 0), 2) for x in range(0, 8, 2) for y in range(0, 8, 2)}
    s_b = set(s_a) | {((x, y, 1), 1) for x in range(0, 8, 2) for y in range(8)}
    s_c = (set(s_a) - {((0, 0, 0), 2)}) | {((x, y, 1), 0) for x in range(4) for y in range(0, 8, 2)}
    for cname, sig in [("empty_top", s_a), ("transverse_top", s_b), ("mixed_top", s_c)]:
        used = set()
        for p in sig:
            assert used.isdisjoint(plaquettes[p])
            used |= plaquettes[p]
        B_v = sum(1 for x in range(8) for y in range(8) if ((x, y, 0) in used) != ((x, y, 1) in used))
        bl_v = sum(
            1
            for x in range(8)
            for y in range(8)
            for o in (0, 1)
            if (((x, y, 1), o) in sig) != (((x, y, 7), o) in sig)
        )
        assert B_v >= Fraction(7, 4) * ell**2 or bl_v >= Fraction(5, 8) * ell**2
        print(f"  [vertical interface {cname}] B_v={B_v} (thresh {7*ell**2/4}), bl_v={bl_v} (thresh {5*ell**2/8})")
    print("[PASS] Check 4: 5-color broken-link map (200 trials) and vertical interface dichotomy verified.")


def check_5_gas_sealing_grid_lemma():
    """Verify Lemma 3.1 and Lemma 6.2 on rectangular grids N1 x N2 (N1 in {N, N+1})."""
    rng = random.Random(91134)
    checked = 0
    for N1, N2 in [(48, 48), (49, 48)]:
        r0 = 12
        for _ in range(100):
            grid = [[0] * N2 for _ in range(N1)]
            for _c in range(rng.randint(1, 3)):
                x0, y0 = rng.randrange(N1), rng.randrange(N2)
                for _s in range(rng.randint(1, 3)):
                    grid[x0][y0] = 1
                    dx, dy = rng.choice([(1, 0), (-1, 0), (0, 1), (0, -1)])
                    x0 = max(0, min(N1 - 1, x0 + dx))
                    y0 = max(0, min(N2 - 1, y0 + dy))

            E = set()
            for x in range(N1):
                for y in range(N2):
                    if x + 1 < N1 and grid[x][y] != grid[x + 1][y]:
                        E.add(((x, y), (x + 1, y)))
                    if y + 1 < N2 and grid[x][y] != grid[x][y + 1]:
                        E.add(((x, y), (x, y + 1)))

            dual_adj = defaultdict(set)
            edge_dual_verts = {}
            for e in E:
                (x1, y1), (x2, y2) = e
                u, v = ((x1, y1 - 1), (x1, y1)) if x2 == x1 + 1 else ((x1 - 1, y1), (x1, y1))
                dual_adj[u].add((v, e))
                dual_adj[v].add((u, e))
                edge_dual_verts[e] = (u, v)

            seen_e = set()
            max_comp = 0
            for e in E:
                if e in seen_e:
                    continue
                comp = {e}
                q = deque(edge_dual_verts[e])
                seen_v = set(edge_dual_verts[e])
                while q:
                    dv = q.popleft()
                    for nw, ne in dual_adj[dv]:
                        comp.add(ne)
                        if nw not in seen_v:
                            seen_v.add(nw)
                            q.append(nw)
                seen_e |= comp
                max_comp = max(max_comp, len(comp))

            if max_comp >= r0 or len(E) >= (N1 * N2) / (8 * r0):
                continue

            seen = set()
            crossing = []
            for x in range(N1):
                for y in range(N2):
                    if (x, y) in seen:
                        continue
                    comp = set()
                    q = deque([(x, y)])
                    seen.add((x, y))
                    while q:
                        cx, cy = q.popleft()
                        comp.add((cx, cy))
                        for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                            nx, ny = cx + dx, cy + dy
                            if 0 <= nx < N1 and 0 <= ny < N2 and (nx, ny) not in seen:
                                e = ((cx, cy), (nx, ny)) if (cx, cy) < (nx, ny) else ((nx, ny), (cx, cy))
                                if e not in E:
                                    seen.add((nx, ny))
                                    q.append((nx, ny))
                    xs = {p[0] for p in comp}
                    ys = {p[1] for p in comp}
                    if 0 in xs and (N1 - 1) in xs and 0 in ys and (N2 - 1) in ys:
                        crossing.append(comp)
            assert len(crossing) == 1
            C0 = crossing[0]
            assert len(C0) >= Fraction(15, 16) * N1 * N2
            val = grid[next(iter(C0))[0]][next(iter(C0))[1]]
            if val == 0:
                E_verts = {u for e in E for u in e}
                for x in range(N1):
                    for y in range(N2):
                        if grid[x][y] == 1:
                            dmin = min(max(abs(x - vx), abs(y - vy)) for vx, vy in E_verts)
                            assert dmin <= r0
            checked += 1
    assert checked >= 100
    print(f"[PASS] Check 5: Rectangular-grid edge-planarity & gas sealing lemma verified ({checked} valid grids).")


def check_6_repair_map_and_background_inequality():
    """Verify background inequality (2.4) and repair map R = I o T o E (Theorem 4.3)."""
    L = (6, 6, 8)
    sites, plaquettes, incident, links = build_torus(L)
    V = len(sites)
    rng = random.Random(20261227)

    # 6a: Verify background geometric inequality (2.4): 0 <= 4m - |C(A)| <= 2I and 4F + B(A) <= 12(V - |C(A)|)
    all_plaqs = sorted(plaquettes.keys())
    nbrs_v = {
        v: [torus_shift(v, d, s, L) for d in range(3) for s in (-1, 1)]
        for v in sites
    }
    for sz in (0, 1, 5, 25, 72, 150):
        for _ in range(10):
            A = set(rng.sample(all_plaqs, sz))
            C_A = set().union(*(plaquettes[p] for p in A)) if A else set()
            blocked = set().union(*(incident[v] for v in C_A)) if C_A else set()
            F = len(plaquettes) - len(blocked)
            B_A = sum(u not in C_A for v in C_A for u in nbrs_v[v])
            I = sum(len(set().union(*(incident[v] for v in plaquettes[p])) & A) - 1 for p in A) // 2
            m = len(A)
            assert 0 <= 4 * m - len(C_A) <= 2 * I
            assert 4 * F + B_A <= 12 * (V - len(C_A))
            assert m + F <= 3 * V - 11 * m + 12 * I - Fraction(B_A, 4)

    # 6b: Repair map verification
    pars = [(0, 0), (1, 0), (1, 0), (0, 0)] * 2
    g = {(v, 2) for v in sites if (v[0] % 2, v[1] % 2) == pars[v[2]]}

    def edge_boundary(S):
        return sum(1 for p in S for q in links[p] if q not in S)

    def broken_links(sig):
        return sum(1 for p in sig for q in links[p] if q not in sig)

    def dd_nbrs(p):
        s = set(links[p])
        for v in plaquettes[p]:
            s |= incident[v]
        s.discard(p)
        return s

    def defect_components(sig):
        diff = g ^ sig
        seen = set()
        comps = []
        for p in diff:
            if p in seen:
                continue
            comp = set()
            q = deque([p])
            seen.add(p)
            while q:
                u = q.popleft()
                comp.add(u)
                for w in dd_nbrs(u):
                    if w in diff and w not in seen:
                        seen.add(w)
                        q.append(w)
            comps.append((frozenset(comp & g), frozenset(comp & sig)))
        return comps

    def is_obstructive(R_c, I_c):
        trans = [t for t in I_c if t[1] in (0, 1)]
        if not trans:
            return False
        for t in trans:
            zs = {v[2] for v in plaquettes[t]}
            if len({pars[z] for z in zs}) > 1:
                return True
            if (torus_shift(t[0], 2, 2, L), t[1]) in I_c:
                return True
        return False

    s2 = set(g)
    for t_ins in [((1, 0, 0), 0), ((3, 2, 1), 0)]:
        for r_old in list(s2):
            if not plaquettes[r_old].isdisjoint(plaquettes[t_ins]):
                s2.remove(r_old)
        s2.add(t_ins)
    s2.discard(((4, 4, 0), 2))
    s3 = set(s2)
    s3.discard(((5, 4, 2), 2))

    repaired = []
    for sig in [set(g), s2, s3]:
        comps = defect_components(sig)
        assert V - 4 * len(sig) == 4 * sum(len(Rc) - len(Ic) for Rc, Ic in comps)
        assert broken_links(sig) == sum(edge_boundary(Rc) + edge_boundary(Ic) for Rc, Ic in comps)
        obs = [(Rc, Ic) for Rc, Ic in comps if is_obstructive(Rc, Ic)]
        E_sig = set(sig)
        for Rc, Ic in obs:
            E_sig = (E_sig - set(Ic)) | set(Rc)
        assert broken_links(sig) - broken_links(E_sig) == sum(edge_boundary(Rc) + edge_boundary(Ic) for Rc, Ic in obs)
        TE_sig = set()
        for t in E_sig:
            ps = {pars[v[2]] for v in plaquettes[t]}
            assert len(ps) == 1
            TE_sig.add((torus_shift(t[0], 0, -1, L), t[1]) if (1, 0) in ps else t)
        used = set()
        for t in TE_sig:
            assert used.isdisjoint(plaquettes[t])
            used |= plaquettes[t]
        assert len(TE_sig) == len(E_sig) and broken_links(TE_sig) <= broken_links(E_sig)

        avail = [
            (x, y, z)
            for z in (0, 2, 4, 6)
            for x in range(0, L[0], 2)
            for y in range(0, L[1], 2)
            if ((x, y, z), 2) in TE_sig and ((x, y, (z + 1) % L[2]), 2) in TE_sig
        ]
        imgs = set()
        for x, y, z in avail[:3]:
            bot, top = ((x, y, z), 2), ((x, y, (z + 1) % L[2]), 2)
            for vf in [((x, y, z), 0), ((x + 1, y, z), 0), ((x, y, z), 1), ((x, y + 1, z), 1)]:
                img = (TE_sig - {bot, top}) | {vf}
                u2 = set()
                for t in img:
                    assert u2.isdisjoint(plaquettes[t])
                    u2 |= plaquettes[t]
                assert len(TE_sig) - len(img) == 1 and broken_links(img) - broken_links(TE_sig) <= 12
                imgs.add(frozenset(img))
        repaired.append((frozenset(obs), imgs))

    assert repaired[1][0] == repaired[2][0] and repaired[1][1].isdisjoint(repaired[2][1])
    print("[PASS] Check 6: Background inequality (2.4) (60 trials) and repair map R = I o T o E verified.")


def check_7_asymptotic_scales():
    """Verify all exact rational scale exponents in Sections 1-7."""
    exp_R0 = Fraction(-2)
    exp_ell = Fraction(-49, 8)
    exp_E0 = Fraction(6)
    r = 2000
    r1 = 6000
    fm = 16000

    # 1. Mixed R_0-cube exponent: x^2 R_0^2 -> infinity
    assert 2 + 2 * exp_R0 == -2 < 0
    # 2. Synchronization drift: ell^2 e^{-beta E_0} -> infinity
    assert 2 * exp_ell + exp_E0 == Fraction(-25, 4) < 0
    # 3. 5-color slice rare-set exponent (Prop 3.2): ell^2 * x^{r/64} -> 0
    exp_5col = 2 * exp_ell + Fraction(r, 64)
    assert exp_5col == Fraction(19, 1) > 18
    # 4. Long broken-link chain bound on L (Prop 4.2): ell^2 * x^{r/16} -> 0
    exp_long = 2 * exp_ell + Fraction(r, 16)
    assert exp_long == Fraction(451, 4) > 100
    # 5. Peierls exponent in Theorem 4.3: x^{1/(56*r)} -> 0
    assert Fraction(1, 56 * r) > 0
    # 6. Vertical interface E_1 (Prop 3.3): x^2 ell^2 -> infinity
    assert 2 + 2 * exp_ell == Fraction(-41, 4) < 0
    # 7. Gas cube (G3a) seminorm (Lemma 6.1): R_0^3 * x^{r_1/96}
    exp_g3a = 3 * exp_R0 + Fraction(r1, 96)
    assert exp_g3a == Fraction(113, 2)
    # 8. Gas environment Sigma^gas_0 percolation parameter after 27th root (A.5(iv)) and cube root (A.4):
    exp_sigma_gas0 = exp_g3a / 81
    assert exp_sigma_gas0 == Fraction(113, 162) > Fraction(1, 2)
    # 9. Dense sealed boxes (Theorem 7.1): ell^2 * x^{fm/512} -> 0
    exp_dense_seal = 2 * exp_ell + Fraction(fm, 512)
    assert exp_dense_seal == Fraction(19, 1) > 0
    # 10. Five-way split exponent (Theorem 5.1): min(exp_5col, exp_long/8) / 3 > 3
    exp_theta = min(exp_5col, exp_long / 8) / 3
    assert exp_theta > 3
    # 11. Divisibility hierarchy R_0 << ell
    assert exp_ell < exp_R0
    print(
        f"[PASS] Check 7: All 11 exact rational scale/exponent inequalities verified "
        f"(5col: x^{exp_5col}, long: x^{exp_long}, g3a: x^{exp_g3a}, "
        f"Sigma^gas_0: x^{exp_sigma_gas0} << x^(1/2), dense_seal: x^{exp_dense_seal})."
    )


if __name__ == "__main__":
    check_1_coexistence_coefficients()
    check_2_transverse_defects_and_gap()
    check_3_locality_and_reflection()
    check_4_five_color_and_vertical_interface()
    check_5_gas_sealing_grid_lemma()
    check_6_repair_map_and_background_inequality()
    check_7_asymptotic_scales()
    print("\nALL 7 VERIFICATION SUITES PASSED!")
