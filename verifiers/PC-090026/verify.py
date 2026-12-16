"""PC-90026 | IMEX SSP dual certificates from two-color scalar path moments.

Python 3.10+, standard library. Run:
  python3 -I verify.py --self-test
  python3 -I verify.py cert_43_r1_2.json
  python3 -I verify.py cert_54_r3_5.json
  python3 -I verify.py --example > input.json && python3 -I verify.py input.json

Input keys:
 stages = 4 or 5 (coupled order p = stages - 1), stiffness K fixed to 1/10.
 r = test radius > 0. Scalars are integers or strings "p/q".
 means = one [lo, hi] per stage for mu_i = 10*r*tilde_A_ii. Null upper
         endpoint means infinity. Only [0, null] in every slot is global.
 ordered_diagonals = optional boolean (default false). When true, all s root
         intervals must be identical (e.g. [[0, null]]*s); invariance under
         diagonal permutation restricts [0, inf)^s to mu_0 <= ... <= mu_{s-1},
         child boxes tighten monotonically after each split, and {"empty":true}
         leaves are permitted iff the tightened box is empty (lo_k > hi_k).
 tree = {"dual": [[i, j, coefficient], ...]} for a leaf,
        {"empty": true} (only for empty boxes under ordered_diagonals: true), or
        {"axis": k, "cut": t, "left": tree, "right": tree} to split a mean
        interval at t (zero-based k, both children include the cut).
 A dual is F(X, Y) = sum a_ij binom(X, i) binom(Y, j), i + j <= p. A leaf
 must give E F < 0 on the target moments and E F >= 0 on every allowed
 conditional path type throughout the box. Limits: <= 65535 nodes, depth <= 60,
 file size <= 16 MiB.

What the scalar relaxation witnesses prove
-----------------------------------------
Let R(s,p) be the supremum of radii admitting nonnegative loop means and
a probability distribution on path types with the required moments through
degree p. We drop constraints tying the path probabilities to a common
tableau. The exact witnesses in verify_sharpness_witnesses give lower bounds
on R, without constructing IMEX methods.

  (4,3) R >= 21/50 = 0.42. This exceeds 4/11 (#732), 1971/5500 (#830),
        147/440 (#927) and 67/220 (#959). The scalar relaxation is strictly
        weaker for this pair.
  (5,4) R >= 3/8 = 0.375. This is BELOW 217/550 (#927), 237/550 (#830),
        4749/11000 (#734), and eta/11 (#732, eta > 47/10). Issue #959
        covers (4,3) only. This witness alone gives no strict separation
        for (5,4). The gap from 3/8 up to 217/550 is 43/2200.

The bundled dual trees separately exclude r=1/2 for (4,3) and r=3/5 for
(5,4) over all nonnegative means. Each leaf dual fails the same sufficient
test on the unsplit root. No monotonicity of the relaxation is assumed.

Exact polynomial nonnegativity test & necessity proof
----------------------------------------------------
With augmented explicit S and implicit T, set G=I+rS+10rT, P=r G^-1 S,
Q=10r G^-1 T, v=G^-1 1. At a feasible radius P, Q, v are nonnegative and
(P+Q)1+v=1. P is strictly lower triangular. Q_ii=mu_i/(1+mu_i)<1.
Indeed 1-Q_ii=1/G_ii is positive since row sums are at most one and
G is nonsingular. The output row has no loop.

On u'=lambda*u+nu*u the bivariate amplification factor is the expectation
of (1+z/r)^X (1+w/(10r))^Y, z=dt*lambda, w=dt*nu. Multiplying the stage
equations by G^-1 shows target factorial moments equal r^i (10r)^j/(i! j!).
Conditioning on the visited strict edges (subset of size k with e explicit
edges) gives E[binom(Y,j)] = [t^j] (1+t)^(k-e) prod_{visited i} (1-mu_i t)^(-1).

To prove E[F] >= 0 over a box sub, bounded coordinates mu_r in [lo_r, hi_r]
are reparameterized exactly via mu_r = (lo_r + hi_r * w_r) / (1 + w_r) with
w_r >= 0 and cleared common positive denominator prod_{r bdd} (1 + w_r)^p, while
unbounded coordinates [lo_r, inf) use the exact shift mu_r = lo_r + u_r (u_r >= 0).
Nonnegative coefficients suffice for nonnegativity, including finite
upper endpoints by continuity. A failed check never establishes
feasibility. A successful restricted certificate covers only the stated box.

Independent code after Walter Lehn's #627 definitions.
https://github.com/OpenRSI-Foundation/physics-commons/issues/627
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
import json
from math import comb, factorial
import os
import re
import sys


def need(b, reason):
    if not b:
        raise ValueError(reason)


def integer(x, lo, hi):
    need(type(x) is int and lo <= x <= hi, "invalid bounded integer")
    return x


def rational(x):
    if type(x) is int:
        need(x.bit_length() <= 256, "integer too large")
    else:
        need(type(x) is str and len(x) <= 160 and
             re.fullmatch(r"-?[0-9]+(/[1-9][0-9]*)?", x), "expected rational")
    return Q(x)


def obj(items):
    d = dict(items)
    need(len(items) == len(d), "duplicate JSON key")
    return d


def reject(x):
    raise ValueError("forbidden number")


@lru_cache(None)
def compositions(degree, k):
    if k == 0:
        return ((),) if degree == 0 else ()
    return tuple((j,) + tail for j in range(degree + 1)
                 for tail in compositions(degree - j, k - 1))


@lru_cache(None)
def _basis_for_box(sub, p):
    """Precompute exact rational Bernstein/shift representation of symmetric degree-h
    monomial sums for h = 0..p over box `sub`."""
    k = len(sub)
    facs = []
    for lo, hi in sub:
        f_r = []
        for alpha in range(p + 1):
            if hi is not None:
                # (lo + hi*w)^alpha * (1 + w)^(p - alpha)
                p1 = [comb(alpha, j) * (lo ** (alpha - j)) * (hi ** j)
                      for j in range(alpha + 1)]
                p2 = [comb(p - alpha, j) for j in range(p - alpha + 1)]
                prod = [Q(0)] * (p + 1)
                for j1, v1 in enumerate(p1):
                    for j2, v2 in enumerate(p2):
                        prod[j1 + j2] += v1 * v2
                f_r.append(tuple(prod))
            else:
                # (lo + u)^alpha
                prod = [comb(alpha, j) * (lo ** (alpha - j)) if j <= alpha else Q(0)
                        for j in range(p + 1)]
                f_r.append(tuple(prod))
        facs.append(f_r)

    res_h = []
    for h in range(p + 1):
        acc = defaultdict(Q)
        for powers in compositions(h, k):
            terms = {(): Q(1)}
            for r_idx, alpha in enumerate(powers):
                poly = facs[r_idx][alpha]
                terms = {u + (j,): v * poly[j]
                         for u, v in terms.items()
                         for j in range(p + 1) if poly[j] != 0}
            for u, v in terms.items():
                acc[u] += v
        res_h.append(dict(acc))
    return tuple(res_h)


def lower_polynomial(coeff, box, p=None):
    # coeff[h] multiplies the sum of all monomials of degree h.
    if p is None:
        p = len(coeff) - 1
    basis_h = _basis_for_box(tuple(box), p)
    lower = defaultdict(Q)
    for h, c in enumerate(coeff):
        if c == 0:
            continue
        for u, v in basis_h[h].items():
            lower[u] += c * v
    return all(v >= 0 for v in lower.values())


def _tighten_ordered(box):
    """Under diagonal permutation symmetry mu_0 <= mu_1 <= ... <= mu_{s-1},
    tighten lower/upper bounds monotonically; return None if empty."""
    b = list(box)
    s = len(b)
    for i in range(1, s):
        b[i] = (max(b[i][0], b[i - 1][0]), b[i][1])
    for i in range(s - 2, -1, -1):
        hi_next = b[i + 1][1]
        if hi_next is not None:
            hi_cur = b[i][1]
            b[i] = (b[i][0], hi_next if hi_cur is None else min(hi_cur, hi_next))
    for lo, hi in b:
        if hi is not None and lo > hi:
            return None
    return b


def leaf(raw, box, r, p):
    need(type(raw) is list and 1 <= len(raw) <= (p + 1) * (p + 2) // 2, "dual size")
    y = {}
    for row in raw:
        need(type(row) is list and len(row) == 3, "dual triple")
        i, j = (integer(v, 0, p) for v in row[:2])
        need(i + j <= p and (i, j) not in y, "dual indices")
        y[i, j] = rational(row[2])
    target = sum(a * r ** i * (10 * r) ** j / (factorial(i) * factorial(j))
                 for (i, j), a in y.items())
    need(target < 0, "target not separated")
    checks = 0
    for k in range(len(box) + 1):
        for e in range(k + 1):
            coeff = [sum(a * comb(e, i) * comb(k - e, j - h)
                         for (i, j), a in y.items() if j >= h) for h in range(p + 1)]
            cache = set()
            for sub in combinations(box, k):
                checks += 1
                if sub not in cache:
                    need(lower_polynomial(coeff, sub, p),
                         f"unverified path k={k} e={e}")
                    cache.add(sub)
    dual_key = tuple(sorted(y.items()))
    return target, checks, dual_key


def check(doc):
    need(type(doc) is dict and
         {"stages", "r", "means", "tree"}.issubset(set(doc)) and
         set(doc).issubset({"stages", "r", "means", "tree", "ordered_diagonals"}), "keys")
    s = integer(doc["stages"], 4, 5)
    r = rational(doc["r"])
    need(r > 0, "positive radius required")
    ordered = doc.get("ordered_diagonals", False)
    need(type(ordered) is bool, "ordered_diagonals must be bool")
    raw = doc["means"]
    need(type(raw) is list and len(raw) == s, "mean dimensions")
    box = []
    for row in raw:
        need(type(row) is list and len(row) == 2, "mean interval")
        a = rational(row[0])
        b = None if row[1] is None else rational(row[1])
        need(a >= 0 and (b is None or a <= b), "bad mean interval")
        box.append((a, b))
    if ordered:
        need(len(set(box)) == 1,
             "ordered_diagonals requires identical symmetric intervals on all stages")

    nodes, leaves, empty_leaves, total = 0, 0, 0, 0
    duals_seen = set()
    stack = [(doc["tree"], box, 0)]
    closest = None
    while stack:
        t, current, depth = stack.pop()
        if ordered:
            tightened = _tighten_ordered(current)
            if set(t) == {"empty"}:
                need(t.get("empty") is True and tightened is None,
                     "empty leaf claimed on non-empty ordered box")
                nodes += 1
                empty_leaves += 1
                continue
            need(tightened is not None, "internal/dual node on empty box")
            current = tightened
        else:
            need(set(t) != {"empty"}, "empty leaf requires ordered_diagonals")

        nodes += 1
        need(nodes <= 65535 and depth <= 60, "tree limit")
        need(type(t) is dict, "node type")
        if set(t) == {"dual"}:
            value, count, dual_key = leaf(t["dual"], current, r, s - 1)
            leaves += 1
            total += count
            duals_seen.add(dual_key)
            closest = value if closest is None else max(value, closest)
        else:
            need(set(t) == {"axis", "cut", "left", "right"}, "incomplete split")
            i = integer(t["axis"], 0, s - 1)
            m = rational(t["cut"])
            a, b = current[i]
            need(a < m and (b is None or m < b), "cut outside interior")
            L, R = current.copy(), current.copy()
            L[i], R[i] = (a, m), (m, b)
            stack.extend([(t["left"], L, depth + 1), (t["right"], R, depth + 1)])
    need(leaves > 0 and nodes == 2 * (leaves + empty_leaves) - 1, "coverage")
    return {"valid": True, "excluded_at_radius": str(r),
            "all_diagonals": all(a == 0 and b is None for a, b in box),
            "ordered_diagonals": ordered,
            "order": s - 1, "leaves": leaves,
            "distinct_duals": len(duals_seen),
            "path_types_checked": total,
            "largest_target_value": str(closest)}


def _collect_duals(tree):
    if set(tree) == {"dual"}:
        return [tree["dual"]]
    if set(tree) == {"empty"}:
        return []
    return _collect_duals(tree["left"]) + _collect_duals(tree["right"])


def verify_sharpness_witnesses():
    """Exact rational probability distributions proving feasibility of the
    scalar linear path-moment relaxation at r=21/50 (4,3) and r=3/8 (5,4)."""
    witnesses = [
        {
            "stages": 4, "r": Q(21, 50),
            "mu": [Q(13, 25), Q(29, 50), Q(3, 5), Q(93, 100)],
            "atoms": [
                (0, 0, [], Q("3495241890806222387/58769768783360000000")),
                (1, 0, [0], Q("513255150596421107973/92856234677708800000000")),
                (1, 1, [0], Q("14923461/3823607750")),
                (2, 0, [0, 1], Q("4356240146957481140547/390973619695616000000000")),
                (2, 2, [0, 1], Q("441/1765000")),
                (3, 0, [0, 1, 2], Q("36509837356916219373/62645989376000000000")),
                (3, 1, [0, 1, 2], Q("1538970677769/7379562957500")),
                (4, 1, [0, 1, 2, 3], Q("20606713287321/368978147875000")),
                (4, 2, [0, 1, 2, 3], Q("12254067/176500000")),
                (4, 4, [0, 1, 2, 3], Q("3087/1000000")),
            ],
        },
        {
            "stages": 5, "r": Q(3, 8),
            "mu": [Q(7, 25), Q(31, 100), Q(8, 25), Q(21, 50), Q(41, 50)],
            "atoms": [
                (1, 0, [0], Q("1049426628151484227/11268906474667505664")),
                (1, 1, [0], Q("110607436833/6606601423616")),
                (2, 0, [0, 1], Q("2476763316728054113574975/9610709424733131540553728")),
                (2, 1, [0, 1], Q("2095452390129/52852811388928")),
                (3, 0, [1, 2, 3], Q("5917057726896961/2168895720169930752")),
                (3, 2, [0, 1, 2], Q("314973/26464256")),
                (4, 0, [0, 1, 2, 3], Q("12972393042018461759416174429/38881849036318809056403259392")),
                (4, 1, [0, 1, 2, 3], Q("13589555533503/73429096738816")),
                (4, 2, [0, 1, 2, 3], Q("43466499/2408247296")),
                (4, 3, [1, 2, 3, 4], Q("45/262144")),
                (5, 0, [0, 1, 2, 3, 4], Q("65737574778494019/442672302868530495488")),
                (5, 1, [0, 1, 2, 3, 4], Q("2347813907541/146858193477632")),
                (5, 2, [0, 1, 2, 3, 4], Q("2569473/135675904")),
                (5, 3, [0, 1, 2, 3, 4], Q("1395/262144")),
                (5, 4, [0, 1, 2, 3, 4], Q("27/32768")),
            ],
        },
    ]
    out = []
    for w in witnesses:
        s, r, mu = w["stages"], w["r"], w["mu"]
        p = s - 1
        ij_list = [(i, j) for i in range(p + 1) for j in range(p + 1 - i)]
        acc = {ij: Q(0) for ij in ij_list}
        tot_w = Q(0)
        need(len(mu) == s and all(m >= 0 for m in mu), "invalid loop means")
        for k, e, sub, wt in w["atoms"]:
            need(0 <= e <= k <= s and len(set(sub)) == len(sub) == k and
                 all(0 <= v < s for v in sub), "invalid witness path type")
            need(wt > 0, "witness atom weight must be positive")
            tot_w += wt
            poly = [Q(0)] * (p + 1)
            poly[0] = Q(1)
            for idx in sub:
                m = mu[idx]
                new_p = list(poly)
                for d in range(1, p + 1):
                    pw = Q(1)
                    for h in range(1, d + 1):
                        pw *= m
                        new_p[d] += poly[d - h] * pw
                poly = new_p
            Ey = [sum(poly[h] * comb(k - e, j - h) for h in range(j + 1)) for j in range(p + 1)]
            for i, j in ij_list:
                acc[i, j] += wt * comb(e, i) * Ey[j]
        need(tot_w == 1, "witness probability sum != 1")
        for i, j in ij_list:
            tgt = (r ** i) * ((10 * r) ** j) / (factorial(i) * factorial(j))
            need(acc[i, j] == tgt, f"moment mismatch at ({i},{j})")
        out.append({"stages": s, "r": str(r), "atoms": len(w["atoms"]), "exact_feasible": True})
    return out


def embedded_split_certificate_54():
    """Embedded nontrivial full-domain (5,4) split certificate at r = 3/5 < 0.724
    using genuine tree splitting (11 leaves, 11 distinct duals; every leaf fails on unsplit root)."""
    return json.loads(
        '{"stages":5,"r":"3/5","ordered_diagonals":true,'
        '"means":[[0,null],[0,null],[0,null],[0,null],[0,null]],'
        '"tree":{"axis":4,"cut":1,"left":{"axis":0,"cut":"1/2",'
        '"left":{"dual":[[0,0,"1/1000"],[2,0,1],[2,1,"-59/200"],[2,2,"9/200"],[3,0,1],[3,1,"-191/1000"],[4,0,"-71/125"]]},'
        '"right":{"dual":[[0,0,1],[0,1,-1],[0,2,"8943/10000"],[0,3,"-5283/10000"],[0,4,"293/2000"],[1,0,"-9221/10000"],[1,1,"597/1000"],[1,2,"-9/50"],[1,3,"39/2500"],[2,0,1],[2,1,"-3439/10000"],[2,2,"477/10000"],[3,0,1],[3,1,"-809/5000"],[4,0,"-2587/5000"]]}},'
        '"right":{"axis":3,"cut":1,"left":{"axis":4,"cut":2,"left":{"axis":0,"cut":"1/2","left":{"axis":1,"cut":"1/2","left":{"axis":2,"cut":"1/2",'
        '"left":{"dual":[[0,0,1],[0,1,-1],[0,2,1],[0,3,"-123/200"],[0,4,"171/1000"],[1,0,-1],[1,1,1],[1,2,"-249/500"],[1,3,"27/250"],[2,0,1],[2,1,"83/500"],[2,2,"-33/250"],[3,0,1],[3,1,"-27/100"],[4,0,"-217/1000"]]},'
        '"right":{"dual":[[0,0,"3237/100000"],[0,1,"-3237/100000"],[0,2,1],[0,3,-1],[0,4,"8451/25000"],[1,0,"-3237/100000"],[1,1,1],[1,2,"-561/800"],[1,3,"17933/100000"],[2,0,1],[2,1,"38053/50000"],[2,2,"-17789/50000"],[3,0,1],[3,1,"-2533/10000"],[4,0,"-2877/100000"]]}},'
        '"right":{"dual":[[0,0,"1/10000"],[0,1,"4323/50000"],[0,2,1],[0,3,-1],[0,4,"16157/50000"],[1,1,1],[1,2,"-729/800"],[1,3,"28119/100000"],[2,0,1],[2,1,1],[2,2,"-41831/100000"],[3,0,1],[3,1,"-19001/50000"],[4,0,1]]}},'
        '"right":{"dual":[[0,1,"9517/100000"],[0,2,1],[0,3,-1],[0,4,"8061/25000"],[1,0,1],[1,1,1],[1,2,-1],[1,3,"7163/25000"],[2,0,1],[2,1,"4899/6250"],[2,2,"-15299/50000"],[3,0,1],[3,1,"-47587/100000"],[4,0,1]]}},'
        '"right":{"dual":[[0,2,1],[0,3,"-91507/100000"],[0,4,"28453/100000"],[1,0,1],[1,1,1],[1,2,"-68987/100000"],[1,3,"13211/100000"],[2,0,"23873/25000"],[2,1,"-44671/100000"],[2,2,"531/100000"],[3,0,-1],[3,1,"6003/20000"],[4,0,"55647/100000"]]}},'
        '"right":{"axis":2,"cut":1,"left":{"dual":[[0,0,"39941/50000"],[0,1,"-79881/100000"],[0,2,1],[0,3,"-2289/3125"],[0,4,"22943/100000"],[1,0,"-36777/100000"],[1,1,"36777/100000"],[1,2,"-5261/20000"],[1,3,"987/12500"],[2,0,"6829/100000"],[2,1,"-6829/100000"],[2,2,"62/3125"],[3,0,"1993/20000"],[3,1,"-21/5000"],[4,0,"-133/1000"]]},'
        '"right":{"axis":1,"cut":1,"left":{"dual":[[0,0,"29/64"],[0,1,"-29/64"],[0,2,1],[0,3,-1],[0,4,"3/8"],[1,0,"13/64"],[1,1,"-13/64"],[1,2,"23/128"],[1,3,"-1/16"],[2,0,"-35/64"],[2,1,"21/128"],[2,2,"-1/16"],[3,0,"69/128"],[3,1,"5/64"],[4,0,"-27/32"]]},'
        '"right":{"axis":0,"cut":1,"left":{"dual":[[0,0,"83/128"],[0,1,"-83/128"],[0,2,1],[0,3,-1],[0,4,"25/64"],[1,0,"-63/128"],[1,1,"5/128"],[1,2,"43/128"],[1,3,"-3/16"],[2,0,"11/16"],[2,1,"-75/128"],[2,2,"13/64"],[3,0,"-1/16"],[3,1,"-1/64"],[4,0,"5/64"]]},'
        '"right":{"dual":[[0,1,"-11/32"],[0,2,1],[0,3,-1],[0,4,"11/32"],[1,0,"-11/32"],[1,1,1],[1,2,-1],[1,3,"11/32"],[2,0,-1],[2,1,1],[2,2,"-11/32"],[3,0,1],[3,1,"-9/32"],[4,0,1]]}}}}}}}'
    )


def example():
    # 59/10 - binom(X+Y,3) in the bivariate binomial basis.
    d = {"dual": [[0, 0, "59/10"]] + [[i, 3 - i, -1] for i in range(4)]}
    return {"stages": 4, "r": "3/10", "means": [[0, "7/100"] for _ in range(4)],
            "tree": {"axis": 0, "cut": "1/25", "left": d, "right": d}}


def test():
    x = example()
    print("restricted four-stage box", check(x))
    # Genuine full-domain split certificate below #627 target (0.724 -> 0.600)
    emb = embedded_split_certificate_54()
    ans54 = check(emb)
    need(ans54["all_diagonals"] and ans54["ordered_diagonals"] and
         ans54["distinct_duals"] > 1 and ans54["leaves"] > 1,
         "nontrivial split check")
    print("nontrivial full-domain (5,4) split r=3/5 < 0.724", ans54)
    # Prove unsplit root fails with EVERY leaf dual from the split tree:
    for ld in _collect_duals(emb["tree"]):
        try:
            check({"stages": 5, "r": "3/5", "means": [[0, None]] * 5, "tree": {"dual": ld}})
        except ValueError:
            pass
        else:
            raise AssertionError("leaf dual unexpectedly passed unsplit root")
    print("confirmed all", ans54["leaves"], "leaf duals fail on unsplit root [0, inf)^5")

    # Verify bundled external full-domain certificates if present alongside verify.py
    here = os.path.dirname(os.path.abspath(__file__))
    for fname in ("cert_43_r1_2.json", "cert_54_r3_5.json"):
        fpath = os.path.join(here, fname)
        if os.path.exists(fpath):
            with open(fpath, "rb") as f:
                cdoc = json.loads(f.read().decode("utf-8"), object_pairs_hook=obj,
                                  parse_float=reject, parse_constant=reject)
            cans = check(cdoc)
            need(cans["all_diagonals"] and cans["distinct_duals"] > 1, "bundled cert check")
            for ld in _collect_duals(cdoc["tree"]):
                try:
                    check({"stages": cdoc["stages"], "r": cdoc["r"],
                           "means": [[0, None]] * cdoc["stages"], "tree": {"dual": ld}})
                except ValueError:
                    pass
                else:
                    raise AssertionError("bundled leaf dual unexpectedly passed unsplit root")
            print(f"verified {fname} (and confirmed all {cans['leaves']} leaves fail unsplit root):", cans)

    witnesses = verify_sharpness_witnesses()
    print("exact rational feasibility witnesses for scalar relaxation:", witnesses)
    radii = {w["stages"]: Q(w["r"]) for w in witnesses}
    # Check the comparisons, taking the published bounds as inputs.
    need(radii[4] == Q(21, 50) > Q(4, 11) > Q(1971, 5500) >
         Q(147, 440) > Q(67, 220), "(4,3) comparison")
    need(radii[5] == Q(3, 8) < Q(217, 550) < Q(237, 550) < Q(4749, 11000)
         and radii[5] < Q(47, 110)  # eta > 47/10 in #732
         and Q(217, 550) - radii[5] == Q(43, 2200), "(5,4) comparison")
    print("(4,3) above all cited upper bounds, (5,4) below all cited upper bounds")

    # (4-X)(X-1)(X-2) and X(5-X)(X-2)(X-3), respectively.
    for s, y in [(4, [8, -8, 8, -6]), (5, [0, 8, -16, 24, -24])]:
        allbox = {"r": "2001/1000", "stages": s, "means": [[0, None]] * s,
                  "tree": {"dual": [[i, 0, a] for i, a in enumerate(y)]}}
        ans = check(allbox)
        need(ans["all_diagonals"], "global control")
        print("loose explicit order control", ans)
    large = dict(x, means=[[11, None]] * 4, tree={"dual": [[0, 1, 1], [1, 0, -11]]})
    print("unbounded mean box", check(large))
    # 9 original negative tests + 3 new ordered/empty negative tests
    neg_cases = [
        dict(x, tree={"dual": []}),
        dict(x, tree={}),
        dict(x, tree={k: t for k, t in x["tree"].items() if k != "right"}),
        dict(x, tree=dict(x["tree"], right={"dual": [[0, 0, -1]]})),
        dict(x, r="1/4"),
        dict(x, means=[[0, None]] * 4),
        dict(x, tree=dict(x["tree"], cut=0)),
        dict(allbox, r=2),
        dict(large, means=[[0, None]] * 4),
        dict(emb, means=[[0, 1], [0, None], [0, None], [0, None], [0, None]]),
        dict(emb, tree={"empty": True}),
        dict(x, tree={"axis": 0, "cut": "1/25", "left": {"empty": True},
                      "right": {"dual": [[0, 0, "59/10"]] + [[i, 3 - i, -1] for i in range(4)]}}),
    ]
    for z in neg_cases:
        try:
            check(z)
        except ValueError as err:
            print("rejected", err)
        else:
            raise AssertionError("invalid tree accepted")


def main():
    if len(sys.argv) != 2:
        raise ValueError("usage: python3 verify.py FILE.json | --self-test | --example")
    arg = sys.argv[1]
    if arg == "--self-test":
        test()
    elif arg == "--example":
        print(json.dumps(example(), indent=2))
    else:
        with open(arg, "rb") as f:
            raw = f.read(16_777_217)
        need(len(raw) <= 16_777_216, "file exceeds 16 MiB")
        doc = json.loads(raw.decode("utf-8"), object_pairs_hook=obj,
                         parse_float=reject, parse_constant=reject)
        print(json.dumps(check(doc), sort_keys=True))


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, OSError, TypeError, ArithmeticError,
            RecursionError, IndexError) as exc:
        print(json.dumps({"valid": False, "reason": str(exc)[:200]}))
        sys.exit(1)
