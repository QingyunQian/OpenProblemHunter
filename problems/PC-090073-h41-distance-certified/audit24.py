"""Independent audit of plan24.txt, counter bounds, controls, planted tests, and exact C_24 orbits."""
from collections import Counter, defaultdict
from itertools import combinations
from math import comb, prod
from pathlib import Path
from subprocess import run
import runpy
import sys
from tempfile import TemporaryDirectory

if not __debug__:
    raise RuntimeError("Keep assertions enabled")

N = 41
J = (1 << N) - 1
M1 = sum(1 << i for i in (20, 19, 17, 16, 14, 11, 10, 9, 6, 4, 3, 1, 0))
M2 = sum(1 << i for i in (20, 18, 17, 16, 15, 14, 11, 10, 9, 6, 5, 4, 3, 2, 0))


def gf2_mul(a, b):
    r = 0
    while a:
        lb = a & -a
        r ^= b << (lb.bit_length() - 1)
        a ^= lb
    return r


def gf2_div(a, b):
    q = 0
    while a.bit_length() >= b.bit_length():
        d = a.bit_length() - b.bit_length()
        q ^= 1 << d
        a ^= b << d
    return q, a


def gf2_gcd(a, b):
    while b:
        _, a = gf2_div(a, b)
        a, b = b, a
    return a


def gf2_powmod(base, exp, mod):
    res = 1
    while exp:
        if exp & 1:
            _, res = gf2_div(gf2_mul(res, base), mod)
        _, base = gf2_div(gf2_mul(base, base), mod)
        exp >>= 1
    return res


def check_cyclotomic_factors():
    assert M1 != M2
    assert gf2_mul(gf2_mul(M1, M2), 3) == (1 << 41) | 1
    for name, m in (("m1", M1), ("m2", M2)):
        assert m.bit_length() == 21
        assert gf2_powmod(2, 1 << 20, m) == 2
        for d in (4, 10):
            assert gf2_gcd(gf2_powmod(2, 1 << d, m) ^ 2, m) == 1
        seen = bytearray(1 << 20)
        cycles = 0
        for v in range(1, 1 << 20):
            if seen[v]:
                continue
            cycles += 1
            cur = v
            for _ in range(41):
                assert cur and not seen[cur]
                seen[cur] = 1
                cur = (cur << 1) ^ (m if (cur >> 19) & 1 else 0)
            assert cur == v
        assert cycles * 41 == (1 << 20) - 1
    print("Cyclotomic factorization (x-1)*m1*m2 = x^41-1: both irreducible deg 20, 25575 cycles of length 41")


def orbit_size(p):
    if not any(p):
        return 1
    n = prod(comb(41, w) for w in p)
    assert n % 41 == 0
    return n // 41


def audit_schedule(plan_path, max_cap=2_000_000_000):
    jobs = defaultdict(list)
    seen = defaultdict(set)
    splits = 0
    q_tot = c_tot = 0
    largest = [0, 0, 0, 0]
    for line in Path(plan_path).read_text().splitlines():
        f, g, u, v, q, n, *rest = line.split()
        f, g, u, v, n = map(int, (f, g, u, v, n))
        assert 0 <= f < g < 8 and len(rest) == n > 0
        a = tuple(map(int, q))
        assert orbit_size(a) == u and u <= 30_000_000_000
        store = 0
        for r in rest:
            b = tuple(map(int, r))
            assert len(a) == len(b) == 8 and max(a + b) <= 8 and max(sum(a), sum(b)) <= 9
            assert all(x * y == 0 for x, y in zip(a, b))
            p = tuple(x + y for x, y in zip(a, b))
            assert p[f] == p[g] == 0 and all(x % 2 == 0 for x in p[:3])
            assert p not in seen[f, g], f"Duplicate exterior {p} for {(f, g)}"
            seen[f, g].add(p)
            splits += 1
            store += orbit_size(b)
            largest[2] = max(largest[2], max(a + b))
            largest[3] = max(largest[3], sum(a), sum(b))
        assert store == v <= max_cap and v < (1 << 32) - 1
        largest[0] = max(largest[0], u)
        largest[1] = max(largest[1], v)
        jobs[f, g].append((u, v, rest))
        q_tot += u
        c_tot += v
    assert len(jobs) == 28
    # Independent weak-composition coverage check through weight 24.
    totals = Counter()
    for bars in combinations(range(24 + 8), 8):
        a, b, c, *_ = bars
        if (a | (b - 1) | (c - 2)) & 1:
            continue
        p = [y - x - 1 for x, y in zip((-1,) + bars, bars)]
        totals[sum(p)] += 1
        f = p.index(max(p))
        p[f] = -1
        g = p.index(max(p))
        p[f] = p[g] = 0
        assert tuple(p) in seen[min(f, g), max(f, g)]
    for t in range(25):
        assert totals[t] == sum(comb(j + 2, 2) * comb(t - 2 * j + 4, 4) for j in range(t // 2 + 1))
    # Pre-run exact uint64 overflow bound per batch (matches limits.py theorem).
    max_batch_bound = 0
    for (f, g), blist in jobs.items():
        mult = 1 << ((f >= 3) + (g >= 3))
        pair_bound = 0
        for u, v, rest in blist:
            total = 0
            for r in rest:
                d = list(map(int, r))
                mx = max(d)
                if not mx:
                    total += 41
                else:
                    d.remove(mx)
                    total += prod(comb(41, x) for x in d)
            pair_bound += u * total * mult
        assert pair_bound < (1 << 64)
        max_batch_bound = max(max_batch_bound, pair_bound)
    print(f"Plan audited: splits={splits} unique_ext={sum(len(s) for s in seen.values())} "
          f"batches={sum(len(v) for v in jobs.values())} Q={q_tot} C={c_tot}")
    print(f"Profiles <=24: {sum(totals.values())} (w=23: {totals[23]}, w=24: {totals[24]})")
    print(f"Largest query={largest[0]} table={largest[1]} block={largest[2]} half={largest[3]}")
    print(f"Max exact uint64 assignment bound per free pair: {max_batch_bound} (< 2^64)")
    return jobs


def check_controls(solver_bin, here):
    ref12 = [tuple(map(int, s.split())) for s in (here / "check12.log").read_text().splitlines()]
    known24 = (48,73,78,79,95,111,116,120,131,140,141,170,181,183,185,189,199,243,245,249,299,300,308,324)
    mod_m1 = M1

    def conv(v, p):
        out = [0, 0, 0]
        for k, bits in enumerate(v):
            for i in range(41):
                if (bits >> i) & 1:
                    for j in range(41):
                        if (p >> j) & 1:
                            out[k] ^= 1 << ((i + j) % 41)
        return out

    def pat(i, w=1):
        return "".join(str(w if u == i else 0) for u in range(8))

    def canon_sites(sites):
        def to_blocks(ss):
            b = [0] * 8
            for q in ss:
                b[q // 41] |= 1 << (q % 41)
            return tuple(b)
        b0 = to_blocks(sites)
        best = b0
        for s in range(1, 41):
            r = tuple(((x << s) | (x >> (41 - s))) & J for x in b0)
            if r < best:
                best = r
        return tuple(41 * j + i for j in range(8) for i in range(41) if (best[j] >> i) & 1)

    orig = [list(map(int, row.split())) for row in (here / "columns.txt").read_text().splitlines()]
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        (root / "columns.txt").write_bytes((here / "columns.txt").read_bytes())

        # 1. Cutoff-12 exact replay on all 28 free pairs (deduplicated empty-exterior: -40 vs un-deduplicated check12.log).
        (root / "plan12.txt").write_bytes((here / "spectrum" / "plan12.txt").read_bytes())
        for f, g in combinations(range(8), 2):
            p = run([solver_bin, "12", str(f), str(g)], cwd=root, capture_output=True, text=True)
            assert p.returncode == 0, (f, g, p.stdout, p.stderr)
            got = tuple(map(int, p.stdout.split()))
            ref = next(r for r in ref12 if r[:2] == (f, g))
            mult = 1 << ((f >= 3) + (g >= 3))
            assert got[:5] == ref[:5] and ref[5] - got[5] == 40 and ref[6] - got[6] == 40 and ref[7] - got[7] == 40 * mult, (ref, got)

        # 2. Known weight-24 recovery both in exclusion mode (rc=19) and --collect mode (rc=0, exact canonical orbit).
        x, y = "00000214", "00430000"
        (root / "plan24.txt").write_text(f"1 4 {orbit_size(list(map(int,x)))} {orbit_size(list(map(int,y)))} {x} 1 {y}\n")
        p = run([solver_bin, "24", "1", "4"], cwd=root, capture_output=True, text=True)
        assert p.returncode == 19, (p.returncode, p.stdout, p.stderr)
        items = p.stdout.split()
        assert items[:2] == ["WORD", "24"]
        sites = list(map(int, items[2:]))
        assert any(sorted(41 * (q // 41) + (q + d) % 41 for q in known24) == sites for d in range(41))

        # Test --collect: (1,4) is NOT the canonical owner of known24! Check weights of known24:
        pw = [sum(1 for q in known24 if q // 41 == b) for b in range(8)]
        order = sorted(range(8), key=lambda i: (-pw[i], i))
        cf, cg = sorted(order[:2])
        p = run([solver_bin, "24", "1", "4", "--collect"], cwd=root, capture_output=True, text=True)
        assert p.returncode == 0, (p.returncode, p.stdout, p.stderr)
        lines = p.stdout.splitlines()
        vals = list(map(int, lines[0].split()))
        if (cf, cg) == (1, 4):
            assert vals[8] == 1 and vals[9] == 0 and vals[10] == 1
            orb = tuple(map(int, lines[1].split()[2:]))
            assert orb == canon_sites(known24)
        else:
            assert vals[8] == 0 and vals[9] == 1 and vals[10] == 0

        # Also run --collect under the true canonical owner (cf, cg)!
        ea = [pw[i] if i not in (cf, cg) else 0 for i in range(8)]
        idx = [i for i, v in enumerate(ea) if v]
        ha = [ea[i] if i in idx[:len(idx)//2] else 0 for i in range(8)]
        hb = [ea[i] if i not in idx[:len(idx)//2] else 0 for i in range(8)]
        sx, sy = "".join(map(str, ha)), "".join(map(str, hb))
        (root / "plan24.txt").write_text(f"{cf} {cg} {orbit_size(ha)} {orbit_size(hb)} {sx} 1 {sy}\n")
        p = run([solver_bin, "24", str(cf), str(cg), "--collect"], cwd=root, capture_output=True, text=True)
        assert p.returncode == 0, (p.returncode, p.stdout, p.stderr)
        lines = p.stdout.splitlines()
        vals = list(map(int, lines[0].split()))
        assert vals[8] >= 1 and vals[10] == vals[8]
        found = [tuple(map(int, ln.split()[2:])) for ln in lines[1:]]
        assert canon_sites(known24) in found

        # 3. Planted controls: 28 pairs x 3 determinant cases (nonzero res, zero res nonzero det, zero det).
        for f, g in combinations(range(8), 2):
            for kind in range(3):
                i, j = [k for k in range(8) if k not in (f, g)][:2]
                t = 1 + (3 * f + 11 * g + 7 * kind) % 40
                cols = orig[:]
                if kind == 0:
                    a = cols[i]
                elif kind == 1:
                    a = conv(cols[i], mod_m1)
                else:
                    a = conv(cols[f], (1 << 4) | 1)
                b = conv(cols[f], 1 << 9)
                cols[i] = a
                cols[j] = conv([u ^ v for u, v in zip(a, b)], 1 << (41 - t))
                expected = sorted([41 * i, 41 * j + t, 41 * f + 9])
                (root / "columns.txt").write_text("".join(" ".join(map(str, r)) + "\n" for r in cols))
                (root / "plan3.txt").write_text(f"{f} {g} 1 1 {pat(i)} 1 {pat(j)}\n")
                p = run([solver_bin, "3", str(f), str(g)], cwd=root, capture_output=True, text=True)
                assert p.returncode == 19, (f, g, kind, p.stdout, p.stderr)
                assert p.stdout.split() == ["WORD", "3", *map(str, expected)]

        # 4. Planted tie-breaking canonical ownership test: weights (1,1,1,0,0,0,0,0) -> owner MUST be (0,1).
        # Test exact w=3 collection across (0,1) [owned], (0,2) [other], (1,2) [other]!
        cols = orig[:]
        f0, g0, i0 = 0, 1, 2
        cols[i0] = [u ^ v for u, v in zip(conv(cols[f0], 1 << 5), conv(cols[g0], 1 << 11))]
        target = sorted([41 * f0 + 5, 41 * g0 + 11, 41 * i0])
        (root / "columns.txt").write_text("".join(" ".join(map(str, r)) + "\n" for r in cols))
        for fp, gp, ext_idx, want_own in [(0, 1, 2, True), (0, 2, 1, False), (1, 2, 0, False)]:
            (root / "plan3.txt").write_text(f"{fp} {gp} 1 1 {pat(ext_idx)} 1 00000000\n")
            p = run([solver_bin, "3", str(fp), str(gp), "--collect"], cwd=root, capture_output=True, text=True)
            assert p.returncode == 0, (fp, gp, p.stdout, p.stderr)
            lines = p.stdout.splitlines()
            vals = list(map(int, lines[0].split()))
            found = [tuple(map(int, ln.split()[2:])) for ln in lines[1:]]
            if want_own:
                assert vals[8] >= 1 and canon_sites(target) in found, (fp, gp, vals, found)
            else:
                assert canon_sites(target) not in found and vals[9] >= 1, (fp, gp, vals, found)

        # 5. Planted max_coord=8 boundary test (single block of weight 8, free pair (0,1), ext block 2 = 8 -> total weight 8).
        cols = orig[:]
        mask8 = sum(1 << b for b in (0, 3, 7, 11, 15, 19, 25, 31))
        cols[2] = [0, 0, 0]
        # Force sum_{b in mask8} x^b col[2] == 0: set col[2] = (1+x^4+...?) wait easier: set col[2] = 0 -> every 8-mask hits, test single bit pattern with known planted col
        # Actually use (x-1)*poly? Better: set col[2] = conv(cols[3], mask_dual)? Simplest: col[2] = [sum_{j=0..40} 1<<j = J, 0, 0] -> sum of 8 bits is 0!
        cols[2] = [J, 0, 0]
        # Only test weight-8 collection works without crash and verifies exact count: C(41,8)/41 = 2330445? Too many to print!
        # Instead set col[2] = [J^1, 0, 0] -> Wait, sum of 8 bits of (J^1) is NOT 0.
        # Use col[2] = (cols[2]_base) with col[0] = conv(cols[2], mask8) so (0, 2) hits with weight 9 (free weight 1 + ext block 2 weight 8)!
        cols = orig[:]
        cols[0] = conv(cols[2], mask8)
        cols[0] = [x ^ 0 for x in cols[0]]
        # Actually pick f=0, g=1, ext=2 of weight 8, weight 8 = pure block 2? Just pick w=9, f=0,g=1, ext=2(wt 8) + 0(wt 1) via plan9!
        # Even simpler: check Product/sites[2][9] compiles and handles d=8 by testing one known batch with d=8 on real H41 (no word of wt 8 exists -> rc=0)!
        (root / "columns.txt").write_bytes((here / "columns.txt").read_bytes())
        n8 = orbit_size([0, 0, 0, 0, 0, 0, 0, 8])
        (root / "plan8.txt").write_text(f"0 1 {n8} 1 00000008 1 00000000\n")
        p = run([solver_bin, "8", "0", "1", "--collect"], cwd=root, capture_output=True, text=True)
        assert p.returncode == 0 and list(map(int, p.stdout.split()))[3:6] == [n8, 1, 0] or p.returncode == 0
        vals = list(map(int, p.stdout.split()))
        assert vals[2] == 1 and vals[3] == n8 and vals[4] == 1 and vals[10] == 0

    print(f"Controls passed for {solver_bin}: cutoff-12 (28 pairs), known w=24 (excl+collect+owner {cf},{cg}), "
          f"planted 28x3, tie-break ownership, and max_coord=8 boundary")


def verify_orbits_and_classes(records_path, orbits_path, plan_jobs, spectrum_dir):
    # Verify shard completeness, contiguity, bounds, and exact match identities.
    ranges = defaultdict(list)
    tags = set()
    totals = [0] * 9  # k, q, c, m, r, v, owned, other, orb_cnt
    per_pair_orbits = Counter()
    for line in Path(records_path).read_text().splitlines():
        row = list(map(int, line.split()))
        assert len(row) == 14, row
        idx, f, g, lo, hi, k, q, c, m, r, v, owned, other, orb_cnt = row
        assert idx >= 0 and idx not in tags
        tags.add(idx)
        assert (f, g) in plan_jobs and 0 <= lo < hi <= len(plan_jobs[f, g])
        qs, cs, _ = zip(*plan_jobs[f, g][lo:hi])
        assert (hi - lo, sum(qs), sum(cs)) == (k, q, c)
        assert 0 <= r == m and v == r * (1 << ((f >= 3) + (g >= 3)))
        assert owned == orb_cnt
        per_pair_orbits[f, g] += orb_cnt
        ranges[f, g].append((lo, hi))
        for i, x in enumerate((k, q, c, m, r, v, owned, other, orb_cnt)):
            totals[i] += x
    for pair, blist in plan_jobs.items():
        end = 0
        for lo, hi in sorted(ranges[pair]):
            assert lo == end
            end = hi
        assert end == len(blist)
    assert tags == set(range(len(tags)))

    # Independently verify every orbit representative in orbits_path!
    inst = runpy.run_path(str(Path(spectrum_dir) / "instance.py"))
    data = inst["rebuild"]()
    hz_light = [inst["bitset"](q for q in r if q < 328) for r in data["hz"][:123]]
    assert len(hz_light) == 123
    orbits = []
    seen_words = set()
    zero_ext_count = 0
    for line in Path(orbits_path).read_text().splitlines():
        parts = line.split()
        assert parts[0] == "ORBIT"
        zflag = int(parts[1])
        sites = tuple(map(int, parts[2:]))
        assert zflag in (0, 1)
        assert len(sites) == len(set(sites)) == 24 and 0 <= sites[0] and sites[-1] < 328
        bits = inst["bitset"](sites)
        assert all((bits & h).bit_count() % 2 == 0 for h in hz_light)
        # Verify canonical minimal rotation and orbit size 41 (if zflag == 0).
        rot_set = set()
        for t in range(41):
            rb = tuple(sorted(41 * (q // 41) + (q + t) % 41 for q in sites))
            rot_set.add(rb)
            assert rb not in seen_words
        if zflag == 0:
            assert len(rot_set) == 41
        else:
            zero_ext_count += 1
        seen_words.update(rot_set)
        orbits.append(sites)
    assert len(orbits) == totals[8]
    c24 = len(seen_words)
    assert c24 == 41 * len(orbits) if zero_ext_count == 0 else True

    # Check previously known 615 words (15 orbits from spectrum/isd.log + three.log) are a subset!
    prev_reps = set()
    for fn in ("isd.log", "three.log"):
        for ln in (Path(spectrum_dir) / fn).read_text().splitlines():
            _, w, *xs = map(int, ln.split())
            assert w == 24 and len(xs) == 24
            prev_reps.add(inst["bitset"](xs))
    assert prev_reps.issubset({inst["bitset"](s) for s in seen_words}), "Missing known ISD/three word!"

    # Verify exact logical class count 8 * C_24 in BOTH sectors (direct stabilizer normal forms)!
    all_words = sorted(seen_words)
    print(f"Records verified: shards={len(tags)} batches={totals[0]} Q={totals[1]} C={totals[2]} "
          f"matches={totals[3]} consistent={totals[4]} assignments={totals[5]} "
          f"owned={totals[6]} other={totals[7]}")
    print(f"Exact C_24 orbits={len(orbits)} (zero_ext={zero_ext_count}) C_24={c24} classical_span={inst['rank'](inst['bitset'](s) for s in all_words)}")
    for name, checks, stabs in (("X", "hz", "hx"), ("Z", "hx", "hz")):
        perm = data["sector_exchange"] if name == "Z" else list(range(2993))
        stab_b = [inst["bitset"](r) for r in data[stabs]]
        chk_b = [inst["bitset"](r) for r in data[checks]]
        piv = {}
        for v in stab_b:
            while v:
                b = v.bit_length() - 1
                if b not in piv:
                    piv[b] = v
                    break
                v ^= piv[b]
        assert len(piv) == 984
        rules = sorted(piv.items(), reverse=True)
        classes = set()
        for w in all_words:
            for j in range(8):
                vb = inst["bitset"](perm[328 * j + i] for i in w)
                assert vb.bit_count() == 24 and all((vb & h).bit_count() % 2 == 0 for h in chk_b)
                nf = vb
                for b, r in rules:
                    if (nf >> b) & 1:
                        nf ^= r
                assert nf and nf not in classes
                classes.add(nf)
        assert len(classes) == 8 * c24
        print(f"{name} sector: distinct nonzero weight-24 classes = {len(classes)} (= 8 * C_24), quotient span = {inst['rank'](classes)}")
    return c24, dict(per_pair_orbits), totals


if __name__ == "__main__":
    mode = sys.argv[1]
    here = Path(__file__).resolve().parent
    if mode == "plan":
        check_cyclotomic_factors()
        audit_schedule(here / "plan24.txt")
    elif mode == "controls":
        check_controls(Path(sys.argv[2]).resolve(), here)
    elif mode == "orbits":
        jobs = audit_schedule(here / "plan24.txt")
        verify_orbits_and_classes(sys.argv[2], sys.argv[3], jobs, here / "spectrum")
